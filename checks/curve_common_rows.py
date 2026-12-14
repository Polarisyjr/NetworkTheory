"""Dense diagnostics for adaptive row union. No large-graph routine or timing claim."""
import numpy as np
from curve_cross_transfer import grid, norm
from curve_terminal_particles import schur, pinv, sqrt_psd
from curve_reverse_landmarks import build


def weight(a):
    d, u = np.linalg.eigh(a)
    v = np.exp(d-np.max(d))
    return (u*np.sqrt(v/v.sum()))@u.T


def blocks(m, z, s, b):
    # Compare the local loss formula against full residuals on every probe.
    d = m@m.T
    h = d[np.ix_(s, s)]
    mb = m[np.ix_(s, b)]
    rhs = mb@z[b]
    sol = np.linalg.solve(h, rhs)
    loss = z[b].T@z[b]-rhs.T@sol
    residual = z-m[s].T@sol
    assert norm(residual.T@residual-loss) <= 1.e-8*max(1., norm(z)**2)
    return sol, (loss+loss.T)/2


def union_run(m,z,x,b,k,rounds,r,alpha,rng):
    q = z.shape[1]
    a = np.zeros((q,q))
    selected = np.array([],dtype=int)
    summed = np.zeros_like(a)
    first_err = None
    old = z.T@z
    for j in range(rounds):
        signs = rng.choice([-1.,1.],(q,r))/np.sqrt(r)
        # Taylor action of exp(a/2), no trace needed in the row selector.
        probe = signs.copy()
        term = signs.copy()
        for j0 in range(1, int(3*norm(a)+64)):
            term = a@term/(2*j0)
            probe += term
        test = probe/np.linalg.norm(probe)
        ref = weight(a)@signs
        assert norm(test-ref/np.linalg.norm(ref))<1e-9
        # Solve M M^T v = M Z test by noisy soft threshold iterations.
        d = m@m.T
        rhs = m@(z@test)
        step = .9/norm(d)
        measured = np.zeros_like(rhs)
        cutoff = 1e-6*np.linalg.norm(test,axis=0)
        for _ in range(80):
            approx = measured+step*(rhs-d@measured)
            approx += cutoff*rng.uniform(-1.,1.,measured.shape)
            measured = np.sign(approx)*np.maximum(abs(approx)-2*cutoff,0.)
        target = x@test
        assert norm(measured-target)<.001
        s = np.unique(np.argpartition(-abs(measured), k-1,axis=0)[:k])
        coeff, loss = blocks(m,z,s,b)
        omitted = target.copy()
        omitted[s]=0.
        assert norm(m[s].T@coeff@test-z@test) <= norm(m)*norm(omitted)+1e-9
        if j==0:
            first_err=norm(loss)
        summed += loss
        a += alpha*loss
        selected = np.union1d(selected,s)
        _, new = blocks(m,z,selected,b)
        assert np.linalg.eigvalsh(old-new).min() >= -1.e-8
        assert np.linalg.eigvalsh(summed/(j+1)-new).min() >= -1.e-8
        old = new
    return selected,first_err,norm(old)


def synthetic(rng):
    # One random probe exposes just one identity direction.
    m = np.eye(30)
    b = np.arange(12)
    x = m[:,b]
    s, first, last = union_run(m,x,x,b,1,12,1,5.,rng)
    assert first==1. and last==0. and len(s)==12
    # Two rows of M coincide on B yet are different on the excluded part.
    row = np.array([[1., 1.],[1.,-1.]])
    z = np.array([[1.],[0.]])
    _, loss = blocks(row,z,[0],[0])
    assert abs(loss[0,0]-.5)<1.e-12
    print("identity dim=12 first_loss=%g union_loss=%g" % (first,last))
    print("omitting outside constraints: wrong_loss=0 true_loss=%.1f" % loss[0,0])


def trial(name,f,rng):
    n=len(f)
    lap=f@f.T
    lg=pinv(lap)
    _,w,g,_=build(lap,rng)
    r=f.T@w
    # Use a dense proxy with a few deliberately unused columns in the
    # input map. Add local columns scaled by vertex degree.
    frame=np.column_stack((sqrt_psd(lg),np.diag(.3/np.sqrt(np.diag(lap)))))
    m=r.T@f.T@frame
    d=m@m.T
    terminals=np.sort(rng.choice(n,size=6,replace=False))
    st=schur(lap,terminals)
    i,j=np.where(np.triu(st,1)<-1e-10)
    h=(np.eye(len(st))[i]-np.eye(len(st))[j]).T*np.sqrt(-st[i,j])
    h=h*rng.uniform(.85,1.15,size=h.shape[1])
    pi=np.eye(len(st))-np.ones_like(st)/len(st)
    bt=frame[terminals]
    z=bt.T@h
    b=np.flatnonzero(np.any(bt!=0,axis=0))
    x=np.linalg.solve(g,w[terminals].T@h)
    assert norm(m.T@x-z)<2e-7
    # Deliberately small r,k for a nontrivial omitted subspace.
    s,first,last=union_run(m,z,x,b,12,12,2,8.,rng)
    ds=d[np.ix_(s,s)]
    mb=m[np.ix_(s,b)]
    gs=g[np.ix_(s,s)]

    def perturbed(a,sym):
        u=rng.normal(size=a.shape)
        if sym:
            u=(u+u.T)/2
        return a+u*.00001/norm(u)

    dd = perturbed(ds,True)
    mu,hi=np.linalg.eigvalsh(dd)[[0,-1]]
    # Reference product for a fixed zero-start Richardson circuit.
    eta=.5/hi
    count=int(np.ceil(np.log(1.e8/mu)*2*hi/mu))
    eye=np.eye(len(s))
    inv=np.linalg.solve(dd,eye-np.linalg.matrix_power(eye-eta*dd,count))
    assert norm(inv-np.linalg.inv(dd))<1.e-7
    v=inv@perturbed(mb,False)@bt[:,b].T@pi
    c=v.T@perturbed(gs,True)@v
    assert norm(c@np.ones(len(st)))<1.e-7
    relative=norm(sqrt_psd(st)@c@sqrt_psd(st)-pi)
    current=norm((r[:,s]@v-f.T@lg[:,terminals])@sqrt_psd(st))
    assert current < .2 and relative < .15
    assert relative < 2.01*current+current**2+.001
    print("%s n=%d t=6 rows=%d/%d first_loss=%.5g union_loss=%.5g" %
          (name,n,len(s),len(g),first,last))
    print("all_demand_relative_error=%.5g current_op_error=%.5g" %
          (relative,current))
    # Arbitrary subsequent wirings solved on this one circuit.
    approx=pinv(c)
    ext=(np.eye(len(st))[0]-np.eye(len(st))[1])
    for weight_ in (1.e-5,1.,1.e5):
        extra=weight_*np.outer(ext,ext)
        new=st+extra
        ratio=norm(sqrt_psd(new)@pinv(approx+extra)@sqrt_psd(new)-pi)
        assert ratio<relative+1.e-6


def fixed_basis():
    for k in (4,8,16):
        l=k
        n=k+k*l+1
        eye=np.eye(n)
        hubs=np.arange(k)
        mid=np.arange(k,k+k*l)
        f=np.column_stack(((eye[np.repeat(hubs,l)]-eye[mid]).T/np.sqrt(l),
                           (eye[mid]-eye[-1]).T))
        b=(eye[hubs]-eye[-1]).T
        lap=f@f.T
        st=schur(lap,np.r_[mid,n-1])
        assert np.max(abs(st[:-1,:-1]-np.eye(k*l)-np.kron(
            np.eye(k),(np.eye(l)-np.ones((l,l))/l)/l)))<1e-10
        exact=f.T@pinv(lap)@b
        coarse=f.T@eye[:,hubs]
        gap=exact-coarse
        assert norm(gap[:k*l])<1e-10
        assert np.isclose(norm(gap),1/np.sqrt(l))
        assert np.isclose(np.max(np.linalg.norm(gap,axis=1))*np.sqrt(l),1/np.sqrt(l))
        required=k*(l-int((l+1)/16))
        assert required >= 7*k*l/8
        print("bundles=%d required_rows>=%d coarse_scaled_max=%.6g" %
              (k,required,np.sqrt(l)*np.max(abs(gap))))


def main():
    rng=np.random.default_rng(365123)
    synthetic(rng)
    trial("weighted_path",np.diff(np.eye(70),axis=1)*np.geomspace(.3,5,69),rng)
    _,edges,f=grid(4)
    cross=[i for i,(u,v) in enumerate(edges) if u[0]==1 and v[0]==2]
    f=np.delete(f,cross[1:],axis=1)
    f[:,cross[0]]*=.15
    trial("one_bridge",f,rng)
    fixed_basis()


if __name__=='__main__':
    main()
