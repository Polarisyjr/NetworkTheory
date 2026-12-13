"""Small check for theory/08 §4: the 'oracle straight line' to f* with symmetric box steps.

Claim (proved in theory/08): from the analytic centre, rho_e = s_behind / |f*_e - f_e| >= 1/(2m); taking
Delta = tau (f* - f), tau = beta * min(1, min_e rho_e), is a symmetric box step, min rho grows by (1+beta) per step,
so #steps <= log(2m)/log(1+beta) + log(1/eps)/log(1/(1-beta)).  Lower bound for ANY box step sequence:
gap_{t+1} >= (1-beta) gap_t, so #steps >= log(1/eps)/log(1/(1-beta)).
"""
import ast, math, sys, numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, '.'); sys.path.insert(0, '/mnt/raid0/Jirong/icml/TCS_Network'); sys.path.insert(0, '../lab')
from scipy.optimize import linprog
import central_path as C
from balanced_ipm import incidence, run

def load_defs(path, names):
    tree = ast.parse(open(path).read()); ns = {"np": np, "math": math}
    for node in tree.body:
        if isinstance(node, ast.ImportFrom) and (node.module or '').startswith('balanced_test'):
            continue
        if isinstance(node, (ast.Import, ast.ImportFrom)) or (isinstance(node, ast.FunctionDef) and node.name in names):
            exec(compile(ast.Module([node], []), path, "exec"), ns)
    return ns

serial = load_defs("balanced_test.py", {"serial"})["serial"]
amp = load_defs("balanced_test2.py", {"amp"})["amp"]

def centred(inst):
    n, E, c, lo, hi, f0 = inst
    E = np.asarray(E); lo = np.asarray(lo, float); hi = np.asarray(hi, float); f0 = np.asarray(f0, float)
    B = C.incidence(n, E)[:-1]; x = f0 - lo
    for _ in range(50):
        x, ok = C.newton_center(B, np.zeros(len(E)), hi - lo, 1.0, x)
        if ok: break
    assert ok
    return n, E, np.asarray(c, float), lo, hi, x + lo

def oracle_line(n, E, c, lo, hi, f, beta=0.25, eps=1e-3):
    B = incidence(n, E)
    r = linprog(c, A_eq=B, b_eq=B @ f, bounds=list(zip(lo, hi)), method="highs"); fs = r.x
    gap0 = c @ f - r.fun; m = len(E); steps = 0; rho0 = None
    while c @ f - r.fun > eps * gap0:
        d = fs - f; mv = np.abs(d) > 1e-12 * (hi - lo)
        behind = np.where(d > 0, f - lo, hi - f)
        rho = behind[mv] / np.abs(d[mv]); rmin = rho.min()
        if rho0 is None: rho0 = rmin
        tau = beta * min(1.0, rmin)
        step = tau * d
        assert np.all(np.abs(step) <= beta * np.minimum(hi - f, f - lo) * (1 + 1e-9))
        f = f + step; steps += 1
    bound = math.log(2 * m) / math.log(1 + beta) + math.log(1 / eps) / math.log(1 / (1 - beta))
    lower = math.log(1 / eps) / math.log(1 / (1 - beta))
    return m, rho0, steps, lower, bound

print("instance            m    rho0*2m  oracle  lower  upper   potential-method(min gap ratio)")
for name, inst in [("serial r=16", centred(serial(16, 0))), ("amplifier ~1000", centred(amp(1000)))]:
    m, rho0, steps, lo_, up_ = oracle_line(*inst)
    it, _ = run(*inst, alpha=1, max_it=2000)
    print(f"{name:16s} {m:5d}  {rho0*2*m:7.2f}  {steps:6d}  {lo_:5.1f}  {up_:6.1f}   {it} ({min(run.ratios):.4f})", flush=True)
