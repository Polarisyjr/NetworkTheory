# exhaustive: every (l,r] with 0<=l<r<=m splits into aligned blocks (a,a+2^j], j<=h-1, h=bit_length(m);
# count of blocks <= 2h (in fact <= 2(h-1) for h>=2). Greedy maximal decomposition is optimal.
def cover(l, r, h):
    cnt = 0
    while l < r:
        j = h-1
        while l % (1 << j) or l+(1 << j) > r:
            j -= 1
        l += 1 << j
        cnt += 1
    return cnt
worst = {}
for m in range(1, 600):
    h = m.bit_length()
    w = max(cover(l, r, h) for l in range(m) for r in range(l+1, m+1))
    assert w <= 2*h
    worst[h] = max(worst.get(h, 0), w)
print(worst)
