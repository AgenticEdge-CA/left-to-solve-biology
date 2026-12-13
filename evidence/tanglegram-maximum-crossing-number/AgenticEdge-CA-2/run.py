"""An explicit matching on perfect depth-16 binary trees and exact optimal layout."""
import json
from math import isqrt

D = 16
N = 1 << D


def hadamard(a):
    n = len(a)
    h = 1
    while h < n:
        for base in range(0, n, h+h):
            for i in range(base, base+h):
                j = i+h
                a[i], a[j] = a[i]+a[j], a[i]-a[j]
        h *= 2


def small(r, b):
    # Each column is a bit mask. Rows beyond the first 16 form identical copies.
    t = min(16,r)
    L = 1 << t
    if t < 16:
        cols = [j % (L//2) for j in range(b)]
    else:
        # Deterministic 10 and 11 dimensional binary spaces, with no random input.
        bits = [1,2,4,8,16,32,64,128,256,512,1024]
        mixing = [0x39,0x12,0x2d,0x25,0x0e,0x1b,0x32,0x16,0x27,0x0b,0x1d]
        cols = [0]
        for q,z in zip(bits,mixing):
            if q >= b:
                break
            v = q | ((z*b) & (L//2-1))
            cols += [m ^ v for m in cols]
    assert len(cols) == b
    # XOR convolution computes the exact objective for every possible row pattern.
    freq = [0]*L
    for m in cols:
        freq[m] += 1
    cost = [abs(t-2*m.bit_count()) for m in range(L)]
    hadamard(freq)
    hadamard(cost)
    total = [f*c for f,c in zip(freq,cost)]
    hadamard(total)
    assert all(x%L == 0 for x in total)
    opt = max(total)
    rows = total.index(opt)
    return cols, rows, (opt//L)*(r//t), t


def large(r, b):
    # Walsh block repeated in both directions. The quadratic sign vector attains CS.
    t = 64
    assert r%t == b%t == 0
    cols = [sum(((i & j).bit_count()%2)<<i for i in range(t)) for j in range(b)]
    rows = sum((((i & 7) & (i >> 3)).bit_count()%2)<<i for i in range(t))
    return cols, rows, (r//t)*b*isqrt(t), t


def layer(i):
    a, c = 1<<i, 1<<(D-1-i)
    r,b = sorted((a,c))
    cols, rows, score, t = small(r,b) if r<=32 else large(r,b)
    row_flips = [(rows>>(u%t))&1 for u in range(r)]
    dots = [(r//t)*(t-2*(m^rows).bit_count()) for m in cols]
    col_flips = [int(v<0) for v in dots]
    assert sum(map(abs,dots)) == score
    def neg(u,v):
        if a>c:
            u,v = v,u
        return (cols[v]>>(u%t))&1
    left,right = (row_flips,col_flips) if a<=c else (col_flips,row_flips)
    return neg,left,right,score


levels = [layer(i) for i in range(D)]
pairs = N*(N-1)//2
signed = sum(z[3] for z in levels)
assert (pairs-signed)%2 == 0
minimum = (pairs-signed)//2

# Generate all leaves of the matching. Construct an attaining pair of layouts
# and check its inversion count independently using a Fenwick tree.
match = set()
perm = [-1]*N
for x in range(N):
    y = 0
    lp = rp = 0
    for i in reversed(range(D)):
        neg, left, right, _ = levels[i]
        u = x>>(D-i)
        bit = (x>>(D-1-i))&1
        other = bit ^ neg(u,y)
        lp |= (bit ^ left[u])<<(D-1-i)
        rp = 2*rp + (other ^ right[y])
        y = 2*y + other
    match.add(y)
    assert perm[lp] == -1
    perm[lp] = rp
assert len(match) == N and sorted(perm) == list(range(N))
tree = [0]*(N+1)
crossings = 0
for y in reversed(perm):
    k = y
    while k:
        crossings += tree[k]
        k -= k & -k
    k = y+1
    while k<=N:
        tree[k] += 1
        k += k & -k
assert crossings == minimum
print('Optimal layer scores', [z[3] for z in levels])
print(json.dumps({'interval':[str(minimum),str(minimum)]}))
