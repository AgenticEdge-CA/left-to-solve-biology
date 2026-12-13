"""Gaussian K=1. Certified Rayleigh and variance bounds, standard library only."""
import json
from fractions import Fraction as F
from math import factorial, isqrt

N = 520
Q = 10**164
D = 10**88


def atan_interval(n):
    # Alternating, decreasing series at 1/n.
    s = F()
    for k in range(170):
        term = F((-1)**k, (2*k+1)*n**(2*k+1))
        s += term
    return s, s-term


def scaled_matrix():
    # Enclose 1/(2*pi) on a 10^-184 grid using Machin's formula.
    a, b = atan_interval(5)
    c, d = atan_interval(239)
    unit = 10**184
    low = int(unit / (32*b-8*c))
    high = 1 + int(unit / (32*a-8*d))
    assert 0 < high-low <= 2
    facts = [factorial(i) for i in range(N)]
    weights = []
    double_fact = 1
    for k in range(N):
        if k:
            double_fact *= 2*k-1
        weights.append((double_fact*Q)**2 >> (4*k+2))
    # Account for the floor in weights by adding one in the upper bound.
    A = [[0]*N for _ in range(N)]
    A[0][0] = Q//2
    for i in range(0,N,2):
        for j in range(1,N,2):
            k = (i+j)//2
            den = unit*facts[i]*facts[j]
            a = isqrt((weights[k]*low)//den)
            b = isqrt(((weights[k]+1)*high)//den)
            assert a <= b <= a+1
            A[i][j] = A[j][i] = a
    return A


def trial_vector(A):
    # The iteration need not be trusted. Only the resulting integer vector is used.
    rows = [[(j,v//(Q//D)) for j,v in enumerate(row) if v >= Q//D] for row in A]
    x = [D]+[0]*(N-1)
    for _ in range(120):
        y = [sum(v*x[j] for j,v in row) for row in rows]
        x = [(z*D)//y[0] for z in y]
    return x


A = scaled_matrix()
x = trial_vector(A)
y = [sum(a*b for a,b in zip(row,x)) for row in A]
xx = sum(a*a for a in x)
xy = sum(a*b for a,b in zip(x,y))
yy = sum(b*b for b in y)
r = F(xy,Q*xx)
v = F(yy,Q*Q*xx) - r*r
eps = F(2*N,Q)
assert v >= 0 and r-eps > F(56,100)
# Infinite kernel minus the leading N square has HS norm squared <= 2^(1-N).
# Residual perpendicular to x has in-square and orthogonal tail contributions.
variance = 2*v + 2*eps**2 + F(1,2**(N-1))
lo = r-eps
hi = r+eps + variance/(lo-F(3,10))
S = 10**140
a = (lo*S)//1
b = -((-hi*S)//1)
assert b-a == 1
print(json.dumps({"interval":["0."+str(i).zfill(140) for i in (a,b)]}))
