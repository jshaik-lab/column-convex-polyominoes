"""Subdominant singularities: all zeros of D(x)=det(I - x^N W) in |x|<R (argument principle + Newton), their
residues C_j = D~(x_j)/(x_j D'(x_j)) (a_n = sum C_j x_j^{-n} + ...), checked against exact terms. Float, not certified."""
import sys, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from polyomino_classes import terms, weight, RULES

def make(c, K):
    W = np.array([[weight(L, M, RULES[c]) for L in range(1, K+1)] for M in range(1, K+1)], float)
    n = np.arange(1, K+1)
    def mat(x, shift=0.0): return np.eye(K) - (x**n)[:, None]*(W + shift)
    return mat

def zeros_in(mat, R, pts=3000):
    z = R*np.exp(2j*np.pi*(np.arange(pts+1)+0.5)/pts)
    sl = [np.linalg.slogdet(mat(x)) for x in z[:-1]]; sl.append(sl[0])
    dlog = np.array([np.log(b.sign/a.sign) + (b.logabsdet - a.logabsdet) for a, b in zip(sl, sl[1:])])
    assert np.abs(dlog.imag).max() < 2.0, "contour too coarse"
    mid = (z[1:]+z[:-1])/2/R
    count = int(round((dlog.imag.sum())/(2*np.pi)))
    s = [np.sum(mid**k*dlog)/(2j*np.pi) for k in range(count+1)]      # power sums of the zeros / R^k
    e = [1.0]
    for k in range(1, count+1):
        e.append(sum((-1)**(i-1)*e[k-i]*s[i] for i in range(1, k+1))/k)
    return count, R*np.roots([(-1)**k*e[k] for k in range(count+1)])

def newton(mat, x):
    for _ in range(40):
        h = 1e-6*abs(x)
        a, p, m = (np.linalg.slogdet(mat(y)) for y in (x, x+h, x-h))
        dl = (p.sign/a.sign*np.exp(p.logabsdet-a.logabsdet) - m.sign/a.sign*np.exp(m.logabsdet-a.logabsdet))/(2*h)
        step = 1/dl; x = x - step
        if abs(step) < 1e-13*abs(x): break
    return x

def residue(mat, x):
    h = 1e-5*abs(x)
    d = lambda y: np.linalg.det(mat(y))
    der = (8*(d(x+h)-d(x-h)) - (d(x+2*h)-d(x-2*h)))/(12*h)
    return np.linalg.det(mat(x, 1.0))/(x*der)

for c in ("Half", "Jump", "Nest", "Near"):
    mat = make(c, 110)
    for R in (0.62, 0.68, 0.74, 0.80):
        count, guess = zeros_in(mat, R)
        if count >= 4: break
    zs = sorted((newton(mat, complex(g)) for g in guess), key=lambda z: (round(abs(z), 9), z.imag))
    assert all(abs(a-b) > 1e-8 for i, a in enumerate(zs) for b in zs[i+1:]), "duplicate roots"
    mat2 = make(c, 160)
    drift = max(abs(newton(mat2, z)-z) for z in zs)
    x1 = zs[0].real; res = [residue(mat, z) for z in zs]
    print(f"\n{c}: {count} zeros of D in |x|<{R}; max change K=110->160: {drift:.1e}")
    for z, C in zip(zs, res):
        print(f"   x = {z.real:+.12f} {z.imag:+.12f}i  |x|={abs(z):.12f}  x1/|x|={x1/abs(z):.10f}  |residue C_j|={abs(C):.3e}")
    second = abs(zs[1]); group = [j for j in range(1, len(zs)) if abs(abs(zs[j])-second) < 1e-7]
    print(f"   => theta = {x1/second:.10f}  (from {len(group)} zero(s) of modulus {second:.10f})")
    a = terms(c, 60)
    for n in (10, 20, 30, 40):
        main = res[0].real*x1**-n
        sub = sum(res[j]*zs[j]**-n for j in range(1, len(zs))).real
        print(f"   n={n}: a_n/(C mu^n)-1 = {a[n-1]/main-1:+.6e}   predicted by the other {count-1} poles = {sub/main:+.6e}")
