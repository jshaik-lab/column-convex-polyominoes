"""Half: closed formula for F (base y = x^2) against exact counts / a direct linear solve, and x -> 1 behaviour."""
import sys, mpmath as mp
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from polyomino_classes import terms, weight, RULES
mp.mp.dps = 50

def f(x, n):                                   # sum_k alpha^k y^{k(k+1)/2 + kn} / (y;y)_k^2
    y = x*x; a = 2*x*(1+x); s = t = mp.mpf(1); k = 0; p = mp.mpf(1)
    while True:
        k += 1; p *= y; r = a*p*y**n/(1-p)**2; t *= r; s += t
        if t < s*mp.mpf("1e-45") and r < 0.5: return s

def formula(x):
    fm, f0, prev = f(x, -1), f(x, 0), f(x, 0); tau = mp.mpf(0); j = 0
    while True:
        nxt = f(x, j+1); tau += 1/(prev*nxt) - 1
        if prev - 1 < mp.mpf("1e-25"): break
        prev = nxt; j += 1
    omega = (1-2*x*x)/((1+x)*(1-x*x)); kappa = x/(1+x)
    return 1/(2/(f0*(fm-f0)) + 2*tau - 2 + omega - kappa)

def direct(x, K):
    A = mp.matrix(K, K)
    for M in range(1, K+1):
        for L in range(1, K+1): A[M-1, L-1] = (M == L) - x**M*weight(L, M, RULES["Half"])
    return mp.fsum(mp.lu_solve(A, mp.matrix([x**M for M in range(1, K+1)])))

for x in (mp.mpf("0.2"), mp.mpf("0.6")):
    ref = mp.fsum(a*x**(i+1) for i, a in enumerate(terms("Half", 60))) if x < 0.3 else direct(x, 150)
    print(f"x={float(x)} Half: formula {mp.nstr(formula(x),15)}   independent {mp.nstr(ref,15)}")
print("x->1:  -F * 2 ln(1/(1-x))/(1-x)  (tends to 1, slowly)   and   -1/F - 2 ln(1/(1-x))/(1-x), times (1-x)  (bounded)")
for d in ("0.1", "0.03", "0.01", "0.003", "0.001", "0.0003"):
    d = mp.mpf(d); v = formula(1-d); L = 2*mp.log(1/d)/d
    print(f"  1-x={float(d)}: {float(-v*L):.6f}   {float((-1/v - L)*d):.6f}", flush=True)
