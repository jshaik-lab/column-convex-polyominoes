"""Nest and Near: the closed formula for F against exact counts / a direct linear solve, and x -> 1 behaviour."""
import sys, mpmath as mp
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from polyomino_classes import terms, weight, RULES
mp.mp.dps = 50

def f(x, j):                                  # sum_k prod_{i<=k} 2 x^{i+j}/(1-x^i)^2, all terms positive
    s = t = mp.mpf(1); k = 0; p = mp.mpf(1)
    while True:
        k += 1; p *= x; t *= 2*p*x**j/(1-p)**2; s += t
        if t < s*mp.mpf("1e-45") and 2*p*x**j/(1-p)**2 < 0.5: return s

def formulas(x):
    fs = [f(x, 0), f(x, 1)]; tau = tau1 = mp.mpf(0); j = 0
    while True:
        fs.append(f(x, j+2)) if len(fs) < j+2 else None
        a = 1/(fs[j]*fs[j+1]) - 1; tau += a; tau1 += a if j else 0
        if fs[j] - 1 < mp.mpf("1e-25"): break
        j += 1; fs.append(f(x, j+1))
    f0, f1, f2 = fs[0], fs[1], fs[2]
    nest = 2/((1+f0)**2/(f0*(f0-f1)) - 2 + tau)
    r = f2/f1; kap = (2*r + 1/f1 - 1)/(1 - (1-2*x)*r)          # p = kap*F
    near = 2/(kap*((1-2*x)/f1 + 1 + 2*x) - (4 - tau1 - 2/f1))
    return nest, near

def direct(c, x, K):
    A = mp.matrix(K, K)
    for M in range(1, K+1):
        for L in range(1, K+1): A[M-1, L-1] = (M == L) - x**M*weight(L, M, RULES[c])
    g = mp.lu_solve(A, mp.matrix([x**M for M in range(1, K+1)])); return mp.fsum(g)

for x in (mp.mpf("0.2"), mp.mpf("0.6")):
    n, r = formulas(x)
    for c, v in (("Nest", n), ("Near", r)):
        ref = mp.fsum(a*x**(i+1) for i, a in enumerate(terms(c, 60))) if x < 0.3 else direct(c, x, 150)
        print(f"x={float(x)} {c}: formula {mp.nstr(v,15)}   independent {mp.nstr(ref,15)}")
print("x->1:  -F*ln(sqrt(2)/e)+gamma)/e  should tend to 1, e=-ln x")
for e in ("0.1", "0.03", "0.01", "0.003", "0.001"):
    e = mp.mpf(e); n, r = formulas(mp.exp(-e)); scale = (mp.log(mp.sqrt(2)/e) + mp.euler)/e
    print(f"  e={float(e)}: Nest {float(-n*scale):.6f}   Near {float(-r*scale):.6f}", flush=True)
