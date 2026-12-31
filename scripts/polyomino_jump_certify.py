"""Rigorous (interval-arithmetic) certification that lambda_k(x) crosses 1 inside [a,b] for the class Jump.
N_K(x,th) = #eigenvalues of truncated S_K(x) greater than th = #negative pivots of th*I - S_K
(pivots via the unsymmetrised recurrence; off-diagonal product 4(M-1)^2 x^(2M-1)).
Weyl: |lambda_j(S)-lambda_j(S_K)| <= eps := 6*K*x^(K-1/2) (Gershgorin on the dropped rows, valid for x<=0.93, K>=60).
Certified: N_K(a,1+eps)=N_K(a,1-eps)=k-1 and N_K(b,1+eps)=N_K(b,1-eps)=k  =>  lambda_k(a)<1<lambda_k(b) for the TRUE operator."""
import sys
from mpmath import iv, mp
mp.dps = 60; iv.dps = 60
K = 600
def negcount(x, th):
    # pivots of th*I - S_K for x (interval), th (interval)
    cnt = 0
    d = None
    for M in range(1, K+1):
        a = th - (2*M-1)*x**M
        if d is None:
            d = a
        else:
            d = a - (4*(M-1)**2*x**(2*M-1))/d
        lo, hi = d.a, d.b
        if lo < 0 < hi: raise ArithmeticError("pivot interval straddles 0")
        if hi < 0: cnt += 1
    return cnt
def eps_of(x): return 6*K*iv.mpf(x.b)**(K-0.5)
res = []
import json
import re
xs = [float(re.search(r"x_k=([0-9.]+)", l).group(1)) for l in open("outputs/jump_points_output.txt") if l.startswith("k=")]
for k, xk in enumerate(xs, 1):
    d = 1e-9
    a, b = iv.mpf(xk-d), iv.mpf(xk+d)
    ea, eb = eps_of(a), eps_of(b)
    try:
        na = (negcount(a, 1+ea), negcount(a, 1-ea)); nb = (negcount(b, 1+eb), negcount(b, 1-eb))
        ok = na == (k-1, k-1) and nb == (k, k)
        res.append((k, xk, na, nb, ok, float(ea.b)))
        print(k, "%.12f" % xk, na, nb, "CERTIFIED" if ok else "NOT-CERTIFIED", "eps=%.1e" % float(ea.b), flush=True)
    except ArithmeticError as e:
        print(k, xk, "ERR", e, flush=True)
print("certified:", sum(r[4] for r in res), "of", len(xs))
