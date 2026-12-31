"""Certify c_k != 0 for the class Jump via the monotonicity theorem:
 if c_k(x_k)=0 then F is analytic across x_k and nondecreasing on (x_{k-1},x_{k+1}).
So a certified pair x_L<x_k<x_R (exactly one crossing between, certified by Sturm counts) with F(x_L) > F(x_R)
(interval arithmetic, truncation error bounded) proves c_k != 0."""
import re
from mpmath import iv, mp
mp.dps = 60; iv.dps = 60
K = 600
def negcount(x, th):
    cnt = 0; d = None
    for M in range(1, K+1):
        a = th - (2*M-1)*x**M
        d = a if d is None else a - (4*(M-1)**2*x**(2*M-1))/d
        if d.a < 0 < d.b: raise ArithmeticError("straddle")
        if d.b < 0: cnt += 1
    return cnt
def Fint(x):
    # solve (I-S_K) g = u by Thomas algorithm (intervals), F_K = u.g
    sq = iv.sqrt(x)
    u = [x**M / (iv.mpf(1)) if False else iv.sqrt(x**M) for M in range(1, K+1)]
    a = [1-(2*M-1)*x**M for M in range(1, K+1)]
    b = [None]+[-2*(M-1)*x**M/sq for M in range(2, K+1)]   # -S offdiag
    cp = [None]*K; dp = [None]*K
    cp[0] = b[1]/a[0] if K > 1 else 0; dp[0] = u[0]/a[0]
    for i in range(1, K):
        den = a[i]-b[i]*cp[i-1]
        if den.a < 0 < den.b: raise ArithmeticError("straddle2")
        cp[i] = (b[i+1]/den) if i+1 < K else 0
        dp[i] = (u[i]-b[i]*dp[i-1])/den
    g = [None]*K; g[K-1] = dp[K-1]
    for i in range(K-2, -1, -1): g[i] = dp[i]-cp[i]*g[i+1]
    return sum(ui*gi for ui, gi in zip(u, g))
xs = [float(re.search(r"x_k=([0-9.]+)", l).group(1)) for l in open("outputs/jump_points_output.txt") if l.startswith("k=")]
ok_all = 0
for k, xk in enumerate(xs, 1):
    h = 2e-4 if k > 1 else 1e-3
    xL, xR = iv.mpf(xk-h), iv.mpf(xk+h)
    eps = 6*K*iv.mpf(max(xR.b, xL.b))**(K-0.5); delta = iv.mpf(1e-4)
    assert eps.b < delta.a and K >= (1/(1-xR)).b and K >= (1/(1-xL)).b     # hypotheses of the error bound
    try:
        cL = [negcount(xL, 1+delta), negcount(xL, 1-delta)]; cR = [negcount(xR, 1+delta), negcount(xR, 1-delta)]
        gaps_ok = cL == [k-1, k-1] and cR == [k, k]
        FL, FR = Fint(xL), Fint(xR)
        # truncation error bound (resolvent norm <= 1/(delta-eps))
        nu2 = 1/(1-xR.b) 
        err = nu2*(2*iv.sqrt(xR**(K+1)/(1-xR))*iv.sqrt(nu2)/ (delta-eps) + eps/(delta-eps)**2)
        cert = gaps_ok and (FL.a - err.b) > (FR.b + err.b)
        print(k, "gaps_ok" if gaps_ok else "GAPS-FAIL", "F(xL)=%.4g F(xR)=%.4g err<=%.1e" % (float(FL.mid), float(FR.mid), float(err.b)), "c_k!=0 CERTIFIED" if cert else "NOT certified", flush=True)
        ok_all += cert
    except ArithmeticError as e:
        print(k, "ERR", e, flush=True)
print("c_k != 0 certified for", ok_all, "of", len(xs))
