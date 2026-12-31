"""Rigorous (interval arithmetic) proof that f_1(x) = sum_k prod_{j<=k} 2x^{j+1}/(1-x^j)^2 > -1 on [-X, 0].
Block: centre c, radius R=(1-|c|)/2 of a disc on which |f_1|<=B (sum of absolute-value majorants, rho=|c|+R).
Taylor coefficients at c up to order n are enclosed; the remainder on |h|<=w=R/8 is <= B 8^-(n+1)/(1-1/8).
Inside the block, sub-intervals are tested with a Taylor shift and bisected until f_1 > -1 is certain."""
import sys, time
from fractions import Fraction as Q
from mpmath import iv, mpf

def majorant(rho):
    s = t = iv.mpf(1); k = 0; p = iv.mpf(1)
    while True:
        k += 1; p *= rho
        q = 2*p*rho/(1-p)**2; t *= q; s += t
        if q.b < 0.5 and t.b < 1: return (s + t).b         # later ratios decrease, so the tail is <= t

def mul(a, b, n): return [sum((a[i]*b[m-i] for i in range(m+1)), iv.mpf(0)) for m in range(n+1)]

def taylor(c, n, K):
    """enclosures of the first n+1 Taylor coefficients of the partial sum k<=K of f_1 at x=c"""
    total = [iv.mpf(1)] + [iv.mpf(0)]*n; term = total[:]
    pw = [iv.mpf(1)] + [iv.mpf(0)]*n                        # (c+h)^j
    base = lambda v: [c*v[i] + (v[i-1] if i else 0) for i in range(n+1)]
    for k in range(1, K+1):
        pw = base(pw); num = [2*v for v in base(pw)]        # 2 x^{k+1}
        d = [-v for v in pw]; d[0] += 1                     # 1 - x^k
        for _ in range(2):                                  # divide term*num by (1-x^k)^2
            src = mul(term, num, n) if _ == 0 else quo
            quo = []
            for m in range(n+1):
                quo.append((src[m] - sum((d[i]*quo[m-i] for i in range(1, m+1)), iv.mpf(0)))/d[0])
        term = quo; total = [a+b for a, b in zip(total, term)]
    return total

def tail_bound(rho, K):
    s = iv.mpf(1); p = iv.mpf(1); t = iv.mpf(1)
    for k in range(1, K+1): p *= rho; t *= 2*p*rho/(1-p)**2
    p *= rho; q = 2*p*rho/(1-p)**2
    assert q.b < 0.5
    return (2*t*q).b                                        # sum_{k>K} of the majorant

def I(q):                                                   # interval enclosing an exact rational
    return iv.mpf(q.numerator)/q.denominator

GRID = 2**40                                                # block geometry is exact: dyadic rationals

def certify(X):
    hi = Q(0); blocks = subs = 0; lowest = mpf(10)          # certified: f_1 > -1 on [-hi, 0]
    while hi < X:
        iv.dps = 30
        w = Q(int((1-hi)/17*GRID), GRID)
        s0 = hi + w; R = (1-s0)/2; rho = s0 + R             # centre c = -s0
        assert 0 < w <= R/8 and rho < 1 and Q(float(rho)) == rho
        rho = float(rho)                                    # exact
        B = majorant(iv.mpf(rho)); lnB = float(iv.log(iv.mpf(B)).b)
        n = int((lnB + 7)/2.0794) + 4; iv.dps = int(lnB/2.3) + 30
        K = 20
        while True:
            q = 2*rho**(K+2)/(1-rho**(K+1))**2
            if q < 0.5 and tail_bound(iv.mpf(rho), K) < mpf("1e-3"): break
            K += 10
        a = taylor(I(-s0), n, K)
        err = (tail_bound(iv.mpf(rho), K)*2 + iv.mpf(B)*iv.mpf(8)**-(n+1)*iv.mpf(8)/7).b
        assert err < 0.05, err
        stack = [(-w, w)]                                   # h = x + s0
        while stack:
            u, v = stack.pop(); m = (u+v)/2; r = (v-u)/2; subs += 1
            assert r > w/10**6, "cannot certify near x=%s" % float(-s0+m)
            b0 = sum((a[i]*I(m)**i for i in range(n+1)), iv.mpf(0))
            spread = iv.mpf(0); am = abs(m)
            for i in range(1, n+1):                         # |p(m+t)-p(m)| <= sum |a_i| ((|m|+r)^i - |m|^i)
                spread += max(abs(a[i].a), abs(a[i].b))*(I(am+r)**i - I(am)**i)
            low = (b0 - spread - err).a
            if low > -1: lowest = min(lowest, mpf(low))
            else: stack += [(u, m), (m, v)]
        hi = s0 + w; blocks += 1                           # block was [-(s0+w), -(s0-w)], s0-w = old hi
        print(f"f_1 > -1 proved on [-{float(hi):.6f}, 0]   (blocks {blocks}, subintervals {subs}, n={n}, K={K}, "
              f"worst lower bound {float(lowest):+.3f}, {time.time()-T:.0f}s)", flush=True)

T = time.time(); certify(Q(sys.argv[1]))
