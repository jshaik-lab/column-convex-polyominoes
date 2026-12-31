"""High-precision check of theta: with x1, x2 (and conjugate) refined in mpmath, the quantity
(a_n x1^n/C - 1) / (x1/|x2|)^n must approach the amplitude predicted by the x2 residue(s)."""
import sys, mpmath as mp
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from polyomino_classes import terms, weight, RULES
mp.mp.dps = 80

def D(c, x, K, shift=0):
    if c == "Jump" and not shift:                       # tridiagonal continuant
        a, b = mp.mpf(1), 1 - x
        for M in range(2, K+1):
            a, b = b, (1-(2*M-1)*x**M)*b - 4*(M-1)**2*x**(2*M-1)*a
        return b
    A = mp.matrix(K, K)
    for M in range(1, K+1):
        xm = x**M
        for L in range(1, K+1): A[M-1, L-1] = (M == L) - xm*(weight(L, M, RULES[c]) + shift)
    return mp.det(A)

def run(c, x2guess, x1guess, K, digits, ns):
    mp.mp.dps = digits
    f = lambda y: D(c, y, K)
    out = []
    for g in (x1guess, x2guess):
        x = mp.findroot(f, (mp.mpc(complex(g)), mp.mpc(complex(g))*(1+mp.mpf("1e-9"))), tol=mp.mpf(10)**(-digits+12), verify=False)
        C = D(c, x, K, 1)/(x*mp.diff(f, x)); out.append((x, C))
    (x1, C1), (x2, C2) = out
    a = terms(c, max(ns)); pair = 2 if abs(mp.im(x2)) > 1e-8 else 1
    amp = pair*abs(C2)/abs(C1)
    print(f"{c}: theta = {mp.nstr(mp.re(x1)/abs(x2), 15)}  |x2| = {mp.nstr(abs(x2), 15)}  predicted amplitude {mp.nstr(amp, 6)}", flush=True)
    for n in ns:
        err = a[n-1]*mp.re(x1)**n/mp.re(C1) - 1
        lead = pair*mp.re(C2*x2**-n)/mp.re(C1*x1**-n)
        print(f"    n={n}: error/theta^n = {mp.nstr(err/(mp.re(x1)/abs(x2))**n, 6)}   from x2 alone = {mp.nstr(lead/(mp.re(x1)/abs(x2))**n, 6)}", flush=True)

run("Jump", "0.5069917425", "0.3827892959", 200, 80, (60, 100, 150, 200))
run("Half", "0.303126344984+0.616703758341j", "0.315888733375", 90, 30, (20, 30, 40))
run("Nest", "-0.727183037693", "0.342357656356", 90, 30, (20, 30, 40))
run("Near", "0.480593304563+0.583355570100j", "0.316492793611", 90, 30, (20, 30, 40))
