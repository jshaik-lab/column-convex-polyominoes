"""The four classes of the paper: placement counts W and exact coefficients."""
import numpy as np

# overlap rules: allowed(L, M, j) for j >= 1 shared rows (j may be a numpy array)
RULES = {
    "Half": lambda L, M, j: j >= (min(L, M) + 1) // 2,
    "Jump": lambda L, M, j: (abs(L - M) <= 1) & (j >= 1),
    "Nest": lambda L, M, j: j == min(L, M),
    "Near": lambda L, M, j: (j >= min(L, M) - 1) & (j >= 1),
}

def weight(L, M, rule):
    """number of vertical placements of an M-interval next to an L-interval whose overlap is allowed."""
    s = np.arange(-(M - 1), L)                      # start of the M-interval relative to the start of the L-interval
    j = np.minimum(L, s + M) - np.maximum(0, s)     # shared rows
    ok = (j >= 1) & rule(L, M, j)
    return int(ok.sum())

def terms(cls, N):
    rule = RULES[cls]; uni = False
    f = [[[0, 0] for _ in range(N + 2)] for _ in range(N + 2)]    # f[n][L][phase]
    for L in range(1, N + 1): f[L][L][0] = 1
    W = {}
    for n in range(1, N + 1):
        for L in range(1, n + 1):
            for ph in (0, 1):
                v = f[n][L][ph]
                if not v: continue
                for M in range(1, N - n + 1):
                    if uni:
                        if ph == 1 and M > L: continue
                        nph = 0 if (ph == 0 and M >= L) else 1
                    else:
                        nph = 0
                    k = (L, M)
                    if k not in W: W[k] = weight(L, M, rule)
                    if W[k]: f[n + M][M][nph] += v * W[k]
    return [sum(f[n][L][0] + f[n][L][1] for L in range(1, n + 1)) for n in range(1, N + 1)]
