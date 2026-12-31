"""Section 2 table and a_1..a_15, computed from the definitions only (floating point). Imports no other script."""
import numpy as np
def W(cls,M,L):
    need={'Half':(min(M,L)+1)//2,'Jump':1,'Nest':min(M,L),'Near':max(1,min(M,L)-1)}[cls]
    if cls=='Jump' and abs(M-L)>1: return 0
    return sum(1 for s in range(-L-1,M+2) if len(set(range(M))&set(range(s,s+L)))>=need)
tab={'Half':(0.3158887334,3.165671625,0.1920907990),'Jump':(0.3827892959,2.612403248,0.2860822703),
     'Nest':(0.3423576564,2.920921970,0.2319813637),'Near':(0.3164927936,3.159629604,0.1946719315)}
for c,(x1,mu,C) in tab.items():
    w=[[W(c,M,L) for L in range(1,61)] for M in range(1,61)]
    G=[[0]*61 for _ in range(61)]                 # G[n][M]
    for n in range(1,61):
        for M in range(1,n+1):
            G[n][M]=1 if n==M else sum(w[M-1][L-1]*G[n-M][L] for L in range(1,n-M+1))
    a=[sum(G[n]) for n in range(61)]
    K=60; Wm=np.array(w,float); N=np.arange(1,K+1)
    def top(x):
        t=np.sqrt(x); S=(t**N)[:,None]*Wm*(t**N); e,v=np.linalg.eigh(S); return e[-1],v[:,-1],t**N
    lo,hi=0.05,0.6
    for _ in range(60):
        m=(lo+hi)/2; lo,hi=(m,hi) if top(m)[0]<1 else (lo,m)
    _,v,u=top(lo); Cc=(u@v)**2/(v@(N*v))
    print(c,a[1:16]); print(f"   x1 {lo:.10f}/{x1}  mu {1/lo:.9f}/{mu}  C {Cc:.10f}/{C}  a60/(C mu^60)={a[60]/(Cc*(1/lo)**60):.12f}")
