from core import *
LD={'G':(0.38,0.24),'g':(0.55,0.20),'V':(0.45,0.24),'W':(0.42,0.24),'T':(0.27,0.27),'I':(0.05,0.20)}
NR=400
def loss(z,k,u):
    """fractional flux loss, opaque disc radius k at separation z over quadratic-LD unit disc (annulus quadrature, sqrt-spaced)"""
    if z>=1+k: return 0.0
    tot=0.0; blk=0.0
    for i in range(NR):
        r=math.sqrt((i+0.5)/NR); mu=math.sqrt(1-r*r); I=1-u[0]*(1-mu)-u[1]*(1-mu)**2; tot+=I
        if z<=1e-12: f=1.0 if r<k else 0.0
        elif r+z<=k: f=1.0
        elif abs(r-z)>=k: f=0.0
        else: f=math.acos(max(-1.0,min(1.0,(r*r+z*z-k*k)/(2*r*z))))/math.pi
        blk+=I*f
    return blk/tot
def dmag(tau,k,b,T14,band):
    x=2*tau/T14*math.sqrt((1+k)**2-b*b); z=math.hypot(b,x)
    return -2.5*math.log10(1-loss(z,k,LD[band]))
D1,D2=0.2927,0.1663; DT=T_EGRESS2-T_EGRESS
def solve(b,T14):
    """find (k, tau1): dmag(tau1)=D1, dmag(tau1+DT)=D2 in G; egress branch; None if impossible"""
    def tau2(k):
        lo,hi=0.0,T14/2
        if dmag(0,k,b,T14,'G')<D2: return None
        for _ in range(26):
            m=(lo+hi)/2
            if dmag(m,k,b,T14,'G')>D2: lo=m
            else: hi=m
        return lo
    best=None; prev=None; k=0.40
    while k<=0.75:
        t2=tau2(k)
        if t2 is not None and t2-DT>-T14/2:
            f=dmag(t2-DT,k,b,T14,'G')-D1
            if prev and prev[1]*f<=0:
                a,c=prev[0],k; fa=prev[1]
                for _ in range(18):
                    m=(a+c)/2; t=tau2(m); fm=dmag(t-DT,m,b,T14,'G')-D1
                    if fa*fm<=0: c=m
                    else: a,fa=m,fm
                t=tau2(c); return dict(b=b,T14=T14,k=c,tau1=t-DT,depthG=dmag(0,c,b,T14,'G'),depthg=dmag(0,c,b,T14,'g'))
            prev=(k,f)
        k+=0.02
    return best
class Tab:
    """fast interpolated |tau| -> dmag table"""
    N=96
    def __init__(s,k,b,T14,band):
        s.h=T14/2; s.v=[dmag(s.h*i/s.N,k,b,T14,band) for i in range(s.N+1)]
    def __call__(s,tau):
        x=abs(tau)/s.h*s.N
        if x>=s.N: return 0.0
        i=int(x); f=x-i; return s.v[i]*(1-f)+s.v[i+1]*f
