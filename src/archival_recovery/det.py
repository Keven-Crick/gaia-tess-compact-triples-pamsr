from core import *
COMPS=('162678286','162678519','162678526','162678678','162678695')
VISIT_GAP=0.05; BASE_HALF=45.0; MIN_BASE=8
def visits(rows):
    """group per camera, consecutive gap<=VISIT_GAP"""
    by=collections.defaultdict(list)
    for r in rows: by[r[3]].append(r)
    out=[]
    for cam,x in by.items():
        x.sort(); cur=[x[0]]
        for r in x[1:]:
            if r[0]-cur[-1][0]<=VISIT_GAP: cur.append(r)
            else: out.append((cam,cur)); cur=[r]
        out.append((cam,cur))
    return out
def baseline(rows,keep):
    """per-exposure residual vs running median of same-camera exposures with keep(t) and |dt|<=BASE_HALF (own visit excluded)"""
    by=collections.defaultdict(list)
    for r in rows:
        if keep(r[0]): by[r[3]].append(r)
    ts={c:[r[0] for r in x] for c,x in by.items()}; res={}
    for r in rows:
        x=by.get(r[3],[]); t=ts.get(r[3],[])
        i=bisect.bisect_left(t,r[0]-BASE_HALF); j=bisect.bisect_right(t,r[0]+BASE_HALF)
        b=[q[1] for q in x[i:j] if abs(q[0]-r[0])>0.5]
        if len(b)<MIN_BASE:
            b=[q[1] for q in sorted(x,key=lambda q:abs(q[0]-r[0]))[:40] if abs(q[0]-r[0])>0.5]
        res[(r[3],r[0])]=r[1]-med(b) if len(b)>=MIN_BASE else None
    return res
def diff_asassn(T,C,keep):
    """exposures: (t, D, sig_phot, cam, ens, ncomp, soft)"""
    rt=baseline(T,keep); rc=[]
    for c in C:
        b=baseline(c,keep); rc.append({r[4]:b[(r[3],r[0])] for r in c})
    out=[]
    for r in T:
        d=rt[(r[3],r[0])]
        if d is None: continue
        e=[m[r[4]] for m in rc if m.get(r[4]) is not None]
        ens=med(e) if len(e)>=3 else None
        out.append((r[0], d-(ens if ens is not None else 0.0), r[2], r[3], ens, len(e), r[5]))
    return out
def visit_table(X):
    out=[]
    for cam,v in visits([(x[0],x[1],x[2],x[3],x) for x in X]):
        d=[q[1] for q in v]; e=[q[4][4] for q in v if q[4][4] is not None]
        out.append(dict(t=sum(q[0] for q in v)/len(v),D=med(d),dmin=min(d),dmax=max(d),n=len(v),cam=cam,ens=(med(e) if e else None),soft=sum(1 for q in v if q[4][6])))
    out.sort(key=lambda v:v['t']); return out
def cand(v,sig,TH=0.10,TS=0.07,NS=6.0,EN=0.05):
    return v['n']>=2 and v['D']>=TH and v['dmin']>=TS and v['D']>=NS*sig[v['cam']] and v['ens'] is not None and abs(v['ens'])<=EN and v['soft']<v['n']
