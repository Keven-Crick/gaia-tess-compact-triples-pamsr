import sys,random,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from tmpl import *; from det import *
# usage: unblind.py RAW mode [shift] ; mode=selftest_null|selftest_inject|unblind PREREG SHA
RAW=sys.argv[1]; MODE=sys.argv[2]
SIG={'V/ba':.0069,'V/be':.009,'g/bA':.0068,'g/bE':.0093,'g/bi':.0102,'g/bm':.0121,'g/bq':.0126}
ES=lambda c,n: math.hypot(max(0.012,1.3*SIG[c]), 0.012 if n<2 else 0.0)
if MODE=='unblind':
    pr=open(sys.argv[3],'rb').read(); assert hashlib.sha256(pr).hexdigest()==sys.argv[4],'prereg sha mismatch'
    J=json.loads(pr)
    for f,h in J['frozen_code_sha256'].items(): assert hashlib.sha256(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),f),'rb').read()).hexdigest()==h,f
    for f,h in J['frozen_input_sha256'].items(): assert hashlib.sha256(open(os.path.join(RAW,f),'rb').read()).hexdigest()==h,f
fam=[]
for b in (0.0,0.3,0.6):
    for h in (18,20,22,24,26,28,30):
        s=solve(b,h/24)
        if s: s['tab']={bd:Tab(s['k'],b,h/24,bd) for bd in 'gVWI'}; fam.append(s)
T=load_asassn(RAW+'/v3/target_lc.csv'); C=[load_asassn(RAW+'/v3/comp_%s.csv'%c) for c in COMPS]
SHIFT=0.0
if MODE!='unblind':
    T=[r for r in T if not blinded(r[0])]; C=[[r for r in c if not blinded(r[0])] for c in C]; SHIFT=float(sys.argv[3])*P4
    if MODE=='selftest_inject':
        s=fam[3]; Pi=P4+0.13
        def inj(t):
            k=round((t-T_EGRESS-SHIFT)/Pi); return s['tab']['g'](t-(T_EGRESS-s['tau1']+SHIFT+k*Pi))
        T=[(r[0],r[1]+inj(r[0]))+r[2:] for r in T]; print('injected k,b,T14',s['k'],s['b'],s['T14'],'P-P4',0.13)
keep=(lambda t:in_dr4(t) is None) if MODE=='unblind' else (lambda t:in_dr4(t-SHIFT) is None)
X=diff_asassn(T,C,keep); V=visit_table(X)
def stat(shift,verbose=False):
    W=[]
    for v in V:
        h=in_dr4(v['t']-shift)
        if h and h[0]!=0: W.append((v['t'],v['D'],ES(v['cam'],v['n']),h[0],v['cam'][0]))
    best=(-1e9,)
    n=int(round(4*SP4/0.002))
    for i,s in enumerate(fam):
        t0=T_EGRESS-s['tau1']+shift
        for j in range(-n,n+1):
            P=P4+j*0.002; S=0.0
            for t,D,e,k,bd in W:
                m=s['tab'][bd](t-t0-k*P)
                if m: S+=(D*D-(D-m)**2)/(e*e)
            if S>best[0]: best=(S,P,i)
    return best,W
cs=[v for v in V if cand(v,SIG)]
print('MODE',MODE,'visits',len(V))
print('ALL candidate visits anywhere:')
for v in cs: print('  ',{k:(round(x,4) if isinstance(x,float) else x) for k,x in v.items()},'win(k,dt)',in_dr4(v['t']-SHIFT))
print('single-exposure candidates (D>=0.15,>=8sig,|ens|<=0.05):',[(round(v['t'],4),round(v['D'],3),v['cam'],round(v['ens'],3),in_dr4(v['t']-SHIFT)) for v in V if v['n']==1 and v['D']>=0.15 and v['D']>=8*SIG[v['cam']] and v['ens'] is not None and abs(v['ens'])<=0.05])
b,W=stat(SHIFT); s=fam[b[2]]
print('joint S_max',round(b[0],2),'P',round(b[1],4),'P-P4[sig]',round((b[1]-P4)/SP4,2),'template b,T14h,k',s['b'],round(s['T14']*24,1),round(s['k'],3),'N visits in windows',len(W))
if MODE=='unblind':
    print('visits in DR4 windows (k, t, dt, D, err, cam, n, ens):')
    for v in V:
        h=in_dr4(v['t'])
        if h: print('  k=%d t=%.4f dt=%+.3f D=%+.4f e=%.3f %s n=%d ens=%+.3f model=%.3f'%(h[0],v['t'],h[1],v['D'],ES(v['cam'],v['n']),v['cam'],v['n'],v['ens'] if v['ens'] is not None else 9,s['tab'][v['cam'][0]](v['t']-(T_EGRESS-s['tau1'])-h[0]*b[1])))
    nul=[]
    for i in range(40):
        f=0.12+0.76*i/39; sh=f*P4
        V0=V; V=[v for v in V if in_dr4(v['t']) is None]; q,_=stat(sh); V=V0; nul.append(q[0])
    print('null S_max over 40 phase shifts: max',round(max(nul),2),'median',round(med(nul),2),' p=',(1+sum(x>=b[0] for x in nul))/41)
# marginal Bayes factor H_A(template,P prior) vs flat
rng=random.Random(20261222); lw=[]
for _ in range(6000):
    s2=rng.choice(fam); P=rng.gauss(P4,SP4); t0=T_EGRESS-s2['tau1']+SHIFT; S=0.0
    for t,D,e,k,bd in W:
        m=s2['tab'][bd](t-t0-k*P)
        if m: S+=(D*D-(D-m)**2)/(e*e)
    lw.append(S/2)
mx=max(lw); print('ln BF(H_A vs flat)=',round(mx+math.log(sum(math.exp(x-mx) for x in lw)/len(lw)),2))
# supporting archives
if MODE=='unblind':
    for nm,rows,sg in (('SWASP',load_swasp(RAW+'/swasp.csv'),0.012),('ASAS3',load_asas3(RAW+'/asas3.dat',2),0.033)):
        rs=baseline(rows,keep); bins=collections.defaultdict(list)
        for r in rows:
            d=rs[(r[3],r[0])]
            if d is not None: bins[(r[3],int(r[0]*24) if nm=='SWASP' else r[0])].append((r[0],d))
        B=[(sum(q[0] for q in v)/len(v),med([q[1] for q in v]),len(v)) for v in bins.values()]
        o=[x[1] for x in B if in_dr4(x[0]) is None]; print(nm,'bins',len(B),'open-bin rsig',round(rsig(o),4),'open max dips',[round(x,3) for x in sorted(o)[-4:]])
        w=[(in_dr4(x[0])[0],round(in_dr4(x[0])[1],2),round(x[1],3),x[2]) for x in sorted(B) if in_dr4(x[0])]
        print('   in-window dips>=0.08:',[x for x in w if x[2]>=0.08],' n in-window',len(w))
    N=[]
    for l in open(RAW+'/neowise.tbl'):
        if l[0]!=' ': continue
        f=l.split()
        try: t=float(f[4]); m=float(f[5]); q=int(f[9]); cc=f[10]
        except ValueError: continue
        if q>0 and cc.startswith('0'): N.append((jd_utc_geo_to_bjd_tdb(t+2400000.5),m))
    N.sort(); g=[[N[0]]]
    for x in N[1:]:
        (g[-1].append(x) if x[0]-g[-1][-1][0]<3 else g.append([x]))
    allm=med([x[1] for x in N]); print('NEOWISE visits (t, dW1, n, win):',[(round(sum(q[0] for q in v)/len(v),2),round(med([q[1] for q in v])-allm,3),len(v),in_dr4(v[len(v)//2][0])) for v in g])
