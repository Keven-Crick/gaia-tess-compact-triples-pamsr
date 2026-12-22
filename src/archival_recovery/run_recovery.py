#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick. SPDX-License-Identifier: Apache-2.0
"""TIC 206461624 archival eclipse recovery, joint fit and V2 prediction (v1.1.0). Pure stdlib.
Replays the frozen unblinding (core/det/tmpl/unblind are byte-identical to the pre-registered hashes), fits the
recovered eclipses with a limb-darkened transit model, and writes a separate V2 prediction."""
import sys, os, re, json, math, hashlib, random, tarfile, subprocess, time, platform, statistics, datetime
from fractions import Fraction
HERE=os.path.dirname(os.path.abspath(__file__))
CODE_DIR=os.path.abspath('inputs') if os.path.exists(os.path.join('inputs','core.py')) else HERE  # job runner stages the frozen modules in inputs/
sys.path.insert(0,CODE_DIR)
PREREG_SHA='ed719bf3b17eff168137b6600518e2e0ebd0e83c735905316b846d261bc834ad'
V1_SHA='5180e16ba064a414151a2b9b6f6aa6cf37214b7391c4941946103700b5199ffe'
T_START=time.time()
def sha(b): return hashlib.sha256(b).hexdigest()
def rd(p):
    with open(p,'rb') as f: return f.read()
class Reject(Exception): pass
def check_sha(b,want,what):
    if sha(b)!=want: raise Reject(what+' sha256 mismatch')
    return True
A=dict(a.split('=',1) for a in sys.argv[1:]); MODE=A.get('mode','full'); OUT=A.get('out','result.json'); VIS=A.get('visuals_dir','visuals')
if A.get('isa_expect') and platform.machine()!=A['isa_expect']: raise SystemExit('ISA mismatch')
tarb=rd(A['in_tar']); check_sha(tarb,A['in_tar_sha256'],'input tar')
WORK=os.path.abspath(A.get('work','work_recovery')); os.makedirs(WORK,exist_ok=True)
with tarfile.open(A['in_tar']) as t:
    for m in t.getmembers():
        if not m.isfile() or m.name.startswith('/') or '..' in m.name: raise SystemExit('bad tar member')
        p=os.path.join(WORK,m.name); os.makedirs(os.path.dirname(p),exist_ok=True)
        with open(p,'wb') as f: f.write(t.extractfile(m).read())
PRE=rd(os.path.join(WORK,'PRE_REG_ARCHIVAL_RECOVERY.json')); check_sha(PRE,PREREG_SHA,'prereg'); PJ=json.loads(PRE)
def check_frozen(code,inputs):
    for f,h in PJ['frozen_code_sha256'].items(): check_sha(code(f),h,'frozen code '+f)
    for f,h in PJ['frozen_input_sha256'].items(): check_sha(inputs(f),h,'frozen input '+f)
check_frozen(lambda f:rd(os.path.join(CODE_DIR,f)),lambda f:rd(os.path.join(WORK,f)))
V1B=rd(os.path.join(WORK,'PRE_REGISTERED_PREDICTION_TIC206461624.json')); check_sha(V1B,V1_SHA,'sealed V1 prediction'); V1=json.loads(V1B)
import core, det, tmpl
from core import *; from det import *
R=lambda x,n=6: (round(x,n)+0.0) if isinstance(x,float) else x
SIG=PJ['sigma_camera_open_data']
ES=lambda c,n: round(math.hypot(max(0.012,1.3*SIG[c]), 0.012 if n<2 else 0.0),9)
RES={'schema':'tic206461624_archival_recovery_v1_1_0','release':'gaia-tess-compact-triples-pamsr','priority_status':'Priority is unassessed','prereg_sha256':PREREG_SHA,'input_tar_sha256':A['in_tar_sha256']}
# ---------------------------------------------------------------- 1. frozen replay
if MODE=='full':
    q=subprocess.run([sys.executable,'-B','-E','-s','-S',os.path.join(CODE_DIR,'unblind.py'),WORK,'unblind',os.path.join(WORK,'PRE_REG_ARCHIVAL_RECOVERY.json'),PREREG_SHA],capture_output=True,text=True)
    if q.returncode: raise SystemExit('frozen unblind failed: '+q.stderr[-800:])
    L=q.stdout.split('\n'); RES['frozen_replay']=dict(candidate_lines=sum(l.startswith("   {'t'") for l in L),joint=[l for l in L if l.startswith('joint S_max')][0],null=[l for l in L if l.startswith('null S_max')][0],lnBF=[l for l in L if l.startswith('ln BF')][0])
if MODE=='full':
    FR=RES['frozen_replay']; mj=re.match(r'joint S_max (-?[0-9.]+) P ',FR['joint']); mn=re.match(r'null S_max over 40 phase shifts: max (-?[0-9.]+) median ',FR['null'])
    if not (mj and mn): raise SystemExit('unexpected frozen replay output')
    FR['S_max']=float(mj.group(1)); FR['null_S_max']=float(mn.group(1))
T=load_asassn(WORK+'/v3/target_lc.csv'); C=[load_asassn(WORK+'/v3/comp_%s.csv'%c) for c in COMPS]
KEEP=lambda t:in_dr4(t) is None
V=visit_table(diff_asassn(T,C,KEEP)); CS=[v for v in V if cand(v,SIG)]
SING=[v for v in V if v['n']==1 and v['D']>=0.15 and v['D']>=8*SIG[v['cam']] and v['ens'] is not None and abs(v['ens'])<=0.05]
ev=[]
for v in sorted(CS+SING,key=lambda v:v['t']):
    k,dt=in_dr4(v['t']) or (None,None)
    c,h=win_tr(k) if k is not None else (0,0)
    inside=Fraction(c)-Fraction(h)<=Fraction(v['t'])<=Fraction(c)+Fraction(h) if k is not None else False
    ev.append(dict(k=k,bjd_tdb=R(v['t'],5),dip_mag=R(v['D'],4),min_exposure_dip=R(v['dmin'],4),n_exposures=v['n'],camera=v['cam'],comparison_stars_mag=R(v['ens'],4),sigma_visit=R(ES(v['cam'],v['n']),4),grade='confirmed' if v['n']>=2 else 'supporting single exposure',inside_prereg_window_exact_fraction=inside))
RES['recovered']=ev; RES['n_visits_total']=len(V); RES['candidates_outside_windows']=sum(1 for e in ev if e['k'] is None)
# ---------------------------------------------------------------- 2. joint fit
G=list(csv.DictReader(open(WORK+'/dr4_EPOCH_PHOTOMETRY')))
def gband(b):
    x=[(tcb_to_tdb(2455197.5+float(r[b+'_obs_time'])),float(r[b+'_mag'])) for r in G if r[b+'_mag'] not in('','null','NaN','nan')]
    base=med([m for t,m in x if abs(t-T_EGRESS)>2]); return [(t,round(m-base,6)) for t,m in x if abs(t-T_EGRESS)<1]
LDS={'g':(0.55,0.20),'V':(0.45,0.24),'G':(0.38,0.24),'B':(0.50,0.20),'R':(0.29,0.25)}
K0,DK,NK=0.38,0.01,25; DZ=0.01; NZ=164
def build(ld,nr):
    old=tmpl.NR; tmpl.NR=nr; out=[]
    for i in range(NK):
        k=K0+i*DK; out.append([round(tmpl.loss(j*DZ,k,ld),9) for j in range(NZ+1)])
    tmpl.NR=old; return out
NRT=240 if MODE=='full' else 60
def tables(du): return {b:build((u[0]+du,u[1]),NRT) for b,u in LDS.items()}
def look(tb,z,k):
    if z>=NZ*DZ: return 0.0
    a=(k-K0)/DK; i=int(a); i=NK-2 if i>NK-2 else i; f=a-i; b=z/DZ; j=int(b); g=b-j; p,q=tb[i],tb[i+1]
    return (1-f)*((1-g)*p[j]+g*p[j+1])+f*((1-g)*q[j]+g*q[j+1])
KREF=8
def mag_from_loss(x):  # -2.5 log10(1-x), series-free: use math.log10 then round for cross-ISA stability
    return round(-2.5*math.log10(1-x),9) if x>0 else 0.0
DAT=[(v['t'],v['D'],ES(v['cam'],v['n']),v['cam'][0],in_dr4(v['t'])[0]) for v in V if in_dr4(v['t'])]
for b,s,c in (('g',0.004,'G'),('bp',0.006,'B'),('rp',0.006,'R')): DAT+=[(t,m,s,c,0) for t,m in gband(b)]
LO=(-9e9,214.6,0.30,0.0,0.20); HI=(9e9,215.6,0.70,0.90,1.20)
# sampled: T_mid(k=8), P, q=k*sqrt(I(b)) (depth-like), w=b^2, T50 (time between limb crossings of the companion centre).
# Prior: uniform in T_mid, q, b and T50; the -ln(w)/2 term turns uniform-in-w into uniform-in-b. P has the DR4 Gaussian prior.
def surf(w): m=1-math.sqrt(1-w); return 1-0.38*m-0.24*m*m
def phys(th):
    k=th[2]/math.sqrt(surf(th[3])); b=math.sqrt(th[3]); return th[0],th[1],k,b,th[4]*math.sqrt(((1+k)**2-th[3])/(1-th[3]))
def lnp(th,TB):
    T0,P,q0,w,T50=th
    for x,l,h in zip(th,LO,HI):
        if not l<x<h: return -1e300
    k=q0/math.sqrt(surf(w)); q=1-w
    if not K0<=k<=K0+(NK-1)*DK: return -1e300
    T14=T50*math.sqrt(((1+k)*(1+k)-w)/q); W2=T50*T50; s=((P-P4)/SP4)**2
    for t,D,e,c,kk in DAT:
        x=t-T0-(kk-KREF)*P
        if -T14<x+x<T14:
            m=mag_from_loss(look(TB[c],math.sqrt(w+4*x*x*q/W2),k))
        else: m=0.0
        r=(D-m)/e; s+=r*r
    return -0.5*s-round(0.5*math.log(w),9)
def chain(seed,n_warm,n_keep,thin,TB,start,spread):
    rng=random.Random(seed); g=lambda s: round(rng.gauss(0,1),9)*s
    x=[a+g(s) for a,s in zip(start,spread)]; lp=lnp(x,TB)
    while lp<-1e299: x=[a+g(s) for a,s in zip(start,spread)]; lp=lnp(x,TB)
    d=5; Lc=[[spread[i]*0.3 if i==j else 0.0 for j in range(d)] for i in range(d)]; hist=[]; out=[]; acc=0; sc=1.0; aw=0
    for it in range(n_warm+n_keep):
        z=[g(1.0) for _ in range(d)]; y=[x[i]+sc*sum(Lc[i][j]*z[j] for j in range(i+1)) for i in range(d)]
        l=lnp(y,TB); u=round(math.log(1-rng.random()),9)
        if l-lp>u: x,lp=y,l; acc+=it>=n_warm; aw+=1
        if it<n_warm:
            hist.append(x)
            if (it+1)%250==0:
                rate=aw/250; aw=0; sc=max(0.05,min(3.0,sc*(1.25 if rate>0.32 else 0.8 if rate<0.18 else 1.0)))
                h=hist[len(hist)//2:]; h=[[r[0],r[1],r[2],r[3],r[4]] for r in h]; mu=[sum(r[i] for r in h)/len(h) for i in range(d)]
                cv=[[sum((r[i]-mu[i])*(r[j]-mu[j]) for r in h)/len(h)*(2.38**2/d)+(1e-14 if i==j else 0) for j in range(d)] for i in range(d)]
                Q=[[0.0]*d for _ in range(d)]; ok=True
                for i in range(d):
                    for j in range(i+1):
                        s=cv[i][j]-sum(Q[i][m]*Q[j][m] for m in range(j))
                        if i==j:
                            if s<=0: ok=False; break
                            Q[i][i]=math.sqrt(s)
                        else: Q[i][j]=s/Q[j][j]
                    if not ok: break
                if ok and it>=999:
                    if Lc[0][1:]==[0.0]*4 and it==999: sc=1.0
                    Lc=Q
        elif (it-n_warm)%thin==0: out.append(phys(x)+(lp+round(0.5*math.log(x[3]),9),))
    return out,acc/n_keep
ND=statistics.NormalDist()
def _rank_z(ch):
    f=sorted((v,i,j) for i,c in enumerate(ch) for j,v in enumerate(c)); S=len(f); z=[[0.0]*len(c) for c in ch]; a=0
    while a<S:
        b=a
        while b+1<S and f[b+1][0]==f[a][0]: b+=1
        r=0.5*(a+b)+1; q=ND.inv_cdf((r-0.375)/(S+0.25))
        for m in range(a,b+1): z[f[m][1]][f[m][2]]=q
        a=b+1
    return z
def _split(ch): 
    o=[]
    for c in ch: h=len(c)//2; o+= [c[:h],c[-h:]]
    return o
def _rhat(ch):
    n=len(ch[0]); m=len(ch); mu=[sum(c)/n for c in ch]; g=sum(mu)/m
    B=n*sum((x-g)**2 for x in mu)/(m-1); W=sum(sum((v-x)**2 for v in c)/(n-1) for c,x in zip(ch,mu))/m
    return math.sqrt(((n-1)/n*W+B/n)/W) if W>0 else float('inf')
def rhat_rank(ch):
    s=_split(ch); a=_rhat(_rank_z(s)); md=med([v for c in s for v in c]); return max(a,_rhat(_rank_z([[abs(v-md) for v in c] for c in s])))
def _ess(ch):
    n=len(ch[0]); m=len(ch); mu=[sum(c)/n for c in ch]; dv=[[v-x for v in c] for c,x in zip(ch,mu)]
    ac=lambda t:[sum(d[i]*d[i+t] for i in range(n-t))/n for d in dv]
    a0=ac(0); W=sum(a0)/m*n/(n-1); g=sum(mu)/m; vp=W*(n-1)/n+(sum((x-g)**2 for x in mu)/(m-1) if m>1 else 0)
    if vp<=0: return 0.0
    rho=lambda t:1-(W-sum(ac(t))/m*n/(n-1))/vp
    tau=0.0; prev=1e9; t=0
    while t+1<min(n,400):
        p=(1.0 if t==0 else rho(t))+rho(t+1)
        if p<0: break
        p=min(p,prev); prev=p; tau+=2*p; t+=2
    return m*n/max(tau-1,1/math.log10(m*n))
def ess_bulk(ch): return _ess(_rank_z(_split(ch)))
def ess_tail(ch):
    s=_split(ch); f=sorted(v for c in s for v in c); o=[]
    for q in (0.05,0.95):
        c0=f[int(q*(len(f)-1))]; o.append(_ess([[1.0 if v<=c0 else 0.0 for v in c] for c in s]))
    return min(o)
NAMES=('T_mid_k8','P','radius_ratio','impact','T14')
def gate(chs):
    d={}
    for i,n in enumerate(NAMES):
        x=[[r[i] for r in c] for c in chs]; d[n]=dict(rhat=R(rhat_rank(x),4),ess_bulk=R(ess_bulk(x),0),ess_tail=R(ess_tail(x),0))
    ok=all(v['rhat']<1.01 and v['ess_bulk']>=400 and v['ess_tail']>=400 for v in d.values()); return ok,d
NW,NKp,TH=((12000,600000,150) if MODE=='full' else (1500,3000,10))
START=(T_EGRESS-0.07+KREF*215.1098,215.1098,0.450,0.15,0.60); SPR=(0.03,0.004,0.008,0.08,0.02)
def summ(x):
    s=sorted(x); n=len(s); q=lambda p:s[min(n-1,int(p*n))]; m=sum(s)/n
    return dict(mean=m,sd=math.sqrt(sum((v-m)**2 for v in s)/(n-1)),q16=q(.16),q50=q(.5),q84=q(.84),q025=q(.025),q975=q(.975))
def run(du,seed,nw,nk,th):
    TB=tables(du); c=[chain(seed+i,nw,nk,th,TB,START,SPR) for i in range(4)]; return TB,[x[0] for x in c],[x[1] for x in c]
TB0,CH,ACC=run(0.0,20261222,NW,NKp,TH); GOK,GD=gate(CH); print('convergence',GOK,json.dumps(GD),'acceptance',ACC,flush=True); PO=[r for c in CH for r in c]
BEST=max(PO,key=lambda r:r[5]); chi2=-2*BEST[5]-((BEST[1]-P4)/SP4)**2
SYS={}
for du in (-0.10,0.10):
    _,c,_a=run(du,777,NW//2,NKp//4,TH); p=[r for x in c for r in x]
    SYS['u1%+.2f'%du]=dict(dP=R(sum(r[1] for r in p)/len(p)-sum(r[1] for r in PO)/len(PO),5),dT17=R(sum(r[0]+9*r[1] for r in p)/len(p)-sum(r[0]+9*r[1] for r in PO)/len(PO),4),dT14_h=R((sum(r[4] for r in p)/len(p)-sum(r[4] for r in PO)/len(PO))*24,2))
def model(t,k_,c,th=BEST,TB=TB0):
    T0,P,k,b,T14=th[:5]; x=t-T0-(k_-KREF)*P
    return mag_from_loss(look(TB[c],math.sqrt(b*b+4*x*x*((1+k)**2-b*b)/T14**2),k)) if abs(2*x)<T14 else 0.0
RSD=[(D-model(t,kk,c))/e for t,D,e,c,kk in DAT]
FIT=dict(parameters={n:{a:R(v,6) for a,v in summ([r[i] for r in PO]).items()} for i,n in enumerate(NAMES)},diagnostics=GD,gate_pass=GOK,acceptance=[R(a,3) for a in ACC],n_draws=len(PO),chi2_best=R(chi2,2),n_data=len(DAT),n_par=5,max_abs_resid_sigma=R(max(abs(x) for x in RSD),2),limb_darkening_shift=SYS)
Pm=sum(r[1] for r in PO)/len(PO); Ps=FIT['parameters']['P']['sd']
FIT['period_vs_gaia_dr4_sigma']=R((Pm-P4)/SP4,3); FIT['period_vs_gaia_dr3_sigma']=R((Pm-P3)/SP3,3)
rvo=list(csv.DictReader(open(WORK+'/dr4_rvs_two_body_orbit.csv')))[0]
FIT['period_vs_gaia_dr4_rv_only_orbit']=dict(P_d_tcb=R(float(rvo['period']),4),err=R(float(rvo['period_error']),4),tension_sigma=R((Pm-float(rvo['period']))/float(rvo['period_error']),2),note='The RV-only DR4 orbit disagrees with the eclipse period; the combined astrometry+RV DR4 orbit agrees.')
# physical radii from the DR4 orbit speed at the companion-in-front conjunction
no=list(csv.DictReader(open(WORK+'/dr4_nss_two_body_orbit.csv')))[0]; ms=list(csv.DictReader(open(WORK+'/dr4_nss_masses.csv')))[0]
ec,wd=float(no['eccentricity']),math.radians(float(no['arg_periastron'])); M1,M2=float(ms['m1']),float(ms['m2'])
aR=((M1+M2)*(Pm/365.25)**2)**(1/3)*215.032; nuT=math.pi/2-wd; rT=aR*(1-ec*ec)/(1+ec*math.cos(nuT)); vT=2*math.pi*aR/(Pm*math.sqrt(1-ec*ec))*(1+ec*math.cos(nuT))
r1=[vT*r[4]/(2*math.sqrt((1+r[2])**2-r[3]**2)) for r in PO]; r2=[a*r[2] for a,r in zip(r1,PO)]; inc=[math.degrees(math.acos(r[3]*a/rT)) for a,r in zip(r1,PO)]
FIT['derived']=dict(R1_Rsun={a:R(v,3) for a,v in summ(r1).items()},R2_Rsun={a:R(v,3) for a,v in summ(r2).items()},inclination_deg={a:R(v,3) for a,v in summ(inc).items()},inputs='DR4 M1=%.3f M2=%.3f e=%.4f omega=%.2f held fixed; their errors are not propagated into the radii'%(M1,M2,ec,math.degrees(wd)))
# orbit-only conjunction, independent of all eclipses
def orbit_conj(P,e,tp,w,near):
    n=math.pi/2-w; E=2*math.atan2(math.sqrt(1-e)*math.sin(n/2),math.sqrt(1+e)*math.cos(n/2)); t=2457936.875+tp+(E-e*math.sin(E))*P/(2*math.pi); t+=round((near-t)/P)*P; return tcb_to_tdb(t)
g0=(float(no['period']),ec,float(no['t_periastron']),wd); ge=(float(no['period_error']),float(no['eccentricity_error']),float(no['t_periastron_error']),math.radians(float(no['arg_periastron_error'])))
oc=orbit_conj(*g0,T_EGRESS); cc=[float(x) for x in no['correlations'].strip('()').split(',')]
ORD=('ra','dec','parallax','pmra','pmdec','semi_major_axis','arg_periastron','pos_ascending_node','inclination','semi_amplitude_primary','center_of_mass_velocity','eccentricity','period','t_periastron')
def corr(a,b): i,j=sorted((ORD.index(a),ORD.index(b))); return 1.0 if i==j else cc[j*(j-1)//2+i]
nm=('period','eccentricity','t_periastron','arg_periastron'); st=(1e-3,1e-4,1e-2,1e-4); gr=[]
for i in range(4):
    u=list(g0); v=list(g0); u[i]+=st[i]; v[i]-=st[i]; gr.append((orbit_conj(*u,T_EGRESS)-orbit_conj(*v,T_EGRESS))/(2*st[i]))
ocs=math.sqrt(sum(gr[i]*gr[j]*ge[i]*ge[j]*corr(nm[i],nm[j]) for i in range(4) for j in range(4)))
T17e=sum(r[0]-KREF*r[1] for r in PO)/len(PO)
FIT['gaia_orbit_only_check']=dict(conjunction_bjd_tdb=R(oc,3),sigma_d=R(ocs,3),fitted_2017_mid_eclipse=R(T17e,4),difference_d=R(oc-T17e,3),corr_tperi_omega=R(corr('t_periastron','arg_periastron'),4),note='Linear propagation of the DR4 covariance of P, e, t_periastron and omega (order from the DR4 datamodel). Uses no eclipse. Known before the freeze.')
RES['joint_fit']=FIT
# ---------------------------------------------------------------- 3. independent archive tests of the fitted ephemeris
def bandrows(rows):
    b=baseline(rows,KEEP); return [(r[0],b[(r[3],r[0])]) for r in rows if b[(r[3],r[0])] is not None]
as3=bandrows(load_asas3(WORK+'/asas3.dat',2)); s3=rsig([d for t,d in as3 if KEEP(t)])
hit=[]; d0=d1=0.0
for t,d in as3:
    k=round((t-T17e)/Pm); m=model(t,k,'V')
    if m>0.05: hit.append(dict(k=k,bjd_tdb=R(t,4),observed=R(d,3),predicted=R(m,3))); d0+=min((d/s3)**2,25); d1+=min(((d-m)/s3)**2,25)
al=sum(1 for t,d in as3 if d>=0.10)/len(as3)
RES['asas3_1999_2009_test']=dict(scatter_mag=R(s3,4),epochs_predicted_in_eclipse=hit,capped_chi2_no_eclipse=R(d0,2),capped_chi2_fitted_ephemeris=R(d1,2),fraction_of_all_points_with_dip_ge_0p10=R(al,4),note='Single exposures, no comparison stars; supporting only. Not used in the fit.')
sw=bandrows(load_swasp(WORK+'/swasp.csv')); RES['swasp_test']=dict(points_predicted_in_eclipse=sum(1 for t,d in sw if model(t,round((t-T17e)/Pm),'V')>0.05),n_points=len(sw))
tess=[(float(r['bjd']),float(r['flux'])) for r in csv.DictReader(l for l in open(WORK+'/v3/tess_all.csv') if l[0]!='#') if r.get('quality')=='0'] if MODE=='full' else []
if tess:
    m=med([f for _,f in tess]); bins=collections.defaultdict(list)
    for t,f in tess: bins[int(t*4)].append(f/m)
    bb=[med(x) for x in bins.values() if len(x)>=20]; RES['tess_s106']=dict(n=len(tess),first=R(min(tess)[0],3),last=R(max(tess)[0],3),six_hour_bin_min_max=[R(min(bb),4),R(max(bb),4)],predicted_mid_eclipse_k16=R(T17e+16*Pm,3),note='S106 ends before the k=16 eclipse, so a flat curve is expected.')
# competing shorter periods P/n and the Gaia/VSX period: visits that would be in eclipse but are flat
def contra(P): 
    n=0
    for v in V:
        x=v['t']-T17e; x-=round(x/P)*P
        if abs(x)<0.35*BEST[4] and v['D']<0.05 and v['n']>=2: n+=1
    return n
RES['shorter_period_exclusion']=dict(rule='count of >=2-exposure visits within 0.35 T14 of a predicted mid-eclipse that show D<0.05 mag',fitted_period=contra(Pm),gaia_dr3_vsx_23p635d=contra(23.635),submultiples={str(n):contra(Pm/n) for n in range(2,31)})
# ---------------------------------------------------------------- 4. V2 prediction
def geo_utc(j):
    x=j
    for _ in range(4): x=j-roemer_d(x)-69.184/86400
    return x
def iso(j):
    d=datetime.datetime(2000,1,1,12)+datetime.timedelta(days=round((j-2451545.0)*1440)/1440); return d.strftime('%Y-%m-%dT%H:%MZ')
sysT=max(abs(v['dT17']) for v in SYS.values()); ecl=[]
for k in range(17,23):
    mid=[r[0]+(k-KREF)*r[1] for r in PO]; s=summ(mid); sg=math.hypot(s['sd'],sysT,0.01)
    h=summ([r[4]/2 for r in PO]); ing=summ([r[4]/2*math.sqrt(max(0,((1-r[2])**2-r[3]**2)/((1+r[2])**2-r[3]**2))) for r in PO])
    ecl.append(dict(k=k,mid_bjd_tdb=R(s['mean'],3),sigma_d=R(sg,3),mid_geocentric_utc=iso(geo_utc(s['mean'])),mid_1sigma_utc=[iso(geo_utc(s['mean']-sg)),iso(geo_utc(s['mean']+sg))],mid_3sigma_utc=[iso(geo_utc(s['mean']-3*sg)),iso(geo_utc(s['mean']+3*sg))],first_contact_utc=iso(geo_utc(s['mean']-h['mean'])),full_depth_start_utc=iso(geo_utc(s['mean']-ing['mean'])),full_depth_end_utc=iso(geo_utc(s['mean']+ing['mean'])),last_contact_utc=iso(geo_utc(s['mean']+h['mean']))))
v1ap=[w for w in V1['prediction_set_A_outer_orbit_eclipse']['apastron_conjunction_windows_2026_2029'] if w['cycle_k_since_2017_04_14']==17][0]
dep=[-2.5*math.log10(1-look(TB0['g'],r[3],r[2])) for r in PO[::7]]
V2=dict(schema='tic206461624_preregistered_prediction_v2',target='TIC 206461624 / Gaia DR3 and DR4 6818802263675415680',supersedes=None,relation_to_v1='Separate document. V1 (sha256 '+V1_SHA+') stays unchanged and is not withdrawn; the V2 April 2027 mid-eclipse is inside its 1-sigma window.',
 private_hold=True,priority_status='Priority is unassessed',basis='Eclipses recovered in ASAS-SN at k=1,2,4,9,12,16 under pre-registration '+PREREG_SHA+' plus the 2017-04-14 Gaia pair',
 ephemeris=dict(mid_eclipse_bjd_tdb_k0=R(T17e,4),period_d_tdb=R(Pm,5),period_sigma_d=R(Ps,5)),eclipses=ecl,expected=dict(depth_mag_ASASSN_g=R(sum(dep)/len(dep),3),depth_sigma=R(math.hypot(summ(dep)['sd'],0.02),3),total_duration_h=R(FIT['parameters']['T14']['mean']*24,1),duration_sigma_h=R(math.hypot(FIT['parameters']['T14']['sd']*24,max(abs(v['dT14_h']) for v in SYS.values())),1)),
 falsifier='Photometry good to 0.03 mag covering the 3-sigma mid-eclipse interval at the predicted full-depth time and showing no dip of at least 0.20 mag falsifies this ephemeris.',
 v1_comparison=dict(v1_mid_bjd=v1ap['bjd_mid'],v1_sigma_d=v1ap['sigma_1sig_d'],shift_d=R(ecl[0]['mid_bjd_tdb']-v1ap['bjd_mid'],2),shift_in_v1_sigma=R((ecl[0]['mid_bjd_tdb']-v1ap['bjd_mid'])/v1ap['sigma_1sig_d'],2)),
 time_scale='mid_bjd_tdb is BJD_TDB. UTC values are geocentric (Earth light-travel removed) and assume TT-UTC=69.184 s, i.e. no new leap second.')
V2B=(json.dumps(V2,indent=1,sort_keys=True)+'\n').encode(); RES['V2']=dict(sha256=sha(V2B),first=ecl[0],expected=V2['expected'],v1_comparison=V2['v1_comparison'])
# ---------------------------------------------------------------- 5. fail-closed controls
CT={}
def rejects(f):
    try: f()
    except Reject: return True
    return False
flip=lambda b:b[:100]+bytes([b[100]^1])+b[101:]
CT['C1_prereg_tamper_rejected']=rejects(lambda:check_sha(flip(PRE),PREREG_SHA,'x')) and check_sha(PRE,PREREG_SHA,'x')
CT['C2_input_tar_tamper_rejected']=rejects(lambda:check_sha(flip(tarb),A['in_tar_sha256'],'x'))
CT['C3_frozen_code_edit_rejected']=rejects(lambda:check_frozen(lambda f:rd(os.path.join(CODE_DIR,f)).replace(b'TH=0.10',b'TH=0.05'),lambda f:rd(os.path.join(WORK,f))))
To=[r for r in T if not blinded(r[0])]; Co=[[r for r in c if not blinded(r[0])] for c in C]
def cands(TT,CC,keep): return [v for v in visit_table(diff_asassn(TT,CC,keep)) if cand(v,SIG)]
sf=0.31*P4; kp=lambda t:in_dr4(t-sf) is None
def inj(t,sg=1): return sg*model(t-sf,round((t-sf-T17e)/Pm),'g')
i1=cands([(r[0],r[1]+inj(r[0]))+r[2:] for r in To],Co,kp); i0=cands(To,Co,kp)
CT['C4_injection_recovered_null_silent']=len(i1)>=3 and len(i0)==0 and all(in_dr4(v['t']-sf) for v in i1); RES['control_C4']=dict(injected_found=len(i1),null_found=len(i0))
tgt=[v for v in visit_table(diff_asassn(To,Co,kp)) if v['n']>=3 and in_dr4(v['t']) is None][:200]; ts=[v['t'] for v in tgt]
idx={r[4]:i for i,r in enumerate(To)}; spk=list(To); used=0
for v in tgt:
    j=min(range(len(To)),key=lambda j:abs(To[j][0]-v['t'])+(0 if To[j][3]==v['cam'] else 9)); spk[j]=(To[j][0],To[j][1]+0.30)+To[j][2:]; used+=1
CT['C5_single_exposure_spike_vetoed']=used>=100 and len(cands(spk,Co,kp))==0
jt=[v['t'] for v in visit_table(diff_asassn(To,Co,kp)) if v['n']>=2 and v['soft']<v['n'] and 20<abs(((v['t']-T17e)/Pm+0.5)%1-0.5)*Pm][::40][:12]
band=lambda rows:[(r[0],r[1]+(0.30 if any(abs(r[0]-t)<0.03 for t in jt) else 0))+r[2:] for r in rows]
c6b=len(cands(band(To),[band(c) for c in Co],kp)); c6a=len(cands(band(To),Co,kp)); RES['control_C6']=dict(jumps=len(jt),target_only_found=c6a,shared_jump_found=c6b)
CT['C6_zero_point_jump_vetoed']=len(jt)>=8 and c6b==0 and c6a>=len(jt)-2
aud=((2457857.61,-247.73),(2461503.5,-292.95),(2461625.0,489.60)); f=list(csv.DictReader(l for l in open(WORK+'/v3/target_lc_full.csv') if l[0]!='#'))
dl=[(float(r['bjd'])-jd_utc_geo_to_bjd_tdb(float(r['jd'])))*86400 for r in f]; nor=[(float(r['bjd'])-float(r['jd']))*86400-69.184 for r in f]
okclk=lambda x:max(abs(v) for v in x)<5
CT['C7_clock_exact_and_wrong_clock_rejected']=all(abs(roemer_d(j)*86400-s)<3 for j,s in aud) and abs((2457857.610725-tcb_to_tdb(2457857.610725))*86400-19.71)<0.01 and okclk(dl) and not okclk(nor); RES['asassn_clock_check_s']=dict(max_abs_difference=R(max(abs(v) for v in dl),2),max_abs_if_earth_term_omitted=R(max(abs(v) for v in nor),0),n=len(dl))
bad=[[(r[0]+0.02*i,)+r[1:] for r in c] for i,c in enumerate(CH)]
CT['C8_unconverged_chains_rejected']=GOK and not gate(bad)[0] if MODE=='full' else not gate(bad)[0]
def chi(P): return sum(((D-model(t,kk,c,(BEST[0],P)+BEST[2:]))/e)**2 for t,D,e,c,kk in DAT)
CT['C9_wrong_period_rejected']=min(chi(Pm+d) for d in (-0.05,0.05,-0.2,0.2))>chi(BEST[1])+200
fx=lambda j:Fraction(j)-Fraction('1.550519768e-8')*(Fraction(j)-Fraction('2443144.5003725'))-Fraction('6.55e-5')/86400
CT['C10_exact_fraction_intervals']=all(abs(Fraction(tcb_to_tdb(j))-fx(j))<Fraction(1,10**8) for j in (2456981.25,2457857.610725,2458830.75)) and all(e['inside_prereg_window_exact_fraction'] for e in ev) and not (Fraction(ev[0]['bjd_tdb'])+30-Fraction(win_tr(1)[0])<=Fraction(win_tr(1)[1]))
CT['C11_sealed_v1_untouched_and_v2_distinct']=sha(V1B)==V1_SHA and sha(V2B)!=V1_SHA and rejects(lambda:check_sha(flip(V1B),V1_SHA,'x'))
RES['controls']=CT
br1=len(CS)>=1 and all(in_dr4(v['t']) for v in CS) and max(abs(x) for x in RSD)<=5
if MODE=='full': br1=br1 and FR['S_max']>=50 and FR['null_S_max']<FR['S_max'] and GOK
RES['branch']='BRANCH_1_ECLIPSES_RECOVERED' if br1 else 'BRANCH_3_MIXED'
# ---------------------------------------------------------------- 6. visuals (deterministic SVG)
os.makedirs(VIS,exist_ok=True); H={}
def save(n,b):
    b=b if isinstance(b,bytes) else b.encode(); open(os.path.join(VIS,n),'wb').write(b); H[n]=sha(b)
def panel(x0,y0,w,h,xr,yr,title,xl,yl,xt,yt):
    X=lambda v:x0+(v-xr[0])/(xr[1]-xr[0])*w; Y=lambda v:y0+(v-yr[0])/(yr[1]-yr[0])*h
    o=['<rect x="%d" y="%d" width="%d" height="%d" fill="#fff" stroke="#444"/>'%(x0,y0,w,h),'<text x="%d" y="%d" font-size="14" font-weight="600">%s</text>'%(x0,y0-8,title)]
    for v,s in xt: o.append('<path d="M%.1f %dv5" stroke="#444"/><text x="%.1f" y="%d" font-size="11" text-anchor="middle">%s</text>'%(X(v),y0+h,X(v),y0+h+18,s))
    for v,s in yt: o.append('<path d="M%d %.1fh-5" stroke="#444"/><text x="%d" y="%.1f" font-size="11" text-anchor="end">%s</text>'%(x0,Y(v),x0-8,Y(v)+4,s))
    o.append('<text x="%d" y="%d" font-size="12" text-anchor="middle">%s</text>'%(x0+w//2,y0+h+36,xl))
    if yl: o.append('<text transform="translate(%d,%d) rotate(-90)" font-size="12" text-anchor="middle">%s</text>'%(x0-46,y0+h//2,yl))
    return X,Y,o
def svg(w,h,o): return '<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" font-family="sans-serif" fill="#222"><rect width="%d" height="%d" fill="#f7f7f5"/>%s</svg>\n'%(w,h,w,h,'\n'.join(o))
COL={0:'#111',1:'#c0392b',2:'#e67e22',4:'#1e8449',9:'#2471a3',12:'#7d3c98',16:'#d4ac0d'}
X,Y,o=panel(80,40,760,380,(-36,36),(-0.05,0.40),'Seven eclipses folded on one period, P = %.4f d'%Pm,'Hours from mid-eclipse','Dimming (mag)',[(h,str(h)) for h in range(-36,37,12)],[(y/10,'%.1f'%(y/10)) for y in range(0,5)])
pts=[(h/4,-2.5*math.log10(1-look(TB0['g'],math.hypot(BEST[3],2*h/96/BEST[4]*math.sqrt((1+BEST[2])**2-BEST[3]**2)),BEST[2])) if abs(2*h/96)<BEST[4] else 0) for h in range(-144,145)]
o.append('<path d="M'+'L'.join('%.1f %.1f'%(X(a),Y(b)) for a,b in pts)+'" fill="none" stroke="#999" stroke-width="2"/>')
for t,D,e,c,kk in DAT:
    x=(t-BEST[0]-(kk-KREF)*BEST[1])*24
    if abs(x)<=36: q=COL.get(kk,'#bbb'); o.append('<path d="M%.1f %.1fV%.1f" stroke="%s"/><circle cx="%.1f" cy="%.1f" r="4" fill="%s"/>'%(X(x),Y(D-e),Y(D+e),q,X(x),Y(D),q))
for i,k in enumerate(COL): o.append('<circle cx="870" cy="%d" r="5" fill="%s"/><text x="882" y="%d" font-size="12">%s</text>'%(60+22*i,COL[k],64+22*i,'Gaia 2017' if k==0 else 'k=%d'%k))
save('fig1_folded_eclipse.svg',svg(980,480,o))
o=[]; ks=[1,2,4,9,12,13,14,16]
for i,k in enumerate(ks):
    x0,y0=70+(i%4)*290,50+(i//4)*250; m=T17e+k*Pm; X,Y,p=panel(x0,y0,220,150,(-4,4),(-0.08,0.38),'k=%d, %s'%(k,iso(geo_utc(m))[:10]),'Days from fitted mid-eclipse','',[(d,str(d)) for d in (-4,-2,0,2,4)],[(0,'0'),(.15,'0.15'),(.3,'0.30')]); o+=p
    for t,D,e,c,kk in DAT:
        if kk==k and abs(t-m)<=4: q='#c0392b' if D>=0.1 else '#2471a3'; o.append('<path d="M%.1f %.1fV%.1f" stroke="%s"/><circle cx="%.1f" cy="%.1f" r="3.5" fill="%s"/>'%(X(t-m),Y(D-e),Y(D+e),q,X(t-m),Y(D),q))
save('fig2_windows.svg',svg(1230,540,o))
cp=PJ['injection_completeness']['asassn_dr4_prior']; fk={e['k'] for e in ev}
X,Y,o=panel(80,40,760,300,(0,17),(1.0,0.0),'Chance of catching each eclipse (fixed before unblinding); red = caught, dot = single exposure','Cycle k since April 2017','Completeness',[(k,str(k)) for k in range(1,17)],[(y/4,'%.2f'%(y/4)) for y in range(5)])
for k in range(1,17): v=cp.get(str(k),0.0); o.append('<rect x="%.1f" y="%.1f" width="30" height="%.1f" fill="%s"/>'%(X(k)-15,Y(v),Y(0)-Y(v),'#c0392b' if k in fk else '#a9bcd0')); o+=['<circle cx="%.1f" cy="%.1f" r="5" fill="#c0392b"/>'%(X(k),Y(0)-8)] if k in fk and v==0 else []
save('fig3_completeness.svg',svg(900,400,o))
t0=ecl[0]['mid_bjd_tdb']; X,Y,o=panel(150,40,700,200,(-30,30),(0,3),'April 2027 eclipse: prediction width','Days from V2 mid-eclipse (%s)'%ecl[0]['mid_geocentric_utc'],'',[(d,str(d)) for d in range(-30,31,10)],[])
for i,(n,c,s) in enumerate((('V1 (Gaia DR3)',v1ap['bjd_mid'],v1ap['sigma_1sig_d']),('Gaia DR4 orbit',win_tr(17)[0],math.hypot(17*SP4,MID_SIG)),('V2 (this work)',t0,ecl[0]['sigma_d']))):
    y=Y(i+.5); a,b=max(-30,c-s-t0),min(30,c+s-t0); o.append('<rect x="%.1f" y="%.1f" width="%.1f" height="22" fill="%s"/><text x="140" y="%.1f" font-size="12" text-anchor="end">%s</text><text x="%.1f" y="%.1f" font-size="11">&#177;%.2f d</text>'%(X(a),y-11,max(2,X(b)-X(a)),('#a9bcd0','#2471a3','#c0392b')[i],y+4,n,X(b)+6 if i else X(a)+6,y+4,s))
save('fig4_prediction_width.svg',svg(900,300,o))
save('PRE_REGISTERED_PREDICTION_TIC206461624_V2.json',V2B)
save('report.html','<!doctype html><meta charset="utf-8"><title>TIC 206461624 recovery</title><style>body{font:15px sans-serif;max-width:1240px;margin:2em auto}</style><h1>TIC 206461624: archival eclipses recovered</h1><p>Branch: %s. P = %.5f &#177; %.5f d. Next eclipse mid-point: %s (geocentric UTC), &#177; %.3f d.</p>%s<p>Priority is unassessed. Private.</p>\n'%(RES['branch'],Pm,Ps,ecl[0]['mid_geocentric_utc'],ecl[0]['sigma_d'],''.join('<p><img src="%s" alt="%s"></p>'%(n,n) for n in ('fig1_folded_eclipse.svg','fig2_windows.svg','fig3_completeness.svg','fig4_prediction_width.svg'))))
RES['visuals_sha256']=H
okall=all(CT.values()) and RES['branch'].startswith('BRANCH_1')
RES['verdict']='PASS' if okall else 'FAIL'; RES['status']='COMPLETE'
def qz(o):
    if isinstance(o,float): return round(o,5)+0.0
    if isinstance(o,dict): return {k:qz(v) for k,v in sorted(o.items())}
    if isinstance(o,(list,tuple)): return [qz(v) for v in o]
    return o
RES['cross_isa_digest']=sha(json.dumps(qz(RES),sort_keys=True).encode()); RES['machine']=platform.machine(); RES['python']=platform.python_version(); RES['wall_s']=round(time.time()-T_START,1); RES['mode']=MODE
open(OUT,'w').write(json.dumps(RES,indent=1,sort_keys=True)+'\n')
print(json.dumps(dict(verdict=RES['verdict'],branch=RES['branch'],digest=RES['cross_isa_digest'],V2=RES['V2'],gate=GD,controls=CT,wall_s=RES['wall_s']),indent=1))
raise SystemExit(0 if okall or MODE!='full' else 1)
