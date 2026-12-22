import csv, math, json, hashlib, collections, bisect
csv.field_size_limit(10**9)
# ---------- time scales ----------
def tcb_to_tdb(jd_tcb):  # IAU 2006 Res. B3
    return jd_tcb - 1.550519768e-8*(jd_tcb-2443144.5003725) - 6.55e-5/86400.0
def tdb_to_tcb(jd_tdb):
    x=jd_tdb
    for _ in range(4): x=jd_tdb+1.550519768e-8*(x-2443144.5003725)+6.55e-5/86400.0
    return x
LEAP=((2451179.5,32),(2453736.5,33),(2454832.5,34),(2456109.5,35),(2457204.5,36),(2457754.5,37))
def tt_minus_utc(jd):
    n=32
    for a,b in LEAP:
        if jd>=a: n=b
    return n+32.184
def _helio(L0,L1,e0,a,w,M0,n,t):  # planar Keplerian helper
    M=math.radians((M0+n*t)%360.0); E=M
    for _ in range(12): E=M+e0*math.sin(E)
    x=a*(math.cos(E)-e0); y=a*math.sqrt(1-e0*e0)*math.sin(E); W=math.radians(w)
    return x*math.cos(W)-y*math.sin(W), x*math.sin(W)+y*math.cos(W)
def earth_bary(jd):
    """Earth barycentric ecliptic-J2000 position [AU]; low-precision Keplerian, planar, good to ~1e-2 AU*... <4 s light time."""
    t=jd-2451545.0
    ex,ey=_helio(0,0,0.01671,1.00000,102.937,357.529,0.98560028,t)
    jx,jy=_helio(0,0,0.0484,5.2026,14.75,19.65,0.0830853,t)
    sx,sy=_helio(0,0,0.0541,9.5549,92.43,317.51,0.0334442,t)
    ux,uy=_helio(0,0,0.0472,19.2184,170.96,142.27,0.01172834,t)
    nx,ny=_helio(0,0,0.0086,30.1104,44.97,259.91,0.0059810,t)
    f=(1/1047.35,1/3497.9,1/22903.0,1/19412.0)
    bx=ex-(jx*f[0]+sx*f[1]+ux*f[2]+nx*f[3]); by=ey-(jy*f[0]+sy*f[1]+uy*f[2]+ny*f[3])
    return bx,by,(-(jx*f[0]+sx*f[1]+ux*f[2]+nx*f[3]),-(jy*f[0]+sy*f[1]+uy*f[2]+ny*f[3]))
RA,DEC=330.878079,-23.589569
def star_ecl():
    a,d,e=math.radians(RA),math.radians(DEC),math.radians(23.4392911)
    x=math.cos(d)*math.cos(a); y=math.cos(d)*math.sin(a); z=math.sin(d)
    return x, y*math.cos(e)+z*math.sin(e), -y*math.sin(e)+z*math.cos(e)
AU_D=499.004784/86400.0
def roemer_d(jd):  # + means BJD > JD_geo
    x,y,_=earth_bary(jd); s=star_ecl(); return (x*s[0]+y*s[1])*AU_D
def sun_offset_d(jd): # HJD -> BJD light-time (Sun barycentric position . n)
    _,_,(x,y)=earth_bary(jd); s=star_ecl(); return (x*s[0]+y*s[1])*AU_D
def hjd_utc_to_bjd_tdb(h): return h+tt_minus_utc(h)/86400.0+sun_offset_d(h)
def jd_utc_geo_to_bjd_tdb(j): return j+tt_minus_utc(j)/86400.0+roemer_d(j)
# ---------- ephemeris / windows ----------
T_EGRESS=tcb_to_tdb(2455197.5+2660.1107252911424)   # first Gaia in-eclipse G point, BJD_TDB
T_EGRESS2=tcb_to_tdb(2455197.5+2660.286902624961)
MID_OFF, MID_SIG = -0.25, 0.20       # midpoint minus first point [d] (audit: 4-11 h early)
S_TCB=1-1.550519768e-8
P4,SP4=215.10185813846553*S_TCB,0.17540784
P3,SP3=214.46459763628968*S_TCB,0.84852993
PERI_OFF,PERI_SIG=-87.6078,2.0       # DR4 u=270 deg conjunction minus T_EGRESS
def win_tr(k,P=P4,S=SP4): return T_EGRESS+MID_OFF+k*P, 3*math.hypot(k*S,MID_SIG)+0.6
def win_pe(k): return T_EGRESS+PERI_OFF+k*P4, 3*math.hypot(k*SP4,PERI_SIG)+0.4
KR=range(-32,18)
WT4=[(k,)+win_tr(k) for k in KR]; WT3=[(k,)+win_tr(k,P3,SP3) for k in KR if abs(k)<=20]; WP=[(k,)+win_pe(k) for k in KR]
def in_dr4(t):
    b=None
    for k,c,h in WT4:
        if abs(t-c)<=h and (b is None or abs(t-c)<abs(b[1])): b=(k,t-c)
    return b
def blinded(t):
    return any(abs(t-c)<=h for _,c,h in WT4) or any(abs(t-c)<=h for _,c,h in WT3) or any(abs(t-c)<=h for _,c,h in WP)
# ---------- loaders: rows (bjd_tdb, mag, err, camera, frame, qflag_soft) ----------
def load_asassn(path):
    L=[l for l in open(path) if l[0]!='#']; out=[]
    for r in csv.DictReader(L):
        q=int(r['quality'])
        if q&0x617 or r['detected'] not in('1','true','True'): continue
        m=float(r['mag']); e=float(r['mag_err'])
        if not(m<90 and e<0.3): continue
        out.append((float(r['bjd']),m,e,r['band']+'/'+r['camera'],r['camera']+r['image_num'],q&0x1900))
    out.sort(); return out
def load_swasp(path):
    out=[]
    for r in csv.DictReader(open(path)):
        h=float(r['HJD']); h=h if h>2.4e6 else h+2450000; m=float(r['magnitude']); e=float(r['magnitude error'])
        if 5<m<16 and 0<e<0.1: out.append((hjd_utc_to_bjd_tdb(h),m,e,'W/'+r['camera'],None,0))
    out.sort(); return out
def load_asas3(path,ap):
    out=[]
    for l in open(path):
        if not l.strip() or l[0]=='#': continue
        f=l.split()
        if f[11] not in('A','B'): continue
        m=float(f[1+ap]); e=float(f[6+ap])
        if 5<m<16: out.append((hjd_utc_to_bjd_tdb(2450000+float(f[0])),m,e,'V/asas3',None,0))
    out.sort(); return out
def med(x):
    s=sorted(x); n=len(s); return s[n//2] if n%2 else 0.5*(s[n//2-1]+s[n//2])
def rsig(x):
    m=med(x); return 1.4826*med([abs(v-m) for v in x])
