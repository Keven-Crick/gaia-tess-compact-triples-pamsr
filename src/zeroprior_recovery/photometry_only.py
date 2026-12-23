# Copyright (c) 2026 Keven Crick. SPDX-License-Identifier: Apache-2.0
"""Photometry-only period and cycle-number inference for eclipse surveys. Pure stdlib.
This module never sees an orbit: it reads light curves only, and contains no period, epoch or cycle number for any star.
The caller hands it rows; everything else (events, period, cycle numbers, shape) comes out."""
import csv, math, bisect, random, collections, statistics
from fractions import Fraction
PMIN, PMAX, WMAX = 10, 500, Fraction(3, 2)   # search range [d] and the longest eclipse allowed [d]
R = lambda x, n=6: (round(x, n) + 0.0) if isinstance(x, float) else x
def med(x):
    s = sorted(x); n = len(s); return s[n//2] if n % 2 else 0.5*(s[n//2-1]+s[n//2])
def mad(x):
    m = med(x); return 1.4826*med([abs(v-m) for v in x])
def tcb_to_tdb(j): return j - 1.550519768e-8*(j-2443144.5003725) - 6.55e-5/86400.0  # IAU 2006 Res. B3
# ------------------------------------------------------------------ light curves
def load_asassn(path):
    out = []
    for r in csv.DictReader(l for l in open(path) if l[0] != '#'):
        q = int(r['quality'])
        if q & 0x617 or r['detected'] not in ('1', 'true', 'True'): continue
        m = float(r['mag']); e = float(r['mag_err'])
        if m < 90 and e < 0.3: out.append((float(r['bjd']), m, e, r['band']+'/'+r['camera'], r['camera']+r['image_num'], q & 0x1900))
    out.sort(); return out
def baseline(rows, half=45.0, nmin=8):
    """residual against the median of the same camera within +/-half d, own +/-0.5 d left out. No epoch is treated specially."""
    by = collections.defaultdict(list); res = {}
    for r in rows: by[r[3]].append(r)
    ts = {c: [r[0] for r in x] for c, x in by.items()}
    for r in rows:
        x, t = by[r[3]], ts[r[3]]
        b = [q[1] for q in x[bisect.bisect_left(t, r[0]-half):bisect.bisect_right(t, r[0]+half)] if abs(q[0]-r[0]) > 0.5]
        if len(b) < nmin: b = [q[1] for q in sorted(x, key=lambda q: abs(q[0]-r[0]))[:40] if abs(q[0]-r[0]) > 0.5]
        res[(r[3], r[0])] = r[1]-med(b) if len(b) >= nmin else None
    return res
def visit_table(T, C, gap=0.05):
    rt = baseline(T); rc = []
    for c in C:
        b = baseline(c); rc.append({r[4]: b[(r[3], r[0])] for r in c})
    by = collections.defaultdict(list)
    for r in T:
        d = rt[(r[3], r[0])]
        if d is None: continue
        e = [m[r[4]] for m in rc if m.get(r[4]) is not None]; ens = med(e) if len(e) >= 3 else None
        by[r[3]].append((r[0], d-(ens or 0.0), ens, r[5]))
    out = []
    for cam, x in by.items():
        x.sort(); g = [[x[0]]]
        for r in x[1:]: g[-1].append(r) if r[0]-g[-1][-1][0] <= gap else g.append([r])
        for v in g:
            d = [q[1] for q in v]; e = [q[2] for q in v if q[2] is not None]
            out.append(dict(t=round(sum(q[0] for q in v)/len(v), 5), D=round(med(d), 6), dmin=min(d), n=len(v), cam=cam, ens=med(e) if e else None, soft=sum(1 for q in v if q[3])))
    out.sort(key=lambda v: (v['t'], v['cam'])); return out
def camera_sigma(V): 
    by = collections.defaultdict(list)
    for v in V:
        if v['n'] >= 2: by[v['cam']].append(v['D'])
    return {c: round(mad(x), 5) for c, x in sorted(by.items()) if len(x) >= 10}
def is_event(v, S):
    """The v1.1.0 archival-recovery candidate rule, applied to every visit at every epoch. Returns 'confirmed', 'single' or None."""
    s = S.get(v['cam'])
    if s is None or v['ens'] is None or abs(v['ens']) > 0.05: return None
    if v['n'] >= 2 and v['D'] >= 0.10 and v['dmin'] >= 0.07 and v['D'] >= 6*s and v['soft'] < v['n']: return 'confirmed'
    if v['n'] == 1 and v['D'] >= 0.15 and v['D'] >= 8*s: return 'single'
    return None
def load_gaia(path):
    G = list(csv.DictReader(open(path))); o = []
    for b, s, c in (('g', 0.004, 'G'), ('bp', 0.006, 'B'), ('rp', 0.006, 'R')):
        x = [(round(tcb_to_tdb(2455197.5+float(r[b+'_obs_time'])), 5), float(r[b+'_mag']), r['transit_id']) for r in G if r[b+'_mag'] not in ('', 'null', 'NaN', 'nan')]
        m0 = med([m for _, m, _ in x]); o += [(t, round(m-m0, 6), s, c, i) for t, m, i in x]
    return o
def gaia_events(g):
    by = collections.defaultdict(dict)
    for t, d, s, c, i in g: by[i][c] = (t, d)
    return sorted((v['G'][0], v['G'][1]) for v in by.values() if len(v) == 3 and v['G'][1] >= 0.10 and v['B'][1] >= 0.07 and v['R'][1] >= 0.07)
def dataset(T, C, gaia):
    V = visit_table(T, C) if T else []; S = camera_sigma(V); ev = []; rows = []
    for v in V:
        if v['cam'] not in S: continue
        e = round(math.hypot(max(0.012, 1.3*S[v['cam']]), 0.012 if v['n'] < 2 else 0.0), 9)
        rows.append((v['t'], v['D'], e, v['cam'][0]))
        k = is_event(v, S)
        if k: ev.append(dict(t=v['t'], D=v['D'], n=v['n'], cam=v['cam'], ens=v['ens'], kind=k))
    for t, d in gaia_events(gaia): ev.append(dict(t=t, D=d, n=1, cam='Gaia', ens=0.0, kind='gaia'))
    rows += [(t, d, s, c) for t, d, s, c, _ in gaia]
    rows.sort(); ev.sort(key=lambda e: e['t']); return dict(rows=rows, events=ev, sigma=S, n_visits=len(V))
# ------------------------------------------------------------------ exact period and cycle enumeration
def enumerate_periods(ts, W=WMAX, lo=PMIN, hi=PMAX):
    """Every (cycle vector, exact period interval) with |(ti-tj)-(ni-nj)P|<=W for all pairs and lo<=P<=hi. Exhaustive: integer branching on exact Fractions, no grid."""
    F = [Fraction(str(t)) for t in ts]; m = len(F); order = sorted(range(1, m), key=lambda i: -(F[i]-F[0])); out = []
    def cut(iv, d, n):  # |d-nP|<=W
        a, b = iv
        if n == 0: return iv if abs(d) <= W else None
        x, y = (d-W)/n, (d+W)/n
        if n < 0: x, y = y, x
        a, b = max(a, x), min(b, y); return (a, b) if a <= b else None
    def rec(q, iv, ns):
        if q == len(order): out.append((tuple(ns[i] for i in range(m)), iv)); return
        i = order[q]; d = F[i]-F[0]
        for n in range(max(0, math.ceil((d-W)/iv[1])), math.floor((d+W)/iv[0])+1):
            j = iv
            for k, nk in ns.items():
                j = cut(j, F[i]-F[k], n-nk)
                if j is None: break
            if j: rec(q+1, j, {**ns, i: n})
    rec(0, (Fraction(lo), Fraction(hi)), {0: 0}); out.sort(key=lambda s: -s[1][1]); return out
def verify_period(ts, ns, P, W=WMAX):
    F = [Fraction(str(t)) for t in ts]; P = Fraction(P)
    return all(abs((F[i]-F[j])-(ns[i]-ns[j])*P) <= W for i in range(len(F)) for j in range(i))
def flat_test(ts, ns, a, b, flats):
    """Shape-free refutation, exact over the whole interval a<=P<=b (no sampling of P). An eclipse deepens once and recovers once, so a flat
    visit cannot fall strictly between two deep visits in phase. For one flat visit the periods it does NOT refute are two closed intervals:
    every deep visit at or after it, or every deep visit at or before it. A sweep over the refuted open intervals gives the least number of
    conflicts any period in [a,b] can have, and the exact period ranges that reach it."""
    F = [Fraction(str(t)) for t in ts]; pm = (a+b)/2; ph = [float(t-n*pm) for t, n in zip(F, ns)]; lo, hi, pf = min(ph), max(ph), float(pm); wid = float(b-a); cuts = []
    for f in flats:
        m0 = round((f-(lo+hi)/2)/pf); slack = (abs(m0)+max(ns)+2)*wid+0.01
        for m in range(m0-1, m0+2):
            if not lo-slack <= f-m*pf <= hi+slack: continue
            g = Fraction(str(f)); keep = []
            for sgn in (1, -1):
                x, y = a, b
                for t, n in zip(F, ns):  # sgn*((m-n)P-(g-t)) >= 0
                    c, d = sgn*(m-n), sgn*(g-t)
                    if c > 0: x = max(x, d/c)
                    elif c < 0: y = min(y, d/c)
                    elif d > 0: x, y = b, a-1
                    if x > y: break
                if x <= y: keep.append((x, y))
            keep.sort(); p = None  # refuted = (a..b) minus keep, open at every kept end
            if not keep: cuts.append((a, b, True, True)); continue
            if keep[0][0] > a: cuts.append((a, keep[0][0], True, False))
            if len(keep) == 2 and keep[1][0] > keep[0][1]: cuts.append((keep[0][1], keep[1][0], False, False))
            e = max(k[1] for k in keep)
            if e < b: cuts.append((e, b, False, True))
    X = sorted({a, b}.union(*[(c[0], c[1]) for c in cuts])) if cuts else sorted({a, b}); ix = {x: i for i, x in enumerate(X)}; pt = [0]*(len(X)+1); gp = [0]*(len(X)+1)
    for x, y, cl, cr in cuts:
        i, j = ix[x], ix[y]; pt[i if cl else i+1] += 1; pt[j+1 if cr else j] -= 1; gp[i] += 1; gp[j] -= 1
    seg = []; p = g = 0
    for i, x in enumerate(X):
        p += pt[i]; g += gp[i]; seg.append((p, x, x))
        if i+1 < len(X): seg.append((g, x, X[i+1]))
    c = min(q[0] for q in seg); out = []
    for q, x, y in seg:
        if q == c: out[-1:] = [(out[-1][0], y)] if out and out[-1][1] == x and last else [out[-1], (x, y)] if out else [(x, y)]
        last = q == c
    return c, out
# ------------------------------------------------------------------ transit shape (Mandel & Agol 2002 geometry, annulus sum)
LDS = {'g': (0.55, 0.20), 'V': (0.45, 0.24), 'G': (0.38, 0.24), 'B': (0.50, 0.20), 'R': (0.29, 0.25)}
K0, DK, NK, DZ, NZ = 0.38, 0.01, 43, 0.01, 182
def loss(z, k, u, nr):
    if z >= 1+k: return 0.0
    tot = blk = 0.0
    for i in range(nr):
        r = math.sqrt((i+0.5)/nr); mu = math.sqrt(1-r*r); I = 1-u[0]*(1-mu)-u[1]*(1-mu)*(1-mu); tot += I
        if z <= 1e-12: f = 1.0 if r < k else 0.0
        elif r+z <= k: f = 1.0
        elif abs(r-z) >= k: f = 0.0
        else: f = math.acos(max(-1.0, min(1.0, (r*r+z*z-k*k)/(2*r*z))))/math.pi
        blk += I*f
    return blk/tot
def tables(nr, du=0.0):  # magnitudes, rounded so both machines use the same numbers
    return {b: [[round(-2.5*math.log10(1-loss(j*DZ, K0+i*DK, (u[0]+du, u[1]), nr)), 9)+0.0 for j in range(NZ+1)] for i in range(NK)] for b, u in LDS.items()}
def surf(w): m = 1-math.sqrt(1-w); return 1-0.38*m-0.24*m*m
# ------------------------------------------------------------------ likelihood over ALL photometry
KREF = 8
class Like:
    """theta = (T_mid at cycle KREF, P, q, b, T50, Q). Cycle numbers are not inputs: each datum belongs to whichever eclipse of (T,P) it falls in.
    Value = ln L minus ln L of a constant star. Q is an optional quadratic term [d/cycle^2]."""
    LO = (-9e9, float(PMIN), 0.30, 0.0, 0.05, -0.2); HI = (9e9, float(PMAX), 0.85, 0.948683298, 1.5, 0.2)
    def __init__(s, rows, TB, drop=None):
        s.rows = [r for r in rows if not (drop and drop(r[0]))]; s.t = [r[0] for r in s.rows]; s.TB = TB; s.a, s.b = s.t[0], s.t[-1]
    def shape(s, th):
        w = th[3]*th[3]; k = th[2]/math.sqrt(surf(w)); return k, th[4]*math.sqrt(((1+k)*(1+k)-w)/(1-w))
    def mag(s, x, c, th, k):
        w = th[3]*th[3]; z = math.sqrt(w+4*x*x*(1-w)/(th[4]*th[4]))/DZ
        if z >= NZ: return 0.0
        a = (k-K0)/DK; i = min(int(a), NK-2); f = a-i; j = int(z); g = z-j; p, q = s.TB[c][i], s.TB[c][i+1]
        return (1-f)*((1-g)*p[j]+g*p[j+1])+f*((1-g)*q[j]+g*q[j+1])
    def __call__(s, th):
        for x, l, h in zip(th, s.LO, s.HI):
            if not l < x < h: return -1e300
        k, T14 = s.shape(th)
        if not K0 <= k <= K0+(NK-1)*DK or T14 > 2.0 or T14 >= th[1]/2: return -1e300
        T, P, Q = th[0], th[1], th[5] if len(th) > 5 else 0.0; h = T14/2; S = 0.0
        for n in range(math.floor((s.a-T)/P)-1, math.ceil((s.b-T)/P)+2):
            c = T+n*P+Q*(n*n-64) if Q else T+n*P
            for r in s.rows[bisect.bisect_left(s.t, c-h):bisect.bisect_right(s.t, c+h)]:
                m = s.mag(r[0]-c, r[3], th, k); S += m*(m-2*r[1])/(r[2]*r[2])
        return -0.5*S
    def post(s, th, extra=None):  # uniform in T, P, q, b, T50
        l = s(th); return l if l < -1e299 else l+(extra(th) if extra else 0.0)
def climb(L, starts, rng, n=500, scale=(0.25, 0.02, 0.03, 0.15, 0.15)):
    """random local maximisation, enough to rank period hypotheses"""
    best = None
    for x in starts:
        x = list(x); f = L(x); s = 1.0
        for _ in range(n):
            y = [a+round(rng.gauss(0, 1), 9)*c*s for a, c in zip(x, scale)]; y[3] = abs(y[3]); g = L(y)
            if g > f: x, f = y, g; s = min(s*1.3, 1.5)
            else: s = max(s*0.97, 0.003)
        if best is None or f > best[0]: best = (f, x)
    return best
# ------------------------------------------------------------------ random-walk Metropolis-Hastings with warm-up covariance
BK = ((0, 0, 0), (0.3, 0.002, 0), (0.475, 0.006, 0), (0.525, 0.0105, -0.002), (0.575, 0.0247, -0.019), (0.625, 0.0409, -0.0413), (0.675, 0.0584, -0.0734), (0.725, 0.0778, -0.1057), (0.79, 0.105, -0.165), (0.81, 0.1126, -0.186), (0.83, 0.1194, -0.207), (0.85, 0.1252, -0.229), (0.87, 0.1297, -0.253), (0.89, 0.133, -0.2785), (0.91, 0.134, -0.3074), (0.93, 0.1333, -0.34), (0.95, 0.13, -0.372))
def bend(x, s):
    """(T,P,q,b,T50,..) shifted by s*(g(b),h(b)) in q and T50. A shear: unit Jacobian and exactly invertible, so Metropolis steps that are symmetric
    in bent coordinates are symmetric in the originals. The knots follow the grazing-eclipse ridge and affect speed only, never the target."""
    b = min(max(x[3], 0.0), 0.95)
    for u, v in zip(BK, BK[1:]):
        if b <= v[0]: break
    w = (b-u[0])/(v[0]-u[0]); y = list(x); y[2] += s*(u[1]+w*(v[1]-u[1])); y[4] += s*(u[2]+w*(v[2]-u[2])); return y
def chain(seed, nw, nk, thin, f, start, spread, bent=False):
    if bent: g_ = f; f = lambda u: g_(bend(u, 1)); start = bend(start, -1)
    rng = random.Random(seed); g = lambda s: round(rng.gauss(0, 1), 9)*s; d = len(start)
    x = [a+g(s) for a, s in zip(start, spread)]; lp = f(x)
    for _ in range(100000):
        if lp > -1e299: break
        x = [a+g(s) for a, s in zip(start, spread)]; lp = f(x)
    else: raise ValueError('no valid start')
    Lc = [[spread[i]*0.3 if i == j else 0.0 for j in range(d)] for i in range(d)]; hist = []; out = []; acc = aw = 0; sc = 1.0; first = True
    for it in range(nw+nk):
        z = [g(1.0) for _ in range(d)]; y = [x[i]+sc*sum(Lc[i][j]*z[j] for j in range(i+1)) for i in range(d)]
        l = f(y); u = round(math.log(1-rng.random()), 9)
        if l-lp > u: x, lp = y, l; acc += it >= nw; aw += 1
        if it < nw:
            hist.append(x)
            if (it+1) % 250 == 0:
                rate = aw/250; aw = 0; sc = max(0.05, min(3.0, sc*(1.25 if rate > 0.32 else 0.8 if rate < 0.18 else 1.0)))
                h = hist[len(hist)//2:]; mu = [sum(r[i] for r in h)/len(h) for i in range(d)]
                cv = [[sum((r[i]-mu[i])*(r[j]-mu[j]) for r in h)/len(h)*(5.6644/d)+(1e-14 if i == j else 0) for j in range(d)] for i in range(d)]
                Q = [[0.0]*d for _ in range(d)]; ok = True
                for i in range(d):
                    for j in range(i+1):
                        s = cv[i][j]-sum(Q[i][m]*Q[j][m] for m in range(j))
                        if i == j:
                            if s <= 0: ok = False; break
                            Q[i][i] = math.sqrt(s)
                        else: Q[i][j] = s/Q[j][j]
                    if not ok: break
                if ok and it >= 999:
                    if first: sc = 1.0; first = False
                    Lc = Q
        elif (it-nw) % thin == 0: out.append(tuple(bend(x, 1) if bent else x)+(lp,))
    return out, acc/nk
# ------------------------------------------------------------------ Vehtari et al. 2021 diagnostics
ND = statistics.NormalDist()
def _rank_z(ch):
    f = sorted((v, i, j) for i, c in enumerate(ch) for j, v in enumerate(c)); S = len(f); z = [[0.0]*len(c) for c in ch]; a = 0
    while a < S:
        b = a
        while b+1 < S and f[b+1][0] == f[a][0]: b += 1
        q = ND.inv_cdf((0.5*(a+b)+1-0.375)/(S+0.25))
        for m in range(a, b+1): z[f[m][1]][f[m][2]] = q
        a = b+1
    return z
def _split(ch):
    o = []
    for c in ch: h = len(c)//2; o += [c[:h], c[-h:]]
    return o
def _rh(ch):
    n = len(ch[0]); m = len(ch); mu = [sum(c)/n for c in ch]; g = sum(mu)/m
    B = n*sum((x-g)*(x-g) for x in mu)/(m-1); W = sum(sum((v-x)*(v-x) for v in c)/(n-1) for c, x in zip(ch, mu))/m
    return math.sqrt(((n-1)/n*W+B/n)/W) if W > 0 else float('inf')
def rhat(ch):
    s = _split(ch); md = med([v for c in s for v in c]); return max(_rh(_rank_z(s)), _rh(_rank_z([[abs(v-md) for v in c] for c in s])))
def _ess(ch):
    n = len(ch[0]); m = len(ch); mu = [sum(c)/n for c in ch]; dv = [[v-x for v in c] for c, x in zip(ch, mu)]
    ac = lambda t: sum(sum(a*b for a, b in zip(d, d[t:]))/n for d in dv)/m*n/(n-1)
    W = ac(0); g = sum(mu)/m; vp = W*(n-1)/n+sum((x-g)*(x-g) for x in mu)/(m-1)
    if vp <= 0: return 0.0
    tau = 0.0; prev = 1e9; t = 0
    while t+1 < min(n, 400):
        p = (1.0 if t == 0 else 1-(W-ac(t))/vp)+1-(W-ac(t+1))/vp
        if p < 0: break
        p = min(p, prev); prev = p; tau += 2*p; t += 2
    return m*n/max(tau-1, 1/math.log10(m*n))
def ess_bulk(ch): return _ess(_rank_z(_split(ch)))
def ess_tail(ch):
    s = _split(ch); f = sorted(v for c in s for v in c); o = []
    for q in (0.05, 0.95):
        c0 = f[int(q*(len(f)-1))]; o.append(_ess([[1.0 if v <= c0 else 0.0 for v in c] for c in s]))
    return min(o)
def gate(chs, names, need=1000):
    d = {}
    for i, n in enumerate(names):
        x = [[r[i] for r in c] for c in chs]; d[n] = dict(rhat=R(rhat(x), 4), ess_bulk=R(ess_bulk(x), 0), ess_tail=R(ess_tail(x), 0))
    return all(v['rhat'] < 1.01 and v['ess_bulk'] > need and v['ess_tail'] > need for v in d.values()), d
def summ(x):
    s = sorted(x); n = len(s); q = lambda p: s[min(n-1, int(p*n))]; m = sum(s)/n
    return dict(mean=m, sd=math.sqrt(sum((v-m)*(v-m) for v in s)/(n-1)), q025=q(.025), q16=q(.16), q50=q(.5), q84=q(.84), q975=q(.975))
# ------------------------------------------------------------------ the whole search
def search(D, TB, seed, use=('confirmed', 'single', 'gaia'), nclimb=500):
    """events -> exact enumeration -> exact flat-visit refutation -> full likelihood ranking"""
    ev = [e for e in D['events'] if e['kind'] in use]
    if len(ev) < 3: return dict(n_events=len(ev), hypotheses=[], survivors=[], best=None)
    ts = [e['t'] for e in ev]; flats = sorted(r[0] for r in D['rows'] if r[1] < 0.05 and r[3] in 'gVG'); H = []; L = Like(D['rows'], TB); rng = random.Random(seed)
    for ns, (a, b) in enumerate_periods(ts):
        c, rg_ = flat_test(ts, ns, a, b, flats); st = []
        for p in [(x+y)/2 for x, y in sorted(rg_, key=lambda r: r[0]-r[1])[:4]]:
            f = [Fraction(str(t))-n*p for t, n in zip(ts, ns)]; mid = float((min(f)+max(f))/2+KREF*p)
            for T50 in (0.5, 0.8): st.append((mid, float(p), 0.45, 0.3, T50))
        H.append(dict(cycles=ns, lo=a, hi=b, flat_between=c, best_ranges=rg_, starts=st))
    for h in H: h['dlnL'], h['theta'] = climb(L, h.pop('starts'), rng, nclimb)
    H.sort(key=lambda h: -h['dlnL'])
    for h in H[:3]: h['dlnL'], h['theta'] = max((h['dlnL'], h['theta']), climb(L, [h['theta']], rng, 6*nclimb))
    H.sort(key=lambda h: -h['dlnL']); return dict(n_events=len(ev), events=ts, hypotheses=H, survivors=[h for h in H if h['flat_between'] == 0], best=H[0] if H else None)
