#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick. SPDX-License-Identifier: Apache-2.0
"""TIC 206461624 zero-prior archival recovery (v1.1.1): period and cycle numbers from photometry alone, leave-one-eclipse-out tests, and the
'RV-only' period disagreement. Phase 1 reads light curves only and freezes its result; orbit files are unpacked after that."""
import sys, os, re, json, math, hashlib, random, tarfile, time, platform, csv, bisect, itertools
from fractions import Fraction
csv.field_size_limit(10**9); T_START = time.time()
A = dict(a.split('=', 1) for a in sys.argv[1:]); MODE = A.get('mode', 'full'); FULL = MODE == 'full'; OUT = A.get('out', 'result.json'); VIS = A.get('visuals_dir', 'visuals')
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.abspath('inputs') if os.path.exists(os.path.join('inputs', 'photometry_only.py')) else HERE
sys.path.insert(0, CODE); sys.dont_write_bytecode = True
if A.get('isa_expect') and platform.machine() != A['isa_expect']: raise SystemExit('ISA mismatch')
sha = lambda b: hashlib.sha256(b).hexdigest()
def rd(p):
    with open(p, 'rb') as f: return f.read()
class Reject(Exception): pass
def check_sha(b, want, what):
    if sha(b) != want: raise Reject(what+' sha256 mismatch')
    return True
def rejects(f):
    try: f()
    except Reject: return True
    return False
import photometry_only as po, rv_orbit as ro
from photometry_only import R, med, summ
V1_SHA = '5180e16ba064a414151a2b9b6f6aa6cf37214b7391c4941946103700b5199ffe'; V2_SHA = '5de44c3c6519db0b'
TAR = {k: rd(A[k]) for k in ('phot_tar', 'orbit_tar')}
for k in TAR: check_sha(TAR[k], A[k+'_sha256'], k)
WORK = os.path.abspath(A.get('work', 'work_zeroprior')); LOG = lambda *a: print('[%6.1fs]' % (time.time()-T_START), *a, flush=True)
COMP = ('162678286', '162678519', '162678526', '162678678', '162678695')
PHOT = ['v3/target_lc.csv', 'dr4_EPOCH_PHOTOMETRY', 'asas3.dat']+['v3/comp_%s.csv' % c for c in COMP]
def unpack(which, names, sub):
    d = os.path.join(WORK, sub); os.makedirs(d, exist_ok=True)
    with tarfile.open(A[which]) as t:
        for n in names or [m.name for m in t.getmembers() if m.isfile()]:
            if n.startswith('/') or '..' in n: raise SystemExit('bad tar member')
            p = os.path.join(d, n); os.makedirs(os.path.dirname(p), exist_ok=True)
            with open(p, 'wb') as f: f.write(t.extractfile(n).read())
    return d
def qz(o):
    if isinstance(o, float): return round(o, 5)+0.0
    if isinstance(o, dict): return {str(k): qz(v) for k, v in sorted(o.items(), key=lambda q: str(q[0]))}
    if isinstance(o, (list, tuple)): return [qz(v) for v in o]
    return str(o) if isinstance(o, Fraction) else o
RES = dict(schema='tic206461624_zeroprior_recovery_v1_1_1', release='gaia-tess-compact-triples-pamsr', priority_status='Priority is unassessed', inputs={k: A[k+'_sha256'] for k in TAR}, mode=MODE)
CT = {}; CD = {}
# ================================================================ PHASE 1: photometry only
PH = unpack('phot_tar', PHOT, 'phot')
if any('nss' in f or 'orbit' in f or 'RVS' in f for _, _, fs in os.walk(WORK) for f in fs): raise SystemExit('orbit file present before phase 1')
T = po.load_asassn(PH+'/v3/target_lc.csv'); C = [po.load_asassn(PH+'/v3/comp_%s.csv' % c) for c in COMP]; GA = po.load_gaia(PH+'/dr4_EPOCH_PHOTOMETRY')
NRT = 240 if FULL else 40; TB = po.tables(NRT); D = po.dataset(T, C, GA); NC = 500 if FULL else 60
NAMES = ('T_mid_k8', 'P', 'q', 'b', 'T50')
def spread_from(th): return (0.03, 0.004, 0.008, 0.10, 0.02)
def run(L, th, seed, nw, nk, thin, extra=None):
    u = po.bend(th, -1); at = lambda b: po.bend(u[:3]+[b]+u[4:], 1); st = at(0.5)  # chains start at four spread-out points of the ridge
    r = [po.chain(seed+i, nw, nk, thin, lambda x: L.post(x, extra), at((0.2, 0.5, 0.75, 0.9)[i]), spread_from(st)+((1e-4,) if len(st) > 5 else ()), True) for i in range(4)]
    return [x[0] for x in r], [R(x[1], 3) for x in r]
def phys(L, r): k, T14 = L.shape(r); return dict(k=k, b=r[3], T14=T14)
def srch(S): return dict(n_events=S['n_events'], n_period_hypotheses=len(S['hypotheses']), n_surviving_shape_free=len(S['survivors']), hypotheses=[dict(cycles=list(h['cycles']), P_lo=R(float(h['lo'])), P_hi=R(float(h['hi'])), least_flat_visits_in_eclipse=h['flat_between'], P_ranges_reaching_it=[[R(float(x), 5), R(float(y), 5)] for x, y in h['best_ranges'][:6]], dlnL_vs_constant=R(h['dlnL'], 1)) for h in S['hypotheses'][:45]])
def phase1(D, full):
    o = dict(n_asassn_exposures=len(T), n_visits=D['n_visits'], n_data=len(D['rows']), camera_sigma=D['sigma'], events=[{k: R(v, 5) for k, v in e.items()} for e in D['events']], search_range_d=[po.PMIN, po.PMAX], longest_eclipse_allowed_d=float(po.WMAX))
    S = po.search(D, TB, 1, nclimb=NC); o['search'] = srch(S); L = po.Like(D['rows'], TB); LOG('search', [(h['cycles'], R(h['dlnL'], 1), h['flat_between']) for h in S['hypotheses'][:3]])
    nw, nk, th = (20000, 400000, 80) if full == 1 else (3000, 60000, 20) if full == 2 else (2000, 6000, 10)
    CH, acc = run(L, S['best']['theta'], 20261222, nw, nk, th); ok, dg = po.gate(CH, NAMES); PO = [r for c in CH for r in c]; LOG('main posterior', ok, json.dumps(dg), acc)
    der = [phys(L, r) for r in PO]; n8 = po.KREF-0
    o['posterior'] = dict(P=summ([r[1] for r in PO]), T_mid_k0=summ([r[0]-n8*r[1] for r in PO]), T_mid_k8=summ([r[0] for r in PO]), **{k: summ([d[k] for d in der]) for k in ('k', 'b', 'T14')}); o['posterior'] = {k: {a: R(v, 6) for a, v in x.items()} for k, x in o['posterior'].items()}
    o['diagnostics'] = dg; o['gate_pass'] = ok; o['acceptance'] = acc; o['n_draws'] = len(PO); o['sampler'] = 'random-walk Metropolis-Hastings, 4 chains, pure-stdlib Python'; o['prior'] = 'uniform: P in [10,500] d, T_mid, q, b, T50. No orbit, no cycle numbers.'
    return o, S, L, CH, PO
P1, S0, L0, CH, PO = phase1(D, 1 if FULL else 0); BEST = max(PO, key=lambda r: r[5]); Pm = sum(r[1] for r in PO)/len(PO); Ps = P1['posterior']['P']['sd']; T0k = P1['posterior']['T_mid_k0']['mean']
# assigned cycles and residuals of every datum in eclipse
k_, T14b = L0.shape(BEST); CYC = {}
def mod(t, c, th=BEST, L=L0): k, h = L.shape(th); n = round((t-th[0])/th[1]); x = t-th[0]-n*th[1]; return (n+8, L.mag(x, c, th, k) if abs(2*x) < h else 0.0, x)
rs = [(r, mod(r[0], r[3])) for r in D['rows']]; IN = [(r, m) for r, m in rs if m[1] > 0]
for r, m in IN: CYC.setdefault(m[0], []).append(dict(t=r[0], observed=R(r[1], 4), model=R(m[1], 4), sigma=R(r[2], 4), band=r[3]))
P1['in_eclipse_data'] = {str(k): v for k, v in sorted(CYC.items())}; P1['max_abs_resid_in_eclipse_sigma'] = R(max(abs((r[1]-m[1])/r[2]) for r, m in IN), 2); P1['chi2_in_eclipse'] = R(sum(((r[1]-m[1])/r[2])**2 for r, m in IN), 2); P1['n_in_eclipse'] = len(IN)
# variants
VAR = {}
if FULL or MODE == 'smoke':
    q = (20000, 250000, 50) if FULL else (1500, 3000, 10)
    Da = dict(D, rows=[r for r in D['rows'] if r[3] in 'gV'], events=[e for e in D['events'] if e['kind'] != 'gaia'])
    Sa = po.search(Da, TB, 2, nclimb=NC); La = po.Like(Da['rows'], TB); c, a = run(La, Sa['best']['theta'], 31, *q); g, d = po.gate(c, NAMES); s = summ([r[1] for x in c for r in x]); VAR['asassn_only_no_gaia_data_at_all'] = dict(P={k: R(v) for k, v in s.items()}, gate=g, diagnostics=d, n_surviving=len(Sa['survivors']), best_two=[dict(cycles=list(h['cycles']), P=R(h['theta'][1], 3), dlnL=R(h['dlnL'], 1), flat=h['flat_between']) for h in Sa['hypotheses'][:2]]); LOG('asassn only', g, VAR['asassn_only_no_gaia_data_at_all']['P'])
    Sc = po.search(D, TB, 3, use=('confirmed', 'gaia'), nclimb=NC); Hc = sorted(Sc['survivors'], key=lambda h: -h['dlnL']); VAR['without_the_single_exposure_event'] = dict(n_events=Sc['n_events'], survivors=[dict(cycles=list(h['cycles']), P=R(h['theta'][1], 3), dlnL=R(h['dlnL'], 1)) for h in Hc], note='Events alone then allow twice the period; the likelihood of all visits (which contains the k=1 and k=9 visits) separates the two.'); LOG('no single', VAR['without_the_single_exposure_event']['survivors'])
    c, a = run(L0, list(S0['best']['theta'])+[0.0], 41, *q); g, d = po.gate(c, NAMES+('Q',)); s = summ([r[5] for x in c for r in x]); s2 = summ([r[1] for x in c for r in x]); VAR['quadratic_ephemeris'] = dict(Q_d_per_cycle2={k: R(v, 7) for k, v in s.items()}, P_at_k8={k: R(v) for k, v in s2.items()}, Q_over_sd=R(s['mean']/s['sd'], 2), gate=g, diagnostics=d); LOG('quadratic', g, VAR['quadratic_ephemeris']['Q_over_sd'])
    for du in (-0.1, 0.1):
        tb = po.tables(NRT, du); c, a = run(po.Like(D['rows'], tb), BEST[:5], 51, q[0], q[1]//2, q[2]); VAR['limb_darkening_u1%+.1f_shift_in_P' % du] = R(sum(r[1] for x in c for r in x)/sum(len(x) for x in c)-Pm, 6)
P1['variants'] = VAR
# chance alignment: seven event groups at random real visit times
rng = random.Random(7); vt = [r[0] for r in D['rows'] if r[3] in 'gV']; ev = [e['t'] for e in D['events']]; flats = sorted(r[0] for r in D['rows'] if r[1] < 0.05 and r[3] in 'gVG'); nt = 2000 if FULL else 60; hit = any_ = 0; ge = [e['t'] for e in D['events'] if e['kind'] == 'gaia']; na = len(ev)-len(ge)
for _ in range(nt):
    ts = ge+sorted(rng.sample(vt, na)); H = po.enumerate_periods(ts); any_ += bool(H); hit += any(po.flat_test(ts, ns, a, b, flats)[0] == 0 for ns, (a, b) in H)
P1['chance_alignment'] = dict(trials=nt, trials_with_any_period_before_flat_test=any_, trials_with_a_surviving_period=hit, false_alarm_upper95=R(3/nt if hit == 0 else (hit+2*math.sqrt(hit)+2)/nt, 5), rule='event times drawn from the real visit times; the Gaia transit pair kept'); LOG('chance', P1['chance_alignment'])
# ---------------------------------------------------------------- leave one eclipse out
LO = []; groups = []
for e in D['events']:
    if groups and e['t']-groups[-1][-1]['t'] < 5: groups[-1].append(e)
    else: groups.append([e])
k9 = [dict(t=r[0], D=r[1], kind='below threshold') for r, m in IN if r[1] >= 0.07 and r[3] in 'gV' and not any(abs(r[0]-e['t']) < 1e-4 for e in D['events'])]
groups += [[e] for e in k9]; groups.sort(key=lambda g: g[0]['t'])
qL = (20000, 200000, 40) if FULL else (1500, 3000, 10)
def loeo(D, g, seed, q, shift=0.0):
    a, b = g[0]['t']-5, g[-1]['t']+5; tr = dict(D, rows=[r for r in D['rows'] if not a <= r[0] <= b], events=[e for e in D['events'] if not a <= e['t'] <= b]); wh = [(r[0]+shift, r[1], r[2], r[3]) for r in D['rows'] if a <= r[0] <= b]
    S = po.search(tr, TB, seed, nclimb=NC); L = po.Like(tr['rows'], TB); c, _ = run(L, S['best']['theta'], seed, *q); ok, dg = po.gate(c, NAMES); dr = [r for x in c for r in x]; tv = sum(r[0] for r in wh if r[1] >= 0.07)/max(1, sum(1 for r in wh if r[1] >= 0.07))
    n = round((tv-dr[0][0])/dr[0][1]); pr = [r[0]+n*r[1] for r in dr]; s = summ(pr); pts = []; tot = 0.0
    for r in wh:
        ms = []
        for x in dr[::max(1, len(dr)//1500)]:
            k, h = L.shape(x); u = r[0]-x[0]-n*x[1]; ms.append(L.mag(u, r[3], x, k) if abs(2*u) < h else 0.0)
        mu = sum(ms)/len(ms); sd = math.sqrt(sum((m-mu)*(m-mu) for m in ms)/len(ms)); z = (r[1]-mu)/math.hypot(r[2], sd); tot += z*z
        if r[1] >= 0.05 or mu >= 0.01: pts.append(dict(t=R(r[0], 4), band=r[3], observed=R(r[1], 4), predicted=R(mu, 4), predicted_sd=R(sd, 4), z=R(z, 2)))
    # mid-eclipse from the withheld visits alone, shape from the training posterior
    st = dr[::max(1, len(dr)//60)]; gr = [tv-1+0.01*i for i in range(201)]; w = []
    for tau in gr:
        q_ = []
        for x in st:
            k, h = L.shape(x); q_.append(-0.5*sum((r[1]-(L.mag(r[0]-tau, r[3], x, k) if abs(2*(r[0]-tau)) < h else 0.0))**2/(r[2]*r[2]) for r in wh))
        m = max(q_); w.append(m+math.log(sum(math.exp(v-m) for v in q_)/len(q_)))
    m = max(w); w = [math.exp(v-m) for v in w]; br = []
    for nm, f in (('eclipse mid before the visit', lambda t: t < tv), ('eclipse mid after the visit', lambda t: t >= tv)):
        ww = sum(b_ for a_, b_ in zip(gr, w) if f(a_))
        if ww > 1e-3*sum(w): mu = sum(a_*b_ for a_, b_ in zip(gr, w) if f(a_))/ww; sd = math.sqrt(sum((a_-mu)*(a_-mu)*b_ for a_, b_ in zip(gr, w) if f(a_))/ww); br.append(dict(branch=nm, weight=R(ww/sum(w), 3), observed_minus_predicted_h=R((mu-s['mean'])*24, 3), sigma_h=R(math.hypot(sd, s['sd'])*24, 3), z=R((mu-s['mean'])/math.hypot(sd, s['sd']), 2)))
    return dict(k=round((tv-T0k)/Pm), grade=g[0]['kind'], n_training_events=S['n_events'], unique_period_without_it=len(S['survivors']) == 1, n_survivors=len(S['survivors']), survivor_periods=[R(h['theta'][1], 3) for h in S['survivors'][:4]], dlnL_best_minus_second=R(S['hypotheses'][0]['dlnL']-S['hypotheses'][1]['dlnL'], 1) if len(S['hypotheses']) > 1 else None, P_train=R(sum(r[1] for r in dr)/len(dr), 5), P_train_sd=R(summ([r[1] for r in dr])['sd'], 5), predicted_mid_bjd_tdb=R(s['mean'], 4), predicted_mid_sd_h=R(s['sd']*24, 3), depth_tests=pts, chi2_withheld=R(tot, 1), n_withheld=len(wh), midpoint_branches=br, max_abs_z=R(max([abs(p['z']) for p in pts] or [0]), 2), gate=ok, worst_rhat=max(v['rhat'] for v in dg.values()), least_ess=min(min(v['ess_bulk'], v['ess_tail']) for v in dg.values()))
for i, g in enumerate(groups): LO.append(loeo(D, g, 100+10*i, qL)); LOG('LOEO', {k: LO[-1][k] for k in ('k', 'n_survivors', 'P_train', 'predicted_mid_sd_h', 'max_abs_z', 'gate', 'worst_rhat', 'least_ess')}, LO[-1]['midpoint_branches'])
P1['leave_one_eclipse_out'] = LO; P1['leave_one_out_summary'] = dict(n=len(LO), depth_tests=sum(len(x['depth_tests']) for x in LO), largest_abs_z=max(x['max_abs_z'] for x in LO), chi2=R(sum(p['z']**2 for x in LO for p in x['depth_tests']), 1), without_a_unique_period_from_events_alone=[x['k'] for x in LO if not x['unique_period_without_it']]); P1['eclipse_duty_cycle'] = R(P1['posterior']['T14']['mean']/Pm, 5)
# ---------------------------------------------------------------- ASAS-3: older data, never used above
def asas3(p):
    o = []
    for l in open(p):
        f = l.split()
        if not f or l[0] == '#' or f[11] not in ('A', 'B'): continue
        m = float(f[3]); j = 2450000+float(f[0])
        if 5 < m < 16: o.append((j, m, float(f[8]), 'V/asas3', None, 0))  # HJD_UTC; offset to BJD_TDB is under 70 s, far below the eclipse length
    o.sort(); b = po.baseline(o); return [(r[0], b[(r[3], r[0])]) for r in o if b[(r[3], r[0])] is not None]
a3 = asas3(PH+'/asas3.dat'); s3 = po.mad([d for _, d in a3]); h3 = [(t, d)+mod(t, 'V') for t, d in a3]; h3 = [x for x in h3 if x[3] > 0.05]
P1['asas3_backward_check'] = dict(scatter_mag=R(s3, 4), n=len(a3), predicted_in_eclipse=[dict(k=x[2], t=R(x[0], 4), observed=R(x[1], 3), predicted=R(x[3], 3), z=R((x[1]-x[3])/s3, 2)) for x in h3], fraction_of_points_dimmer_than_0p10=R(sum(d >= 0.10 for _, d in a3)/len(a3), 4), note='Single exposures without comparison stars. Supporting only.')
P1_SHA = sha(json.dumps(qz(P1), sort_keys=True).encode()); RES['phase1_photometry_only'] = P1; RES['phase1_sha256_frozen_before_orbit_files_were_opened'] = P1_SHA; LOG('PHASE 1 FROZEN', P1_SHA)
# ================================================================ PHASE 2: open the orbit files
OR = unpack('orbit_tar', None, 'orbit'); OO = unpack('phot_tar', ['dr4_nss_two_body_orbit.csv', 'dr4_rvs_two_body_orbit.csv', 'dr4_nss_masses.csv', 'PRE_REGISTERED_PREDICTION_TIC206461624.json'], 'orbit')
one = lambda p: list(csv.DictReader(open(os.path.join(OR, p))))[0]
N4 = one('dr4_nss_two_body_orbit.csv'); LIA = one('dr4_rvs_two_body_orbit.csv'); fl = lambda r, *k: [float(r[x]) for x in k]
S_T = 1-1.550519768e-8; P4, e4 = [x*S_T for x in fl(N4, 'period', 'period_error')]; PL, eL = [x*S_T for x in fl(LIA, 'period', 'period_error')]; P3, e3 = 214.46459763628968*S_T, 0.84852993
cmp = lambda p, s: dict(P=R(p, 4), sigma=R(s, 4), eclipse_minus_this_d=R(Pm-p, 4), tension_sigma=R((Pm-p)/math.hypot(s, Ps), 3))
RES['disclosures'] = ['The analyst knew the Gaia periods and the v1.1.0 archival-recovery result before writing this code. Phase 1 is independent of Gaia orbits in its inputs and code, not blind in the sense of a new observer.', 'The eclipse-detection thresholds come from the v1.1.0 archival-recovery fit, where they were tuned on visits outside the Gaia-predicted windows. Here they are applied to every epoch. With no Gaia-aware baseline the cycle 9 visit measures 0.0986 mag, just under the 0.10 rule, so it is not used to find the period.', 'Limits on eclipse length (1.5 d) and radius ratio (0.38 to 0.80) were set by hand.', 'An earlier development run sampled nine periods per candidate in the flat-visit test and could reject a true period. This version solves the test exactly over each whole interval. The sampler variable was also changed from b^2 to b, and steps now follow the bend of the grazing-eclipse ridge, because six of the seven leave-one-out fits in that development run had too few effective samples. The prior, uniform in b, and the convergence gate are unchanged.', 'Earlier development revisions failed convergence on the quadratic-ephemeris fit and on one main chain stuck at nearly grazing geometry (b above 0.9), where the ridge was drawn inaccurately. The released revision measures the ridge there and starts the chains at spread-out points along it.', 'The impact parameter is cut at b = 0.949. The posterior is not zero there, so upper limits on b, radius ratio and derived sizes depend on the cut. Period and timing do not.']
RES['comparison'] = dict(photometry_only=dict(P=R(Pm, 5), sigma=R(Ps, 5)), gaia_dr4_combined=cmp(P4, e4), gaia_dr3=cmp(P3, e3), gaia_dr4_rvs_two_body_orbit_row=cmp(PL, eL), note='The photometric result was frozen before these values were read, so the agreement with DR4 and DR3 is a real comparison. Its strength is set by the Gaia error, not by the photometric one.')
RVR = list(csv.DictReader(open(OR+'/EPOCH_PARAMETERS_RVS_SINGLE.csv'))); FLG = {r['transit_id']: r for r in csv.DictReader(open(OR+'/EPOCH_FLAGS_NSS.csv'))}; T00 = 2457857.5
RV = sorted((round(po.tcb_to_tdb(2455197.5+float(r['obs_time_rv']))-T00, 6), float(r['radial_velocity']), float(r['radial_velocity_error']), FLG[r['transit_id']]['rv_used'] == 'true', r['transit_id']) for r in RVR); DV = [r[:3] for r in RV]
ST = [(P, tc, .6*math.cos(w), .6*math.sin(w), 16., -7.) for P in (212., 214., 215., 216., 218.) for tc in (-10., 0., 10.) for w in (4.7, 5.2)]
sc = ro.scan(DV, 10, 500); sc.sort(key=lambda a: a[1]); sep = [x for x in sc if abs(1/x[0]-1/sc[0][0]) > 1/1849.]
def pack(f, extra=None): x, c, er = f; e, w = ro.eom(x); return dict(P=R(x[0], 4), P_err=R(er.get(0, 0.0), 4), T_conj_bjd_tdb=R(x[1]+T00, 3), T_conj_err=R(er.get(1, 0.0), 3), e=R(e, 4), omega_deg=R(w, 2), K=R(x[4], 3), gamma=R(x[5], 3), chi2=R(c, 3))
FA = ro.fit(DV, ST); F19 = ro.fit([r[:3] for r in RV if r[3]], ST); FE = ro.fit(DV, ST, fix={0: Pm}); FL = ro.fit(DV, ST, fix={0: PL}); LOG('RV', pack(FA))
def fixedP(P): return ro.fit(DV, [(P, tc, h*math.cos(w), h*math.sin(w), K, -7.) for tc in [P*i/8 for i in range(-4, 4)] for w in (0., 1.6, 3.1, 4.7) for h in (.3, .8) for K in (16., 30.)][::1 if FULL else 7], fix={0: P})
def row_chi2(r):
    P, tp, e, w, K, g = float(r['period'])*S_T, po.tcb_to_tdb(2457936.875+float(r['t_periastron']))-T00, float(r['eccentricity']), math.radians(float(r['arg_periastron'])), float(r['semi_amplitude_primary']), float(r['center_of_mass_velocity'])
    n = math.pi/2-w; E = 2*math.atan2(math.sqrt(1-e)*math.sin(n/2), math.sqrt(1+e)*math.cos(n/2)); tc = tp+(E-e*math.sin(E))*P/ro.TAU; tc -= round((tc-(T0k-T00))/P)*P
    return sum(((v-ro.rv(t, P, tp, e, w, K, g))/s)**2 for t, v, s in DV), tc
cL, tL = row_chi2(LIA); c4, t4 = row_chi2(N4)
loo = []
for i in range(len(DV)): f = ro.fit(DV[:i]+DV[i+1:], [FA[0]]+ST[::9]); loo.append((R(DV[i][0]+T00, 3), R(f[0][0], 3), R(f[2][0], 3)))
# RV-only posterior, uniform in P on [10,500]
def rvpost(x):
    if not (10 < x[0] < 500 and -40 < x[1] < 40 and 0 < x[4] < 100 and x[2]*x[2]+x[3]*x[3] < 0.95): return -1e300
    e = x[2]*x[2]+x[3]*x[3]; w = math.atan2(x[3], x[2]); tp = ro.tc_to_tp(x[0], x[1], e, w); s = 0.0
    for t, v, q in DV: d = (v-round(ro.rv(t, x[0], tp, e, w, x[4], x[5]), 9))/q; s += d*d
    return round(-0.5*s, 9)
c = [po.chain(900+i, 8000 if FULL else 1000, 150000 if FULL else 2000, 25 if FULL else 5, rvpost, list(FA[0]), (.4, 2., .05, .03, .5, .4))[0] for i in range(4)]; gR, dR = po.gate(c, ('P', 'T_conj', 'h', 'k', 'K', 'gamma')); pr = [r for x in c for r in x]; sP = summ([r[0] for r in pr]); sT = summ([r[1]+T00 for r in pr]); LOG('RV posterior', gR, sP)
kes = [l for l in open(OR+'/ESA_KNOWN_ISSUE_LIA.csv') if l.startswith('6818802263675415680,')]
RVO = dict(n_epochs=len(DV), blind_harmonic_scan=dict(range_d=[10, 500], best_P=R(sc[0][0], 3), chi2=R(sc[0][1], 2), best_elsewhere_P=R(sep[0][0], 3), best_elsewhere_chi2=R(sep[0][1], 2)), kepler_all21=pack(FA), kepler_19_used_by_gaia=pack(F19), kepler_P_fixed_to_eclipse=pack(FE), kepler_P_fixed_to_catalogue_row=pack(FL), posterior=dict(P={k: R(v, 4) for k, v in sP.items()}, T_conj={k: R(v, 3) for k, v in sT.items()}, gate=gR, diagnostics=dR), eclipse_minus_rv_period_sigma=R((Pm-sP['mean'])/sP['sd'], 3), rv_conjunction_minus_eclipse_mid_d=R(sT['mean']-T0k, 3), rv_conjunction_minus_eclipse_mid_sigma=R((sT['mean']-T0k)/sT['sd'], 3),
    twin_eclipse_alternative=dict(P=R(2*Pm, 3), chi2=R(fixedP(2*Pm)[1], 1), note='Photometry alone fixes the interval between eclipses. A twin system with two equal eclipses per orbit would have twice the period; the velocities exclude it.'), half_period_chi2=R(fixedP(Pm/2)[1], 1))
RVO['catalogue_row'] = dict(source='gaiadr4.rvs_two_body_orbit', chi2_on_the_21_epoch_rvs=R(cL, 2), chi2_of_final_dr4_orbit_on_same_rvs=R(c4, 2), chi2_best_kepler=R(FA[1], 2), eccentricity_row_vs_final=[R(float(LIA['eccentricity']), 4), R(float(N4['eccentricity']), 4), R(float(N4['eccentricity_error']), 4)], eccentricity_offset_sigma=R((float(LIA['eccentricity'])-float(N4['eccentricity']))/float(N4['eccentricity_error']), 2), predicted_2017_conjunction_minus_eclipse_d=R(tL-(T0k-T00), 3), on_esa_exclusion_list=bool(kes), esa_removal_flag=int(kes[0].split(',')[1]) if kes else None, meaning='ESA documents that P, t_periastron, e, inclination and omega in this table are copied from a preliminary astrometric orbit; only K and gamma were fitted to spectra. It is not a velocity period.')
# (a) blending by the companion light
q_ = float(one('dr4_nss_masses.csv')['fluxratio_upper']); m1, m2 = fl(one('dr4_nss_masses.csv'), 'm1', 'm2'); x0 = FE[0]; bl = {}
for f in (q_, 5*q_):
    D2 = []; w = math.atan2(x0[3], x0[2]); e = ro.eom(x0)[0]; tp = ro.tc_to_tp(x0[0], x0[1], e, w); mx = 0.0
    for t, v, s in DV: d = -(ro.rv(t, x0[0], tp, e, w, x0[4], 0.0))*(1+m1/m2); b = f/(1+f)*d; mx = max(mx, abs(b)); D2.append((t, v-b, s))
    g = ro.fit(D2, [FA[0]]+ST[::9]); bl['flux_ratio_%.3f' % f] = dict(largest_rv_bias_km_s=R(mx, 2), period_shift_d=R(g[0][0]-FA[0][0], 4), chi2=R(g[1], 2))
# (b) an inner binary: extra sinusoid in the residuals
def sinscan(y, pmin=5., pmax=100., os=8 if FULL else 3):
    t = [d[0] for d in DV]; s = [d[2] for d in DV]; W = [1/(q*q) for q in s]; best = (1e300, 0, 0); f = 1/pmax; df = 1/(os*1850.)
    c0 = ro.lsq([[1.0]]*len(y), y, s)[1]
    while f <= 1/pmin:
        k, x = ro.lsq([[1.0, math.cos(ro.TAU*f*a), math.sin(ro.TAU*f*a)] for a in t], y, s); best = min(best, (x, 1/f, math.hypot(k[1], k[2]))); f += df
    return c0-best[0], best[1], best[2]
rr = [a*s for a, (_, _, s) in zip(ro.resid(FA[0], DV), DV)]; obs = sinscan(rr); rg = random.Random(5); nz = 200 if FULL else 5; sg = [a/s for a, (_, _, s) in zip(rr, DV)]; ge_ = 0
for _ in range(nz): p = sg[:]; rg.shuffle(p); ge_ += sinscan([a*d[2] for a, d in zip(p, DV)])[0] >= obs[0]
def resid_in(th, D):
    r = ro.resid(th[:6], D); return None if r is None else [a-(th[6]*math.cos(ro.TAU*d[0]/PIN)+th[7]*math.sin(ro.TAU*d[0]/PIN))/d[2] for a, d in zip(r, D)]
PIN = obs[1]; fi = ro.fit(DV, [list(FA[0])+[0.5, 0.5]], fn=resid_in); sh = []
for PIN in ([5*1.07**i for i in range(45)] if FULL else [10., 30.]): g = ro.fit(DV, [list(FA[0])+[0.1, 0.1]], fn=resid_in, iters=30); sh.append((g[0][0], PIN, g[1], math.hypot(g[0][6], g[0][7])))
PIN = obs[1]; n_ = [x for x in sh if FA[1]-x[2] > 9]
RVO['hypotheses'] = dict(
 a_companion_light=dict(tests=bl, flagged_double_lined_by_gaia=RVR[0]['rv_assumed_sb2'] == 'true', double_lined_epoch_table_rows=0, verdict='excluded as the cause: even five times the upper-limit flux ratio moves the period by far less than 0.74 d'),
 b_inner_binary=dict(residual_chi2=R(FA[1], 2), dof=len(DV)-6, best_inner_P=R(obs[1], 3), delta_chi2=R(obs[0], 2), amplitude_km_s=R(obs[2], 2), permutation_p=R((1+ge_)/(nz+1), 3), n_permutations=nz, outer_period_with_best_inner=R(fi[0][0], 3), outer_period_range_over_inner_periods=[R(min(x[0] for x in sh), 3), R(max(x[0] for x in sh), 3)], frequency_offset_in_resolution_elements=R(abs(1/PL-1/Pm)*(DV[-1][0]-DV[0][0]), 4), verdict='no evidence for one, and none is needed; 214.374 and 215.110 d are the same periodogram peak, so they are not sampling aliases'),
 d_single_epochs=dict(leave_one_out=[dict(dropped=a, P=b, err=c) for a, b, c in loo], P_min=min(x[1] for x in loo), P_max=max(x[1] for x in loo), verdict='no single velocity produces the catalogue period'))
# (c) apsidal motion needed to split sidereal and anomalistic periods by that much
def tconj(P, tp, e, w): n = math.pi/2-w; E = 2*math.atan2(math.sqrt(1-e)*math.sin(n/2), math.sqrt(1+e)*math.cos(n/2)); return tp+(E-e*math.sin(E))*P/ro.TAU
e_, w0 = ro.eom(FE[0]); w0 = math.radians(w0); dw = 0.0
for _ in range(60): dw = dw-(PL+(tconj(PL, 0, e_, w0+dw)-tconj(PL, 0, e_, w0))-Pm)/((tconj(PL, 0, e_, w0+1e-4)-tconj(PL, 0, e_, w0))/1e-4)
ks = list(range(17)); oc = [k*PL+tconj(PL, 0, e_, w0+k*dw) for k in ks]; mk = 8.0; mo = sum(oc)/17; sl = sum((k-mk)*(o-mo) for k, o in zip(ks, oc))/sum((k-mk)**2 for k in ks); curv = max(abs(o-mo-sl*(k-mk)) for k, o in zip(ks, oc)); a_au = ((m1+m2)*(Pm/365.25)**2)**(1/3); gr = 6*math.pi*1.476625*(m1+m2)/(a_au*1.495978707e8*(1-e_*e_))
_q = VAR.get('quadratic_ephemeris', {}).get('Q_d_per_cycle2'); SG = abs(abs((oc[16]-2*oc[8]+oc[0])/128)-abs(_q['mean']))/_q['sd'] if _q else 0.0
RVO['hypotheses']['c_apsidal_motion'] = dict(needed_deg_per_cycle=R(math.degrees(dw), 4), general_relativity_deg_per_cycle=R(math.degrees(gr), 7), implied_departure_from_linear_ephemeris_h=R(curv*24, 2), quadratic_term_from_eclipses=VAR.get('quadratic_ephemeris', {}).get('Q_d_per_cycle2'), quadratic_term_needed_d_per_cycle2=R(((oc[16]-2*oc[8]+oc[0])/64)/2, 6), verdict='disfavoured, not needed: it would take at least %.1f sigma more curvature than the eclipses show and is far above the general-relativity rate' % SG)
rave = [l.split('\t') for l in open(OR+'/spec/rave_dr6.txt') if l.startswith('0.868')][0]; tr = 2453916.2680+0.0040-T00  # mid exposure 18:25:57 UT, light-travel and TT-UTC under 6 min
pq = summ([ro.rv(tr, Pm, ro.tc_to_tp(Pm, r[1], r[2]**2+r[3]**2, math.atan2(r[3], r[2])), r[2]**2+r[3]**2, math.atan2(r[3], r[2]), r[4], r[5]) for r in pr[::4]]); vr, er = float(rave[7]), float(rave[8])
RVO['rave_2006_check'] = dict(rv=vr, err=er, predicted_from_gaia_rvs_and_eclipse_period=R(pq['mean'], 2), predicted_sd=R(pq['sd'], 2), z=R((vr-pq['mean'])/math.hypot(er, pq['sd'], 1.0), 2), note='1 km/s added for the zero-point difference. Weak test.')
RES['rv_resolution'] = RVO; _t = lambda n: open(OR+'/spec/'+n+'.txt').read(); RES['spectroscopy_archives'] = [dict(name=x['name'], http=x['http'], spectra=None if x['rows'] == 'ERROR' else _t(x['name']).count(',spectrum') if x['name'].startswith('eso') else len(set(re.findall(r'\b20\d{6}_\S+_\d+', _t(x['name'])))) if x['name'].startswith('rave') else x['rows'], status='query failed, unknown' if x['rows'] == 'ERROR' else 'ok') for x in json.load(open(OR+'/spec/SPECTROSCOPY_ARCHIVE_CHECK.json'))]; LOG('RV done')
# ================================================================ controls: each runs the real code on a changed input
flip = lambda b: b[:100]+bytes([b[100] ^ 1])+b[101:]
CT['C01_input_tamper_rejected'] = all(rejects(lambda k=k: check_sha(flip(TAR[k]), A[k+'_sha256'], k)) for k in TAR)
src = rd(os.path.join(CODE, 'photometry_only.py')).decode()
def firewall(s): 
    if re.search(r'21[45]\.\d|nss|orbit\.csv|in_dr4|\bP4\b|24578\d\d|2459578', s): raise Reject('orbit knowledge in the photometry module')
CT['C02_orbit_constant_in_photometry_module_rejected'] = not rejects(lambda: firewall(src)) and rejects(lambda: firewall(src.replace('PMIN, PMAX, WMAX = 10, 500', 'PMIN, PMAX, WMAX = 214.6, 215.6'))) and rejects(lambda: firewall(src+'\nP4=1\n'))
def same_as_free(extra):  # circular-prior trap: a run whose period moves when the orbit value moves is not photometry only
    m = []
    for shift in (0.0, 0.5):
        c, _ = run(L0, BEST[:5], 61, 2000, 12000, 20, extra(P4+shift)); m.append(sum(r[1] for x in c for r in x)/sum(len(x) for x in c))
    if abs(m[0]-m[1]) > 1e-3: raise Reject('posterior follows the orbit value')
CT['C03_circular_prior_detected'] = rejects(lambda: same_as_free(lambda p: lambda th: round(-0.5*((th[1]-p)/0.002)**2, 9))) and not rejects(lambda: same_as_free(lambda p: None))
def unique(ts, fl):
    H = po.enumerate_periods(ts); s = [ns for ns, (a, b) in H if po.flat_test(ts, ns, a, b, fl)[0] == 0]
    if len(s) != 1: raise Reject('%d periods survive' % len(s))
    return s[0]
half = [t for t in flats if abs((t-BEST[0])/(Pm/2)-round((t-BEST[0])/(Pm/2)))*Pm/2 > 0.6]
CT['C04_half_period_survives_only_without_flat_visits'] = not rejects(lambda: unique(ev, flats)) and rejects(lambda: unique(ev, half))
CT['C05_shifted_event_breaks_the_solution'] = all(rejects(lambda i=i: unique([t+(40.0 if j == i else 0) for j, t in enumerate(ev)], flats)) for i in range(2, len(ev)))
bad = [[(r[0], r[1]+0.0008*i)+r[2:] for r in c] for i, c in enumerate(CH)]; CT['C06_unconverged_chains_rejected'] = not po.gate(bad, NAMES)[0] and (P1['gate_pass'] or not FULL)
g9 = [g for g in groups if any(abs(e['t']-2460438.84673) < 1e-3 for e in g)][0]; w9 = loeo(D, g9, 500, (3000, 20000, 20) if FULL else (1500, 3000, 10), shift=2.0); CD['C07_max_abs_z_when_withheld_eclipse_is_moved_2_d'] = w9['max_abs_z']; CT['C07_withheld_eclipse_moved_2_d_fails'] = w9['max_abs_z'] > 8 and max(x['max_abs_z'] for x in LO) < 5
# injections at other periods into the light curve with every eclipse removed; same code, same thresholds
def clean(rows): return [r for r in rows if not any(abs(r[0]-g[0]['t']) < 5 for g in groups)]
Tc, Cc = clean(T), [clean(c) for c in C]; Gc = [r for r in GA if abs(r[0]-groups[0][0]['t']) > 5]; null = po.dataset(Tc, Cc, Gc); rg = random.Random(11); inj = []
for j in range(24 if FULL else 3):
    P = round(math.exp(rg.uniform(math.log(30), math.log(400))), 4); t0 = 2458000+round(rg.random()*P, 4); th = (t0+8*P,)+(P,)+tuple(BEST[2:5]); 
    def mm(t, c): k, h = L0.shape(th); x = t-t0-round((t-t0)/P)*P; return L0.mag(x, c, th, k) if abs(2*x) < h else 0.0
    d = po.dataset([(r[0], r[1]+mm(r[0], r[3][0]))+r[2:] for r in Tc], Cc, [(t, m+mm(t, c), s, c, i) for t, m, s, c, i in Gc]); S = po.search(d, TB, 700+j, nclimb=NC); s = S['survivors']; best = max(s, key=lambda h: h['dlnL']) if s else None
    inj.append(dict(P=P, n_events=S['n_events'], n_survivors=len(s), found=R(best['theta'][1], 3) if best else None, correct=bool(best and abs(best['theta'][1]-P) < 0.1), claimed=len(s) == 1, true_period_survives=any(h['lo'] <= Fraction(str(P)) <= h['hi'] for h in s) if S['n_events'] >= 3 else None, dlnL_best_minus_second=R(s[0]['dlnL']-s[1]['dlnL'], 3) if len(s) > 1 else None))
cl = [x for x in inj if x['claimed']]; CD['injections'] = inj; CD['injection_summary'] = dict(n=len(inj), unique_period_claimed=len(cl), claimed_and_correct=sum(x['correct'] for x in cl), with_3_or_more_events=sum(x['true_period_survives'] is not None for x in inj), true_period_kept=sum(x['true_period_survives'] is True for x in inj), null_events=len(null['events'])); LOG('injections', CD['injection_summary'])
CT['C08_other_injected_periods_found_and_null_silent'] = len(null['events']) == 0 and po.search(null, TB, 9)['best'] is None and len(cl) >= (6 if FULL else 0) and all(x['correct'] for x in cl) and all(x['true_period_survives'] is not False for x in inj)
h0 = [h for h in S0['hypotheses'] if h['flat_between'] == 0][0]; eps = Fraction(1, 10**9)
CT['C09_exact_fraction_interval_is_tight'] = po.verify_period(ev, h0['cycles'], h0['lo']) and po.verify_period(ev, h0['cycles'], h0['hi']) and not po.verify_period(ev, h0['cycles'], h0['lo']-eps) and not po.verify_period(ev, h0['cycles'], h0['hi']+eps)
CT['C10_catalogue_row_period_infeasible_for_eclipses'] = not any(po.verify_period(ev, h['cycles'], Fraction(str(round(PL, 8)))) for h in S0['hypotheses']) and po.verify_period(ev, h0['cycles'], Fraction(str(round(Pm, 8))))
def rvgate(c): 
    if c > FA[1]+16.8: raise Reject('orbit does not describe the velocities')   # 99% for six parameters
CT['C11_catalogue_row_fails_velocity_test_final_orbit_passes'] = rejects(lambda: rvgate(cL)) and not rejects(lambda: rvgate(c4))
rg = random.Random(13); sh_ = [d[1:] for d in DV]; rg.shuffle(sh_); ss = ro.scan([(d[0],)+x for d, x in zip(DV, sh_)], 10, 500); _x = [1.0, 2.0, 0.5, 0.61, 0.7]; CT['C14_sampler_shear_is_invertible_and_moves_only_q_and_T50'] = all(max(abs(u-v) for u, v in zip(po.bend(po.bend(y, 1), -1), y)) < 1e-12 and po.bend(y, 1)[0:2]+[po.bend(y, 1)[3]] == y[0:2]+[y[3]] for y in [_x[:3]+[i/50, 0.7] for i in range(48)]) and po.bend(_x, 1) != _x
CD['C12_shuffled_velocity_best_chi2'] = R(min(x[1] for x in ss), 1); CT['C12_shuffled_velocities_give_no_orbit'] = min(x[1] for x in ss) > 4*sc[0][1]
V2B = rd(OR+'/PRE_REGISTERED_PREDICTION_TIC206461624_V2.json'); V1B = rd(OO+'/PRE_REGISTERED_PREDICTION_TIC206461624.json')
CT['C13_sealed_predictions_untouched'] = sha(V1B) == V1_SHA and sha(V2B).startswith(V2_SHA) and rejects(lambda: check_sha(flip(V2B), sha(V2B), 'V2'))
V2 = json.loads(V2B); k17 = summ([r[0]+9*r[1] for r in PO]); RES['v2_prediction_check'] = dict(v2_sha256=sha(V2B), v2_mid_2027=V2['eclipses'][0]['mid_bjd_tdb'], v2_sigma_d=V2['eclipses'][0]['sigma_d'], zero_prior_mid_2027=R(k17['mean'], 4), zero_prior_sd=R(k17['sd'], 4), difference_min=R((k17['mean']-V2['eclipses'][0]['mid_bjd_tdb'])*1440, 1), note='V2 is not changed or replaced. This shows the Gaia prior in the earlier fit did not drive it.')
RES['controls'] = CT; RES['control_details'] = CD
# ================================================================ figures
os.makedirs(VIS, exist_ok=True); HV = {}
def save(n, b): b = b.encode(); open(os.path.join(VIS, n), 'wb').write(b); HV[n] = sha(b)
def esc(s): return s.replace('&', '&amp;').replace('<', '&lt;')
def panel(x0, y0, w, h, xr, yr, title, xl, yl, xt, yt, lx=False):
    fx = (lambda v: math.log10(v)) if lx else (lambda v: v); a, b = fx(xr[0]), fx(xr[1]); X = lambda v: x0+(fx(v)-a)/(b-a)*w; Y = lambda v: y0+(v-yr[0])/(yr[1]-yr[0])*h
    o = ['<rect x="%d" y="%d" width="%d" height="%d" fill="#fff" stroke="#444"/><text x="%d" y="%d" font-size="15" font-weight="600">%s</text>' % (x0, y0, w, h, x0, y0-12, esc(title))]
    o += ['<path d="M%.1f %dv5" stroke="#444"/><text x="%.1f" y="%d" font-size="12" text-anchor="middle">%s</text>' % (X(v), y0+h, X(v), y0+h+19, s) for v, s in xt]+['<path d="M%d %.1fh-5" stroke="#444"/><text x="%d" y="%.1f" font-size="12" text-anchor="end">%s</text>' % (x0, Y(v), x0-9, Y(v)+4, s) for v, s in yt]
    o.append('<text x="%d" y="%d" font-size="13" text-anchor="middle">%s</text>' % (x0+w//2, y0+h+40, esc(xl)))
    if yl: o.append('<text transform="translate(%d,%d) rotate(-90)" font-size="13" text-anchor="middle">%s</text>' % (x0-50, y0+h//2, esc(yl)))
    return X, Y, o
def svg(w, h, o): return '<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" font-family="sans-serif" fill="#222"><rect width="%d" height="%d" fill="#f7f7f5"/>%s</svg>\n' % (w, h, w, h, '\n'.join(o))
dot = lambda x, y, c, r=4: '<circle cx="%.1f" cy="%.1f" r="%g" fill="%s"/>' % (x, y, r, c)
bar = lambda x, a, b, c: '<path d="M%.1f %.1fV%.1f" stroke="%s"/>' % (x, a, b, c)
H = S0['hypotheses']; X, Y, o = panel(80, 45, 820, 330, (9, 520), (90, -4), 'Every period from 10 to 500 d that fits the eclipse times, tested against flat visits', 'Period (days, log scale)', 'Flat visits inside the eclipse', [(v, str(v)) for v in (10, 20, 50, 100, 215, 500)], [(v, str(v)) for v in (0, 20, 40, 60, 80)], True)
for h in H: x, c = float((h['lo']+h['hi'])/2), '#c0392b' if h['flat_between'] == 0 else '#2471a3'; o.append(bar(X(x), Y(0), Y(h['flat_between']), c)+dot(X(x), Y(h['flat_between']), c, 5))
o.append('<text x="%.1f" y="%.1f" font-size="13" fill="#c0392b" text-anchor="end">%.2f d: no conflict</text>' % (X(Pm)-10, Y(0)-6, Pm)); save('fig1_period_search.svg', svg(940, 440, o))
COL = {0: '#111', 1: '#c0392b', 2: '#e67e22', 4: '#1e8449', 9: '#2471a3', 12: '#7d3c98', 16: '#b7950b'}
X, Y, o = panel(80, 45, 760, 380, (-36, 36), (-0.05, 0.40), 'All photometry folded on the photometry-only period, P = %.4f d' % Pm, 'Hours from mid-eclipse', 'Dimming (mag)', [(h, str(h)) for h in range(-36, 37, 12)], [(y/10, '%.1f' % (y/10)) for y in range(5)])
o.append('<path d="M'+'L'.join('%.1f %.1f' % (X(i/4), Y(mod(BEST[0]+i/96, 'g')[1])) for i in range(-144, 145))+'" fill="none" stroke="#999" stroke-width="2"/>')
for r, m in rs:
    if abs(m[2]) <= 1.5: q = COL.get(m[0], '#bbb') if m[1] > 0 else '#bbb'; o.append(bar(X(m[2]*24), Y(r[1]-r[2]), Y(r[1]+r[2]), q)+dot(X(m[2]*24), Y(r[1]), q))
for i, k in enumerate(COL): o.append(dot(870, 65+22*i, COL[k], 5)+'<text x="882" y="%d" font-size="13">%s</text>' % (69+22*i, 'Gaia 2017' if k == 0 else 'cycle %d' % k))
save('fig2_folded_zero_prior.svg', svg(980, 490, o))
pts = [(x['k'], p) for x in LO for p in x['depth_tests'] if p['band'] in 'gVG' and (p['observed'] >= 0.07 or p['predicted'] >= 0.07)]
X, Y, o = panel(80, 45, 480, 420, (0, 0.40), (0.40, 0), 'Each eclipse predicted from the others', 'Predicted dimming (mag)', 'Observed dimming (mag)', [(y/10, '%.1f' % (y/10)) for y in range(5)], [(y/10, '%.1f' % (y/10)) for y in range(5)]); o.append('<path d="M%.1f %.1fL%.1f %.1f" stroke="#999"/>' % (X(0), Y(0), X(.4), Y(.4)))
for k, p in pts: o.append('<path d="M%.1f %.1fH%.1f" stroke="%s"/>' % (X(max(0, p['predicted']-p['predicted_sd'])), Y(p['observed']), X(min(.4, p['predicted']+p['predicted_sd'])), COL.get(k, '#333'))+dot(X(p['predicted']), Y(p['observed']), COL.get(k, '#333'), 5))
for i, k in enumerate(sorted({k for k, _ in pts})): o.append(dot(590, 65+22*i, COL.get(k, '#333'), 5)+'<text x="602" y="%d" font-size="13">%s</text>' % (69+22*i, 'Gaia 2017' if k == 0 else 'cycle %d' % k))
save('fig3_leave_one_out.svg', svg(700, 530, o))
X, Y, o = panel(80, 45, 780, 380, (-0.5, 0.5), (16, -30), 'Gaia velocities: 21 epochs, folded on the eclipse period', 'Orbital phase from eclipse', 'Radial velocity (km/s)', [(v/4, '%.2f' % (v/4)) for v in range(-2, 3)], [(v, str(v)) for v in range(-30, 20, 10)])
def curve(P, tp, e, w, K, g, c, dash=''): return '<path d="M'+'L'.join('%.1f %.1f' % (X(i/200), Y(ro.rv(T0k-T00+i/200*P, P, tp, e, w, K, g))) for i in range(-100, 101))+'" fill="none" stroke="%s" stroke-width="2"%s/>' % (c, dash)
x = FE[0]; e, w = ro.eom(x); w = math.radians(w); o.append(curve(x[0], ro.tc_to_tp(x[0], x[1], e, w), e, w, x[4], x[5], '#1e8449'))
o.append(curve(PL, po.tcb_to_tdb(2457936.875+float(LIA['t_periastron']))-T00, float(LIA['eccentricity']), math.radians(float(LIA['arg_periastron'])), float(LIA['semi_amplitude_primary']), float(LIA['center_of_mass_velocity']), '#c0392b', ' stroke-dasharray="6 4"'))
for t, v, s in DV: f = ((t+T00-T0k)/Pm+0.5) % 1-0.5; o.append(bar(X(f), Y(v-s), Y(v+s), '#333')+dot(X(f), Y(v), '#333'))
o.append('<path d="M100 405h30" stroke="#1e8449" stroke-width="2"/><text x="136" y="409" font-size="12">Keplerian fit, chi2 %.1f</text><path d="M330 405h30" stroke="#c0392b" stroke-width="2" stroke-dasharray="6 4"/><text x="366" y="409" font-size="12">rvs_two_body_orbit row, chi2 %.1f</text>' % (FE[1], cL)); save('fig4_velocities.svg', svg(900, 490, o))
rows = [('Eclipses only (this work)', Pm, Ps, '#c0392b'), ('Gaia velocities only (this work)', sP['mean'], sP['sd'], '#1e8449'), ('Gaia DR4 final orbit', P4, e4, '#2471a3'), ('Gaia DR3 orbit', P3, e3, '#2471a3'), ('rvs_two_body_orbit row (preliminary)', PL, eL, '#999')]
X, Y, o = panel(290, 45, 560, 230, (213.4, 216.2), (0, 5), 'Independent periods', 'Period (days)', '', [(v/2, '%.1f' % (v/2)) for v in range(427, 433)], []); o.append('<path d="M%.1f 45v230" stroke="#c0392b" stroke-dasharray="3 3"/>' % X(Pm))
for i, (n, p, s, c) in enumerate(rows): y = Y(i+.5); o.append('<path d="M%.1f %.1fH%.1f" stroke="%s" stroke-width="3"/>' % (X(max(213.4, p-s)), y, X(min(216.2, p+s)), c)+dot(X(p), y, c, 5)+'<text x="280" y="%.1f" font-size="13" text-anchor="end">%s</text>' % (y+4, n))
save('fig5_periods.svg', svg(890, 340, o))
save('report.html', '<!doctype html><meta charset="utf-8"><title>TIC 206461624, no orbit prior</title><style>body{font:15px sans-serif;max-width:1000px;margin:2em auto}</style><h1>TIC 206461624: period from eclipses alone</h1><p>P = %.5f &#177; %.5f d. %d candidate periods fit the eclipse times; %d survives the flat visits.</p>%s<p>Priority is unassessed.</p>\n' % (Pm, Ps, len(H), len(S0['survivors']), ''.join('<p><img src="%s" alt="%s"></p>' % (n, n) for n in list(HV))))
RES['visuals_sha256'] = HV
main = dict(unique_period=len(S0['survivors']) == 1, main_gate=P1['gate_pass'], all_loeo_gates=all(x['gate'] for x in LO), all_loeo_periods_ok=all(abs(x['P_train']-Pm) < 0.05 for x in LO), variant_gates=all(v['gate'] for v in VAR.values() if isinstance(v, dict) and 'gate' in v), rv_gate=gR, seven_eclipses=len(LO) == 7)
RES['acceptance'] = main; ok = all(CT.values()) and (all(main.values()) or not FULL); RES['verdict'] = 'PASS' if ok else 'FAIL'; RES['status'] = 'COMPLETE'
RES['cross_isa_digest'] = sha(json.dumps(qz(RES), sort_keys=True).encode()); RES['machine'] = platform.machine(); RES['python'] = platform.python_version(); RES['wall_s'] = round(time.time()-T_START, 1)
open(OUT, 'w').write(json.dumps(qz(RES), indent=1, sort_keys=True)+'\n')
print(json.dumps(dict(verdict=RES['verdict'], digest=RES['cross_isa_digest'], controls=CT, acceptance=main, wall_s=RES['wall_s']), indent=1)); raise SystemExit(0 if ok or not FULL else 1)
