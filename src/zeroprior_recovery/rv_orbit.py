# Copyright (c) 2026 Keven Crick. SPDX-License-Identifier: Apache-2.0
"""Single-lined Keplerian fits to per-transit radial velocities. Pure stdlib. No eclipse information enters here."""
import math, random
TAU = 2*math.pi
def tc_to_tp(P, Tc, e, w):  # companion in front of the primary: nu = pi/2 - w
    n = math.pi/2-w; E = 2*math.atan2(math.sqrt(1-e)*math.sin(n/2), math.sqrt(1+e)*math.cos(n/2)); return Tc-(E-e*math.sin(E))*P/TAU
def rv(t, P, tp, e, w, K, g):
    M = (TAU*(t-tp)/P) % TAU; E = M+e*math.sin(M)
    for _ in range(40):
        d = (E-e*math.sin(E)-M)/(1-e*math.cos(E)); E -= d
        if abs(d) < 1e-12: break
    nu = 2*math.atan2(math.sqrt(1+e)*math.sin(E/2), math.sqrt(1-e)*math.cos(E/2)); return g+K*(math.cos(nu+w)+e*math.cos(w))
def solve(A, b):
    n = len(b); M = [r[:]+[x] for r, x in zip(A, b)]
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(M[r][i])); M[i], M[p] = M[p], M[i]
        if abs(M[i][i]) < 1e-300: return None
        for r in range(n):
            if r != i:
                f = M[r][i]/M[i][i]
                for c in range(i, n+1): M[r][c] -= f*M[i][c]
    return [M[i][n]/M[i][i] for i in range(n)]
def lsq(X, y, e):  # weighted linear least squares -> coefficients, chi2
    n = len(X[0]); A = [[sum(x[i]*x[j]/(s*s) for x, s in zip(X, e)) for j in range(n)] for i in range(n)]; b = [sum(x[i]*v/(s*s) for x, v, s in zip(X, y, e)) for i in range(n)]
    c = solve(A, b)
    return (None, 1e300) if c is None else (c, sum((v-sum(a*q for a, q in zip(c, x)))*(v-sum(a*q for a, q in zip(c, x)))/(s*s) for x, v, s in zip(X, y, e)))
def scan(D, lo, hi, os=20, nh=2):
    """harmonic period scan, frequency step 1/(os*span)"""
    t, v, e = zip(*D); span = max(t)-min(t); df = 1/(os*span); out = []; f = 1/hi
    while f <= 1/lo:
        c, x = lsq([[1.0]+[g(TAU*h*f*a) for h in range(1, nh+1) for g in (math.cos, math.sin)] for a in t], v, e); out.append((1/f, x)); f += df
    return out
def resid(th, D):  # th = (P, Tc, sqrt(e)cos w, sqrt(e)sin w, K, g[, extra: a, b, Pin])
    e = th[2]*th[2]+th[3]*th[3]
    if not e < 0.95 or th[0] <= 0: return None
    w = math.atan2(th[3], th[2]); tp = tc_to_tp(th[0], th[1], e, w); return [(v-rv(t, th[0], tp, e, w, th[4], th[5]))/s for t, v, s in D]
def fit(D, starts, fix=None, iters=80, fn=resid):
    """Levenberg-Marquardt with numerical derivatives; fix = {index: value} -> (theta, chi2, 1-sigma errors)"""
    fix = fix or {}; H = (1e-3, 1e-3, 1e-5, 1e-5, 1e-4, 1e-4, 1e-4, 1e-4); best = None
    for s in starts:
        x = [fix.get(i, a) for i, a in enumerate(s)]; fr = [i for i in range(len(x)) if i not in fix]; r = fn(x, D)
        if r is None: continue
        c = sum(a*a for a in r); lam = 1e-2; N = None
        for _ in range(iters):
            J = []
            for i in fr:
                y = x[:]; y[i] += H[i]; a = fn(y, D); y[i] -= 2*H[i]; b = fn(y, D)
                if a is None or b is None: break
                J.append([(p-q)/(2*H[i]) for p, q in zip(a, b)])
            if len(J) < len(fr): break
            N = [[sum(p*q for p, q in zip(a, b)) for b in J] for a in J]; gr = [-sum(p*q for p, q in zip(a, r)) for a in J]; ok = False
            for _ in range(12):
                d = solve([[N[i][j]*(1+lam if i == j else 1) for j in range(len(fr))] for i in range(len(fr))], gr)
                if d is None: lam *= 10; continue
                y = x[:]
                for i, q in zip(fr, d): y[i] += q
                rr = fn(y, D); cc = sum(a*a for a in rr) if rr else 1e300
                if cc < c: ok = True; break
                lam *= 5
            if not ok: break
            dc = c-cc; x, r, c = y, rr, cc; lam = max(lam/10, 1e-9)
            if dc < 1e-10: break
        if best is None or c < best[1]: best = (x, c, N, fr)
    x, c, N, fr = best; er = {}
    for a, i in enumerate(fr):
        u = solve(N, [1.0 if b == a else 0.0 for b in range(len(fr))]) if N else None; er[i] = math.sqrt(u[a]) if u and u[a] > 0 else float('nan')
    return x, c, er
def eom(x): return x[2]*x[2]+x[3]*x[3], math.degrees(math.atan2(x[3], x[2])) % 360
