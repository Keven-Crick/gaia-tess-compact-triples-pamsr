#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick - SPDX-License-Identifier: Apache-2.0
"""
TIC 206461624 covariance Monte Carlo, coverage versus
detection, time-scale and anchor audit, and RV discrimination note.

Reads two pinned inputs and never writes to either:
  * archival-epochs.tar  (Gaia DR3 orbit row with corr_vec, epoch photometry)
  * PRE_REGISTERED_PREDICTION_TIC206461624.json  (sealed prediction)

Every probability here is conditional on Hypothesis A of the sealed prediction
(the 2017-04-14 event was an eclipse by the 214.46 d outer companion).
Pure standard library. Run with: python3 -I -B -u -E -s -S
"""

import csv
import hashlib
import html
import io
import json
import math
import pathlib
import platform
import struct
import sys
import tarfile
import time
import zlib
from fractions import Fraction

# =============================================================================
# 1. PINS AND CONSTANTS
# =============================================================================

ARCHIVAL_SHA256 = "2cebfa67c390b88e5f2791a0d70977f67d8accb73df2d99087f2167349ac0f37"
PREDICTION_SHA256 = "5180e16ba064a414151a2b9b6f6aa6cf37214b7391c4941946103700b5199ffe"
MEMBER_ORBITS = "gaia_dr3_compact_triples.json"
MEMBER_ORBITS_SHA256 = "3dea065e034575202337b8bc9cc9f4b29019f94127026c19463b8ed0e764666e"
MEMBER_PHOT = "gaia_dr3_epoch_phot_TIC206461624_6818802263675415680.csv"
MEMBER_PHOT_SHA256 = "b4ae5be1a1d065f70eb0190c5f530795b4cd6bc67a8985948fad4d543a3b1c79"
SOURCE_ID = 6818802263675415680

N_MC = 100000
SEED = 20261222
TWO_PI = 2.0 * math.pi

GAIA_REF_EPOCH_BJD = 2457388.5       # J2016.0, TCB
GAIA_PHOT_OFFSET_BJD = 2455197.5     # epoch-photometry zero point, TCB

# Parameter order of corr_vec for AstroSpectroSB1 with bit_index 65535 (Gaia DR3
# data model); the vector is the upper triangle stored column by column.
CORR_PARAMS = (
    "ra", "dec", "parallax", "pmra", "pmdec",
    "a_thiele_innes", "b_thiele_innes", "f_thiele_innes", "g_thiele_innes",
    "c_thiele_innes", "h_thiele_innes", "center_of_mass_velocity",
    "eccentricity", "period", "t_periastron",
)
MC_PARAMS = ("c_thiele_innes", "h_thiele_innes", "eccentricity", "period", "t_periastron")

L_B = 1.550519768e-8
JD0_TCB = 2443144.5003725
TDB0_S = -6.55e-5
TT_MINUS_UTC_S = 69.184              # valid from 2017-01-01 while no new leap second is announced
JD_LEAP_VALID_FROM = 2457754.5
AU_LIGHT_S = 499.004784
OBLIQUITY_DEG = 23.4392911
PRECESSION_DEG_PER_CY = 5028.796195 / 3600.0

# label, kind, cycle number k in the sealed prediction
WINDOWS = (
    ("2027-01-05 peri k17", "peri", 17),
    ("2027-04-08 apa k17", "apa", 17),
    ("2027-08-07 peri k18", "peri", 18),
    ("2027-11-08 apa k18", "apa", 18),
)
W_JAN, W_APR, W_AUG, W_NOV = 0, 1, 2, 3


class IntegrityError(ValueError):
    """An input does not match its pinned SHA-256."""


class NotPositiveDefinite(ValueError):
    """A correlation matrix failed the exact pivot test."""


class UnphysicalOrbit(ValueError):
    """Eccentricity outside the open interval (0, 1)."""


class TimeLabelError(ValueError):
    """A claimed geocentric UTC disagrees with the full conversion."""


class AnchorError(ValueError):
    """An anchor epoch is too far from the eclipse midpoint."""


class IndependenceError(ValueError):
    """A naive product of window probabilities disagrees with the joint value."""


def rnd(x, nd=6):
    return round(float(x), nd)


def sha256_hex(data):
    return hashlib.sha256(data).hexdigest()


def require_sha256(data, expected, label):
    got = sha256_hex(data)
    if got != expected:
        raise IntegrityError(f"{label}: sha256 {got} is not the pinned {expected}")
    return got


# =============================================================================
# 2. DETERMINISTIC RANDOM NUMBERS
# =============================================================================

class SplitMix64:
    """64-bit SplitMix64 generator (integer arithmetic only)."""

    MASK = 0xFFFFFFFFFFFFFFFF

    def __init__(self, seed):
        self.state = int(seed) & self.MASK

    def next_u64(self):
        self.state = (self.state + 0x9E3779B97F4A7C15) & self.MASK
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & self.MASK
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & self.MASK
        return z ^ (z >> 31)

    def uniform(self):
        return (self.next_u64() >> 11) * (2.0 ** -53)

    def normal_pair(self):
        """Marsaglia polar method."""
        while True:
            u = 2.0 * self.uniform() - 1.0
            v = 2.0 * self.uniform() - 1.0
            s = u * u + v * v
            if 0.0 < s < 1.0:
                f = math.sqrt(-2.0 * math.log(s) / s)
                return u * f, v * f


def draw_normals(n, seed):
    """n rows of six standard normals: five orbit parameters and one anchor error."""
    rng = SplitMix64(seed)
    rows = []
    for _ in range(n):
        a, b = rng.normal_pair()
        c, d = rng.normal_pair()
        e, f = rng.normal_pair()
        rows.append((a, b, c, d, e, f))
    return rows


# =============================================================================
# 3. GAIA CORRELATION MATRIX AND KEPLER GEOMETRY
# =============================================================================

def corr_index(i, j):
    """Position of element (i, j), i < j, in a column-major upper triangle without diagonal."""
    if i > j:
        i, j = j, i
    return j * (j - 1) // 2 + i


def corr_submatrix(corr_vec, names):
    n_par = len(CORR_PARAMS)
    if len(corr_vec) != n_par * (n_par - 1) // 2:
        raise ValueError(f"corr_vec has {len(corr_vec)} elements, expected {n_par * (n_par - 1) // 2}")
    idx = [CORR_PARAMS.index(nm) for nm in names]
    return [
        [Fraction(1) if a == b else Fraction(corr_vec[corr_index(a, b)]) for b in idx]
        for a in idx
    ]


def exact_ldl(mat):
    """Exact rational L D L^T. Every pivot must be > 0, which proves positive definiteness."""
    n = len(mat)
    low = [[Fraction(0)] * n for _ in range(n)]
    piv = []
    for j in range(n):
        d = mat[j][j] - sum((low[j][k] * low[j][k] * piv[k] for k in range(j)), Fraction(0))
        if d <= 0:
            raise NotPositiveDefinite(f"pivot {j} is {float(d):.6g}")
        piv.append(d)
        low[j][j] = Fraction(1)
        for i in range(j + 1, n):
            s = mat[i][j] - sum((low[i][k] * low[j][k] * piv[k] for k in range(j)), Fraction(0))
            low[i][j] = s / d
    return low, piv


def cholesky_from_ldl(low, piv):
    n = len(piv)
    root = [math.sqrt(float(d)) for d in piv]
    return [[float(low[i][j]) * root[j] if j <= i else 0.0 for j in range(n)] for i in range(n)]


def require_eccentricity(ecc):
    if not (0.0 < ecc < 1.0):
        raise UnphysicalOrbit(f"eccentricity {ecc} is outside (0, 1)")


def kepler_nu(mean_anom, ecc):
    """True anomaly from mean anomaly (Newton iteration)."""
    require_eccentricity(ecc)
    m = math.remainder(mean_anom, TWO_PI)
    big_e = m + ecc * math.sin(m)
    for _ in range(60):
        step = (big_e - ecc * math.sin(big_e) - m) / (1.0 - ecc * math.cos(big_e))
        big_e -= step
        if abs(step) < 1e-14:
            break
    return 2.0 * math.atan2(math.sqrt(1.0 + ecc) * math.sin(0.5 * big_e),
                            math.sqrt(1.0 - ecc) * math.cos(0.5 * big_e))


def mean_anomaly_of_nu(nu, ecc):
    """Mean anomaly in (-pi, pi] of a true anomaly, closed form."""
    require_eccentricity(ecc)
    nu = math.remainder(nu, TWO_PI)
    big_e = 2.0 * math.atan2(math.sqrt(1.0 - ecc) * math.sin(0.5 * nu),
                             math.sqrt(1.0 + ecc) * math.cos(0.5 * nu))
    return big_e - ecc * math.sin(big_e)


def peri_conj_phase(c_ti, h_ti, ecc):
    """Orbit fraction from periastron passage to the conjunction with companion argument u = 90 deg."""
    omega_companion = math.atan2(c_ti, h_ti) + math.pi
    return mean_anomaly_of_nu(0.5 * math.pi - omega_companion, ecc) / TWO_PI


# =============================================================================
# 4. MONTE CARLO OF THE FOUR 2027 WINDOWS
# =============================================================================

def load_posterior(row):
    if row["nss_solution_type"] != "AstroSpectroSB1" or int(row["bit_index"]) != 65535:
        raise ValueError("unexpected Gaia solution type or bit_index")
    mean = [float(row[nm]) for nm in MC_PARAMS]
    err = [float(row[nm + "_error"]) for nm in MC_PARAMS]
    corr = corr_submatrix(row["corr_vec"], MC_PARAMS)
    low, piv = exact_ldl(corr)
    return {"mean": mean, "err": err, "corr": corr, "pivots": piv, "chol": cholesky_from_ldl(low, piv)}


def load_windows(pred):
    a = pred["prediction_set_A_outer_orbit_eclipse"]
    peri = {int(w["cycle_k_since_2017"]): w for w in a["periastron_conjunction_windows_2026_2028"]}
    apa = {int(w["cycle_k_since_2017_04_14"]): w for w in a["apastron_conjunction_windows_2026_2029"]}
    out = []
    for label, kind, k in WINDOWS:
        w = (peri if kind == "peri" else apa)[k]
        out.append({"label": label, "kind": kind, "k": k,
                    "mid": Fraction(w["bjd_mid"]), "sigma": Fraction(w["sigma_1sig_d"])})
    return out


def peri_cycle_numbers(post, windows):
    """Whole cycles from the Gaia periastron epoch to each periastron window."""
    c0, h0, e0, p0, tp0 = post["mean"]
    frac0 = peri_conj_phase(c0, h0, e0)
    out = {}
    for i in (W_JAN, W_AUG):
        cyc = (float(windows[i]["mid"]) - (GAIA_REF_EPOCH_BJD + tp0)) / p0 - frac0
        n = int(round(cyc))
        out[i] = {"n": n, "offset_from_sealed_mid_d": (n - cyc) * p0}
    return out


def simulate(post, windows, normals, full_cov):
    """Timing deviations (days) of the four conjunctions from their nominal times."""
    mean, err, chol = post["mean"], post["err"], post["chol"]
    c0, h0, e0, p0, tp0 = mean
    sc, sh, se, sp, st = err
    cyc = peri_cycle_numbers(post, windows)
    n_jan, n_aug = cyc[W_JAN]["n"], cyc[W_AUG]["n"]
    k_apr, k_nov = windows[W_APR]["k"], windows[W_NOV]["k"]
    frac0 = peri_conj_phase(c0, h0, e0)
    nom_jan = tp0 + (n_jan + frac0) * p0
    nom_aug = tp0 + (n_aug + frac0) * p0
    dev = ([], [], [], [])
    anchor_z = []
    n_bad = 0
    l1, l2, l3, l4 = chol[1], chol[2], chol[3], chol[4]
    for z0, z1, z2, z3, z4, z5 in normals:
        if full_cov:
            y1 = l1[0] * z0 + l1[1] * z1
            y2 = l2[0] * z0 + l2[1] * z1 + l2[2] * z2
            y3 = l3[0] * z0 + l3[1] * z1 + l3[2] * z2 + l3[3] * z3
            y4 = l4[0] * z0 + l4[1] * z1 + l4[2] * z2 + l4[3] * z3 + l4[4] * z4
        else:
            y1, y2, y3, y4 = z1, z2, z3, z4
        ecc = e0 + se * y2
        if not (0.0 < ecc < 1.0):
            n_bad += 1
            continue
        dp = sp * y3
        per = p0 + dp
        tp = tp0 + st * y4
        frac = peri_conj_phase(c0 + sc * z0, h0 + sh * y1, ecc)
        dev[W_JAN].append(tp + (n_jan + frac) * per - nom_jan)
        dev[W_APR].append(k_apr * dp)
        dev[W_AUG].append(tp + (n_aug + frac) * per - nom_aug)
        dev[W_NOV].append(k_nov * dp)
        anchor_z.append(z5)
    return {"dev": dev, "anchor_z": anchor_z, "n_valid": len(anchor_z), "n_unphysical": n_bad}


def moments(xs):
    m = math.fsum(xs) / len(xs)
    v = math.fsum([(x - m) * (x - m) for x in xs]) / (len(xs) - 1)
    return m, math.sqrt(v)


def corr_matrix(cols):
    n = len(cols[0])
    ms = [moments(c) for c in cols]
    k = len(cols)
    out = [[1.0] * k for _ in range(k)]
    for a in range(k):
        for b in range(a + 1, k):
            ma, sa = ms[a]
            mb, sb = ms[b]
            cov = math.fsum([(x - ma) * (y - mb) for x, y in zip(cols[a], cols[b])]) / (n - 1)
            out[a][b] = out[b][a] = cov / (sa * sb)
    return out, [s for _, s in ms]


def joint_miss(cols, half_widths):
    """Counts of samples by which windows are missed (conjunction outside the window)."""
    n = len(cols[0])
    by_missed = [0] * 5
    single = [0] * 4
    both_apa = both_peri = 0
    wj, wa, wg, wn = half_widths
    for j, a, g, v in zip(*cols):
        mj, ma, mg, mv = abs(j) > wj, abs(a) > wa, abs(g) > wg, abs(v) > wn
        by_missed[mj + ma + mg + mv] += 1
        single[0] += mj
        single[1] += ma
        single[2] += mg
        single[3] += mv
        both_apa += ma and mv
        both_peri += mj and mg
    return {
        "n": n,
        "counts_by_number_missed": by_missed,
        "p_single_miss": [rnd(c / n) for c in single],
        "p_both_apastron_miss": rnd(both_apa / n),
        "p_both_periastron_miss": rnd(both_peri / n),
        "p_all_four_miss": rnd(by_missed[4] / n),
        "p_at_least_two_miss": rnd(sum(by_missed[2:]) / n),
    }


def erfc_miss(m):
    """P(|Z| > m) for a standard normal Z."""
    return math.erfc(m / math.sqrt(2.0))


def shifted_miss(half_width, sigma, shift):
    """P(|sigma Z - shift| > half_width)."""
    r = sigma * math.sqrt(2.0)
    return 0.5 * math.erfc((half_width + shift) / r) + 0.5 * math.erfc((half_width - shift) / r)


def require_joint_consistent(p_claimed, p_joint, max_ratio):
    """Reject a claimed joint probability that is off by more than max_ratio."""
    ratio = p_joint / p_claimed
    if ratio > max_ratio or ratio < 1.0 / max_ratio:
        raise IndependenceError(f"joint/claimed = {ratio:.3f}, allowed factor {max_ratio}")
    return ratio


def delta_method_sigma(post, n_cycles, full_cov):
    """Linearised sigma of a periastron conjunction time, independent of the Monte Carlo."""
    mean, err = post["mean"], post["err"]

    def t_of(v):
        return v[4] + (n_cycles + peri_conj_phase(v[0], v[1], v[2])) * v[3]

    grad = []
    for i in range(5):
        h = 0.01 * err[i]
        up, dn = list(mean), list(mean)
        up[i] += h
        dn[i] -= h
        grad.append((t_of(up) - t_of(dn)) / (2.0 * h) * err[i])
    var = 0.0
    for i in range(5):
        for j in range(5):
            r = float(post["corr"][i][j]) if (full_cov or i == j) else 0.0
            var += grad[i] * grad[j] * r
    return math.sqrt(var)


def analyse_mc(sim, windows):
    dev = sim["dev"]
    corr, sig = corr_matrix(dev)
    sealed = [float(w["sigma"]) for w in windows]
    out = {
        "n_valid": sim["n_valid"],
        "n_unphysical_e": sim["n_unphysical"],
        "corr_matrix_order": [w["label"] for w in windows],
        "corr_matrix": [[rnd(v) for v in row] for row in corr],
        "mc_sigma_d": [rnd(s, 4) for s in sig],
        "sealed_sigma_d": sealed,
        "sealed_windows": {},
        "own_width_windows_1sigma": joint_miss(dev, sig),
    }
    for m in (1, 2, 3):
        out["sealed_windows"][f"{m}sigma"] = joint_miss(dev, [m * s for s in sealed])
    return out


def analyse_anchor_error(sim, windows, sigma_p):
    """Effect of a random error on the single 2017 anchor midpoint."""
    dev = sim["dev"]
    sealed = [float(w["sigma"]) for w in windows]
    k1, k2 = windows[W_APR]["k"], windows[W_NOV]["k"]
    out = {}
    for s in (0.25, 0.50):
        eps = [s * z for z in sim["anchor_z"]]
        cols = (dev[0], [x + d for x, d in zip(dev[1], eps)], dev[2], [x + d for x, d in zip(dev[3], eps)])
        corr, sig = corr_matrix(cols)
        a, b = sigma_p * sigma_p, s * s
        denom = math.sqrt((k1 * k1 * a + b) * (k2 * k2 * a + b))
        out[f"{s:.2f}d"] = {
            "mc_sigma_apastron_d": [rnd(sig[1], 4), rnd(sig[3], 4)],
            "mc_corr_apr_nov": rnd(corr[1][3]),
            "analytic_corr_apr_nov_shared_anchor": rnd((k1 * k2 * a + b) / denom),
            "analytic_corr_apr_nov_if_errors_were_independent": rnd(k1 * k2 * a / denom),
            "sealed_1sigma": joint_miss(cols, sealed),
            "sealed_2sigma": joint_miss(cols, [2 * v for v in sealed]),
            "sealed_3sigma": joint_miss(cols, [3 * v for v in sealed]),
        }
    out["note"] = ("Both apastron windows hang on the same 2017 event, so its error is shared and leaves their "
                   "correlation at 1.0000. The independent-error column is a comparison only.")
    return out


def apastron_identity(pred, windows):
    """Exact rational statement that the two apastron windows test the same variable."""
    a = pred["prediction_set_A_outer_orbit_eclipse"]
    p0, sp = Fraction(a["P_out_d"]), Fraction(a["P_out_err_d"])
    anchor = Fraction(pred["archival_anchor_event"]["bjd_anchor"])
    rng = SplitMix64(17018)
    n_equal = 0
    for _ in range(500):
        p = p0 + sp * Fraction(rng.next_u64() % 8000001 - 4000000, 1000000)
        z = [((anchor + k * p) - (anchor + k * p0)) / (k * sp) for k in (17, 18)]
        n_equal += z[0] == z[1]
    # Period interval that puts each conjunction inside its published, rounded window.
    iv = []
    for i in (W_APR, W_NOV):
        w = windows[i]
        iv.append(((w["mid"] - w["sigma"] - anchor) / w["k"], (w["mid"] + w["sigma"] - anchor) / w["k"]))
    if not (max(iv[0][0], iv[1][0]) < min(iv[0][1], iv[1][1])):
        raise ValueError("published apastron windows do not overlap in period space")

    def tail(lo, hi):
        zl, zh = float((p0 - lo) / sp), float((hi - p0) / sp)
        return 0.5 * math.erfc(zl / math.sqrt(2.0)) + 0.5 * math.erfc(zh / math.sqrt(2.0))

    both = tail(min(iv[0][0], iv[1][0]), max(iv[0][1], iv[1][1]))
    either = tail(max(iv[0][0], iv[1][0]), min(iv[0][1], iv[1][1]))
    return {
        "n_rational_periods_tested": 500,
        "n_with_Z17_equal_Z18": n_equal,
        "published_window_z_bounds": [[str((lo - p0) / sp), str((hi - p0) / sp)] for lo, hi in iv],
        "p_both_miss_published_windows": rnd(both, 9),
        "p_at_least_one_miss_published_windows": rnd(either, 9),
        "erfc_1_over_sqrt2": rnd(erfc_miss(1.0), 9),
    }


# =============================================================================
# 5. COVERAGE VERSUS DETECTION
# =============================================================================

DAY_MIN = 1440
BIN_MIN = 15
MIN_ON_ECLIPSE_MIN = 60
# name, minutes observed per day when clear, probability a daily block is usable
CADENCES = (
    ("30pct", 576, Fraction(3, 4), "single ground site: 9.6 h nights, 75% usable"),
    ("50pct", 900, Fraction(4, 5), "two longitudes: 15 h/day, 80% usable"),
    ("75pct", 1200, Fraction(9, 10), "ground network: 20 h/day, 90% usable"),
    ("95pct", 1368, Fraction(1), "space photometer: 22.8 h/day, no weather"),
)
# name, white noise per 15 min bin (mag), red-noise floor (mag)
NOISE = (
    ("survey", Fraction(40, 1000), Fraction(15, 1000)),
    ("precise", Fraction(10, 1000), Fraction(5, 1000)),
)
DURATIONS_H = (18, 23, 28)
DEPTHS = (Fraction(25, 100), Fraction(35, 100), Fraction(45, 100))
SNR_THRESHOLDS = (5, 10)


def on_eclipse_histogram(block_min, p_clear, duration_h):
    """Exact distribution of observed in-eclipse time (half-minutes) over block phase and weather."""
    dur2 = 2 * 60 * duration_h
    blk2 = 2 * block_min
    day2 = 2 * DAY_MIN
    p, q = p_clear.numerator, p_clear.denominator
    hist = {}
    for j in range(DAY_MIN):
        start = 2 * j + 1
        ov = [max(0, min(dur2, start + day2 * m + blk2) - max(0, start + day2 * m)) for m in (-1, 0, 1, 2)]
        for mask in range(16):
            total, weight = 0, 1
            for b in range(4):
                if mask >> b & 1:
                    total += ov[b]
                    weight *= p
                else:
                    weight *= q - p
            if weight:
                hist[total] = hist.get(total, 0) + weight
    return hist, DAY_MIN * q ** 4


def required_minutes(depth, snr, white, red):
    """Observed in-eclipse minutes needed for the SNR, or None if the red-noise floor forbids it.

    The mean depth over the eclipse is taken as half the peak depth (V-shaped, conservative).
    """
    mean_depth = depth / 2
    margin = (mean_depth / snr) ** 2 - red ** 2
    if margin <= 0:
        return None
    return max(Fraction(MIN_ON_ECLIPSE_MIN), BIN_MIN * white ** 2 / margin)


def p_detect_in_window(hist, norm, need_min):
    if need_min is None:
        return Fraction(0)
    need2 = 2 * need_min
    return Fraction(sum(w for t, w in hist.items() if t >= need2), norm)


def detection_model(mc_full):
    hists = {}
    for name, blk, clear, _ in CADENCES:
        for dur in DURATIONS_H:
            hists[(name, dur)] = on_eclipse_histogram(blk, clear, dur)
    cond = []
    lookup = {}
    for name, blk, clear, _ in CADENCES:
        for nname, white, red in NOISE:
            for snr in SNR_THRESHOLDS:
                for dur in DURATIONS_H:
                    for depth in DEPTHS:
                        need = required_minutes(depth, snr, white, red)
                        h, norm = hists[(name, dur)]
                        p = p_detect_in_window(h, norm, need)
                        lookup[(name, nname, snr, dur, depth)] = p
                        cond.append({
                            "duty": name, "noise": nname, "snr": snr, "duration_h": dur, "depth_mag": rnd(depth),
                            "required_on_eclipse_min": None if need is None else rnd(need, 3),
                            "p_detect_given_in_window": rnd(p),
                        })
    s1 = mc_full["sealed_windows"]["1sigma"]
    n = s1["n"]
    cover_counts = list(reversed(s1["counts_by_number_missed"]))  # index = windows that contain the conjunction
    p_one = {m: 1.0 - mc_full["sealed_windows"][f"{m}sigma"]["p_single_miss"][W_APR] for m in (1, 2, 3)}
    both_apa_cov = 1.0 - s1["p_both_apastron_miss"]
    rows = []
    for name, _, _, _ in CADENCES:
        for nname, _, _ in NOISE:
            for snr in SNR_THRESHOLDS:
                p = float(lookup[(name, nname, snr, 23, DEPTHS[1])])
                all4 = sum(c / n * (1.0 - (1.0 - p) ** i) for i, c in enumerate(cover_counts))
                strat = {
                    "apr_1sigma": (p_one[1], p_one[1] * p),
                    "apr_2sigma": (p_one[2], p_one[2] * p),
                    "apr_3sigma": (p_one[3], p_one[3] * p),
                    "both_apastron_1sigma": (both_apa_cov, both_apa_cov * (1.0 - (1.0 - p) ** 2)),
                    "all_four_1sigma": (1.0 - s1["p_all_four_miss"], all4),
                }
                rows.append({
                    "duty": name, "noise": nname, "snr": snr, "p_detect_given_in_window": rnd(p),
                    "strategies": {k: {"p_cov": rnd(c), "p_det": rnd(d), "p_no_detection_if_hyp_A": rnd(1.0 - d)}
                                   for k, (c, d) in strat.items()},
                })
    zero_h, zero_norm = on_eclipse_histogram(0, Fraction(1), 23)
    return {
        "definitions": {
            "p_cov": "probability that the conjunction time lies inside the stated window (ephemeris only)",
            "p_detect_given_in_window": "probability that the observing pattern records the eclipse at the SNR threshold",
            "p_det": "p_cov times p_detect_given_in_window (summed over covered windows when there are several)",
        },
        "cadences": [{"duty": c[0], "minutes_per_day": c[1], "p_block_usable": rnd(c[2]), "text": c[3],
                      "mean_duty": rnd(Fraction(c[1], DAY_MIN) * c[2])} for c in CADENCES],
        "noise": [{"name": x[0], "white_mag_per_15min": rnd(x[1]), "red_floor_mag": rnd(x[2])} for x in NOISE],
        "conditional_table": cond,
        "strategy_table_23h_0p35mag": rows,
        "zero_duty_p_detect": rnd(p_detect_in_window(zero_h, zero_norm, Fraction(MIN_ON_ECLIPSE_MIN))),
        "assumptions": [
            "Weather is independent from day to day; the phase of the daily block is uniform.",
            "White noise averages down over 15 min bins; the red-noise floor does not.",
            "all_four_1sigma assumes periastron eclipses as deep and long as apastron ones. The sealed prediction "
            "gives depth and duration for apastron only, so treat that row as optimistic.",
            "Duty cycles are inputs. Solar elongation decides whether a ground duty cycle is reachable.",
        ],
    }


# =============================================================================
# 6. TIME SCALES AND BARYCENTRIC CORRECTION
# =============================================================================

# name, Sun/planet mass ratio, a (AU), e, mean longitude (deg, deg/cy), longitude of perihelion (deg); J2000 ecliptic
GIANT_PLANETS = (
    ("Jupiter", 1047.3486, 5.20288700, 0.04838624, 34.39644051, 3034.74612775, 14.72847983),
    ("Saturn", 3497.898, 9.53667594, 0.05386179, 49.95424423, 1222.49362201, 92.59887831),
    ("Uranus", 22902.98, 19.18916464, 0.04725744, 313.23810451, 428.48202785, 170.95427630),
    ("Neptune", 19412.24, 30.06992276, 0.00859048, -55.12002969, 218.45945325, 44.96476227),
)


def sun_geocentric(jd, refined):
    """Geocentric solar longitude (deg) and distance (AU), low-precision almanac series.

    refined=False returns the longitude of date, as used by the earlier audit.
    refined=True refers it to the J2000 equinox and removes annual aberration.
    """
    d = jd - 2451545.0
    g = math.radians(357.529 + 0.98560028 * d)
    lon = 280.459 + 0.98564736 * d + 1.915 * math.sin(g) + 0.020 * math.sin(2.0 * g)
    r_au = 1.00014 - 0.01671 * math.cos(g) - (0.00014 * math.cos(2.0 * g) if refined else 0.0)
    if refined:
        lon += 0.0057 - PRECESSION_DEG_PER_CY * d / 36525.0
    return lon, r_au


def sun_from_barycentre(jd):
    """Position of the Sun relative to the Solar System barycentre (AU, ecliptic plane)."""
    t = (jd - 2451545.0) / 36525.0
    total = 1.0 + sum(1.0 / p[1] for p in GIANT_PLANETS)
    sx = sy = 0.0
    for _, ratio, a, ecc, l0, ldot, varpi in GIANT_PLANETS:
        nu = kepler_nu(math.radians(l0 + ldot * t - varpi), ecc)
        r = a * (1.0 - ecc * ecc) / (1.0 + ecc * math.cos(nu))
        th = nu + math.radians(varpi)
        sx -= r * math.cos(th) / ratio / total
        sy -= r * math.sin(th) / ratio / total
    return sx, sy


def star_ecliptic_unit(ra_deg, dec_deg):
    a, b, eps = math.radians(ra_deg), math.radians(dec_deg), math.radians(OBLIQUITY_DEG)
    x = math.cos(b) * math.cos(a)
    y = math.cos(b) * math.sin(a)
    z = math.sin(b)
    return x, y * math.cos(eps) + z * math.sin(eps), -y * math.sin(eps) + z * math.cos(eps)


def roemer_s(jd, ra_deg, dec_deg, refined=True):
    """Light-travel term (r_earth . n_star) / c in seconds: barycentric minus geocentric arrival time."""
    lon, r_au = sun_geocentric(jd, refined)
    x = -r_au * math.cos(math.radians(lon))
    y = -r_au * math.sin(math.radians(lon))
    if refined:
        sx, sy = sun_from_barycentre(jd)
        x += sx
        y += sy
    n = star_ecliptic_unit(ra_deg, dec_deg)
    return AU_LIGHT_S * (x * n[0] + y * n[1])


def tcb_minus_tdb_s(jd_tcb):
    return L_B * (jd_tcb - JD0_TCB) * 86400.0 - TDB0_S


def bjd_tcb_to_tdb_and_geo_utc(bjd_tcb, ra_deg, dec_deg, refined=True):
    """BJD_TCB -> BJD_TDB -> BJD_UTC -> geocentric JD_UTC, with every offset in seconds."""
    if bjd_tcb < JD_LEAP_VALID_FROM:
        raise ValueError("TT-UTC = 69.184 s holds only from 2017-01-01")
    scale = tcb_minus_tdb_s(bjd_tcb)
    bjd_tdb = bjd_tcb - scale / 86400.0
    jd_geo_tdb = bjd_tdb
    light = 0.0
    for _ in range(4):
        light = roemer_s(jd_geo_tdb, ra_deg, dec_deg, refined)
        jd_geo_tdb = bjd_tdb - light / 86400.0
    return {
        "bjd_tdb": bjd_tdb,
        "bjd_utc": bjd_tdb - TT_MINUS_UTC_S / 86400.0,
        "jd_geo_utc": jd_geo_tdb - TT_MINUS_UTC_S / 86400.0,
        "tcb_minus_tdb_s": scale,
        "tcb_minus_utc_s": scale + TT_MINUS_UTC_S,
        "bary_minus_geo_s": light,
        "total_offset_s": scale + TT_MINUS_UTC_S + light,
    }


def geo_utc_to_bjd_tcb(jd_geo_utc, ra_deg, dec_deg):
    """Forward transform, written separately so the converter can be checked by round trip."""
    jd_tdb = jd_geo_utc + TT_MINUS_UTC_S / 86400.0
    bjd_tdb = jd_tdb + roemer_s(jd_tdb, ra_deg, dec_deg, True) / 86400.0
    return JD0_TCB + (bjd_tdb - JD0_TCB - TDB0_S / 86400.0) / (1.0 - L_B)


def require_utc_label(bjd_tcb, claimed_geo_utc, ra_deg, dec_deg, tol_s=5.0):
    """Reject a claimed geocentric UTC whose forward transform misses the BJD_TCB."""
    miss = (geo_utc_to_bjd_tcb(claimed_geo_utc, ra_deg, dec_deg) - bjd_tcb) * 86400.0
    if abs(miss) > tol_s:
        raise TimeLabelError(f"label is off by {miss:.1f} s")
    return miss


def jd_to_iso(jd):
    """Gregorian calendar string to the nearest second (Fliegel and Van Flandern 1968)."""
    total = int(round((jd + 0.5) * 86400.0))
    jdn, rem = divmod(total, 86400)
    l_v = jdn + 68569
    n_v = 4 * l_v // 146097
    l_v -= (146097 * n_v + 3) // 4
    i_v = 4000 * (l_v + 1) // 1461001
    l_v = l_v - 1461 * i_v // 4 + 31
    j_v = 80 * l_v // 2447
    day = l_v - 2447 * j_v // 80
    l_v = j_v // 11
    month = j_v + 2 - 12 * l_v
    year = 100 * (n_v - 49) + i_v + l_v
    return f"{year:04d}-{month:02d}-{day:02d}T{rem // 3600:02d}:{rem % 3600 // 60:02d}:{rem % 60:02d}Z"


def solar_elongation_deg(jd, ra_deg, dec_deg):
    lon, _ = sun_geocentric(jd, True)
    n = star_ecliptic_unit(ra_deg, dec_deg)
    c = n[0] * math.cos(math.radians(lon)) + n[1] * math.sin(math.radians(lon))
    return math.degrees(math.acos(max(-1.0, min(1.0, c))))


# Values printed in the AUDIT-TIMING-ANCHOR-RV-v103.md table, seconds.
AUDIT_TOTAL_S = (-158.84, -274.48, -199.17, 583.55, 168.40)
AUDIT_ROEMER_S = (-247.73, -368.14, -292.95, 489.60, 74.33)


def timing_audit(anchor_bjd, windows, ra, dec):
    epochs = [("2017-04-14 anchor", float(anchor_bjd), 0.0)]
    epochs += [(w["label"], float(w["mid"]), float(w["sigma"])) for w in windows]
    rows = []
    for (label, bjd, sig), a_tot, a_ro in zip(epochs, AUDIT_TOTAL_S, AUDIT_ROEMER_S):
        new = bjd_tcb_to_tdb_and_geo_utc(bjd, ra, dec, True)
        old = bjd_tcb_to_tdb_and_geo_utc(bjd, ra, dec, False)
        back_ms = abs(geo_utc_to_bjd_tcb(new["jd_geo_utc"], ra, dec) - bjd) * 86400.0e3
        rows.append({
            "label": label,
            "bjd_tcb": rnd(bjd),
            "tcb_minus_tdb_s": rnd(new["tcb_minus_tdb_s"], 3),
            "tcb_minus_utc_s": rnd(new["tcb_minus_utc_s"], 3),
            "bary_minus_geo_s": rnd(new["bary_minus_geo_s"], 3),
            "total_offset_s": rnd(new["total_offset_s"], 3),
            "total_offset_min": rnd(new["total_offset_s"] / 60.0, 3),
            "earlier_method_bary_minus_geo_s": rnd(old["bary_minus_geo_s"], 3),
            "earlier_method_total_s": rnd(old["total_offset_s"], 3),
            "audit_table_total_s": a_tot,
            "audit_table_bary_minus_geo_s": a_ro,
            "refined_minus_earlier_s": rnd(new["total_offset_s"] - old["total_offset_s"], 3),
            "label_as_printed_by_bjd_to_iso_utc": jd_to_iso(bjd),
            "geocentric_utc": jd_to_iso(new["jd_geo_utc"]),
            "round_trip_below_1ms": back_ms < 1.0,
            "solar_elongation_deg": rnd(solar_elongation_deg(bjd, ra, dec), 1),
            "solar_elongation_at_minus_and_plus_1sigma_deg": [
                rnd(solar_elongation_deg(bjd - sig, ra, dec), 1), rnd(solar_elongation_deg(bjd + sig, ra, dec), 1)],
        })
    return {
        "rows": rows,
        "bug": ("triples_photometry.py:68-86 bjd_to_iso_utc() formats a raw BJD as a calendar string and appends Z. "
                "Gaia epochs are BJD_TCB, so the string is neither UTC nor geocentric."),
        "method_note": ("The earlier audit used the heliocentric low-precision solar longitude of date against a J2000 "
                        "star position. The refined values refer the longitude to J2000 and add the Sun-to-barycentre "
                        "vector from the four giant planets. Estimated remaining error is a few tenths of a second."),
        "leap_second_note": "TT-UTC for 2027 assumes no new leap second is announced.",
    }


# =============================================================================
# 7. THE 2017-04-14 ANCHOR
# =============================================================================

def read_epoch_photometry(text):
    rows = []
    for r in csv.DictReader(io.StringIO(text)):
        if r["variability_flag_g_reject"].strip().lower() == "true":
            continue
        if r["rejected_by_photometry"].strip().lower() == "true":
            continue
        if not r["g_transit_time"].strip() or not r["g_transit_mag"].strip():
            continue
        rows.append((float(r["g_transit_time"]), float(r["g_transit_mag"])))
    rows.sort()
    return rows


def median(vals):
    s = sorted(vals)
    n = len(s)
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def egress_pair(rows):
    med_all = median([g for _, g in rows])
    base = median([g for _, g in rows if g - med_all <= 0.05])
    ecl = [(t, g - base) for t, g in rows if g - med_all > 0.05]
    if len(ecl) != 2:
        raise ValueError(f"expected two in-eclipse Gaia transits, found {len(ecl)}")
    return ecl


def trapezoid(t_h, depth, duration_h, ramp_h):
    """Symmetric trapezoid eclipse centred on t = 0."""
    a = abs(t_h)
    if a <= 0.5 * duration_h - ramp_h:
        return depth
    if a >= 0.5 * duration_h:
        return 0.0
    return depth * (0.5 * duration_h - a) / ramp_h


def require_midpoint_anchor(bias_d, tol_d):
    if abs(bias_d) > tol_d:
        raise AnchorError(f"anchor is {bias_d:.4f} d from the midpoint, allowed {tol_d} d")


def summarise(vals_h):
    s = sorted(vals_h)
    n = len(s)
    return {
        "n_shapes": n,
        "min_h": rnd(s[0], 3), "median_h": rnd(median(s), 3), "max_h": rnd(s[-1], 3),
        "fraction_above_0p15_d": rnd(sum(v > 3.6 for v in s) / n),
        "fraction_above_4_h": rnd(sum(v > 4.0 for v in s) / n),
    }


def anchor_audit(ecl, pred, windows, sigma_p):
    (t1, d1), (t2, d2) = ecl
    gap_h = (t2 - t1) * 24.0
    slope = (d1 - d2) / gap_h
    a = pred["prediction_set_A_outer_orbit_eclipse"]
    dur_lo, dur_hi = (float(v) for v in a["expected_apastron_duration_hours"])
    depth_hi = float(a["expected_eclipse_depth_mag"][1])
    durations = [dur_lo + 0.5 * i for i in range(int(round(2.0 * (dur_hi - dur_lo))) + 1)]
    ramp_family, floor_family = [], []
    for dur in durations:
        for i in range(17):
            depth = d1 + (depth_hi - d1) * i / 16.0
            if 2.0 * depth / slope <= dur:
                ramp_family.append(0.5 * dur - d1 / slope)
        for i in range(16):
            x = gap_h * i / 16.0
            ramp = (gap_h - x) / (1.0 - d2 / d1)
            if 2.0 * ramp <= dur:
                floor_family.append(0.5 * dur - (x + ramp))
    hard = {f"{int(d)}h": [rnd(-0.5 * gap_h, 3), rnd(0.5 * d - gap_h, 3)] for d in (dur_lo, 0.5 * (dur_lo + dur_hi), dur_hi)}
    hard_max_h = 0.5 * dur_hi - gap_h
    shift_rows = []
    for b_h in (0.0, 4.0, hard_max_h):
        b = b_h / 24.0
        per = []
        for i in (W_APR, W_NOV):
            w = windows[i]
            per.append(rnd(shifted_miss(float(w["sigma"]), w["k"] * sigma_p, b)))
        shift_rows.append({"bias_h": rnd(b_h, 3), "bias_d": rnd(b, 4), "p_miss_1sigma_apr_nov": per})
    archival = []
    for m in (5, 10, 20):
        archival.append({
            "cycles_before_2017": m,
            "error_in_period_d": rnd(hard_max_h / 24.0 / m, 4),
            "error_in_2027_04_08_midpoint_h": rnd(hard_max_h * (1.0 + 17.0 / m), 2),
        })
    return {
        "first_egress_point": {"t_g": rnd(t1), "delta_g_mag": rnd(d1, 4)},
        "second_egress_point": {"t_g": rnd(t2), "delta_g_mag": rnd(d2, 4)},
        "gap_h": rnd(gap_h, 4),
        "slope_mag_per_h": rnd(slope, 5),
        "shape_free_bounds_h": hard,
        "shape_free_argument": ("For any symmetric eclipse that fades monotonically from its midpoint, the second point is "
                                "in eclipse (upper bound D/2 - gap) and fainter means closer to midpoint (lower bound -gap/2)."),
        "trapezoid_both_points_on_ramp": summarise(ramp_family),
        "trapezoid_first_point_on_floor": summarise(floor_family),
        "trapezoid_note": "Shapes are weighted equally on a grid. The fractions describe the grid and are not probabilities.",
        "audit_claim_h": [4.0, 11.0],
        "audit_claim_upper_end_allowed_by_geometry": 11.0 <= hard_max_h,
        "effect_on_sealed_1sigma_windows": shift_rows,
        "effect_after_an_unbiased_archival_eclipse": archival,
        "_hard_max_h": hard_max_h, "_gap_h": gap_h, "_slope": slope, "_d1": d1, "_d2": d2,
        "_ramp": ramp_family, "_floor": floor_family,
    }


# =============================================================================
# 8. RADIAL-VELOCITY NOTE
# =============================================================================

def rv_note():
    """Chance that a circular double-lined binary hides, from |sin(phase)| < v_blend / K_sum."""
    rows = []
    for k_sum in (30.0, 60.0, 90.0):
        for blend in (15.0, 30.0, 50.0):
            x = min(1.0, blend / k_sum)
            p1 = 2.0 / math.pi * math.asin(x)
            if x >= 1.0:
                n_random = None
            else:
                n_random = 1
                while p1 ** n_random > 0.01:
                    n_random += 1
            rows.append({
                "k1_plus_k2_km_s": k_sum, "blend_limit_km_s": blend,
                "p_single_epoch_blended": rnd(p1),
                "random_phase_epochs_for_1pct_miss": n_random,
                "quarter_period_pair_always_resolves": k_sum / math.sqrt(2.0) > blend,
            })
    return {
        "citation": {
            "authors": ["Gil Nachmani", "Simchon Faigler", "Tsevi Mazeh"],
            "title": "Multi-Epoch Spectroscopic Solver for detecting double-lined systems",
            "journal": "Monthly Notices of the Royal Astronomical Society", "volume": 546, "issue": 4,
            "doi": "10.1093/mnras/stag250", "published_print": "2026-02-14", "published_online": "2026-02-11",
        },
        "what_the_paper_supports": ("It fits all epochs of a target jointly to separate double-lined, single-lined and single "
                                    "stars. The blending probabilities below are our own geometry, not results of that paper."),
        "statement": ("Near conjunction, or when the velocity separation is below the blend limit set by rotation and "
                      "resolution, two sets of lines merge. One spectrum without splitting therefore does not exclude a "
                      "short-period inner binary. A clear split in one spectrum does show two stars."),
        "requirement": ("If the inner period is known, two epochs a quarter period apart always reach at least "
                        "(K1+K2)/sqrt(2) in separation. If it is unknown, use the random-phase epoch counts. If K1+K2 is "
                        "below the blend limit, no number of epochs resolves the lines by separation alone."),
        "quarter_period_d": {"P_in_23.635_d": rnd(23.635 / 4.0, 3), "P_in_11.817_d": rnd(11.817 / 4.0, 3)},
        "assumptions": "Circular inner orbit, both stars bright enough to be seen; K1+K2 already includes sin i.",
        "table": rows,
    }


# =============================================================================
# 9. NEGATIVE CONTROLS
# =============================================================================

def rejected(exc_type, fn):
    try:
        fn()
    except exc_type as exc:
        return True, str(exc)
    return False, "accepted"


def flip_bit(data):
    b = bytearray(data)
    b[len(b) // 2] ^= 1
    return bytes(b)


def small_mc_digest(post, windows, seed):
    sim = simulate(post, windows, draw_normals(2000, seed), True)
    return digest_of(joint_miss(sim["dev"], [float(w["sigma"]) for w in windows]) | {
        "mean": [rnd(moments(c)[0]) for c in sim["dev"]]})


def run_controls(ctx):
    post, windows, row = ctx["post"], ctx["windows"], ctx["row"]
    ra, dec = float(row["ra"]), float(row["dec"])
    out = {}

    def add(name, ok, **detail):
        out[name] = dict({"pass": bool(ok)}, **detail)

    bad, msg = rejected(IntegrityError, lambda: require_sha256(flip_bit(ctx["tar_raw"]), ARCHIVAL_SHA256, "archive"))
    good, _ = rejected(IntegrityError, lambda: require_sha256(ctx["tar_raw"], ARCHIVAL_SHA256, "archive"))
    add("C1_tampered_archive_rejected", bad and not good, message=msg)

    bad, msg = rejected(IntegrityError, lambda: require_sha256(flip_bit(ctx["pred_raw"]), PREDICTION_SHA256, "prediction"))
    good, _ = rejected(IntegrityError, lambda: require_sha256(ctx["pred_raw"], PREDICTION_SHA256, "prediction"))
    add("C2_tampered_prediction_rejected", bad and not good, message=msg)

    mutated = list(row["corr_vec"])
    ie, ip, it = (CORR_PARAMS.index(k) for k in ("eccentricity", "period", "t_periastron"))
    mutated[corr_index(ie, ip)] = Fraction(95, 100)
    mutated[corr_index(ie, it)] = Fraction(95, 100)
    mutated[corr_index(ip, it)] = Fraction(-95, 100)
    bad, msg = rejected(NotPositiveDefinite, lambda: exact_ldl(corr_submatrix(mutated, MC_PARAMS)))
    good, _ = rejected(NotPositiveDefinite, lambda: exact_ldl(corr_submatrix(row["corr_vec"], MC_PARAMS)))
    add("C3_non_positive_definite_corr_vec_rejected", bad and not good, message=msg)

    s1 = ctx["mc_full"]["sealed_windows"]["1sigma"]
    p_joint = s1["p_all_four_miss"]
    naive = erfc_miss(1.0) ** 4
    marg = math.prod(s1["p_single_miss"])
    bad, msg = rejected(IndependenceError, lambda: require_joint_consistent(naive, p_joint, 1.1))
    good, _ = rejected(IndependenceError, lambda: require_joint_consistent(p_joint, p_joint, 1.1))
    add("C4_independent_windows_product_rejected", bad and not good and p_joint / naive > 25.0 and p_joint / marg > 25.0,
        message=msg, p_joint=rnd(p_joint), p_naive=rnd(naive, 8), p_product_of_simulated_marginals=rnd(marg, 8),
        ratio_to_naive=rnd(p_joint / naive, 3), ratio_to_marginals=rnd(p_joint / marg, 3))

    h, norm = on_eclipse_histogram(0, Fraction(1), 23)
    p_zero = p_detect_in_window(h, norm, Fraction(MIN_ON_ECLIPSE_MIN))
    h95, n95 = on_eclipse_histogram(1368, Fraction(1), 23)
    shallow = required_minutes(Fraction(1, 10), 10, *NOISE[0][1:])
    p_shallow = p_detect_in_window(h95, n95, shallow)
    p_ok = p_detect_in_window(h95, n95, required_minutes(DEPTHS[1], 5, *NOISE[1][1:]))
    p_cov = 1.0 - s1["p_single_miss"][W_APR]
    add("C5_zero_duty_or_low_snr_gives_zero_detection", p_zero == 0 and p_shallow == 0 and p_ok > 0 and p_cov > 0.6,
        p_cov=rnd(p_cov), p_det_zero_duty=rnd(p_cov * float(p_zero)), p_det_below_snr=rnd(p_cov * float(p_shallow)),
        p_det_positive_case=rnd(p_cov * float(p_ok)))

    epochs = [float(ctx["anchor"])] + [float(w["mid"]) for w in windows]
    scale_rej, light_rej, accepted, scale_s, light_s = [], [], [], [], []
    for t in epochs:
        c = bjd_tcb_to_tdb_and_geo_utc(t, ra, dec)
        no_scale = t - c["bary_minus_geo_s"] / 86400.0
        no_light = c["bjd_utc"]
        scale_rej.append(rejected(TimeLabelError, lambda: require_utc_label(t, no_scale, ra, dec))[0])
        light_rej.append(rejected(TimeLabelError, lambda: require_utc_label(t, no_light, ra, dec))[0])
        accepted.append(not rejected(TimeLabelError, lambda: require_utc_label(t, c["jd_geo_utc"], ra, dec))[0])
        scale_s.append(c["tcb_minus_utc_s"])
        light_s.append(c["bary_minus_geo_s"])
    add("C6_missing_time_scale_step_rejected", all(scale_rej) and all(accepted) and min(scale_s) > 85.0,
        tcb_minus_utc_s=[rnd(v, 3) for v in scale_s])
    add("C7_missing_light_travel_step_rejected",
        all(light_rej) and all(accepted) and abs(light_s[0]) > 240.0 and abs(light_s[1 + W_AUG]) > 480.0,
        bary_minus_geo_s=[rnd(v, 3) for v in light_s])

    anc = ctx["anchor_audit"]
    depth, dur = 0.40, 28.0
    ramp = depth / anc["_slope"]
    bias_h = 0.5 * dur - anc["_d1"] / anc["_slope"]
    seen = (trapezoid(bias_h, depth, dur, ramp), trapezoid(bias_h + anc["_gap_h"], depth, dur, ramp))
    fits = abs(seen[0] - anc["_d1"]) < 1e-9 and abs(seen[1] - anc["_d2"]) < 1e-9
    bad, msg = rejected(AnchorError, lambda: require_midpoint_anchor(bias_h / 24.0, 0.15))
    good, _ = rejected(AnchorError, lambda: require_midpoint_anchor(0.0, 0.15))
    add("C8_egress_point_used_as_midpoint_rejected", fits and bad and not good and bias_h / 24.0 > 0.15,
        message=msg, synthetic_depth_mag=depth, synthetic_duration_h=dur, bias_d=rnd(bias_h / 24.0, 4),
        scope="One 28 h, 0.40 mag shape that reproduces both Gaia points. It does not show that every allowed shape exceeds 0.15 d.")

    ecc_rej = [rejected(UnphysicalOrbit, lambda: kepler_nu(1.0, e))[0] for e in (1.0, 1.3, 0.0, -0.2)]
    ecc_rej += [rejected(UnphysicalOrbit, lambda: mean_anomaly_of_nu(1.0, e))[0] for e in (1.0, 1.3, 0.0, -0.2)]
    trip = max(abs(mean_anomaly_of_nu(kepler_nu(m / 10.0, 0.425), 0.425) - m / 10.0) for m in range(-31, 32))
    add("C9_unphysical_eccentricity_rejected", all(ecc_rej) and trip < 1e-10, n_rejected=sum(ecc_rej), n_tested=len(ecc_rej),
        kepler_round_trip_below_1e_10=trip < 1e-10)

    g0, g1 = SplitMix64(0), SplitMix64(1234567)
    vec0 = [g0.next_u64() for _ in range(3)]
    vec1 = [g1.next_u64() for _ in range(5)]
    vec_ok = (vec0 == [0xE220A8397B1DCDAF, 0x6E789E6AA1B965F4, 0x06C45D188009454F]
              and vec1 == [6457827717110365317, 3203168211198807973, 9817491932198370423,
                           4593380528125082431, 16408922859458223821])
    da, db, dc = (small_mc_digest(post, windows, s) for s in (SEED, SEED, SEED + 1))
    add("C10_seed_reproducible_and_digest_sensitive", vec_ok and da == db and da != dc,
        splitmix64_reference_vectors_match=vec_ok, same_seed_same_digest=da == db, other_seed_other_digest=da != dc)
    return out


# =============================================================================
# 10. DIGEST AND ACCEPTANCE
# =============================================================================

def quantise(obj):
    if obj is None or isinstance(obj, (bool, int, str)):
        return obj
    if isinstance(obj, float):
        return int(round(obj * 1.0e6)) if math.isfinite(obj) else str(obj)
    if isinstance(obj, (list, tuple)):
        return [quantise(v) for v in obj]
    if isinstance(obj, dict):
        return {str(k): quantise(v) for k, v in obj.items()}
    raise TypeError(f"cannot digest {type(obj).__name__}")


def digest_of(obj):
    return sha256_hex(json.dumps(quantise(obj), sort_keys=True, separators=(",", ":")).encode("utf-8"))


def near(x, target, tol):
    return abs(x - target) <= tol


def acceptance(res):
    full, diag = res["mc_full_covariance"], res["mc_diagonal_errors"]
    c = full["corr_matrix"]
    s1, s2, s3 = (full["sealed_windows"][f"{m}sigma"] for m in (1, 2, 3))
    pa = [c[a][b] for a in (W_JAN, W_AUG) for b in (W_APR, W_NOV)]
    pd = [diag["corr_matrix"][a][b] for a in (W_JAN, W_AUG) for b in (W_APR, W_NOV)]
    ident = res["apastron_identity"]
    det = res["detection"]
    tim = res["timing"]["rows"]
    checks = {
        "corr_apr_nov_is_1": near(c[W_APR][W_NOV], 1.0, 1e-6),
        "corr_jan_aug_0p99998": near(c[W_JAN][W_AUG], 0.99998, 5e-5),
        "corr_peri_apa_0p9923_to_0p9930": all(0.9918 <= v <= 0.9935 for v in pa),
        "corr_peri_apa_diagonal_0p9666_to_0p9697": all(0.9650 <= v <= 0.9712 for v in pd),
        "both_apastron_miss_31p74pct": near(s1["p_both_apastron_miss"], 0.3174, 0.006),
        "both_periastron_miss_30p53pct": near(s1["p_both_periastron_miss"], 0.3053, 0.006),
        "all_four_miss_28p76pct": near(s1["p_all_four_miss"], 0.2876, 0.006),
        "at_least_two_miss_33p52pct": near(s1["p_at_least_two_miss"], 0.3352, 0.006),
        "all_four_miss_diagonal_26p62pct": near(diag["sealed_windows"]["1sigma"]["p_all_four_miss"], 0.2662, 0.006),
        "single_apr_2sigma_4p56pct": near(s2["p_single_miss"][W_APR], erfc_miss(2.0), 0.0030),
        "single_apr_3sigma_0p27pct": near(s3["p_single_miss"][W_APR], erfc_miss(3.0), 0.0008),
        "mc_sigma_matches_delta_method": all(
            near(m / d, 1.0, 0.02) for m, d in zip(res["delta_method"]["mc_sigma_d"], res["delta_method"]["linear_sigma_d"])),
        "no_unphysical_samples": full["n_unphysical_e"] == 0 and diag["n_unphysical_e"] == 0 and full["n_valid"] == N_MC,
        "apastron_identity_exact": ident["n_with_Z17_equal_Z18"] == ident["n_rational_periods_tested"],
        "published_apastron_windows_match_erfc": near(ident["p_both_miss_published_windows"], erfc_miss(1.0), 1e-4)
        and near(ident["p_at_least_one_miss_published_windows"], erfc_miss(1.0), 1e-4),
        "detection_never_exceeds_coverage": all(
            s["p_det"] <= s["p_cov"] + 1e-12 for r in det["strategy_table_23h_0p35mag"] for s in r["strategies"].values()),
        "earlier_timing_table_reproduced": all(near(r["earlier_method_total_s"], r["audit_table_total_s"], 1.5) for r in tim),
        "refined_timing_within_8s_of_earlier": all(abs(r["refined_minus_earlier_s"]) < 8.0 for r in tim),
        "timing_round_trip": all(r["round_trip_below_1ms"] for r in tim),
        "egress_points_match_sealed_values": near(res["anchor"]["first_egress_point"]["delta_g_mag"], 0.2927, 5e-4)
        and near(res["anchor"]["second_egress_point"]["delta_g_mag"], 0.1663, 5e-4),
        "prediction_file_unchanged": res["inputs"]["prediction_sha256_before"] == PREDICTION_SHA256
        and res["inputs"]["prediction_sha256_after"] == PREDICTION_SHA256,
    }
    return checks


# =============================================================================
# 11. FIGURES (canvas and font reused from src/triples_photometry.py)
# =============================================================================

_FONT5X7 = {
    " ": ("00000", "00000", "00000", "00000", "00000", "00000", "00000"),
    "0": ("01110", "10001", "10011", "10101", "11001", "10001", "01110"),
    "1": ("00100", "01100", "00100", "00100", "00100", "00100", "01110"),
    "2": ("01110", "10001", "00001", "00110", "01000", "10000", "11111"),
    "3": ("11110", "00001", "00001", "01110", "00001", "00001", "11110"),
    "4": ("00010", "00110", "01010", "10010", "11111", "00010", "00010"),
    "5": ("11111", "10000", "11110", "00001", "00001", "10001", "01110"),
    "6": ("01110", "10000", "11110", "10001", "10001", "10001", "01110"),
    "7": ("11111", "00001", "00010", "00100", "01000", "01000", "01000"),
    "8": ("01110", "10001", "10001", "01110", "10001", "10001", "01110"),
    "9": ("01110", "10001", "10001", "01111", "00001", "00001", "01110"),
    "A": ("01110", "10001", "10001", "11111", "10001", "10001", "10001"),
    "B": ("11110", "10001", "10001", "11110", "10001", "10001", "11110"),
    "C": ("01111", "10000", "10000", "10000", "10000", "10000", "01111"),
    "D": ("11110", "10001", "10001", "10001", "10001", "10001", "11110"),
    "E": ("11111", "10000", "10000", "11110", "10000", "10000", "11111"),
    "F": ("11111", "10000", "10000", "11110", "10000", "10000", "10000"),
    "G": ("01111", "10000", "10000", "10111", "10001", "10001", "01110"),
    "H": ("10001", "10001", "10001", "11111", "10001", "10001", "10001"),
    "I": ("01110", "00100", "00100", "00100", "00100", "00100", "01110"),
    "J": ("00111", "00010", "00010", "00010", "10010", "10010", "01100"),
    "K": ("10001", "10010", "10100", "11000", "10100", "10010", "10001"),
    "L": ("10000", "10000", "10000", "10000", "10000", "10000", "11111"),
    "M": ("10001", "11011", "10101", "10101", "10001", "10001", "10001"),
    "N": ("10001", "11001", "10101", "10011", "10001", "10001", "10001"),
    "O": ("01110", "10001", "10001", "10001", "10001", "10001", "01110"),
    "P": ("11110", "10001", "10001", "11110", "10000", "10000", "10000"),
    "Q": ("01110", "10001", "10001", "10001", "10101", "10010", "01101"),
    "R": ("11110", "10001", "10001", "11110", "10100", "10010", "10001"),
    "S": ("01111", "10000", "10000", "01110", "00001", "00001", "11110"),
    "T": ("11111", "00100", "00100", "00100", "00100", "00100", "00100"),
    "U": ("10001", "10001", "10001", "10001", "10001", "10001", "01110"),
    "V": ("10001", "10001", "10001", "10001", "10001", "01010", "00100"),
    "W": ("10001", "10001", "10001", "10101", "10101", "11011", "10001"),
    "X": ("10001", "10001", "01010", "00100", "01010", "10001", "10001"),
    "Y": ("10001", "10001", "01010", "00100", "00100", "00100", "00100"),
    "Z": ("11111", "00001", "00010", "00100", "01000", "10000", "11111"),
    ".": ("00000", "00000", "00000", "00000", "00000", "01100", "01100"),
    ",": ("00000", "00000", "00000", "00000", "00100", "00100", "01000"),
    "-": ("00000", "00000", "00000", "11111", "00000", "00000", "00000"),
    "+": ("00000", "00100", "00100", "11111", "00100", "00100", "00000"),
    "=": ("00000", "00000", "11111", "00000", "11111", "00000", "00000"),
    ":": ("00000", "00100", "00100", "00000", "00100", "00100", "00000"),
    "/": ("00001", "00010", "00010", "00100", "01000", "01000", "10000"),
    "(": ("00010", "00100", "01000", "01000", "01000", "00100", "00010"),
    ")": ("01000", "00100", "00010", "00010", "00010", "00100", "01000"),
    "[": ("01110", "01000", "01000", "01000", "01000", "01000", "01110"),
    "]": ("01110", "00010", "00010", "00010", "00010", "00010", "01110"),
    "%": ("11001", "11010", "00010", "00100", "01000", "01011", "10011"),
    "_": ("00000", "00000", "00000", "00000", "00000", "00000", "11111"),
    "|": ("00100", "00100", "00100", "00100", "00100", "00100", "00100"),
    "<": ("00010", "00100", "01000", "10000", "01000", "00100", "00010"),
    ">": ("01000", "00100", "00010", "00001", "00010", "00100", "01000"),
}


class PNGCanvas:
    def __init__(self, w, h, bg=(252, 253, 255)):
        self.w = w
        self.h = h
        self.buf = bytearray(bytes(bg) * (w * h))

    def set_px(self, x, y, col):
        if 0 <= x < self.w and 0 <= y < self.h:
            idx = (y * self.w + x) * 3
            self.buf[idx] = col[0]
            self.buf[idx + 1] = col[1]
            self.buf[idx + 2] = col[2]

    def fill_rect(self, x0, y0, x1, y1, col):
        x0 = max(0, int(x0))
        y0 = max(0, int(y0))
        x1 = min(self.w - 1, int(x1))
        y1 = min(self.h - 1, int(y1))
        if x1 < x0 or y1 < y0:
            return
        row = bytes(col) * (x1 - x0 + 1)
        stride = self.w * 3
        for y in range(y0, y1 + 1):
            off = y * stride + x0 * 3
            self.buf[off : off + len(row)] = row

    def rect(self, x0, y0, x1, y1, col):
        self.line(x0, y0, x1, y0, col)
        self.line(x1, y0, x1, y1, col)
        self.line(x1, y1, x0, y1, col)
        self.line(x0, y1, x0, y0, col)

    def line(self, x0, y0, x1, y1, col, thick=1, dashed=False):
        x = int(round(x0))
        y = int(round(y0))
        tx = int(round(x1))
        ty = int(round(y1))
        dx = abs(tx - x)
        dy = abs(ty - y)
        sx = 1 if x < tx else -1
        sy = 1 if y < ty else -1
        err = dx - dy
        step = 0
        while True:
            if (not dashed) or ((step // 5) % 2 == 0):
                if thick <= 1:
                    self.set_px(x, y, col)
                else:
                    r = thick // 2
                    self.fill_rect(x - r, y - r, x + r, y + r, col)
            if x == tx and y == ty:
                break
            e2 = 2 * err
            if e2 > -dy:
                err -= dy
                x += sx
            if e2 < dx:
                err += dx
                y += sy
            step += 1

    def circle(self, cx, cy, r, col, fill=True):
        cx = int(round(cx))
        cy = int(round(cy))
        for dy in range(-r, r + 1):
            for dx in range(-r, r + 1):
                d2 = dx * dx + dy * dy
                if fill:
                    if d2 <= r * r:
                        self.set_px(cx + dx, cy + dy, col)
                else:
                    if (r - 1) * (r - 1) <= d2 <= r * r + 1:
                        self.set_px(cx + dx, cy + dy, col)

    def text(self, x, y, s, col=(25, 28, 36), scale=1):
        cx = int(round(x))
        cy = int(round(y))
        for ch in str(s).upper():
            glyph = _FONT5X7.get(ch, _FONT5X7[" "])
            for gy, row in enumerate(glyph):
                for gx, bit in enumerate(row):
                    if bit == "1":
                        if scale == 1:
                            self.set_px(cx + gx, cy + gy, col)
                        else:
                            self.fill_rect(
                                cx + gx * scale,
                                cy + gy * scale,
                                cx + (gx + 1) * scale - 1,
                                cy + (gy + 1) * scale - 1,
                                col,
                            )
            cx += 6 * scale

    def encode_png(self):
        raw = bytearray()
        stride = self.w * 3
        for y in range(self.h):
            raw.append(0)
            raw.extend(self.buf[y * stride : (y + 1) * stride])
        comp = zlib.compress(bytes(raw), level=6)

        def chunk(tag, data):
            crc = zlib.crc32(tag + data) & 0xFFFFFFFF
            return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", crc)

        ihdr = struct.pack(">IIBBBBB", self.w, self.h, 8, 2, 0, 0, 0)
        return b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", ihdr) + chunk(b"IDAT", comp) + chunk(b"IEND", b"")


INK, MUTED, GRID = (25, 32, 46), (92, 102, 118), (226, 231, 238)
BLUE, ORANGE, GREEN, GREY, RED = (40, 98, 180), (214, 120, 30), (30, 140, 104), (165, 174, 188), (190, 44, 44)


class Panel:
    """Linear axes on a PNGCanvas; labels use only the 5x7 font's characters."""

    def __init__(self, cv, box, xlim, ylim, title, xlabel, ylabel, xticks, yticks):
        self.cv, self.box, self.xlim, self.ylim = cv, box, xlim, ylim
        x0, y0, x1, y1 = box
        cv.fill_rect(x0, y0, x1, y1, (255, 255, 255))
        for v, lab in xticks:
            px, _ = self.at(v, ylim[0])
            cv.line(px, y0, px, y1, GRID)
            cv.text(px - 3 * len(lab), y1 + 8, lab, MUTED)
        for v, lab in yticks:
            _, py = self.at(xlim[0], v)
            cv.line(x0, py, x1, py, GRID)
            cv.text(x0 - 6 * len(lab) - 6, py - 3, lab, MUTED)
        cv.rect(x0, y0, x1, y1, MUTED)
        cv.text(x0, y0 - 32, title, INK)
        cv.text(x0, y0 - 16, "Y: " + ylabel, MUTED)
        cv.text((x0 + x1) // 2 - 3 * len(xlabel), y1 + 24, xlabel, MUTED)

    def at(self, x, y):
        x0, y0, x1, y1 = self.box
        fx = (x - self.xlim[0]) / (self.xlim[1] - self.xlim[0])
        fy = (y - self.ylim[0]) / (self.ylim[1] - self.ylim[0])
        return (int(round(x0 + min(1.0, max(0.0, fx)) * (x1 - x0))),
                int(round(y1 - min(1.0, max(0.0, fy)) * (y1 - y0))))

    def seg(self, xa, ya, xb, yb, col, thick=1, dashed=False):
        self.cv.line(*self.at(xa, ya), *self.at(xb, yb), col, thick, dashed)

    def bar(self, xa, xb, y, col, label):
        pa, pt = self.at(xa, y)
        pb, base = self.at(xb, self.ylim[0])
        self.cv.fill_rect(pa, pt, pb, base, col)
        self.cv.text((pa + pb) // 2 - 3 * len(label), pt - 11, label, INK)


def new_figure(title):
    cv = PNGCanvas(1280, 620)
    cv.text(24, 16, title, INK, scale=2)
    return cv


def legend(cv, x, y, items):
    for i, (col, text) in enumerate(items):
        cv.fill_rect(x, y + 16 * i, x + 9, y + 9 + 16 * i, col)
        cv.text(x + 16, y + 1 + 16 * i, text, INK)


def fig_joint_miss(res, sim, windows, path):
    cv = new_figure("TIC 206461624: THE FOUR 2027 WINDOWS MISS TOGETHER")
    ticks = [(v, str(v)) for v in (-3, -2, -1, 0, 1, 2, 3)]
    p = Panel(cv, (80, 100, 560, 540), (-3.5, 3.5), (-3.5, 3.5), "4000 MONTE CARLO ORBITS, FULL 5X5 COVARIANCE",
              "APR 8 TIMING OFFSET / SEALED 1-SIGMA", "OTHER WINDOW OFFSET / SEALED 1-SIGMA", ticks, ticks)
    dev = sim["dev"]
    sg = [float(w["sigma"]) for w in windows]
    for i in range(4000):
        x = dev[W_APR][i] / sg[W_APR]
        cv.circle(*p.at(x, dev[W_JAN][i] / sg[W_JAN]), 1, ORANGE)
    for i in range(4000):
        cv.circle(*p.at(dev[W_APR][i] / sg[W_APR], dev[W_NOV][i] / sg[W_NOV]), 1, BLUE)
    for v in (-1, 1):
        p.seg(v, -3.5, v, 3.5, RED, 1, True)
        p.seg(-3.5, v, 3.5, v, RED, 1, True)
    legend(cv, 92, 112, [(BLUE, "NOV 8 (APASTRON)"), (ORANGE, "JAN 5 (PERIASTRON)"), (RED, "SEALED 1-SIGMA WINDOW")])

    q = Panel(cv, (700, 100, 1240, 540), (0.4, 3.6), (-12.0, 0.6), "PROBABILITY THAT ALL FOUR WINDOWS ARE EMPTY",
              "WINDOW HALF-WIDTH", "LOG10 PROBABILITY IF HYPOTHESIS A HOLDS",
              [(m, f"{m}-SIGMA") for m in (1, 2, 3)], [(v, str(v)) for v in range(-12, 1, 2)])
    for m in (1, 2, 3):
        pj = res["mc_full_covariance"]["sealed_windows"][f"{m}sigma"]["p_all_four_miss"]
        pn = erfc_miss(float(m)) ** 4
        q.bar(m - 0.34, m - 0.03, math.log10(max(pj, 1e-12)), BLUE, f"{100.0 * pj:.2f}%")
        q.bar(m + 0.03, m + 0.34, math.log10(max(pn, 1e-12)), GREY, f"{100.0 * pn:.1E}%")
    legend(cv, 1010, 112, [(BLUE, "WITH GAIA COVARIANCE"), (GREY, "IF WINDOWS WERE INDEPENDENT")])
    return save_png(cv, path)


def fig_detection(res, path):
    cv = new_figure("WINDOW COVERAGE IS NOT DETECTION: APR 8 2027, 1-SIGMA WINDOW")
    rows = res["detection"]["strategy_table_23h_0p35mag"]
    for box, noise, title in (((80, 100, 600, 520), "survey", "SURVEY PHOTOMETRY: 40 MMAG / 15 MIN, 15 MMAG FLOOR"),
                              ((700, 100, 1220, 520), "precise", "PRECISE PHOTOMETRY: 10 MMAG / 15 MIN, 5 MMAG FLOOR")):
        p = Panel(cv, box, (0.4, 4.6), (0.0, 1.0), title, "DUTY CYCLE", "PROBABILITY IF HYPOTHESIS A HOLDS",
                  [(i + 1, c[0].replace("pct", "%")) for i, c in enumerate(CADENCES)],
                  [(0.2 * i, f"{0.2 * i:.1f}") for i in range(6)])
        for i, c in enumerate(CADENCES):
            sel = {r["snr"]: r["strategies"]["apr_1sigma"] for r in rows if r["duty"] == c[0] and r["noise"] == noise}
            for j, (val, col) in enumerate(((sel[5]["p_cov"], GREY), (sel[5]["p_det"], BLUE), (sel[10]["p_det"], ORANGE))):
                xa = i + 1 - 0.40 + 0.27 * j
                p.bar(xa, xa + 0.25, val, col, f"{val:.2f}")
        legend(cv, box[0] + 12, box[1] + 12, [(GREY, "COVERAGE (EPHEMERIS ONLY)"), (BLUE, "DETECTION AT 5 SIGMA"),
                                             (ORANGE, "DETECTION AT 10 SIGMA")])
    cv.text(80, 580, "ECLIPSE MODEL: 23 H LONG, 0.35 MAG PEAK, HALF THAT DEPTH ON AVERAGE. AT LEAST 1 H OBSERVED IN ECLIPSE.", MUTED)
    return save_png(cv, path)


def fig_timing_anchor(res, ra, dec, path):
    cv = new_figure("TIME-LABEL OFFSET AND 2017 ANCHOR BIAS")
    jd0 = 2461406.5  # 2027-01-01
    p = Panel(cv, (80, 100, 600, 520), (0.0, 365.0), (-10.0, 12.0), "BJD-TCB MINUS GEOCENTRIC UTC DURING 2027",
              "DAY OF 2027", "MINUTES", [(v, str(v)) for v in range(0, 361, 60)], [(v, str(v)) for v in range(-10, 13, 5)])
    prev = None
    for d in range(366):
        y = bjd_tcb_to_tdb_and_geo_utc(jd0 + d, ra, dec)["total_offset_s"] / 60.0
        if prev is not None:
            p.seg(d - 1, prev, d, y, BLUE, 2)
        prev = y
    p.seg(0.0, 0.0, 365.0, 0.0, MUTED, 1, True)
    for r in res["timing"]["rows"][1:]:
        x = r["bjd_tcb"] - jd0
        px, py = p.at(x, r["total_offset_min"])
        cv.circle(px, py, 4, RED)
        cv.text(px + 8, py - 10, f"{r['label'][5:10]} {r['total_offset_min']:+.2f}", INK)

    anc = res["anchor"]
    gap = anc["gap_h"]
    q = Panel(cv, (700, 100, 1220, 520), (18.0, 28.0), (-4.0, 12.0), "FIRST EGRESS POINT MINUS ECLIPSE MIDPOINT",
              "FULL ECLIPSE DURATION (H)", "HOURS (POSITIVE = ANCHOR IS LATE)",
              [(v, str(v)) for v in range(18, 29, 2)], [(v, str(v)) for v in range(-4, 13, 2)])
    q.seg(18, 0, 28, 0, MUTED, 1, True)
    q.seg(18, 9.0 - gap, 28, 14.0 - gap, RED, 3)
    q.seg(18, -0.5 * gap, 28, -0.5 * gap, RED, 3)
    ramp = anc["first_egress_point"]["delta_g_mag"] / anc["slope_mag_per_h"]
    q.seg(2.0 * ramp, 0.0, 28.0, 14.0 - ramp, BLUE, 3)
    q.seg(18, 3.6, 28, 3.6, GREEN, 1, True)
    q.seg(18, 11.0, 28, 11.0, ORANGE, 1, True)
    q.seg(18, 4.0, 28, 4.0, ORANGE, 1, True)
    legend(cv, 712, 112, [(RED, "LIMITS FOR ANY SYMMETRIC ECLIPSE"), (BLUE, "TRAPEZOID, BOTH POINTS ON THE RAMP"),
                          (GREEN, "0.15 D"), (ORANGE, "RANGE QUOTED IN THE EARLIER AUDIT (4-11 H)")])
    return save_png(cv, path)


def save_png(cv, path):
    data = cv.encode_png()
    path.write_bytes(data)
    return {"sha256": sha256_hex(data), "bytes": len(data)}


def html_table(headers, rows):
    def cell(tag, v):
        return f"<{tag}>{html.escape(str(v))}</{tag}>"
    head = "".join(cell("th", h) for h in headers)
    body = "".join("<tr>" + "".join(cell("td", v) for v in r) + "</tr>" for r in rows)
    return f"<table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>"


def write_report(res, path):
    def pct(x):
        return f"{100.0 * x:.2f}%"
    full, diag = res["mc_full_covariance"], res["mc_diagonal_errors"]
    joint = []
    for m in (1, 2, 3):
        f, d = (x["sealed_windows"][f"{m}sigma"] for x in (full, diag))
        joint.append([f"{m} sigma", pct(f["p_single_miss"][W_APR]), pct(f["p_both_apastron_miss"]),
                      pct(f["p_both_periastron_miss"]), pct(f["p_at_least_two_miss"]), pct(f["p_all_four_miss"]),
                      pct(d["p_all_four_miss"]), f"{100.0 * erfc_miss(float(m)) ** 4:.2g}%"])
    det = []
    for r in res["detection"]["strategy_table_23h_0p35mag"]:
        for name, s in r["strategies"].items():
            det.append([r["duty"], r["noise"], r["snr"], name, pct(s["p_cov"]), pct(s["p_det"]), pct(s["p_no_detection_if_hyp_A"])])
    tim = [[r["label"], r["tcb_minus_utc_s"], r["bary_minus_geo_s"], r["total_offset_min"], r["earlier_method_total_s"],
            r["refined_minus_earlier_s"], r["geocentric_utc"], r["solar_elongation_deg"]] for r in res["timing"]["rows"]]
    anc = res["anchor"]
    rv = res["rv_note"]
    parts = [
        "<!doctype html><html lang='en'><head><meta charset='utf-8'><title>TIC 206461624 2027 windows</title><style>",
        "body{font:16px/1.5 system-ui,sans-serif;max-width:1100px;margin:2rem auto;padding:0 1rem;color:#19202e}",
        "table{border-collapse:collapse;margin:1rem 0;font-size:14px;display:block;overflow-x:auto}",
        "td,th{border:1px solid #d5dbe5;padding:.3rem .6rem;text-align:left}th{background:#f2f5f9}",
        "img{max-width:100%;border:1px solid #d5dbe5}</style></head><body>",
        "<h1>TIC 206461624: what the 2027 windows can and cannot rule out</h1>",
        f"<p>Verdict: {html.escape(res['verdict'])}. Every probability assumes Hypothesis A of the sealed prediction. ",
        "Priority is unassessed. Private.</p>",
        "<h2>Chance that windows are empty even though Hypothesis A is true</h2>",
        html_table(["Half-width", "Apr 8 only", "Both apastron", "Both periastron", "At least two", "All four",
                    "All four, diagonal errors", "All four if independent"], joint),
        "<img src='fig1_correlated_2027_joint_miss.png' alt='Scatter of window offsets and joint miss probabilities'>",
        "<h2>Coverage and detection</h2><p>Eclipse of 23 h and 0.35 mag peak depth. Coverage is the chance that the ",
        "conjunction falls in the window. Detection also needs the observing pattern to record it.</p>",
        html_table(["Duty", "Photometry", "SNR", "Strategy", "Coverage", "Detection", "No detection if Hyp A"], det),
        "<ul>" + "".join(f"<li>{html.escape(a)}</li>" for a in res["detection"]["assumptions"]) + "</ul>",
        "<img src='fig2_coverage_vs_detection_prob.png' alt='Coverage and detection by duty cycle'>",
        "<h2>Time labels</h2>",
        html_table(["Epoch", "TCB-UTC (s)", "Barycentric minus geocentric (s)", "Total (min)", "Earlier method total (s)",
                    "Refined minus earlier (s)", "Geocentric UTC", "Solar elongation (deg)"], tim),
        f"<p>{html.escape(res['timing']['bug'])} {html.escape(res['timing']['method_note'])}</p>",
        "<h2>2017 anchor</h2>",
        f"<p>{html.escape(anc['shape_free_argument'])}</p>",
        html_table(["Duration", "Lowest bias (h)", "Highest bias (h)"], [[k, *v] for k, v in anc["shape_free_bounds_h"].items()]),
        html_table(["Bias (h)", "Bias (d)", "Apr 8 miss, 1 sigma", "Nov 8 miss, 1 sigma"],
                   [[r["bias_h"], r["bias_d"], *[pct(v) for v in r["p_miss_1sigma_apr_nov"]]] for r in anc["effect_on_sealed_1sigma_windows"]]),
        "<img src='fig3_tcb_roemer_and_anchor_audit.png' alt='Time-label offset through 2027 and anchor bias limits'>",
        "<h2>Radial velocities</h2>",
        f"<p>{html.escape(rv['statement'])} {html.escape(rv['requirement'])}</p>",
        html_table(["K1+K2 (km/s)", "Blend limit (km/s)", "One epoch blended", "Random epochs for 1% miss", "Quarter-period pair resolves"],
                   [[r["k1_plus_k2_km_s"], r["blend_limit_km_s"], pct(r["p_single_epoch_blended"]),
                     r["random_phase_epochs_for_1pct_miss"] or "not possible", r["quarter_period_pair_always_resolves"]] for r in rv["table"]]),
        "<p>Nachmani, Faigler and Mazeh (2026), MNRAS 546(4), doi:10.1093/mnras/stag250. ",
        f"{html.escape(rv['what_the_paper_supports'])}</p>",
        "<h2>Controls</h2>",
        html_table(["Control", "Result"], [[k, "PASS" if v["pass"] else "FAIL"] for k, v in res["controls"].items()]),
        f"<p>Cross-ISA digest: <code>{res['cross_isa_digest']}</code></p></body></html>\n",
    ]
    data = "".join(parts).encode("utf-8")
    path.write_bytes(data)
    return {"sha256": sha256_hex(data), "bytes": len(data)}


# =============================================================================
# 12. MAIN
# =============================================================================

DEFAULTS = {
    "isa_expect": "",
    "in_archival": "inputs/archival-epochs.tar",
    "in_archival_sha256": ARCHIVAL_SHA256,
    "in_prediction": "inputs/PRE_REGISTERED_PREDICTION_TIC206461624.json",
    "in_prediction_sha256": PREDICTION_SHA256,
    "out": "result.json",
    "visuals_dir": "visuals",
    "budget_s": "300",
}


def parse_args(argv):
    cfg = dict(DEFAULTS)
    for tok in argv:
        key, sep, val = tok.partition("=")
        if not sep or key not in cfg:
            raise ValueError(f"unknown argument: {tok}")
        cfg[key] = val
    if cfg["in_archival_sha256"] != ARCHIVAL_SHA256 or cfg["in_prediction_sha256"] != PREDICTION_SHA256:
        raise ValueError("argument SHA-256 differs from the pin in this script")
    return cfg


def write_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def run(cfg, t0):
    tar_raw = pathlib.Path(cfg["in_archival"]).read_bytes()
    pred_path = pathlib.Path(cfg["in_prediction"])
    pred_raw = pred_path.read_bytes()
    require_sha256(tar_raw, ARCHIVAL_SHA256, "archival-epochs.tar")
    pred_before = require_sha256(pred_raw, PREDICTION_SHA256, "prediction")
    with tarfile.open(fileobj=io.BytesIO(tar_raw), mode="r:") as tf:
        orbits_raw = tf.extractfile(MEMBER_ORBITS).read()
        phot_raw = tf.extractfile(MEMBER_PHOT).read()
    require_sha256(orbits_raw, MEMBER_ORBITS_SHA256, MEMBER_ORBITS)
    require_sha256(phot_raw, MEMBER_PHOT_SHA256, MEMBER_PHOT)
    # Decimal literals become exact rationals, so the pivot test and the period identity are exact.
    rows = [r for r in json.loads(orbits_raw, parse_float=Fraction)["rows"] if r["source_id"] == SOURCE_ID]
    if len(rows) != 1:
        raise ValueError(f"expected one orbit row, found {len(rows)}")
    row = rows[0]
    pred = json.loads(pred_raw, parse_float=Fraction)
    ra, dec = float(row["ra"]), float(row["dec"])

    post = load_posterior(row)
    windows = load_windows(pred)
    cyc = peri_cycle_numbers(post, windows)
    normals = draw_normals(N_MC, SEED)
    sim = simulate(post, windows, normals, True)
    sim_diag = simulate(post, windows, normals, False)
    mc_full, mc_diag = analyse_mc(sim, windows), analyse_mc(sim_diag, windows)
    sigma_p = post["err"][3]

    linear, simulated = [], []
    for mc, flag in ((mc_full, True), (mc_diag, False)):
        for i in (W_JAN, W_AUG):
            linear.append(rnd(delta_method_sigma(post, cyc[i]["n"], flag), 4))
            simulated.append(mc["mc_sigma_d"][i])

    anchor_bjd = pred["archival_anchor_event"]["bjd_anchor"]
    anchor = anchor_audit(egress_pair(read_epoch_photometry(phot_raw.decode("utf-8"))), pred, windows, sigma_p)
    controls = run_controls({
        "post": post, "windows": windows, "row": row, "tar_raw": tar_raw, "pred_raw": pred_raw,
        "mc_full": mc_full, "anchor": anchor_bjd, "anchor_audit": anchor,
    })
    core = {
        "schema": "tic206461624_cov_mc_v1_1_0",
        "condition": "All probabilities assume Hypothesis A of the sealed prediction.",
        "inputs": {
            "archival_sha256": ARCHIVAL_SHA256,
            "prediction_sha256_before": pred_before,
            "prediction_sha256_after": sha256_hex(pred_path.read_bytes()),
        },
        "n_mc": N_MC,
        "seed": SEED,
        "posterior": {
            "parameters": list(MC_PARAMS),
            "mean": [rnd(v, 9) for v in post["mean"]],
            "error": [rnd(v, 9) for v in post["err"]],
            "correlation": [[rnd(v, 9) for v in r] for r in post["corr"]],
            "exact_ldl_pivots": [rnd(v, 9) for v in post["pivots"]],
        },
        "periastron_cycles": {windows[i]["label"]: {
            "cycles_from_gaia_periastron": cyc[i]["n"],
            "spectroscopic_omega_time_minus_sealed_mid_d": rnd(cyc[i]["offset_from_sealed_mid_d"], 4),
        } for i in (W_JAN, W_AUG)},
        "centring_note": ("Monte Carlo offsets are measured from each window's nominal time, so the sealed midpoints are kept. "
                          "The sealed periastron midpoints used the astrometric argument of periastron."),
        "mc_full_covariance": mc_full,
        "mc_diagonal_errors": mc_diag,
        "delta_method": {"order": ["Jan full", "Aug full", "Jan diagonal", "Aug diagonal"],
                         "linear_sigma_d": linear, "mc_sigma_d": simulated},
        "naive_independent_all_four_miss": {f"{m}sigma": rnd(erfc_miss(float(m)) ** 4, 12) for m in (1, 2, 3)},
        "analytic_single_window_miss": {f"{m}sigma": rnd(erfc_miss(float(m)), 9) for m in (1, 2, 3)},
        "anchor_error_sensitivity": analyse_anchor_error(sim, windows, sigma_p),
        "apastron_identity": apastron_identity(pred, windows),
        "detection": detection_model(mc_full),
        "timing": timing_audit(anchor_bjd, windows, ra, dec),
        "anchor": {k: v for k, v in anchor.items() if not k.startswith("_")},
        "rv_note": rv_note(),
        "controls": controls,
        "priority": "Priority is unassessed",
    }
    core["acceptance"] = acceptance(core)
    ok = all(core["acceptance"].values()) and all(c["pass"] for c in controls.values())
    core["verdict"] = "PASS" if ok else "FAIL"
    res = dict(core)
    res["cross_isa_digest"] = digest_of(core)

    vdir = pathlib.Path(cfg["visuals_dir"])
    vdir.mkdir(parents=True, exist_ok=True)
    res["visuals"] = {
        "fig1_correlated_2027_joint_miss.png": fig_joint_miss(res, sim, windows, vdir / "fig1_correlated_2027_joint_miss.png"),
        "fig2_coverage_vs_detection_prob.png": fig_detection(res, vdir / "fig2_coverage_vs_detection_prob.png"),
        "fig3_tcb_roemer_and_anchor_audit.png": fig_timing_anchor(res, ra, dec, vdir / "fig3_tcb_roemer_and_anchor_audit.png"),
        "report.html": write_report(res, vdir / "report.html"),
    }
    res["wall_s"] = round(time.monotonic() - t0, 3)
    res["status"] = "COMPLETE" if ok else "FAIL"
    return res


def main():
    t0 = time.monotonic()
    out = pathlib.Path(DEFAULTS["out"])
    meta = {"arch": platform.machine(), "python": platform.python_version()}
    try:
        cfg = parse_args(sys.argv[1:])
        out = pathlib.Path(cfg["out"])
        if cfg["isa_expect"] and cfg["isa_expect"] != meta["arch"]:
            write_json(out, dict(meta, status="INCONCLUSIVE", verdict="INCONCLUSIVE", reason="ISA mismatch"))
            return 2
        res = run(cfg, t0)
    except Exception as exc:  # the runner needs a result file for every failure
        write_json(out, dict(meta, status="FAIL", verdict="FAIL", error=f"{type(exc).__name__}: {exc}"))
        print(f"FAIL {type(exc).__name__}: {exc}", file=sys.stderr)
        raise
    res.update(meta)
    if res["wall_s"] > float(cfg["budget_s"]):
        res.update(status="BUDGET", verdict="INCONCLUSIVE")
    write_json(out, res)
    failed = [k for k, v in res["acceptance"].items() if not v] + [k for k, v in res["controls"].items() if not v["pass"]]
    s1 = res["mc_full_covariance"]["sealed_windows"]["1sigma"]
    print(json.dumps({
        "status": res["status"], "verdict": res["verdict"], "arch": meta["arch"], "wall_s": res["wall_s"],
        "cross_isa_digest": res["cross_isa_digest"], "failed_checks": failed,
        "p_all_four_miss_1sigma": s1["p_all_four_miss"], "p_both_apastron_miss_1sigma": s1["p_both_apastron_miss"],
        "controls_passed": sum(c["pass"] for c in res["controls"].values()), "controls_total": len(res["controls"]),
    }, sort_keys=True))
    return {"COMPLETE": 0, "BUDGET": 75}.get(res["status"], 1)


if __name__ == "__main__":
    sys.exit(main())
