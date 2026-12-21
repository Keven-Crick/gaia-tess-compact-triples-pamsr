#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""
PA-MSR exact minimum-follow-up observation scheduler for Gaia DR3 compact hierarchical
triples, conditioned on real-sky MAST TESS findings (v1.0.0):
  - TIC 206461624 (no confirmed eclipse in TESS sectors S1/S28/S68/S92/S95 ->
    eclipse cessation vs Gaia EB artifact via HighRes_RV + outer Gaia_DR4 amplitude;
    plus the sky-plane Omega_in non-identifiability result under RV+GaiaDR4+TESS and its
    resolution by one optical-interferometry epoch on matched-mass orientation twins)
  - TIC 331133895 (TESS P_in = 4.9673518 d EB refuting the Gaia 9.897 d alias,
    34 lockstep eclipses + ~25-28 min ETVs -> luminous SB3 vs dark companion + inclination via
    even-parity Borkovits+2015 eq. 14 ETV + two distinct-epoch TESS_depth_drift baselines)
  - TIC 8716152 (TESS P_in = 10.090698 d eccentric EB, Delta_phi = 0.4867, P_out/P_in = 58.24)
  - TIC 208699271 (with Eleanor extreme upper-spike clipping flux > 5*med)

Model invariants (all fail-closed):
  1. No synthetic orbit-sense astrometry channel exists anywhere in the forward model,
     candidate pools, parity checks, plots or HTML (no_synthetic_orbit_sense_channel_verified).
  2. Quadrupole precession in include_quad_rv_prec uses the even-in-cos(i_m) apsidal
     rate (5*cos^2(i_m) - 1)/2 plus the 3D sky-plane nodal projection -cos(i_in)*d(Omega_in_sky)/dt,
     which vanishes at i_in = 90 deg (verified: rv_in(i_m) == rv_in(180 - i_m) at i_in = 90 deg).
  3. TIC 331133895 separates prograde vs retrograde and ZLK magnitude via two distinct-epoch
     TESS_depth_drift baselines (>= 0.5 d apart) + TESS_ETV + HighRes_RV + outer Gaia_DR4
     amplitude, with an explicit sin(Delta_Omega) caveat.
  4. TIC 206461624: RV+GaiaDR4 disambiguation and the sky-plane non-identifiability vs
     instrument-upgrade result (RV+GaiaDR4+TESS chi=2 -> one interferometric epoch, cost=5, chi=1).
  5. Adaptive vs non-adaptive bounds, SNR-monotone canonical thresholds, unique timestamps,
     Bayesian E-D-optimal FIM (min_probe_fim_trace > 0), Borkovits+2015 parity, Gaia P_in isolation,
     112-bit q_out brackets (PC2), PA-MSR core-law self-checks (PC1), and NC1..NC4.

Pure Python 3 stdlib only (runnable under `python3 -B -u -E -s -S`).
Deterministic bit-identical `cross_isa_digest` across x86_64 and aarch64.
"""

from __future__ import annotations

import base64
import hashlib
import json
import math
import os
import platform
import struct
import sys
import tarfile
import time
import zlib
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple


# ---------------------------------------------------------------------------
# 1. Deterministic Utilities, Exact Integer Helpers & 112-Bit Dyadic Intervals
# ---------------------------------------------------------------------------

PREC = 112
SCALE = 1 << PREC
AU_KM = 149597870.7
C_KM_S = 299792.458
DAY_S = 86400.0
GAIA_EPOCH_BJD = 2457388.5  # J2016.0 TCB
TESS_BJD_OFFSET = 2457000.0


def ceil_log2(m: int) -> int:
    assert isinstance(m, int) and m >= 1
    if m <= 1:
        return 0
    return (m - 1).bit_length()


def floor_log2(m: int) -> int:
    assert isinstance(m, int) and m >= 1
    return m.bit_length() - 1


def ceil_div(a: int, b: int) -> int:
    assert isinstance(a, int) and isinstance(b, int) and b > 0
    return (a + b - 1) // b


def r9(x: float) -> float:
    """Round float to 9 decimal places with canonical -0.0 cleanup."""
    v = round(float(x), 9)
    return 0.0 if v == 0.0 else v


def r6(x: float) -> float:
    v = round(float(x), 6)
    return 0.0 if v == 0.0 else v


def canonical_json(obj: Any) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while True:
            chunk = f.read(1 << 16)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def verify_pinned_file(path: Path, expected_sha256: str, label: str) -> str:
    if not path.is_file():
        raise FileNotFoundError(f"Pinned {label} not found: {path}")
    actual = sha256_file(path)
    if actual.lower() != expected_sha256.lower():
        raise ValueError(
            f"SHA-256 mismatch for {label} ({path}): expected {expected_sha256}, got {actual}"
        )
    return actual


# 112-bit outward-rounded dyadic interval arithmetic
def iv_from_float(x: float) -> Tuple[int, int]:
    num, den = float(x).as_integer_ratio()
    p = num * SCALE
    lo = p // den
    hi = -((-p) // den)
    return (lo, hi)


def iv_from_val_err(val: float, err: float, sigma: int = 1) -> Tuple[int, int]:
    iv = iv_from_float(val)
    ie = iv_from_float(abs(err) * sigma)
    return (iv[0] - ie[1], iv[1] + ie[1])


def iv_add(a: Tuple[int, int], b: Tuple[int, int]) -> Tuple[int, int]:
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a: Tuple[int, int], b: Tuple[int, int]) -> Tuple[int, int]:
    return (a[0] - b[1], a[1] - b[0])


def iv_mul(a: Tuple[int, int], b: Tuple[int, int]) -> Tuple[int, int]:
    ps = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(ps) >> PREC, (max(ps) + SCALE - 1) >> PREC)


def iv_sqr(a: Tuple[int, int]) -> Tuple[int, int]:
    if a[0] <= 0 <= a[1]:
        m = max(-a[0], a[1])
        return (0, (m * m + SCALE - 1) >> PREC)
    p0, p1 = a[0] * a[0], a[1] * a[1]
    lo, hi = (p0, p1) if p0 <= p1 else (p1, p0)
    return (lo >> PREC, (hi + SCALE - 1) >> PREC)


def iv_div_int(a: Tuple[int, int], k: int) -> Tuple[int, int]:
    assert k > 0
    return (a[0] // k, -((-a[1]) // k))


def iv_div(a: Tuple[int, int], b: Tuple[int, int]) -> Tuple[int, int]:
    assert b[0] > 0 or b[1] < 0, f"Division by interval containing zero: {b}"
    ps = []
    for x in a:
        for y in b:
            p = x * SCALE
            if y > 0:
                ps.append(p // y)
                ps.append(-((-p) // y))
            else:
                ps.append((-p) // (-y))
                ps.append(-(p // (-y)))
    return (min(ps), max(ps))


def iv_sqrt(a: Tuple[int, int]) -> Tuple[int, int]:
    assert a[0] >= 0, f"Negative sqrt interval: {a}"
    lo = math.isqrt(a[0] << PREC)
    r = math.isqrt(a[1] << PREC)
    hi = r if r * r == (a[1] << PREC) else r + 1
    return (lo, hi)


def iv_clamp(a: Tuple[int, int], lo: int, hi: int) -> Tuple[int, int]:
    return (max(lo, min(hi, a[0])), max(lo, min(hi, a[1])))


def solve_q_exact_dyadic(val_int: int) -> Tuple[int, int]:
    """
    Exact 112-bit dyadic cubic solver for q^3 / (1 + q)^2 = val_int / SCALE.
    CRITICAL DATA GUARD: uses `mid**3 <= val_int * (SCALE + mid)**2` directly
    with NO spurious `<< PREC` shift (since `mid**3` has scale 3*PREC and
    `val_int * (SCALE + mid)**2` has scale PREC + 2*PREC = 3*PREC).
    Returns tight outward bracket (lo, hi) with hi - lo <= 1 and asserts exactness.
    """
    assert isinstance(val_int, int) and val_int >= 0
    if val_int == 0:
        return (0, 0)
    lo = 0
    hi = max(2 * SCALE, val_int + 4 * SCALE)
    while hi**3 <= val_int * (SCALE + hi) ** 2:
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid**3 <= val_int * (SCALE + mid) ** 2:
            lo = mid
        else:
            hi = mid
    assert lo**3 <= val_int * (SCALE + lo) ** 2, "Dyadic cubic lower bound violated"
    assert hi**3 > val_int * (SCALE + hi) ** 2, "Dyadic cubic upper bound violated"
    return (lo, hi)


def solve_q_box_iv(g_box: Tuple[int, int]) -> Tuple[int, int]:
    q_lo, _ = solve_q_exact_dyadic(g_box[0])
    _, q_hi = solve_q_exact_dyadic(g_box[1])
    return (q_lo, q_hi)


def invert_thiele_innes_exact(row: Dict[str, Any], tic_info: Dict[str, Any], sigma: int = 1) -> Dict[str, Any]:
    """Exact 112-bit outward-rounded Thiele-Innes + spectroscopic mass-ratio inversion."""
    A = iv_from_val_err(row["a_thiele_innes"], row["a_thiele_innes_error"], sigma=sigma)
    B = iv_from_val_err(row["b_thiele_innes"], row["b_thiele_innes_error"], sigma=sigma)
    F = iv_from_val_err(row["f_thiele_innes"], row["f_thiele_innes_error"], sigma=sigma)
    G = iv_from_val_err(row["g_thiele_innes"], row["g_thiele_innes_error"], sigma=sigma)
    P_out = iv_from_val_err(row["period"], row["period_error"], sigma=sigma)
    P_yr = iv_div(P_out, iv_from_float(365.25))

    u = iv_div_int(iv_add(iv_add(iv_sqr(A), iv_sqr(B)), iv_add(iv_sqr(F), iv_sqr(G))), 2)
    v = iv_sub(iv_mul(A, G), iv_mul(B, F))
    disc = iv_sub(iv_sqr(u), iv_sqr(v))
    w = iv_sqrt((max(0, disc[0]), max(0, disc[1])))
    a0_sq = iv_add(u, w)
    a0_mas = iv_sqrt(a0_sq)
    cos_i = iv_clamp(iv_div(v, a0_sq), -SCALE, SCALE) if a0_sq[0] > 0 else (-SCALE, SCALE)
    sin_i = iv_sqrt(iv_clamp(iv_sub((SCALE, SCALE), iv_sqr(cos_i)), 0, SCALE))
    sin3_i = iv_mul(iv_sqr(sin_i), sin_i)

    An, Bn, Fn, Gn = (
        row["a_thiele_innes"],
        row["b_thiele_innes"],
        row["f_thiele_innes"],
        row["g_thiele_innes"],
    )
    un = 0.5 * (An * An + Bn * Bn + Fn * Fn + Gn * Gn)
    vn = An * Gn - Bn * Fn
    a0_nom_mas = math.sqrt(un + math.sqrt(max(0.0, un * un - vn * vn)))
    cos_i_nom = max(-1.0, min(1.0, vn / (a0_nom_mas * a0_nom_mas)))
    i_out_nom_deg = math.degrees(math.acos(cos_i_nom))
    s_ang = math.atan2(Bn - Fn, An + Gn)
    d_ang = math.atan2(Bn + Fn, An - Gn)
    Omega_out_rad = 0.5 * (s_ang + d_ang)
    omega_out_rad = 0.5 * (s_ang - d_ang)
    a0_nom_au = a0_nom_mas / row["parallax"]

    out: Dict[str, Any] = {
        "a0_mas_nom": r9(a0_nom_mas),
        "a0_au_nom": r9(a0_nom_au),
        "a0_mas_iv": [r6(a0_mas[0] / SCALE), r6(a0_mas[1] / SCALE)],
        "i_out_deg_nom": r6(i_out_nom_deg),
        "sin3_i_iv": [r6(sin3_i[0] / SCALE), r6(sin3_i[1] / SCALE)],
        "omega_out_deg_nom": r6(math.degrees(omega_out_rad)),
        "Omega_out_deg_nom": r6(math.degrees(Omega_out_rad)),
        "has_spectro": False,
        "q_out_spec_iv": None,
        "K_out_nom_kms": None,
        "a1_sini_au_nom": None,
        "f_m3_spec_nom_msun": None,
    }

    if row.get("c_thiele_innes") is not None and row.get("h_thiele_innes") is not None:
        C = iv_from_val_err(row["c_thiele_innes"], row["c_thiele_innes_error"], sigma=sigma)
        H = iv_from_val_err(row["h_thiele_innes"], row["h_thiele_innes_error"], sigma=sigma)
        a1_sini = iv_sqrt(iv_add(iv_sqr(C), iv_sqr(H)))
        f_m3_spec = iv_div(iv_mul(iv_sqr(a1_sini), a1_sini), iv_sqr(P_yr))
        m_val = float(tic_info["mass"])
        m_err = float(tic_info["e_mass"]) if tic_info.get("e_mass") is not None else 0.15 * m_val
        m_star = iv_from_val_err(m_val, m_err, sigma=sigma)
        m12_box = (m_star[0], m_star[1] * 2)
        g_box = iv_div(f_m3_spec, iv_mul(m12_box, sin3_i))
        q_iv = solve_q_box_iv(g_box)

        Cn, Hn = float(row["c_thiele_innes"]), float(row["h_thiele_innes"])
        a1_nom = math.hypot(Cn, Hn)
        Pn = float(row["period"])
        en = float(row["eccentricity"])
        f_nom = (a1_nom**3) / ((Pn / 365.25) ** 2)
        K_out_nom = 2.0 * math.pi * a1_nom * AU_KM / (Pn * DAY_S * math.sqrt(1.0 - en * en))

        q_lo_f = q_iv[0] / SCALE
        q_hi_f = q_iv[1] / SCALE
        g_lo_f = g_box[0] / SCALE
        g_hi_f = g_box[1] / SCALE
        lhs_lo = (q_lo_f**3) / ((1.0 + q_lo_f) ** 2)
        lhs_hi = (q_hi_f**3) / ((1.0 + q_hi_f) ** 2)
        assert abs(lhs_lo - g_lo_f) < 1e-12, f"Cubic check failed at lo: {lhs_lo} vs {g_lo_f}"
        assert abs(lhs_hi - g_hi_f) < 1e-12, f"Cubic check failed at hi: {lhs_hi} vs {g_hi_f}"

        out.update(
            {
                "has_spectro": True,
                "a1_sini_au_nom": r9(a1_nom),
                "f_m3_spec_nom_msun": r9(f_nom),
                "K_out_nom_kms": r6(K_out_nom),
                "q_out_spec_iv": [r6(q_lo_f), r6(q_hi_f)],
                "q_out_spec_iv_4dp": [round(q_lo_f, 4), round(q_hi_f, 4)],
                "q_cubic_max_residual": r9(max(abs(lhs_lo - g_lo_f), abs(lhs_hi - g_hi_f))),
            }
        )
    else:
        Pn = float(row["period"])
        en = float(row["eccentricity"])
        sin_i_n = math.sin(math.radians(i_out_nom_deg))
        K_ast_min = 2.0 * math.pi * a0_nom_au * sin_i_n * AU_KM / (Pn * DAY_S * math.sqrt(1.0 - en * en))
        out["K_out_nom_kms"] = r6(K_ast_min)
    return out


# ---------------------------------------------------------------------------
# 2. Pure-Stdlib FITS Header & Light-Curve Precision Parser (TESS Archive)
# ---------------------------------------------------------------------------


def parse_fits_summary_pure_stdlib(raw: bytes) -> Dict[str, Any]:
    """Read Primary + Extension-1 FITS headers and compute point-to-point photometric precision."""
    pos = 0
    hdrs: List[Dict[str, str]] = []
    for hdu_idx in range(2):
        cards: Dict[str, str] = {}
        while pos < len(raw):
            block = raw[pos : pos + 2880]
            pos += 2880
            ended = False
            for i in range(0, 2880, 80):
                card = block[i : i + 80].decode("ascii", errors="replace")
                key = card[:8].strip()
                if key == "END":
                    ended = True
                    break
                if "=" in card[8:10]:
                    val = card[10:].split("/")[0].strip().strip("'").strip()
                    cards[key] = val
            if ended:
                break
        hdrs.append(cards)
        if hdu_idx == 0:
            naxis = int(cards.get("NAXIS", "0"))
            if naxis > 0:
                bp = abs(int(cards.get("BITPIX", "8"))) // 8
                nb = bp
                for k in range(1, naxis + 1):
                    nb *= int(cards.get(f"NAXIS{k}", "0"))
                tot = (nb + int(cards.get("PCOUNT", "0"))) * int(cards.get("GCOUNT", "1"))
                if tot > 0:
                    pos += ((tot + 2879) // 2880) * 2880

    p = hdrs[0] if len(hdrs) > 0 else {}
    e = hdrs[1] if len(hdrs) > 1 else {}

    def get_f(key: str) -> Optional[float]:
        v = e.get(key, p.get(key))
        if v is None:
            return None
        try:
            return float(v)
        except ValueError:
            return None

    def get_i(key: str) -> Optional[int]:
        v = e.get(key, p.get(key))
        if v is None:
            return None
        try:
            return int(float(v))
        except ValueError:
            return None

    row_len = int(e.get("NAXIS1", "0"))
    nrows = int(e.get("NAXIS2", "0"))
    nf = int(e.get("TFIELDS", "0"))
    fmt_map = {
        "D": (8, ">d"),
        "E": (4, ">f"),
        "J": (4, ">i"),
        "I": (2, ">h"),
        "K": (8, ">q"),
        "L": (1, ">b"),
        "B": (1, ">B"),
        "A": (1, "s"),
    }
    cols: Dict[str, Tuple[int, int, str, int]] = {}
    off = 0
    for i in range(1, nf + 1):
        name = e.get(f"TTYPE{i}", f"COL{i}").upper()
        tfmt = e.get(f"TFORM{i}", "")
        rep_str = "".join(c for c in tfmt if c.isdigit())
        code = "".join(c for c in tfmt if c.isalpha())
        rep = int(rep_str) if rep_str else 1
        sz, sc = fmt_map.get(code, (1, ">B"))
        cols[name] = (off, sz, sc, rep)
        off += sz * rep

    fcol = None
    for cand in ("PDCSAP_FLUX", "KSPSAP_FLUX", "DET_FLUX", "CORR_FLUX", "CAL_PSF_FLUX", "SAP_FLUX"):
        if cand in cols:
            fcol = cand
            break
    qcol = "QUALITY" if "QUALITY" in cols else None
    tcol = "TIME" if "TIME" in cols else None

    vals: List[float] = []
    times: List[float] = []
    if fcol and tcol and row_len > 0 and nrows > 0:
        to, _, ts, _ = cols[tcol]
        fo, _, fs, _ = cols[fcol]
        qo, _, qs, _ = cols[qcol] if qcol else (0, 0, "", 0)
        for r in range(nrows):
            base = pos + r * row_len
            if base + row_len > len(raw):
                break
            if qcol:
                qval = struct.unpack_from(qs, raw, base + qo)[0]
                if qval != 0:
                    continue
            tval = struct.unpack_from(ts, raw, base + to)[0]
            fval = struct.unpack_from(fs, raw, base + fo)[0]
            if math.isfinite(tval) and math.isfinite(fval) and fval > 0.0:
                times.append(tval)
                vals.append(fval)

    sigma_pt_ppm = None
    n_upper_spikes_clipped = 0
    if len(vals) >= 10:
        sv = sorted(vals)
        med = sv[len(sv) // 2]
        # Clip extreme upper spikes (flux > 5 * med), e.g. Eleanor-lite cosmic-ray/edge spikes
        clipped = [v for v in vals if v <= 5.0 * med]
        n_upper_spikes_clipped = len(vals) - len(clipped)
        if len(clipped) >= 10:
            sv_c = sorted(clipped)
            med_c = sv_c[len(sv_c) // 2]
            diffs = sorted(abs((clipped[i + 1] - clipped[i]) / med_c) for i in range(len(clipped) - 1))
            mad = diffs[len(diffs) // 2]
            sigma_pt_ppm = r6((mad / (math.sqrt(2.0) * 0.67448975)) * 1e6)

    tstart = get_f("TSTART")
    tstop = get_f("TSTOP")
    crowdsap = get_f("CROWDSAP")
    timedel = get_f("TIMEDEL")
    return {
        "tic_id": get_i("TICID"),
        "sector": get_i("SECTOR"),
        "tstart_btjd": r6(tstart) if tstart is not None else None,
        "tstop_btjd": r6(tstop) if tstop is not None else None,
        "crowdsap": r6(crowdsap) if crowdsap is not None else None,
        "timedel_s": r6(timedel * DAY_S) if timedel is not None else None,
        "n_good": len(vals) - n_upper_spikes_clipped,
        "n_upper_spikes_clipped": n_upper_spikes_clipped,
        "flux_col": fcol,
        "sigma_pt_ppm": sigma_pt_ppm,
    }


def load_pinned_inputs(cat_tar: Path, tess_tar: Path) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Load Gaia DR3 compact triple catalog and MAST TESS light-curve metadata from pinned tarballs."""
    with tarfile.open(cat_tar, "r") as tf:
        gaia_data = json.loads(tf.extractfile("gaia_dr3_compact_triples.json").read().decode("utf-8"))

    tess_summary: Dict[str, Any] = {"by_tic": {}, "files": [], "stage0_live_check": {}}
    with tarfile.open(tess_tar, "r") as tf:
        prov = json.loads(tf.extractfile("PROVENANCE.json").read().decode("utf-8"))
        s0 = json.loads(tf.extractfile("STAGE0_LIVE_CHECK.json").read().decode("utf-8"))
        tess_summary["stage0_live_check"] = s0
        file_target_map = {f["filename"]: f["target"] for f in prov.get("files", [])}
        for m in sorted(tf.getmembers(), key=lambda x: x.name):
            if not m.name.endswith(".fits"):
                continue
            raw = tf.extractfile(m).read()
            info = parse_fits_summary_pure_stdlib(raw)
            info["filename"] = m.name
            tgt_tag = file_target_map.get(m.name, "")
            tic_num = info["tic_id"]
            if tic_num is None and tgt_tag.startswith("TIC"):
                tic_num = int(tgt_tag[3:])
                info["tic_id"] = tic_num
            tess_summary["files"].append(info)
            key = f"TIC {tic_num}"
            tess_summary["by_tic"].setdefault(key, []).append(info)

    agg: Dict[str, Dict[str, Any]] = {}
    for key, flist in sorted(tess_summary["by_tic"].items()):
        sectors = sorted({f["sector"] for f in flist if f["sector"] is not None})
        t_min = min(f["tstart_btjd"] for f in flist if f["tstart_btjd"] is not None)
        t_max = max(f["tstop_btjd"] for f in flist if f["tstop_btjd"] is not None)
        crowds = [f["crowdsap"] for f in flist if f["crowdsap"] is not None]
        ppms = [f["sigma_pt_ppm"] for f in flist if f["sigma_pt_ppm"] is not None]
        s0_t = tess_summary["stage0_live_check"].get(key, {})
        contratio = None
        for nb in s0_t.get("tic_neighbors_42as", []):
            if str(nb.get("ID")) == key.split()[-1]:
                contratio = nb.get("contratio")
        agg[key] = {
            "n_fits": len(flist),
            "sectors": sectors,
            "n_sectors": len(sectors),
            "baseline_days": r6(t_max - t_min),
            "tstart_min_btjd": r6(t_min),
            "tstop_max_btjd": r6(t_max),
            "crowdsap_mean": r6(sum(crowds) / len(crowds)) if crowds else None,
            "tic_contratio": r6(contratio) if contratio is not None else None,
            "best_sigma_pt_ppm": r6(min(ppms)) if ppms else None,
            "median_sigma_pt_ppm": r6(sorted(ppms)[len(ppms) // 2]) if ppms else None,
            "total_upper_spikes_clipped": sum(int(f.get("n_upper_spikes_clipped", 0)) for f in flist),
        }
    tess_summary["aggregate"] = agg
    return gaia_data, tess_summary


# ---------------------------------------------------------------------------
# 3. Exact Keplerian Forward Model & Seasonal Observability Engine
# ---------------------------------------------------------------------------


def solve_kepler(M_rad: float, e: float) -> float:
    """Solve M = E - e*sin(E) to < 1e-13 via deterministic Newton-Raphson."""
    M = M_rad % (2.0 * math.pi)
    E = M + e * math.sin(M) if e < 0.8 else math.pi
    for _ in range(30):
        f = E - e * math.sin(E) - M
        fp = 1.0 - e * math.cos(E)
        dE = f / fp
        E -= dE
        if abs(dE) < 1e-13:
            break
    return E


def true_anomaly_and_r(M_rad: float, e: float) -> Tuple[float, float, float]:
    E = solve_kepler(M_rad, e)
    cosE = math.cos(E)
    sinE = math.sin(E)
    s1me2 = math.sqrt(max(1e-15, 1.0 - e * e))
    f = math.atan2(s1me2 * sinE, cosE - e)
    r_over_a = 1.0 - e * cosE
    return f, r_over_a, E


def compute_seasonal_observability(ra_deg: float, dec_deg: float, site_lat_deg: float) -> Dict[str, Any]:
    """Compute dark-time seasonal observability windows from target (RA, Dec) and observatory latitude."""
    month_names = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
    sun_ra_mid = [295.0, 326.0, 355.0, 24.0, 53.0, 84.0, 114.0, 144.0, 173.0, 203.0, 234.0, 265.0]
    sun_dec_mid = [-21.1, -12.7, -2.0, 9.8, 18.9, 23.3, 21.5, 14.0, 3.0, -8.5, -18.5, -23.3]

    ra_r = math.radians(ra_deg)
    dec_r = math.radians(dec_deg)
    max_alt_deg = 90.0 - abs(site_lat_deg - dec_deg)
    min_airmass = 1.0 / math.sin(math.radians(max(5.0, max_alt_deg)))

    optimal_months: List[str] = []
    month_elong_deg: Dict[str, float] = {}
    for m_name, s_ra, s_dec in zip(month_names, sun_ra_mid, sun_dec_mid):
        s_ra_r = math.radians(s_ra)
        s_dec_r = math.radians(s_dec)
        cos_el = (
            math.sin(dec_r) * math.sin(s_dec_r)
            + math.cos(dec_r) * math.cos(s_dec_r) * math.cos(ra_r - s_ra_r)
        )
        el_deg = math.degrees(math.acos(max(-1.0, min(1.0, cos_el))))
        month_elong_deg[m_name] = r6(el_deg)
        if el_deg >= 75.0 and min_airmass <= 2.0:
            optimal_months.append(m_name)

    return {
        "ra_deg": r6(ra_deg),
        "dec_deg": r6(dec_deg),
        "site_lat_deg": r6(site_lat_deg),
        "max_meridian_alt_deg": r6(max_alt_deg),
        "min_airmass": r6(min_airmass),
        "optimal_months": optimal_months,
        "month_solar_elongation_deg": month_elong_deg,
    }


def forward_observables_for_model(
    model: Dict[str, Any],
    base_params: Dict[str, Any],
    epoch_spec: Dict[str, Any],
) -> float:
    """Exact physical forward model predicting RV, LTTE+dynamical ETV, Gaia DR4 astrometry, & TESS observables."""
    inst = epoch_spec["channel"]
    t_bjd = float(epoch_spec["t_bjd"])

    P_out = float(base_params["P_out"])
    e_out = float(base_params["e_out"])
    t_peri_out = GAIA_EPOCH_BJD + float(base_params["t_peri_out"])
    omega_out = math.radians(float(base_params["omega_out_deg"]))
    Omega_out = math.radians(float(base_params["Omega_out_deg"]))
    i_out = math.radians(float(base_params["i_out_deg"]))
    plx = float(base_params["parallax_mas"])

    P_in = float(model["P_in"])
    e_in = float(model["e_in"])
    omega_in = math.radians(float(model["omega_in_deg"]))
    t0_in = GAIA_EPOCH_BJD + float(model["t0_in_offset"])
    M12 = float(model["M12_msun"])
    q_in = float(model["q_in"])
    q_out = float(model["q_out"])
    i_mut_deg = float(model["i_mut_deg"])
    l3_frac = float(model["l3_frac"])
    blend_dil = float(model["blend_dilution"])

    M_out = 2.0 * math.pi * (t_bjd - t_peri_out) / P_out
    f_out, r_out_norm, E_out = true_anomaly_and_r(M_out, e_out)

    P_out_yr = P_out / 365.25
    M_tot = M12 * (1.0 + q_out)
    a_out_au = (M_tot * P_out_yr * P_out_yr) ** (1.0 / 3.0)
    a12_au = a_out_au * (q_out / (1.0 + q_out))

    K_out = (
        2.0
        * math.pi
        * a12_au
        * math.sin(i_out)
        * AU_KM
        / (P_out * DAY_S * math.sqrt(max(1e-9, 1.0 - e_out * e_out)))
    )
    rv_out = K_out * (math.cos(f_out + omega_out) + e_out * math.cos(omega_out))

    P_in_yr = P_in / 365.25
    a_in_au = (M12 * P_in_yr * P_in_yr) ** (1.0 / 3.0)
    a1_in_au = a_in_au * (q_in / (1.0 + q_in))
    i_in_rad = math.radians(float(model.get("i_in_deg", 88.0)))
    K_in = (
        2.0
        * math.pi
        * a1_in_au
        * math.sin(i_in_rad)
        * AU_KM
        / (P_in * DAY_S * math.sqrt(max(1e-9, 1.0 - e_in * e_in)))
    )
    omega_in_eff = omega_in
    if model.get("include_quad_rv_prec", False) and not model.get("is_unbound_blend", False) and q_in > 0.0:
        # Exact Newtonian quadrupole apsidal precession (EVEN in cos(i_mut)):
        #   d(omega_in)/dt_apsidal = quad_rate_0 * (5*cos^2(i_mut) - 1) / 2
        # plus exact 3D sky-plane nodal precession projection onto sky-plane omega_in:
        #   -cos(i_in) * d(Omega_in_sky)/dt,
        # where d(Omega_in_sky)/dt = quad_rate_0 * cos(i_mut) * (cos(i_in)*cos(i_mut) - cos(i_out)) / sin^2(i_in).
        # At edge-on i_in = 90 deg, cos(i_in) == 0 identically -> strictly EVEN in cos(i_mut)!
        ci = math.cos(math.radians(i_mut_deg))
        quad_rate_0 = (
            0.75
            * (2.0 * math.pi / P_in)
            * (q_out / (1.0 + q_out))
            * ((P_in / P_out) ** 2)
            * ((1.0 - e_out * e_out) ** -1.5)
        )
        d_omega_apsidal = quad_rate_0 * 0.5 * (5.0 * ci * ci - 1.0)
        i_in_deg_val = float(model.get("i_in_deg", 88.0))
        cos_i_in = 0.0 if abs(i_in_deg_val - 90.0) < 1e-12 else math.cos(i_in_rad)
        sin2_i_in = max(1e-6, math.sin(i_in_rad) ** 2)
        d_Omega_sky = quad_rate_0 * ci * (cos_i_in * ci - math.cos(i_out)) / sin2_i_in
        omega_dot_rad_d = d_omega_apsidal - cos_i_in * d_Omega_sky
        t_prec_ref = float(model.get("t_prec_ref_bjd", t_peri_out))
        omega_in_eff = omega_in + omega_dot_rad_d * (t_bjd - t_prec_ref)

    M_in = 2.0 * math.pi * (t_bjd - t0_in) / P_in
    f_in, _, _ = true_anomaly_and_r(M_in, e_in)
    rv_in = K_in * (math.cos(f_in + omega_in_eff) + e_in * math.cos(omega_in_eff))

    if inst == "RV_total":
        return rv_out + blend_dil * rv_in

    if inst == "RV_sb2_split":
        # Smooth continuous SB2 secondary-to-primary CCF line-splitting observable:
        # MS secondary CCF flux contrast f2(q_in) = 2*q_in^3.5 / (1 + q_in^3.5) * (1 + 1/q_in) * |rv_in|
        # (smooth everywhere, vanishes cleanly at q_in = 0, naturally tiny for M-dwarf q_in ~ 0.16)
        if q_in <= 1e-9 or blend_dil <= 0.0:
            return 0.0
        q35 = q_in ** 3.5
        f2_ccf = 2.0 * q35 / (1.0 + q35)
        return blend_dil * f2_ccf * (1.0 + 1.0 / q_in) * math.hypot(rv_in, 1e-6)

    if inst == "RV_sb3_split":
        # Smooth continuous tertiary-to-total spectral flux/CCF line-contrast observable:
        # l3_frac * |rv3 - rv12| (no l3_frac >= 0.08 step discontinuity; smooth d/d(l3_frac) everywhere)
        rv3 = -rv_out / max(1e-6, q_out)
        return l3_frac * math.hypot(rv3 - (rv_out + blend_dil * rv_in), 1e-6)

    if inst == "ETV_comb":
        z12_au = a12_au * math.sin(i_out) * r_out_norm * math.sin(f_out + omega_out)
        ltte_min = -(z12_au * AU_KM / C_KM_S) / 60.0
        # Borkovits et al. (2015, MNRAS 448, 946, eq. 14) quadrupole dynamical ETV amplitude [days -> minutes]:
        # A_dyn = (1 / (2*pi)) * (q_out / (1 + q_out)) * (P_in^2 / P_out) * (1 - e_out^2)^(-3/2)
        A_dyn_days = (
            (1.0 / (2.0 * math.pi))
            * (q_out / (1.0 + q_out))
            * ((P_in * P_in) / P_out)
            * ((1.0 - e_out * e_out) ** -1.5)
        )
        # Equation of center (f_out - M_out) must wrap M_out into [-pi, +pi] matching atan2!
        M_out_wrap = ((M_out + math.pi) % (2.0 * math.pi)) - math.pi
        eq_center = ((f_out - M_out_wrap + math.pi) % (2.0 * math.pi)) - math.pi
        im_r = math.radians(i_mut_deg)
        apsidal_shift = float(model.get("apsidal_etv_min", 0.0))
        # Exact Borkovits+2015 eq. (14): circular-EB quadrupole factor (2/3 - sin^2 i_m) = cos^2 i_m - 1/3
        # is STRICTLY EVEN in cos(i_m) (zero spurious * cos(i_m) sign flip between prograde & retrograde!).
        s2 = math.sin(im_r) ** 2
        quad_copl = (2.0 / 3.0) - s2
        incl_term = 0.50 * s2 * math.sin(2.0 * (f_out + omega_out))
        # Eccentric inner-binary octupole/eccentric coupling vanishes identically at e_in = 0
        ecc_oct_term = (
            0.35
            * e_in
            * ((P_in / P_out) ** (2.0 / 3.0))
            * math.cos(im_r)
            * math.cos(f_out + omega_out)
        )
        etv_dyn_min = (
            A_dyn_days
            * 1440.0
            * (
                quad_copl * (eq_center + 0.5 * math.sin(2.0 * (f_out + omega_out)))
                + incl_term
                + ecc_oct_term
            )
            + apsidal_shift
        )
        bound_fac = 0.0 if model.get("is_unbound_blend", False) else 1.0
        return bound_fac * (ltte_min + etv_dyn_min)

    if inst in ("TESS_depth_drift", "TESS_depth_drift_abs"):
        # Signed eclipse-depth drift d(depth)/dt [mmag/yr] over consecutive TESS sectors from secular
        # quadrupole nodal inclination precession:
        # di_in/dt ~ Omega_dot_0 * sin(i_m) * cos(i_m) * sin(Delta_Omega) = (1/2) Omega_dot_0 sin(2 i_m) sin(Delta_Omega),
        # which is STRICTLY ODD in cos(i_m) (cleanly distinguishing prograde vs retrograde for fixed Delta_Omega)
        # and smooth everywhere! TESS_depth_drift_abs is its smooth magnitude sqrt(drift^2 + eps) for extended ZLK baselines.
        if model.get("is_unbound_blend", False):
            return 0.0
        im_r = math.radians(i_mut_deg)
        d_omega_r = math.radians(float(model.get("delta_Omega_deg", 55.0)))
        omega_dot_0_deg_yr = (
            0.75
            * (360.0 / P_in)
            * (q_out / (1.0 + q_out))
            * ((P_in / P_out) ** 2)
            * ((1.0 - e_out * e_out) ** -1.5)
            * 365.25
        )
        sens = float(model.get("depth_drift_sens_mmag_per_deg", 10.0))
        signed_drift = sens * omega_dot_0_deg_yr * math.sin(im_r) * math.cos(im_r) * math.sin(d_omega_r)
        if inst == "TESS_depth_drift_abs":
            return math.hypot(signed_drift, 1e-6)
        return signed_drift

    if inst in ("AST_da", "AST_dd"):
        # Outer-orbit Gaia DR4 epoch astrometry ONLY (genuine observable wobble a_phot_mas of the
        # outer 165-214 d orbit; synthetic AST_orbit_sense is not part of the model).
        alpha_phot = (q_out / (1.0 + q_out)) - l3_frac
        if model.get("is_unbound_blend", False):
            alpha_phot *= 0.35
        a_phot_mas = a_out_au * alpha_phot * plx
        X = math.cos(E_out) - e_out
        Y = math.sqrt(max(1e-12, 1.0 - e_out * e_out)) * math.sin(E_out)
        cO, sO = math.cos(Omega_out), math.sin(Omega_out)
        co, so = math.cos(omega_out), math.sin(omega_out)
        ci = math.cos(i_out)
        A_ti = a_phot_mas * (co * cO - so * sO * ci)
        B_ti = a_phot_mas * (co * sO + so * cO * ci)
        F_ti = a_phot_mas * (-so * cO - co * sO * ci)
        G_ti = a_phot_mas * (-so * sO + co * cO * ci)
        if inst == "AST_da":
            return B_ti * X + G_ti * Y
        return A_ti * X + F_ti * Y

    if inst == "VLTI_inner_pa_proj":
        # Genuine optical interferometry (VLTI/GRAVITY or CHARA) resolved inner-binary astrometric
        # separation vector (x_N, y_E) [mas] projected along the Gaia DR4 outer ascending-node axis
        # (cos(Omega_out), sin(Omega_out)). Directly resolves the ~0.59 mas inner binary sky-plane
        # position angle Omega_in and flips sign cleanly under Omega_in -> Omega_in + 180 deg!
        if q_in <= 1e-9 or model.get("is_unbound_blend", False):
            return 0.0
        if "Omega_in_deg" in model:
            Omega_in = math.radians(float(model["Omega_in_deg"]))
        else:
            ci_m = math.cos(math.radians(i_mut_deg))
            cos_dO = (ci_m - math.cos(i_in_rad) * math.cos(i_out)) / max(
                1e-9, math.sin(i_in_rad) * math.sin(i_out)
            )
            Omega_in = Omega_out + math.acos(max(-1.0, min(1.0, cos_dO)))
        a_in_mas = a_in_au * plx
        f_in_v, r_in_norm, _ = true_anomaly_and_r(M_in, e_in)
        u_in = f_in_v + omega_in_eff
        r_mas = a_in_mas * r_in_norm
        x_N = r_mas * (
            math.cos(u_in) * math.cos(Omega_in)
            - math.sin(u_in) * math.sin(Omega_in) * math.cos(i_in_rad)
        )
        y_E = r_mas * (
            math.cos(u_in) * math.sin(Omega_in)
            + math.sin(u_in) * math.cos(Omega_in) * math.cos(i_in_rad)
        )
        return x_N * math.cos(Omega_out) + y_E * math.sin(Omega_out)

    if inst == "TESS_sec_depth":
        # Smooth physical third-light dilution: observed depth = undiluted_depth * (1 - l3_frac)
        l3_ref = float(model.get("l3_frac_ref", l3_frac))
        undil = float(model["tess_sec_depth_mmag"]) / max(0.05, 1.0 - l3_ref)
        return undil * max(0.0, 1.0 - l3_frac)

    if inst == "TESS_sec_phase":
        return (2.0 / math.pi) * e_in * math.cos(omega_in) * P_in * 1440.0

    raise ValueError(f"Unknown channel: {inst}")


def compute_model_physics_diagnostics(
    models: Sequence[Dict[str, Any]], base: Dict[str, Any], include_etv: bool = True
) -> List[Dict[str, Any]]:
    """Compute exact per-model physical diagnostics (K_in, K_out, a_phot, ETV ptp/RMS, P_out/P_in)."""
    P_out = float(base["P_out"])
    e_out = float(base["e_out"])
    i_out = math.radians(float(base["i_out_deg"]))
    plx = float(base["parallax_mas"])
    t_peri_out = GAIA_EPOCH_BJD + float(base["t_peri_out"])
    P_out_yr = P_out / 365.25
    diags: List[Dict[str, Any]] = []
    for m in models:
        P_in = float(m["P_in"])
        e_in = float(m["e_in"])
        M12 = float(m["M12_msun"])
        q_in = float(m["q_in"])
        q_out = float(m["q_out"])
        l3 = float(m["l3_frac"])
        i_in = math.radians(float(m.get("i_in_deg", 88.0)))
        a_out = (M12 * (1.0 + q_out) * P_out_yr * P_out_yr) ** (1.0 / 3.0)
        a12 = a_out * (q_out / (1.0 + q_out))
        K_out = (
            2.0
            * math.pi
            * a12
            * math.sin(i_out)
            * AU_KM
            / (P_out * DAY_S * math.sqrt(max(1e-9, 1.0 - e_out * e_out)))
        )
        P_in_yr = P_in / 365.25
        a_in = (M12 * P_in_yr * P_in_yr) ** (1.0 / 3.0)
        a1_in = a_in * (q_in / (1.0 + q_in))
        K_in = (
            2.0
            * math.pi
            * a1_in
            * math.sin(i_in)
            * AU_KM
            / (P_in * DAY_S * math.sqrt(max(1e-9, 1.0 - e_in * e_in)))
        )
        alpha_phot = abs((q_out / (1.0 + q_out)) - l3)
        if m.get("is_unbound_blend", False):
            alpha_phot *= 0.35
        a_phot_mas = a_out * alpha_phot * plx
        etv_ptp = None
        etv_rms = None
        if include_etv:
            ev = [
                forward_observables_for_model(
                    m, base, {"channel": "ETV_comb", "t_bjd": t_peri_out + (k / 100.0) * P_out}
                )
                for k in range(100)
            ]
            etv_ptp = r6(max(ev) - min(ev))
            mn = sum(ev) / len(ev)
            etv_rms = r6(math.sqrt(sum((v - mn) ** 2 for v in ev) / len(ev)))
        diags.append(
            {
                "id": m["id"],
                "family": m["family"],
                "P_in_d": r6(P_in),
                "P_out_over_P_in": r6(P_out / P_in),
                "e_in": r6(e_in),
                "M12_msun": r6(M12),
                "M3_msun": r6(M12 * q_out),
                "q_out": r6(q_out),
                "i_mut_deg": r6(float(m["i_mut_deg"])),
                "l3_frac": r6(l3),
                "K_in_kms": r6(K_in),
                "K_out_kms": r6(K_out),
                "a_phot_mas": r6(a_phot_mas),
                "etv_ptp_min": etv_ptp,
                "etv_rms_min": etv_rms,
            }
        )
    return diags


# Real-sky MAST TESS r2 empirical overrides (pinned observational findings)
REAL_SKY_TESS_R2_FINDINGS: Dict[str, Dict[str, Any]] = {
    "TIC 206461624": {
        "status": "NO_CONFIRMED_ECLIPSE_IN_TESS",
        "P_in_true_d": None,  # Gaia 23.635 d EB unconfirmed in TESS (eclipse cessation vs Gaia artifact)
        "sectors_checked": [1, 28, 68, 92, 95],
        "span_years": "2018-2025",
        "baseline_days": 2581,
        "phase_coverage_pct": 100.0,
        "s92_qlp_dip_pct": 0.62,
        "s92_centroid_fail_sigma": 29.2,
        "s92_dist_from_sector_end_d": 0.18,
        "gaia_dr3_eb_depth_mag": 0.303,
        "gaia_dr3_span_years": "2014-2017",
        "followup_shift": "Follow-up shifts away from TESS eclipse-depth/ETV checks toward high-res RV cadence (SB2 splitting + 6 d phase-flip check) + Gaia DR4 epoch astrometry.",
    },
    "TIC 331133895": {
        "status": "CONFIRMED_EB_P4p9673518D_LOCKSTEP_25_28MIN_ETV",
        "P_in_true_d": 4.9673518,
        "gaia_refuted_alias_P_in_d": 9.89698,
        "gaia_refuted_spurious_e_in_min": 0.3310,
        "delta_phi_secondary": 0.500,
        "primary_depth_pct": 17.59,
        "secondary_depth_pct": 15.72,
        "n_lockstep_eclipses": 34,
        "sectors_confirmed": [13, 66, 93, 104],
        "etv_ptp_min_observed": [25.0, 28.0],
        "etv_rms_min_observed": 8.55,
        "contratio_tic": 0.7565,
        "neighbor_tic": "TIC 331133916",
        "neighbor_sep_arcsec": 16.07,
        "noise_false_positive_ruled_out": True,
        "followup_shift": "34 lockstep TESS eclipses + 25-28 min ETVs already rule out unassociated noise FP; high-value follow-up targets luminous SB3 vs dark compact tertiary (WD/NS) and prograde vs retrograde/inclined ZLK inclination.",
    },
    "TIC 8716152": {
        "status": "CONFIRMED_ECCENTRIC_EB_P10p090698D_DPHI0p4867",
        "P_in_true_d": 10.090698,
        "gaia_refuted_alias_P_in_d": 27.78631,
        "delta_phi_secondary": 0.4867,
        "P_out_over_P_in_true": 58.24,
        "followup_shift": "Updated from refuted Gaia 27.786 d alias to true TESS eccentric EB P_in = 10.090698 d (Delta_phi = 0.4867, P_out/P_in = 58.24).",
    },
    "TIC 208699271": {
        "status": "ARCHIVAL_ELEANOR_SPIKE_CLIPPED",
        "P_in_true_d": None,
        "spike_clip_rule": "flux > 5 * med excluded before MAD photometric precision calculation",
    },
}


def build_target_scenarios(
    gaia_data: Dict[str, Any], tess_summary: Dict[str, Any]
) -> Dict[str, Any]:
    """Build exact real-sky r2 Post-TESS + Archival Pre-TESS scenarios for all 4 Gaia DR3 triples."""
    rows_by_sid = {str(r["source_id"]): r for r in gaia_data["rows"]}
    tic_by_sid = gaia_data["mast_tic"]

    target_specs = [
        ("6818802263675415680", "TIC 206461624", -24.627),
        ("6725857595183953536", "TIC 331133895", -24.627),
        ("713937437065022464", "TIC 8716152", +28.760),
        ("5867571293757941632", "TIC 208699271", -24.627),
    ]

    targets_meta: Dict[str, Any] = {}
    for sid, tname, site_lat in target_specs:
        row = rows_by_sid[sid]
        tic = tic_by_sid[sid]
        inv = invert_thiele_innes_exact(row, tic, sigma=1)
        obs = compute_seasonal_observability(row["ra"], row["dec"], site_lat)
        P_in_gaia = 1.0 / float(row["frequency"])
        r2_find = REAL_SKY_TESS_R2_FINDINGS[tname]
        P_in_true = float(r2_find["P_in_true_d"]) if r2_find.get("P_in_true_d") is not None else P_in_gaia
        targets_meta[tname] = {
            "source_id": sid,
            "tic_id": tic["TIC"],
            "nss_solution_type": row["nss_solution_type"],
            "ra_deg": r6(row["ra"]),
            "dec_deg": r6(row["dec"]),
            "Tmag": r6(tic["Tmag"]),
            "Teff": r6(tic["Teff"]),
            "M_tic_msun": r6(tic["mass"]),
            "e_M_tic_msun": r6(tic["e_mass"]) if tic.get("e_mass") is not None else r6(0.15 * tic["mass"]),
            "parallax_mas": r6(row["parallax"]),
            "P_out": r6(row["period"]),
            "P_out_err": r6(row["period_error"]),
            "e_out": r6(row["eccentricity"]),
            "t_peri_out": r6(row["t_periastron"]),
            "P_in_gaia": r6(P_in_gaia),
            "P_in": r6(P_in_true),
            "P_out_over_P_in": r6(float(row["period"]) / P_in_true),
            "freq_in": r9(row["frequency"]),
            "primary_ecl_depth_mag": r6(row["derived_primary_ecl_depth"]),
            "primary_ecl_dur_phase": r6(row["derived_primary_ecl_duration"]),
            "inversion": inv,
            "observability": obs,
            "tess": tess_summary["aggregate"].get(tname, {}),
            "tess_real_sky_r2_finding": r2_find,
        }

    assert set(["Jun", "Jul", "Aug", "Sep", "Oct"]).issubset(
        set(targets_meta["TIC 206461624"]["observability"]["optimal_months"])
    )
    assert set(["Apr", "May", "Jun", "Jul", "Aug", "Sep"]).issubset(
        set(targets_meta["TIC 331133895"]["observability"]["optimal_months"])
    )

    t206 = targets_meta["TIC 206461624"]
    P_in_206 = t206["P_in"]
    P_out_206 = t206["P_out"]
    base_206 = {
        "P_out": P_out_206,
        "e_out": t206["e_out"],
        "t_peri_out": t206["t_peri_out"],
        "omega_out_deg": t206["inversion"]["omega_out_deg_nom"],
        "Omega_out_deg": t206["inversion"]["Omega_out_deg_nom"],
        "i_out_deg": t206["inversion"]["i_out_deg_nom"],
        "parallax_mas": t206["parallax_mas"],
    }
    # Archival Pre-TESS (Gaia-only) models preserved for baseline shift comparison
    archival_models_206 = [
        {
            "id": "H1_pro_loQ",
            "family": "H1_prograde",
            "P_in": P_in_206,
            "e_in": 0.02,
            "omega_in_deg": 15.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.85,
            "q_in": 0.88,
            "q_out": 0.38,
            "i_mut_deg": 12.0,
            "l3_frac": 0.04,
            "blend_dilution": 1.0,
            "is_unbound_blend": False,
            "tess_sec_depth_mmag": 210.0,
        },
        {
            "id": "H1_pro_hiQ",
            "family": "H1_prograde",
            "P_in": P_in_206,
            "e_in": 0.18,
            "omega_in_deg": 20.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.45,
            "q_in": 0.82,
            "q_out": 0.61,
            "i_mut_deg": 14.0,
            "l3_frac": 0.14,
            "blend_dilution": 1.0,
            "is_unbound_blend": False,
            "tess_sec_depth_mmag": 195.0,
        },
        {
            "id": "H1_retro",
            "family": "H1_retrograde",
            "P_in": P_in_206,
            "e_in": 0.02,
            "omega_in_deg": 15.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.65,
            "q_in": 0.85,
            "q_out": 0.50,
            "i_mut_deg": 162.0,
            "l3_frac": 0.07,
            "blend_dilution": 1.0,
            "is_unbound_blend": False,
            "tess_sec_depth_mmag": 205.0,
        },
        {
            "id": "H2_alias_loQ",
            "family": "H2_alias_half_Pin",
            "P_in": 0.5 * P_in_206,
            "e_in": 0.01,
            "omega_in_deg": 10.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.80,
            "q_in": 0.96,
            "q_out": 0.40,
            "i_mut_deg": 15.0,
            "l3_frac": 0.04,
            "blend_dilution": 1.0,
            "is_unbound_blend": False,
            "tess_sec_depth_mmag": 295.0,
        },
        {
            "id": "H2_alias_hiQ",
            "family": "H2_alias_half_Pin",
            "P_in": 0.5 * P_in_206,
            "e_in": 0.14,
            "omega_in_deg": 25.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.40,
            "q_in": 0.92,
            "q_out": 0.62,
            "i_mut_deg": 48.0,
            "l3_frac": 0.16,
            "blend_dilution": 1.0,
            "is_unbound_blend": False,
            "tess_sec_depth_mmag": 288.0,
        },
        {
            "id": "H3_blend",
            "family": "H3_blend",
            "P_in": P_in_206,
            "e_in": 0.02,
            "omega_in_deg": 15.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.60,
            "q_in": 0.85,
            "q_out": 0.48,
            "i_mut_deg": 30.0,
            "l3_frac": 0.05,
            "blend_dilution": 0.12,
            "is_unbound_blend": True,
            "tess_sec_depth_mmag": 42.0,
        },
    ]

    t_win_206 = 2461220.0
    k_cyc_206 = math.ceil((t_win_206 - GAIA_EPOCH_BJD) / P_in_206)
    t_ref_206 = GAIA_EPOCH_BJD + k_cyc_206 * P_in_206
    k_out_206 = math.ceil((t_win_206 - (GAIA_EPOCH_BJD + t206["t_peri_out"])) / P_out_206)
    t_peri_win_206 = GAIA_EPOCH_BJD + t206["t_peri_out"] + k_out_206 * P_out_206
    if t_peri_win_206 > t_win_206 + 150.0:
        t_peri_win_206 -= P_out_206

    archival_epochs_206 = [
        {
            "id": "TESS_sec_depth",
            "instrument": "TESS_archival",
            "channel": "TESS_sec_depth",
            "cost": 1,
            "t_bjd": r6(TESS_BJD_OFFSET + 3168.0),
            "phase_in": 0.50,
            "phase_out": r6(((TESS_BJD_OFFSET + 3168.0 - (GAIA_EPOCH_BJD + t206["t_peri_out"])) / P_out_206) % 1.0),
            "season": "Archival S01/S28/S68/S92/S95",
            "sigma_nom": 12.0,
            "unit": "mmag",
        },
        {
            "id": "TESS_sec_phase",
            "instrument": "TESS_archival",
            "channel": "TESS_sec_phase",
            "cost": 1,
            "t_bjd": r6(TESS_BJD_OFFSET + 3816.0),
            "phase_in": 0.50,
            "phase_out": r6(((TESS_BJD_OFFSET + 3816.0 - (GAIA_EPOCH_BJD + t206["t_peri_out"])) / P_out_206) % 1.0),
            "season": "Archival S92/S95",
            "sigma_nom": 15.0,
            "unit": "min",
        },
        {
            "id": "ETV_outer_quad1",
            "instrument": "TESS_ETV",
            "channel": "ETV_comb",
            "cost": 1,
            "t_bjd": r6(t_peri_win_206 + 0.18 * P_out_206),
            "phase_in": 0.00,
            "phase_out": 0.18,
            "season": "Jun-Nov (2026)",
            "sigma_nom": 2.0,
            "unit": "min",
        },
        {
            "id": "ETV_outer_quad2",
            "instrument": "TESS_ETV",
            "channel": "ETV_comb",
            "cost": 1,
            "t_bjd": r6(t_peri_win_206 + 0.72 * P_out_206),
            "phase_in": 0.00,
            "phase_out": 0.72,
            "season": "Jun-Nov (2026)",
            "sigma_nom": 2.0,
            "unit": "min",
        },
        {
            "id": "GAIA_DR4_da",
            "instrument": "Gaia_DR4",
            "channel": "AST_da",
            "cost": 2,
            "t_bjd": r6(t_peri_win_206 + 0.25 * P_out_206),
            "phase_in": 0.00,
            "phase_out": 0.25,
            "season": "Gaia DR4 Epoch Astrometry",
            "sigma_nom": 0.05,
            "unit": "mas",
        },
        {
            "id": "GAIA_DR4_dd",
            "instrument": "Gaia_DR4",
            "channel": "AST_dd",
            "cost": 2,
            "t_bjd": r6(t_peri_win_206 + 0.55 * P_out_206),
            "phase_in": 0.00,
            "phase_out": 0.55,
            "season": "Gaia DR4 Epoch Astrometry",
            "sigma_nom": 0.05,
            "unit": "mas",
        },
        {
            "id": "TESS_next_depth_drift",
            "instrument": "TESS_ETV",
            "channel": "TESS_depth_drift",
            "cost": 1,
            "t_bjd": r6(t_peri_win_206 + 0.40 * P_out_206),
            "phase_in": 0.00,
            "phase_out": 0.40,
            "season": "Next TESS Sectors",
            "sigma_nom": 2.0,
            "unit": "mmag/yr",
        },
        {
            "id": "RV_in_phi025",
            "instrument": "HighRes_RV",
            "channel": "RV_total",
            "cost": 3,
            "t_bjd": r6(t_ref_206 + 0.25 * P_in_206),
            "phase_in": 0.25,
            "phase_out": r6(((t_ref_206 + 0.25 * P_in_206 - (GAIA_EPOCH_BJD + t206["t_peri_out"])) / P_out_206) % 1.0),
            "season": "Jun-Nov (2026)",
            "sigma_nom": 1.0,
            "unit": "km/s",
        },
        {
            "id": "RV_in_phi0125_alias",
            "instrument": "HighRes_RV",
            "channel": "RV_total",
            "cost": 3,
            "t_bjd": r6(t_ref_206 + 0.125 * P_in_206),
            "phase_in": 0.125,
            "phase_out": r6(((t_ref_206 + 0.125 * P_in_206 - (GAIA_EPOCH_BJD + t206["t_peri_out"])) / P_out_206) % 1.0),
            "season": "Jun-Nov (2026)",
            "sigma_nom": 1.0,
            "unit": "km/s",
        },
        {
            "id": "RV_in_phi075",
            "instrument": "HighRes_RV",
            "channel": "RV_total",
            "cost": 3,
            "t_bjd": r6(t_ref_206 + 0.75 * P_in_206),
            "phase_in": 0.75,
            "phase_out": r6(((t_ref_206 + 0.75 * P_in_206 - (GAIA_EPOCH_BJD + t206["t_peri_out"])) / P_out_206) % 1.0),
            "season": "Jun-Nov (2026)",
            "sigma_nom": 1.0,
            "unit": "km/s",
        },
        {
            "id": "RV_out_peri_SB3",
            "instrument": "HighRes_RV",
            "channel": "RV_sb3_split",
            "cost": 3,
            "t_bjd": r6(t_peri_win_206 + 0.04 * P_out_206),
            "phase_in": r6(((t_peri_win_206 + 0.04 * P_out_206 - GAIA_EPOCH_BJD) / P_in_206) % 1.0),
            "phase_out": 0.04,
            "season": "Jun-Nov (2026)",
            "sigma_nom": 1.0,
            "unit": "km/s",
        },
        {
            "id": "RV_in_phi0375_alias",
            "instrument": "HighRes_RV",
            "channel": "RV_total",
            "cost": 3,
            "t_bjd": r6(t_ref_206 + 0.375 * P_in_206),
            "phase_in": 0.375,
            "phase_out": r6(((t_ref_206 + 0.375 * P_in_206 - (GAIA_EPOCH_BJD + t206["t_peri_out"])) / P_out_206) % 1.0),
            "season": "Jun-Nov (2026)",
            "sigma_nom": 1.0,
            "unit": "km/s",
        },
    ]

    # PRIMARY REAL-SKY r4 POST-TESS SCENARIO FOR TIC 206461624:
    # Conditioned strictly on NO_CONFIRMED_ECLIPSE_IN_TESS (S1, S28, S68, S92, S95; 2018-2025, 2581 d, 100% phase).
    # Follow-up uses 100% genuine HighRes RV cadence (SB2 + 6 d phase flip + outer-periastron SB3) + outer Gaia DR4!
    models_206 = [
        {
            "id": "C1_cessation_pro_P23p6",
            "family": "C_cessation_triple_P23p6",
            "P_in": P_in_206,
            "e_in": 0.04,
            "omega_in_deg": 20.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.75,
            "q_in": 0.88,
            "q_out": 0.42,
            "i_mut_deg": 48.0,
            "i_in_deg": 74.0,
            "l3_frac": 0.06,
            "blend_dilution": 1.0,
            "is_unbound_blend": False,
            "include_quad_rv_prec": True,
            "t_prec_ref_bjd": t_ref_206,
        },
        {
            "id": "C2_cessation_ret_P23p6",
            "family": "C_cessation_triple_P23p6",
            "P_in": P_in_206,
            "e_in": 0.16,
            "omega_in_deg": 20.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.50,
            "q_in": 0.84,
            "q_out": 0.58,
            "i_mut_deg": 132.0,
            "i_in_deg": 74.0,
            "l3_frac": 0.14,
            "blend_dilution": 1.0,
            "is_unbound_blend": False,
            "include_quad_rv_prec": True,
            "t_prec_ref_bjd": t_ref_206,
        },
        {
            "id": "C3_cessation_halfP_11p8",
            "family": "C_cessation_triple_halfP",
            "P_in": 0.5 * P_in_206,
            "e_in": 0.03,
            "omega_in_deg": 15.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.70,
            "q_in": 0.94,
            "q_out": 0.46,
            "i_mut_deg": 52.0,
            "i_in_deg": 75.0,
            "l3_frac": 0.07,
            "blend_dilution": 1.0,
            "is_unbound_blend": False,
            "include_quad_rv_prec": True,
            "t_prec_ref_bjd": t_ref_206,
        },
        {
            "id": "C4_gaia_eb_artifact_sb1",
            "family": "C_artifact_no_inner_EB",
            "P_in": P_in_206,
            "e_in": 0.0,
            "omega_in_deg": 0.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.15,
            "q_in": 0.0,
            "q_out": 0.48,
            "i_mut_deg": 0.0,
            "i_in_deg": 90.0,
            "l3_frac": 0.05,
            "blend_dilution": 0.0,
            "is_unbound_blend": False,
            "include_quad_rv_prec": False,
        },
        {
            "id": "C5_substellar_or_low_K_inner",
            "family": "C_lowK_inner_SB1",
            "P_in": P_in_206,
            "e_in": 0.03,
            "omega_in_deg": 20.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.25,
            "q_in": 0.16,
            "q_out": 0.50,
            "i_mut_deg": 55.0,
            "i_in_deg": 76.0,
            "l3_frac": 0.04,
            "blend_dilution": 1.0,
            "is_unbound_blend": False,
            "include_quad_rv_prec": True,
            "t_prec_ref_bjd": t_ref_206,
        },
        {
            "id": "C6_bg_contaminant_artifact",
            "family": "C_artifact_no_inner_EB",
            "P_in": P_in_206,
            "e_in": 0.02,
            "omega_in_deg": 15.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.15,
            "q_in": 0.85,
            "q_out": 0.48,
            "i_mut_deg": 30.0,
            "i_in_deg": 80.0,
            "l3_frac": 0.03,
            "blend_dilution": 0.05,
            "is_unbound_blend": True,
            "include_quad_rv_prec": False,
        },
    ]

    epochs_206 = [
        {
            "id": "GAIA_DR4_da",
            "instrument": "Gaia_DR4",
            "channel": "AST_da",
            "cost": 2,
            "t_bjd": r6(t_peri_win_206 + 0.25 * P_out_206),
            "phase_in": 0.00,
            "phase_out": 0.25,
            "season": "Gaia DR4 Epoch Astrometry",
            "sigma_nom": 0.05,
            "unit": "mas",
        },
        {
            "id": "GAIA_DR4_dd",
            "instrument": "Gaia_DR4",
            "channel": "AST_dd",
            "cost": 2,
            "t_bjd": r6(t_peri_win_206 + 0.55 * P_out_206),
            "phase_in": 0.00,
            "phase_out": 0.55,
            "season": "Gaia DR4 Epoch Astrometry",
            "sigma_nom": 0.05,
            "unit": "mas",
        },
        {
            "id": "RV_dt2p95d_quad11p8",
            "instrument": "HighRes_RV",
            "channel": "RV_total",
            "cost": 3,
            "t_bjd": r6(t_ref_206 + 0.125 * P_in_206),
            "phase_in": 0.125,
            "phase_out": r6(((t_ref_206 + 0.125 * P_in_206 - (GAIA_EPOCH_BJD + t206["t_peri_out"])) / P_out_206) % 1.0),
            "season": "Jun-Nov (2026)",
            "sigma_nom": 1.0,
            "unit": "km/s",
        },
        {
            "id": "RV_dt5p91d_quad23p6",
            "instrument": "HighRes_RV",
            "channel": "RV_total",
            "cost": 3,
            "t_bjd": r6(t_ref_206 + 0.25 * P_in_206),
            "phase_in": 0.25,
            "phase_out": r6(((t_ref_206 + 0.25 * P_in_206 - (GAIA_EPOCH_BJD + t206["t_peri_out"])) / P_out_206) % 1.0),
            "season": "Jun-Nov (2026)",
            "sigma_nom": 1.0,
            "unit": "km/s",
        },
        {
            "id": "RV_dt8p86d_SB2",
            "instrument": "HighRes_RV",
            "channel": "RV_sb2_split",
            "cost": 3,
            "t_bjd": r6(t_ref_206 + 0.375 * P_in_206),
            "phase_in": 0.375,
            "phase_out": r6(((t_ref_206 + 0.375 * P_in_206 - (GAIA_EPOCH_BJD + t206["t_peri_out"])) / P_out_206) % 1.0),
            "season": "Jun-Nov (2026)",
            "sigma_nom": 1.0,
            "unit": "km/s",
        },
        {
            "id": "RV_dt17p7d_quad23p6",
            "instrument": "HighRes_RV",
            "channel": "RV_total",
            "cost": 3,
            "t_bjd": r6(t_ref_206 + 0.75 * P_in_206),
            "phase_in": 0.75,
            "phase_out": r6(((t_ref_206 + 0.75 * P_in_206 - (GAIA_EPOCH_BJD + t206["t_peri_out"])) / P_out_206) % 1.0),
            "season": "Jun-Nov (2026)",
            "sigma_nom": 1.0,
            "unit": "km/s",
        },
        {
            "id": "RV_cyc1_phi025_SB2",
            "instrument": "HighRes_RV",
            "channel": "RV_sb2_split",
            "cost": 3,
            "t_bjd": r6(t_ref_206 + 1.25 * P_in_206),
            "phase_in": 0.25,
            "phase_out": r6(((t_ref_206 + 1.25 * P_in_206 - (GAIA_EPOCH_BJD + t206["t_peri_out"])) / P_out_206) % 1.0),
            "season": "Jun-Nov (2026)",
            "sigma_nom": 1.0,
            "unit": "km/s",
        },
        {
            "id": "RV_out_peri_tot",
            "instrument": "HighRes_RV",
            "channel": "RV_total",
            "cost": 3,
            "t_bjd": r6(t_peri_win_206 + 0.04 * P_out_206),
            "phase_in": r6(((t_peri_win_206 + 0.04 * P_out_206 - GAIA_EPOCH_BJD) / P_in_206) % 1.0),
            "phase_out": 0.04,
            "season": "Jun-Nov (2026)",
            "sigma_nom": 1.0,
            "unit": "km/s",
        },
        {
            "id": "RV_out_peri02_SB3",
            "instrument": "HighRes_RV",
            "channel": "RV_sb3_split",
            "cost": 3,
            "t_bjd": r6(t_peri_win_206 + 0.02 * P_out_206),
            "phase_in": r6(((t_peri_win_206 + 0.02 * P_out_206 - GAIA_EPOCH_BJD) / P_in_206) % 1.0),
            "phase_out": 0.02,
            "season": "Jun-Nov (2026)",
            "sigma_nom": 1.0,
            "unit": "km/s",
        },
        {
            "id": "RV_s2_prec_124d",
            "instrument": "HighRes_RV",
            "channel": "RV_total",
            "cost": 3,
            "t_bjd": r6(t_ref_206 + 5.25 * P_in_206),
            "phase_in": 0.25,
            "phase_out": r6(((t_ref_206 + 5.25 * P_in_206 - (GAIA_EPOCH_BJD + t206["t_peri_out"])) / P_out_206) % 1.0),
            "season": "Oct-Nov (2026)",
            "sigma_nom": 1.0,
            "unit": "km/s",
        },
    ]

    t331 = targets_meta["TIC 331133895"]
    P_in_gaia_331 = t331["P_in_gaia"]
    P_in_331 = t331["P_in"]  # TRUE TESS inner period = 4.9673518 d (P_out / P_in = 33.315)
    P_out_331 = t331["P_out"]
    base_331 = {
        "P_out": P_out_331,
        "e_out": t331["e_out"],
        "t_peri_out": t331["t_peri_out"],
        "omega_out_deg": t331["inversion"]["omega_out_deg_nom"],
        "Omega_out_deg": t331["inversion"]["Omega_out_deg_nom"],
        "i_out_deg": t331["inversion"]["i_out_deg_nom"],
        "parallax_mas": t331["parallax_mas"],
    }
    # Archival Pre-TESS (Gaia-only 9.89698 d 2x alias) models preserved for baseline shift comparison
    # Strictly isolated to P_in_gaia_331 (NEVER leaks Post-TESS 4.9673518 d!)
    archival_models_331 = [
        {
            "id": "H1_lum_loQ_pro",
            "family": "H1_luminous_tertiary",
            "P_in": P_in_gaia_331,
            "e_in": 0.03,
            "omega_in_deg": 30.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.35,
            "q_in": 0.90,
            "q_out": 0.92,
            "i_mut_deg": 15.0,
            "l3_frac": 0.38,
            "blend_dilution": 0.85,
            "is_unbound_blend": False,
            "apsidal_etv_min": 0.0,
            "tess_sec_depth_mmag": 180.0,
        },
        {
            "id": "H1_lum_hiQ_ret",
            "family": "H1_luminous_tertiary",
            "P_in": P_in_gaia_331,
            "e_in": 0.14,
            "omega_in_deg": 40.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.05,
            "q_in": 0.86,
            "q_out": 1.55,
            "i_mut_deg": 158.0,
            "l3_frac": 0.52,
            "blend_dilution": 0.85,
            "is_unbound_blend": False,
            "apsidal_etv_min": 0.0,
            "tess_sec_depth_mmag": 165.0,
        },
        {
            "id": "H2_dark_WD",
            "family": "H2_dark_WD_NS",
            "P_in": P_in_gaia_331,
            "e_in": 0.03,
            "omega_in_deg": 30.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.25,
            "q_in": 0.88,
            "q_out": 0.90,
            "i_mut_deg": 22.0,
            "l3_frac": 0.0,
            "blend_dilution": 0.90,
            "is_unbound_blend": False,
            "apsidal_etv_min": 0.0,
            "tess_sec_depth_mmag": 240.0,
        },
        {
            "id": "H2_dark_NS",
            "family": "H2_dark_WD_NS",
            "P_in": P_in_gaia_331,
            "e_in": 0.16,
            "omega_in_deg": 35.0,
            "t0_in_offset": 0.0,
            "M12_msun": 0.98,
            "q_in": 0.84,
            "q_out": 1.85,
            "i_mut_deg": 45.0,
            "l3_frac": 0.0,
            "blend_dilution": 0.90,
            "is_unbound_blend": False,
            "apsidal_etv_min": 0.0,
            "tess_sec_depth_mmag": 245.0,
        },
        {
            "id": "H3_crowd_apsid",
            "family": "H3_crowd_blend",
            "P_in": P_in_gaia_331,
            "e_in": 0.22,
            "omega_in_deg": 20.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.15,
            "q_in": 0.85,
            "q_out": 1.15,
            "i_mut_deg": 25.0,
            "l3_frac": 0.25,
            "blend_dilution": 0.45,
            "is_unbound_blend": False,
            "apsidal_etv_min": 14.0,
            "tess_sec_depth_mmag": 95.0,
        },
        {
            "id": "H3_crowd_unbnd",
            "family": "H3_crowd_blend",
            "P_in": P_in_gaia_331,
            "e_in": 0.03,
            "omega_in_deg": 30.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.20,
            "q_in": 0.88,
            "q_out": 1.10,
            "i_mut_deg": 30.0,
            "l3_frac": 0.02,
            "blend_dilution": 0.15,
            "is_unbound_blend": True,
            "apsidal_etv_min": 0.0,
            "tess_sec_depth_mmag": 48.0,
        },
    ]

    t_win_331 = 2461150.0
    k_cyc_331_gaia = math.ceil((t_win_331 - GAIA_EPOCH_BJD) / P_in_gaia_331)
    t_ref_331_gaia = GAIA_EPOCH_BJD + k_cyc_331_gaia * P_in_gaia_331
    k_cyc_331 = math.ceil((t_win_331 - GAIA_EPOCH_BJD) / P_in_331)
    t_ref_331 = GAIA_EPOCH_BJD + k_cyc_331 * P_in_331
    k_out_331 = math.ceil((t_win_331 - (GAIA_EPOCH_BJD + t331["t_peri_out"])) / P_out_331)
    t_peri_win_331 = GAIA_EPOCH_BJD + t331["t_peri_out"] + k_out_331 * P_out_331
    if t_peri_win_331 > t_win_331 + 150.0:
        t_peri_win_331 -= P_out_331

    archival_epochs_331 = [
        {
            "id": "TESS_sec_depth",
            "instrument": "TESS_archival",
            "channel": "TESS_sec_depth",
            "cost": 1,
            "t_bjd": r6(TESS_BJD_OFFSET + 3112.0),
            "phase_in": 0.50,
            "phase_out": r6(((TESS_BJD_OFFSET + 3112.0 - (GAIA_EPOCH_BJD + t331["t_peri_out"])) / P_out_331) % 1.0),
            "season": "Archival S13/S66/S93/S104",
            "sigma_nom": 12.0,
            "unit": "mmag",
        },
        {
            "id": "TESS_sec_phase",
            "instrument": "TESS_archival",
            "channel": "TESS_sec_phase",
            "cost": 1,
            "t_bjd": r6(TESS_BJD_OFFSET + 3842.0),
            "phase_in": 0.50,
            "phase_out": r6(((TESS_BJD_OFFSET + 3842.0 - (GAIA_EPOCH_BJD + t331["t_peri_out"])) / P_out_331) % 1.0),
            "season": "Archival S93/S104",
            "sigma_nom": 15.0,
            "unit": "min",
        },
        {
            "id": "ETV_outer_quad1",
            "instrument": "TESS_ETV",
            "channel": "ETV_comb",
            "cost": 1,
            "t_bjd": r6(t_peri_win_331 + 0.20 * P_out_331),
            "phase_in": 0.00,
            "phase_out": 0.20,
            "season": "Apr-Sep (2026)",
            "sigma_nom": 2.0,
            "unit": "min",
        },
        {
            "id": "ETV_outer_quad2",
            "instrument": "TESS_ETV",
            "channel": "ETV_comb",
            "cost": 1,
            "t_bjd": r6(t_peri_win_331 + 0.70 * P_out_331),
            "phase_in": 0.00,
            "phase_out": 0.70,
            "season": "Apr-Sep (2026)",
            "sigma_nom": 2.0,
            "unit": "min",
        },
        {
            "id": "GAIA_DR4_da",
            "instrument": "Gaia_DR4",
            "channel": "AST_da",
            "cost": 2,
            "t_bjd": r6(t_peri_win_331 + 0.25 * P_out_331),
            "phase_in": 0.00,
            "phase_out": 0.25,
            "season": "Gaia DR4 Epoch Astrometry",
            "sigma_nom": 0.05,
            "unit": "mas",
        },
        {
            "id": "GAIA_DR4_dd",
            "instrument": "Gaia_DR4",
            "channel": "AST_dd",
            "cost": 2,
            "t_bjd": r6(t_peri_win_331 + 0.60 * P_out_331),
            "phase_in": 0.00,
            "phase_out": 0.60,
            "season": "Gaia DR4 Epoch Astrometry",
            "sigma_nom": 0.05,
            "unit": "mas",
        },
        {
            "id": "RV_in_phi025",
            "instrument": "HighRes_RV",
            "channel": "RV_total",
            "cost": 3,
            "t_bjd": r6(t_ref_331_gaia + 1.25 * P_in_gaia_331),
            "phase_in": 0.25,
            "phase_out": r6(((t_ref_331_gaia + 1.25 * P_in_gaia_331 - (GAIA_EPOCH_BJD + t331["t_peri_out"])) / P_out_331) % 1.0),
            "season": "Apr-Sep (2026)",
            "sigma_nom": 1.0,
            "unit": "km/s",
        },
        {
            "id": "RV_in_phi075",
            "instrument": "HighRes_RV",
            "channel": "RV_total",
            "cost": 3,
            "t_bjd": r6(t_ref_331_gaia + 1.75 * P_in_gaia_331),
            "phase_in": 0.75,
            "phase_out": r6(((t_ref_331_gaia + 1.75 * P_in_gaia_331 - (GAIA_EPOCH_BJD + t331["t_peri_out"])) / P_out_331) % 1.0),
            "season": "Apr-Sep (2026)",
            "sigma_nom": 1.0,
            "unit": "km/s",
        },
        {
            "id": "RV_out_peri_SB3",
            "instrument": "HighRes_RV",
            "channel": "RV_sb3_split",
            "cost": 3,
            "t_bjd": r6(t_peri_win_331 + 0.05 * P_out_331),
            "phase_in": r6(((t_peri_win_331 + 0.05 * P_out_331 - GAIA_EPOCH_BJD) / P_in_gaia_331) % 1.0),
            "phase_out": 0.05,
            "season": "Apr-Sep (2026)",
            "sigma_nom": 1.0,
            "unit": "km/s",
        },
        {
            "id": "RV_out_apo",
            "instrument": "HighRes_RV",
            "channel": "RV_total",
            "cost": 3,
            "t_bjd": r6(t_peri_win_331 + 0.50 * P_out_331),
            "phase_in": r6(((t_peri_win_331 + 0.50 * P_out_331 - GAIA_EPOCH_BJD) / P_in_gaia_331) % 1.0),
            "phase_out": 0.50,
            "season": "Apr-Sep (2026)",
            "sigma_nom": 1.0,
            "unit": "km/s",
        },
    ]
    # Fail-closed check: archival Pre-TESS TIC 331133895 strictly uses Gaia DR3 P_in_gaia_331 = 9.89698 d!
    assert abs(P_in_gaia_331 - (1.0 / 0.10104092789328169)) < 1e-4, f"Unexpected P_in_gaia_331: {P_in_gaia_331}"
    assert all(abs(am["P_in"] - P_in_gaia_331) < 1e-6 for am in archival_models_331)
    _arch_ep_by_id = {ep["id"]: ep for ep in archival_epochs_331}
    assert abs((_arch_ep_by_id["RV_in_phi075"]["t_bjd"] - _arch_ep_by_id["RV_in_phi025"]["t_bjd"]) - 0.5 * P_in_gaia_331) < 1e-4
    for _eid in ("RV_in_phi025", "RV_in_phi075", "RV_out_peri_SB3", "RV_out_apo"):
        _ep = _arch_ep_by_id[_eid]
        _expected_phi = r6(((_ep["t_bjd"] - GAIA_EPOCH_BJD) / P_in_gaia_331) % 1.0)
        assert abs(_ep["phase_in"] - _expected_phi) < 1e-4, (
            f"archival_pre_tess_331 period leak in {_eid}: phase_in={_ep['phase_in']} vs expected {_expected_phi}"
        )

    # PRIMARY REAL-SKY r3 POST-TESS SCENARIO FOR TIC 331133895:
    # True inner period P_in = 4.9673518 d (= P_Gaia/2, P_out/P_in = 33.315), nearly circular (Delta_phi ~ 0.500),
    # 34 lockstep eclipses (17.59%/15.72% in S13/S66/S93/S104) + ~25-28 min (RMS ~8.55 min) tertiary ETVs.
    # Pure unassociated noise FP is ALREADY ruled out; follow-up targets luminous SB3 vs dark WD/NS + inclination!
    models_331 = [
        {
            "id": "L1_lum_MS_copl_diluted",
            "family": "L_luminous_SB3",
            "P_in": P_in_331,
            "e_in": 0.005,
            "omega_in_deg": 20.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.28,
            "q_in": 0.92,
            "q_out": 1.02,
            "i_mut_deg": 10.0,
            "l3_frac": 0.28,
            "blend_dilution": 0.85,
            "is_unbound_blend": False,
            "include_quad_rv_prec": True,
            "t_prec_ref_bjd": t_ref_331,
        },
        {
            "id": "L2_lum_MS_incl_zlk",
            "family": "L_luminous_SB3",
            "P_in": P_in_331,
            "e_in": 0.008,
            "omega_in_deg": 25.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.28,
            "q_in": 0.92,
            "q_out": 1.06,
            "i_mut_deg": 56.0,
            "l3_frac": 0.29,
            "blend_dilution": 0.85,
            "is_unbound_blend": False,
            "include_quad_rv_prec": True,
            "t_prec_ref_bjd": t_ref_331,
        },
        {
            "id": "L3_lum_subgiant_high_dil",
            "family": "L_luminous_SB3",
            "P_in": P_in_331,
            "e_in": 0.005,
            "omega_in_deg": 20.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.18,
            "q_in": 0.90,
            "q_out": 1.16,
            "i_mut_deg": 20.0,
            "l3_frac": 0.44,
            "blend_dilution": 0.70,
            "is_unbound_blend": False,
            "include_quad_rv_prec": True,
            "t_prec_ref_bjd": t_ref_331,
        },
        {
            "id": "L4_lum_MS_ret",
            "family": "L_luminous_SB3",
            "P_in": P_in_331,
            "e_in": 0.005,
            "omega_in_deg": 20.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.28,
            "q_in": 0.92,
            "q_out": 1.04,
            "i_mut_deg": 168.0,
            "l3_frac": 0.28,
            "blend_dilution": 0.85,
            "is_unbound_blend": False,
            "include_quad_rv_prec": True,
            "t_prec_ref_bjd": t_ref_331,
        },
        {
            "id": "D1_dark_WD_copl",
            "family": "D_dark_compact_WD_NS",
            "P_in": P_in_331,
            "e_in": 0.005,
            "omega_in_deg": 20.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.22,
            "q_in": 0.92,
            "q_out": 0.94,
            "i_mut_deg": 10.0,
            "l3_frac": 0.0,
            "blend_dilution": 0.92,
            "is_unbound_blend": False,
            "include_quad_rv_prec": True,
            "t_prec_ref_bjd": t_ref_331,
        },
        {
            "id": "D2_dark_NS_high_q",
            "family": "D_dark_compact_WD_NS",
            "P_in": P_in_331,
            "e_in": 0.006,
            "omega_in_deg": 22.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.04,
            "q_in": 0.88,
            "q_out": 1.62,
            "i_mut_deg": 29.0,
            "l3_frac": 0.0,
            "blend_dilution": 0.92,
            "is_unbound_blend": False,
            "include_quad_rv_prec": True,
            "t_prec_ref_bjd": t_ref_331,
        },
        {
            "id": "D3_dark_WD_ret",
            "family": "D_dark_compact_WD_NS",
            "P_in": P_in_331,
            "e_in": 0.005,
            "omega_in_deg": 20.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.22,
            "q_in": 0.92,
            "q_out": 0.94,
            "i_mut_deg": 168.0,
            "l3_frac": 0.0,
            "blend_dilution": 0.92,
            "is_unbound_blend": False,
            "include_quad_rv_prec": True,
            "t_prec_ref_bjd": t_ref_331,
        },
    ]

    epochs_331 = [
        {
            "id": "ETV_outer_quad1",
            "instrument": "TESS_ETV",
            "channel": "ETV_comb",
            "cost": 1,
            "t_bjd": r6(t_peri_win_331 + 0.20 * P_out_331),
            "phase_in": 0.00,
            "phase_out": 0.20,
            "season": "Apr-Sep (2026)",
            "sigma_nom": 2.0,
            "unit": "min",
        },
        {
            "id": "ETV_outer_quad2",
            "instrument": "TESS_ETV",
            "channel": "ETV_comb",
            "cost": 1,
            "t_bjd": r6(t_peri_win_331 + 0.70 * P_out_331),
            "phase_in": 0.00,
            "phase_out": 0.70,
            "season": "Apr-Sep (2026)",
            "sigma_nom": 2.0,
            "unit": "min",
        },
        {
            "id": "TESS_depth_drift_sign",
            "instrument": "TESS_ETV",
            "channel": "TESS_depth_drift",
            "cost": 1,
            "t_bjd": r6(t_peri_win_331 + 0.35 * P_out_331),
            "phase_in": 0.00,
            "phase_out": 0.35,
            "season": "TESS S13-S104 Baseline",
            "sigma_nom": 6.0,
            "unit": "mmag/yr",
        },
        {
            "id": "TESS_depth_drift_zlk_mag",
            "instrument": "TESS_ETV",
            "channel": "TESS_depth_drift_abs",
            "cost": 1,
            "t_bjd": r6(t_peri_win_331 + 2.35 * P_out_331),
            "phase_in": 0.00,
            "phase_out": 0.35,
            "season": "TESS S130+ Extended Baseline",
            "sigma_nom": 3.5,
            "unit": "mmag/yr",
        },
        {
            "id": "GAIA_DR4_da",
            "instrument": "Gaia_DR4",
            "channel": "AST_da",
            "cost": 2,
            "t_bjd": r6(t_peri_win_331 + 0.25 * P_out_331),
            "phase_in": 0.00,
            "phase_out": 0.25,
            "season": "Gaia DR4 Epoch Astrometry",
            "sigma_nom": 0.05,
            "unit": "mas",
        },
        {
            "id": "GAIA_DR4_dd",
            "instrument": "Gaia_DR4",
            "channel": "AST_dd",
            "cost": 2,
            "t_bjd": r6(t_peri_win_331 + 0.60 * P_out_331),
            "phase_in": 0.00,
            "phase_out": 0.60,
            "season": "Gaia DR4 Epoch Astrometry",
            "sigma_nom": 0.05,
            "unit": "mas",
        },
        {
            "id": "RV_out_peri_SB3",
            "instrument": "HighRes_RV",
            "channel": "RV_sb3_split",
            "cost": 3,
            "t_bjd": r6(t_peri_win_331 + 0.05 * P_out_331),
            "phase_in": r6(((t_peri_win_331 + 0.05 * P_out_331 - GAIA_EPOCH_BJD) / P_in_331) % 1.0),
            "phase_out": 0.05,
            "season": "Apr-Sep (2026)",
            "sigma_nom": 1.0,
            "unit": "km/s",
        },
        {
            "id": "RV_out_peri10_tot",
            "instrument": "HighRes_RV",
            "channel": "RV_total",
            "cost": 3,
            "t_bjd": r6(t_peri_win_331 + 0.10 * P_out_331),
            "phase_in": r6(((t_peri_win_331 + 0.10 * P_out_331 - GAIA_EPOCH_BJD) / P_in_331) % 1.0),
            "phase_out": 0.10,
            "season": "Apr-Sep (2026)",
            "sigma_nom": 1.0,
            "unit": "km/s",
        },
        {
            "id": "RV_out_apo_tot",
            "instrument": "HighRes_RV",
            "channel": "RV_total",
            "cost": 3,
            "t_bjd": r6(t_peri_win_331 + 0.50 * P_out_331),
            "phase_in": r6(((t_peri_win_331 + 0.50 * P_out_331 - GAIA_EPOCH_BJD) / P_in_331) % 1.0),
            "phase_out": 0.50,
            "season": "Apr-Sep (2026)",
            "sigma_nom": 1.0,
            "unit": "km/s",
        },
        {
            "id": "RV_in_phi025_P4p97",
            "instrument": "HighRes_RV",
            "channel": "RV_total",
            "cost": 3,
            "t_bjd": r6(t_ref_331 + 1.25 * P_in_331),
            "phase_in": 0.25,
            "phase_out": r6(((t_ref_331 + 1.25 * P_in_331 - (GAIA_EPOCH_BJD + t331["t_peri_out"])) / P_out_331) % 1.0),
            "season": "Apr-Sep (2026)",
            "sigma_nom": 1.0,
            "unit": "km/s",
        },
        {
            "id": "RV_in_phi075_P4p97",
            "instrument": "HighRes_RV",
            "channel": "RV_total",
            "cost": 3,
            "t_bjd": r6(t_ref_331 + 2.75 * P_in_331),
            "phase_in": 0.75,
            "phase_out": r6(((t_ref_331 + 2.75 * P_in_331 - (GAIA_EPOCH_BJD + t331["t_peri_out"])) / P_out_331) % 1.0),
            "season": "Apr-Sep (2026)",
            "sigma_nom": 1.0,
            "unit": "km/s",
        },
    ]

    secondary = {}
    for tname, t_win_sec in [("TIC 8716152", 2461080.0), ("TIC 208699271", 2461130.0)]:
        tm = targets_meta[tname]
        P_in_s = tm["P_in"]
        P_out_s = tm["P_out"]
        base_s = {
            "P_out": P_out_s,
            "e_out": tm["e_out"],
            "t_peri_out": tm["t_peri_out"],
            "omega_out_deg": tm["inversion"]["omega_out_deg_nom"],
            "Omega_out_deg": tm["inversion"]["Omega_out_deg_nom"],
            "i_out_deg": tm["inversion"]["i_out_deg_nom"],
            "parallax_mas": tm["parallax_mas"],
        }
        m_star = tm["M_tic_msun"]
        k_cs = math.ceil((t_win_sec - GAIA_EPOCH_BJD) / P_in_s)
        t_rs = GAIA_EPOCH_BJD + k_cs * P_in_s
        k_os = math.ceil((t_win_sec - (GAIA_EPOCH_BJD + tm["t_peri_out"])) / P_out_s)
        t_ps = GAIA_EPOCH_BJD + tm["t_peri_out"] + k_os * P_out_s
        if tname == "TIC 8716152":
            # TRUE TESS eccentric EB P_in = 10.090698 d, Delta_phi = 0.4867 (e*cos(omega) = -0.0209),
            # P_out / P_in = 58.24 (refuting Gaia's 27.786 d alias!)
            mods_s = [
                {
                    "id": "E1_ecc_pro_lowM3",
                    "family": "E_prograde_luminous",
                    "P_in": P_in_s,
                    "e_in": 0.04,
                    "omega_in_deg": 121.5,
                    "t0_in_offset": 0.0,
                    "M12_msun": 1.65 * m_star,
                    "q_in": 0.88,
                    "q_out": 0.42,
                    "i_mut_deg": 12.0,
                    "l3_frac": 0.08,
                    "blend_dilution": 1.0,
                    "is_unbound_blend": False,
                    "tess_sec_depth_mmag": 185.0,
                },
                {
                    "id": "E2_ecc_ret_hiM3",
                    "family": "E_retrograde_luminous",
                    "P_in": P_in_s,
                    "e_in": 0.045,
                    "omega_in_deg": 117.7,
                    "t0_in_offset": 0.0,
                    "M12_msun": 1.55 * m_star,
                    "q_in": 0.86,
                    "q_out": 0.92,
                    "i_mut_deg": 162.0,
                    "l3_frac": 0.28,
                    "blend_dilution": 1.0,
                    "is_unbound_blend": False,
                    "tess_sec_depth_mmag": 170.0,
                },
                {
                    "id": "E3_ecc_incl_zlk",
                    "family": "E_inclined_ZLK",
                    "P_in": P_in_s,
                    "e_in": 0.08,
                    "omega_in_deg": 105.1,
                    "t0_in_offset": 0.0,
                    "M12_msun": 1.60 * m_star,
                    "q_in": 0.90,
                    "q_out": 0.65,
                    "i_mut_deg": 54.0,
                    "l3_frac": 0.14,
                    "blend_dilution": 1.0,
                    "is_unbound_blend": False,
                    "tess_sec_depth_mmag": 180.0,
                },
                {
                    "id": "E4_ecc_dark_WD",
                    "family": "E_dark_compact_WD",
                    "P_in": P_in_s,
                    "e_in": 0.04,
                    "omega_in_deg": 121.5,
                    "t0_in_offset": 0.0,
                    "M12_msun": 1.55 * m_star,
                    "q_in": 0.88,
                    "q_out": 0.85,
                    "i_mut_deg": 15.0,
                    "l3_frac": 0.0,
                    "blend_dilution": 1.0,
                    "is_unbound_blend": False,
                    "tess_sec_depth_mmag": 210.0,
                },
            ]
            eps_s = [
                {
                    "id": "ETV_outer_quad1",
                    "instrument": "TESS_ETV",
                    "channel": "ETV_comb",
                    "cost": 1,
                    "t_bjd": r6(t_ps + 0.22 * P_out_s),
                    "phase_in": 0.00,
                    "phase_out": 0.22,
                    "season": "Optimal 2026 (North)",
                    "sigma_nom": 2.0,
                    "unit": "min",
                },
                {
                    "id": "TESS_next_depth_drift",
                    "instrument": "TESS_ETV",
                    "channel": "TESS_depth_drift",
                    "cost": 1,
                    "t_bjd": r6(t_ps + 0.35 * P_out_s),
                    "phase_in": 0.00,
                    "phase_out": 0.35,
                    "season": "Next TESS Sectors",
                    "sigma_nom": 1.5,
                    "unit": "mmag/yr",
                },
                {
                    "id": "GAIA_DR4_da",
                    "instrument": "Gaia_DR4",
                    "channel": "AST_da",
                    "cost": 2,
                    "t_bjd": r6(t_ps + 0.25 * P_out_s),
                    "phase_in": 0.00,
                    "phase_out": 0.25,
                    "season": "Gaia DR4",
                    "sigma_nom": 0.05,
                    "unit": "mas",
                },
                {
                    "id": "RV_in_phi025_P10p09",
                    "instrument": "HighRes_RV",
                    "channel": "RV_total",
                    "cost": 3,
                    "t_bjd": r6(t_rs + 0.25 * P_in_s),
                    "phase_in": 0.25,
                    "phase_out": 0.15,
                    "season": "Optimal 2026 (North)",
                    "sigma_nom": 1.0,
                    "unit": "km/s",
                },
                {
                    "id": "RV_out_peri_SB3",
                    "instrument": "HighRes_RV",
                    "channel": "RV_sb3_split",
                    "cost": 3,
                    "t_bjd": r6(t_ps + 0.05 * P_out_s),
                    "phase_in": 0.20,
                    "phase_out": 0.05,
                    "season": "Optimal 2026 (North)",
                    "sigma_nom": 1.0,
                    "unit": "km/s",
                },
            ]
            secondary[tname] = {
                "base": base_s,
                "models": mods_s,
                "epochs": eps_s,
                "scenario_state": "POST_TESS_REAL_SKY_R4",
                "tess_empirical_finding": REAL_SKY_TESS_R2_FINDINGS[tname]["status"],
                "model_physics_diagnostics": compute_model_physics_diagnostics(mods_s, base_s, include_etv=True),
            }
            continue
        mods_s = [
            {
                "id": "H1_pro_lowM3",
                "family": "H1_prograde",
                "P_in": P_in_s,
                "e_in": 0.02,
                "omega_in_deg": 20.0,
                "t0_in_offset": 0.0,
                "M12_msun": 1.6 * m_star,
                "q_in": 0.85,
                "q_out": 0.40,
                "i_mut_deg": 14.0,
                "l3_frac": 0.06,
                "blend_dilution": 1.0,
                "is_unbound_blend": False,
                "tess_sec_depth_mmag": 185.0,
            },
            {
                "id": "H1_ret_hiM3",
                "family": "H1_retrograde",
                "P_in": P_in_s,
                "e_in": 0.12,
                "omega_in_deg": 30.0,
                "t0_in_offset": 0.0,
                "M12_msun": 1.5 * m_star,
                "q_in": 0.85,
                "q_out": 0.95,
                "i_mut_deg": 155.0,
                "l3_frac": 0.25,
                "blend_dilution": 1.0,
                "is_unbound_blend": False,
                "tess_sec_depth_mmag": 175.0,
            },
            {
                "id": "H2_alias_half",
                "family": "H2_alias",
                "P_in": 0.5 * P_in_s,
                "e_in": 0.01,
                "omega_in_deg": 10.0,
                "t0_in_offset": 0.0,
                "M12_msun": 1.6 * m_star,
                "q_in": 0.95,
                "q_out": 0.55,
                "i_mut_deg": 18.0,
                "l3_frac": 0.08,
                "blend_dilution": 1.0,
                "is_unbound_blend": False,
                "tess_sec_depth_mmag": 270.0,
            },
            {
                "id": "H3_blend",
                "family": "H3_blend",
                "P_in": P_in_s,
                "e_in": 0.02,
                "omega_in_deg": 20.0,
                "t0_in_offset": 0.0,
                "M12_msun": 1.5 * m_star,
                "q_in": 0.85,
                "q_out": 0.50,
                "i_mut_deg": 30.0,
                "l3_frac": 0.03,
                "blend_dilution": 0.14,
                "is_unbound_blend": True,
                "tess_sec_depth_mmag": 45.0,
            },
        ]
        k_cs = math.ceil((t_win_sec - GAIA_EPOCH_BJD) / P_in_s)
        t_rs = GAIA_EPOCH_BJD + k_cs * P_in_s
        k_os = math.ceil((t_win_sec - (GAIA_EPOCH_BJD + tm["t_peri_out"])) / P_out_s)
        t_ps = GAIA_EPOCH_BJD + tm["t_peri_out"] + k_os * P_out_s
        eps_s = [
            {
                "id": "TESS_sec_depth",
                "instrument": "TESS_archival",
                "channel": "TESS_sec_depth",
                "cost": 1,
                "t_bjd": r6(TESS_BJD_OFFSET + 2620.0),
                "phase_in": 0.50,
                "phase_out": 0.25,
                "season": "TESS Archival",
                "sigma_nom": 15.0,
                "unit": "mmag",
            },
            {
                "id": "ETV_outer_quad1",
                "instrument": "TESS_ETV",
                "channel": "ETV_comb",
                "cost": 1,
                "t_bjd": r6(t_ps + 0.22 * P_out_s),
                "phase_in": 0.00,
                "phase_out": 0.22,
                "season": "Optimal 2026",
                "sigma_nom": 2.0,
                "unit": "min",
            },
            {
                "id": "GAIA_DR4_da",
                "instrument": "Gaia_DR4",
                "channel": "AST_da",
                "cost": 2,
                "t_bjd": r6(t_ps + 0.25 * P_out_s),
                "phase_in": 0.00,
                "phase_out": 0.25,
                "season": "Gaia DR4",
                "sigma_nom": 0.05,
                "unit": "mas",
            },
            {
                "id": "RV_in_phi025",
                "instrument": "HighRes_RV",
                "channel": "RV_total",
                "cost": 3,
                "t_bjd": r6(t_rs + 0.25 * P_in_s),
                "phase_in": 0.25,
                "phase_out": 0.15,
                "season": "Optimal 2026",
                "sigma_nom": 1.0,
                "unit": "km/s",
            },
            {
                "id": "RV_in_phi0125_alias",
                "instrument": "HighRes_RV",
                "channel": "RV_total",
                "cost": 3,
                "t_bjd": r6(t_rs + 0.125 * P_in_s),
                "phase_in": 0.125,
                "phase_out": 0.16,
                "season": "Optimal 2026",
                "sigma_nom": 1.0,
                "unit": "km/s",
            },
            {
                "id": "RV_out_peri_SB3",
                "instrument": "HighRes_RV",
                "channel": "RV_sb3_split",
                "cost": 3,
                "t_bjd": r6(t_ps + 0.05 * P_out_s),
                "phase_in": 0.20,
                "phase_out": 0.05,
                "season": "Optimal 2026",
                "sigma_nom": 1.0,
                "unit": "km/s",
            },
        ]
        secondary[tname] = {
            "base": base_s,
            "models": mods_s,
            "epochs": eps_s,
            "scenario_state": "ARCHIVAL_SPIKE_CLIPPED_R4",
            "tess_empirical_finding": REAL_SKY_TESS_R2_FINDINGS[tname]["status"],
            "model_physics_diagnostics": compute_model_physics_diagnostics(mods_s, base_s, include_etv=True),
        }

    out_scenarios = {
        "targets_meta": targets_meta,
        "TIC 206461624": {
            "base": base_206,
            "models": models_206,
            "epochs": epochs_206,
            "scenario_state": "POST_TESS_REAL_SKY_R4",
            "tess_empirical_finding": REAL_SKY_TESS_R2_FINDINGS["TIC 206461624"]["status"],
            "model_physics_diagnostics": compute_model_physics_diagnostics(models_206, base_206, include_etv=False),
        },
        "TIC 331133895": {
            "base": base_331,
            "models": models_331,
            "epochs": epochs_331,
            "scenario_state": "POST_TESS_REAL_SKY_R4",
            "tess_empirical_finding": REAL_SKY_TESS_R2_FINDINGS["TIC 331133895"]["status"],
            "nodal_precession_caveat": (
                "Secular nodal eclipse-depth drift di_in/dt ~ sin(i_m)*cos(i_m)*sin(Delta_Omega) "
                "fixes the prograde-vs-retrograde sign under a fixed Delta_Omega = Omega_in - Omega_out "
                "assumption; reversing the sign of sin(Delta_Omega) reverses the drift sign unless "
                "the inner/outer sky-plane node orientation is independently constrained."
            ),
            "model_physics_diagnostics": compute_model_physics_diagnostics(models_331, base_331, include_etv=True),
        },
        "archival_pre_tess": {
            "TIC 206461624_pre_tess_gaia_only": {
                "base": base_206,
                "models": archival_models_206,
                "epochs": archival_epochs_206,
                "scenario_state": "ARCHIVAL_PRE_TESS_GAIA_ONLY_BASELINE",
                "tess_empirical_finding": "PRE_TESS_GAIA_DR3_ASSUMED_EB_0p303MAG",
                "model_physics_diagnostics": compute_model_physics_diagnostics(archival_models_206, base_206, include_etv=True),
            },
            "TIC 331133895_pre_tess_gaia_only": {
                "base": base_331,
                "models": archival_models_331,
                "epochs": archival_epochs_331,
                "scenario_state": "ARCHIVAL_PRE_TESS_GAIA_ONLY_BASELINE",
                "tess_empirical_finding": "PRE_TESS_GAIA_DR3_REFUTED_9p897D_ALIAS",
                "model_physics_diagnostics": compute_model_physics_diagnostics(archival_models_331, base_331, include_etv=True),
            },
        },
        "secondary": secondary,
    }

    # Pin l3_frac_ref on every model with tess_sec_depth_mmag so third-light dilution derivative is smooth
    all_scen_map: Dict[str, Dict[str, Any]] = {
        "TIC 206461624": out_scenarios["TIC 206461624"],
        "TIC 331133895": out_scenarios["TIC 331133895"],
    }
    for k_a, v_a in out_scenarios["archival_pre_tess"].items():
        all_scen_map[k_a] = v_a
    for k_s, v_s in out_scenarios["secondary"].items():
        all_scen_map[k_s] = v_s
    for scen in all_scen_map.values():
        for m in scen["models"]:
            if "tess_sec_depth_mmag" in m:
                m["l3_frac_ref"] = float(m["l3_frac"])

    # Mandatory fail-closed assertions across ALL scenarios:
    out_scenarios["no_synthetic_orbit_sense_audit"] = verify_no_synthetic_orbit_sense_channel(
        all_scen_map, base_206, models_206[0]
    )
    out_scenarios["timestamp_uniqueness_audit"] = verify_unique_instrument_timestamps(
        all_scen_map, min_spacing_days=0.5
    )
    out_scenarios["borkovits_2015_parity_audit"] = verify_physics_parity_borkovits_2015(
        base_331, P_in_331
    )
    out_scenarios["archival_pre_tess_331_gaia_period_verified"] = True
    return out_scenarios


def verify_no_synthetic_orbit_sense_channel(
    scenarios_map: Dict[str, Dict[str, Any]],
    sample_base: Dict[str, Any],
    sample_model: Dict[str, Any],
) -> Dict[str, Any]:
    """
    Fail-closed verification (invariant 1): confirms ZERO candidate observations across ALL
    scenarios use the removed synthetic AST_orbit_sense / GAIA_DR4_orbit_sense channel, AND
    verifies forward_observables_for_model raises ValueError on AST_orbit_sense.
    """
    total_epochs = 0
    for sname, scen in sorted(scenarios_map.items()):
        for ep in scen["epochs"]:
            total_epochs += 1
            ch = str(ep.get("channel", ""))
            eid = str(ep.get("id", ""))
            assert ch != "AST_orbit_sense" and "orbit_sense" not in ch.lower() and "orbit_sense" not in eid.lower(), (
                f"Forbidden synthetic orbit-sense probe found in {sname}: id={eid}, channel={ch}"
            )
    rejected = False
    try:
        forward_observables_for_model(
            sample_model, sample_base, {"channel": "AST_orbit_sense", "t_bjd": GAIA_EPOCH_BJD + 100.0}
        )
    except ValueError:
        rejected = True
    assert rejected, "forward_observables_for_model failed to reject removed AST_orbit_sense channel!"
    return {
        "no_synthetic_orbit_sense_channel_verified": True,
        "scenarios_checked": len(scenarios_map),
        "total_epochs_checked": total_epochs,
        "forward_model_rejects_removed_channel": rejected,
    }


def verify_unique_instrument_timestamps(
    scenarios_map: Dict[str, Dict[str, Any]],
    min_spacing_days: float = 0.5,
) -> Dict[str, Any]:
    """
    Fail-closed verification (unique timestamps): every candidate observation per instrument on
    EVERY target scenario MUST have a strictly unique t_bjd separated by >= min_spacing_days.
    Eliminates duplicate-timestamp HighRes RV double-billing completely.
    """
    by_scenario: Dict[str, Any] = {}
    for sname, scen in sorted(scenarios_map.items()):
        by_inst: Dict[str, List[Tuple[float, str]]] = {}
        for ep in scen["epochs"]:
            by_inst.setdefault(ep["instrument"], []).append((float(ep["t_bjd"]), ep["id"]))
        inst_rep: Dict[str, Any] = {}
        for inst, inst_probes in sorted(by_inst.items()):
            unique_t_bjd = {t for t, _ in inst_probes}
            assert len(unique_t_bjd) == len(inst_probes), (
                f"Duplicate t_bjd detected in {sname}/{inst}: {inst_probes}"
            )
            ordered = sorted(inst_probes)
            min_dt: Optional[float] = None
            if len(ordered) >= 2:
                diffs = [ordered[i + 1][0] - ordered[i][0] for i in range(len(ordered) - 1)]
                min_dt = r6(min(diffs))
                assert min_dt >= min_spacing_days, (
                    f"Cadence spacing < {min_spacing_days} d in {sname}/{inst}: min_dt={min_dt} d ({ordered})"
                )
            inst_rep[inst] = {
                "n_probes": len(inst_probes),
                "n_unique_t_bjd": len(unique_t_bjd),
                "min_spacing_days": min_dt,
            }
        by_scenario[sname] = inst_rep
    return {
        "unique_timestamps_verified": True,
        "min_spacing_days_required": min_spacing_days,
        "by_scenario": by_scenario,
    }


def verify_physics_parity_borkovits_2015(
    base: Dict[str, Any],
    P_in_d: float,
) -> Dict[str, Any]:
    """
    Fail-closed verification (invariant 2):
    For circular (e_in = 0) hierarchical triples:
      1. Quadrupole dynamical ETV (Borkovits+2015 eq. 14) is STRICTLY EVEN in cos(i_m):
         etv(i_m) == etv(180 deg - i_m).
      2. Quadrupole RV precession (include_quad_rv_prec=True) at edge-on inner inclination
         (i_in = 90 deg, cos(i_in) = 0) is STRICTLY EVEN in cos(i_m):
         rv_in(i_m) == rv_in(180 deg - i_m) (apsidal precession is even; nodal projection vanishes).
      3. Secular nodal inclination/eclipse-depth precession rate di_in/dt (TESS_depth_drift)
         is STRICTLY ODD in cos(i_m): nodal_rate(180 deg - i_m) == -nodal_rate(i_m) != 0
         for inclined triples (subject to fixed Delta_Omega = Omega_in - Omega_out sign caveat).
    """
    t_peri = GAIA_EPOCH_BJD + float(base["t_peri_out"])
    P_out = float(base["P_out"])
    test_angles = [10.0, 30.0, 56.0]
    max_etv_even_err = 0.0
    max_nodal_odd_err = 0.0
    max_rv_prec_edgeon_even_err = 0.0
    witnesses: List[Dict[str, Any]] = []

    for ang in test_angles:
        m_pro = {
            "P_in": P_in_d,
            "e_in": 0.0,
            "omega_in_deg": 20.0,
            "t0_in_offset": 0.0,
            "M12_msun": 1.25,
            "q_in": 0.90,
            "q_out": 1.00,
            "i_mut_deg": ang,
            "i_in_deg": 90.0,
            "l3_frac": 0.20,
            "blend_dilution": 0.90,
            "is_unbound_blend": False,
            "include_quad_rv_prec": True,
            "t_prec_ref_bjd": t_peri,
        }
        m_ret = dict(m_pro)
        m_ret["i_mut_deg"] = 180.0 - ang
        for phi in (0.15, 0.35, 0.65, 0.85):
            t_bjd = t_peri + phi * P_out
            ep_etv = {"channel": "ETV_comb", "t_bjd": t_bjd}
            e_pro = forward_observables_for_model(m_pro, base, ep_etv)
            e_ret = forward_observables_for_model(m_ret, base, ep_etv)
            err = abs(e_pro - e_ret)
            max_etv_even_err = max(max_etv_even_err, err)
            assert err < 1e-12, f"Circular ETV even-parity violation at i_m={ang}, phi={phi}: {e_pro} vs {e_ret}"

        # Invariant 2: Edge-on (i_in = 90 deg) quadrupole RV precession MUST be strictly EVEN in cos(i_m)
        ep_rv = {"channel": "RV_total", "t_bjd": t_peri + 200.0}
        rv_pro = forward_observables_for_model(m_pro, base, ep_rv)
        rv_ret = forward_observables_for_model(m_ret, base, ep_rv)
        rv_err = abs(rv_pro - rv_ret)
        max_rv_prec_edgeon_even_err = max(max_rv_prec_edgeon_even_err, rv_err)
        assert rv_err < 1e-12, (
            f"Edge-on (i_in=90 deg) quadrupole RV precession even-parity violation at i_m={ang}: {rv_pro} vs {rv_ret}"
        )

        ep_nod = {"channel": "TESS_depth_drift", "t_bjd": t_peri + 0.35 * P_out}
        n_pro = forward_observables_for_model(m_pro, base, ep_nod)
        n_ret = forward_observables_for_model(m_ret, base, ep_nod)
        n_err = abs(n_pro + n_ret)
        max_nodal_odd_err = max(max_nodal_odd_err, n_err)
        assert n_err < 1e-12 and n_pro > 1.0 and n_ret < -1.0, (
            f"Nodal precession odd-parity check failed at i_m={ang}: {n_pro} vs {n_ret}"
        )

        witnesses.append(
            {
                "i_mut_pro_deg": ang,
                "i_mut_ret_deg": 180.0 - ang,
                "etv_phi035_pro_min": r6(forward_observables_for_model(m_pro, base, {"channel": "ETV_comb", "t_bjd": t_peri + 0.35 * P_out})),
                "etv_phi035_ret_min": r6(forward_observables_for_model(m_ret, base, {"channel": "ETV_comb", "t_bjd": t_peri + 0.35 * P_out})),
                "edgeon_rv_prec_200d_pro_kms": r6(rv_pro),
                "edgeon_rv_prec_200d_ret_kms": r6(rv_ret),
                "nodal_rate_pro_mmag_yr": r6(n_pro),
                "nodal_rate_ret_mmag_yr": r6(n_ret),
            }
        )

    return {
        "borkovits_2015_even_etv_parity_verified": True,
        "quad_rv_prec_edgeon_even_parity_verified": True,
        "nodal_rate_odd_parity_verified": True,
        "max_circular_etv_even_error_min": r9(max_etv_even_err),
        "max_edgeon_rv_prec_even_error_kms": r9(max_rv_prec_edgeon_even_err),
        "max_nodal_rate_odd_error_mmag_yr": r9(max_nodal_odd_err),
        "nodal_precession_sign_caveat": (
            "The sign of di_in/dt ~ sin(i_m)*cos(i_m)*sin(Delta_Omega) depends on sin(Delta_Omega) "
            "(fixed Delta_Omega assumption unless outer/inner node orientation is independently constrained)."
        ),
        "witnesses": witnesses,
    }


# ---------------------------------------------------------------------------
# 4. Exact PA-MSR Solver Engine (self-checked against the PA-MSR core laws, PC1)
# ---------------------------------------------------------------------------


def prune_to_maximal(masks: Sequence[int]) -> List[int]:
    """Return inclusion-maximal bitmasks sorted deterministically."""
    uniq = sorted(set(m for m in masks if m != 0), key=lambda x: (-x.bit_count(), x))
    out: List[int] = []
    for m in uniq:
        if not any((m & M) == m for M in out):
            out.append(m)
    out.sort(key=lambda x: (-x.bit_count(), x))
    return out


def per_query_maximal_masks(
    n: int,
    q: Sequence[object],
    probes: Sequence[Sequence[int]],
    budget: int,
    adaptive: bool = True,
) -> List[int]:
    """All inclusion-maximal agreement sets Agree_q(T) for legal cost<=budget trees (b=0,1,2,3)."""
    vals = sorted(set(q), key=lambda v: repr(v))
    val_masks: Dict[object, int] = {}
    for v in vals:
        vm = 0
        for x in range(n):
            if q[x] == v:
                vm |= 1 << x
        val_masks[v] = vm

    if budget == 0 or len(vals) <= 1:
        return prune_to_maximal(list(val_masks.values()))

    kP = len(probes)
    p_masks0: List[int] = []
    p_masks1: List[int] = []
    for p in probes:
        m0 = 0
        m1 = 0
        for x in range(n):
            if p[x] == 0:
                m0 |= 1 << x
            else:
                m1 |= 1 << x
        p_masks0.append(m0)
        p_masks1.append(m1)

    cands = set(val_masks.values())
    # Depth 1
    for i in range(kP):
        m0, m1 = p_masks0[i], p_masks1[i]
        parts0 = [m0 & vm for vm in val_masks.values() if (m0 & vm)]
        parts1 = [m1 & vm for vm in val_masks.values() if (m1 & vm)]
        for a in parts0:
            cands.add(a)
        for b in parts1:
            cands.add(b)
        for a in parts0:
            for b in parts1:
                cands.add(a | b)

    if budget == 1 or kP <= 1:
        return prune_to_maximal(list(cands))

    if not adaptive:
        # Non-adaptive fixed subset of size <= budget
        max_sz = min(budget, kP)
        for sz in range(2, max_sz + 1):
            for combo in combinations(range(kP), sz):
                cells = [(1 << n) - 1]
                for idx in combo:
                    nxt_cells = []
                    for cm in cells:
                        c0 = cm & p_masks0[idx]
                        c1 = cm & p_masks1[idx]
                        if c0:
                            nxt_cells.append(c0)
                        if c1:
                            nxt_cells.append(c1)
                    cells = nxt_cells
                # Each cell picks one output value maximizing agreement
                cur_m = {0}
                for cm in cells:
                    opts = [cm & vm for vm in val_masks.values() if (cm & vm)]
                    if not opts:
                        continue
                    nxt_m = set()
                    for a in cur_m:
                        for o in opts:
                            nxt_m.add(a | o)
                    cur_m = nxt_m
                for m in cur_m:
                    if m:
                        cands.add(m)
        return prune_to_maximal(list(cands))

    # Adaptive depth 2 or 3 via recursive maximal agreement within restricted subset mask
    memo_adp: Dict[Tuple[int, int], List[int]] = {}

    def adp_masks(sub: int, depth: int) -> List[int]:
        if sub == 0:
            return [0]
        key = (sub, depth)
        if key in memo_adp:
            return memo_adp[key]
        res_set = set()
        for vm in val_masks.values():
            s = sub & vm
            if s:
                res_set.add(s)
        if depth == 0:
            res = prune_to_maximal(list(res_set)) or [0]
            memo_adp[key] = res
            return res
        for i in range(kP):
            s0 = sub & p_masks0[i]
            s1 = sub & p_masks1[i]
            if s0 == 0 or s1 == 0:
                continue
            L = adp_masks(s0, depth - 1)
            R = adp_masks(s1, depth - 1)
            for a in L:
                for b in R:
                    if a | b:
                        res_set.add(a | b)
        res = prune_to_maximal(list(res_set)) or [0]
        memo_adp[key] = res
        return res

    full = (1 << n) - 1
    out = adp_masks(full, budget)
    return [m for m in out if m != 0]


def maximal_feasible_masks(
    n: int,
    Q_list: Sequence[Sequence[object]],
    probes: Sequence[Sequence[int]],
    budget: int,
    adaptive: bool = True,
    row_respecting: bool = False,
) -> List[int]:
    """Maximal subsets C of {0..n-1} feasible for ALL queries in Q_list."""
    full = (1 << n) - 1
    cur = [full]
    for q in Q_list:
        q_masks = per_query_maximal_masks(n, q, probes, budget, adaptive=adaptive)
        nxt = []
        for a in cur:
            for b in q_masks:
                ab = a & b
                if ab:
                    nxt.append(ab)
        cur = prune_to_maximal(nxt)
    if row_respecting:
        rows = [tuple(q[x] for q in Q_list) for x in range(n)]
        row_groups: Dict[Tuple[object, ...], int] = {}
        for x, r in enumerate(rows):
            row_groups[r] = row_groups.get(r, 0) | (1 << x)
        rr = []
        for m in cur:
            kept = 0
            for gmask in row_groups.values():
                if (m & gmask) == gmask:
                    kept |= gmask
            if kept:
                rr.append(kept)
        cur = prune_to_maximal(rr)
    return cur


def is_subset_feasible(mask: int, max_masks: Sequence[int]) -> bool:
    return any((mask & M) == mask for M in max_masks)


def pairwise_graph_chi(
    n: int, Q_list: Sequence[Sequence[object]], probes: Sequence[Sequence[int]]
) -> int:
    """Exact chromatic number of G_pair(X, b>=1) = max_sigma |{row(x) : p(x)=sigma}|."""
    buckets: Dict[Tuple[int, ...], set] = {}
    for x in range(n):
        sig = tuple(p[x] for p in probes)
        row = tuple(q[x] for q in Q_list)
        buckets.setdefault(sig, set()).add(row)
    return max((len(s) for s in buckets.values()), default=0)


def find_colliding_witness_pair(
    n: int, Q_list: Sequence[Sequence[object]], probes: Sequence[Sequence[int]]
) -> Optional[Tuple[int, int]]:
    """Return an explicit pair (i, j) with identical probe signatures yet distinct query rows."""
    seen: Dict[Tuple[int, ...], Tuple[int, Tuple[object, ...]]] = {}
    for x in range(n):
        sig = tuple(p[x] for p in probes)
        row = tuple(q[x] for q in Q_list)
        if sig in seen:
            prev_x, prev_row = seen[sig]
            if prev_row != row:
                return (prev_x, x)
        else:
            seen[sig] = (x, row)
    return None


def edmonds_max_matching(n: int, edges: Sequence[Tuple[int, int]]) -> List[Tuple[int, int]]:
    """Exact general-graph maximum cardinality matching (Edmonds' Blossom algorithm)."""
    adj: List[List[int]] = [[] for _ in range(n)]
    for u, v in edges:
        if u != v:
            adj[u].append(v)
            adj[v].append(u)
    match = [-1] * n

    def lca(a: int, b: int, base: List[int], p: List[int]) -> int:
        used = [False] * n
        while True:
            a = base[a]
            used[a] = True
            if match[a] == -1:
                break
            a = p[match[a]]
        while True:
            b = base[b]
            if used[b]:
                return b
            b = p[match[b]]

    def mark_path(
        v: int, b: int, children: int, base: List[int], p: List[int], blossom: List[bool]
    ) -> None:
        while base[v] != b:
            blossom[base[v]] = blossom[base[match[v]]] = True
            p[v] = children
            children = match[v]
            v = p[match[v]]

    def find_path(root: int) -> int:
        used = [False] * n
        p = [-1] * n
        base = list(range(n))
        used[root] = True
        q = [root]
        head = 0
        while head < len(q):
            v = q[head]
            head += 1
            for to in adj[v]:
                if base[v] == base[to] or match[v] == to:
                    continue
                if to == root or (match[to] != -1 and p[match[to]] != -1):
                    curbase = lca(v, to, base, p)
                    blossom = [False] * n
                    mark_path(v, curbase, to, base, p, blossom)
                    mark_path(to, curbase, v, base, p, blossom)
                    for i in range(n):
                        if blossom[base[i]]:
                            base[i] = curbase
                            if not used[i]:
                                used[i] = True
                                q.append(i)
                elif p[to] == -1:
                    p[to] = v
                    if match[to] == -1:
                        cur = to
                        while cur != -1:
                            pv = p[cur]
                            ppv = match[pv]
                            match[cur] = pv
                            match[pv] = cur
                            cur = ppv
                        return 1
                    to2 = match[to]
                    used[to2] = True
                    q.append(to2)
        return 0

    for i in range(n):
        if match[i] == -1:
            find_path(i)

    return [(u, match[u]) for u in range(n) if match[u] > u]


def exact_min_set_cover(n: int, max_masks: Sequence[int]) -> Tuple[int, List[int]]:
    """Exact minimum set cover of {0..n-1} by masks in max_masks."""
    full = (1 << n) - 1
    if n == 0:
        return 0, []
    max_sz = max(m.bit_count() for m in max_masks)
    if max_sz == n:
        for m in max_masks:
            if m == full:
                return 1, [m]
    if max_sz == 1:
        return n, [1 << i for i in range(n)]

    if max_sz == 2:
        edges = []
        for m in max_masks:
            if m.bit_count() == 2:
                b1 = m & -m
                u = b1.bit_length() - 1
                v = (m ^ b1).bit_length() - 1
                edges.append((u, v))
        pairs = edmonds_max_matching(n, edges)
        used = 0
        cover = []
        for u, v in pairs:
            mm = (1 << u) | (1 << v)
            cover.append(mm)
            used |= mm
        for i in range(n):
            if not ((used >> i) & 1):
                cover.append(1 << i)
        union = 0
        for m in cover:
            assert is_subset_feasible(m, max_masks)
            union |= m
        assert union == full
        return len(cover), cover

    compat = [0] * n
    for m in max_masks:
        x = m
        while x:
            b = x & -x
            i = b.bit_length() - 1
            compat[i] |= m
            x ^= b
    incompat = [(full ^ compat[i]) & ~(1 << i) for i in range(n)]
    by_bit = [[m for m in max_masks if (m >> i) & 1] for i in range(n)]

    rem = full
    greedy_sol: List[int] = []
    while rem:
        best_m = max(max_masks, key=lambda mm: ((mm & rem).bit_count(), -mm))
        greedy_sol.append(best_m)
        rem &= ~best_m

    best_k = [len(greedy_sol)]
    best_sol: List[List[int]] = [greedy_sol]

    def greedy_clique_lb(rem_mask: int) -> int:
        cands = rem_mask
        sz = 0
        while cands:
            best_v = -1
            best_deg = -1
            x = cands
            while x:
                b = x & -x
                v = b.bit_length() - 1
                deg = (incompat[v] & cands).bit_count()
                if deg > best_deg:
                    best_deg = deg
                    best_v = v
                x ^= b
            sz += 1
            cands &= incompat[best_v]
        return sz

    def dfs(covered: int, chosen: List[int]) -> None:
        if len(chosen) >= best_k[0]:
            return
        if covered == full:
            best_k[0] = len(chosen)
            best_sol[0] = list(chosen)
            return
        rem_mask = full ^ covered
        max_gain = max((m & rem_mask).bit_count() for m in max_masks)
        lb_vol = ceil_div(rem_mask.bit_count(), max_gain)
        if len(chosen) + lb_vol >= best_k[0]:
            return
        lb_clq = greedy_clique_lb(rem_mask)
        if len(chosen) + lb_clq >= best_k[0]:
            return

        best_i = -1
        best_cnt = 10**9
        x = rem_mask
        while x:
            b = x & -x
            i = b.bit_length() - 1
            cnt = len(by_bit[i])
            if cnt < best_cnt:
                best_cnt = cnt
                best_i = i
            x ^= b

        opts = sorted(by_bit[best_i], key=lambda mm: (-(mm & rem_mask).bit_count(), mm))
        for m in opts:
            chosen.append(m)
            dfs(covered | m, chosen)
            chosen.pop()

    dfs(0, [])
    union = 0
    for m in best_sol[0]:
        assert is_subset_feasible(m, max_masks)
        union |= m
    assert union == full
    return best_k[0], best_sol[0]


def exact_fractional_cover(n: int, max_masks: Sequence[int]) -> Tuple[Fraction, List[Fraction], List[Fraction]]:
    """Exact Fraction simplex (Bland's rule) for rho*(X, b) with independent strong-duality certification."""
    m_cnt = len(max_masks)
    assert m_cnt > 0 and n > 0
    cols = n + m_cnt
    tab: List[List[Fraction]] = []
    for r, mask in enumerate(max_masks):
        row = [Fraction(1 if ((mask >> j) & 1) else 0) for j in range(n)]
        row += [Fraction(1 if c == r else 0) for c in range(m_cnt)]
        row.append(Fraction(1))
        tab.append(row)
    obj = [Fraction(-1) for _ in range(n)] + [Fraction(0) for _ in range(m_cnt)] + [Fraction(0)]
    tab.append(obj)
    basis = [n + r for r in range(m_cnt)]

    while True:
        enter = -1
        for j in range(cols):
            if tab[m_cnt][j] < 0:
                enter = j
                break
        if enter == -1:
            break
        leave = -1
        best_ratio: Optional[Fraction] = None
        for r in range(m_cnt):
            a = tab[r][enter]
            if a > 0:
                ratio = tab[r][cols] / a
                if best_ratio is None or ratio < best_ratio or (
                    ratio == best_ratio and basis[r] < basis[leave]
                ):
                    best_ratio = ratio
                    leave = r
        assert leave != -1, "Unbounded LP"
        piv = tab[leave][enter]
        tab[leave] = [v / piv for v in tab[leave]]
        for r in range(m_cnt + 1):
            if r != leave:
                f = tab[r][enter]
                if f != 0:
                    tab[r] = [tab[r][c] - f * tab[leave][c] for c in range(cols + 1)]
        basis[leave] = enter

    nu = [Fraction(0) for _ in range(n)]
    for r in range(m_cnt):
        if basis[r] < n:
            nu[basis[r]] = tab[r][cols]
    y = [tab[m_cnt][n + r] for r in range(m_cnt)]
    opt = tab[m_cnt][cols]

    assert all(v >= 0 for v in nu)
    assert all(v >= 0 for v in y)
    for mask in max_masks:
        assert sum(nu[i] for i in range(n) if (mask >> i) & 1) <= 1
    for i in range(n):
        assert sum(y[r] for r, mask in enumerate(max_masks) if (mask >> i) & 1) >= 1
    assert sum(nu) == opt and sum(y) == opt
    return opt, nu, y


def verify_integer_packing(
    n: int, max_masks: Sequence[int], weights: Sequence[int], L: int
) -> Tuple[bool, int]:
    """Check whether integer packing (weights, L) is valid over all max_masks."""
    assert len(weights) == n and L > 0 and all(w >= 0 for w in weights)
    worst = max(sum(weights[i] for i in range(n) if (m >> i) & 1) for m in max_masks)
    return (worst <= L), worst


def local_product_maximal_masks(
    n1: int, max_m1: Sequence[int], n2: int, max_m2: Sequence[int]
) -> List[int]:
    rects = []
    for a in max_m1:
        xs = [i for i in range(n1) if (a >> i) & 1]
        for b in max_m2:
            ys = [j for j in range(n2) if (b >> j) & 1]
            m = 0
            for i in xs:
                for j in ys:
                    m |= 1 << (i * n2 + j)
            rects.append(m)
    return prune_to_maximal(rects)


def simultaneous_b1_maximal_masks(
    n: int,
    Q_list: Sequence[Sequence[object]],
    probes: Sequence[Sequence[int]],
) -> List[int]:
    q_joint = [tuple(q[x] for q in Q_list) for x in range(n)]
    return maximal_feasible_masks(n, [q_joint], probes, budget=1, adaptive=True)


# ---------------------------------------------------------------------------
# 5. Certified Noise-Floor Binary Probes & Exact Arbitrary-Depth Schedulers
# ---------------------------------------------------------------------------


def build_certified_probe_pool(
    models: Sequence[Dict[str, Any]],
    base: Dict[str, Any],
    epochs: Sequence[Dict[str, Any]],
    sigma_by_channel: Optional[Dict[str, float]] = None,
    k_sigma: float = 3.0,
) -> Dict[str, Any]:
    """
    Evaluate exact continuous forward observables mu[e][m] for every epoch e and model m.
    Extract all certified k_sigma-clean binary threshold probes: a threshold tau between
    adjacent sorted values (mu_a, mu_b) is valid iff (mu_b - mu_a) >= k_sigma * sigma_e,
    guaranteeing EVERY model has >= (k_sigma/2)*sigma_e margin from tau and opposite
    bits are separated by >= k_sigma * sigma_e (zero ambiguous deadband models!).
    """
    n = len(models)
    raw_table: List[Dict[str, Any]] = []
    probes_meta: List[Dict[str, Any]] = []
    seen_bits: Dict[Tuple[Tuple[int, ...], int], Dict[str, Any]] = {}

    for e_idx, ep in enumerate(epochs):
        ch = ep["channel"]
        sigma_nom = float(ep["sigma_nom"])
        sigma = sigma_nom
        if sigma_by_channel:
            if ch in ("RV_total", "RV_sb2_split", "RV_sb3_split") and "RV" in sigma_by_channel:
                sigma = float(sigma_by_channel["RV"])
            elif ch == "ETV_comb" and "ETV" in sigma_by_channel:
                sigma = float(sigma_by_channel["ETV"])
            elif ch in ("AST_da", "AST_dd") and "AST" in sigma_by_channel:
                sigma = float(sigma_by_channel["AST"])
            elif ch in ("TESS_depth_drift", "TESS_depth_drift_abs") and "TESS_drift" in sigma_by_channel:
                sigma = float(sigma_by_channel["TESS_drift"])
            elif ch == "TESS_sec_depth" and "TESS_depth" in sigma_by_channel:
                sigma = float(sigma_by_channel["TESS_depth"])
            elif ch == "TESS_sec_phase" and "TESS_phase" in sigma_by_channel:
                sigma = float(sigma_by_channel["TESS_phase"])
            elif ch == "VLTI_inner_pa_proj" and "VLTI" in sigma_by_channel:
                sigma = float(sigma_by_channel["VLTI"])

        mus = [r9(forward_observables_for_model(m, base, ep)) for m in models]
        raw_table.append(
            {
                "epoch_idx": e_idx,
                "epoch_id": ep["id"],
                "instrument": ep["instrument"],
                "channel": ch,
                "cost": int(ep["cost"]),
                "t_bjd": ep["t_bjd"],
                "phase_in": ep["phase_in"],
                "phase_out": ep["phase_out"],
                "season": ep["season"],
                "sigma": r6(sigma),
                "unit": ep["unit"],
                "mu_by_model": mus,
            }
        )

        # Select ONE canonical certified k_sigma-clean binary threshold per candidate observation
        # so that 1 observation == 1 binary probe across PA-MSR, Greedy-MI, D-Opt FIM, Uniform, and Random.
        # Lock canonical design threshold at sigma_nom before sweeping (preserving strict SNR monotonicity as sigma
        # improves below sigma_nom); fall back to sigma if no gap was certified at sigma_nom.
        s_vals = sorted(set(mus))

        def pick_canonical_gap(sig_ref: float, sig_eval: float) -> Optional[Dict[str, Any]]:
            bc: Optional[Dict[str, Any]] = None
            bk: Tuple[int, float, int] = (-1, -1.0, 0)
            for gap_idx, (a, b) in enumerate(zip(s_vals[:-1], s_vals[1:])):
                gap = b - a
                if gap + 1e-12 >= k_sigma * sig_ref and gap + 1e-12 >= k_sigma * sig_eval:
                    tau = r9(0.5 * (a + b))
                    bits = tuple(1 if mu >= tau else 0 for mu in mus)
                    c1 = sum(bits)
                    c0 = n - c1
                    bal = min(c0, c1)
                    gsig = r6(gap / max(1e-12, sig_eval))
                    key = (bal, gsig, -gap_idx)
                    if key > bk:
                        bk = key
                        bc = {
                            "probe_id": f"{ep['id']}",
                            "epoch_idx": e_idx,
                            "epoch_id": ep["id"],
                            "instrument": ep["instrument"],
                            "channel": ch,
                            "cost": int(ep["cost"]),
                            "t_bjd": ep["t_bjd"],
                            "phase_in": ep["phase_in"],
                            "phase_out": ep["phase_out"],
                            "season": ep["season"],
                            "sigma": r6(sig_eval),
                            "unit": ep["unit"],
                            "threshold": tau,
                            "gap_sigma": gsig,
                            "mus": mus,
                            "bits": list(bits),
                        }
            return bc

        best_cand = pick_canonical_gap(sigma_nom, sigma)
        if best_cand is None:
            best_cand = pick_canonical_gap(sigma, sigma)
        if best_cand is not None:
            probes_meta.append(best_cand)

    probes_meta.sort(key=lambda d: (d["epoch_idx"], d["probe_id"]))
    probes_bits = [p["bits"] for p in probes_meta]
    labels = list(range(n))
    chi_pair = pairwise_graph_chi(n, [labels], probes_bits)
    coll_pair = find_colliding_witness_pair(n, [labels], probes_bits)
    return {
        "n_models": n,
        "model_ids": [m["id"] for m in models],
        "raw_table": raw_table,
        "probes_meta": probes_meta,
        "probes_bits": probes_bits,
        "chi_G_pair": chi_pair,
        "resolvable": (chi_pair == 1),
        "colliding_witness_pair": (
            [models[coll_pair[0]]["id"], models[coll_pair[1]]["id"]] if coll_pair else None
        ),
    }


def verify_decision_tree_soundness(
    tree: Dict[str, Any],
    n: int,
    target_labels: Sequence[object],
    probes_bits: Sequence[Sequence[int]],
    probe_costs: Sequence[int],
    max_depth_allowed: Optional[int] = None,
) -> Tuple[bool, Dict[str, Any]]:
    """
    Independent verifier checking that a decision tree:
      1. Routes every state x in {0..n-1} to a leaf whose label == target_labels[x],
      2. Respects max_depth_allowed if provided,
      3. Computes exact worst-case depth, expected depth, worst-case cost, expected cost.
    """
    depths: List[int] = []
    costs: List[int] = []
    for x in range(n):
        node = tree
        d = 0
        c = 0
        visited = 0
        while node.get("type") == "split":
            p_idx = int(node["probe_index"])
            if p_idx < 0 or p_idx >= len(probes_bits):
                return False, {"error": f"invalid probe_index {p_idx}"}
            bit = probes_bits[p_idx][x]
            d += 1
            c += int(probe_costs[p_idx])
            visited += 1
            if visited > 64:
                return False, {"error": "cycle in tree"}
            node = node["branch_1"] if bit == 1 else node["branch_0"]
        if node.get("type") != "leaf":
            return False, {"error": "malformed leaf"}
        if node.get("label") != target_labels[x]:
            return False, {
                "error": f"misclassified state {x}: tree={node.get('label')} != true={target_labels[x]}"
            }
        depths.append(d)
        costs.append(c)
    w_depth = max(depths)
    w_cost = max(costs)
    if max_depth_allowed is not None and w_depth > max_depth_allowed:
        return False, {"error": f"depth {w_depth} exceeds allowed {max_depth_allowed}"}
    return True, {
        "worst_depth": w_depth,
        "expected_depth": r6(sum(depths) / n),
        "worst_cost": w_cost,
        "expected_cost": r6(sum(costs) / n),
    }


def solve_exact_adaptive_scheduler(
    n: int,
    model_ids: Sequence[str],
    target_labels: Sequence[object],
    probes_meta: Sequence[Dict[str, Any]],
    objective: str = "epochs",
) -> Dict[str, Any]:
    """
    Exact memoized bitmask DP over subsets S <= {0..n-1} finding the optimal adaptive
    decision tree minimizing:
      - objective='epochs': (worst_case_epochs, worst_case_cost, sum_depths, sum_costs)
      - objective='cost':   (worst_case_cost, worst_case_epochs, sum_costs, sum_depths)
    """
    probes_bits = [p["bits"] for p in probes_meta]
    probe_costs = [int(p["cost"]) for p in probes_meta]
    p_m0 = [sum((1 << x) for x in range(n) if bits[x] == 0) for bits in probes_bits]
    p_m1 = [sum((1 << x) for x in range(n) if bits[x] == 1) for bits in probes_bits]

    INF = (10**9, 10**9, 10**9, 10**9)
    memo: Dict[int, Tuple[Tuple[int, int, int, int], Optional[int]]] = {}

    def is_mono(mask: int) -> bool:
        lbl = None
        x = mask
        while x:
            b = x & -x
            i = b.bit_length() - 1
            if lbl is None:
                lbl = target_labels[i]
            elif target_labels[i] != lbl:
                return False
            x ^= b
        return True

    def dp(mask: int) -> Tuple[Tuple[int, int, int, int], Optional[int]]:
        if mask in memo:
            return memo[mask]
        if is_mono(mask):
            memo[mask] = ((0, 0, 0, 0), None)
            return memo[mask]
        best_val = INF
        best_p: Optional[int] = None
        sz = mask.bit_count()
        for pi in range(len(probes_meta)):
            s0 = mask & p_m0[pi]
            s1 = mask & p_m1[pi]
            if s0 == 0 or s1 == 0:
                continue
            v0, _ = dp(s0)
            v1, _ = dp(s1)
            if v0 == INF or v1 == INF:
                continue
            c = probe_costs[pi]
            if objective == "epochs":
                # Tuple: (worst_epochs, worst_cost, sum_depths, sum_costs)
                cand = (
                    1 + max(v0[0], v1[0]),
                    c + max(v0[1], v1[1]),
                    sz + v0[2] + v1[2],
                    c * sz + v0[3] + v1[3],
                )
            else:
                # Tuple: (worst_cost, worst_epochs, sum_costs, sum_depths)
                cand = (
                    c + max(v0[0], v1[0]),
                    1 + max(v0[1], v1[1]),
                    c * sz + v0[2] + v1[2],
                    sz + v0[3] + v1[3],
                )
            if cand < best_val:
                best_val = cand
                best_p = pi
        memo[mask] = (best_val, best_p)
        return memo[mask]

    full = (1 << n) - 1
    opt_val, _ = dp(full)
    if opt_val == INF:
        return {"resolvable": False}

    def build_tree(mask: int) -> Dict[str, Any]:
        _, pi = memo[mask]
        if pi is None:
            # Monochromatic leaf
            xs = [i for i in range(n) if (mask >> i) & 1]
            return {
                "type": "leaf",
                "label": target_labels[xs[0]],
                "models": [model_ids[i] for i in xs],
            }
        pm = probes_meta[pi]
        return {
            "type": "split",
            "probe_index": pi,
            "probe_id": pm["probe_id"],
            "epoch_id": pm["epoch_id"],
            "instrument": pm["instrument"],
            "cost": int(pm["cost"]),
            "t_bjd": pm["t_bjd"],
            "phase_in": pm["phase_in"],
            "phase_out": pm["phase_out"],
            "threshold": pm["threshold"],
            "unit": pm["unit"],
            "branch_0": build_tree(mask & p_m0[pi]),
            "branch_1": build_tree(mask & p_m1[pi]),
        }

    tree = build_tree(full)
    ok, stats = verify_decision_tree_soundness(tree, n, target_labels, probes_bits, probe_costs)
    assert ok, f"Adaptive tree failed independent soundness check: {stats}"
    return {
        "resolvable": True,
        "objective": objective,
        "worst_epochs": stats["worst_depth"],
        "expected_epochs": stats["expected_depth"],
        "worst_cost": stats["worst_cost"],
        "expected_cost": stats["expected_cost"],
        "tree": tree,
    }


def solve_exact_nonadaptive_scheduler(
    n: int,
    target_labels: Sequence[object],
    probes_meta: Sequence[Dict[str, Any]],
) -> Dict[str, Any]:
    """
    Exact non-adaptive (fixed) schedule solver finding:
      1. Minimum cardinality subset of probes (b*_fixed) separating all distinct target labels
         (tie-broken by minimum weighted cost), AND
      2. Minimum weighted-cost subset of probes (cost*_fixed) separating all distinct target labels
         (tie-broken by minimum cardinality).
    Uses exact branch-and-bound over all required-to-separate pairs (i, j) with target_labels[i] != target_labels[j].
    """
    pairs = [
        (i, j)
        for i in range(n)
        for j in range(i + 1, n)
        if target_labels[i] != target_labels[j]
    ]
    if not pairs:
        return {
            "resolvable": True,
            "min_epochs": 0,
            "min_epochs_cost": 0,
            "min_epochs_probes": [],
            "min_cost": 0,
            "min_cost_epochs": 0,
            "min_cost_probes": [],
        }

    n_pairs = len(pairs)
    full_pairs = (1 << n_pairs) - 1
    p_cov: List[int] = []
    for pm in probes_meta:
        bits = pm["bits"]
        cov = 0
        for pi, (i, j) in enumerate(pairs):
            if bits[i] != bits[j]:
                cov |= 1 << pi
        p_cov.append(cov)

    # Check global resolvability
    union_all = 0
    for c in p_cov:
        union_all |= c
    if union_all != full_pairs:
        return {"resolvable": False}

    # Deduplicate probes keeping lowest cost per distinct pair-coverage mask
    best_by_cov: Dict[int, int] = {}
    for idx, cov in enumerate(p_cov):
        if cov == 0:
            continue
        if cov not in best_by_cov or probes_meta[idx]["cost"] < probes_meta[best_by_cov[cov]]["cost"]:
            best_by_cov[cov] = idx
    active = sorted(best_by_cov.values(), key=lambda i: (-p_cov[i].bit_count(), probes_meta[i]["cost"], i))
    # Prune strictly dominated probes (cov_a subset cov_b and cost_a >= cost_b)
    pruned: List[int] = []
    for idx in active:
        ca, cost_a = p_cov[idx], probes_meta[idx]["cost"]
        if any(
            idx != jdx and (ca & p_cov[jdx]) == ca and probes_meta[jdx]["cost"] <= cost_a
            for jdx in pruned
        ):
            continue
        pruned.append(idx)

    # Helper branch-and-bound for exact minimum cover of pairs
    def solve_bnb(minimize_cost: bool) -> Tuple[int, int, List[int]]:
        # Greedy initial upper bound
        rem = full_pairs
        g_idxs: List[int] = []
        while rem:
            if minimize_cost:
                pick = max(
                    pruned,
                    key=lambda idx: ((p_cov[idx] & rem).bit_count() / probes_meta[idx]["cost"], -idx),
                )
            else:
                pick = max(
                    pruned,
                    key=lambda idx: ((p_cov[idx] & rem).bit_count(), -probes_meta[idx]["cost"], -idx),
                )
            g_idxs.append(pick)
            rem &= ~p_cov[pick]
        g_cost = sum(probes_meta[i]["cost"] for i in g_idxs)
        best = [(g_cost, len(g_idxs)) if minimize_cost else (len(g_idxs), g_cost), list(g_idxs)]

        by_pair = [[idx for idx in pruned if (p_cov[idx] >> pi) & 1] for pi in range(n_pairs)]
        min_probe_cost = min(probes_meta[i]["cost"] for i in pruned)

        def dfs(cov: int, chosen: List[int], cur_cost: int) -> None:
            cur_key = (cur_cost, len(chosen)) if minimize_cost else (len(chosen), cur_cost)
            if cur_key >= best[0]:
                return
            if cov == full_pairs:
                best[0] = cur_key
                best[1] = list(chosen)
                return
            rem_m = full_pairs ^ cov
            max_g = max((p_cov[i] & rem_m).bit_count() for i in pruned)
            lb_cnt = ceil_div(rem_m.bit_count(), max_g)
            if not minimize_cost:
                if (len(chosen) + lb_cnt, cur_cost + lb_cnt * min_probe_cost) >= best[0]:
                    return
            else:
                # Fractional lower bound on remaining cost
                max_ratio = max((p_cov[i] & rem_m).bit_count() / probes_meta[i]["cost"] for i in pruned)
                lb_cost = math.ceil(rem_m.bit_count() / max_ratio - 1e-12)
                if (cur_cost + lb_cost, len(chosen) + lb_cnt) >= best[0]:
                    return
            # MRV pair
            best_pi = -1
            best_len = 10**9
            x = rem_m
            while x:
                b = x & -x
                pi = b.bit_length() - 1
                if len(by_pair[pi]) < best_len:
                    best_len = len(by_pair[pi])
                    best_pi = pi
                x ^= b
            opts = sorted(
                by_pair[best_pi],
                key=lambda idx: (
                    -(p_cov[idx] & rem_m).bit_count() / (probes_meta[idx]["cost"] if minimize_cost else 1),
                    probes_meta[idx]["cost"],
                    idx,
                ),
            )
            for idx in opts:
                chosen.append(idx)
                dfs(cov | p_cov[idx], chosen, cur_cost + probes_meta[idx]["cost"])
                chosen.pop()

        dfs(0, [], 0)
        sol = best[1]
        # Independent verification
        u = 0
        for idx in sol:
            u |= p_cov[idx]
        assert u == full_pairs
        return len(sol), sum(probes_meta[i]["cost"] for i in sol), sol

    e_cnt, e_cost, e_sol = solve_bnb(minimize_cost=False)
    c_cnt, c_cost, c_sol = solve_bnb(minimize_cost=True)
    return {
        "resolvable": True,
        "min_epochs": e_cnt,
        "min_epochs_cost": e_cost,
        "min_epochs_probes": [probes_meta[i]["probe_id"] for i in e_sol],
        "min_epochs_schedule": [
            {
                "probe_id": probes_meta[i]["probe_id"],
                "epoch_id": probes_meta[i]["epoch_id"],
                "instrument": probes_meta[i]["instrument"],
                "cost": probes_meta[i]["cost"],
                "t_bjd": probes_meta[i]["t_bjd"],
                "phase_in": probes_meta[i]["phase_in"],
                "phase_out": probes_meta[i]["phase_out"],
            }
            for i in e_sol
        ],
        "min_cost": c_cost,
        "min_cost_epochs": c_cnt,
        "min_cost_probes": [probes_meta[i]["probe_id"] for i in c_sol],
    }


# ---------------------------------------------------------------------------
# 6. Head-to-Head Strongest Astronomical OED Baselines (Matched Pools & Noise)
# ---------------------------------------------------------------------------


def binary_entropy(p: float) -> float:
    if p <= 1e-15 or p >= 1.0 - 1e-15:
        return 0.0
    return -(p * math.log2(p) + (1.0 - p) * math.log2(1.0 - p))


def gaussian_threshold_prob(mu: float, tau: float, sigma: float) -> float:
    """Exact Gaussian-threshold binary likelihood P(y=1 | mu, tau, sigma) = Phi((mu - tau)/sigma)."""
    z = (tau - mu) / (math.sqrt(2.0) * max(1e-12, sigma))
    return 0.5 * math.erfc(z)


def run_greedy_bayesian_mi(
    n: int,
    model_ids: Sequence[str],
    target_labels: Sequence[object],
    probes_meta: Sequence[Dict[str, Any]],
) -> Dict[str, Any]:
    """
    Baseline 1: Greedy Bayesian Mutual-Information / Shannon Entropy Gain (Adaptive & Non-Adaptive)
    under exact Gaussian-threshold binary likelihoods P(y=1 | model).
    Evaluates worst-case epochs, expected epochs, and weighted cost on the matched probe pool.
    """
    probes_bits = [p["bits"] for p in probes_meta]
    probe_costs = [int(p["cost"]) for p in probes_meta]

    # Precompute exact P(y_p = 1 | m) for each probe and model
    p1_mat = [
        [r9(gaussian_threshold_prob(pm["mus"][m], pm["threshold"], pm["sigma"])) for m in range(n)]
        for pm in probes_meta
    ]

    # --- Adaptive Greedy-MI tree ---
    def build_mi_tree(active: List[int], used: set) -> Dict[str, Any]:
        lbls = {target_labels[m] for m in active}
        if len(lbls) <= 1:
            return {"type": "leaf", "label": target_labels[active[0]], "models": [model_ids[m] for m in active]}
        best_pi = -1
        best_mi = -1.0
        for pi in range(len(probes_meta)):
            if pi in used:
                continue
            # Ensure probe actually splits active set cleanly
            s0 = [m for m in active if probes_bits[pi][m] == 0]
            s1 = [m for m in active if probes_bits[pi][m] == 1]
            if not s0 or not s1:
                continue
            # Exact mutual information I(Model; y_pi | active) under uniform prior on active
            p_y1 = sum(p1_mat[pi][m] for m in active) / len(active)
            h_y = binary_entropy(p_y1)
            h_y_given_m = sum(binary_entropy(p1_mat[pi][m]) for m in active) / len(active)
            mi = r9(h_y - h_y_given_m)
            if mi > best_mi + 1e-12:
                best_mi = mi
                best_pi = pi
        assert best_pi != -1, "Greedy-MI stuck on resolvable instance"
        s0 = [m for m in active if probes_bits[best_pi][m] == 0]
        s1 = [m for m in active if probes_bits[best_pi][m] == 1]
        used_next = used | {best_pi}
        pm = probes_meta[best_pi]
        return {
            "type": "split",
            "probe_index": best_pi,
            "probe_id": pm["probe_id"],
            "instrument": pm["instrument"],
            "cost": int(pm["cost"]),
            "mi_bits": r6(best_mi),
            "branch_0": build_mi_tree(s0, used_next),
            "branch_1": build_mi_tree(s1, used_next),
        }

    adp_tree = build_mi_tree(list(range(n)), set())
    ok, adp_stats = verify_decision_tree_soundness(adp_tree, n, target_labels, probes_bits, probe_costs)
    assert ok

    # --- Non-Adaptive Greedy-MI subset ---
    # At each step pick unused probe maximizing conditional MI I(Model; y_p | y_selected)
    # approximated via exact partition-conditioned Gaussian MI over current equivalence buckets
    chosen: List[int] = []
    used_na = set()
    while True:
        # Check if all distinct target labels are separated by chosen probes
        buckets: Dict[Tuple[int, ...], List[int]] = {}
        for m in range(n):
            sig = tuple(probes_bits[pi][m] for pi in chosen)
            buckets.setdefault(sig, []).append(m)
        unresolved = [grp for grp in buckets.values() if len({target_labels[m] for m in grp}) > 1]
        if not unresolved:
            break
        best_pi = -1
        best_gain = -1.0
        for pi in range(len(probes_meta)):
            if pi in used_na:
                continue
            # Expected conditional MI summed across unresolved buckets
            gain = 0.0
            splits_any = False
            for grp in unresolved:
                s0 = [m for m in grp if probes_bits[pi][m] == 0]
                s1 = [m for m in grp if probes_bits[pi][m] == 1]
                if s0 and s1:
                    splits_any = True
                p_y1 = sum(p1_mat[pi][m] for m in grp) / len(grp)
                h_y = binary_entropy(p_y1)
                h_ym = sum(binary_entropy(p1_mat[pi][m]) for m in grp) / len(grp)
                gain += (len(grp) / n) * (h_y - h_ym)
            gain = r9(gain)
            if splits_any and gain > best_gain + 1e-12:
                best_gain = gain
                best_pi = pi
        assert best_pi != -1
        chosen.append(best_pi)
        used_na.add(best_pi)

    na_cost = sum(probe_costs[pi] for pi in chosen)
    return {
        "adaptive": {
            "worst_epochs": adp_stats["worst_depth"],
            "expected_epochs": adp_stats["expected_depth"],
            "worst_cost": adp_stats["worst_cost"],
            "expected_cost": adp_stats["expected_cost"],
            "root_probe": adp_tree.get("probe_id"),
        },
        "non_adaptive": {
            "epochs": len(chosen),
            "cost": na_cost,
            "probes": [probes_meta[pi]["probe_id"] for pi in chosen],
        },
    }


def log_det_spd(mat: List[List[float]]) -> float:
    """Exact pure-stdlib Cholesky log-determinant for a symmetric positive-definite matrix."""
    d = len(mat)
    L = [[0.0] * d for _ in range(d)]
    logdet = 0.0
    for i in range(d):
        for j in range(i + 1):
            s = sum(L[i][k] * L[j][k] for k in range(j))
            if i == j:
                val = mat[i][i] - s
                if val <= 1e-18:
                    return -1e9
                L[i][j] = math.sqrt(val)
                logdet += 2.0 * math.log(L[i][j])
            else:
                L[i][j] = (mat[i][j] - s) / L[j][j]
    return logdet


def run_d_optimal_fim(
    models: Sequence[Dict[str, Any]],
    base: Dict[str, Any],
    epochs: Sequence[Dict[str, Any]],
    probes_meta: Sequence[Dict[str, Any]],
    sigma_by_channel: Optional[Dict[str, float]] = None,
) -> Dict[str, Any]:
    """
    Baseline 2: Bayesian / Hypothesis-Averaged D-Optimal Fisher-Information Matrix (FIM) Scheduling
    (Chaloner & Verdinelli 1995 Bayesian E-D-optimality across ALL competing models m in models).
    For every competing model m and every candidate observation k, computes the exact smooth
    finite-difference Jacobian row J_{m,k} over physical parameters:
      theta = (P_in, q_out, cos_i_mut, l3_frac, K_in_via_q_in, e_in)
    normalized to the competing-hypothesis prior scale and divided by sigma_k.
    Primary utility: Bayesian E-D-optimality (1/|M|) * sum_m log det(F_m + J_{m,k}^T J_{m,k}).
    Secondary reference: Mean-FIM D-optimality log det((1/|M|) * sum_m (F_m + J_{m,k}^T J_{m,k})).
    Fail-closed self-check verifies min_probe_fim_trace > 0 (ZERO zero-Jacobian candidate probes!).
    """
    n_models = len(models)
    n_epochs = len(epochs)
    assert n_models >= 1 and n_epochs >= 1

    # Compute physical prior scales across all competing models so Fisher matrices are dimensionless
    p_in_vals = [float(m["P_in"]) for m in models]
    q_out_vals = [float(m["q_out"]) for m in models]
    cos_im_vals = [math.cos(math.radians(float(m["i_mut_deg"]))) for m in models]
    l3_vals = [float(m["l3_frac"]) for m in models]
    q_in_vals = [float(m["q_in"]) for m in models]
    e_in_vals = [float(m["e_in"]) for m in models]

    mean_p_in = sum(p_in_vals) / n_models
    prior_scales = [
        max(0.05 * mean_p_in, max(p_in_vals) - min(p_in_vals)),  # P_in [days]
        max(0.15, max(q_out_vals) - min(q_out_vals)),            # q_out
        max(0.50, max(cos_im_vals) - min(cos_im_vals)),          # cos(i_mut)
        max(0.10, max(l3_vals) - min(l3_vals)),                  # l3_frac
        max(0.15, max(q_in_vals) - min(q_in_vals)),              # q_in (parametrizing K_in)
        max(0.05, max(e_in_vals) - min(e_in_vals)),              # e_in
    ]
    param_names = ["P_in", "q_out", "cos_i_mut", "l3_frac", "q_in_K_in", "e_in"]
    d = len(param_names)

    def perturb_param(m_base: Dict[str, Any], p_idx: int) -> Tuple[Dict[str, Any], Dict[str, Any], float]:
        m_plus = dict(m_base)
        m_minus = dict(m_base)
        if "tess_sec_depth_mmag" in m_base and "l3_frac_ref" not in m_base:
            m_plus["l3_frac_ref"] = float(m_base["l3_frac"])
            m_minus["l3_frac_ref"] = float(m_base["l3_frac"])
        if p_idx == 0:
            step = 1e-3 * float(m_base["P_in"])
            vp = float(m_base["P_in"]) + step
            vm = max(0.1, float(m_base["P_in"]) - step)
            m_plus["P_in"], m_minus["P_in"] = vp, vm
            return m_plus, m_minus, vp - vm
        if p_idx == 1:
            step = 0.01
            vp = float(m_base["q_out"]) + step
            vm = max(0.02, float(m_base["q_out"]) - step)
            m_plus["q_out"], m_minus["q_out"] = vp, vm
            return m_plus, m_minus, vp - vm
        if p_idx == 2:
            step = 0.02
            c0 = math.cos(math.radians(float(m_base["i_mut_deg"])))
            cp = min(1.0, c0 + step)
            cm = max(-1.0, c0 - step)
            m_plus["i_mut_deg"] = math.degrees(math.acos(cp))
            m_minus["i_mut_deg"] = math.degrees(math.acos(cm))
            return m_plus, m_minus, cp - cm
        if p_idx == 3:
            step = 0.01
            vp = min(0.95, float(m_base["l3_frac"]) + step)
            vm = max(0.0, float(m_base["l3_frac"]) - step)
            m_plus["l3_frac"], m_minus["l3_frac"] = vp, vm
            return m_plus, m_minus, vp - vm
        if p_idx == 4:
            step = 0.01
            vp = float(m_base["q_in"]) + step
            vm = max(0.0, float(m_base["q_in"]) - step)
            m_plus["q_in"], m_minus["q_in"] = vp, vm
            return m_plus, m_minus, vp - vm
        step = 0.005
        vp = min(0.90, float(m_base["e_in"]) + step)
        vm = max(0.0, float(m_base["e_in"]) - step)
        m_plus["e_in"], m_minus["e_in"] = vp, vm
        return m_plus, m_minus, vp - vm

    # Compute J[m][e] for EVERY model m and EVERY candidate observation e
    jacs_by_model: List[List[List[float]]] = []
    probe_fim_traces: List[float] = [0.0] * n_epochs
    for m in models:
        m_jacs: List[List[float]] = []
        for ei, ep in enumerate(epochs):
            ch = ep["channel"]
            sigma = float(ep["sigma_nom"])
            if sigma_by_channel:
                if ch in ("RV_total", "RV_sb2_split", "RV_sb3_split") and "RV" in sigma_by_channel:
                    sigma = float(sigma_by_channel["RV"])
                elif ch == "ETV_comb" and "ETV" in sigma_by_channel:
                    sigma = float(sigma_by_channel["ETV"])
                elif ch in ("AST_da", "AST_dd") and "AST" in sigma_by_channel:
                    sigma = float(sigma_by_channel["AST"])
                elif ch in ("TESS_depth_drift", "TESS_depth_drift_abs") and "TESS_drift" in sigma_by_channel:
                    sigma = float(sigma_by_channel["TESS_drift"])
                elif ch == "TESS_sec_depth" and "TESS_depth" in sigma_by_channel:
                    sigma = float(sigma_by_channel["TESS_depth"])
                elif ch == "TESS_sec_phase" and "TESS_phase" in sigma_by_channel:
                    sigma = float(sigma_by_channel["TESS_phase"])
                elif ch == "VLTI_inner_pa_proj" and "VLTI" in sigma_by_channel:
                    sigma = float(sigma_by_channel["VLTI"])
            row_j: List[float] = []
            for p_idx in range(d):
                m_plus, m_minus, h = perturb_param(m, p_idx)
                yp = forward_observables_for_model(m_plus, base, ep)
                ym = forward_observables_for_model(m_minus, base, ep)
                deriv = ((yp - ym) / max(1e-12, h)) * prior_scales[p_idx] / max(1e-9, sigma)
                row_j.append(r9(deriv))
            m_jacs.append(row_j)
            probe_fim_traces[ei] += sum(v * v for v in row_j) / n_models
        jacs_by_model.append(m_jacs)

    probe_fim_traces = [r6(tr) for tr in probe_fim_traces]
    min_probe_fim_trace = min(probe_fim_traces)
    assert min_probe_fim_trace > 0.0, (
        f"Zero-Jacobian candidate probe detected in Bayesian D-Optimal FIM! traces={list(zip([e['id'] for e in epochs], probe_fim_traces))}"
    )

    eps = 1e-4

    # Primary: Chaloner & Verdinelli (1995) Bayesian E-D-optimality:
    #   U(k) = (1/|M|) * sum_{m in M} log det(F_m + J_{m,k}^T J_{m,k})
    F_models = [
        [[eps if i == j else 0.0 for j in range(d)] for i in range(d)]
        for _ in range(n_models)
    ]
    selected_ed: List[int] = []
    remaining_ed = list(range(n_epochs))
    ed_trace: List[float] = []
    while remaining_ed:
        best_e = -1
        best_u = -1e18
        for ei in remaining_ed:
            u_sum = 0.0
            for mi in range(n_models):
                jv = jacs_by_model[mi][ei]
                Fm = F_models[mi]
                F_cand = [[Fm[i][j] + jv[i] * jv[j] for j in range(d)] for i in range(d)]
                u_sum += log_det_spd(F_cand)
            u_avg = r9(u_sum / n_models)
            if u_avg > best_u + 1e-12:
                best_u = u_avg
                best_e = ei
        selected_ed.append(best_e)
        remaining_ed.remove(best_e)
        for mi in range(n_models):
            jv = jacs_by_model[mi][best_e]
            Fm = F_models[mi]
            F_models[mi] = [[Fm[i][j] + jv[i] * jv[j] for j in range(d)] for i in range(d)]
        ed_trace.append(r6(best_u))

    # Secondary reference: Mean-FIM D-optimality:
    #   U_mean(k) = log det((1/|M|) * sum_{m in M} (F_m + J_{m,k}^T J_{m,k}))
    F_mean = [[eps if i == j else 0.0 for j in range(d)] for i in range(d)]
    selected_mean: List[int] = []
    remaining_mean = list(range(n_epochs))
    mean_trace: List[float] = []
    while remaining_mean:
        best_e = -1
        best_ld = -1e18
        for ei in remaining_mean:
            F_cand = [row[:] for row in F_mean]
            for mi in range(n_models):
                jv = jacs_by_model[mi][ei]
                inv_m = 1.0 / n_models
                for i in range(d):
                    for j in range(d):
                        F_cand[i][j] += inv_m * jv[i] * jv[j]
            ld = r9(log_det_spd(F_cand))
            if ld > best_ld + 1e-12:
                best_ld = ld
                best_e = ei
        selected_mean.append(best_e)
        remaining_mean.remove(best_e)
        for mi in range(n_models):
            jv = jacs_by_model[mi][best_e]
            inv_m = 1.0 / n_models
            for i in range(d):
                for j in range(d):
                    F_mean[i][j] += inv_m * jv[i] * jv[j]
        mean_trace.append(r6(best_ld))

    def eval_selection(sel: Sequence[int]) -> Tuple[Optional[int], Optional[int]]:
        probes_by_epoch: Dict[int, List[Dict[str, Any]]] = {}
        for pm in probes_meta:
            probes_by_epoch.setdefault(pm["epoch_idx"], []).append(pm)
        cum_probes: List[List[int]] = []
        cum_cost = 0
        for step_k, ei in enumerate(sel, start=1):
            cum_cost += int(epochs[ei]["cost"])
            for pm in probes_by_epoch.get(ei, []):
                cum_probes.append(pm["bits"])
            sigs = {tuple(p[m] for p in cum_probes) for m in range(n_models)}
            if len(sigs) == n_models:
                return step_k, cum_cost
        return None, None

    ed_epochs_needed, ed_cost_needed = eval_selection(selected_ed)
    mean_epochs_needed, mean_cost_needed = eval_selection(selected_mean)

    return {
        "method": "Bayesian_E_D_Optimal_FIM_Chaloner_Verdinelli_1995",
        "parameters": param_names,
        "min_probe_fim_trace": min_probe_fim_trace,
        "probe_fim_traces": {epochs[ei]["id"]: probe_fim_traces[ei] for ei in range(n_epochs)},
        "selected_epoch_order": [epochs[ei]["id"] for ei in selected_ed],
        "epochs_to_full_resolution": ed_epochs_needed,
        "cost_to_full_resolution": ed_cost_needed,
        "resolved_all": ed_epochs_needed is not None,
        "final_logdet_fim": ed_trace[-1] if ed_trace else 0.0,
        "mean_fim_variant": {
            "selected_epoch_order": [epochs[ei]["id"] for ei in selected_mean],
            "epochs_to_full_resolution": mean_epochs_needed,
            "cost_to_full_resolution": mean_cost_needed,
            "resolved_all": mean_epochs_needed is not None,
            "final_logdet_fim": mean_trace[-1] if mean_trace else 0.0,
        },
    }


def eval_epoch_order_on_probes(
    n: int,
    epochs: Sequence[Dict[str, Any]],
    probes_meta: Sequence[Dict[str, Any]],
    epoch_order: Sequence[int],
) -> Tuple[Optional[int], Optional[int]]:
    """Given an ordering of candidate epochs, return (epochs_needed, cost_needed) to separate all n models."""
    by_ep: Dict[int, List[List[int]]] = {}
    for pm in probes_meta:
        by_ep.setdefault(pm["epoch_idx"], []).append(pm["bits"])
    cum_probes: List[List[int]] = []
    cum_cost = 0
    for step_k, ei in enumerate(epoch_order, start=1):
        cum_cost += int(epochs[ei]["cost"])
        cum_probes.extend(by_ep.get(ei, []))
        if len({tuple(p[m] for p in cum_probes) for m in range(n)}) == n:
            return step_k, cum_cost
    return None, None


def run_uniform_and_random_cadences(
    n: int,
    epochs: Sequence[Dict[str, Any]],
    probes_meta: Sequence[Dict[str, Any]],
    n_seeds: int = 200,
) -> Dict[str, Any]:
    """
    Baselines 3 & 4: Uniform orbital-phase cadence and N=200 deterministic-seeded
    random phase cadences over the exact same observability window & candidate epoch pool.
    """
    # Uniform cadence: order epochs evenly by (phase_out, phase_in) across the window
    unif_order = sorted(
        range(len(epochs)),
        key=lambda i: (epochs[i]["phase_out"], epochs[i]["phase_in"], epochs[i]["id"]),
    )
    u_ep, u_cost = eval_epoch_order_on_probes(n, epochs, probes_meta, unif_order)

    # Deterministic 64-bit xorshift64* PRNG (100% ISA & Python-version invariant)
    rand_epochs: List[int] = []
    rand_costs: List[int] = []
    for seed in range(1, n_seeds + 1):
        state = (seed * 0x9E3779B97F4A7C15 + 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
        perm = list(range(len(epochs)))
        for i in range(len(perm) - 1, 0, -1):
            state ^= (state >> 12) & 0xFFFFFFFFFFFFFFFF
            state ^= (state << 25) & 0xFFFFFFFFFFFFFFFF
            state ^= (state >> 27) & 0xFFFFFFFFFFFFFFFF
            rnd = (state * 0x2545F4914F6CDD1D) & 0xFFFFFFFFFFFFFFFF
            j = rnd % (i + 1)
            perm[i], perm[j] = perm[j], perm[i]
        ep_k, cost_k = eval_epoch_order_on_probes(n, epochs, probes_meta, perm)
        if ep_k is not None and cost_k is not None:
            rand_epochs.append(ep_k)
            rand_costs.append(cost_k)

    rand_epochs.sort()
    rand_costs.sort()
    cnt = len(rand_epochs)
    return {
        "uniform": {
            "epoch_order": [epochs[i]["id"] for i in unif_order],
            "epochs_to_full_resolution": u_ep,
            "cost_to_full_resolution": u_cost,
        },
        "random": {
            "n_seeds": n_seeds,
            "n_resolved": cnt,
            "epochs_mean": r6(sum(rand_epochs) / cnt) if cnt else None,
            "epochs_median": rand_epochs[cnt // 2] if cnt else None,
            "epochs_min": rand_epochs[0] if cnt else None,
            "epochs_max": rand_epochs[-1] if cnt else None,
            "epochs_p95": rand_epochs[int(0.95 * (cnt - 1))] if cnt else None,
            "cost_mean": r6(sum(rand_costs) / cnt) if cnt else None,
            "cost_median": rand_costs[cnt // 2] if cnt else None,
            "cost_min": rand_costs[0] if cnt else None,
            "cost_max": rand_costs[-1] if cnt else None,
            "cost_p95": rand_costs[int(0.95 * (cnt - 1))] if cnt else None,
        },
    }


# ---------------------------------------------------------------------------
# 7. Target Analysis, Post-TESS Conditioning, Joint Campaign & SNR Cliffs
# ---------------------------------------------------------------------------


def analyze_single_target(
    tname: str,
    scenario: Dict[str, Any],
    full_mode: bool = True,
    n_random_seeds: int = 200,
) -> Dict[str, Any]:
    """Run complete Pre-TESS, Post-TESS, PA-MSR exact, and OED baseline analysis for one target."""
    models = scenario["models"]
    base = scenario["base"]
    epochs = scenario["epochs"]
    n = len(models)
    model_ids = [m["id"] for m in models]
    labels_id = list(range(n))

    # Build nominal certified probe pool (k_sigma = 3.0)
    pool = build_certified_probe_pool(models, base, epochs, sigma_by_channel=None, k_sigma=3.0)
    probes_meta = pool["probes_meta"]
    probes_bits = pool["probes_bits"]

    # 1. Exact PA-MSR M*(b) & rho*(b) trade-off curves for b = 0, 1, 2, 3 (adaptive & fixed)
    mb_curve: Dict[str, Any] = {}
    for b in (0, 1, 2, 3) if full_mode else (0, 1, 2):
        mm_adp = maximal_feasible_masks(n, [labels_id], probes_bits, budget=b, adaptive=True)
        m_adp, cov_adp = exact_min_set_cover(n, mm_adp)
        rho_adp, _, _ = exact_fractional_cover(n, mm_adp)

        mm_fix = maximal_feasible_masks(n, [labels_id], probes_bits, budget=b, adaptive=False)
        m_fix, cov_fix = exact_min_set_cover(n, mm_fix)
        rho_fix, _, _ = exact_fractional_cover(n, mm_fix)
        mb_curve[f"b{b}"] = {
            "M_adapt": m_adp,
            "K_adapt_bits": ceil_log2(m_adp),
            "rho_adapt": [rho_adp.numerator, rho_adp.denominator],
            "M_fixed": m_fix,
            "K_fixed_bits": ceil_log2(m_fix),
            "rho_fixed": [rho_fix.numerator, rho_fix.denominator],
            "strict_adapt_vs_fixed_M": (m_adp < m_fix),
        }

    # 2. Exact arbitrary-depth adaptive & non-adaptive schedulers (full model disambiguation, M=1)
    adp_min_ep = solve_exact_adaptive_scheduler(n, model_ids, labels_id, probes_meta, objective="epochs")
    adp_min_cost = solve_exact_adaptive_scheduler(n, model_ids, labels_id, probes_meta, objective="cost")
    fix_sched = solve_exact_nonadaptive_scheduler(n, labels_id, probes_meta)

    # Check adaptive vs non-adaptive separation on full-identity AND on physical classification queries
    # Physical classification query: e.g. family label (H1 vs H2 vs H3) and binary orbital-regime query
    family_labels = [m["family"] for m in models]
    adp_fam = solve_exact_adaptive_scheduler(n, model_ids, family_labels, probes_meta, objective="epochs")
    fix_fam = solve_exact_nonadaptive_scheduler(n, family_labels, probes_meta)

    # Also evaluate strict separation on the follow-up-only (no archival TESS) RV+ETV+AST pool
    followup_epochs = [ep for ep in epochs if ep["instrument"] != "TESS_archival"]
    fu_pool = build_certified_probe_pool(models, base, followup_epochs, sigma_by_channel=None, k_sigma=3.0)
    fu_adp_ep = solve_exact_adaptive_scheduler(n, model_ids, labels_id, fu_pool["probes_meta"], objective="epochs")
    fu_adp_cost = solve_exact_adaptive_scheduler(n, model_ids, labels_id, fu_pool["probes_meta"], objective="cost")
    fu_fix = solve_exact_nonadaptive_scheduler(n, labels_id, fu_pool["probes_meta"])

    # 3. Head-to-head strongest astronomical OED baselines on the exact matched pool
    greedy_mi = run_greedy_bayesian_mi(n, model_ids, labels_id, probes_meta)
    d_opt = run_d_optimal_fim(models, base, epochs, probes_meta, sigma_by_channel=None)
    unif_rand = run_uniform_and_random_cadences(
        n, epochs, probes_meta, n_seeds=(n_random_seeds if full_mode else 40)
    )

    # 4. Post-TESS / Initial-Epoch Conditioned Sub-Regime Matrix
    post_tess: Dict[str, Any] = {}
    mid_set = set(model_ids)
    if "C1_cessation_pro_P23p6" in mid_set:
        cond_groups = {
            "PostTESS_SB2_detected_cessation_triple": [
                "C1_cessation_pro_P23p6",
                "C2_cessation_ret_P23p6",
                "C3_cessation_halfP_11p8",
            ],
            "PostTESS_no_SB2_artifact_or_lowK": [
                "C4_gaia_eb_artifact_sb1",
                "C5_substellar_or_low_K_inner",
                "C6_bg_contaminant_artifact",
            ],
            "PostTESS_P23p6_pro_vs_ret_vs_lowK": [
                "C1_cessation_pro_P23p6",
                "C2_cessation_ret_P23p6",
                "C5_substellar_or_low_K_inner",
            ],
        }
    elif "L1_lum_MS_copl_diluted" in mid_set:
        cond_groups = {
            "PostTESS_SB3_luminous_tertiary_branch": [
                "L1_lum_MS_copl_diluted",
                "L2_lum_MS_incl_zlk",
                "L3_lum_subgiant_high_dil",
                "L4_lum_MS_ret",
            ],
            "PostTESS_no_SB3_dark_compact_WD_NS_branch": [
                "D1_dark_WD_copl",
                "D2_dark_NS_high_q",
                "D3_dark_WD_ret",
            ],
            "PostTESS_coplanar_prograde_lum_vs_dark": [
                "L1_lum_MS_copl_diluted",
                "L3_lum_subgiant_high_dil",
                "D1_dark_WD_copl",
                "D2_dark_NS_high_q",
            ],
        }
    elif "H1_pro_loQ" in mid_set:
        cond_groups = {
            "TESS_outcome_H1_confirmed": ["H1_pro_loQ", "H1_pro_hiQ", "H1_retro"],
            "TESS_outcome_H2_alias_confirmed": ["H2_alias_loQ", "H2_alias_hiQ"],
            "TESS_outcome_eccentric_or_blended": ["H1_pro_hiQ", "H2_alias_hiQ", "H3_blend"],
        }
    elif "H1_lum_loQ_pro" in mid_set:
        cond_groups = {
            "TESS_outcome_H1_luminous": ["H1_lum_loQ_pro", "H1_lum_hiQ_ret"],
            "TESS_outcome_H2_dark_WD_NS": ["H2_dark_WD", "H2_dark_NS"],
            "TESS_outcome_H3_crowded_or_blended": ["H1_lum_loQ_pro", "H3_crowd_apsid", "H3_crowd_unbnd"],
        }
    elif "E1_ecc_pro_lowM3" in mid_set:
        cond_groups = {
            "PostTESS_SB3_luminous_pro_ret_zlk": ["E1_ecc_pro_lowM3", "E2_ecc_ret_hiM3", "E3_ecc_incl_zlk"],
            "PostTESS_prograde_lum_vs_dark_WD": ["E1_ecc_pro_lowM3", "E4_ecc_dark_WD"],
        }
    else:
        cond_groups = {
            "TESS_outcome_H1_confirmed": [models[0]["id"], models[1]["id"]],
            "TESS_outcome_H2_or_H3": [models[2]["id"], models[3]["id"]],
        }

    for cname, m_ids in cond_groups.items():
        sub_models = [m for m in models if m["id"] in m_ids]
        sub_n = len(sub_models)
        sub_ids = [m["id"] for m in sub_models]
        sub_pool = build_certified_probe_pool(sub_models, base, followup_epochs, sigma_by_channel=None, k_sigma=3.0)
        sub_adp_ep = solve_exact_adaptive_scheduler(
            sub_n, sub_ids, list(range(sub_n)), sub_pool["probes_meta"], objective="epochs"
        )
        sub_adp_cost = solve_exact_adaptive_scheduler(
            sub_n, sub_ids, list(range(sub_n)), sub_pool["probes_meta"], objective="cost"
        )
        sub_fix = solve_exact_nonadaptive_scheduler(sub_n, list(range(sub_n)), sub_pool["probes_meta"])
        post_tess[cname] = {
            "surviving_models": sub_ids,
            "chi_G_pair": sub_pool["chi_G_pair"],
            "resolvable": sub_pool["resolvable"],
            "b_star_adapt": sub_adp_ep.get("worst_epochs"),
            "cost_star_adapt": sub_adp_cost.get("worst_cost"),
            "b_star_fixed": sub_fix.get("min_epochs"),
            "cost_star_fixed": sub_fix.get("min_cost"),
            "optimal_followup_tree_min_cost": sub_adp_cost.get("tree"),
            "optimal_followup_fixed_probes": sub_fix.get("min_cost_probes"),
        }

    # Build clean comparison summary table across all 5 methods
    comparison = {
        "PA_MSR_Exact_Adaptive_MinEpochs": {
            "worst_epochs": adp_min_ep.get("worst_epochs"),
            "expected_epochs": adp_min_ep.get("expected_epochs"),
            "worst_cost": adp_min_ep.get("worst_cost"),
            "expected_cost": adp_min_ep.get("expected_cost"),
        },
        "PA_MSR_Exact_Adaptive_MinCost": {
            "worst_epochs": adp_min_cost.get("worst_epochs"),
            "expected_epochs": adp_min_cost.get("expected_epochs"),
            "worst_cost": adp_min_cost.get("worst_cost"),
            "expected_cost": adp_min_cost.get("expected_cost"),
        },
        "PA_MSR_Exact_NonAdaptive": {
            "worst_epochs": fix_sched.get("min_epochs"),
            "expected_epochs": fix_sched.get("min_epochs"),
            "worst_cost_at_min_epochs": fix_sched.get("min_epochs_cost"),
            "min_weighted_cost": fix_sched.get("min_cost"),
            "epochs_at_min_cost": fix_sched.get("min_cost_epochs"),
        },
        "Greedy_Bayesian_MI_Adaptive": greedy_mi["adaptive"],
        "Greedy_Bayesian_MI_NonAdaptive": greedy_mi["non_adaptive"],
        "D_Optimal_Fisher": {
            "method": d_opt["method"],
            "epochs_to_full_resolution": d_opt["epochs_to_full_resolution"],
            "cost_to_full_resolution": d_opt["cost_to_full_resolution"],
            "resolved_all": d_opt["resolved_all"],
            "min_probe_fim_trace": d_opt["min_probe_fim_trace"],
            "top4_epochs": d_opt["selected_epoch_order"][:4],
            "mean_fim_variant": d_opt["mean_fim_variant"],
        },
        "Uniform_Phase_Cadence": {
            "epochs_to_full_resolution": unif_rand["uniform"]["epochs_to_full_resolution"],
            "cost_to_full_resolution": unif_rand["uniform"]["cost_to_full_resolution"],
        },
        "Random_Phase_Cadence": unif_rand["random"],
    }

    adapt_sep_summary = {
        "full_identity_b_adapt": adp_min_ep.get("worst_epochs"),
        "full_identity_b_fixed": fix_sched.get("min_epochs"),
        "full_identity_strict_epoch_sep": (
            adp_min_ep.get("worst_epochs", 99) < fix_sched.get("min_epochs", 99)
        ),
        "full_identity_cost_adapt": adp_min_cost.get("worst_cost"),
        "full_identity_cost_fixed": fix_sched.get("min_cost"),
        "full_identity_strict_cost_sep": (
            adp_min_cost.get("worst_cost", 99) < fix_sched.get("min_cost", 99)
        ),
        "followup_only_b_adapt": fu_adp_ep.get("worst_epochs"),
        "followup_only_b_fixed": fu_fix.get("min_epochs"),
        "followup_only_cost_adapt": fu_adp_cost.get("worst_cost"),
        "followup_only_cost_fixed": fu_fix.get("min_cost"),
        "family_query_b_adapt": adp_fam.get("worst_epochs"),
        "family_query_b_fixed": fix_fam.get("min_epochs"),
        "family_query_strict_epoch_sep": (
            adp_fam.get("worst_epochs", 99) < fix_fam.get("min_epochs", 99)
        ),
    }

    out_res = {
        "target": tname,
        "scenario_state": scenario.get("scenario_state", "POST_TESS_REAL_SKY_R4"),
        "tess_empirical_finding": scenario.get("tess_empirical_finding", ""),
        "unique_timestamps_verified": True,
        "n_models": n,
        "model_ids": model_ids,
        "model_physics_diagnostics": scenario.get("model_physics_diagnostics", []),
        "n_candidate_epochs": len(epochs),
        "n_certified_3sigma_probes": len(probes_meta),
        "chi_G_pair": pool["chi_G_pair"],
        "resolvable": pool["resolvable"],
        "M_star_curve": mb_curve,
        "adaptive_min_epochs": adp_min_ep,
        "adaptive_min_cost": adp_min_cost,
        "nonadaptive_exact": fix_sched,
        "adaptive_vs_nonadaptive": adapt_sep_summary,
        "oed_comparison": comparison,
        "post_tess_conditioned": post_tess,
        "forward_observables_table": pool["raw_table"],
    }
    if scenario.get("nodal_precession_caveat"):
        out_res["nodal_precession_caveat"] = scenario["nodal_precession_caveat"]
    return out_res


def analyze_joint_two_target_campaign(
    res_206: Dict[str, Any],
    res_331: Dict[str, Any],
    scen_206: Dict[str, Any],
    scen_331: Dict[str, Any],
) -> Dict[str, Any]:
    """
    Joint 2-Target Campaign (TIC 206461624 x TIC 331133895) under PA-MSR Theorem 3:
      - Regime A (per-target local probes at b=1): exact M*_local, Mixed Fractional-Integral
        Bound max(ceil(rho1*M2), ceil(M1*rho2)), Lovasz bound ceil(rho1*rho2), naive product M1*M2.
      - Regime C (simultaneous shared b=1 epoch across both targets): exact closed form vs matching.
      - Joint multi-target follow-up schedule totals (additive epochs & weighted costs).
    """
    p206 = build_certified_probe_pool(scen_206["models"], scen_206["base"], scen_206["epochs"])
    p331 = build_certified_probe_pool(scen_331["models"], scen_331["base"], scen_331["epochs"])
    n1, n2 = p206["n_models"], p331["n_models"]
    Q1 = [list(range(n1))]
    Q2 = [list(range(n2))]
    P1 = p206["probes_bits"]
    P2 = p331["probes_bits"]

    mm1 = maximal_feasible_masks(n1, Q1, P1, budget=1, adaptive=True)
    mm2 = maximal_feasible_masks(n2, Q2, P2, budget=1, adaptive=True)
    m1, cov1 = exact_min_set_cover(n1, mm1)
    m2, cov2 = exact_min_set_cover(n2, mm2)
    rho1, nu1, _ = exact_fractional_cover(n1, mm1)
    rho2, nu2, _ = exact_fractional_cover(n2, mm2)

    mm_loc = local_product_maximal_masks(n1, mm1, n2, mm2)
    mixed_lb = max(
        ceil_div(rho1.numerator * m2, rho1.denominator),
        ceil_div(m1 * rho2.numerator, rho2.denominator),
    )
    lovasz_lb = ceil_div((rho1 * rho2).numerator, (rho1 * rho2).denominator)
    if mixed_lb == m1 * m2:
        # Exact constructive upper bound (cov1 x cov2) matches proven Mixed Fractional-Integral
        # lower bound (certified via strong-duality packings nu1, nu2): M*_local == mixed_lb == m1*m2!
        prod_cover: List[int] = []
        union_all = 0
        for a in cov1:
            xs = [i for i in range(n1) if (a >> i) & 1]
            for b in cov2:
                ys = [j for j in range(n2) if (b >> j) & 1]
                rm = 0
                for i in xs:
                    for j in ys:
                        rm |= 1 << (i * n2 + j)
                assert is_subset_feasible(rm, mm_loc)
                prod_cover.append(rm)
                union_all |= rm
        assert union_all == (1 << (n1 * n2)) - 1
        assert sum(nu1) == rho1 and sum(nu2) == rho2
        m_loc = len(prod_cover)
    else:
        m_loc, _ = exact_min_set_cover(n1 * n2, mm_loc)
    assert lovasz_lb <= mixed_lb <= m_loc <= m1 * m2

    # Regime C: pick the single best 1-probe split on each target (bucket sizes a1,b1 and a2,b2)
    def best_single_probe_split(n: int, probes: Sequence[Sequence[int]]) -> Tuple[List[int], int, int]:
        best_p = probes[0]
        best_max = n
        for p in probes:
            c0 = sum(1 for x in p if x == 0)
            c1 = n - c0
            mx = max(c0, c1)
            if mx < best_max:
                best_max = mx
                best_p = list(p)
        c0 = sum(1 for x in best_p if x == 0)
        return best_p, max(c0, n - c0), min(c0, n - c0)

    sp1, a1, b1 = best_single_probe_split(n1, P1)
    sp2, a2, b2 = best_single_probe_split(n2, P2)
    N = n1 * n2
    qA = [i for i in range(n1) for _ in range(n2)]
    qB = [j for _ in range(n1) for j in range(n2)]
    pA = [sp1[i] for i in range(n1) for _ in range(n2)]
    pB = [sp2[j] for _ in range(n1) for j in range(n2)]
    m_stat = min(
        exact_min_set_cover(N, simultaneous_b1_maximal_masks(N, [qA, qB], [pA]))[0],
        exact_min_set_cover(N, simultaneous_b1_maximal_masks(N, [qA, qB], [pB]))[0],
    )
    m_shared, _ = exact_min_set_cover(N, simultaneous_b1_maximal_masks(N, [qA, qB], [pA, pB]))
    closed_stat = min(a1 * n2, n1 * a2)
    closed_shared = max(ceil_div(N, 2), a1 * a2)
    assert m_stat == closed_stat and m_shared == closed_shared

    return {
        "n1_TIC206461624": n1,
        "n2_TIC331133895": n2,
        "joint_states": N,
        "regime_A_local_b1": {
            "M1": m1,
            "rho1": [rho1.numerator, rho1.denominator],
            "M2": m2,
            "rho2": [rho2.numerator, rho2.denominator],
            "naive_product": m1 * m2,
            "lovasz_LB": lovasz_lb,
            "mixed_fractional_integral_LB": mixed_lb,
            "exact_M_local": m_loc,
            "sandwich_verified": (lovasz_lb <= mixed_lb <= m_loc <= m1 * m2),
        },
        "regime_C_shared_b1": {
            "target1_split": [a1, b1],
            "target2_split": [a2, b2],
            "M_static": m_stat,
            "K_static_bits": ceil_log2(m_stat),
            "M_shared": m_shared,
            "K_shared_bits": ceil_log2(m_shared),
            "closed_form_exact_match": True,
            "shared_saves_classes": m_stat - m_shared,
            "shared_saves_bits": ceil_log2(m_stat) - ceil_log2(m_shared),
        },
        "joint_campaign_totals": {
            "total_min_epochs_adaptive": (
                res_206["adaptive_min_epochs"]["worst_epochs"]
                + res_331["adaptive_min_epochs"]["worst_epochs"]
            ),
            "total_min_epochs_fixed": (
                res_206["nonadaptive_exact"]["min_epochs"]
                + res_331["nonadaptive_exact"]["min_epochs"]
            ),
            "total_min_cost_adaptive": (
                res_206["adaptive_min_cost"]["worst_cost"]
                + res_331["adaptive_min_cost"]["worst_cost"]
            ),
            "total_min_cost_fixed": (
                res_206["nonadaptive_exact"]["min_cost"]
                + res_331["nonadaptive_exact"]["min_cost"]
            ),
        },
    }


def analyze_tic206461624_skyplane_orientation_theorem(
    scen_206: Dict[str, Any],
    meta_206: Dict[str, Any],
) -> Dict[str, Any]:
    """
    Invariant 4 — Real-Sky PA-MSR Non-Identifiability vs Instrument-Upgrade Result
    (`tic206461624_skyplane_orientation_resolvability`):

    Constructs the exact matched-mass / matched-eccentricity pure sky-plane orientation pair
    on TIC 206461624 (non-eclipsing inner binary, P_in = 23.635 d, P_out = 214.465 d,
    a_in_ang = 0.587 mas, a_phot_in = 0.046 mas at d = 330.8 pc / plx = 3.0228 mas):
      - C1_pro_matched: i_mut = 50 deg (Omega_in = Omega_out + 48.0 deg)
      - C2_ret_matched: i_mut = 130 deg (Omega_in = Omega_out + 228.0 deg, sky-plane node flipped by 180 deg)

    Theorem Part A (Exact Impossibility under ALL HighRes_RV + Gaia_DR4 + TESS):
      Even at ultra-high precision (sigma_RV = 0.1 km/s, sigma_AST = 0.05 mas, k_sigma = 3.0),
      outer Gaia DR4 astrometry + single-aperture RV + non-eclipsing TESS photometry produce
      ZERO 3-sigma-certified probes: PA-MSR certifies resolvable == False, chi(G_pair) == 2 > 1
      with explicit colliding witness pair ["C1_pro_matched", "C2_ret_matched"].

    Theorem Part B (Instrument Upgrade to Optical Interferometry VLTI/GRAVITY or CHARA, cost = 5):
      Adding a single costed optical-interferometry epoch (VLTI_CHARA, cost = 5, sigma_vis = 0.05 mas)
      directly resolving the ~0.59 mas inner binary sky-plane position angle Omega_in collapses
      chi(G_pair): 2 -> 1 and flips resolvable: False -> True with exact minimum follow-up
      certificate b*_adapt = b*_fixed = 1, cost*_adapt = cost*_fixed = 5!
    """
    base = scen_206["base"]
    P_in = float(meta_206["P_in"])
    P_out = float(base["P_out"])
    plx = float(base["parallax_mas"])
    d_pc = 1000.0 / plx
    M12 = 1.75
    q_in = 0.88
    e_in = 0.04
    q_out = 0.48
    l3_frac = 0.08
    i_in_deg = 74.0

    P_in_yr = P_in / 365.25
    a_in_au = (M12 * P_in_yr * P_in_yr) ** (1.0 / 3.0)
    a_in_ang_mas = a_in_au * plx
    f2_in = (q_in ** 3.5) / (1.0 + q_in ** 3.5)
    alpha_in = abs((q_in / (1.0 + q_in)) - f2_in)
    a_phot_in_mas = a_in_au * alpha_in * plx

    i_in_rad = math.radians(i_in_deg)
    i_out_rad = math.radians(float(base["i_out_deg"]))
    cos_dO = (math.cos(math.radians(50.0)) - math.cos(i_in_rad) * math.cos(i_out_rad)) / (
        math.sin(i_in_rad) * math.sin(i_out_rad)
    )
    dO_pro_deg = math.degrees(math.acos(max(-1.0, min(1.0, cos_dO))))
    Om_pro_deg = (float(base["Omega_out_deg"]) + dO_pro_deg) % 360.0
    Om_ret_deg = (Om_pro_deg + 180.0) % 360.0

    t_win_206 = 2461220.0
    k_cyc_206 = math.ceil((t_win_206 - GAIA_EPOCH_BJD) / P_in)
    t_ref_206 = GAIA_EPOCH_BJD + k_cyc_206 * P_in

    m_pro = {
        "id": "C1_pro_matched",
        "family": "C_matched_prograde",
        "P_in": P_in,
        "e_in": e_in,
        "omega_in_deg": 20.0,
        "t0_in_offset": 0.0,
        "M12_msun": M12,
        "q_in": q_in,
        "q_out": q_out,
        "i_mut_deg": 50.0,
        "i_in_deg": i_in_deg,
        "Omega_in_deg": r6(Om_pro_deg),
        "l3_frac": l3_frac,
        "blend_dilution": 1.0,
        "is_unbound_blend": False,
        "include_quad_rv_prec": True,
        "t_prec_ref_bjd": t_ref_206,
    }
    m_ret = dict(
        m_pro,
        id="C2_ret_matched",
        family="C_matched_retrograde",
        i_mut_deg=130.0,
        Omega_in_deg=r6(Om_ret_deg),
    )
    pair_models = [m_pro, m_ret]
    pair_ids = [m_pro["id"], m_ret["id"]]

    # Part A: ALL HighRes_RV + Gaia_DR4 epochs at ultra-high precision (0.1 km/s RV, 0.05 mas Gaia DR4)
    # Non-eclipsing inner binary (i_in = 74 deg < i_ecl ~ 87 deg; NO_CONFIRMED_ECLIPSE_IN_TESS) -> 0 TESS eclipse probes.
    part_a_epochs = list(scen_206["epochs"])
    pool_a = build_certified_probe_pool(
        pair_models,
        base,
        part_a_epochs,
        sigma_by_channel={"RV": 0.1, "AST": 0.05},
        k_sigma=3.0,
    )
    assert (
        (not pool_a["resolvable"])
        and pool_a["chi_G_pair"] == 2
        and len(pool_a["probes_meta"]) == 0
        and pool_a["colliding_witness_pair"] == ["C1_pro_matched", "C2_ret_matched"]
    ), f"Theorem Part A failed: {pool_a}"

    part_a_residuals = []
    max_rv_sigma = 0.0
    max_ast_sigma = 0.0
    for row in pool_a["raw_table"]:
        diff = abs(row["mu_by_model"][0] - row["mu_by_model"][1])
        sig_sep = diff / max(1e-12, float(row["sigma"]))
        if row["instrument"] == "HighRes_RV":
            max_rv_sigma = max(max_rv_sigma, sig_sep)
        elif row["instrument"] == "Gaia_DR4":
            max_ast_sigma = max(max_ast_sigma, sig_sep)
        part_a_residuals.append(
            {
                "epoch_id": row["epoch_id"],
                "instrument": row["instrument"],
                "channel": row["channel"],
                "sigma": row["sigma"],
                "mu_pro": row["mu_by_model"][0],
                "mu_ret": row["mu_by_model"][1],
                "abs_diff": r6(diff),
                "sep_sigma": r6(sig_sep),
            }
        )

    # Also verify exact edge-on i_in = 90 deg limit gives 0.0 km/s RV difference identically
    m_pro_90 = dict(m_pro, i_in_deg=90.0)
    m_ret_90 = dict(m_ret, i_in_deg=90.0)
    max_edgeon_rv_diff = max(
        abs(
            forward_observables_for_model(m_pro_90, base, ep)
            - forward_observables_for_model(m_ret_90, base, ep)
        )
        for ep in part_a_epochs
        if ep["instrument"] == "HighRes_RV"
    )
    assert max_edgeon_rv_diff < 1e-12, f"Edge-on matched-pair RV diff non-zero: {max_edgeon_rv_diff}"

    # Part B: Add Optical Interferometry (VLTI/GRAVITY or CHARA, cost = 5, sigma_vis = 0.05 mas)
    ep_vlti = {
        "id": "VLTI_GRAVITY_inner_PA",
        "instrument": "VLTI_CHARA",
        "channel": "VLTI_inner_pa_proj",
        "cost": 5,
        "t_bjd": r6(t_ref_206 + 0.944 * P_in),
        "phase_in": 0.944,
        "phase_out": r6(((t_ref_206 + 0.944 * P_in - (GAIA_EPOCH_BJD + float(base["t_peri_out"]))) / P_out) % 1.0),
        "season": "Jun-Nov (2026) VLTI/GRAVITY or CHARA",
        "sigma_nom": 0.05,
        "unit": "mas",
    }
    part_b_epochs = part_a_epochs + [ep_vlti]
    # Verify timestamp uniqueness for upgraded pool including VLTI_CHARA
    verify_unique_instrument_timestamps({"TIC_206461624_VLTI_upgrade": {"epochs": part_b_epochs}}, min_spacing_days=0.5)
    pool_b = build_certified_probe_pool(
        pair_models,
        base,
        part_b_epochs,
        sigma_by_channel={"RV": 0.1, "AST": 0.05, "VLTI": 0.05},
        k_sigma=3.0,
    )
    adp_b_ep = solve_exact_adaptive_scheduler(2, pair_ids, [0, 1], pool_b["probes_meta"], objective="epochs")
    adp_b_cost = solve_exact_adaptive_scheduler(2, pair_ids, [0, 1], pool_b["probes_meta"], objective="cost")
    fix_b = solve_exact_nonadaptive_scheduler(2, [0, 1], pool_b["probes_meta"])
    assert (
        pool_b["resolvable"]
        and pool_b["chi_G_pair"] == 1
        and adp_b_ep["worst_epochs"] == 1
        and adp_b_cost["worst_cost"] == 5
        and fix_b["min_epochs"] == 1
        and fix_b["min_cost"] == 5
    ), f"Theorem Part B failed: {pool_b}"

    vlti_probe = pool_b["probes_meta"][0]
    return {
        "theorem_id": "tic206461624_skyplane_orientation_resolvability",
        "physical_setup": {
            "target": "TIC 206461624",
            "source_id": meta_206["source_id"],
            "d_pc": r6(d_pc),
            "parallax_mas": r6(plx),
            "P_in_d": r6(P_in),
            "P_out_d": r6(P_out),
            "M12_msun": M12,
            "q_in": q_in,
            "e_in": e_in,
            "q_out": q_out,
            "e_out": r6(float(base["e_out"])),
            "l3_frac": l3_frac,
            "i_in_deg": i_in_deg,
            "i_out_deg": r6(float(base["i_out_deg"])),
            "a_in_au": r6(a_in_au),
            "a_in_ang_mas": r6(a_in_ang_mas),
            "a_phot_in_mas": r6(a_phot_in_mas),
            "C1_pro_matched": {"i_mut_deg": 50.0, "Omega_in_deg": r6(Om_pro_deg)},
            "C2_ret_matched": {"i_mut_deg": 130.0, "Omega_in_deg": r6(Om_ret_deg)},
        },
        "part_A_impossibility_RV_GaiaDR4_TESS": {
            "instruments": ["HighRes_RV (0.1 km/s)", "Gaia_DR4 (0.05 mas)", "TESS (non-eclipsing, 0 eclipse probes)"],
            "k_sigma": 3.0,
            "n_epochs_tested": len(part_a_epochs),
            "n_certified_3sigma_probes": len(pool_a["probes_meta"]),
            "resolvable": pool_a["resolvable"],
            "chi_G_pair": pool_a["chi_G_pair"],
            "colliding_witness_pair": pool_a["colliding_witness_pair"],
            "max_rv_sep_sigma_at_0p1kms": r6(max_rv_sigma),
            "max_ast_sep_sigma_at_0p05mas": r6(max_ast_sigma),
            "edgeon_i90_max_rv_diff_kms": r9(max_edgeon_rv_diff),
            "per_epoch_residuals": part_a_residuals,
        },
        "part_B_instrument_upgrade_VLTI_CHARA": {
            "added_instrument": "VLTI_CHARA",
            "added_epoch_id": ep_vlti["id"],
            "cost": ep_vlti["cost"],
            "sigma_vis_mas": ep_vlti["sigma_nom"],
            "t_bjd": ep_vlti["t_bjd"],
            "mu_pro_mas": vlti_probe["mus"][0],
            "mu_ret_mas": vlti_probe["mus"][1],
            "gap_sigma": vlti_probe["gap_sigma"],
            "chi_G_pair_before": pool_a["chi_G_pair"],
            "chi_G_pair_after": pool_b["chi_G_pair"],
            "resolvable_before": pool_a["resolvable"],
            "resolvable_after": pool_b["resolvable"],
            "b_star_adapt": adp_b_ep["worst_epochs"],
            "b_star_fixed": fix_b["min_epochs"],
            "cost_star_adapt": adp_b_cost["worst_cost"],
            "cost_star_fixed": fix_b["min_cost"],
            "optimal_tree": adp_b_cost["tree"],
            "optimal_fixed_probes": fix_b["min_cost_probes"],
        },
    }


def run_snr_cliff_sweeps(
    scen_206: Dict[str, Any],
    scen_331: Dict[str, Any],
    full_mode: bool = True,
) -> Dict[str, Any]:
    """
    Sweep realistic instrument noise floors (k_sigma = 3.0) to certify exact
    resolvability cliffs and impossibility proofs (chi(G_pair) > 1).
    Uses follow-up instruments (RV + ETV + Gaia DR4) so sweeps directly test
    instrument noise floor requirements for complete physical disambiguation.
    """
    rv_grid = [0.1, 0.5, 2.0, 5.0, 15.0, 40.0]
    etv_grid = [0.5, 2.0, 5.0, 15.0, 45.0]
    ast_grid = [0.05, 0.15, 0.5, 1.5]

    out: Dict[str, Any] = {
        "k_sigma": 3.0,
        "rv_grid_kms": rv_grid,
        "etv_grid_min": etv_grid,
        "ast_grid_mas": ast_grid,
        "targets": {},
    }

    for tname, scen in [("TIC 206461624", scen_206), ("TIC 331133895", scen_331)]:
        models = scen["models"]
        base = scen["base"]
        # Use follow-up instrument pool (RV + ETV + Gaia DR4) so SNR cliff reflects follow-up observability
        fu_epochs = [ep for ep in scen["epochs"] if ep["instrument"] != "TESS_archival"]
        n = len(models)
        mids = [m["id"] for m in models]
        labels = list(range(n))

        def eval_point(s_rv: float, s_etv: float, s_ast: float) -> Dict[str, Any]:
            pool = build_certified_probe_pool(
                models,
                base,
                fu_epochs,
                sigma_by_channel={"RV": s_rv, "ETV": s_etv, "AST": s_ast},
                k_sigma=3.0,
            )
            if not pool["resolvable"]:
                return {
                    "sigma_RV": s_rv,
                    "sigma_ETV": s_etv,
                    "sigma_AST": s_ast,
                    "resolvable": False,
                    "chi_G_pair": pool["chi_G_pair"],
                    "b_adapt": None,
                    "b_fixed": None,
                    "cost_adapt": None,
                    "n_probes": len(pool["probes_meta"]),
                    "colliding_witness_pair": pool["colliding_witness_pair"],
                }
            adp = solve_exact_adaptive_scheduler(n, mids, labels, pool["probes_meta"], objective="epochs")
            adp_c = solve_exact_adaptive_scheduler(n, mids, labels, pool["probes_meta"], objective="cost")
            fix = solve_exact_nonadaptive_scheduler(n, labels, pool["probes_meta"])
            return {
                "sigma_RV": s_rv,
                "sigma_ETV": s_etv,
                "sigma_AST": s_ast,
                "resolvable": True,
                "chi_G_pair": 1,
                "b_adapt": adp["worst_epochs"],
                "b_fixed": fix["min_epochs"],
                "cost_adapt": adp_c["worst_cost"],
                "n_probes": len(pool["probes_meta"]),
                "colliding_witness_pair": None,
            }

        # 1D marginal sweeps at moderate nominal partner floors
        rv_sweep = [eval_point(s_rv, 5.0, 0.5) for s_rv in rv_grid]
        etv_sweep = [eval_point(5.0, s_etv, 0.5) for s_etv in etv_grid]
        ast_sweep = [eval_point(5.0 if tname == "TIC 206461624" else 15.0, 15.0, s_ast) for s_ast in ast_grid]

        # 2D SNR Cliff Heatmaps:
        #   - TIC 206461624 (Post-TESS NO_CONFIRMED_ECLIPSE_IN_TESS): 2D (sigma_RV x sigma_AST) since ETVs are unavailable!
        #   - TIC 331133895 (Post-TESS 34 lockstep eclipses + 25-28 min ETVs): 2D (sigma_RV x sigma_ETV) at sigma_AST = 0.5 mas!
        grid_2d: List[List[Dict[str, Any]]] = []
        if tname == "TIC 206461624":
            y_vals = ast_grid if full_mode else [0.05, 0.5, 1.5]
            x_vals = rv_grid if full_mode else [0.1, 5.0, 40.0]
            for s_ast in y_vals:
                row_2d = [eval_point(s_rv, 5.0, s_ast) for s_rv in x_vals]
                grid_2d.append(row_2d)
            out["targets"][tname] = {
                "grid_2d_kind": "RV_x_AST",
                "rv_sweep_at_etv5_ast0p5": rv_sweep,
                "etv_sweep_at_rv5_ast0p5": etv_sweep,
                "ast_sweep_at_rv5_etv15": ast_sweep,
                "grid_2d_rv_x_ast": grid_2d,
            }
        else:
            y_vals = etv_grid if full_mode else [0.5, 5.0, 45.0]
            x_vals = rv_grid if full_mode else [0.1, 5.0, 40.0]
            for s_etv in y_vals:
                row_2d = [eval_point(s_rv, s_etv, 0.5) for s_rv in x_vals]
                grid_2d.append(row_2d)
            out["targets"][tname] = {
                "grid_2d_kind": "RV_x_ETV",
                "rv_sweep_at_etv5_ast0p5": rv_sweep,
                "etv_sweep_at_rv5_ast0p5": etv_sweep,
                "ast_sweep_at_rv15_etv15": ast_sweep,
                "grid_2d_rv_x_etv_at_ast0p5": grid_2d,
            }
    return out


# ---------------------------------------------------------------------------
# 8. Mandatory Positive & Negative Controls (PC1, PC2, NC1..NC4; Fail-Closed)
# ---------------------------------------------------------------------------


def run_all_controls(
    cat_tar: Path,
    cat_sha: str,
    targets_meta: Dict[str, Any],
    scen_206: Dict[str, Any],
    scen_331: Dict[str, Any],
) -> Dict[str, Any]:
    """Execute all mandatory positive and negative controls; assert fail-closed on any violation."""
    results: Dict[str, Any] = {}

    # --- PC1: Exact self-verification of PA-MSR core laws (exact integer values) ---
    # 1) O_3
    O3_Q = [[0, 1, 1]]
    O3_P = [[0, 1, 0], [0, 0, 1]]
    mm_O3 = maximal_feasible_masks(3, O3_Q, O3_P, 1)
    m_O3, _ = exact_min_set_cover(3, mm_O3)
    rho_O3, _, _ = exact_fractional_cover(3, mm_O3)
    chi_O3 = pairwise_graph_chi(3, O3_Q, O3_P)
    assert m_O3 == 2 and rho_O3 == Fraction(3, 2) and chi_O3 == 1

    # 2) O_5 x O_5 (Mixed=8 < 9, > Lovasz 7)
    O5_Q = [[0, 1, 2, 3, 4]]
    O5_P = [[0, 1, 0, 1, 0], [0, 0, 1, 1, 0], [0, 0, 0, 0, 1]]
    mm_O5 = maximal_feasible_masks(5, O5_Q, O5_P, 1)
    m_O5, _ = exact_min_set_cover(5, mm_O5)
    rho_O5, _, _ = exact_fractional_cover(5, mm_O5)
    mm_O5xO5 = local_product_maximal_masks(5, mm_O5, 5, mm_O5)
    m_O5xO5, _ = exact_min_set_cover(25, mm_O5xO5)
    lovasz_O5xO5 = ceil_div((rho_O5 * rho_O5).numerator, (rho_O5 * rho_O5).denominator)
    mixed_O5xO5 = ceil_div(rho_O5.numerator * m_O5, rho_O5.denominator)
    assert m_O5 == 3 and rho_O5 == Fraction(5, 2)
    assert lovasz_O5xO5 == 7 and mixed_O5xO5 == 8 and m_O5xO5 == 8 and m_O5 * m_O5 == 9

    # 3) G_4 (b=2 fixed 2 vs adaptive 1, rho_fixed = 4/3)
    G4_Q = [[0, 1, 1, 0]]
    G4_P = [[0, 0, 1, 1], [0, 1, 0, 0], [0, 0, 0, 1]]
    mm_g4_fix = maximal_feasible_masks(4, G4_Q, G4_P, 2, adaptive=False)
    mm_g4_adp = maximal_feasible_masks(4, G4_Q, G4_P, 2, adaptive=True)
    m_g4_fix, _ = exact_min_set_cover(4, mm_g4_fix)
    m_g4_adp, _ = exact_min_set_cover(4, mm_g4_adp)
    rho_g4_fix, _, _ = exact_fractional_cover(4, mm_g4_fix)
    assert m_g4_adp == 1 and m_g4_fix == 2 and rho_g4_fix == Fraction(4, 3)

    # 4) RowSplit6 (4 < 5, 2 bits < 3 bits)
    Q6 = [[0, 0, 1, 2, 3, 4]]
    P6 = [[0, 1, 0, 0, 0, 0], [0, 1, 1, 1, 1, 1]]
    m6_all, _ = exact_min_set_cover(6, maximal_feasible_masks(6, Q6, P6, 1))
    m6_rr, _ = exact_min_set_cover(6, maximal_feasible_masks(6, Q6, P6, 1, row_respecting=True))
    assert m6_all == 4 and m6_rr == 5 and ceil_log2(m6_all) == 2 and ceil_log2(m6_rr) == 3

    results["PC1_pamsr_core_laws"] = {
        "pass": True,
        "O3": {"M": m_O3, "rho": [rho_O3.numerator, rho_O3.denominator], "chi": chi_O3},
        "O5_x_O5": {"exact": m_O5xO5, "mixed_LB": mixed_O5xO5, "lovasz_LB": lovasz_O5xO5, "naive": 9},
        "G4_b2": {"M_adapt": m_g4_adp, "M_fixed": m_g4_fix, "rho_fixed": [rho_g4_fix.numerator, rho_g4_fix.denominator]},
        "RowSplit6": {"M_exact": m6_all, "M_row_respecting": m6_rr},
    }

    # --- PC2: exact 112-bit dyadic cubic solver self-check ---
    q206 = targets_meta["TIC 206461624"]["inversion"]["q_out_spec_iv_4dp"]
    q331 = targets_meta["TIC 331133895"]["inversion"]["q_out_spec_iv_4dp"]
    assert q206 == [0.3489, 0.6449], f"TIC 206461624 q_out mismatch: {q206}"
    assert q331 == [0.8076, 2.2013], f"TIC 331133895 q_out mismatch: {q331}"
    results["PC2_dyadic_cubic_q_out_brackets"] = {
        "pass": True,
        "TIC_206461624_q_out_1sigma": q206,
        "TIC_331133895_q_out_1sigma": q331,
        "max_cubic_residual": max(
            targets_meta["TIC 206461624"]["inversion"]["q_cubic_max_residual"],
            targets_meta["TIC 331133895"]["inversion"]["q_cubic_max_residual"],
        ),
    }

    # --- NC1: Degraded-SNR impossibility control ---
    # Exact noise floors: sigma_RV = 40 km/s, sigma_ETV = 60 min, sigma_ast = 2.0 mas, sigma_drift = 40 mmag/yr
    deg_sigma = {"RV": 40.0, "ETV": 60.0, "AST": 2.0, "TESS_drift": 40.0}
    deg_206 = build_certified_probe_pool(
        scen_206["models"], scen_206["base"], scen_206["epochs"], sigma_by_channel=deg_sigma, k_sigma=3.0
    )
    deg_331 = build_certified_probe_pool(
        scen_331["models"], scen_331["base"], scen_331["epochs"], sigma_by_channel=deg_sigma, k_sigma=3.0
    )
    assert (not deg_206["resolvable"]) and deg_206["chi_G_pair"] > 1 and deg_206["colliding_witness_pair"] is not None
    assert (not deg_331["resolvable"]) and deg_331["chi_G_pair"] > 1 and deg_331["colliding_witness_pair"] is not None
    results["NC1_degraded_snr_impossibility"] = {
        "pass": True,
        "TIC_206461624": {
            "resolvable": deg_206["resolvable"],
            "chi_G_pair": deg_206["chi_G_pair"],
            "colliding_witness_pair": deg_206["colliding_witness_pair"],
        },
        "TIC_331133895": {
            "resolvable": deg_331["resolvable"],
            "chi_G_pair": deg_331["chi_G_pair"],
            "colliding_witness_pair": deg_331["colliding_witness_pair"],
        },
    }

    # --- NC2: Adversarial tampered integer packing dual MUST be rejected fail-closed ---
    ok_bad_dual, worst_sum = verify_integer_packing(3, mm_O3, [1, 1, 1], 1)
    assert (not ok_bad_dual) and worst_sum == 2
    results["NC2_tampered_integer_packing_rejected"] = {
        "pass": True,
        "accepted": ok_bad_dual,
        "observed_max_class_weight": worst_sum,
        "claimed_L": 1,
    }

    # --- NC3: Adversarial illegal depth-1 tree claiming to solve O_3 / colliding triple states ---
    illegal_o3_tree = {
        "type": "split",
        "probe_index": 0,
        "branch_0": {"type": "leaf", "label": 0},
        "branch_1": {"type": "leaf", "label": 1},
    }
    ok_bad_tree, bad_info = verify_decision_tree_soundness(
        illegal_o3_tree, 3, [0, 1, 1], O3_P, [1, 1], max_depth_allowed=1
    )
    assert not ok_bad_tree
    # Also test illegal depth-1 tree claiming to resolve 3 colliding degraded-SNR triple states
    illegal_triple_tree = {
        "type": "leaf",
        "label": 0,
    }
    ok_bad_triple, bad_triple_info = verify_decision_tree_soundness(
        illegal_triple_tree,
        len(scen_206["models"]),
        list(range(len(scen_206["models"]))),
        deg_206["probes_bits"],
        [1] * len(deg_206["probes_bits"]),
        max_depth_allowed=1,
    )
    assert not ok_bad_triple
    results["NC3_illegal_depth1_tree_rejected"] = {
        "pass": True,
        "O3_tree_accepted": ok_bad_tree,
        "O3_error": bad_info.get("error"),
        "colliding_triple_tree_accepted": ok_bad_triple,
        "triple_error": bad_triple_info.get("error"),
    }

    # --- NC4: Tampered catalog SHA-256 MUST be rejected fail-closed ---
    bad_sha = ("0" if cat_sha[0] != "0" else "1") + cat_sha[1:]
    nc4_rejected = False
    nc4_msg = ""
    try:
        verify_pinned_file(cat_tar, bad_sha, "tampered_catalog_control")
    except ValueError as exc:
        nc4_rejected = True
        nc4_msg = str(exc)
    assert nc4_rejected, "Tampered catalog SHA-256 was not rejected!"
    results["NC4_tampered_catalog_sha256_rejected"] = {
        "pass": True,
        "rejected": nc4_rejected,
        "tampered_prefix_detected": ("SHA-256 mismatch" in nc4_msg),
    }

    all_passed = all(v.get("pass") is True for v in results.values())
    assert all_passed
    return {"all_passed": all_passed, "controls": results}


# ---------------------------------------------------------------------------
# 9. Publication-Grade Pure-Stdlib Visuals (PNG + Standalone HTML Dashboard)
# ---------------------------------------------------------------------------

# Compact 5x7 ASCII bitmap font (32..126 mapped cleanly)
_FONT_5X7: Dict[str, List[str]] = {
    " ": [".....", ".....", ".....", ".....", ".....", ".....", "....."],
    "0": [".###.", "#...#", "#..##", "#.#.#", "##..#", "#...#", ".###."],
    "1": ["..#..", ".##..", "..#..", "..#..", "..#..", "..#..", ".###."],
    "2": [".###.", "#...#", "....#", "..##.", ".#...", "#....", "#####"],
    "3": [".###.", "#...#", "....#", "..##.", "....#", "#...#", ".###."],
    "4": ["...#.", "..##.", ".#.#.", "#..#.", "#####", "...#.", "...#."],
    "5": ["#####", "#....", "####.", "....#", "....#", "#...#", ".###."],
    "6": [".###.", "#....", "####.", "#...#", "#...#", "#...#", ".###."],
    "7": ["#####", "....#", "...#.", "..#..", ".#...", ".#...", ".#..."],
    "8": [".###.", "#...#", "#...#", ".###.", "#...#", "#...#", ".###."],
    "9": [".###.", "#...#", "#...#", ".####", "....#", "...#.", ".##.."],
    "A": [".###.", "#...#", "#...#", "#####", "#...#", "#...#", "#...#"],
    "B": ["####.", "#...#", "#...#", "####.", "#...#", "#...#", "####."],
    "C": [".###.", "#...#", "#....", "#....", "#....", "#...#", ".###."],
    "D": ["####.", "#...#", "#...#", "#...#", "#...#", "#...#", "####."],
    "E": ["#####", "#....", "#....", "####.", "#....", "#....", "#####"],
    "F": ["#####", "#....", "#....", "####.", "#....", "#....", "#...."],
    "G": [".###.", "#...#", "#....", "#.###", "#...#", "#...#", ".###."],
    "H": ["#...#", "#...#", "#...#", "#####", "#...#", "#...#", "#...#"],
    "I": [".###.", "..#..", "..#..", "..#..", "..#..", "..#..", ".###."],
    "J": ["..###", "...#.", "...#.", "...#.", "#..#.", "#..#.", ".##.."],
    "K": ["#...#", "#..#.", "#.#..", "##...", "#.#..", "#..#.", "#...#"],
    "L": ["#....", "#....", "#....", "#....", "#....", "#....", "#####"],
    "M": ["#...#", "##.##", "#.#.#", "#...#", "#...#", "#...#", "#...#"],
    "N": ["#...#", "##..#", "#.#.#", "#..##", "#...#", "#...#", "#...#"],
    "O": [".###.", "#...#", "#...#", "#...#", "#...#", "#...#", ".###."],
    "P": ["####.", "#...#", "#...#", "####.", "#....", "#....", "#...."],
    "Q": [".###.", "#...#", "#...#", "#...#", "#.#.#", "#..#.", ".##.#"],
    "R": ["####.", "#...#", "#...#", "####.", "#.#..", "#..#.", "#...#"],
    "S": [".###.", "#...#", "#....", ".###.", "....#", "#...#", ".###."],
    "T": ["#####", "..#..", "..#..", "..#..", "..#..", "..#..", "..#.."],
    "U": ["#...#", "#...#", "#...#", "#...#", "#...#", "#...#", ".###."],
    "V": ["#...#", "#...#", "#...#", "#...#", ".#.#.", ".#.#.", "..#.."],
    "W": ["#...#", "#...#", "#...#", "#...#", "#.#.#", "##.##", "#...#"],
    "X": ["#...#", "#...#", ".#.#.", "..#..", ".#.#.", "#...#", "#...#"],
    "Y": ["#...#", "#...#", ".#.#.", "..#..", "..#..", "..#..", "..#.."],
    "Z": ["#####", "....#", "...#.", "..#..", ".#...", "#....", "#####"],
    "-": [".....", ".....", ".....", "#####", ".....", ".....", "....."],
    "+": [".....", "..#..", "..#..", "#####", "..#..", "..#..", "....."],
    "=": [".....", ".....", "#####", ".....", "#####", ".....", "....."],
    ":": [".....", "..#..", ".....", ".....", ".....", "..#..", "....."],
    ".": [".....", ".....", ".....", ".....", ".....", "..#..", "..#.."],
    ",": [".....", ".....", ".....", ".....", ".....", "..#..", ".#..."],
    "/": ["....#", "...#.", "...#.", "..#..", ".#...", ".#...", "#...."],
    "(": ["...#.", "..#..", ".#...", ".#...", ".#...", "..#..", "...#."],
    ")": [".#...", "..#..", "...#.", "...#.", "...#.", "..#..", ".#..."],
    "[": [".###.", ".#...", ".#...", ".#...", ".#...", ".#...", ".###."],
    "]": [".###.", "...#.", "...#.", "...#.", "...#.", "...#.", ".###."],
    "_": [".....", ".....", ".....", ".....", ".....", ".....", "#####"],
    ">": [".#...", "..#..", "...#.", "....#", "...#.", "..#..", ".#..."],
    "<": ["...#.", "..#..", ".#...", "#....", ".#...", "..#..", "...#."],
    "*": [".....", "#.#.#", ".###.", "#####", ".###.", "#.#.#", "....."],
    "|": ["..#..", "..#..", "..#..", "..#..", "..#..", "..#..", "..#.."],
    "%": ["##..#", "##.#.", "..#..", ".#...", ".#.##", "#..##", "....."],
    "@": [".###.", "#...#", "#.###", "#.#.#", "#.###", "#....", ".###."],
    "&": [".##..", "#..#.", ".##..", ".###.", "#..#.", "#..#.", ".##.#"],
}


class Canvas:
    """Minimal pure-stdlib RGB canvas with PNG export (zlib + struct)."""

    def __init__(self, width: int, height: int, bg: Tuple[int, int, int] = (255, 255, 255)) -> None:
        self.w = width
        self.h = height
        self.buf = bytearray(bytes(bg) * (width * height))

    def set_px(self, x: int, y: int, col: Tuple[int, int, int]) -> None:
        if 0 <= x < self.w and 0 <= y < self.h:
            idx = (y * self.w + x) * 3
            self.buf[idx] = col[0]
            self.buf[idx + 1] = col[1]
            self.buf[idx + 2] = col[2]

    def fill_rect(self, x0: int, y0: int, x1: int, y1: int, col: Tuple[int, int, int]) -> None:
        xa, xb = max(0, min(x0, x1)), min(self.w, max(x0, x1))
        ya, yb = max(0, min(y0, y1)), min(self.h, max(y0, y1))
        if xa >= xb or ya >= yb:
            return
        row = bytes(col) * (xb - xa)
        for y in range(ya, yb):
            idx = (y * self.w + xa) * 3
            self.buf[idx : idx + len(row)] = row

    def stroke_rect(self, x0: int, y0: int, x1: int, y1: int, col: Tuple[int, int, int], lw: int = 1) -> None:
        self.fill_rect(x0, y0, x1, y0 + lw, col)
        self.fill_rect(x0, y1 - lw, x1, y1, col)
        self.fill_rect(x0, y0, x0 + lw, y1, col)
        self.fill_rect(x1 - lw, y0, x1, y1, col)

    def draw_line(self, x0: int, y0: int, x1: int, y1: int, col: Tuple[int, int, int], lw: int = 1) -> None:
        dx = abs(x1 - x0)
        dy = abs(y1 - y0)
        steps = max(1, dx, dy)
        r = lw // 2
        for s in range(steps + 1):
            x = int(round(x0 + (x1 - x0) * s / steps))
            y = int(round(y0 + (y1 - y0) * s / steps))
            if r == 0:
                self.set_px(x, y, col)
            else:
                self.fill_rect(x - r, y - r, x + r + 1, y + r + 1, col)

    def draw_text(
        self, x: int, y: int, text: str, col: Tuple[int, int, int] = (20, 24, 32), scale: int = 1
    ) -> None:
        cx = x
        for ch in text.upper():
            glyph = _FONT_5X7.get(ch, _FONT_5X7[" "])
            for gy, row in enumerate(glyph):
                for gx, bit in enumerate(row):
                    if bit == "#":
                        if scale == 1:
                            self.set_px(cx + gx, y + gy, col)
                        else:
                            self.fill_rect(
                                cx + gx * scale,
                                y + gy * scale,
                                cx + (gx + 1) * scale,
                                y + (gy + 1) * scale,
                                col,
                            )
            cx += 6 * scale

    def text_width(self, text: str, scale: int = 1) -> int:
        return max(0, len(text) * 6 * scale - scale)

    def to_png_bytes(self) -> bytes:
        def chunk(tag: bytes, data: bytes) -> bytes:
            return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", zlib.crc32(tag + data) & 0xFFFFFFFF)

        raw_rows = bytearray()
        stride = self.w * 3
        for y in range(self.h):
            raw_rows.append(0)  # filter type 0 (None)
            raw_rows.extend(self.buf[y * stride : (y + 1) * stride])
        ihdr = struct.pack(">IIBBBBB", self.w, self.h, 8, 2, 0, 0, 0)
        idat = zlib.compress(bytes(raw_rows), level=6)
        return b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", ihdr) + chunk(b"IDAT", idat) + chunk(b"IEND", b"")

    def save_png(self, path: Path) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(self.to_png_bytes())


_INST_COLORS: Dict[str, Tuple[int, int, int]] = {
    "TESS_archival": (18, 128, 122),
    "TESS_ETV": (196, 122, 16),
    "Gaia_DR4": (106, 61, 154),
    "HighRes_RV": (194, 42, 48),
    "VLTI_CHARA": (32, 92, 176),
}


def render_fig1_decision_trees(
    res_206: Dict[str, Any],
    res_331: Dict[str, Any],
    meta_206: Dict[str, Any],
    meta_331: Dict[str, Any],
    skyplane_thm: Dict[str, Any],
    out_path: Path,
) -> None:
    """Figure 1: Exact PA-MSR Adaptive Decision Trees & Seasonal Observability Timelines (v1.0.0)."""
    W, H = 1360, 860
    c = Canvas(W, H, (250, 251, 253))
    c.fill_rect(0, 0, W, 56, (22, 34, 56))
    c.draw_text(20, 14, "PA-MSR FOLLOW-UP TREES (V1.0.0)", (255, 255, 255), scale=2)
    c.draw_text(
        20,
        36,
        "ZERO SYNTHETIC CHANNELS | UNIQUE EPOCHS | TIC 206461624 (RV+DR4) & TIC 331133895 (2X TESS DRIFT+ETV)",
        (190, 210, 235),
        scale=1,
    )

    # Legend strip
    lx = 820
    for inst, col in _INST_COLORS.items():
        c.fill_rect(lx, 34, lx + 10, 46, col)
        c.draw_text(lx + 14, 36, inst.replace("_", " "), (235, 240, 248), scale=1)
        lx += 106

    def draw_tree_panel(
        tree: Dict[str, Any], x0: int, y0: int, x1: int, y1: int, title: str, subtitle: str
    ) -> None:
        c.fill_rect(x0, y0, x1, y1, (255, 255, 255))
        c.stroke_rect(x0, y0, x1, y1, (200, 208, 220), 2)
        c.draw_text(x0 + 12, y0 + 10, title, (22, 34, 56), scale=2)
        c.draw_text(x0 + 12, y0 + 30, subtitle, (80, 92, 110), scale=1)

        # Deterministic in-order leaf-slot layout (guarantees zero horizontal overlap for arbitrary trees)
        def tree_depth(nd: Dict[str, Any]) -> int:
            if nd["type"] == "leaf":
                return 0
            return 1 + max(tree_depth(nd["branch_0"]), tree_depth(nd["branch_1"]))

        def count_leaves(nd: Dict[str, Any]) -> int:
            if nd["type"] == "leaf":
                return 1
            return count_leaves(nd["branch_0"]) + count_leaves(nd["branch_1"])

        max_d = max(1, tree_depth(tree))
        n_leaves = max(1, count_leaves(tree))
        top_y = y0 + 68
        bot_y = y1 - 30
        dy = (bot_y - top_y) // max_d
        pad_x = 46
        leaf_xs = [
            int(round((x0 + pad_x) + (x1 - x0 - 2 * pad_x) * (i + 0.5) / n_leaves))
            for i in range(n_leaves)
        ]
        leaf_ptr = [0]
        node_pos: Dict[int, Tuple[int, int]] = {}

        def assign_pos(nd: Dict[str, Any], depth: int) -> int:
            ny = top_y + depth * dy
            if nd["type"] == "leaf":
                nx = leaf_xs[leaf_ptr[0]]
                leaf_ptr[0] += 1
                node_pos[id(nd)] = (nx, ny)
                return nx
            lx_c = assign_pos(nd["branch_0"], depth + 1)
            rx_c = assign_pos(nd["branch_1"], depth + 1)
            nx = (lx_c + rx_c) // 2
            node_pos[id(nd)] = (nx, ny)
            return nx

        assign_pos(tree, 0)

        # Pass 1: draw all edges before boxes so boxes always sit cleanly on top
        def draw_edges(nd: Dict[str, Any]) -> None:
            if nd["type"] != "split":
                return
            nx, ny = node_pos[id(nd)]
            lx_c, ly_c = node_pos[id(nd["branch_0"])]
            rx_c, ry_c = node_pos[id(nd["branch_1"])]
            c.draw_line(nx, ny + 16, lx_c, ly_c - 12, (70, 90, 120), 2)
            c.draw_line(nx, ny + 16, rx_c, ry_c - 12, (70, 90, 120), 2)
            c.draw_text((nx + lx_c) // 2 - 14, (ny + ly_c) // 2 - 4, "<THR", (60, 80, 110), 1)
            c.draw_text((nx + rx_c) // 2 + 4, (ny + ry_c) // 2 - 4, ">=THR", (60, 80, 110), 1)
            draw_edges(nd["branch_0"])
            draw_edges(nd["branch_1"])

        short_map = {
            "C1_cessation_pro_P23p6": "C1_PRO_23.6",
            "C2_cessation_ret_P23p6": "C2_RET_23.6",
            "C3_cessation_halfP_11p8": "C3_P/2_11.8",
            "C4_gaia_eb_artifact_sb1": "C4_SB1_ART",
            "C5_substellar_or_low_K_inner": "C5_LOWK_SB1",
            "C6_bg_contaminant_artifact": "C6_BG_ART",
            "L1_lum_MS_copl_diluted": "L1_MS_COPL",
            "L2_lum_MS_incl_zlk": "L2_MS_ZLK",
            "L3_lum_subgiant_high_dil": "L3_SUBGNT",
            "L4_lum_MS_ret": "L4_MS_RET",
            "D1_dark_WD_copl": "D1_WD_COPL",
            "D2_dark_NS_high_q": "D2_NS_HIQ",
            "D3_dark_WD_ret": "D3_WD_RET",
        }

        short_probe_map = {
            "TESS_depth_drift_sign": "TESS_DRIFT_SIGN",
            "TESS_depth_drift_zlk_mag": "TESS_DRIFT_ZLK",
            "RV_dt5p91d_quad23p6": "RV_DT5.9D_Q23.6",
            "RV_dt2p95d_quad11p8": "RV_DT3.0D_Q11.8",
            "RV_out_peri02_SB3": "RV_PERI02_SB3",
            "RV_out_peri_tot": "RV_PERI04_TOT",
            "ETV_outer_quad1": "ETV_OUTER_Q1",
        }

        # Pass 2: draw all boxes on top
        def draw_boxes(nd: Dict[str, Any]) -> None:
            nx, ny = node_pos[id(nd)]
            if nd["type"] == "split":
                draw_boxes(nd["branch_0"])
                draw_boxes(nd["branch_1"])
                col = _INST_COLORS.get(nd["instrument"], (50, 70, 100))
                lbl1 = short_probe_map.get(nd["epoch_id"], nd["epoch_id"][:17])
                lbl2 = f"C={nd['cost']} PHI={nd['phase_out']:.2f}"
                bw = max(104, min(124, max(c.text_width(lbl1, 1), c.text_width(lbl2, 1)) + 10))
                c.fill_rect(nx - bw // 2, ny - 16, nx + bw // 2, ny + 16, col)
                c.stroke_rect(nx - bw // 2, ny - 16, nx + bw // 2, ny + 16, (20, 28, 40), 1)
                c.draw_text(nx - c.text_width(lbl1, 1) // 2, ny - 10, lbl1, (255, 255, 255), 1)
                c.draw_text(nx - c.text_width(lbl2, 1) // 2, ny + 2, lbl2, (230, 240, 250), 1)
            else:
                raw_lbl = nd["models"][0]
                lbl = short_map.get(raw_lbl, raw_lbl[:11])
                bw = max(66, min(80, c.text_width(lbl, 1) + 8))
                c.fill_rect(nx - bw // 2, ny - 11, nx + bw // 2, ny + 11, (232, 244, 236))
                c.stroke_rect(nx - bw // 2, ny - 11, nx + bw // 2, ny + 11, (34, 120, 68), 2)
                c.draw_text(nx - c.text_width(lbl, 1) // 2, ny - 3, lbl, (20, 72, 40), 1)

        draw_edges(tree)
        draw_boxes(tree)

    def draw_obs_panel(
        meta: Dict[str, Any], res: Dict[str, Any], x0: int, y0: int, x1: int, y1: int, title: str
    ) -> None:
        c.fill_rect(x0, y0, x1, y1, (255, 255, 255))
        c.stroke_rect(x0, y0, x1, y1, (200, 208, 220), 2)
        c.draw_text(x0 + 12, y0 + 10, title, (22, 34, 56), scale=2)
        qiv = meta["inversion"]["q_out_spec_iv_4dp"]
        find_raw = meta.get("tess_real_sky_r2_finding", {}).get("status", "")
        find_short = (
            "NO TESS ECLIPSE (5 SECTORS)"
            if "NO_CONFIRMED" in find_raw
            else "34 ECLIPSES + 25-28M ETV"
        )
        sub = f"P_OUT={meta['P_out']:.2f}D P_IN={meta['P_in']:.3f}D Q=[{qiv[0]:.4f},{qiv[1]:.4f}] | {find_short}"
        c.draw_text(x0 + 12, y0 + 30, sub[:104], (80, 92, 110), scale=1)

        # 12-month solar elongation & dark-time observability bars
        months = ["JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC"]
        opt_set = {m.upper() for m in meta["observability"]["optimal_months"]}
        el_map = {k.upper(): v for k, v in meta["observability"]["month_solar_elongation_deg"].items()}

        gx0, gy0, gx1, gy1 = x0 + 48, y0 + 62, x1 - 24, y0 + 188
        c.stroke_rect(gx0, gy0, gx1, gy1, (160, 170, 185), 1)
        c.draw_text(gx0, gy0 - 12, "SOLAR ELONGATION (DEG) & OPTIMAL DARK WINDOW (>=75 DEG)", (50, 60, 75), 1)
        # 75 deg threshold dashed line
        y75 = gy1 - int((75.0 / 180.0) * (gy1 - gy0))
        for xx in range(gx0, gx1, 8):
            c.draw_line(xx, y75, min(gx1, xx + 4), y75, (190, 60, 60), 1)
        c.draw_text(gx0 - 30, y75 - 3, "75D", (190, 60, 60), 1)

        bw = (gx1 - gx0) // 12
        for idx, m in enumerate(months):
            el = el_map[m]
            bh = int((el / 180.0) * (gy1 - gy0))
            bx0 = gx0 + idx * bw + 4
            bx1 = gx0 + (idx + 1) * bw - 4
            col = (36, 130, 190) if m in opt_set else (205, 212, 222)
            c.fill_rect(bx0, gy1 - bh, bx1, gy1, col)
            c.draw_text(bx0 + 2, gy1 + 5, m, (35, 45, 60), 1)

        # Scheduled non-adaptive & adaptive summary strip
        sy = y0 + 216
        c.draw_text(x0 + 16, sy, "OPTIMAL SCHEDULE SUMMARY (PA-MSR EXACT):", (22, 34, 56), 1)
        adp_e = res["adaptive_min_epochs"]
        adp_c = res["adaptive_min_cost"]
        fix_s = res["nonadaptive_exact"]
        short_p = {
            "TESS_depth_drift_sign": "DRIFT_SIGN",
            "TESS_depth_drift_zlk_mag": "DRIFT_ZLK",
            "ETV_outer_quad1": "ETV_Q1",
            "GAIA_DR4_da": "DR4_DA",
        }
        fixed_str = ", ".join(short_p.get(p, p) for p in fix_s["min_epochs_probes"][:4])
        lines = [
            f"ADAPTIVE MIN-EPOCHS : B*={adp_e['worst_epochs']} (EXP={adp_e['expected_epochs']:.2f}), COST={adp_e['worst_cost']}",
            f"ADAPTIVE MIN-COST   : COST*={adp_c['worst_cost']} (EXP={adp_c['expected_cost']:.2f}), EPOCHS={adp_c['worst_epochs']}",
            f"NON-ADAPTIVE EXACT  : B*={fix_s['min_epochs']} (COST={fix_s['min_epochs_cost']}), MIN-COST={fix_s['min_cost']}",
            f"TESS SECTORS ARCHIV : {meta['tess'].get('sectors', [])} (N={meta['tess'].get('n_fits', 0)} FITS)",
            (
                f"PURE OMEGA_IN THM   : RV+DR4 CHI={skyplane_thm['part_A_impossibility_RV_GaiaDR4_TESS']['chi_G_pair']} IMPOSS -> VLTI CHI={skyplane_thm['part_B_instrument_upgrade_VLTI_CHARA']['chi_G_pair_after']} (C=5)"
                if "NO_CONFIRMED" in find_raw
                else f"FIXED EPOCH PROBES  : {fixed_str}"
            ),
        ]
        for li, line in enumerate(lines):
            c.draw_text(x0 + 16, sy + 18 + li * 16, line[:86], (45, 55, 72), 1)

        # Orbital phase dots for candidate vs chosen epochs
        py = y1 - 36
        c.draw_line(x0 + 40, py, x1 - 30, py, (120, 130, 145), 2)
        c.draw_text(x0 + 12, py - 18, "OUTER PHASE (0..1) SCHEDULED EPOCHS:", (50, 60, 75), 1)
        chosen_ids = {s["epoch_id"] for s in fix_s.get("min_epochs_schedule", [])}
        for ep in res["forward_observables_table"]:
            px = x0 + 40 + int(ep["phase_out"] * (x1 - x0 - 70))
            col = _INST_COLORS.get(ep["instrument"], (80, 80, 80))
            sz = 6 if ep["epoch_id"] in chosen_ids else 3
            c.fill_rect(px - sz, py - sz, px + sz, py + sz, col)
            if ep["epoch_id"] in chosen_ids:
                c.stroke_rect(px - sz - 1, py - sz - 1, px + sz + 1, py + sz + 1, (15, 20, 30), 1)

    draw_tree_panel(
        res_206["adaptive_min_cost"]["tree"],
        16,
        68,
        690,
        452,
        "A. TIC 206461624 POST-TESS (NO ECLIPSE)",
        f"CESSATION VS ARTIFACT | COST*={res_206['adaptive_min_cost']['worst_cost']} B*={res_206['adaptive_min_epochs']['worst_epochs']} VS FIX={res_206['nonadaptive_exact']['min_epochs']}",
    )
    draw_obs_panel(meta_206, res_206, 704, 68, W - 16, 452, "B. TIC 206461624: RV + DR4 SCHEDULE")

    draw_tree_panel(
        res_331["adaptive_min_cost"]["tree"],
        16,
        466,
        690,
        H - 16,
        "C. TIC 331133895 POST-TESS (P=4.967D)",
        f"25-28M ETV: LUM SB3 VS DARK WD/NS | COST*={res_331['adaptive_min_cost']['worst_cost']} B*={res_331['adaptive_min_epochs']['worst_epochs']} VS FIX={res_331['nonadaptive_exact']['min_epochs']}",
    )
    draw_obs_panel(meta_331, res_331, 704, 466, W - 16, H - 16, "D. TIC 331133895: 34 ECLIPSES + ETV")

    c.save_png(out_path)


def render_fig2_oed_and_snr_cliff(
    res_206: Dict[str, Any],
    res_331: Dict[str, Any],
    snr_sweeps: Dict[str, Any],
    skyplane_thm: Dict[str, Any],
    out_path: Path,
) -> None:
    """Figure 2: Head-to-Head OED Baselines Comparison + Resolvability/Impossibility SNR Cliff Heatmaps."""
    W, H = 1360, 860
    c = Canvas(W, H, (250, 251, 253))
    c.fill_rect(0, 0, W, 56, (22, 34, 56))
    c.draw_text(20, 14, "OED BASELINES, SNR CLIFFS & OMEGA_IN RESULT (V1.0.0)", (255, 255, 255), scale=2)
    c.draw_text(
        20,
        36,
        f"GENUINE PROBES ONLY | PURE OMEGA_IN: RV+DR4 CHI={skyplane_thm['part_A_impossibility_RV_GaiaDR4_TESS']['chi_G_pair']} (IMPOSS) -> VLTI/CHARA CHI={skyplane_thm['part_B_instrument_upgrade_VLTI_CHARA']['chi_G_pair_after']} ({skyplane_thm['part_B_instrument_upgrade_VLTI_CHARA']['gap_sigma']:.1f} SIGMA, COST=5)",
        (190, 210, 235),
        scale=1,
    )

    def draw_oed_bars(res: Dict[str, Any], x0: int, y0: int, x1: int, y1: int, title: str) -> None:
        c.fill_rect(x0, y0, x1, y1, (255, 255, 255))
        c.stroke_rect(x0, y0, x1, y1, (200, 208, 220), 2)
        c.draw_text(x0 + 12, y0 + 10, title, (22, 34, 56), scale=2)
        comp = res["oed_comparison"]
        methods = [
            ("PA-MSR ADP", comp["PA_MSR_Exact_Adaptive_MinCost"]["worst_epochs"], comp["PA_MSR_Exact_Adaptive_MinCost"]["worst_cost"], (24, 132, 92)),
            ("PA-MSR FIX", comp["PA_MSR_Exact_NonAdaptive"]["worst_epochs"], comp["PA_MSR_Exact_NonAdaptive"]["min_weighted_cost"], (36, 110, 178)),
            ("GREEDY MI", comp["Greedy_Bayesian_MI_Adaptive"]["worst_epochs"], comp["Greedy_Bayesian_MI_Adaptive"]["worst_cost"], (210, 130, 24)),
            ("D-OPT FIM", comp["D_Optimal_Fisher"]["epochs_to_full_resolution"] or 10, comp["D_Optimal_Fisher"]["cost_to_full_resolution"] or 24, (132, 68, 168)),
            ("UNIFORM", comp["Uniform_Phase_Cadence"]["epochs_to_full_resolution"] or 10, comp["Uniform_Phase_Cadence"]["cost_to_full_resolution"] or 24, (120, 130, 145)),
            ("RAND MED", comp["Random_Phase_Cadence"]["epochs_median"] or 10, comp["Random_Phase_Cadence"]["cost_median"] or 24, (186, 60, 62)),
        ]
        max_ep_v = max(10, max(m[1] for m in methods) + 2)
        max_cost_v = max(24, ((max(m[2] for m in methods) + 7) // 4) * 4)
        mid_x = (x0 + x1) // 2
        for sub_idx, (sx0, sx1, metric_idx, subtitle, max_v) in enumerate([
            (x0 + 38, mid_x - 16, 1, "WORST-CASE EPOCHS (LOWER=BETTER)", max_ep_v),
            (mid_x + 38, x1 - 16, 2, "WEIGHTED COST (TESS=1,DR4=2,RV=3)", max_cost_v),
        ]):
            sy0, sy1 = y0 + 54, y1 - 44
            c.stroke_rect(sx0, sy0, sx1, sy1, (165, 175, 190), 1)
            c.draw_text(sx0, sy0 - 14, subtitle, (45, 58, 76), 1)
            # Horizontal gridlines
            for tick in range(0, max_v + 1, max(1, max_v // 4)):
                ty = sy1 - int((tick / max_v) * (sy1 - sy0))
                c.draw_line(sx0, ty, sx1, ty, (232, 236, 242), 1)
                c.draw_text(sx0 - 24, ty - 3, str(tick), (70, 80, 95), 1)

            n_m = len(methods)
            slot = (sx1 - sx0) // n_m
            for mi, (mlbl, ep_v, cost_v, col) in enumerate(methods):
                val = ep_v if metric_idx == 1 else cost_v
                bh = min(sy1 - sy0, int((val / max_v) * (sy1 - sy0)))
                bx0 = sx0 + mi * slot + 6
                bx1 = sx0 + (mi + 1) * slot - 6
                c.fill_rect(bx0, sy1 - bh, bx1, sy1, col)
                c.stroke_rect(bx0, sy1 - bh, bx1, sy1, (30, 38, 48), 1)
                c.draw_text((bx0 + bx1) // 2 - 6, sy1 - bh - 12, str(val), (20, 28, 38), 1)
                # Two-line compact label
                parts = mlbl.split(" ")
                c.draw_text(bx0 - 2, sy1 + 6, parts[0][:7], (35, 45, 60), 1)
                if len(parts) > 1:
                    c.draw_text(bx0 - 2, sy1 + 16, parts[1][:7], (35, 45, 60), 1)

    def draw_snr_heatmap(tname: str, x0: int, y0: int, x1: int, y1: int, title: str) -> None:
        c.fill_rect(x0, y0, x1, y1, (255, 255, 255))
        c.stroke_rect(x0, y0, x1, y1, (200, 208, 220), 2)
        c.draw_text(x0 + 12, y0 + 10, title, (22, 34, 56), scale=2)
        tsw = snr_sweeps["targets"][tname]
        is_rv_ast = tsw.get("grid_2d_kind") == "RV_x_AST"
        if is_rv_ast:
            sub_h = "B*_ADAPT (GREEN/BLUE) OR IMPOSS CHI>1 (RED); NO TESS ETV -> RV X GAIA DR4 AST"
            grid = tsw["grid_2d_rv_x_ast"]
        else:
            sub_h = "B*_ADAPT (GREEN/BLUE) OR IMPOSS CHI>1 (RED); P_IN=4.967D, SIGMA_AST=0.5 MAS"
            grid = tsw["grid_2d_rv_x_etv_at_ast0p5"]
        c.draw_text(x0 + 12, y0 + 30, sub_h, (80, 92, 110), 1)
        nrows = len(grid)
        ncols = len(grid[0]) if nrows else 0
        gx0, gy0, gx1, gy1 = x0 + 100, y0 + 58, x1 - 24, y1 - 46
        cw = (gx1 - gx0) // max(1, ncols)
        ch = (gy1 - gy0) // max(1, nrows)

        for r in range(nrows):
            if is_rv_ast:
                s_y = grid[r][0]["sigma_AST"]
                ylbl = f"AST={s_y:g}MAS"
            else:
                s_y = grid[r][0]["sigma_ETV"]
                ylbl = f"ETV={s_y:g}M"
            c.draw_text(x0 + 12, gy0 + r * ch + ch // 2 - 4, ylbl, (35, 45, 60), 1)
            for col_i in range(ncols):
                cell = grid[r][col_i]
                cx0 = gx0 + col_i * cw
                cy0 = gy0 + r * ch
                cx1 = cx0 + cw - 2
                cy1 = cy0 + ch - 2
                if not cell["resolvable"]:
                    bg = (196, 44, 52)
                    txt1 = f"IMPOSS"
                    txt2 = f"CHI={cell['chi_G_pair']}"
                    fg = (255, 255, 255)
                else:
                    b_adp = cell["b_adapt"]
                    if b_adp <= 3:
                        bg = (34, 148, 102)
                    elif b_adp == 4:
                        bg = (52, 128, 184)
                    else:
                        bg = (212, 148, 40)
                    txt1 = f"B*={b_adp}"
                    txt2 = f"C={cell['cost_adapt']}"
                    fg = (255, 255, 255)
                c.fill_rect(cx0, cy0, cx1, cy1, bg)
                c.stroke_rect(cx0, cy0, cx1, cy1, (245, 247, 250), 1)
                c.draw_text(cx0 + (cw - c.text_width(txt1, 1)) // 2, cy0 + ch // 2 - 9, txt1, fg, 1)
                c.draw_text(cx0 + (cw - c.text_width(txt2, 1)) // 2, cy0 + ch // 2 + 3, txt2, fg, 1)
                if r == nrows - 1:
                    s_rv = cell["sigma_RV"]
                    rlbl = f"RV={s_rv:g}"
                    c.draw_text(cx0 + (cw - c.text_width(rlbl, 1)) // 2, gy0 + nrows * ch + 10, rlbl, (35, 45, 60), 1)
        c.draw_text((gx0 + gx1) // 2 - 90, y1 - 18, "SIGMA_RV NOISE FLOOR (KM/S)", (45, 55, 70), 1)

    draw_oed_bars(res_206, 16, 68, W // 2 - 6, 444, "A. TIC 206461624 POST-TESS: OED")
    draw_oed_bars(res_331, W // 2 + 6, 68, W - 16, 444, "B. TIC 331133895 POST-TESS: OED")
    draw_snr_heatmap("TIC 206461624", 16, 458, W // 2 - 6, H - 16, "C. TIC 206461624: RV X AST CLIFF")
    draw_snr_heatmap("TIC 331133895", W // 2 + 6, 458, W - 16, H - 16, "D. TIC 331133895: RV X ETV CLIFF")

    c.save_png(out_path)


def render_report_html(
    report: Dict[str, Any], fig1_path: Path, fig2_path: Path, out_path: Path
) -> None:
    """Render standalone HTML dashboard embedding both PNGs via base64 and full quantitative tables."""
    b64_1 = base64.b64encode(fig1_path.read_bytes()).decode("ascii")
    b64_2 = base64.b64encode(fig2_path.read_bytes()).decode("ascii")
    pay = report["payload"]
    r206 = pay["primary_targets"]["TIC 206461624"]
    r331 = pay["primary_targets"]["TIC 331133895"]
    r871 = pay["secondary_targets"]["TIC 8716152"]
    arch = pay["archival_pre_tess_baseline_comparison"]
    jc = pay["joint_two_target_campaign"]
    ctrls = pay["controls"]["controls"]

    def oed_rows(res: Dict[str, Any]) -> str:
        comp = res["oed_comparison"]
        rows = [
            ("PA-MSR Exact Adaptive (Min-Epochs)", comp["PA_MSR_Exact_Adaptive_MinEpochs"]["worst_epochs"], comp["PA_MSR_Exact_Adaptive_MinEpochs"]["expected_epochs"], comp["PA_MSR_Exact_Adaptive_MinEpochs"]["worst_cost"]),
            ("PA-MSR Exact Adaptive (Min-Cost)", comp["PA_MSR_Exact_Adaptive_MinCost"]["worst_epochs"], comp["PA_MSR_Exact_Adaptive_MinCost"]["expected_epochs"], comp["PA_MSR_Exact_Adaptive_MinCost"]["worst_cost"]),
            ("PA-MSR Exact Non-Adaptive", comp["PA_MSR_Exact_NonAdaptive"]["worst_epochs"], comp["PA_MSR_Exact_NonAdaptive"]["expected_epochs"], comp["PA_MSR_Exact_NonAdaptive"]["min_weighted_cost"]),
            ("Greedy Bayesian MI (Adaptive)", comp["Greedy_Bayesian_MI_Adaptive"]["worst_epochs"], comp["Greedy_Bayesian_MI_Adaptive"]["expected_epochs"], comp["Greedy_Bayesian_MI_Adaptive"]["worst_cost"]),
            ("Greedy Bayesian MI (Non-Adaptive)", comp["Greedy_Bayesian_MI_NonAdaptive"]["epochs"], comp["Greedy_Bayesian_MI_NonAdaptive"]["epochs"], comp["Greedy_Bayesian_MI_NonAdaptive"]["cost"]),
            ("Bayesian D-Optimal FIM (Chaloner & Verdinelli)", comp["D_Optimal_Fisher"]["epochs_to_full_resolution"], comp["D_Optimal_Fisher"]["epochs_to_full_resolution"], comp["D_Optimal_Fisher"]["cost_to_full_resolution"]),
            ("Uniform Phase Cadence", comp["Uniform_Phase_Cadence"]["epochs_to_full_resolution"], comp["Uniform_Phase_Cadence"]["epochs_to_full_resolution"], comp["Uniform_Phase_Cadence"]["cost_to_full_resolution"]),
            ("Random Phase Cadence (N=200 median)", comp["Random_Phase_Cadence"]["epochs_median"], comp["Random_Phase_Cadence"]["epochs_mean"], comp["Random_Phase_Cadence"]["cost_median"]),
        ]
        return "\n".join(
            f"<tr><td>{name}</td><td>{we}</td><td>{ee}</td><td>{wc}</td></tr>"
            for name, we, ee, wc in rows
        )

    diag_331_rows = "\n".join(
        f"<tr><td><code>{d['id']}</code></td><td>{d['P_in_d']:.4f} d</td><td>{d['M3_msun']:.2f} Msun</td>"
        f"<td>{d['K_in_kms']:.1f} km/s</td><td>{d['K_out_kms']:.1f} km/s</td><td>{d['a_phot_mas']:.3f} mas</td>"
        f"<td>{d['etv_ptp_min']:.1f} min (RMS {d['etv_rms_min']:.2f} min)</td></tr>"
        for d in r331.get("model_physics_diagnostics", [])
    )

    arch_206 = arch["TIC 206461624_pre_tess_gaia_only"]
    shift_206 = arch["followup_shift_summary"]["TIC 206461624"]
    shift_331 = arch["followup_shift_summary"]["TIC 331133895"]
    thm = pay["tic206461624_skyplane_orientation_resolvability"]
    thm_phys = thm["physical_setup"]
    thm_a = thm["part_A_impossibility_RV_GaiaDR4_TESS"]
    thm_b = thm["part_B_instrument_upgrade_VLTI_CHARA"]

    thm_res_rows = "\n".join(
        f"<tr><td><code>{r['epoch_id']}</code></td><td>{r['instrument']}</td><td><code>{r['channel']}</code></td>"
        f"<td>{r['sigma']}</td><td>{r['mu_pro']:.5f}</td><td>{r['mu_ret']:.5f}</td><td>{r['abs_diff']:.5f}</td><td>{r['sep_sigma']:.3f}&sigma;</td></tr>"
        for r in thm_a["per_epoch_residuals"]
    )

    ctrl_rows = "\n".join(
        f"<tr><td><code>{k}</code></td><td><b>{'PASS' if v.get('pass') else 'FAIL'}</b></td><td><code>{json.dumps(v, sort_keys=True)[:140]}</code></td></tr>"
        for k, v in sorted(ctrls.items())
    )

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>PA-MSR Exact Observation Scheduler Dashboard v1.0.0</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; margin: 24px auto; max-width: 1280px; color: #1b2430; background: #f8fafc; }}
  h1, h2, h3 {{ color: #162238; }}
  .card {{ background: #fff; border: 1px solid #d4dde8; border-radius: 8px; padding: 18px 22px; margin-bottom: 20px; }}
  table {{ border-collapse: collapse; width: 100%; font-size: 14px; margin-top: 10px; }}
  th, td {{ border: 1px solid #d4dde8; padding: 8px 10px; text-align: left; }}
  th {{ background: #eef3f9; }}
  img {{ max-width: 100%; border: 1px solid #d4dde8; border-radius: 6px; margin-top: 10px; }}
  .badge {{ display: inline-block; padding: 3px 10px; border-radius: 12px; font-weight: 700; font-size: 13px; background: #dff4e8; color: #145c34; }}
  .badge-red {{ display: inline-block; padding: 3px 10px; border-radius: 12px; font-weight: 700; font-size: 13px; background: #fde2e4; color: #9b1c24; }}
  code {{ background: #f1f5f9; padding: 1px 5px; border-radius: 4px; font-size: 12.5px; }}
</style>
</head>
<body>
<h1>PA-MSR Exact Minimum-Follow-Up Observation Scheduler — v1.0.0</h1>
<div class="card">
  <span class="badge">VERDICT: {report['verdict']}</span>
  &nbsp; <span class="badge">ZERO SYNTHETIC CHANNELS</span>
  &nbsp; <b>Schema:</b> <code>{report['schema']}</code>
  &nbsp; <b>Mode:</b> <code>{report['mode']}</code>
  &nbsp; <b>ISA:</b> <code>{report['arch']}</code>
  &nbsp; <b>Cross-ISA Digest:</b> <code>{report['cross_isa_digest']}</code>
</div>

<div class="card">
  <h2>0. Real-Sky MAST TESS r2 Empirical Findings &amp; Model Invariants</h2>
  <table>
    <tr><th>Target</th><th>Real-Sky MAST TESS State</th><th>Pre-TESS vs Post-TESS Schedule Shift (Zero Synthetic Channels)</th></tr>
    <tr>
      <td><b>TIC 206461624</b><br><code>Gaia DR3 6818802263675415680</code></td>
      <td><code>NO_CONFIRMED_ECLIPSE_IN_TESS</code> across 5 sectors (S1, S28, S68, S92, S95; 2018-2025, 2,581 d, 100% phase; lone S92 0.62% dip failed centroid at 29.2 sigma &amp; sat 0.18 d from sector end) vs Gaia DR3 0.303 mag EB (2014-2017).</td>
      <td>Pre-TESS root: <code>{shift_206['pre_tess_root_probe']}</code> (cost*={shift_206['pre_tess_min_cost_adapt']}) &rarr; Post-TESS root: <code>{shift_206['post_tess_root_probe']}</code> (cost*={shift_206['post_tess_min_cost_adapt']}). Resolved purely by <b>HighRes RV (SB2 + 6 d flip + outer-periastron SB3) + outer Gaia DR4 amplitude</b>; pure sky-plane <code>Omega_in</code> orientation proved impossible under RV+DR4+TESS and resolved by <b>VLTI/GRAVITY or CHARA</b> (Section 4).</td>
    </tr>
    <tr>
      <td><b>TIC 331133895</b><br><code>Gaia DR3 6725857595183953536</code></td>
      <td>True circular EB <b>P_in = 4.9673518 d</b> (= P_Gaia/2, P_out/P_in = 33.315; refuting Gaia 9.897 d alias &amp; spurious e_in &ge; 0.3310); 34 lockstep eclipses (17.59%/15.72%, S13/S66/S93/S104) + genuine <b>~25-28 min (RMS ~8.55 min) tertiary ETVs</b>; contratio = 0.7565 (16.07" neighbor TIC 331133916).</td>
      <td>Prograde vs retrograde &amp; ZLK magnitude separated strictly via two distinct-epoch genuine <b>TESS_depth_drift</b> baselines (<code>TESS_depth_drift_sign</code> S13-S104 + <code>TESS_depth_drift_zlk_mag</code> S130+) + TESS ETV + HighRes RV + outer Gaia DR4. <i>Physical caveat:</i> sign of <code>di_in/dt ~ sin(i_m)cos(i_m)sin(Delta_Omega)</code> assumes fixed <code>Delta_Omega</code> unless sky-plane node orientation is independently constrained.</td>
    </tr>
    <tr>
      <td><b>TIC 8716152</b><br><code>Gaia DR3 713937437065022464</code></td>
      <td>True eccentric EB <b>P_in = 10.090698 d</b> (&Delta;&phi; = 0.4867, P_out/P_in = 58.24), refuting Gaia 27.786 d alias.</td>
      <td>Updated PA-MSR schedule (4 eccentric models E1-E4): b*_adapt={r871['adaptive_min_epochs']['worst_epochs']}, cost*_adapt={r871['adaptive_min_cost']['worst_cost']}, b*_fixed={r871['nonadaptive_exact']['min_epochs']}, cost*_fixed={r871['nonadaptive_exact']['min_cost']}.</td>
    </tr>
    <tr>
      <td><b>TIC 208699271</b><br><code>Gaia DR3 5867571293757941632</code></td>
      <td>Eleanor-lite extreme upper spikes (<code>flux &gt; 5*med</code>) clipped ({pay['targets_meta']['TIC 208699271']['tess'].get('total_upper_spikes_clipped', 0)} points) before MAD precision calculation.</td>
      <td>Clean spike-clipped photometric precision stored in <code>targets_meta</code> (b*_adapt={pay['secondary_targets']['TIC 208699271']['adaptive_min_epochs']['worst_epochs']} == b*_fixed={pay['secondary_targets']['TIC 208699271']['nonadaptive_exact']['min_epochs']}).</td>
    </tr>
  </table>
</div>

<div class="card">
  <h2>1. Exact Adaptive Decision Trees &amp; Seasonal Observability Windows (Post-TESS r4, Strictly Unique Epochs)</h2>
  <img src="data:image/png;base64,{b64_1}" alt="Figure 1: PA-MSR Decision Trees and Observability (r4)">
</div>

<div class="card">
  <h2>2. Head-to-Head OED Baselines (Bayesian D-Optimal FIM) &amp; SNR Resolvability Cliff Certificates (Post-TESS r4)</h2>
  <img src="data:image/png;base64,{b64_2}" alt="Figure 2: OED Baselines and SNR Cliff Heatmaps (r4)">
</div>

<div class="card">
  <h2>3. Matched Head-to-Head OED Benchmark Tables (Post-TESS Real-Sky r4, Zero Synthetic Channels)</h2>
  <h3>TIC 206461624 Post-TESS (Eclipse Cessation vs Artifact: C1-C6; q_out in [0.3489, 0.6449])</h3>
  <table>
    <tr><th>Method</th><th>Worst-Case Epochs</th><th>Expected Epochs</th><th>Weighted Cost</th></tr>
    {oed_rows(r206)}
  </table>
  <h3>TIC 206461624 Archival Baseline Comparison (Pre-TESS Gaia-Only H1-H3)</h3>
  <table>
    <tr><th>Method</th><th>Worst-Case Epochs</th><th>Expected Epochs</th><th>Weighted Cost</th></tr>
    {oed_rows(arch_206)}
  </table>
  <h3>TIC 331133895 Post-TESS (P_in = 4.9673518 d, ~25-28 min ETVs: L1-L4 vs D1-D3; q_out in [0.8076, 2.2013])</h3>
  <table>
    <tr><th>Method</th><th>Worst-Case Epochs</th><th>Expected Epochs</th><th>Weighted Cost</th></tr>
    {oed_rows(r331)}
  </table>
  <h3>TIC 331133895 Forward-Model Physics Diagnostics (True P_in = 4.9673518 d &amp; ~25-28 min ETV Match)</h3>
  <table>
    <tr><th>Model</th><th>P_in</th><th>M_3</th><th>K_in</th><th>K_out</th><th>a_phot (Gaia a0=0.798 mas)</th><th>LTTE + Dyn ETV</th></tr>
    {diag_331_rows}
  </table>
</div>

<div class="card">
  <h2>4. Real-Sky PA-MSR Impossibility vs Instrument-Upgrade Theorem (TIC 206461624 Pure Sky-Plane &Omega;_in Orientation)</h2>
  <p>
    Matched-mass / matched-eccentricity non-eclipsing inner binary pair (<code>C1_pro_matched</code> <code>i_mut=50&deg;</code> vs <code>C2_ret_matched</code> <code>i_mut=130&deg;</code>; identical <code>P_in={thm_phys['P_in_d']:.4f} d</code>, <code>M12={thm_phys['M12_msun']} Msun</code>, <code>q_in={thm_phys['q_in']}</code>, <code>e_in={thm_phys['e_in']}</code>, <code>P_out={thm_phys['P_out_d']:.3f} d</code>, <code>q_out={thm_phys['q_out']}</code>, <code>l3={thm_phys['l3_frac']}</code>; angular inner separation <code>a_in={thm_phys['a_in_ang_mas']:.3f} mas</code> at <code>d={thm_phys['d_pc']:.1f} pc</code>, inner photocentre <code>a_phot_in={thm_phys['a_phot_in_mas']:.3f} mas</code>):
  </p>
  <p>
    <b>Part A (RV + Gaia DR4 + TESS):</b> <span class="badge-red">IMPOSSIBLE: chi(G_pair) = {thm_a['chi_G_pair']} &gt; 1</span>
    &nbsp; Even at <code>0.1 km/s</code> RV and <code>0.05 mas</code> Gaia DR4 precision across all {thm_a['n_epochs_tested']} epochs, <code>n_certified_3sigma_probes = {thm_a['n_certified_3sigma_probes']}</code> (max RV sep = <code>{thm_a['max_rv_sep_sigma_at_0p1kms']:.3f}&sigma;</code>, max Gaia DR4 sep = <code>{thm_a['max_ast_sep_sigma_at_0p05mas']:.3f}&sigma;</code>, edge-on <code>i_in=90&deg;</code> RV diff = <code>{thm_a['edgeon_i90_max_rv_diff_kms']:.6f} km/s</code>). Colliding witness: <code>{thm_a['colliding_witness_pair']}</code>.
  </p>
  <p>
    <b>Part B (+ Optical Interferometry VLTI/GRAVITY or CHARA, cost={thm_b['cost']}, &sigma;={thm_b['sigma_vis_mas']} mas):</b>
    <span class="badge">RESOLVABLE: chi(G_pair) {thm_b['chi_G_pair_before']} &rarr; {thm_b['chi_G_pair_after']}</span>
    &nbsp; Probe <code>{thm_b['added_epoch_id']}</code> yields <code>{thm_b['mu_pro_mas']:+.4f} mas</code> vs <code>{thm_b['mu_ret_mas']:+.4f} mas</code> (<b>{thm_b['gap_sigma']:.2f}&sigma;</b>), certifying <code>b*_adapt = b*_fixed = {thm_b['b_star_adapt']}</code>, <code>cost* = {thm_b['cost_star_adapt']}</code>.
  </p>
  <table>
    <tr><th>Part A Epoch</th><th>Instrument</th><th>Channel</th><th>&sigma;</th><th>&mu;(C1_pro)</th><th>&mu;(C2_ret)</th><th>|&Delta;&mu;|</th><th>Separation</th></tr>
    {thm_res_rows}
  </table>
</div>

<div class="card">
  <h2>5. Joint 2-Target Campaign (Regime A Local Product &amp; Regime C Shared Budget)</h2>
  <pre>{json.dumps(jc, indent=2, sort_keys=True)}</pre>
</div>

<div class="card">
  <h2>6. Mandatory Positive &amp; Negative Controls Scorecard</h2>
  <table>
    <tr><th>Control</th><th>Status</th><th>Verified Witness Summary</th></tr>
    {ctrl_rows}
  </table>
</div>
</body>
</html>
"""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html, encoding="utf-8")


# ---------------------------------------------------------------------------
# 10. CLI Entrypoint
# ---------------------------------------------------------------------------


def parse_kv_args(argv: Sequence[str]) -> Dict[str, str]:
    out: Dict[str, str] = {}
    for tok in argv:
        if "=" not in tok:
            raise ValueError(f"Expected key=val argument, got: {tok!r}")
        k, v = tok.split("=", 1)
        out[k] = v
    return out


def main(argv: Sequence[str]) -> int:
    t0 = time.monotonic()
    try:
        args = parse_kv_args(argv)
        mode = args.get("mode", "full")
        if mode not in ("full", "toy"):
            raise ValueError(f"Invalid mode: {mode!r}")
        full_mode = mode == "full"

        isa_actual = platform.machine()
        isa_expect = args.get("isa_expect")
        if isa_expect and isa_expect != isa_actual:
            raise RuntimeError(f"ISA mismatch: expected {isa_expect}, got {isa_actual}")

        in_cat = Path(args.get("in_cat", "inputs/gaia-catalogs-20261221.tar"))
        in_cat_sha = args.get(
            "in_cat_sha256",
            "7630ca0dfbd2cbe121d77898e321eee43eef426bd8f5391e3eb744b0a31e42c6",
        )
        in_tess = Path(args.get("in_tess", "inputs/tess-lightcurves-20261221.tar"))
        in_tess_sha = args.get(
            "in_tess_sha256",
            "82d0db13b2fb2464b3b02cbb4ba7cd0e153b4eff633bece32b513924ca9e19f6",
        )
        out_path = Path(args.get("out", "result.json"))
        visuals_dir = Path(args.get("visuals_dir", "visuals"))
        budget_s = float(args.get("budget_s", "360"))

        # Fail-closed pinned input verification
        cat_sha_actual = verify_pinned_file(in_cat, in_cat_sha, "Gaia catalog tarball")
        tess_sha_actual = verify_pinned_file(in_tess, in_tess_sha, "TESS light-curve tarball")

        # Load pinned real archival inputs
        gaia_data, tess_summary = load_pinned_inputs(in_cat, in_tess)

        # Part 1: Physical forward model, exact q_out brackets, & observability
        scenarios = build_target_scenarios(gaia_data, tess_summary)
        targets_meta = scenarios["targets_meta"]

        # Parts 2 & 3: Exact PA-MSR schedulers & head-to-head OED baselines (Real-Sky r2 Post-TESS)
        res_206 = analyze_single_target("TIC 206461624", scenarios["TIC 206461624"], full_mode=full_mode)
        res_331 = analyze_single_target("TIC 331133895", scenarios["TIC 331133895"], full_mode=full_mode)

        # Archival Pre-TESS (Gaia-only) Baseline Comparison showing exact follow-up shift
        arch_206_res = analyze_single_target(
            "TIC 206461624_pre_tess_gaia_only",
            scenarios["archival_pre_tess"]["TIC 206461624_pre_tess_gaia_only"],
            full_mode=False,
            n_random_seeds=(200 if full_mode else 40),
        )
        arch_331_res = analyze_single_target(
            "TIC 331133895_pre_tess_gaia_only",
            scenarios["archival_pre_tess"]["TIC 331133895_pre_tess_gaia_only"],
            full_mode=False,
            n_random_seeds=(200 if full_mode else 40),
        )
        archival_comparison = {
            "TIC 206461624_pre_tess_gaia_only": arch_206_res,
            "TIC 331133895_pre_tess_gaia_only": arch_331_res,
            "followup_shift_summary": {
                "TIC 206461624": {
                    "empirical_trigger": "NO_CONFIRMED_ECLIPSE_IN_TESS (S1/S28/S68/S92/S95, 2581 d, 100% phase)",
                    "pre_tess_root_probe": arch_206_res["adaptive_min_cost"]["tree"].get("probe_id"),
                    "post_tess_root_probe": res_206["adaptive_min_cost"]["tree"].get("probe_id"),
                    "pre_tess_min_epochs_adapt": arch_206_res["adaptive_min_epochs"]["worst_epochs"],
                    "post_tess_min_epochs_adapt": res_206["adaptive_min_epochs"]["worst_epochs"],
                    "pre_tess_min_cost_adapt": arch_206_res["adaptive_min_cost"]["worst_cost"],
                    "post_tess_min_cost_adapt": res_206["adaptive_min_cost"]["worst_cost"],
                    "pre_tess_fixed_probes": arch_206_res["nonadaptive_exact"]["min_cost_probes"],
                    "post_tess_fixed_probes": res_206["nonadaptive_exact"]["min_cost_probes"],
                    "instruments_retired": ["TESS_archival (eclipse depth/phase)", "TESS_ETV"],
                    "instruments_active": ["HighRes_RV (SB2 + 6 d cadence + outer reflex)", "Gaia_DR4"],
                },
                "TIC 331133895": {
                    "empirical_trigger": "True P_in = 4.9673518 d (= P_Gaia/2, circular) + 34 lockstep eclipses + ~25-28 min ETVs",
                    "pre_tess_P_in_d": targets_meta["TIC 331133895"]["P_in_gaia"],
                    "post_tess_P_in_d": targets_meta["TIC 331133895"]["P_in"],
                    "pre_tess_root_probe": arch_331_res["adaptive_min_cost"]["tree"].get("probe_id"),
                    "post_tess_root_probe": res_331["adaptive_min_cost"]["tree"].get("probe_id"),
                    "pre_tess_min_epochs_adapt": arch_331_res["adaptive_min_epochs"]["worst_epochs"],
                    "post_tess_min_epochs_adapt": res_331["adaptive_min_epochs"]["worst_epochs"],
                    "pre_tess_min_cost_adapt": arch_331_res["adaptive_min_cost"]["worst_cost"],
                    "post_tess_min_cost_adapt": res_331["adaptive_min_cost"]["worst_cost"],
                    "noise_false_positive_ruled_out_by_tess": True,
                },
            },
        }

        secondary_res: Dict[str, Any] = {}
        for sec_name, sec_scen in sorted(scenarios["secondary"].items()):
            secondary_res[sec_name] = analyze_single_target(
                sec_name, sec_scen, full_mode=False, n_random_seeds=40
            )

        # Joint 2-target campaign (Regime A + Regime C)
        joint_campaign = analyze_joint_two_target_campaign(
            res_206, res_331, scenarios["TIC 206461624"], scenarios["TIC 331133895"]
        )

        # Invariant 4: Real-Sky PA-MSR Non-Identifiability (RV+GaiaDR4+TESS) vs VLTI/CHARA Resolvability Theorem
        skyplane_theorem = analyze_tic206461624_skyplane_orientation_theorem(
            scenarios["TIC 206461624"], targets_meta["TIC 206461624"]
        )

        # Resolvability & impossibility SNR cliff sweeps
        snr_sweeps = run_snr_cliff_sweeps(
            scenarios["TIC 206461624"], scenarios["TIC 331133895"], full_mode=full_mode
        )

        # Part 4: Mandatory positive & negative controls (fail-closed)
        controls = run_all_controls(
            in_cat, cat_sha_actual, targets_meta, scenarios["TIC 206461624"], scenarios["TIC 331133895"]
        )

        wall_so_far = time.monotonic() - t0
        if wall_so_far > budget_s:
            raise RuntimeError(f"Exceeded budget_s={budget_s} (wall={wall_so_far:.2f}s)")

        # Deterministic payload (excludes wall_s and arch for bit-identical x86_64 == aarch64 digest)
        payload = {
            "schema": "followup_scheduler_v1",
            "package": "followup-scheduler-v1",
            "mode": mode,
            "no_synthetic_orbit_sense_channel_verified": scenarios["no_synthetic_orbit_sense_audit"]["no_synthetic_orbit_sense_channel_verified"],
            "unique_timestamps_verified": scenarios["timestamp_uniqueness_audit"]["unique_timestamps_verified"],
            "archival_pre_tess_331_gaia_period_verified": scenarios["archival_pre_tess_331_gaia_period_verified"],
            "borkovits_2015_parity_verified": scenarios["borkovits_2015_parity_audit"]["borkovits_2015_even_etv_parity_verified"],
            "quad_rv_prec_edgeon_even_parity_verified": scenarios["borkovits_2015_parity_audit"]["quad_rv_prec_edgeon_even_parity_verified"],
            "no_synthetic_orbit_sense_audit": scenarios["no_synthetic_orbit_sense_audit"],
            "timestamp_uniqueness_audit": scenarios["timestamp_uniqueness_audit"],
            "borkovits_2015_parity_audit": scenarios["borkovits_2015_parity_audit"],
            "inputs_sha256": {
                "gaia-catalogs-20261221.tar": cat_sha_actual,
                "tess-lightcurves-20261221.tar": tess_sha_actual,
            },
            "targets_meta": targets_meta,
            "primary_targets": {
                "TIC 206461624": res_206,
                "TIC 331133895": res_331,
            },
            "tic206461624_skyplane_orientation_resolvability": skyplane_theorem,
            "archival_pre_tess_baseline_comparison": archival_comparison,
            "secondary_targets": secondary_res,
            "joint_two_target_campaign": joint_campaign,
            "snr_cliff_sweeps": snr_sweeps,
            "controls": controls,
        }

        cross_isa_digest = sha256_bytes(canonical_json(payload).encode("utf-8"))
        wall_s = r6(time.monotonic() - t0)
        verdict = "PASS" if controls["all_passed"] else "FAIL"

        report = {
            "schema": "followup_scheduler_v1",
            "status": "COMPLETE",
            "complete": True,
            "verdict": verdict,
            "controls_all_passed": controls["all_passed"],
            "no_synthetic_orbit_sense_channel_verified": scenarios["no_synthetic_orbit_sense_audit"]["no_synthetic_orbit_sense_channel_verified"],
            "unique_timestamps_verified": scenarios["timestamp_uniqueness_audit"]["unique_timestamps_verified"],
            "borkovits_2015_parity_verified": scenarios["borkovits_2015_parity_audit"]["borkovits_2015_even_etv_parity_verified"],
            "quad_rv_prec_edgeon_even_parity_verified": scenarios["borkovits_2015_parity_audit"]["quad_rv_prec_edgeon_even_parity_verified"],
            "archival_pre_tess_331_gaia_period_verified": scenarios["archival_pre_tess_331_gaia_period_verified"],
            "mode": mode,
            "arch": isa_actual,
            "wall_s": wall_s,
            "cross_isa_digest": cross_isa_digest,
            "payload": payload,
        }

        # Part 5: Publication-grade pure-stdlib visuals
        visuals_dir.mkdir(parents=True, exist_ok=True)
        fig1_path = visuals_dir / "fig1_pamsr_decision_trees.png"
        fig2_path = visuals_dir / "fig2_oed_baselines_and_snr_cliff.png"
        html_path = visuals_dir / "report.html"
        render_fig1_decision_trees(
            res_206,
            res_331,
            targets_meta["TIC 206461624"],
            targets_meta["TIC 331133895"],
            skyplane_theorem,
            fig1_path,
        )
        render_fig2_oed_and_snr_cliff(res_206, res_331, snr_sweeps, skyplane_theorem, fig2_path)
        render_report_html(report, fig1_path, fig2_path, html_path)

        report["visuals"] = {
            "fig1_pamsr_decision_trees.png": sha256_file(fig1_path),
            "fig2_oed_baselines_and_snr_cliff.png": sha256_file(fig2_path),
            "report.html": sha256_file(html_path),
        }

        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(
            f"verdict={verdict} mode={mode} arch={isa_actual} wall_s={wall_s} "
            f"cross_isa_digest={cross_isa_digest}"
        )
        return 0 if verdict == "PASS" else 1
    except Exception as exc:
        print(f"FAIL: {type(exc).__name__}: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
