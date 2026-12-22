#!/usr/bin/env python3
"""Standard-library verifier for gaia-tess-compact-triples-pamsr v1.0.1 (fail-loud, no network, no analysis re-run).

Checks:
  1. Every file is listed in SHA256SUMS with a matching hash; no unlisted files, no bytecode caches,
     no CI workflow directory.
  2. data/PRE_REGISTERED_PREDICTION_TIC206461624.json has SHA-256 5180e16b...ffe, regenerating it from
     the prediction embedded in the verified photometry output reproduces the same bytes, and its
     Hypothesis B half-cycle return window for P_in = 23.635 d is [2025.7, 2049.5].
  3. Archived x86_64 and aarch64 receipts both PASS with exit code 0 and an identical cross-ISA digest,
     the public scripts match their listed SHA-256, and the cross-ISA digest recomputed from each
     distributed result file with the digest function of the public script equals the stored value.
  4. Every number listed in data/results/headline_values.json (the values quoted in the paper) is
     present at its JSON pointer in the distributed results.
  5. Six negative controls must be caught.

Only the digest helper functions are loaded from src/ (via the AST); no analysis code is executed.
"""

from __future__ import annotations

import ast
import hashlib
import json
import math
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
VERSION = "1.0.1"
DOI = "10.5281/zenodo.25516261"
CONCEPT_DOI = "10.5281/zenodo.25496926"
PRED_FILE = "data/PRE_REGISTERED_PREDICTION_TIC206461624.json"
PRED_SHA256 = "5180e16ba064a414151a2b9b6f6aa6cf37214b7391c4941946103700b5199ffe"
RETURN_WINDOW_23P6 = [2025.7, 2049.5]
EXECUTED_DIGEST = {
    "photometry": "14a86fd163b4e56b033be8eea904521c3d5a34695c05b612cc926d611601a768",
    "scheduler": "c49cc5789d8b0a0f3ccfdd79771afb40f17cbb708f3856660267defe0cff2578",
}
DIGEST_FUNCS = {"photometry": ("_quantize_for_digest", "compute_cross_isa_digest"),
                "scheduler": ("canonical_json", "sha256_bytes")}
SUMS_LINE = re.compile(r"^([0-9a-f]{64})  (\S.*)$")


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(p: Path) -> str:
    return sha256_bytes(p.read_bytes())


def load_json(rel: str):
    return json.loads((ROOT / rel).read_text(encoding="utf-8"))


def resolve(doc, pointer: str):
    cur = doc
    for part in pointer.strip("/").split("/"):
        cur = cur[int(part)] if isinstance(cur, list) else cur[part]
    return cur


def check_sums() -> list[str]:
    errs: list[str] = []
    sums = ROOT / "SHA256SUMS"
    if not sums.is_file():
        return ["missing SHA256SUMS"]
    listed: dict[str, str] = {}
    for n, line in enumerate(sums.read_text(encoding="utf-8").splitlines(), 1):
        m = SUMS_LINE.match(line)
        if not m:
            errs.append(f"SHA256SUMS line {n} malformed")
            continue
        listed[m.group(2)] = m.group(1)
    for rel, digest in listed.items():
        p = ROOT / rel
        if not p.is_file():
            errs.append(f"listed file missing: {rel}")
        elif sha256_file(p) != digest:
            errs.append(f"SHA-256 mismatch: {rel}")
    for p in sorted(ROOT.rglob("*")):
        rel = p.relative_to(ROOT).as_posix()
        if rel.startswith(".git/") or rel == ".git":
            continue
        if p.name == "__pycache__" or p.suffix in (".pyc", ".pyo"):
            errs.append(f"bytecode cache present: {rel}")
        if rel == ".github" or rel.startswith(".github/"):
            errs.append(f"CI directory present: {rel}")
        if p.is_file() and rel != "SHA256SUMS" and rel not in listed:
            errs.append(f"unlisted file: {rel}")
    return errs


def regenerate_prediction_bytes(pred: dict) -> bytes:
    return (json.dumps(pred, sort_keys=True, indent=2) + "\n").encode("utf-8")


def check_prediction(phot: dict) -> list[str]:
    errs: list[str] = []
    raw = (ROOT / PRED_FILE).read_bytes()
    if sha256_bytes(raw) != PRED_SHA256:
        errs.append("pre-registered prediction SHA-256 mismatch")
    pred = json.loads(raw)
    window = pred["prediction_set_B_nodal_precession_cessation"]["next_eclipse_return_window_half_cycle_yr_23p635d"]
    if window != RETURN_WINDOW_23P6:
        errs.append(f"Hypothesis B effective return window is {window}, expected {RETURN_WINDOW_23P6}")
    if pred["preregistered_utc"] != "2026-12-21T11:30:00Z":
        errs.append("pre-registration timestamp changed")
    embedded = phot["targets"]["TIC206461624"]["preregistered_prediction"]
    if sha256_bytes(regenerate_prediction_bytes(embedded)) != PRED_SHA256:
        errs.append("prediction regenerated from verified output does not reproduce the sealed bytes")
    if phot["preregistered_prediction_sha256"] != PRED_SHA256:
        errs.append("verified output stores a different prediction SHA-256")
    return errs


def load_digest_functions(script: Path, names: tuple[str, ...]) -> dict:
    tree = ast.parse(script.read_text(encoding="utf-8"))
    body = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in names]
    if sorted(n.name for n in body) != sorted(names):
        raise RuntimeError(f"digest functions not found in {script.name}")
    ns: dict = {"json": json, "hashlib": hashlib, "math": math, "Any": object}
    exec(compile(ast.Module(body=body, type_ignores=[]), str(script), "exec"), ns)
    return ns


def public_digest(pkg: str, ns: dict, result: dict) -> str:
    if pkg == "photometry":
        return ns["compute_cross_isa_digest"](result)
    return ns["sha256_bytes"](ns["canonical_json"](result["payload"]).encode("utf-8"))


def check_receipts(rec: dict, results: dict, funcs: dict) -> list[str]:
    errs: list[str] = []
    if rec.get("version") != VERSION or rec.get("doi") != DOI or rec.get("concept_doi") != CONCEPT_DOI:
        errs.append("receipt version/DOI mismatch")
    if rec["preregistered_prediction"]["sha256"] != PRED_SHA256:
        errs.append("receipt stores a different prediction SHA-256")
    pkgs = {p["package"]: p for p in rec.get("packages", [])}
    if set(pkgs) != set(EXECUTED_DIGEST):
        return errs + [f"receipt packages {sorted(pkgs)} != {sorted(EXECUTED_DIGEST)}"]
    for name, p in pkgs.items():
        tag = f"[{name}]"
        if sha256_file(ROOT / p["public_script"]) != p["public_script_sha256"]:
            errs.append(f"{tag} public script SHA-256 mismatch")
        runs = p["runs"]
        for arch in ("x86_64", "aarch64"):
            r = runs.get(arch)
            if not r:
                errs.append(f"{tag} missing {arch} receipt")
                continue
            if r["exit_code"] != 0 or r["verdict"] != "PASS" or r["status"] != "COMPLETE":
                errs.append(f"{tag} {arch} receipt is not a clean PASS")
            if r["executed_cross_isa_digest"] != EXECUTED_DIGEST[name]:
                errs.append(f"{tag} {arch} executed digest differs from the archived value")
        res = results[name]
        if res.get("verdict") != "PASS" or res.get("status") != "COMPLETE":
            errs.append(f"{tag} distributed result is not PASS/COMPLETE")
        if res.get("cross_isa_digest") != EXECUTED_DIGEST[name]:
            errs.append(f"{tag} distributed result carries a different executed digest")
        if public_digest(name, funcs[name], res) != p["public_cross_isa_digest"]:
            errs.append(f"{tag} digest recomputed from {p['distributed_result']} != stored public digest")
    phot, sched = results["photometry"], results["scheduler"]
    if phot["controls"]["all_pass"] is not True:
        errs.append("[photometry] controls did not all pass")
    if sched["payload"]["controls"]["all_passed"] is not True:
        errs.append("[scheduler] controls did not all pass")
    return errs


def check_headlines(hv: dict, docs: dict) -> list[str]:
    errs: list[str] = []
    if hv.get("version") != VERSION:
        errs.append("headline_values version mismatch")
    for item in hv["values"]:
        try:
            got = resolve(docs[item["file"]], item["pointer"])
        except (KeyError, IndexError, ValueError):
            errs.append(f"headline {item['id']}: pointer {item['pointer']} not found")
            continue
        if got != item["value"]:
            errs.append(f"headline {item['id']}: expected {item['value']!r}, found {got!r}")
    return errs


def negative_controls(phot: dict, sched: dict, funcs: dict, hv: dict, docs: dict) -> list[str]:
    errs: list[str] = []
    raw = (ROOT / PRED_FILE).read_bytes()
    if sha256_bytes(raw.replace(b"2025.7", b"2023.8", 1)) == PRED_SHA256:
        errs.append("NC1 failed: stale 2023.8 return-window edit not caught")
    tampered = json.loads(json.dumps(phot))
    tampered["targets"]["TIC331133895"]["lockstep_etv_analysis"]["pearson_r_adjacent_pairs"] += 1e-3
    if public_digest("photometry", funcs["photometry"], tampered) == public_digest("photometry", funcs["photometry"], phot):
        errs.append("NC2 failed: perturbed photometry result left the digest unchanged")
    tampered = json.loads(json.dumps(sched))
    tampered["payload"]["tic206461624_skyplane_orientation_resolvability"]["part_A_impossibility_RV_GaiaDR4_TESS"]["chi_G_pair"] = 1
    if public_digest("scheduler", funcs["scheduler"], tampered) == public_digest("scheduler", funcs["scheduler"], sched):
        errs.append("NC3 failed: perturbed scheduler result left the digest unchanged")
    bad = json.loads(json.dumps(hv))
    bad["values"][0]["value"] = 4.9673505
    if not check_headlines(bad, docs):
        errs.append("NC4 failed: altered headline value not caught")
    emb = json.loads(json.dumps(phot["targets"]["TIC206461624"]["preregistered_prediction"]))
    emb["prediction_set_B_nodal_precession_cessation"]["next_eclipse_return_window_half_cycle_yr_23p635d"] = [2023.8, 2049.5]
    if sha256_bytes(regenerate_prediction_bytes(emb)) == PRED_SHA256:
        errs.append("NC5 failed: regenerated prediction with stale window matched the sealed SHA-256")
    bad_roemer = json.loads(json.dumps(phot))
    bad_roemer["qlp_roemer_drift_audit"]["excluded_files"] = []
    if public_digest("photometry", funcs["photometry"], bad_roemer) == public_digest("photometry", funcs["photometry"], phot):
        errs.append("NC6 failed: clearing qlp_roemer_drift_audit.excluded_files left digest unchanged")
    return errs


def main() -> int:
    failures: list[str] = []
    try:
        failures += check_sums()
        rec = load_json("repro/receipts/dual_isa_receipts.json")
        pkgs = {p["package"]: p for p in rec["packages"]}
        results = {name: load_json(p["distributed_result"]) for name, p in pkgs.items()}
        funcs = {name: load_digest_functions(ROOT / pkgs[name]["public_script"], DIGEST_FUNCS[name]) for name in pkgs}
        failures += check_prediction(results["photometry"])
        failures += check_receipts(rec, results, funcs)
        hv = load_json("data/results/headline_values.json")
        docs = {pkgs[n]["distributed_result"]: results[n] for n in pkgs}
        failures += check_headlines(hv, docs)
        nc = negative_controls(results["photometry"], results["scheduler"], funcs, hv, docs)
        failures += nc
    except Exception as exc:  # fail loud on any structural problem
        failures.append(f"verifier error: {type(exc).__name__}: {exc}")
        nc = ["not run"]
        hv = {"values": []}
    summary = {
        "release": "gaia-tess-compact-triples-pamsr",
        "version": VERSION,
        "prediction_sha256": PRED_SHA256,
        "headline_values_checked": len(hv["values"]),
        "negative_controls": "6/6 caught" if not nc else "FAILED",
        "failures": failures,
        "verdict": "FAIL" if failures else "PASS",
    }
    print(json.dumps(summary, indent=2))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
