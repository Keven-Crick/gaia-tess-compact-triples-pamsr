# Real-Sky ESA Gaia DR3 and NASA TESS Disambiguation of Unstudied Compact Hierarchical Triples with Minimum-Epoch Adaptive Follow-Up Scheduling

**Version 1.1.0** · December 22, 2026 · DOI [10.5281/zenodo.25527535](https://doi.org/10.5281/zenodo.25527535) (Concept DOI [10.5281/zenodo.25496926](https://doi.org/10.5281/zenodo.25496926); supersedes v1.0.2, [10.5281/zenodo.25516459](https://doi.org/10.5281/zenodo.25516459), v1.0.1, [10.5281/zenodo.25516261](https://doi.org/10.5281/zenodo.25516261), and v1.0.0, [10.5281/zenodo.25496927](https://doi.org/10.5281/zenodo.25496927)) · Apache-2.0 · Keven Crick (ORCID [0009-0005-1705-5205](https://orcid.org/0009-0005-1705-5205))

A full paper (`paper/main.pdf`), four pure-standard-library Python analysis packages, dual-architecture verified outputs, and both sealed pre-registered predictions (V1 preserved untouched and V2) for four Gaia DR3 compact hierarchical triple candidates that a dated search found without dedicated follow-up.

## What the data show

| Target | Result |
|---|---|
| TIC 331133895 | TESS inner period 4.9673527 ± 0.0000003 d across three Roemer-validated sectors (S13, S66, S93; 25 eclipses; unredelivered QLP Sector 104 automatically excluded due to the documented MIT/MAST Orbit 215–220 barycentric-timing error). The Gaia DR3 period 9.89698 d is a sampling alias: three Gaia in-eclipse epochs span 262.999 TESS half-cycles, folded by Gaia as 66 cycles, predicting 2·263/264 to 0.00095%. Primary and secondary timings shift in lockstep (O−C RMS 9.66 min, peak-to-peak 31.3 min; Pearson r = 0.954 over 13 adjacent pairs as primary evidence, r = 0.983 over 3 sector means with 1 df). e cos ω = (1.19 ± 0.30)×10⁻⁴ and \|e sin ω\| ≤ 0.054 (T₁₄) / ≤ 0.032 (FWHM) (95%, central eclipses) replace the Gaia-implied \|e cos ω\| ≈ 0.35. |
| TIC 8716152 | TESS inner period 10.0907034 d, eccentric (Δφ = 0.4867). Two Gaia eclipses 761.709 d apart sit 75.4862 TESS cycles apart, matching the eccentric spacing to 0.0005 cycles; the Gaia period 27.786 d is an alias. |
| TIC 206461624 | Gaia DR3 caught one achromatic three-band eclipse egress on 2017-04-14; five TESS sectors with full phase coverage show none. In **v1.1.0**, a full 5×5 Gaia DR3 covariance MC (N = 100,000) shows the 2027 ±1σ V1 windows are nearly perfectly correlated (28.97% all-four miss vs 1.01% naive), and a pre-registered ASAS-SN Sky Patrol v3 search (4,998 epochs; 1,436 visits) recovers **6 historical eclipses** (5 confirmed 3-exposure eclipses + 1 supporting; 0/1,436 false visits; S_max = 1680.39 vs ≤ 3.78 in 40 nulls; ln BF = 832.78), confirming **Hypothesis A** at **P = 215.109614 ± 0.000756 d** (0.044σ from Gaia DR4 combined orbit; open 3.95σ tension with DR4 RV-only orbit disclosed), refuting 23.635 d, and sealing a separate **V2** prediction for **2027-04-18T22:04Z ± 23 min** (900× narrower than untouched V1). |
| TIC 208699271 | Crowded field, one TESS sector, no confirmed eclipse; used only as an archival test case for the scheduler. |

## What is new in Version 1.1.0

1. **Workstream A — Full 5×5 Gaia DR3 Covariance, Coverage vs Detection, Timing & RV Audit (`src/tic206461624_cov_mc.py`, 10/10 controls PASS):**
   - Replaces the earlier naive-independence statement on repeated ±1σ windows of TIC 206461624 with exact 100,000-draw nonlinear Keplerian Monte Carlo results (`corr(Apr 8, Nov 8) = 1.0000`, `corr(Jan 5, Aug 7) = 0.99998`, `corr(peri, apa) = 0.9920–0.9928`; both apastron ±1σ windows miss `31.90%`, all four ±1σ windows miss `28.97%` vs naive `1.01%`; widening a single apastron window to ±2σ gives `4.73%` miss and ±3σ gives `0.28%`).
   - Explicitly separates ephemeris window coverage `P_cov` from actual eclipse detection probability `P_det` across 30%–95% duty cycles and low solar elongations (`41.7°` Jan, `53.7°` Apr).
   - Audits `bjd_to_iso_utc()` (`BJD_TCB - Geo_UTC` offsets `-4.523` to `+9.737 min`, `< 0.05%` of V1's ±14.4–17.5 d windows; Eastman, Siverd & Gaudi 2010), bounds the 2017 egress-anchor bias strictly to `[-2.11 h, D/2 - 4.228 h]` (max `+9.77 h` at `D = 28 h`), and calibrates multi-epoch spectroscopy requirements for phase-dependent line blending (citing Nachmani, Faigler & Mazeh 2026, *MNRAS* 546(4), `doi:10.1093/mnras/stag250`).
2. **Workstream B — Pre-Registered ASAS-SN Sky Patrol v3 Archival Eclipse Recovery & V2 Ephemeris (`src/archival_recovery/run_recovery.py`, 11/11 controls PASS):**
   - Recovers 6 historical eclipses of TIC 206461624 (`k = 1, 2, 4, 9, 12, 16`: 5 confirmed 3-exposure eclipses + 1 supporting; 0/1,436 false visits; comparison stars ≤ 0.008 mag; `S_max = 1680.39` vs `≤ 3.78` in 40 phase-shifted nulls; `ln BF = 832.78`) plus 3 supporting ASAS-3 (1999–2009) dimmed exposures.
   - 4-chain MCMC (16,000 draws, R̂ ≤ 1.0006, ESS ≥ 1,002): **`P = 215.109614 ± 0.000756 d`**, `T₁₄ = 21.9 ± 1.1 h`, depth `0.311 ± 0.020 mag` (ASAS-SN `g`), agreeing with the Gaia DR4 combined orbit (`215.102 ± 0.175 d`) to `0.044σ` (DR4 orbit-only conjunction within `-0.19 ± 2.64 d` = `0.07σ` using zero eclipses), confirming Hypothesis A, refuting DR3/VSX `23.635 d` (`32` flat visits) and submultiples `P/2..P/30`, and explicitly disclosing an open **`3.95σ` tension with the Gaia DR4 RV-only orbit (`214.374 ± 0.186 d`)**.
   - Publishes separate sealed **V2** prediction `data/PRE_REGISTERED_PREDICTION_TIC206461624_V2.json` (`SHA-256 5de44c3c6519db0b44ecf95432ad25a8a65a8aaecccde6fbbe86b86874e2a42b`): next eclipse **`2027-04-18T22:04Z ± 23 min`** (`BJD_TDB 2461514.418 ± 0.016 d`, First→Last contact `2027-04-18T11:06Z` → `2027-04-19T09:02Z`, **`900×` sharper** than V1, landing inside V1's April 2027 window at `+0.76σ`).
3. **Preserved from v1.0.1–v1.0.2:** MIT/MAST HLSP QLP Orbit 210–220 (`S99o2–S104`) barycentric-timing error attribution ([MAST HLSP QLP notice](https://archive.stsci.edu/hlsp/qlp), DOI `10.17909/t9-r086-e880`, updated 2026-08-12), automated Earth Roemer-drift exclusion of unredelivered `TIC 331133895` Sector 104, and exact citation of Duan, Xiao & Feng (2026, `arXiv:2611.41608v1`).

## Sealed pre-registered predictions (V1 untouched + V2 separate)

- **V1 (`data/PRE_REGISTERED_PREDICTION_TIC206461624.json`):** Preserved byte for byte as sealed on 2026-12-21 11:30 UTC (`SHA-256 5180e16ba064a414151a2b9b6f6aa6cf37214b7391c4941946103700b5199ffe`). Hypothesis A forward windows 2027–2029 (`±14.4–17.5 d`); Hypothesis B effective eclipse-return window `2025.7–2049.5`.
- **V2 (`data/PRE_REGISTERED_PREDICTION_TIC206461624_V2.json`):** Separate post-recovery prediction (`SHA-256 5de44c3c6519db0b44ecf95432ad25a8a65a8aaecccde6fbbe86b86874e2a42b`): next eclipse `k=17` mid-eclipse **`2027-04-18T22:04Z ± 23 min`** (`BJD_TDB 2461514.418 ± 0.016 d`, 3σ `[20:56Z, 23:11Z]`, First→Last contact `11:06Z` → `09:02Z`, `21.9 ± 1.1 h`, `0.311 ± 0.020 mag`), plus `k=18..21` through August 2029.
- **Archival recovery pre-registration (`data/PRE_REG_ARCHIVAL_RECOVERY_PUBLIC.json`):** Public copy with 3 internal tracking labels removed (original pre-unblinding frozen SHA-256 `ed719bf3b17eff168137b6600518e2e0ebd0e83c735905316b846d261bc834ad`).

## Verification

All four analysis packages were run in full mode on one x86_64 host and one aarch64 host against byte-pinned inputs; both architectures produced bit-identical cross-ISA digests and passed every control. Archived receipts are in `repro/receipts/dual_isa_receipts.json`.

```bash
sha256sum --strict -c SHA256SUMS
python3 repro/verify_all.py
```

`verify_all.py` (standard library only, no network, no analysis re-run) checks every file hash; both sealed predictions (V1 `5180e16b…` untouched + V2 `5de44c3c…` distinct); all 8 dual-architecture receipts across all 4 packages; all 4 recomputed public digests using the AST-loaded digest functions of the released scripts; all 86 numbers and audit checks quoted in the paper; and 8 negative controls.

## Scope & Prior Work

- No new telescope observations; all results come from public archival data (ESA Gaia DR3/DR4, NASA TESS/MAST, ASAS-SN Sky Patrol v3, ASAS-3, SuperWASP).
- The `3.95σ` period discrepancy between the Gaia DR4 RV-only orbit (`214.374 ± 0.186 d`) and our eclipse / DR4 combined period (`215.110 d`) remains open.
- Scheduler plans (Section 8) retain the pre-recovery finite hypothesis sets as a benchmark; no follow-up has been observed.
- **Priority is unassessed.**

Prior work credited in the paper includes Prša et al. 2022, Czavalinga et al. 2023, Borkovits et al. 2015/2016/2020, Mitnyan et al. 2024, Mowlavi et al. 2023, Halbwachs et al. 2023, Gaia Collaboration / Arenou et al. 2023, Naoz 2016, Chaloner & Verdinelli 1995, Witsenhausen 1976, GRAVITY Collaboration 2017, ten Brummelaar et al. 2005, Eastman, Siverd & Gaudi 2010, Mandel & Agol 2002, Vehtari et al. 2021, Shappee et al. 2014, Kochanek et al. 2017, Hart et al. 2023, MIT/MAST QLP (`doi:10.17909/t9-r086-e880`), Nachmani, Faigler & Mazeh 2026 (`doi:10.1093/mnras/stag250`), Duan, Xiao & Feng 2026 (`arXiv:2611.41608v1`), and Islam 2026 (`arXiv:2612.32025`).

## License

Apache License 2.0 (see `LICENSE`).
