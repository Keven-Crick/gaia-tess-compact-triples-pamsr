# Real-Sky ESA Gaia DR3 and NASA TESS Disambiguation of Unstudied Compact Hierarchical Triples with Minimum-Epoch Adaptive Follow-Up Scheduling

**Version 1.1.1** · December 23, 2026 · DOI [10.5281/zenodo.25548630](https://doi.org/10.5281/zenodo.25548630) (Concept DOI [10.5281/zenodo.25496926](https://doi.org/10.5281/zenodo.25496926); supersedes v1.1.0, v1.0.2, v1.0.1, and v1.0.0) · Apache-2.0 · Keven Crick (ORCID [0009-0005-1705-5205](https://orcid.org/0009-0005-1705-5205))

A full paper (`paper/main.pdf`), five pure-standard-library Python analysis packages, dual-architecture verified outputs, and both sealed pre-registered predictions (V1 and V2 preserved byte-for-byte untouched) for four Gaia DR3 compact hierarchical triple candidates that a dated search found without dedicated follow-up.

## What is new in Version 1.1.1 (Erratum & Independent Verification)

Version 1.1.1 adds a fifth dual-ISA verified package (`src/zeroprior_recovery/run_zeroprior.py`, `14/14` fail-closed controls PASS, bit-identical `x86_64` and `aarch64` digest `5166e87925a46409…`) that resolves two open issues from v1.1.0 while keeping both sealed predictions (**V1** `5180e16b…` and **V2** `5de44c3c…`) untouched:

1. **Zero-prior photometric period (`0.041σ` genuine independent Gaia DR4 agreement, replacing v1.1.0's circular `0.044σ`):**
   - `photometry_only.py` reads only light curves (ASAS-SN Sky Patrol v3 + Gaia epoch photometry; no Gaia orbit prior, no `(214.6, 215.6) d` box, no orbit-assigned cycle numbers) and freezes its Phase 1 SHA-256 (`fd1f52ff…`) before any orbit file is unpacked.
   - Exact rational arithmetic on `[10, 500] d` enumerates all `21` candidate period hypotheses joining the 7 detected eclipse events; exact whole-interval flat-visit exclusion leaves **`1` unique interval** (`215.09142 < P < 215.13510 d`; `0/2,000` random visit trials survive; `17/24` synthetic injections uniquely claimed and correct, `0/19` with `≥ 3` events lost).
   - 4-chain random-walk Metropolis–Hastings (`20,000` draws, R̂ ≤ 1.0001, ESS ≥ 19,019) gives **`P = 215.10902 ± 0.00082 d`** (`0.041σ` from Gaia DR4 combined `215.1019 ± 0.1754 d`; `0.759σ` from Gaia DR3; ASAS-SN alone with zero Gaia data gives `215.10919 ± 0.00209 d`; all `7` grouped leave-one-entire-orbital-cycle-out (LOECO) folds across cycles `{0, 1, 2, 4, 9, 12, 16}` converge with max `|z| = 1.70` — specifically dropping both 2017 Apr 14 Gaia transits (`cycle 0`, all `6` `G/BP/RP` points) simultaneously and training purely on ASAS-SN gives `P_train = 215.10918 ± 0.00212 d`, max `|z| = 0.98`).
   - Zero-prior April 2027 mid-eclipse (`BJD_TDB 2461514.4079 ± 0.0127 d`) sits **`-14.5 min`** from sealed V2 (`2461514.418 ± 0.016 d`, `1σ = 23 min`), inside V2's `1σ` interval.
2. **`3.95σ` Gaia DR4 "RV-only" discrepancy DISSOLVED (`0.30σ` on the `21` DR4 epoch RVs):**
   - `gaiadr4.rvs_two_body_orbit` (`214.374 ± 0.186 d`, `e = 0.4904`) is **not** a velocity-fitted period: per ESA Gaia DR4 datamodel §25.18.6 and Bashi et al. (2026, `arXiv:2612.02782`), it copies `P, t_periastron, e, i, ω` from a preliminary astrometric NSS orbit and fits only `K, γ` to spectra. ESA's DR4 known-issues list (2026-12-02) flags source `6818802263675415680` for exclusion (`removal_flag = 2`; `χ² = 33.13` on the `21` epoch RVs).
   - Direct Keplerian fitting of the `21` Gaia DR4 epoch RVs (`EPOCH_PARAMETERS_RVS_SINGLE`) gives **`P = 215.235 ± 0.424 d`** (`χ² = 8.43` for `15` dof; **`-0.30σ`** from the eclipse period; half-period `χ² = 607.7`; twin-eclipse `430.2 d` `χ² = 484.3`). Companion light blending, an inner `5–100 d` binary (`p = 0.552`), apsidal motion, and single-epoch RV outliers are each tested and unneeded.
3. **Explicit impact-parameter scope limit:** `b` is capped at `0.949` with nonzero posterior density at the cap, so upper limits on `b`, `r₂/r₁`, and derived `R₁, R₂` depend on that cap; orbital period and timing do not.

## What the data show

| Target | Result |
|---|---|
| TIC 331133895 | TESS inner period `4.9673527 ± 0.0000003 d` across three Roemer-validated sectors (`S13, S66, S93`; 25 eclipses; unredelivered QLP Sector 104 automatically excluded due to the documented MIT/MAST Orbit 215–220 barycentric-timing error, `doi:10.17909/t9-r086-e880`). Gaia DR3 `9.89698 d` is a `263:264` half-cycle beat alias (`0.00095%`). Lockstep primary/secondary ETVs (`9.66 min` RMS, `31.3 min` peak-to-peak; `r = 0.954` over 13 adjacent pairs, `r = 0.983` over 3 sector means). `e cos ω = (1.19 ± 0.30)×10⁻⁴`, `|e sin ω| ≤ 0.054` (`T₁₄`) / `≤ 0.032` (`FWHM`). |
| TIC 8716152 | TESS inner period `10.0907034 d`, eccentric (`Δφ = 0.4867`). Two Gaia eclipses `761.709 d` apart sit `75.4862` TESS cycles apart (`0.0005` cycles); Gaia `27.786 d` is an alias. |
| TIC 206461624 | Gaia DR3 caught one achromatic three-band eclipse egress on 2017-04-14; five TESS sectors show none. Full `5×5` Gaia DR3 covariance MC (`N = 100,000`) proves the 2027 `±1σ` V1 windows are nearly perfectly correlated (`28.97%` all-four miss vs `1.01%` naive). Pre-registered ASAS-SN Sky Patrol v3 search (`4,998` epochs, `1,436` visits) recovers **6 historical eclipses** (`0/1,436` false visits, `S_max = 1680.39`, `ln BF = 832.78`), confirming **Hypothesis A**, refuting `23.635 d` (`32` flat visits), and sealing **V2** (`2027-04-18T22:04Z ± 23 min`, `900×` sharper than untouched V1). **v1.1.1** zero-prior recovery confirms **`P = 215.10902 ± 0.00082 d`** (`0.041σ` genuine agreement with Gaia DR4 combined) and dissolves the earlier `3.95σ` DR4 "RV-only" tension (`21` epoch RVs give **`215.235 ± 0.424 d`**, `0.30σ`). |
| TIC 208699271 | Crowded field, one TESS sector, no confirmed eclipse; archival test case for the scheduler. |

## Sealed pre-registered predictions (V1 and V2 preserved untouched)

- **V1 (`data/PRE_REGISTERED_PREDICTION_TIC206461624.json`):** Preserved byte for byte as sealed on 2026-12-21 11:30 UTC (`SHA-256 5180e16ba064a414151a2b9b6f6aa6cf37214b7391c4941946103700b5199ffe`).
- **V2 (`data/PRE_REGISTERED_PREDICTION_TIC206461624_V2.json`):** Preserved byte for byte as sealed in v1.1.0 (`SHA-256 5de44c3c6519db0b44ecf95432ad25a8a65a8aaecccde6fbbe86b86874e2a42b`): next eclipse `k=17` mid-eclipse **`2027-04-18T22:04Z ± 23 min`** (`BJD_TDB 2461514.418 ± 0.016 d`, First→Last contact `11:06Z` → `09:02Z`), plus `k=18..21` through August 2029. Zero-prior mid-eclipse (`2461514.4079 ± 0.0127 d`) is `-14.5 min` from V2, inside `1σ`.
- **Archival recovery pre-registration (`data/PRE_REG_ARCHIVAL_RECOVERY_PUBLIC.json`):** Public copy (original pre-unblinding frozen SHA-256 `ed719bf3b17eff168137b6600518e2e0ebd0e83c735905316b846d261bc834ad`).


### Date Reconciliation (2017 Anchor → Sealed V1 → Zero-Prior → Sealed V2)

| Milestone | Date / Ephemeris | Connection to April 18, 2027 | Seal Status |
|---|---|---|---|
| Historical Gaia eclipse (`k = 0`) | `2017-04-14` (`BJD_TDB 2457857.55459 ± 0.00571`) | `+17 × 215.10902 d = +3,656.85 d` → `2027-04-18` | Historical anchor |
| Original sealed **V1** forecast | `2027-04-08 ± 14.4 d` | Gaia DR3 `214.465 ± 0.849 d` shifts `~10.95 d` across 17 cycles (Apr 18 sits inside V1's `±14.4 d` `1σ` at `+0.76σ`) | `5180e16b…` **untouched** |
| Zero-prior photometry-only (`v1.1.1`) | `P = 215.10902 ± 0.00082 d` (`0.041σ` DR4; ASAS-SN alone `215.1092 ± 0.0021 d`) | `2027-04-18 21:49:30 UTC ± 18.3 min` (`BJD_TDB 2461514.4079 ± 0.0127`) | Zero orbit prior |
| Exact sealed **V2** midpoint | `2027-04-18 22:04 UTC ± 23 min` (`BJD_TDB 2461514.418 ± 0.016`) | Zero-prior offset `-14.5 min` sits comfortably inside V2's `±23 min` `1σ` | `5de44c3c…` **untouched** |

## Verification

All five analysis packages were run in full mode on one `x86_64` host and one `aarch64` host against byte-pinned inputs; both architectures produced bit-identical cross-ISA digests and passed every control. Archived receipts are in `repro/receipts/dual_isa_receipts.json`.

```bash
sha256sum --strict -c SHA256SUMS
python3 repro/verify_all.py
```

`verify_all.py` (standard library only, no network, no analysis re-run) checks every file hash; both untouched sealed predictions (`V1` `5180e16b…` + `V2` `5de44c3c…`); all 10 dual-architecture receipts across all 5 packages; all 5 recomputed public digests using the AST-loaded digest functions of the released scripts; all 104 numbers and audit checks quoted in the paper; and 10 negative controls.

## Scope & Prior Work

- No new telescope observations; all results come from public archival data (ESA Gaia DR3/DR4, NASA TESS/MAST, ASAS-SN Sky Patrol v3, ASAS-3, SuperWASP, RAVE DR6).
- The `b = 0.949` impact-parameter cap has nonzero posterior density at the boundary, so upper limits on `b`, `r₂/r₁`, and `R₁, R₂` depend on that cap; orbital period and eclipse timing do not.
- Phase 1 zero-prior independence is in inputs and code, not a blind observer; scheduler plans (Section 10) retain pre-recovery finite hypothesis sets as a benchmark.
- **Priority is unassessed.**

Prior work credited in the paper includes Prša et al. 2022, Czavalinga et al. 2023, Borkovits et al. 2015/2016/2020, Mitnyan et al. 2024, Mowlavi et al. 2023, Halbwachs et al. 2023, Gaia Collaboration / Arenou et al. 2023, Naoz 2016, Chaloner & Verdinelli 1995, Witsenhausen 1976, GRAVITY Collaboration 2017, ten Brummelaar et al. 2005, Eastman, Siverd & Gaudi 2010, Mandel & Agol 2002, Vehtari et al. 2021, Shappee et al. 2014, Kochanek et al. 2017, Hart et al. 2023, MIT/MAST QLP (`doi:10.17909/t9-r086-e880`), Nachmani, Faigler & Mazeh 2026 (`doi:10.1093/mnras/stag250`), Duan, Xiao & Feng 2026 (`arXiv:2611.41608v1`), Islam 2026 (`arXiv:2612.32025`), and Bashi et al. 2026 (`arXiv:2612.02782`).

## License

Apache License 2.0 (see `LICENSE`).
