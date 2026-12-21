# Real-Sky ESA Gaia DR3 and NASA TESS Disambiguation of Unstudied Compact Hierarchical Triples with Minimum-Epoch Adaptive Follow-Up Scheduling

**Version 1.0.0** · December 21, 2026 · DOI [10.5281/zenodo.25496927](https://doi.org/10.5281/zenodo.25496927) (Concept DOI [10.5281/zenodo.25496926](https://doi.org/10.5281/zenodo.25496926)) · Apache-2.0 · Keven Crick (ORCID [0009-0005-1705-5205](https://orcid.org/0009-0005-1705-5205))

A full paper (`paper/main.pdf`, 14 pages), pure-standard-library Python analysis code, verified outputs and a sealed pre-registered prediction for four Gaia DR3 compact hierarchical triple candidates that a dated search found without dedicated follow-up.

## What the data show

| Target | Result |
|---|---|
| TIC 331133895 | TESS inner period 4.9673505 d. The Gaia DR3 period 9.89698 d is a sampling alias: three Gaia in-eclipse epochs span 262.999 TESS half-cycles, folded by Gaia as 66 cycles, which predicts the period ratio 2·263/264 to 0.00091% of the observed value. Primary and secondary eclipse timings shift in lockstep (Pearson r = 0.949 adjacent pairs, 0.983 sector means). e cos ω = (9.6 ± 2.2)×10⁻⁵ and \|e sin ω\| ≤ 0.038 (95%, central eclipses) replace the Gaia-implied \|e cos ω\| ≈ 0.35. |
| TIC 8716152 | TESS inner period 10.0907034 d, eccentric (Δφ = 0.4867). Two Gaia eclipses 761.709 d apart sit 75.4862 TESS cycles apart, matching the eccentric spacing to 0.0005 cycles; the Gaia period 27.786 d is an alias. |
| TIC 206461624 | Gaia DR3 caught one achromatic three-band eclipse egress on 2017-04-14; five TESS sectors with full phase coverage show no eclipse. Two hypotheses (an outer-orbit eclipse, or inner eclipses switched off by nodal precession) are quantified and pre-registered. |
| TIC 208699271 | Crowded field, one TESS sector, no confirmed eclipse; used only as an archival test case for the scheduler. |

Follow-up planning is cast as exact zero-error identification over a finite set of physical hypotheses per target and compared with greedy mutual information, Bayesian D-optimal, uniform and random cadences under matched costs and thresholds. In this model, radial velocities plus Gaia DR4 astrometry cannot fix the inner sky-plane node of TIC 206461624, while one interferometric epoch at an assumed 0.05 mas precision would (15.3σ).

## Pre-registered prediction

`data/PRE_REGISTERED_PREDICTION_TIC206461624.json` is distributed byte for byte as sealed on 2026-12-21 11:30 UTC.

- SHA-256: `5180e16ba064a414151a2b9b6f6aa6cf37214b7391c4941946103700b5199ffe`
- Hypothesis A: outer-orbit conjunction windows 2026–2029 with 1σ widths of 13–19 d. Windows that closed before the time stamp are retrodictions, not tests.
- Hypothesis B: nodal period 13.0–64.5 yr for P_in = 23.635 d; effective eclipse-return window **2025.7–2049.5** (the raw window starting 2023.8 is kept in the file for transparency; flat TESS photometry through 2025.6 already excludes that early part).
- Discriminator: a single high-resolution spectrum (double-lined splitting with K1 + K2 ≳ 30 km/s favours Hypothesis B).

## Verification

Each analysis script was run in full mode on one x86_64 host and one aarch64 host against byte-pinned inputs; both architectures produced identical digests and all controls passed. The archived results are in `repro/receipts/dual_isa_receipts.json`.

```bash
sha256sum --strict -c SHA256SUMS
python3 repro/verify_all.py
```

`verify_all.py` (standard library only, no network, no analysis re-run) checks every file hash; the prediction hash, that regenerating the prediction from the verified output reproduces the sealed bytes, and its 2025.7–2049.5 window; both architecture receipts; the digests recomputed from the distributed outputs with the digest functions of the released scripts; the 58 numbers quoted in the paper; and five negative controls.

## Re-running the analysis

Raw inputs are not redistributed. `data/input_manifest.json` lists the public MAST and Gaia archive URL and the SHA-256 of every file analysed (20 TESS light curves, Gaia DR3 epoch photometry, variability rows, neighbour cones, the Gaia DR3 compact-triple query and TIC cone queries). Place the files in tarballs named as in the manifest and run, for example:

```bash
python3 -B -u -E -s -S src/triples_photometry.py mode=full \
  in_tess=inputs/tess-lightcurves-20261221.tar in_tess_sha256=<sha256 of your tar> \
  in_archival=inputs/archival-epochs.tar in_archival_sha256=<sha256 of your tar> \
  out=result.json visuals_dir=visuals
python3 -B -u -E -s -S src/followup_scheduler.py mode=full \
  in_cat=inputs/gaia-catalogs-20261221.tar in_cat_sha256=<sha256> \
  in_tess=inputs/tess-lightcurves-20261221.tar in_tess_sha256=<sha256> out=result.json
```

Both scripts also accept `mode=toy`, a fast self-test on synthetic data. The archived digests apply to the original byte-identical tarballs; a re-assembled tarball with identical members changes the digest but not the science fields, which can be compared directly with `data/results/`.

The scripts in `src/` are the executed scripts with internal labels removed from comments, docstrings, report titles, three result-key names, default file names and two identifiers. Their syntax trees are identical once string constants are blanked and the two identifiers are mapped. Because key names enter the digest, the released scripts have their own digests (photometry `1178903b…`, scheduler `31159110…`), derived from the archived outputs rather than from a fresh run; the executed digests were `6bfbb1a8…` and `c49cc578…`.

## Scope

- No new spectroscopy, imaging or photodynamical fit. Each result is a sharper reading of public archival data plus a falsifiable observing plan.
- The scheduler works on finite, physically motivated hypothesis sets with nominal costs and analytic seasonal observability; its plans are model-based and no follow-up has been observed. The exact solver is optimal for its own objective by construction, so baseline comparisons measure distance from that optimum.
- The e sin ω bounds depend on the impact parameter; for TIC 331133895 a grazing branch stays open for b₁ ≳ 0.3 until the impact parameter is constrained.
- The interferometric precision assumed for TIC 206461624 has not been demonstrated for this target.
- The literature and catalogue search was dated and targeted, not exhaustive. **Priority is unassessed.**

Contribution category: Original Discovery (alias reconciliation, lockstep timing variations and the archival egress in previously unstudied systems) and Independent Verification (dual-architecture replay); the scheduling formulation is a Rediscovery + Extension of classical zero-error design ideas (Witsenhausen 1976). Prior work credited in the paper includes Prša et al. 2022, Czavalinga et al. 2023, Borkovits et al. 2015, 2016 and 2020 (MNRAS 493, 5005 and MNRAS 496, 4624), Mitnyan et al. 2024, Mowlavi et al. 2023 (Gaia DR3 eclipsing binaries, A&A 674, A16), Halbwachs et al. 2023 (A&A 674, A9), Gaia Collaboration / Arenou et al. 2023 (A&A 674, A34), Naoz 2016, Chaloner & Verdinelli 1995, GRAVITY Collaboration 2017, ten Brummelaar et al. 2005, and Duan, Xiao & Feng 2026 (arXiv:2611.41608v1), the closest precedent for nodal-precession eclipse cessation. Companion release: [shared-bus-msr-laws-lean4](https://doi.org/10.5281/zenodo.25495607).

## Layout

```
src/                     photometry/alias/eccentricity analysis and follow-up scheduler (Python 3, standard library)
data/                    sealed prediction, input manifest, verified outputs and headline values
repro/verify_all.py      standard-library verifier
repro/receipts/          archived dual-architecture receipts
paper/                   main.tex, references.bib, main.pdf
```

## Citation

See `CITATION.cff`. Please also cite the Gaia and TESS data releases and the prior work listed in the paper.

## Acknowledgements

This work uses data from the ESA mission Gaia, processed by the Gaia Data Processing and Analysis Consortium (DPAC), and data collected by the TESS mission obtained from the Mikulski Archive for Space Telescopes (MAST). Funding for the TESS mission is provided by the NASA Science Mission Directorate.

## License

Apache License 2.0 (see `LICENSE`).
