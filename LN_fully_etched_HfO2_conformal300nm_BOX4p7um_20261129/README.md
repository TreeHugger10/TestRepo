# Fully etched LN: 300 nm conformal HfO₂, 4.7 µm BOX

This is the revised optical/HFSS handoff requested after the earlier 1.8 µm HfO₂ gap-fill study. **Use this folder for the new geometry.** The optical model really uses a 4.7 µm SiO₂ BOX; the cross section labels that thickness and shows a dimension arrow. Original study files are retained separately.

## Start here

1. `slides/optical_results_for_slides.pdf` contains three slide-sized figures. Individual PNG/PDF files and copyable captions are under `slides/`.
2. Read [HFSS_HANDOFF.md](HFSS_HANDOFF.md), then run `python3 scripts/check_optical_handoff.py` to verify checksums, native-grid fields, 1 W normalization and LN area.
3. The two `optical_fields/*PRIMARY*.mat` files contain all six complex optical E/H components, normalized together to 1 W, with native coordinates, exact LN cell-area weights, optical permittivity, crystal mapping and tracked group index. No MODE installation is needed to read them.
4. After supplying registered HFSS fields per terminal volt and a correctly oriented full EO tensor, use `scripts/compute_eo_overlap.py`. Required input definitions are in the guide.

## Geometry

Fully etched 600 nm LN with no residual slab; 75° sidewalls; top widths 1.2 and 1.6 µm. HfO₂ is **300 nm normal to the top and sidewalls**, joining a 300 nm layer over exposed BOX inside the 5 µm electrode gap. Rounded top corners approximate the ideal offset to better than 0.04 nm. The coating reaches y=900 nm above the BOX over the ridge. Air is above the coating.

SiO₂ BOX is **4.7 µm**, on Si. Original electrodes remain **2 µm Au**, 35 µm signal width, with no Ti; their positions are unchanged and the coating does not cover the Au top surfaces. HfO₂ optical n=2.056; SiO₂ n=1.444 and Si n=3.476 are fixed. Original dispersive anisotropic LN and Au are retained.

## Optical results at 1550 nm

| Top width (µm) | Re(n_eff) | Group index | TE fraction (%) | LN power (%) |
|---|---:|---:|---:|---:|
| 1.2 | 1.97975864 | 2.230235224 | 99.741 | 74.38 |
| 1.6 | 1.99291481 | 2.221364710 | 99.790 | 76.08 |

LN power is the cell-area-weighted signed forward optical power fraction, not an EO overlap factor. These are selected ridge-focused TE-like branches, not single-mode certification. Full numerical values and wavelength evidence are in `results/`.

Group index was recalculated from tracked 1548–1552 nm solves and checked with centered ±1/±2 nm wavelength steps. The E/H solver, double precision and outer Metal boundaries are retained. The 7.5 nm core mesh extends upward to cover the whole coating; meshes are generated for the new interfaces. Optical loss and RF/optical overlap convergence are not certified by the wavelength check.

## What is included

Slide figures/captions; cross sections and coating detail; blue-to-red mode contours; wavelength/group-index results; two full-grid 1 W optical MAT files; exact geometry; optical material data; crystal-axis mapping; LN quadrature; portable reader/EO helpers and synthetic tests; metadata template; provenance hashes and package checksums.

Large MODE projects, original source copies and tracking-field archives are excluded. Actual HFSS fields, RF material tensors/losses, Pockels coefficients, physical VπL and RF bandwidth are not supplied. The EO helper is a first-order conjugated-field weak-loss approximation and has analytic synthetic tests, not physical RF validation.

## Portable checks

```sh
python3 scripts/check_optical_handoff.py
python3 scripts/test_eo_math.py
python3 scripts/test_remote_workflow.py
```

The original MODE driver is stored under `provenance/` for method review and still requires its local archived source projects. The scripts under `scripts/` are the portable HFSS continuation entry points. `PACKAGE_MANIFEST.json` records every delivered file except itself.

## Adnan-style optical comparison

[Comparison figure](plots/adnan_style_optical_comparison.pdf) shows effective index, group index, intensity-defined mode area, TE polarization and LN optical power for the two completed 1.2/1.6 µm ridge cases. PNG and CSV versions are also under `plots/`. These are two simulated widths, not a fitted 1–4 µm width sweep. Metal-absorption curves are omitted pending loss convergence checks.

Regenerate it with `python3 scripts/make_adnan_style_comparison.py`; no MODE solve is required.
