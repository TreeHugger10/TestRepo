# 4 µm BOX optical results and HFSS handoff

This is the selected transfer package for the fully etched LN / HfO₂-only upper-cladding study. It contains slide material and the optical data needed to continue RF–optical overlap and VπL work on the HFSS computer. Large MODE projects, original source copies, and wavelength-tracking field archives are intentionally excluded.

## Start here

1. Open `slides/optical_results_for_slides.pdf` or the individual high-resolution slide PNGs. `slides/SLIDE_NOTES.md` gives copyable captions and key numbers.
2. Read [HFSS_HANDOFF.md](HFSS_HANDOFF.md) before building/registering the RF model.
3. Use the two `optical_fields/*PRIMARY*.mat` files. They contain **all six complex E/H components on the full native optical grid, normalized together to 1 W**, plus quadrature, material tensors, geometry, mode identity and group index. No Lumerical installation is required to read these MATLAB v5 files.
4. Run `python3 scripts/check_optical_handoff.py` to check checksums, normalization and LN area. Python dependencies are in `requirements.txt`.
5. After exporting and registering independently voltage-normalized HFSS fields and supplying the full EO tensor, use `scripts/compute_eo_overlap.py` as documented in the handoff guide.

The EO helper can be checked with `python3 scripts/test_eo_math.py` and `python3 scripts/test_remote_workflow.py`. These use synthetic coefficients/fields, not physical HFSS results.

## Results at 1550 nm

| Ridge top width | Re(n_eff) | Group index, 4 µm BOX | Original 10 µm BOX group index |
|---|---:|---:|---:|
| 1.2 µm | 2.03240898 | 2.1354359953 | 2.1354359953 |
| 1.6 µm | 2.03650074 | 2.1432671825 | 2.1432671825 |

Both group indices are unchanged to six decimal places in the inherited solver configuration. Centered ±1/±2 nm wavelength checks differ by 7.57×10⁻⁸ and 3.26×10⁻⁸. These describe the selected ridge-focused TE-like branches of a multimode structure.

Geometry: 600 nm fully etched LN, 75° sidewalls, 1.2/1.6 µm top widths, no slab; flat-topped HfO₂ fill 1.8 µm high in a 5 µm electrode gap; **2 µm Au**, 35 µm signal; no Ti or SiO₂ top coat; 4 µm SiO₂ BOX on Si. These are the electrodes of the inherited fully etched configuration.

The package does not contain actual RF fields, RF dielectric/loss data, a selected Pockels tensor, a computed physical VπL, or a microwave bandwidth result. The EO helper uses conventional first-order, conjugated-field perturbation for weak loss; its analytic tests do not certify RF/optical overlap convergence. Optical Metal boundaries were retained; open-boundary optical loss was not certified.

## Contents

| Folder/file | Purpose |
|---|---|
| `slides/` | Three slide-sized PNG/PDF figures, combined PDF, captions and summary table |
| `plots/` | Original cross sections, blue-to-red mode contours, wavelength sweeps and comparison report |
| `optical_fields/` | Two full-grid, complex, 1 W optical MAT files for the selected modes |
| `geometry.json` | Exact local MODE objects, coordinates and crystal-axis mapping |
| `materials/` | Optical material scope and original sampled LN optical permittivity |
| `results/` | Wavelength points, group-index summaries, geometry/grid audits and export/validation evidence |
| `hfss_inputs/` | RF metadata template; deliberately no invented RF fields or EO tensor |
| `scripts/` | Portable field reader/checker, EO helper, synthetic analytic tests and slide generator |
| `provenance/` | Original group-index script and source hashes; these refer to archived projects not included here |
| `PACKAGE_MANIFEST.json` | Sizes and SHA-256 of every delivered file except the manifest itself |

The original group-index driver is archived for method review; it requires the original MODE projects and source paths and is not the portable HFSS entry point. The helpers under `scripts/` use this package directly.
