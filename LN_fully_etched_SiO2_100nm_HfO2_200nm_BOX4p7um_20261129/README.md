# Fully etched LN: 100 nm SiO₂ + 200 nm HfO₂ conformal cladding

The optical study is complete for 1.2 and 1.6 µm ridge top widths. RF-dependent quantities are **pending**, because matching HFSS fields and RF/EO material inputs have not been supplied. `CALCULATION_STATUS.json` distinguishes the completed and missing calculations.

## Device

600 nm fully etched LN, 75° sidewalls, no residual slab. Layer order from the ridge outward is **100 nm SiO₂, then 200 nm HfO₂, then air**. Both layers are conformal, with 300 nm total normal thickness. The inner envelope reaches y=0.7 µm and outer envelope y=0.9 µm. The exposed BOX has the same nested 100/200 nm upper layers. BOX thickness is **4.7 µm**. Original **2 µm Au**, 35 µm signal width and 5 µm gap are retained. No Ti or Au-top coating is added.

Optical SiO₂ n=1.444 and HfO₂ n=2.056 are fixed through the local wavelength sweep. LN is the original sampled anisotropic dispersive material and Au is Johnson–Christy. The optical solver retains Metal boundaries, double precision E/H and a 7.5 nm core mesh. These optical indices are not RF permittivities.

## Completed optical results at 1550 nm

| Ridge top width (µm) | Re(n_eff) | Group index | Area (µm²) | LN power (%) |
|---|---:|---:|---:|---:|
| 1.2 | 1.924387756 | 2.230460753 | 0.8731 | 83.158 |
| 1.6 | 1.945599216 | 2.219233651 | 1.0288 | 84.474 |

Group indices are tracked derivatives of Re(n_eff), checked with ±1 and ±2 nm wavelength steps. Mode area uses `(integral |E|²)² / integral |E|⁴`. LN power uses signed longitudinal Poynting power and exact geometric cell-area fractions. Full complex E/H fields are normalized together to 1 W and read back after export.

The bilayer has higher calculated LN power confinement and smaller mode area than the 300 nm HfO₂-only reference. This optical improvement alone does not establish a lower physical VπL: the RF field changes with the dielectric stack and must be calculated for this geometry.

## Files and entry points

- `plots/index.html`: complete plot gallery. `plots/bilayer100Si200Hf_report.pdf` contains cross sections, coating detail, mode fields, dispersion and numerical results. `plots/comparison_and_power_report.pdf` compares the HfO₂-only baseline and maps optical power.
- `slides/`: presentation-size figures and captions.
- `optical_fields/*PRIMARY*.mat`: two full-native-grid MATLAB v5 files with all six complex 1 W optical E/H components, group indices, material/axis/geometry information and region fractions.
- `optical_fields/*optical_EO_kernel.npz`: LN-only optical perturbation weights, without an assumed RF field or EO tensor. These are not physical RF overlap results.
- `results/`: complete optical metrics, per-region powers, wavelength tracking, geometry checks and separate optical-loss diagnostics.
- `geometry.json`: exact nested envelopes and electrode/substrate coordinates. Use Boolean subtraction to form nonoverlapping material volumes in HFSS.
- `HFSS_HANDOFF.md`: RF export contract, tensor conventions and overlap/VπL calculation method.
- `RF_CALCULATIONS_NEEDED.md`: concrete remaining work on the HFSS computer.

Check with `python3 scripts/check_optical_handoff.py`; synthetic EO tests are `scripts/test_eo_math.py` and `scripts/test_remote_workflow.py`. They do not supply physical RF results. Requirements are NumPy/SciPy, plus Matplotlib for plots. Large MODE archives and original source copies are intentionally excluded.

## Accuracy scope

Wavelength-step consistency, full-field export, 1 W normalization, material-map probes and geometric areas have been checked. Core-mode selection rejects silicon-localized modes and tracks the physical LN branch. The structure is not certified single-mode. Metal loss is much more mesh-sensitive than the phase/confinement results; the original-grid modal and Au-volume estimates are diagnostic only. Separate 5/2.5 nm Au-edge checks are included where available and do not certify open-boundary device loss. Do not quote the original-grid loss estimate as a converged physical attenuation.

The archived simulation/analysis scripts under `provenance/` retain local source-project paths and require MODE for reruns. The RF continuation helpers under `scripts/` use only this portable package.

## Regenerating figures

From this folder, run `python3 scripts/plot_results.py`, then `python3 scripts/plot_analysis.py`, then `python3 scripts/plot_gold_mesh.py`. Run `python3 scripts/make_slides.py` for the presentation figures. These use the delivered optical data, not MODE or HFSS.

## Direct confinement verification

`plots/confinement_evidence.pdf` shows the four mode fields on one shared intensity scale after equal 1 W normalization, plus the independently reintegrated LN power fractions and effective mode areas. At 1550 nm, replacing 300 nm HfO₂ with 100 nm SiO₂ + 200 nm HfO₂ increases the simulated LN power fraction from 74.38% to 83.16% for the 1.2 µm ridge and from 76.08% to 84.47% for the 1.6 µm ridge. The increases are 8.78 and 8.39 percentage points. Effective mode area decreases by 19.6% and 18.9%.

`results/confinement_verification.json` records direct complex E/H Poynting-power integration, source-file SHA256 hashes, identical LN geometry and x/y grids, and a second nodal-mask integration check. `plots/confinement_evidence.csv` contains the numerical evidence. These are simulated optical confinement results; they do not establish physical RF overlap or VπL.

Reproduce with `python3 scripts/show_confinement_evidence.py` from this package. Keep the sibling `LN_fully_etched_HfO2_conformal300nm_BOX4p7um_20261129` baseline folder from this branch alongside it. The script reads both saved optical-field sets without rerunning MODE.
