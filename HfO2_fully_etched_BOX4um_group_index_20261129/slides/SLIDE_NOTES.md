# Slide captions and talking points

## 1. Device profile

Fully etched 600 nm LN trapezoid with 75° sidewalls and top widths 1.2/1.6 µm. HfO₂-only upper fill is 1.8 µm high in a 5 µm electrode gap; 4 µm SiO₂ BOX on Si. The exact inherited electrode configuration uses 2 µm Au and a 35 µm signal electrode, with no Ti. Optical wavelength: 1550 nm. Only BOX thickness and matching Si position were changed from the previous 10 µm BOX study.

## 2. Optical modes

Blue-to-red contours show normalized total electric-field intensity, |Ex|²+|Ey|²+|Ez|². Each panel is independently normalized to its peak for visualization. The cyan trapezoid is LN; substantial field extends into the HfO₂ fill. Use the provided complex MAT fields for computation, rather than values inferred from image colours. The selected ridge-focused TE-like modes are not a claim of single-mode operation.

## 3. Group index and confinement

At 1550 nm: n_g=2.135436 for the 1.2 µm ridge and 2.143267 for the 1.6 µm ridge. Both match the previous 10 µm BOX values to six decimals in the inherited optical solver configuration. The group-index wavelength-step differences are 7.57×10⁻⁸ and 3.26×10⁻⁸. Cell-weighted signed optical power in LN is approximately 32.90% and 39.04%. This power fraction is not the electro-optic overlap factor.

The optical results enable the next RF–optical calculation: register HFSS fields to the optical geometry, normalize them by terminal voltage, apply the correctly oriented Pockels tensor, and evaluate LN overlap. VπL, microwave attenuation/velocity and modulation bandwidth have not yet been computed for this RF model. Optical open-boundary loss and RF/optical interface-overlap convergence are not certified by the group-index wavelength check.

The PDF/PNG slide figures can be inserted directly into a presentation. Original individual plots, including vector cross-section and dispersion PDFs, remain under `plots/`. Exact numerical values and methods are in `results/`, `README.md` and `HFSS_HANDOFF.md`.
