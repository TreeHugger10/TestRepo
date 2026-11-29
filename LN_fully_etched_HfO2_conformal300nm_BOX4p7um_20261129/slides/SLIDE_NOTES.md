# Slide captions and talking points

## Device

Fully etched 600 nm LN, 75° sidewalls, 1.2/1.6 µm ridge top widths. HfO₂ is a 300 nm conformal coating normal to the ridge top and sidewalls, continuing as 300 nm on exposed BOX. The coating reaches 900 nm above the BOX over the ridge. SiO₂ BOX is 4.7 µm on Si, explicitly labeled in the cross section. Au remains 2 µm thick with a 35 µm signal and a 5 µm gap; no Ti or LN slab.

## Mode fields

Blue-to-red contours show normalized total |E|² at 1550 nm; each panel is independently normalized to its peak for visualization. Cyan outlines mark LN; white outlines show the conformal HfO₂ boundary. The supplied complex E/H fields, not image colours, should be used for EO computation. The structure is not certified single-mode.

## Optical results

| Top width (µm) | Re(n_eff) | Group index | TE fraction (%) | LN power (%) |
|---|---:|---:|---:|---:|
| 1.2 | 1.97975864 | 2.230235224 | 99.741 | 74.38 |
| 1.6 | 1.99291481 | 2.221364710 | 99.790 | 76.08 |

Both group indices passed centered ±1/±2 nm wavelength-step checks. Compared with the old thick HfO₂ gap fill, the conformal version has higher LN confinement and a changed group index. The reference comparison also changes BOX from 4 to 4.7 µm; it is not a sweep isolating cladding alone.

The next computation uses matching HFSS fields, terminal voltage and a correctly oriented Pockels tensor. RF overlap, VπL, microwave loss/velocity and bandwidth remain to be calculated; RF materials must be sourced independently from optical indices. Optical open-boundary loss and interface-overlap convergence are outside the completed checks.
