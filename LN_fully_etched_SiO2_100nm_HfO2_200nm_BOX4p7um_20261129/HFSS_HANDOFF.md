# HFSS continuation: SiO₂ 100 nm / HfO₂ 200 nm bilayer

The completed optical inputs belong to this **new bilayer geometry**, not to the HfO₂-only reference. No matching physical RF field or EO coefficients are included. Read `CALCULATION_STATUS.json` and `RF_CALCULATIONS_NEEDED.md` before reporting any physical VπL or RF result.

## Geometry and coordinates

MODE x is across the electrode gap, y is vertical, and +z is optical propagation. Coordinates in the MAT files are absolute metres; the right-arm ridge centre is x=20 µm. Images subtract 20 µm for display only. Crystal mapping is MODE x=crystal Z, y=crystal X, z=crystal Y. The supplied rotation maps crystal XYZ vectors to MODE xyz.

LN is fully etched, y=0..0.6 µm, with 75° sidewalls and top width 1.2 or 1.6 µm. The inner SiO₂ coating has 100 nm normal thickness and the outer HfO₂ layer has 200 nm normal thickness. The envelopes reach y=0.7 and 0.9 µm. Exposed BOX in the gap is coated to y=0.1 and 0.3 µm. Layers have rounded outer corners concentric about each LN top corner.

**Boolean volumes:** the saved envelope polygons contain their interiors. LN is the LN trapezoid. Upper SiO₂ is the inner envelope minus LN. HfO₂ is the outer envelope minus the inner envelope. Do not assign overlapping HFSS material volumes. SiO₂ above and below y=0 can be united electrically if the intended RF material is identical.

Signal Au is x=−17.5..17.5 µm and right ground x=22.5..92.5 µm; both y=0..2 µm. Gap is 5 µm. BOX is y=−4.7..0 µm. The optical construction's Si handle is y=−9.7..−4.7 µm. Its 5 µm thickness and transverse rectangle extents are construction values, not verified physical RF wafer dimensions. Optical solids' 1 µm z spans are 2D placeholders, not RF interaction lengths. Complete CPW/other arm, physical substrate, ports and RF boundaries need the intended RF device definition.

Exact objects are in `geometry.json`. The optical FDE window is x=13..27 µm, y=−5..5.5 µm with inherited Metal boundaries. These are not automatic RF boundary conditions. If HFSS uses different coordinates, document and apply a right-handed rigid transform to both sample positions and vector components.

## Optical data definition

MAT files are compressed MATLAB v5, readable with MATLAB `load` or `scipy.io.loadmat(..., squeeze_me=True)`. Arrays have shape `[Nx,Ny]`: first index x, second y. In Python, stack components along the last axis to obtain `[Nx,Ny,3]`. Do not transpose an array merely because a plot uses a transpose for display.

| MAT variable | Meaning |
|---|---|
| `eo_x_m`, `eo_y_m`, `eo_x_local_m` | Native transverse coordinates, metres |
| `eo_ex_1W`, `eo_ey_1W`, `eo_ez_1W` | Complex optical E peak phasors, V/m, normalized to 1 W |
| `eo_hx_1W`, `eo_hy_1W`, `eo_hz_1W` | Corresponding complex H peak phasors, A/m, same normalization |
| `eo_integration_weights_m2` | Native nodal-cell areas clipped to the physical FDE bounds |
| `eo_ln_mask`, `eo_ln_area_fraction` | Binary LN nodal mask and exact polygon/cell area fraction |
| `eo_LN_integration_weights_m2` | Area weights multiplied by LN area fraction |
| `eo_ln_vertices_m`, `eo_sio2_inner_envelope_vertices_m`, `eo_hfo2_outer_envelope_vertices_m` | Exact LN trapezoid and two nested coating envelopes |
| `eo_ln_index_xyz`, `eo_epsr_LN_xyz` | Actual 1550 nm optical LN index and relative permittivity in MODE axes |
| `eo_R_mode_from_crystal` | Crystal [X,Y,Z] vector → MODE [x,y,z] rotation |
| `eo_neff`, `eo_group_index`, `eo_TE_fraction` | Selected-mode complex effective index, tracked group index and TE fraction |
| `eo_LN_power_fraction_cellweighted` | Signed longitudinal optical power fraction in LN; not an EO overlap factor |
| `eo_effective_area_E2_m2` | Intensity-defined effective area `(integral |E|²)²/integral |E|⁴` |
| Source/geometry/availability fields | Hashes, dimensions, native mode identity and validity flags |

Power convention:

```
P = sum[ 0.5 Re(Ex*conj(Hy) − Ey*conj(Hx)) * area_weight ] = 1 W.
```

E and H were divided by the same square root of native forward power. Full complex fields, including longitudinal components and field phases, are retained. Integration reproduces the exact LN polygon area, but does not remove field-sampling/interface uncertainty. Compare cell-fraction and nodal-mask overlap and refine the RF/interface integration as needed.

## Optical material data are not RF material data

At 1550 nm LN has MODE-axis indices [2.138839, 2.212639, 2.212639]. HfO₂=2.056, SiO₂=1.444 and Si=3.476 were fixed optical indices; LN and Au dispersion were retained. The original LN optical permittivity samples are in `materials/`.

HFSS needs independently sourced RF-frequency dielectric tensors/losses for LN and HfO₂, SiO₂ electrical properties, Si conductivity/resistivity and RF Au conductivity/model. **Do not use optical n² as the RF dielectric constant**, especially for the high-k HfO₂ coating. No RF values or Pockels coefficients are assumed in this handoff.

Crystal mapping is MODE x=crystal Z (extraordinary), MODE y=crystal X, MODE z=crystal Y (propagation). Optical anisotropy does not determine ferroelectric-domain polarity. Record domain orientation separately and transform the EO tensor in all three indices.

## RF export and helper input contract

1. Build the selected-width RF geometry with documented electrical materials and converged RF boundaries/mesh.
2. Establish terminal voltage **V_signal−V_ground** at the RF slice/reference plane. Convert RF field amplitude to E_RF/V_terminal. A nominal 1 W port excitation is not automatically a 1 V terminal excitation. Record de-embedding, peak versus RMS and any differential drive convention.
3. Register axes/origin to MODE, then export a rectangular grid NPZ with:
   - `x_m`: increasing `[Nx_rf]` absolute MODE x coordinates.
   - `y_m`: increasing `[Ny_rf]` absolute MODE y coordinates.
   - `E_per_V`: complex `[Nx_rf,Ny_rf,3]` components in MODE xyz, units `(V/m)/V`.
   - `frequency_Hz`: scalar, 0 for electrostatic or the actual RF frequency.
4. Fill `hfss_inputs/rf_metadata_TEMPLATE.json` with actual sources and conventions. The helper expects peak terminal volts and `exp(-i*omega*t)`. If an HFSS export uses the opposite time convention, convert it consistently before evaluation. Document the conversion, slice and terminal reference.
5. Supply a NumPy `.npy` **full** tensor `[3,3,3]` with `r[i,j,k]` in **m/V**, defining `delta(1/epsr)_ij = sum_k r_ijk E_RF,k`. Convert pm/V to m/V. The first two indices must be symmetric. Resolve contracted/Voigt off-diagonal conventions explicitly before constructing the full tensor. `--tensor-axes crystal` applies the provided three-index rotation; `--tensor-axes mode` uses an already transformed tensor.

Example command after those real inputs exist:

```sh
python3 scripts/compute_eo_overlap.py \
  --optical optical_fields/w1p2_PRIMARY_Si100_Hf200_BOX4p7_1550nm.mat \
  --rf hfss_inputs/w1p2_registered_per_volt.npz \
  --metadata hfss_inputs/w1p2_metadata.json \
  --tensor hfss_inputs/r_crystal_m_per_V.npy --tensor-axes crystal \
  --output rf_results/w1p2_eo_response.json
```

The RF grid must cover every LN-intersecting optical integration cell, including its sample node. Missing RF coverage raises an error; it is not silently replaced by zero. Interpolation across a dielectric boundary can smear the normal RF E component: prefer LN-side samples and check RF/interpolation/interface convergence.

## EO calculation and arm conventions

With peak optical phasors and the stated time-average power, the helper uses:

```
delta_eta_ij / V = sum_k r_ijk (E_RF,k / V)
delta_epsilon_abs,ij / V = −epsilon0 * epsr_i * epsr_j * delta_eta_ij / V
kappa = d(beta)/dV = omega_opt/(4 P) * integral_LN Eopt* · (delta_epsilon_abs/V) · Eopt dA
VpiL_single_arm = pi / |kappa|       [V m]; multiply by 100 for [V cm].
```

This is a first-order **conjugated-field, weak-loss approximation**, not a general adjoint perturbation solution for the lossy metal-containing waveguide. Validate the approximation against a tracked finite-bias optical solve if quantitative precision requires it. The synthetic plane-wave test checks the expected scalar Pockels limit and power factor, not the device's physical EO efficiency.

The returned complex kappa preserves local RF phase and voltage polarity. In electrostatic work, inspect its real phase response; at finite RF frequency the reported magnitude VπL is a local per-terminal-volt response. A dimensionless “overlap factor” has several conventions: define one explicitly rather than calling the LN power fraction Gamma_EO.

For an MZI, obtain the **signed** phase coefficients of both arms relative to the same external drive voltage: `kappa_diff = kappa_A − kappa_B`, then `VpiL_MZI = pi/|kappa_diff|`. Apply a factor of two only after demonstrating equal-and-opposite arm responses under that voltage convention. This package supplies one arm and does not impose push-pull operation.

VπL does not require choosing an interaction length. To obtain Vπ, provide the actual interaction length and divide with consistent units. No length is assumed here.

## Additional computations enabled

The fields and LN optical permittivity support component-resolved EO coupling, optical power confinement, intensity-defined effective area, and independent field/geometry checks. The supplied carrier group indices support comparison with an independently extracted RF phase index. Microwave bandwidth/traveling-wave response still requires RF propagation/attenuation, terminal impedances/reflections, interaction length and drive normalization. Do not double-count longitudinal RF phase if it is already present in a sampled HFSS field. Two widths at one carrier wavelength do not establish broadband optical dispersion or a width-sweep optimum.

Report physical RF results only after documenting RF mesh/domain convergence, voltage normalization, crystal/tensor mapping, optical/RF registration and interface-overlap sensitivity. Optical loss and open-boundary leakage remain outside the verified scope of this package.

## Reference for the material-to-EO workflow

[Ansys: Thin Film Lithium Niobate Electro-Optic Phase Modulator](https://optics.ansys.com/hc/en-us/articles/19435937674387-Thin-Film-Lithium-Niobate-Electro-Optic-Phase-Modulator) describes the inverse-permittivity Pockels update, tensor orientation, electrical-to-optical field transfer and phase-shift extraction. Its example geometry and material numbers are not substituted into this study. The power convention and perturbation normalization used by this package are defined above and checked by `scripts/test_eo_math.py`.

## Optical-only EO weighting kernels

Each `*_optical_EO_kernel.npz` contains absolute LN-intersecting sample coordinates and `K_per_delta_eta_rad_per_m[N,3,3]`, including cell-area weights and the optical power/frequency factors. With a real full Pockels tensor and the actual registered RF field per terminal volt, form `delta_eta_per_V[n,i,j] = sum_k r_mode[i,j,k]*E_RF_per_V[n,k]`, then sum `K[n,i,j]*delta_eta_per_V[n,i,j]` over n,i,j to obtain complex d(beta)/dV. Do not apply area weights or the optical frequency factor a second time. Kernel entries alone are not Gamma_EO or VπL. LN-intersecting nodal cells can sample near an interface; the same LN-side field and convergence considerations as the MAT quadrature apply.
