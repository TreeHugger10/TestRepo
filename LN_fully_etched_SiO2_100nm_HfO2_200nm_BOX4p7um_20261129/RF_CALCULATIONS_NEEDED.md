# RF calculations still required

The current optical data are complete. The following physical calculations cannot be inferred from optical mode images or group index alone and have not been calculated here.

1. Build both ridge widths using the bilayer geometry and nonoverlapping material volumes in `geometry.json`. Establish the actual CPW/grounds/ports, physical Si thickness/resistivity and longitudinal geometry. Optical construction extents and z spans are not physical RF device specifications.
2. Supply documented RF-frequency LN dielectric tensor, SiO₂/HfO₂ permittivity and dielectric loss, Si electrical properties, and Au electrical model. The fixed optical n values are not RF permittivities.
3. Supply the full LN Pockels tensor in m/V with domain orientation, frequency/clamped convention and source. The MDF contains linear optical data, not an EO tensor.
4. Export electrostatic or RF E-field vectors at a transverse slice for each width, normalized by the actual signal-minus-ground terminal voltage. Define peak/RMS, reference plane and any de-embedding. A 1 W RF port drive is not a 1 V terminal excitation. Convert to MODE axes and metres, including time convention.
5. For frequency-dependent RF index/impedance/loss, export the matched mode's propagation constant, modal impedance and S parameters versus frequency. A 10–110 GHz sweep would match the type of study in Adnan's slides, but no sweep has been assumed to exist.
6. Use `scripts/compute_eo_overlap.py` with the new optical MATs, registered RF grid and tensor to calculate per-volt phase response and single-arm VπL. Use both arms' signed responses if calculating MZI/push-pull VπL; no factor of two is presumed.
7. Compare actual RF phase index to the optical group indices in `results/optical_summary.csv`. These group indices are target RF indices for velocity matching, not measured or calculated RF indices. Specify active length and terminal loading before calculating Vπ or traveling-wave bandwidth.

RF metadata template: `hfss_inputs/rf_metadata_TEMPLATE.json`. Missing fields and coefficients are deliberately not filled with guessed values. Literature-based approximate electrical modeling requires an explicit choice of parameter set and method, which must be reported as a model rather than an HFSS result.
