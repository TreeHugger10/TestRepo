# Tantafundamentals

Archive of Adnan's latest local stem-width optical test, saved November 23, 2026. The script and five MAT result files are unchanged copies. The solved MODE project is included with lossless gzip compression.

## Simulation

`RUN_STEM_SW5_WG1_GL5_GU3_1550.lsf` tests 5 um electrode stems around a 1 um lithium-tantalate waveguide at 1550 nm. The stems widen outward while the lower inner gap stays at 5 um and the upper cap gap stays at 3 um. The lateral solver window is -10 to +10 um.

The saved result is neff = 1.8780186942501373 + 1.2463884346239889e-6 i, with modal attenuation 0.43884978268462393 dB/cm. The saved mode-tracking and wider-stem material-map checks passed. Mesh, domain, and PML convergence remain unqualified; group index is unavailable for this single-wavelength run. Modal attenuation has not been isolated as stem-only metal absorption.

## Included files

- `RUN_STEM_SW5_WG1_GL5_GU3_1550.lsf`: original test script.
- `STEM_SW5_WG1_GL5_GU3_X10_COMMON_R1.lms.gz`: compressed solved MODE project.
- `STEM_SW5_WG1_GL5_GU3_X10_COMMON_R1.mat`: summary and validation flags.
- `STEM_SW5_WG1_GL5_GU3_X10_COMMON_R1_FIELDS.mat`: optical fields and metadata.
- `STEM_SW5_WG1_GL5_GU3_X10_COMMON_R1_GEOMETRY.mat`: geometry audit.
- `STEM_SW5_WG1_GL5_GU3_X10_COMMON_R1_MATERIAL_1550.mat`: meshed material-map audit.
- `STEM_SW5_WG1_GL5_GU3_X10_COMMON_R1_P1.mat`: mode-selection audit.

## Open the saved project

From this directory, restore the original MODE file while retaining the archive:

```sh
gzip -dk STEM_SW5_WG1_GL5_GU3_X10_COMMON_R1.lms.gz
sha256sum -c SHA256SUMS
```

Open the restored `.lms` file in Lumerical MODE. `SHA256SUMS` records the hashes of all seven original files, including the decompressed project. The restored large `.lms` is ignored by Git; its compressed copy is tracked.

## Script dependencies and provenance

The script retains its original absolute paths. Rerunning it requires the original 2 um stem parent project and reference fields named in the script, which are not part of this seven-file archive. Update paths and supply those dependencies before rerunning. No simulation was rerun or modified for this upload.

Source script: `/home/prathersim/Documents/Adnan/StemElectrode-5um/RUN_STEM_SW5_WG1_GL5_GU3_1550.lsf`.

Source results: `/home/prathersim/Documents/Adnan/newSimulation_10.11.26/STEM_SW5_WG1_GL5_GU3_X10_COMMON_R1*`.

Local copies: `/home/prathersim/Downloads/Tantafundamentals`.
