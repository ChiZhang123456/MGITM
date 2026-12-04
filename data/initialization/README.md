# Original Mars cold-start inputs

These four files are unchanged bytes from the pinned [M-GITM srcData directory](https://github.com/dpawlows/MGITM/tree/278544ca392c4498e0c195765399ea4fde77b1a5/srcData).

| File | Contents | SHA-256 |
| --- | --- | --- |
| NewMarsAtm_2p5km.txt | 124 neutral-atmosphere rows; height in km, temperature in K, number densities in m⁻³ | `163386c124eb9ba22df2afd64add1c719aeb4c80843851691549992c29867f42` |
| MarsInitialIonosphere.txt | 25 levels from 100 to 220 km, electron density in cm⁻³ | `8bd04de373e416c4cc4d6a6bcf6a04ac7fd43109086fb17535b547ff58d85ca6` |
| ALBEDO_ASCII | 24-latitude by 36-longitude surface albedo | `84f505d8c0effbe9fe9badd1190faafb4c10429c1fa44ae674ad9d2aaf18d710` |
| THERMAL_ASCII | Same grid of surface thermal inertia | `f5004934e169f6ad20fd07c91420da6ac60d9d7b97d5ac7c58949653a37f9c2a` |

The raw input profiles are independent of the saved Fortran reference snapshots.
