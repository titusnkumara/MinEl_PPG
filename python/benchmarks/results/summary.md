Median F1 per database (patients on the held-out set; references: Pan-Tompkins on the ECG, CapnoBase annotations, PPG-DaLiA R peaks).

| Database | MinEl_PPG | MSPTD_PB | MSPTDfast | pyPPG |
|---|---|---|---|---|
| MIMIC Large Testing (held out) | 0.948 | 0.934 | 0.870 | 0.832 |
| MIMIC Testing | 0.916 | 0.900 | 0.785 | 0.658 |
| MIMIC Training | 0.924 | 0.914 | 0.782 | 0.665 |
| MIMIC AF | 0.826 | 0.841 | 0.613 | 0.772 |
| BIDMC | 0.987 | 0.984 | 0.773 | 0.973 |
| CapnoBase | 0.999 | 0.998 | 0.719 | 0.992 |
| PPG-DaLiA | 0.615 | 0.610 | 0.603 | 0.514 |
| **Wall-clock, all databases (16 workers)** | 0.26 s | 11.08 s | 0.29 s | 79.46 s |
| **MinEl_PPG speed-up** | - | 43x | 1x | 306x |
