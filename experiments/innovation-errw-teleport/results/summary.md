# ERRW with uniform teleportation: summary

Early-window β at δw = 0 for selected teleport probabilities p, the p* at which β
matches the literature (δw = 0), and δw* at p = 0.01. Graph: N concepts (all), LCC = largest component.

## co-occurrence ERRW

| domain | N / LCC | lit β | β p=0 | β p=0.01 | β p=0.1 | β p=0.3 | β p=1 | p* (δw=0) | δw* at p=0 | δw* at p=0.01 | found in T tokens p=0 → 0.1 | outside LCC at p=0.1 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| signaling | 1982 / 1951 | 0.868 | 0.919 | 0.917 | 0.930 | 0.946 | 0.959 | – | 22.8 | 21.5 | 1334 → 1483 | 14 |
| arxivdigestables | 9196 / 7447 | 0.990 | 0.914 | 0.907 | 0.956 | 0.977 | 0.983 | – | none | none | 3870 → 5161 | 847 |
| llm-post-training | 2276 / 2251 | 0.975 | 0.939 | 0.934 | 0.949 | 0.962 | 0.973 | – | none | none | 1300 → 1430 | 14 |
| immunology | 730 / 685 | 0.928 | 0.896 | 0.893 | 0.910 | 0.933 | 0.952 | 0.237 | none | none | 453 → 508 | 18 |
| moire-materials | 1077 / 1010 | 0.981 | 0.906 | 0.900 | 0.944 | 0.963 | 0.969 | – | none | none | 545 → 635 | 32 |
| scientific-computing | 729 / 46 | 1.000 | 0.575 | 0.605 | 0.849 | 0.954 | 0.966 | – | none | none | 46 → 323 | 298 |
| superconductivity | 582 / 282 | 0.993 | 0.712 | 0.747 | 0.898 | 0.952 | 0.964 | – | none | none | 137 → 299 | 145 |
| surfactants | 417 / 323 | 0.992 | 0.785 | 0.779 | 0.909 | 0.942 | 0.956 | – | none | none | 148 → 228 | 43 |
| gwas-drug-targets | 318 / 238 | 0.932 | 0.736 | 0.762 | 0.873 | 0.919 | 0.941 | 0.373 | none | none | 104 → 166 | 33 |
| collective-dynamics | 160 / 104 | 1.000 | 0.768 | 0.824 | 0.845 | 0.934 | 0.935 | – | none | none | 64 → 86 | 23 |
| gene-regulatory-networks | 141 / 22 | 0.981 | 0.532 | 0.588 | 0.764 | 0.911 | 0.946 | – | none | none | 20 → 63 | 50 |

## weighted claim-graph ERRW

| domain | N / LCC | lit β | β p=0 | β p=0.01 | β p=0.1 | β p=0.3 | β p=1 | p* (δw=0) | δw* at p=0 | δw* at p=0.01 | found in T tokens p=0 → 0.1 | outside LCC at p=0.1 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| signaling | 1982 / 1773 | 0.868 | 0.866 | 0.854 | 0.888 | 0.926 | 0.959 | 0.0228 | none | none | 975 → 1199 | 86 |
| arxivdigestables | 9196 / 4004 | 0.990 | 0.861 | 0.765 | 0.924 | 0.966 | 0.983 | – | none | none | 1882 → 3185 | 1451 |
| llm-post-training | 2276 / 1390 | 0.975 | 0.827 | 0.778 | 0.880 | 0.936 | 0.973 | – | none | none | 639 → 862 | 232 |
| immunology | 730 / 602 | 0.928 | 0.837 | 0.799 | 0.864 | 0.925 | 0.952 | 0.33 | none | none | 311 → 396 | 44 |
| moire-materials | 1077 / 323 | 0.981 | 0.780 | 0.664 | 0.815 | 0.904 | 0.967 | – | none | none | 215 → 310 | 170 |
| scientific-computing | 729 / 14 | 1.000 | 0.380 | 0.417 | 0.724 | 0.929 | 0.966 | – | none | none | 14 → 167 | 160 |
| superconductivity | 582 / 21 | 0.993 | 0.460 | 0.436 | 0.685 | 0.913 | 0.962 | – | none | none | 21 → 128 | 119 |
| surfactants | 417 / 75 | 0.992 | 0.697 | 0.612 | 0.707 | 0.911 | 0.954 | – | none | none | 53 → 104 | 72 |
| gwas-drug-targets | 318 / 61 | 0.932 | 0.669 | 0.664 | 0.738 | 0.883 | 0.946 | 0.553 | none | none | 49 → 104 | 76 |
| collective-dynamics | 160 / 13 | 1.000 | 0.433 | 0.493 | 0.619 | 0.840 | 0.937 | – | none | none | 13 → 38 | 30 |
| gene-regulatory-networks | 141 / 15 | 0.981 | 0.565 | 0.580 | 0.735 | 0.907 | 0.932 | – | none | none | 15 → 46 | 37 |

## Heaps fit: walks of T vs 2T tokens

2T walks are fitted on windows scaled by 2 ([20, 2 early_t] and [20, 2T]), i.e. two walk steps
per literature token; the literature keeps [10, early_t]. Cells: T → 2T.

| domain | walk | lit β | β p=0 | β p=0.1 | β p=1 | p* (δw=0) | δw* at p=0 |
|---|---|---|---|---|---|---|---|
| signaling | cooccurrence | 0.868 | 0.919 → 0.867 | 0.930 → 0.881 | 0.959 → 0.920 | – → 0.00153 | 22.8 → 0.199 |
| signaling | claim | 0.868 | 0.866 → 0.829 | 0.888 → 0.865 | 0.959 → 0.920 | 0.0228 → 0.115 | none → none |
| arxivdigestables | cooccurrence | 0.990 | 0.914 → 0.911 | 0.956 → 0.956 | 0.983 → 0.967 | – → – | none → none |
| arxivdigestables | claim | 0.990 | 0.861 → 0.886 | 0.924 → 0.930 | 0.983 → 0.966 | – → – | none → none |
| llm-post-training | cooccurrence | 0.975 | 0.939 → 0.912 | 0.949 → 0.929 | 0.973 → 0.946 | – → – | none → none |
| llm-post-training | claim | 0.975 | 0.827 → 0.879 | 0.880 → 0.879 | 0.973 → 0.947 | – → – | none → none |
| immunology | cooccurrence | 0.928 | 0.896 → 0.843 | 0.910 → 0.868 | 0.952 → 0.904 | 0.237 → – | none → none |
| immunology | claim | 0.928 | 0.837 → 0.803 | 0.864 → 0.857 | 0.952 → 0.905 | 0.33 → – | none → none |
| moire-materials | cooccurrence | 0.981 | 0.906 → 0.887 | 0.944 → 0.917 | 0.969 → 0.938 | – → – | none → none |
| moire-materials | claim | 0.981 | 0.780 → 0.826 | 0.815 → 0.849 | 0.967 → 0.937 | – → – | none → none |
| scientific-computing | cooccurrence | 1.000 | 0.575 → 0.452 | 0.849 → 0.888 | 0.966 → 0.936 | – → – | none → none |
| scientific-computing | claim | 1.000 | 0.380 → 0.220 | 0.724 → 0.814 | 0.966 → 0.935 | – → – | none → none |
| superconductivity | cooccurrence | 0.993 | 0.712 → 0.730 | 0.898 → 0.914 | 0.964 → 0.930 | – → – | none → none |
| superconductivity | claim | 0.993 | 0.460 → 0.365 | 0.685 → 0.781 | 0.962 → 0.925 | – → – | none → none |
| surfactants | cooccurrence | 0.992 | 0.785 → 0.717 | 0.909 → 0.896 | 0.956 → 0.917 | – → – | none → none |
| surfactants | claim | 0.992 | 0.697 → 0.616 | 0.707 → 0.755 | 0.954 → 0.916 | – → – | none → none |
| gwas-drug-targets | cooccurrence | 0.932 | 0.736 → 0.716 | 0.873 → 0.860 | 0.941 → 0.905 | 0.373 → – | none → none |
| gwas-drug-targets | claim | 0.932 | 0.669 → 0.627 | 0.738 → 0.789 | 0.946 → 0.906 | 0.553 → – | none → none |
| collective-dynamics | cooccurrence | 1.000 | 0.768 → 0.747 | 0.845 → 0.831 | 0.935 → 0.883 | – → – | none → none |
| collective-dynamics | claim | 1.000 | 0.433 → 0.364 | 0.619 → 0.660 | 0.937 → 0.883 | – → – | none → none |
| gene-regulatory-networks | cooccurrence | 0.981 | 0.532 → 0.321 | 0.764 → 0.754 | 0.946 → 0.847 | – → – | none → none |
| gene-regulatory-networks | claim | 0.981 | 0.565 → 0.396 | 0.735 → 0.760 | 0.932 → 0.868 | – → – | none → none |

## Discovery order (walks of T tokens, δw = 0): walk ρ / strength ρ on the same concepts (concepts found)

| domain | walk | p=0 | p=0.01 | p=0.1 | p=0.3 | p=1 |
|---|---|---|---|---|---|---|
| signaling | cooccurrence | +0.15 / +0.30 (1334) | +0.16 / +0.30 (1346) | +0.14 / +0.30 (1483) | +0.11 / +0.27 (1622) | +0.00 / +0.21 (1774) |
| signaling | claim | +0.25 / +0.53 (975) | +0.25 / +0.54 (963) | +0.21 / +0.52 (1203) | +0.14 / +0.48 (1464) | -0.00 / +0.42 (1774) |
| arxivdigestables | cooccurrence | +0.02 / +0.10 (3856) | +0.01 / +0.09 (3862) | +0.01 / +0.03 (5155) | +0.01 / +0.02 (5850) | +0.00 / +0.01 (6317) |
| arxivdigestables | claim | +0.02 / +0.12 (1908) | -0.00 / +0.08 (1550) | +0.01 / +0.02 (3178) | +0.01 / +0.01 (4725) | -0.00 / +0.00 (6315) |
| llm-post-training | cooccurrence | +0.02 / +0.03 (1294) | +0.03 / +0.02 (1320) | +0.02 / +0.01 (1429) | +0.02 / +0.00 (1530) | +0.00 / -0.01 (1645) |
| llm-post-training | claim | +0.08 / +0.07 (639) | +0.07 / +0.07 (528) | +0.04 / +0.04 (866) | +0.03 / +0.03 (1237) | +0.01 / +0.02 (1650) |
| immunology | cooccurrence | +0.11 / +0.26 (449) | +0.11 / +0.25 (448) | +0.09 / +0.23 (508) | +0.08 / +0.21 (564) | +0.00 / +0.16 (616) |
| immunology | claim | +0.14 / +0.41 (310) | +0.13 / +0.42 (296) | +0.14 / +0.41 (396) | +0.10 / +0.39 (500) | +0.01 / +0.34 (617) |
| moire-materials | cooccurrence | +0.06 / +0.05 (542) | +0.02 / +0.04 (549) | +0.03 / -0.02 (636) | +0.03 / -0.06 (691) | -0.00 / -0.10 (739) |
| moire-materials | claim | +0.05 / +0.16 (212) | +0.05 / +0.18 (137) | +0.04 / +0.08 (308) | +0.03 / +0.06 (525) | +0.01 / +0.02 (742) |
| scientific-computing | cooccurrence | -0.10 / -0.09 (45) | -0.23 / +0.09 (102) | -0.02 / +0.06 (323) | -0.01 / +0.06 (422) | -0.00 / +0.05 (463) |
| scientific-computing | claim | +0.46 / +0.08 (14) | +0.03 / +0.03 (32) | -0.01 / +0.01 (165) | +0.01 / +0.00 (318) | -0.00 / +0.01 (462) |
| superconductivity | cooccurrence | +0.05 / +0.15 (141) | -0.07 / +0.13 (161) | -0.04 / +0.10 (293) | -0.01 / +0.12 (354) | -0.00 / +0.12 (379) |
| superconductivity | claim | +0.07 / +0.16 (21) | -0.11 / +0.02 (31) | -0.01 / -0.02 (130) | +0.00 / -0.01 (254) | +0.01 / -0.01 (379) |
| surfactants | cooccurrence | -0.02 / +0.31 (144) | -0.08 / +0.24 (153) | -0.01 / +0.09 (222) | +0.03 / +0.12 (257) | -0.01 / +0.12 (275) |
| surfactants | claim | +0.33 / +0.04 (52) | +0.29 / +0.04 (41) | +0.04 / -0.05 (103) | +0.05 / -0.05 (188) | +0.01 / -0.06 (275) |
| gwas-drug-targets | cooccurrence | +0.05 / -0.18 (104) | +0.05 / -0.18 (112) | +0.00 / -0.18 (163) | +0.02 / -0.19 (198) | +0.00 / -0.22 (221) |
| gwas-drug-targets | claim | -0.01 / +0.14 (50) | +0.15 / +0.17 (48) | +0.06 / +0.17 (103) | +0.05 / +0.13 (160) | +0.02 / +0.12 (221) |
| collective-dynamics | cooccurrence | -0.03 / -0.42 (66) | -0.05 / -0.46 (61) | -0.12 / -0.50 (84) | -0.00 / -0.47 (98) | -0.01 / -0.48 (104) |
| collective-dynamics | claim | +0.61 / +0.30 (13) | +0.16 / +0.13 (15) | -0.08 / -0.05 (38) | -0.03 / -0.03 (72) | -0.01 / -0.04 (103) |
| gene-regulatory-networks | cooccurrence | -0.09 / -0.23 (20) | +0.01 / -0.29 (28) | +0.03 / -0.29 (64) | -0.00 / -0.29 (84) | -0.01 / -0.32 (95) |
| gene-regulatory-networks | claim | +0.27 / +0.59 (15) | -0.25 / +0.34 (18) | -0.17 / +0.12 (45) | -0.03 / +0.12 (72) | -0.02 / +0.11 (94) |

## Walk length: T tokens vs 2T tokens (δw = 0)

Each cell: concepts found, walk ρ / strength ρ on the same concepts.

### p = 0

| domain | T | walk | T tokens | 2T tokens |
|---|---|---|---|---|
| signaling | 4471 | cooccurrence | 1334, +0.15 / +0.30 | 1611, +0.15 / +0.25 |
| signaling | 4471 | claim | 975, +0.25 / +0.53 | 1285, +0.28 / +0.49 |
| arxivdigestables | 10664 | cooccurrence | 3856, +0.02 / +0.10 | 5441, +0.03 / +0.08 |
| arxivdigestables | 10664 | claim | 1908, +0.02 / +0.12 | 2693, +0.01 / +0.11 |
| llm-post-training | 2931 | cooccurrence | 1294, +0.02 / +0.03 | 1770, +0.01 / +0.00 |
| llm-post-training | 2931 | claim | 639, +0.08 / +0.07 | 917, +0.05 / +0.06 |
| immunology | 1355 | cooccurrence | 449, +0.11 / +0.26 | 562, +0.10 / +0.19 |
| immunology | 1355 | claim | 310, +0.14 / +0.41 | 419, +0.16 / +0.38 |
| moire-materials | 1248 | cooccurrence | 542, +0.06 / +0.05 | 754, +0.00 / -0.01 |
| moire-materials | 1248 | claim | 212, +0.05 / +0.16 | 275, +0.03 / +0.14 |
| scientific-computing | 737 | cooccurrence | 45, -0.10 / -0.09 | 46, -0.08 / -0.11 |
| scientific-computing | 737 | claim | 14, +0.46 / +0.08 | 14, +0.42 / +0.10 |
| superconductivity | 611 | cooccurrence | 141, +0.05 / +0.15 | 194, +0.03 / +0.14 |
| superconductivity | 611 | claim | 21, +0.07 / +0.16 | 21, +0.07 / +0.16 |
| surfactants | 448 | cooccurrence | 144, -0.02 / +0.31 | 212, +0.03 / +0.34 |
| surfactants | 448 | claim | 52, +0.33 / +0.04 | 67, +0.28 / +0.06 |
| gwas-drug-targets | 375 | cooccurrence | 104, +0.05 / -0.18 | 146, +0.08 / -0.29 |
| gwas-drug-targets | 375 | claim | 50, -0.01 / +0.14 | 59, -0.09 / +0.14 |
| collective-dynamics | 166 | cooccurrence | 66, -0.03 / -0.42 | 81, +0.06 / -0.52 |
| collective-dynamics | 166 | claim | 13, +0.61 / +0.30 | 13, +0.63 / +0.30 |
| gene-regulatory-networks | 155 | cooccurrence | 20, -0.09 / -0.23 | 21, -0.11 / -0.22 |
| gene-regulatory-networks | 155 | claim | 15, +0.27 / +0.59 | 15, +0.28 / +0.60 |

### p = 0.1

| domain | T | walk | T tokens | 2T tokens |
|---|---|---|---|---|
| signaling | 4471 | cooccurrence | 1483, +0.14 / +0.30 | 1781, +0.13 / +0.25 |
| signaling | 4471 | claim | 1203, +0.21 / +0.52 | 1591, +0.22 / +0.47 |
| arxivdigestables | 10664 | cooccurrence | 5155, +0.01 / +0.03 | 7290, +0.01 / +0.02 |
| arxivdigestables | 10664 | claim | 3178, +0.01 / +0.02 | 5051, +0.01 / +0.01 |
| llm-post-training | 2931 | cooccurrence | 1429, +0.02 / +0.01 | 1927, +0.02 / -0.01 |
| llm-post-training | 2931 | claim | 866, +0.04 / +0.04 | 1326, +0.03 / +0.03 |
| immunology | 1355 | cooccurrence | 508, +0.09 / +0.23 | 630, +0.11 / +0.19 |
| immunology | 1355 | claim | 396, +0.14 / +0.41 | 549, +0.15 / +0.38 |
| moire-materials | 1248 | cooccurrence | 636, +0.03 / -0.02 | 876, +0.01 / -0.06 |
| moire-materials | 1248 | claim | 308, +0.04 / +0.08 | 514, +0.02 / +0.06 |
| scientific-computing | 737 | cooccurrence | 323, -0.02 / +0.06 | 496, -0.02 / +0.05 |
| scientific-computing | 737 | claim | 165, -0.01 / +0.01 | 284, +0.01 / -0.00 |
| superconductivity | 611 | cooccurrence | 293, -0.04 / +0.10 | 436, +0.02 / +0.11 |
| superconductivity | 611 | claim | 130, -0.01 / -0.02 | 223, -0.00 / -0.03 |
| surfactants | 448 | cooccurrence | 222, -0.01 / +0.09 | 323, +0.01 / +0.11 |
| surfactants | 448 | claim | 103, +0.04 / -0.05 | 177, +0.03 / -0.06 |
| gwas-drug-targets | 375 | cooccurrence | 163, +0.00 / -0.18 | 236, -0.01 / -0.21 |
| gwas-drug-targets | 375 | claim | 103, +0.06 / +0.17 | 168, +0.05 / +0.15 |
| collective-dynamics | 166 | cooccurrence | 84, -0.12 / -0.50 | 121, -0.12 / -0.51 |
| collective-dynamics | 166 | claim | 38, -0.08 / -0.05 | 63, -0.02 / -0.03 |
| gene-regulatory-networks | 155 | cooccurrence | 64, +0.03 / -0.29 | 95, +0.06 / -0.30 |
| gene-regulatory-networks | 155 | claim | 45, -0.17 / +0.12 | 74, -0.16 / +0.15 |

