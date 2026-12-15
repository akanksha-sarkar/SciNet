# ERRW with negative reinforcement: summary

Early-window β. dw* is where the walk's β crosses the literature's (none: no grid value reaches it).
β max is the largest β over dw ∈ [−10, 100].

## co-occurrence walk: Heaps fit

| domain | lit β | β at dw=0 (p=0) | β at dw=−10 (p=0) | β max p=0 / 0.01 / 0.1 | dw* p=0 / 0.01 / 0.1 | found dw=0 → −10 (p=0) |
|---|---|---|---|---|---|---|
| signaling | 0.868 | 0.918 | 0.919 | 0.926 / 0.927 / 0.932 | +18.7 / +29.5 / none | 1327 → 1375 |
| arxivdigestables | 0.990 | 0.915 | 0.933 | 0.933 / 0.914 / 0.963 | none / none / none | 3859 → 4265 |
| llm-post-training | 0.975 | 0.932 | 0.944 | 0.950 / 0.946 / 0.956 | none / none / none | 1295 → 1364 |
| immunology | 0.928 | 0.897 | 0.900 | 0.914 / 0.908 / 0.923 | none / none / none | 452 → 480 |
| moire-materials | 0.981 | 0.897 | 0.910 | 0.912 / 0.919 / 0.948 | none / none / none | 542 → 578 |
| scientific-computing | 1.000 | 0.599 | 0.587 | 0.600 / 0.628 / 0.880 | none / none / none | 46 → 46 |
| superconductivity | 0.993 | 0.712 | 0.772 | 0.772 / 0.777 / 0.907 | none / none / none | 145 → 170 |
| surfactants | 0.992 | 0.808 | 0.782 | 0.828 / 0.812 / 0.907 | none / none / none | 151 → 164 |
| gwas-drug-targets | 0.932 | 0.776 | 0.793 | 0.806 / 0.804 / 0.882 | none / none / none | 105 → 126 |
| collective-dynamics | 1.000 | 0.809 | 0.795 | 0.819 / 0.828 / 0.894 | none / none / none | 62 → 67 |
| gene-regulatory-networks | 0.981 | 0.541 | 0.591 | 0.591 / 0.623 / 0.800 | none / none / none | 20 → 22 |

## claim graph walk: Heaps fit

| domain | lit β | β at dw=0 (p=0) | β at dw=−10 (p=0) | β max p=0 / 0.01 / 0.1 | dw* p=0 / 0.01 / 0.1 | found dw=0 → −10 (p=0) |
|---|---|---|---|---|---|---|
| signaling | 0.868 | 0.865 | 0.884 | 0.884 / 0.874 / 0.907 | -0.0232 / -0.711 / +5.59 | 974 → 1473 |
| arxivdigestables | 0.990 | 0.868 | 0.845 | 0.901 / 0.785 / 0.921 | none / none / none | 1872 → 2767 |
| llm-post-training | 0.975 | 0.827 | 0.892 | 0.892 / 0.823 / 0.903 | none / none / none | 638 → 968 |
| immunology | 0.928 | 0.829 | 0.864 | 0.864 / 0.856 / 0.896 | none / none / none | 307 → 468 |
| moire-materials | 0.981 | 0.761 | 0.807 | 0.874 / 0.720 / 0.850 | none / none / none | 213 → 294 |
| scientific-computing | 1.000 | 0.378 | 0.306 | 0.385 / 0.421 / 0.838 | none / none / none | 14 → 14 |
| superconductivity | 0.993 | 0.497 | 0.433 | 0.531 / 0.463 / 0.826 | none / none / none | 21 → 21 |
| surfactants | 0.992 | 0.622 | 0.741 | 0.778 / 0.683 / 0.796 | none / none / none | 56 → 71 |
| gwas-drug-targets | 0.932 | 0.667 | 0.752 | 0.809 / 0.750 / 0.787 | none / none / none | 50 → 59 |
| collective-dynamics | 1.000 | 0.456 | 0.534 | 0.613 / 0.594 / 0.745 | none / none / none | 13 → 13 |
| gene-regulatory-networks | 0.981 | 0.608 | 0.674 | 0.689 / 0.691 / 0.747 | none / none / none | 15 → 15 |

## Discovery order (walks of T tokens): walk ρ / strength ρ on the same concepts (concepts found)

| domain | walk | p | dw = 0 | dw = −10 | dw* |
|---|---|---|---|---|---|
| signaling | cooccurrence | 0 | +0.15 / +0.30 (1334) | +0.15 / +0.29 (1371) | dw=+18.7: +0.11 / +0.39 (804) |
| signaling | cooccurrence | 0.1 | +0.14 / +0.29 (1478) | +0.14 / +0.29 (1516) | – |
| signaling | claim | 0 | +0.26 / +0.53 (975) | +0.27 / +0.47 (1470) | dw=-0.0232: +0.25 / +0.53 (981) |
| signaling | claim | 0.1 | +0.20 / +0.52 (1197) | +0.22 / +0.48 (1513) | dw=+5.59: +0.16 / +0.55 (853) |
| arxivdigestables | cooccurrence | 0 | +0.01 / +0.11 (3857) | +0.01 / +0.10 (4266) | – |
| arxivdigestables | cooccurrence | 0.1 | +0.01 / +0.04 (5145) | +0.02 / +0.03 (5428) | – |
| arxivdigestables | claim | 0 | +0.01 / +0.12 (1873) | +0.01 / +0.10 (2767) | – |
| arxivdigestables | claim | 0.1 | +0.00 / +0.02 (3187) | +0.02 / +0.02 (3859) | – |
| llm-post-training | cooccurrence | 0 | +0.02 / +0.03 (1293) | +0.03 / +0.02 (1370) | – |
| llm-post-training | cooccurrence | 0.1 | +0.03 / +0.01 (1429) | +0.01 / +0.01 (1481) | – |
| llm-post-training | claim | 0 | +0.05 / +0.06 (638) | +0.05 / +0.04 (971) | – |
| llm-post-training | claim | 0.1 | +0.04 / +0.04 (861) | +0.03 / +0.03 (1065) | – |
| immunology | cooccurrence | 0 | +0.12 / +0.25 (452) | +0.11 / +0.24 (479) | – |
| immunology | cooccurrence | 0.1 | +0.09 / +0.23 (510) | +0.11 / +0.22 (529) | – |
| immunology | claim | 0 | +0.14 / +0.42 (308) | +0.15 / +0.38 (463) | – |
| immunology | claim | 0.1 | +0.13 / +0.42 (397) | +0.14 / +0.38 (502) | – |
| moire-materials | cooccurrence | 0 | +0.02 / +0.04 (543) | +0.01 / +0.03 (575) | – |
| moire-materials | cooccurrence | 0.1 | +0.03 / -0.02 (633) | +0.02 / -0.03 (655) | – |
| moire-materials | claim | 0 | +0.05 / +0.16 (214) | +0.06 / +0.13 (295) | – |
| moire-materials | claim | 0.1 | +0.04 / +0.09 (308) | +0.03 / +0.09 (353) | – |
| scientific-computing | cooccurrence | 0 | -0.09 / -0.09 (46) | -0.10 / -0.11 (46) | – |
| scientific-computing | cooccurrence | 0.1 | -0.01 / +0.06 (325) | +0.01 / +0.06 (341) | – |
| scientific-computing | claim | 0 | +0.35 / +0.09 (14) | +0.25 / +0.12 (14) | – |
| scientific-computing | claim | 0.1 | +0.00 / +0.01 (162) | -0.00 / +0.01 (172) | – |
| superconductivity | cooccurrence | 0 | +0.01 / +0.17 (145) | +0.03 / +0.16 (173) | – |
| superconductivity | cooccurrence | 0.1 | +0.01 / +0.11 (295) | +0.01 / +0.11 (314) | – |
| superconductivity | claim | 0 | +0.06 / +0.18 (21) | +0.02 / +0.18 (21) | – |
| superconductivity | claim | 0.1 | -0.03 / -0.01 (127) | +0.01 / -0.02 (134) | – |
| surfactants | cooccurrence | 0 | +0.04 / +0.29 (143) | +0.01 / +0.33 (172) | – |
| surfactants | cooccurrence | 0.1 | +0.00 / +0.11 (225) | -0.02 / +0.12 (236) | – |
| surfactants | claim | 0 | +0.34 / +0.06 (52) | +0.17 / +0.08 (71) | – |
| surfactants | claim | 0.1 | +0.06 / -0.03 (103) | +0.07 / -0.04 (116) | – |
| gwas-drug-targets | cooccurrence | 0 | +0.06 / -0.17 (102) | +0.13 / -0.24 (127) | – |
| gwas-drug-targets | cooccurrence | 0.1 | +0.00 / -0.20 (165) | +0.05 / -0.17 (174) | – |
| gwas-drug-targets | claim | 0 | +0.00 / +0.16 (49) | +0.14 / +0.13 (59) | – |
| gwas-drug-targets | claim | 0.1 | +0.05 / +0.16 (104) | +0.05 / +0.17 (123) | – |
| collective-dynamics | cooccurrence | 0 | +0.02 / -0.47 (66) | +0.00 / -0.45 (67) | – |
| collective-dynamics | cooccurrence | 0.1 | -0.09 / -0.50 (85) | -0.01 / -0.50 (87) | – |
| collective-dynamics | claim | 0 | +0.64 / +0.28 (13) | +0.59 / +0.30 (13) | – |
| collective-dynamics | claim | 0.1 | -0.05 / -0.03 (37) | -0.11 / -0.02 (41) | – |
| gene-regulatory-networks | cooccurrence | 0 | -0.02 / -0.23 (20) | -0.13 / -0.24 (22) | – |
| gene-regulatory-networks | cooccurrence | 0.1 | +0.03 / -0.29 (64) | +0.07 / -0.31 (67) | – |
| gene-regulatory-networks | claim | 0 | +0.23 / +0.61 (15) | +0.28 / +0.59 (15) | – |
| gene-regulatory-networks | claim | 0.1 | -0.19 / +0.13 (46) | -0.20 / +0.16 (53) | – |

## Burstiness: median inter-event time and mean entropy (real / loc reshuffle)

Lower entropy and shorter gaps than loc = bursty.

| domain | sequence | median Δt real / loc | entropy real / loc |
|---|---|---|---|
| signaling | data | 282 / 291 | 0.647 / 0.649 |
| signaling | cooccurrence/p=0/dw* (dw=+18.7) | 2 / 10 | 0.608 / 0.768 |
| signaling | cooccurrence/p=0/dw=0 (dw=+0) | 388 / 437 | 0.636 / 0.679 |
| signaling | cooccurrence/p=0/dw=-10 (dw=-10) | 462 / 465 | 0.667 / 0.679 |
| signaling | cooccurrence/p=0.01/dw* (dw=+29.5) | 4 / 145 | 0.457 / 0.721 |
| signaling | claim/p=0/dw* (dw=-0.0232) | 58 / 194 | 0.567 / 0.719 |
| signaling | claim/p=0/dw=0 (dw=+0) | 66 / 187 | 0.582 / 0.729 |
| signaling | claim/p=0/dw=-10 (dw=-10) | 81 / 239 | 0.509 / 0.665 |
| signaling | claim/p=0.01/dw* (dw=-0.711) | 97 / 198 | 0.574 / 0.704 |
| signaling | claim/p=0.1/dw* (dw=+5.59) | 2 / 154 | 0.408 / 0.691 |
| arxivdigestables | data | 769 / 822 | 0.531 / 0.552 |
| arxivdigestables | cooccurrence/p=0/dw=0 (dw=+0) | 30 / 769 | 0.373 / 0.552 |
| arxivdigestables | cooccurrence/p=0/dw=-10 (dw=-10) | 32 / 840 | 0.344 / 0.525 |
| arxivdigestables | claim/p=0/dw=0 (dw=+0) | 4 / 170 | 0.328 / 0.599 |
| arxivdigestables | claim/p=0/dw=-10 (dw=-10) | 2 / 235 | 0.203 / 0.562 |
| llm-post-training | data | 132 / 147 | 0.548 / 0.576 |
| llm-post-training | cooccurrence/p=0/dw=0 (dw=+0) | 259 / 337 | 0.513 / 0.612 |
| llm-post-training | cooccurrence/p=0/dw=-10 (dw=-10) | 201 / 337 | 0.469 / 0.568 |
| llm-post-training | claim/p=0/dw=0 (dw=+0) | 4 / 76 | 0.318 / 0.611 |
| llm-post-training | claim/p=0/dw=-10 (dw=-10) | 3 / 84 | 0.284 / 0.538 |
| immunology | data | 116 / 124 | 0.605 / 0.597 |
| immunology | cooccurrence/p=0/dw=0 (dw=+0) | 98 / 131 | 0.575 / 0.648 |
| immunology | cooccurrence/p=0/dw=-10 (dw=-10) | 126 / 154 | 0.581 / 0.627 |
| immunology | claim/p=0/dw=0 (dw=+0) | 5 / 52 | 0.455 / 0.638 |
| immunology | claim/p=0/dw=-10 (dw=-10) | 6 / 80 | 0.382 / 0.603 |
| moire-materials | data | 95 / 106 | 0.653 / 0.675 |
| moire-materials | cooccurrence/p=0/dw=0 (dw=+0) | 64 / 141 | 0.440 / 0.557 |
| moire-materials | cooccurrence/p=0/dw=-10 (dw=-10) | 83 / 153 | 0.469 / 0.550 |
| moire-materials | claim/p=0/dw=0 (dw=+0) | 2 / 33 | 0.440 / 0.723 |
| moire-materials | claim/p=0/dw=-10 (dw=-10) | 2 / 36 | 0.327 / 0.666 |
| scientific-computing | data | 104 / 136 | 0.672 / 0.597 |
| scientific-computing | cooccurrence/p=0/dw=0 (dw=+0) | 12 / 24 | 0.712 / 0.809 |
| scientific-computing | cooccurrence/p=0/dw=-10 (dw=-10) | 15 / 23 | 0.745 / 0.812 |
| scientific-computing | claim/p=0/dw=0 (dw=+0) | 2 / 7 | 0.800 / 0.873 |
| scientific-computing | claim/p=0/dw=-10 (dw=-10) | 2 / 6 | 0.801 / 0.870 |
| superconductivity | data | 118 / 153 | 0.478 / 0.566 |
| superconductivity | cooccurrence/p=0/dw=0 (dw=+0) | 12 / 28 | 0.438 / 0.553 |
| superconductivity | cooccurrence/p=0/dw=-10 (dw=-10) | 14 / 26 | 0.369 / 0.441 |
| superconductivity | claim/p=0/dw=0 (dw=+0) | 4 / 8 | 0.782 / 0.850 |
| superconductivity | claim/p=0/dw=-10 (dw=-10) | 4 / 9 | 0.788 / 0.850 |
| surfactants | data | 52 / 44 | 0.699 / 0.685 |
| surfactants | cooccurrence/p=0/dw=0 (dw=+0) | 13 / 34 | 0.344 / 0.505 |
| surfactants | cooccurrence/p=0/dw=-10 (dw=-10) | 16 / 41 | 0.392 / 0.514 |
| surfactants | claim/p=0/dw=0 (dw=+0) | 2 / 13 | 0.525 / 0.745 |
| surfactants | claim/p=0/dw=-10 (dw=-10) | 2 / 10 | 0.630 / 0.779 |
| gwas-drug-targets | data | 54 / 53 | 0.553 / 0.477 |
| gwas-drug-targets | cooccurrence/p=0/dw=0 (dw=+0) | 20 / 31 | 0.525 / 0.609 |
| gwas-drug-targets | cooccurrence/p=0/dw=-10 (dw=-10) | 18 / 28 | 0.426 / 0.501 |
| gwas-drug-targets | claim/p=0/dw=0 (dw=+0) | 2 / 11 | 0.562 / 0.753 |
| gwas-drug-targets | claim/p=0/dw=-10 (dw=-10) | 2 / 14 | 0.516 / 0.742 |
| collective-dynamics | data | 43 / 47 | 0.500 / 0.483 |
| collective-dynamics | cooccurrence/p=0/dw=0 (dw=+0) | 10 / 13 | 0.644 / 0.649 |
| collective-dynamics | cooccurrence/p=0/dw=-10 (dw=-10) | 11 / 24 | 0.397 / 0.539 |
| collective-dynamics | claim/p=0/dw=0 (dw=+0) | 2 / 4 | 0.733 / 0.822 |
| collective-dynamics | claim/p=0/dw=-10 (dw=-10) | 2 / 6 | 0.703 / 0.807 |
| gene-regulatory-networks | data | 24 / 24 | 0.064 / 0.126 |
| gene-regulatory-networks | cooccurrence/p=0/dw=0 (dw=+0) | 8 / 9 | 0.729 / 0.714 |
| gene-regulatory-networks | cooccurrence/p=0/dw=-10 (dw=-10) | 8 / 13 | 0.687 / 0.763 |
| gene-regulatory-networks | claim/p=0/dw=0 (dw=+0) | 2 / 4 | 0.719 / 0.782 |
| gene-regulatory-networks | claim/p=0/dw=-10 (dw=-10) | 2 / 5 | 0.863 / 0.822 |
