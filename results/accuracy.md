# Black-oil accuracy by report date

Each row compares the candidate with one simulator on the same deck. Each matched report date has equal weight. The [full CSV](accuracy.csv) includes absolute errors, the day of the largest error and final values for every shared series.

Report days must match exactly except for SPE3CASE2. Its fractional dates allow one second or one float32 spacing in elapsed days, whichever is larger.

**DRSDT changes the physics.** JutulDarcy ignores the limit on gas redissolution in SPE1CASE1. Treat that comparison as a diagnostic.

**SPE9 uses different grid interpretations.** JutulDarcy interpolates TOPS at grid nodes and ignores TUNING. Flow creates horizontal faces at the specified depth in each column. See the [reference notes](../bench/JUTUL.md).

## Rate and state errors

Rate errors are RMSE divided by the maximum absolute reference rate, shown as percentages. Pressure and saturation columns show the largest individual series RMSE in each group. A dash means the series is absent. For zero reference peaks the rate columns show absolute RMSE in STB/d for liquids or Mscf/d for gas.

| Deck | Reference | Days sampled | Oil out | Gas out | Water out | Gas in | Water in | Well pressure (psi) | Field or cell pressure (psi) | Saturation (fraction) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| SPE10-MOD01-01 | OPM Flow | 800 | 0.0554% | 0.14% | — | 2.44e-06% | — | 1.0774 | 0.22516 | — |
| SPE10-MOD01-01 | JutulDarcy | 800 | 0.41% | 0.421% | 26.1% | 2.19e-14% | 0 abs | 0.99043 | 0.97853 | 0.0012287 |
| SPE1CASE1 | OPM Flow | 120 | 0.0064% | 0.00653% | 4.8926e-05 abs | 1.49e-13% | 0 abs | 0.87418 | 0.26897 | 0.0002485 |
| SPE1CASE1 | JutulDarcy (diagnostic) | 120 | 12.1% | 23.4% | 26.2% | 1.49e-13% | 0 abs | 1121.2 | 682.59 | 0.065665 |
| SPE1CASE2 | OPM Flow | 120 | 0.102% | 0.227% | 4.129e-05 abs | 1.61e-13% | 0 abs | 11.227 | 5.661 | 0.0007672 |
| SPE1CASE2 | JutulDarcy | 120 | 0.785% | 1.91% | 1.9% | 1.61e-13% | 0 abs | 92.55 | 46.343 | 0.0067588 |
| SPE1CASE2_ACTNUM | OPM Flow | 15 | 0% | 0.184% | 2.2931e-05 abs | 1.05e-13% | 0 abs | 40.419 | 36.469 | 0.011461 |
| SPE1CASE2_ACTNUM | JutulDarcy | 15 | 0% | 0.416% | 25.8% | 1.05e-13% | 0 abs | 274.02 | 72.202 | 0.028014 |
| SPE1CASE2_FAMII | OPM Flow | 120 | 0.102% | 0.228% | 4.1215e-05 abs | 1.78e-13% | 0 abs | 11.227 | 5.6617 | 0.00076725 |
| SPE1CASE2_FAMII | JutulDarcy | 120 | 0.779% | 1.9% | 1.9% | 1.78e-13% | 0 abs | 92.504 | 46.31 | 0.0067724 |
| SPE1CASE2_NOWELLS | OPM Flow | 5 | — | — | — | — | — | — | 0.00010027 | 0 |
| SPE1CASE2_NOWELLS | JutulDarcy | 5 | 0 abs | 0 abs | 0 abs | 0 abs | 0 abs | — | 1.1301e-06 | 0 |
| SPE1CASE2_OILGAS | OPM Flow | 36 | 0.00467% | 0.0137% | — | — | — | 0.2125 | 0.21151 | 0.00012077 |
| SPE1CASE2_OILGAS | JutulDarcy | 36 | 0.109% | 0.23% | 0 abs | 8.5e-13% | 0 abs | 6.7269 | 4.5217 | 0.0024933 |
| SPE1CASE2_SLGOF | OPM Flow | 120 | 0.102% | 0.227% | 4.129e-05 abs | 1.7e-13% | 0 abs | 11.227 | 5.661 | 0.0007672 |
| SPE1CASE2_SLGOF | JutulDarcy | 120 | 0.785% | 1.91% | 1.9% | 1.7e-13% | 0 abs | 92.55 | 46.343 | 0.0067588 |
| SPE3CASE1 | OPM Flow | 175 | 0.029% | 1.19e-06% | 0.065% | 1.71e-12% | 0 abs | 1.8335 | — | 0.00054965 |
| SPE3CASE1 | JutulDarcy | 175 | 0.639% | 1.18e-12% | 24.5% | 1.71e-12% | 0 abs | 540.08 | 13.63 | 0.0064735 |
| SPE3CASE2 | OPM Flow | 175 | 0.0278% | 5.97e-07% | 0.0753% | 1.4e-12% | 0 abs | 1.8845 | — | 0.00057414 |
| SPE3CASE2 | JutulDarcy | 175 | 0.657% | 1.05e-12% | 23.3% | 1.4e-12% | 0 abs | 533.5 | 13.127 | 0.0055981 |
| SPE9 | OPM Flow | 90 | 0.0172% | 0.0192% | 0.168% | 0 abs | 0.893% | 5.156 | 0.14519 | 1.2067e-05 |
| SPE9 | JutulDarcy | 90 | 9.44% | 24.8% | 66.8% | 0 abs | 45.9% | 286.04 | 1073.3 | 0.093735 |

## Final cumulative errors

Signed percentages use the candidate minus the reference, divided by the absolute reference total. For zero denominators the table shows the signed difference in STB or Mscf.

| Deck | Reference | Oil out | Gas out | Water out | Gas in | Water in |
|---|---|---:|---:|---:|---:|---:|
| SPE10-MOD01-01 | OPM Flow | -0.0308% | +0.00944% | — | -2.54e-06% | — |
| SPE10-MOD01-01 | JutulDarcy | -0.658% | +0.0908% | -100% | -1.55e-11% | 0 STB |
| SPE1CASE1 | OPM Flow | -0.00201% | -0.000533% | 0.15519 STB | +0% | 0 STB |
| SPE1CASE1 | JutulDarcy (diagnostic) | -10.9% | +3.56% | -96.3% | +0% | 0 STB |
| SPE1CASE2 | OPM Flow | -0.025% | +0.0722% | 0.11673 STB | -1.63e-14% | 0 STB |
| SPE1CASE2 | JutulDarcy | +0.303% | +0.0393% | -97.2% | -1.63e-14% | 0 STB |
| SPE1CASE2_ACTNUM | OPM Flow | +0% | +0.0448% | 0.008591 STB | -4.08e-14% | 0 STB |
| SPE1CASE2_ACTNUM | JutulDarcy | +0% | +0.306% | -99.7% | -2.04e-14% | 0 STB |
| SPE1CASE2_FAMII | OPM Flow | -0.0249% | +0.0726% | 0.11652 STB | +0% | 0 STB |
| SPE1CASE2_FAMII | JutulDarcy | +0.298% | +0.043% | -97.2% | +1.63e-13% | 0 STB |
| SPE1CASE2_NOWELLS | OPM Flow | — | — | — | — | — |
| SPE1CASE2_NOWELLS | JutulDarcy | 0 STB | 0 Mscf | 0 STB | 0 Mscf | 0 STB |
| SPE1CASE2_OILGAS | OPM Flow | — | — | — | — | — |
| SPE1CASE2_OILGAS | JutulDarcy | +0.113% | -0.233% | 0 STB | -1.7e-14% | 0 STB |
| SPE1CASE2_SLGOF | OPM Flow | -0.025% | +0.0722% | 0.11673 STB | -1.63e-14% | 0 STB |
| SPE1CASE2_SLGOF | JutulDarcy | +0.303% | +0.0393% | -97.2% | -1.63e-14% | 0 STB |
| SPE3CASE1 | OPM Flow | +0.00419% | — | — | — | — |
| SPE3CASE1 | JutulDarcy | -1.08% | +4.39e-14% | +34.1% | -2.17e-13% | 0 STB |
| SPE3CASE2 | OPM Flow | +0.000244% | — | — | — | — |
| SPE3CASE2 | JutulDarcy | -1.06% | +2.19e-14% | +34.1% | -1.09e-13% | 0 STB |
| SPE9 | OPM Flow | -0.0145% | +0.0103% | -0.133% | — | — |
| SPE9 | JutulDarcy | +9.52% | +0.118% | -97.3% | 0 Mscf | -63.4% |

## SPE3 flowing and idle well pressures

The summary above retains all reports, including the interval when injection is disabled. Here the reference gas rate determines whether each well is flowing. JutulDarcy retains the last flowing injector pressure while Flow continues to update it.

| Deck | Reference | Well | Flowing reports | RMSE (psi) | Idle reports | RMSE (psi) |
|---|---|---|---:|---:|---:|---:|
| SPE3CASE1 | OPM Flow | Injector | 115 | 0.037321 | 60 | 3.1309 |
| SPE3CASE1 | OPM Flow | Producer | 175 | 0.0552 | 0 | — |
| SPE3CASE1 | JutulDarcy | Injector | 115 | 8.3227 | 60 | 922.29 |
| SPE3CASE1 | JutulDarcy | Producer | 175 | 14.983 | 0 | — |
| SPE3CASE2 | OPM Flow | Injector | 115 | 0.03463 | 60 | 3.218 |
| SPE3CASE2 | OPM Flow | Producer | 175 | 0.04695 | 0 | — |
| SPE3CASE2 | JutulDarcy | Injector | 115 | 7.4446 | 60 | 911.07 |
| SPE3CASE2 | JutulDarcy | Producer | 175 | 14.305 | 0 | — |

## Individual series

The normalized column uses the same reference peak as the rate table. A dash indicates a zero denominator. Δ is the signed final difference.

<details><summary>SPE10-MOD01-01 · OPM Flow</summary>

| Series | Units | RMSE | RMSE / peak | Max abs. | Day | Final Δ |
|---|---|---:|---:|---:|---:|---:|
| FGIR | Mscf/d | 6e-09 | 2.438e-06% | 6e-09 | 10 | 6e-09 |
| FGIT | Mscf | 2.6405e-05 | 1.341e-06% | 6e-05 | 7100 | -5e-05 |
| FGPR | Mscf/d | 0.00033704 | 0.1399% | 0.0087485 | 1840 | -5.1294e-06 |
| FGPT | Mscf | 0.18819 | 0.01087% | 0.28392 | 2040 | 0.16351 |
| FOPR | STB/d | 0.024381 | 0.05543% | 0.27359 | 550 | 0.00091699 |
| FOPT | STB | 20.426 | 0.04829% | 34.475 | 2040 | -13.028 |
| FPR | psia | 0.22516 | 0.05567% | 2.4259 | 450 | 0.0036192 |
| WBHP_GI01 | psia | 1.0774 | 0.1388% | 13.203 | 80 | 0.0027801 |
| WBHP_OP01 | psia | 0 | 0% | 0 | 10 | 0 |

</details>

<details><summary>SPE10-MOD01-01 · JutulDarcy</summary>

| Series | Units | RMSE | RMSE / peak | Max abs. | Day | Final Δ |
|---|---|---:|---:|---:|---:|---:|
| BGSAT_1 | fraction | 0.0012287 | 0.1659% | 0.022455 | 10 | -2.7634e-05 |
| BGSAT_2000 | fraction | 1.3014e-21 | 91.55% | 1.4216e-21 | 8000 | -1.4216e-21 |
| BPR_1 | psia | 0.97853 | 0.1268% | 10.769 | 80 | 0.030428 |
| BPR_2000 | psia | 0.03058 | 0.02727% | 0.29477 | 580 | 0.00018859 |
| FGIR | Mscf/d | 5.3793e-17 | 2.186e-14% | 5.2736e-16 | 390 | -2.7756e-17 |
| FGIT | Mscf | 1.7251e-10 | 8.762e-12% | 3.0445e-10 | 7760 | -3.0445e-10 |
| FGPR | Mscf/d | 0.0010134 | 0.4207% | 0.017709 | 570 | -8.6961e-06 |
| FGPT | Mscf | 1.4991 | 0.08666% | 1.601 | 2040 | 1.5711 |
| FOPR | STB/d | 0.18046 | 0.4102% | 3.156 | 570 | 0.0015249 |
| FOPT | STB | 267.15 | 0.6276% | 285.18 | 2040 | -280.29 |
| FPR | psia | 0.29162 | 0.07217% | 3.2319 | 480 | 0.016116 |
| FWIR | STB/d | 0 | — | 0 | 10 | 0 |
| FWIT | STB | 0 | — | 0 | 10 | 0 |
| FWPR | STB/d | 2.293e-18 | 26.09% | 8.7872e-18 | 550 | -4.5271e-19 |
| FWPT | STB | 8.2438e-15 | 78.35% | 1.0522e-14 | 8000 | -1.0522e-14 |
| WBHP_GI01 | psia | 0.99043 | 0.1282% | 10.841 | 80 | 0.030469 |
| WBHP_OP01 | psia | 0 | 0% | 0 | 10 | 0 |

</details>

<details><summary>SPE1CASE1 · OPM Flow</summary>

| Series | Units | RMSE | RMSE / peak | Max abs. | Day | Final Δ |
|---|---|---:|---:|---:|---:|---:|
| BGSAT_1 | fraction | 9.7545e-05 | 0.01775% | 0.00083323 | 31 | 4.3465e-06 |
| BGSAT_10 | fraction | 1.1228e-05 | 0.002833% | 2.4544e-05 | 761 | -1.8599e-05 |
| BGSAT_100 | fraction | 0.00022036 | 0.0444% | 0.00085287 | 365 | -2.4299e-06 |
| BGSAT_101 | fraction | 0.00011901 | 0.02338% | 0.0010627 | 31 | 8.636e-07 |
| BGSAT_110 | fraction | 2.0518e-06 | 0.008969% | 6.9861e-06 | 3254 | -3.896e-07 |
| BGSAT_200 | fraction | 0.0002485 | 0.06265% | 0.0012757 | 608 | -1.7189e-06 |
| BGSAT_201 | fraction | 2.717e-05 | 0.006937% | 0.0002491 | 31 | 1.0267e-06 |
| BGSAT_210 | fraction | 2.0648e-06 | 0.009764% | 7.4434e-06 | 3285 | 1.13e-08 |
| BGSAT_300 | fraction | 3.0013e-05 | 0.01235% | 0.00024751 | 669 | -1.8506e-06 |
| BPR_1 | psia | 0.17975 | 0.002643% | 0.63049 | 90 | 0.044471 |
| BPR_300 | psia | 0.26897 | 0.005036% | 1.1065 | 31 | 0.023251 |
| FGIR | Mscf/d | 1.4904e-10 | 1.49e-13% | 3.929e-10 | 911 | 2.0373e-10 |
| FGIT | Mscf | 7.1374e-09 | 1.955e-15% | 2.9802e-08 | 396 | 0 |
| FGPR | Mscf/d | 8.5297 | 0.006525% | 41.074 | 699 | 0.0025563 |
| FGPT | Mscf | 2741.6 | 0.0007723% | 6413.8 | 1641 | -1891.8 |
| FOPR | STB/d | 1.2797 | 0.006398% | 4.5416 | 1003 | 0.20938 |
| FOPT | STB | 1063.9 | 0.002318% | 1769.9 | 1611 | -922.24 |
| FWIR | STB/d | 0 | — | 0 | 31 | 0 |
| FWIT | STB | 0 | — | 0 | 31 | 0 |
| FWPR | STB/d | 4.8926e-05 | — | 6.5714e-05 | 3650 | 6.5714e-05 |
| FWPT | STB | 0.073892 | — | 0.15519 | 3650 | 0.15519 |
| WBHP_INJ | psia | 0.87418 | 0.0124% | 8.8107 | 31 | 0.041148 |
| WBHP_PROD | psia | 0.56588 | 0.01598% | 2.7549 | 699 | 0 |

</details>

<details><summary>SPE1CASE1 · JutulDarcy (diagnostic)</summary>

| Series | Units | RMSE | RMSE / peak | Max abs. | Day | Final Δ |
|---|---|---:|---:|---:|---:|---:|
| BGSAT_1 | fraction | 0.045279 | 7.422% | 0.064797 | 2706 | -0.060369 |
| BGSAT_300 | fraction | 0.065665 | 26.94% | 0.18899 | 1246 | -0.00070083 |
| BPR_1 | psia | 682.59 | 9.085% | 1700.7 | 1338 | -77.451 |
| BPR_300 | psia | 657.17 | 10.59% | 1946 | 1246 | -89.869 |
| FGIR | Mscf/d | 1.4904e-10 | 1.49e-13% | 3.929e-10 | 911 | 2.0373e-10 |
| FGIT | Mscf | 6.7644e-08 | 1.853e-14% | 1.7881e-07 | 3071 | 0 |
| FGPR | Mscf/d | 37506 | 23.44% | 1.0455e+05 | 1064 | -7650.1 |
| FGPT | Mscf | 2.5395e+07 | 7.408% | 4.9314e+07 | 1368 | 1.2193e+07 |
| FOPR | STB/d | 2417.2 | 12.09% | 6832.3 | 1491 | -200.65 |
| FOPT | STB | 3.7178e+06 | 7.213% | 5.6427e+06 | 3650 | -5.6427e+06 |
| FPR | psia | 671.65 | 9.434% | 1673.5 | 1307 | -110.83 |
| FWIR | STB/d | 0 | — | 0 | 31 | 0 |
| FWIT | STB | 0 | — | 0 | 31 | 0 |
| FWPR | STB/d | 1.6945e-05 | 26.23% | 4.5134e-05 | 1491 | 1.1169e-06 |
| FWPT | STB | 4.034 | 96.69% | 4.0553 | 881 | -4.0169 |
| WBHP_INJ | psia | 665.52 | 8.587% | 1682.7 | 1338 | -39.688 |
| WBHP_PROD | psia | 1121.2 | 24.16% | 3640.8 | 1246 | 1.1369e-13 |

</details>

<details><summary>SPE1CASE2 · OPM Flow</summary>

| Series | Units | RMSE | RMSE / peak | Max abs. | Day | Final Δ |
|---|---|---:|---:|---:|---:|---:|
| BGSAT_1 | fraction | 0.00021969 | 0.03609% | 0.00093811 | 31 | 2.8022e-05 |
| BGSAT_10 | fraction | 0.00026434 | 0.07042% | 0.0013067 | 3650 | 0.0013067 |
| BGSAT_100 | fraction | 0.00062138 | 0.1251% | 0.0046705 | 1185 | 0.00019709 |
| BGSAT_101 | fraction | 0.00019447 | 0.03292% | 0.00094433 | 59 | 8.9347e-05 |
| BGSAT_110 | fraction | 0.00023603 | 1.088% | 0.00085941 | 3193 | 0.00024014 |
| BGSAT_200 | fraction | 0.0007672 | 0.1937% | 0.0074856 | 1215 | 0.00013684 |
| BGSAT_201 | fraction | 0.00026468 | 0.05519% | 0.0010259 | 1338 | 0.00018962 |
| BGSAT_210 | fraction | 0.00015546 | 0.7532% | 0.00055313 | 3619 | 0.00022621 |
| BGSAT_300 | fraction | 0.00050762 | 0.208% | 0.004978 | 1307 | 0.00014188 |
| BPR_1 | psia | 5.661 | 0.07507% | 19.126 | 1338 | -3.4479 |
| BPR_300 | psia | 5.6327 | 0.09027% | 21.163 | 1338 | -1.8156 |
| FGIR | Mscf/d | 1.6069e-10 | 1.607e-13% | 3.929e-10 | 1185 | 1.0186e-10 |
| FGIT | Mscf | 4.186e-08 | 1.147e-14% | 5.9605e-08 | 2706 | -5.9605e-08 |
| FGPR | Mscf/d | 365.02 | 0.2275% | 1863.9 | 1338 | -1.1102 |
| FGPT | Mscf | 1.4413e+05 | 0.04206% | 2.6269e+05 | 1519 | 2.4757e+05 |
| FOPR | STB/d | 20.314 | 0.1016% | 74.521 | 1580 | -16.762 |
| FOPT | STB | 8808.5 | 0.01703% | 17500 | 2006 | -12945 |
| FWIR | STB/d | 0 | — | 0 | 31 | 0 |
| FWIT | STB | 0 | — | 0 | 31 | 0 |
| FWPR | STB/d | 4.129e-05 | — | 6.4601e-05 | 3650 | 6.4601e-05 |
| FWPT | STB | 0.049322 | — | 0.11673 | 3650 | 0.11673 |
| WBHP_INJ | psia | 5.6774 | 0.07289% | 19.499 | 1338 | -3.3865 |
| WBHP_PROD | psia | 11.227 | 0.238% | 69.727 | 1307 | 0 |

</details>

<details><summary>SPE1CASE2 · JutulDarcy</summary>

| Series | Units | RMSE | RMSE / peak | Max abs. | Day | Final Δ |
|---|---|---:|---:|---:|---:|---:|
| BGSAT_1 | fraction | 0.004224 | 0.6924% | 0.021334 | 31 | -0.001237 |
| BGSAT_300 | fraction | 0.0067588 | 2.773% | 0.062077 | 1276 | 0.00046417 |
| BPR_1 | psia | 30.58 | 0.407% | 95.451 | 1519 | -3.6896 |
| BPR_300 | psia | 46.343 | 0.7467% | 205.91 | 1307 | -0.28368 |
| FGIR | Mscf/d | 1.6069e-10 | 1.607e-13% | 3.929e-10 | 1185 | 1.0186e-10 |
| FGIT | Mscf | 1.0439e-07 | 2.86e-14% | 2.3842e-07 | 3071 | -5.9605e-08 |
| FGPR | Mscf/d | 3052.3 | 1.908% | 20484 | 1307 | -79.145 |
| FGPT | Mscf | 9.4792e+05 | 0.2765% | 2.6292e+06 | 1519 | 1.3471e+05 |
| FOPR | STB/d | 157 | 0.785% | 691.79 | 1580 | -25.877 |
| FOPT | STB | 1.3648e+05 | 0.2648% | 2.1067e+05 | 2371 | 1.5635e+05 |
| FPR | psia | 32.985 | 0.4633% | 104.73 | 1519 | -3.5881 |
| FWIR | STB/d | 0 | — | 0 | 31 | 0 |
| FWIT | STB | 0 | — | 0 | 31 | 0 |
| FWPR | STB/d | 1.2283e-06 | 1.902% | 5.1135e-06 | 1550 | 3.9248e-09 |
| FWPT | STB | 4.0544 | 97.18% | 4.0554 | 3589 | -4.0554 |
| WBHP_INJ | psia | 44.879 | 0.579% | 233.65 | 31 | 8.6412 |
| WBHP_PROD | psia | 92.55 | 1.994% | 617.3 | 1307 | 1.1369e-13 |

</details>

<details><summary>SPE1CASE2_ACTNUM · OPM Flow</summary>

| Series | Units | RMSE | RMSE / peak | Max abs. | Day | Final Δ |
|---|---|---:|---:|---:|---:|---:|
| BGSAT_1 | fraction | 0.010351 | 2.139% | 0.02145 | 59 | -0.0017426 |
| BGSAT_10 | fraction | 0 | — | 0 | 1 | 0 |
| BGSAT_100 | fraction | 0.0036872 | 3.743% | 0.0058086 | 59 | 0 |
| BGSAT_101 | fraction | 0.011461 | 2.564% | 0.028566 | 31 | -0.0025743 |
| BGSAT_110 | fraction | 0 | — | 0 | 1 | 0 |
| BGSAT_200 | fraction | 0.0012126 | 4.071% | 0.003699 | 59 | 0 |
| BGSAT_201 | fraction | 0.0072345 | 2.135% | 0.024382 | 59 | -0.001826 |
| BGSAT_210 | fraction | 0 | — | 0 | 1 | 0 |
| BGSAT_300 | fraction | 0.0008712 | 3.388% | 0.0022818 | 31 | 0 |
| BPR_1 | psia | 36.469 | 0.5228% | 104.93 | 13 | 5.2082 |
| BPR_300 | psia | 10.382 | 0.2265% | 24.75 | 59 | 1.5415 |
| FGIR | Mscf/d | 1.052e-10 | 1.052e-13% | 3.0559e-10 | 273 | -1.0186e-10 |
| FGIT | Mscf | 6.3178e-09 | 1.731e-14% | 1.4901e-08 | 365 | -1.4901e-08 |
| FGPR | Mscf/d | 47.14 | 0.1836% | 112.63 | 31 | 5.831 |
| FGPT | Mscf | 2240.3 | 0.02442% | 4113.3 | 365 | 4113.3 |
| FOPR | STB/d | 0 | 0% | 0 | 1 | 0 |
| FOPT | STB | 3.0058e-11 | 4.118e-16% | 1.1642e-10 | 31 | 0 |
| FWIR | STB/d | 0 | — | 0 | 1 | 0 |
| FWIT | STB | 0 | — | 0 | 1 | 0 |
| FWPR | STB/d | 2.2931e-05 | — | 2.9947e-05 | 90 | 1.4513e-05 |
| FWPT | STB | 0.0050753 | — | 0.008591 | 365 | 0.008591 |
| WBHP_INJ | psia | 40.419 | 0.4955% | 119.58 | 59 | 6.7928 |
| WBHP_PROD | psia | 11.276 | 0.3882% | 29.563 | 59 | 0.64428 |

</details>

<details><summary>SPE1CASE2_ACTNUM · JutulDarcy</summary>

| Series | Units | RMSE | RMSE / peak | Max abs. | Day | Final Δ |
|---|---|---:|---:|---:|---:|---:|
| BGSAT_1 | fraction | 0.028014 | 5.53% | 0.037806 | 59 | -0.024381 |
| BGSAT_300 | fraction | 0.0010577 | 4.016% | 0.0030025 | 31 | 0 |
| BPR_1 | psia | 72.202 | 1.032% | 116.26 | 13 | 59.319 |
| BPR_300 | psia | 22.772 | 0.4967% | 32.754 | 4 | 30.823 |
| FGIR | Mscf/d | 1.052e-10 | 1.052e-13% | 3.0559e-10 | 273 | -1.0186e-10 |
| FGIT | Mscf | 2.818e-09 | 7.72e-15% | 7.4506e-09 | 365 | -7.4506e-09 |
| FGPR | Mscf/d | 106.66 | 0.4163% | 206.19 | 120 | 59.166 |
| FGPT | Mscf | 14732 | 0.161% | 28025 | 365 | 28025 |
| FOPR | STB/d | 0 | 0% | 0 | 1 | 0 |
| FOPT | STB | 5.1716e-10 | 7.084e-15% | 9.3132e-10 | 212 | 0 |
| FPR | psia | 2.21 | 0.03965% | 5.8006 | 365 | 5.8006 |
| FWIR | STB/d | 0 | — | 0 | 1 | 0 |
| FWIT | STB | 0 | — | 0 | 1 | 0 |
| FWPR | STB/d | 0.87132 | 25.82% | 3.3746 | 1 | 1.4513e-05 |
| FWPT | STB | 3.3733 | 99.87% | 3.3776 | 4 | -3.369 |
| WBHP_INJ | psia | 274.02 | 3.5% | 776.35 | 1 | 88.085 |
| WBHP_PROD | psia | 25.774 | 0.8931% | 39.939 | 4 | 39.066 |

</details>

<details><summary>SPE1CASE2_FAMII · OPM Flow</summary>

| Series | Units | RMSE | RMSE / peak | Max abs. | Day | Final Δ |
|---|---|---:|---:|---:|---:|---:|
| BGSAT_1 | fraction | 0.00021963 | 0.03608% | 0.00093811 | 31 | 2.8084e-05 |
| BGSAT_10 | fraction | 0.00026781 | 0.07158% | 0.0013158 | 3650 | 0.0013158 |
| BGSAT_100 | fraction | 0.00062194 | 0.1253% | 0.0046705 | 1185 | 0.00019778 |
| BGSAT_101 | fraction | 0.00019452 | 0.03294% | 0.00094433 | 59 | 8.9558e-05 |
| BGSAT_110 | fraction | 0.00023422 | 1.097% | 0.00086296 | 3224 | 0.00021455 |
| BGSAT_200 | fraction | 0.00076725 | 0.194% | 0.0074856 | 1215 | 0.00013904 |
| BGSAT_201 | fraction | 0.00026484 | 0.05524% | 0.0010259 | 1338 | 0.00019002 |
| BGSAT_210 | fraction | 0.0001486 | 0.7336% | 0.00055255 | 3619 | 0.00022787 |
| BGSAT_300 | fraction | 0.00050761 | 0.2085% | 0.004978 | 1307 | 0.00014635 |
| BPR_1 | psia | 5.6617 | 0.07508% | 19.126 | 1338 | -3.4623 |
| BPR_300 | psia | 5.6294 | 0.09022% | 21.163 | 1338 | -1.799 |
| FGIR | Mscf/d | 1.7771e-10 | 1.777e-13% | 4.9477e-10 | 2798 | -2.0373e-10 |
| FGIT | Mscf | 7.9377e-09 | 2.175e-15% | 2.9802e-08 | 699 | 0 |
| FGPR | Mscf/d | 365.27 | 0.2276% | 1863.9 | 1338 | 5.1902 |
| FGPT | Mscf | 1.446e+05 | 0.04225% | 2.6269e+05 | 1519 | 2.486e+05 |
| FOPR | STB/d | 20.349 | 0.1017% | 74.716 | 1580 | -17.082 |
| FOPT | STB | 8836.9 | 0.01709% | 17563 | 2006 | -12871 |
| FWIR | STB/d | 0 | — | 0 | 31 | 0 |
| FWIT | STB | 0 | — | 0 | 31 | 0 |
| FWPR | STB/d | 4.1215e-05 | — | 6.4529e-05 | 3650 | 6.4529e-05 |
| FWPT | STB | 0.049225 | — | 0.11652 | 3650 | 0.11652 |
| WBHP_INJ | psia | 5.6779 | 0.0729% | 19.499 | 1338 | -3.4007 |
| WBHP_PROD | psia | 11.227 | 0.238% | 69.728 | 1307 | 0 |

</details>

<details><summary>SPE1CASE2_FAMII · JutulDarcy</summary>

| Series | Units | RMSE | RMSE / peak | Max abs. | Day | Final Δ |
|---|---|---:|---:|---:|---:|---:|
| BGSAT_1 | fraction | 0.0041392 | 0.6787% | 0.021329 | 31 | -0.001233 |
| BGSAT_300 | fraction | 0.0067724 | 2.786% | 0.062268 | 1276 | 0.0004852 |
| BPR_1 | psia | 30.348 | 0.4039% | 95.073 | 1519 | -3.8348 |
| BPR_300 | psia | 46.31 | 0.7462% | 206.67 | 1307 | -0.30917 |
| FGIR | Mscf/d | 1.7771e-10 | 1.777e-13% | 4.9477e-10 | 2798 | -2.0373e-10 |
| FGIT | Mscf | 1.9777e-07 | 5.418e-14% | 5.9605e-07 | 3619 | 5.9605e-07 |
| FGPR | Mscf/d | 3046.8 | 1.905% | 20517 | 1307 | -63.778 |
| FGPT | Mscf | 9.4013e+05 | 0.2746% | 2.6182e+06 | 1519 | 1.4734e+05 |
| FOPR | STB/d | 155.7 | 0.7785% | 686.34 | 1580 | -27.295 |
| FOPT | STB | 1.3484e+05 | 0.2617% | 2.085e+05 | 2371 | 1.5348e+05 |
| FPR | psia | 32.784 | 0.4605% | 104.34 | 1519 | -3.7404 |
| FWIR | STB/d | 0 | — | 0 | 31 | 0 |
| FWIT | STB | 0 | — | 0 | 31 | 0 |
| FWPR | STB/d | 1.2235e-06 | 1.896% | 5.1045e-06 | 1550 | 4.3532e-09 |
| FWPT | STB | 4.0544 | 97.18% | 4.0553 | 3589 | -4.0553 |
| WBHP_INJ | psia | 44.489 | 0.574% | 233.6 | 31 | 8.4853 |
| WBHP_PROD | psia | 92.504 | 1.993% | 618.79 | 1307 | 1.1369e-13 |

</details>

<details><summary>SPE1CASE2_NOWELLS · OPM Flow</summary>

| Series | Units | RMSE | RMSE / peak | Max abs. | Day | Final Δ |
|---|---|---:|---:|---:|---:|---:|
| BGSAT_1 | fraction | 0 | — | 0 | 31 | 0 |
| BGSAT_10 | fraction | 0 | — | 0 | 31 | 0 |
| BGSAT_100 | fraction | 0 | — | 0 | 31 | 0 |
| BGSAT_101 | fraction | 0 | — | 0 | 31 | 0 |
| BGSAT_110 | fraction | 0 | — | 0 | 31 | 0 |
| BGSAT_200 | fraction | 0 | — | 0 | 31 | 0 |
| BGSAT_201 | fraction | 0 | — | 0 | 31 | 0 |
| BGSAT_210 | fraction | 0 | — | 0 | 31 | 0 |
| BGSAT_300 | fraction | 0 | — | 0 | 31 | 0 |
| BPR_1 | psia | 0.00010027 | 2.097e-06% | 0.00010027 | 31 | -0.00010027 |
| BPR_300 | psia | 0 | 0% | 0 | 31 | 0 |

</details>

<details><summary>SPE1CASE2_NOWELLS · JutulDarcy</summary>

| Series | Units | RMSE | RMSE / peak | Max abs. | Day | Final Δ |
|---|---|---:|---:|---:|---:|---:|
| BGSAT_1 | fraction | 0 | — | 0 | 31 | 0 |
| BGSAT_300 | fraction | 0 | — | 0 | 31 | 0 |
| BPR_1 | psia | 1.1301e-06 | 2.363e-08% | 1.1301e-06 | 151 | 1.1301e-06 |
| BPR_300 | psia | 9.0701e-07 | 1.89e-08% | 9.0701e-07 | 59 | 9.07e-07 |
| FGIR | Mscf/d | 0 | — | 0 | 31 | 0 |
| FGIT | Mscf | 0 | — | 0 | 31 | 0 |
| FGPR | Mscf/d | 0 | — | 0 | 31 | 0 |
| FGPT | Mscf | 0 | — | 0 | 31 | 0 |
| FOPR | STB/d | 0 | — | 0 | 31 | 0 |
| FOPT | STB | 0 | — | 0 | 31 | 0 |
| FPR | psia | 9.7204e-07 | 2.028e-08% | 9.7205e-07 | 31 | 9.7204e-07 |
| FWIR | STB/d | 0 | — | 0 | 31 | 0 |
| FWIT | STB | 0 | — | 0 | 31 | 0 |
| FWPR | STB/d | 0 | — | 0 | 31 | 0 |
| FWPT | STB | 0 | — | 0 | 31 | 0 |

</details>

<details><summary>SPE1CASE2_OILGAS · OPM Flow</summary>

| Series | Units | RMSE | RMSE / peak | Max abs. | Day | Final Δ |
|---|---|---:|---:|---:|---:|---:|
| BGSAT_1 | fraction | 0.00010005 | 0.01001% | 0.00019133 | 455 | 1.15e-08 |
| BGSAT_10 | fraction | 3.0784e-05 | 0.00547% | 7.0843e-05 | 396 | -1.6036e-05 |
| BGSAT_100 | fraction | 0.00012077 | 0.01345% | 0.00055138 | 120 | -2.2268e-06 |
| BGSAT_101 | fraction | 3.5134e-05 | 0.02184% | 6.5711e-05 | 1034 | 6.418e-05 |
| BGSAT_110 | fraction | 5.7292e-07 | 0.02861% | 3.2181e-06 | 365 | 5.242e-08 |
| BGSAT_200 | fraction | 8.8653e-05 | 0.01011% | 0.00032552 | 212 | -2.5617e-06 |
| BGSAT_201 | fraction | 1.7864e-07 | 0.01636% | 8.3292e-07 | 485 | 5.5779e-08 |
| BGSAT_210 | fraction | 3.0092e-07 | 0.0294% | 1.7111e-06 | 365 | 2.6436e-08 |
| BGSAT_300 | fraction | 2.1804e-05 | 0.008781% | 7.8478e-05 | 273 | 3.32e-08 |
| BPR_1 | psia | 0.21151 | 0.00432% | 0.75253 | 59 | 0.042816 |
| BPR_300 | psia | 0.14541 | 0.003726% | 0.48888 | 273 | 0.023193 |
| FGPR | Mscf/d | 16.331 | 0.01367% | 60.986 | 273 | 2.9939 |
| FOPR | STB/d | 0.93481 | 0.004674% | 3.3028 | 334 | 0.20486 |
| WBHP_INJ | psia | 0.2125 | 0.004191% | 0.73407 | 59 | 0.042461 |
| WBHP_PROD | psia | 0.18772 | 0.008321% | 0.7001 | 273 | 0 |

</details>

<details><summary>SPE1CASE2_OILGAS · JutulDarcy</summary>

| Series | Units | RMSE | RMSE / peak | Max abs. | Day | Final Δ |
|---|---|---:|---:|---:|---:|---:|
| BGSAT_1 | fraction | 0.0024933 | 0.2493% | 0.0085657 | 59 | -4.7532e-08 |
| BGSAT_300 | fraction | 0.00037421 | 0.1507% | 0.00077464 | 243 | -3.5302e-06 |
| BPR_1 | psia | 3.6814 | 0.07498% | 14.143 | 31 | 2.796 |
| BPR_300 | psia | 4.5217 | 0.1163% | 16.75 | 59 | 1.6897 |
| FGIR | Mscf/d | 8.5021e-11 | 8.502e-13% | 2.0009e-10 | 273 | -1.0004e-10 |
| FGIT | Mscf | 4.509e-09 | 4.118e-14% | 1.0245e-08 | 820 | -1.8626e-09 |
| FGPR | Mscf/d | 275.6 | 0.2305% | 754.36 | 273 | -113.33 |
| FGPT | Mscf | 1.2717e+05 | 0.1355% | 2.1848e+05 | 1095 | -2.1848e+05 |
| FOPR | STB/d | 21.743 | 0.1087% | 42.769 | 334 | 22.228 |
| FOPT | STB | 10029 | 0.05715% | 19812 | 1095 | 19812 |
| FPR | psia | 1.5635 | 0.03325% | 2.5893 | 1095 | 2.5893 |
| FWIR | STB/d | 0 | — | 0 | 31 | 0 |
| FWIT | STB | 0 | — | 0 | 31 | 0 |
| FWPR | STB/d | 0 | — | 0 | 31 | 0 |
| FWPT | STB | 0 | — | 0 | 31 | 0 |
| WBHP_INJ | psia | 2.2012 | 0.04339% | 5.0196 | 59 | 2.9743 |
| WBHP_PROD | psia | 6.7269 | 0.3009% | 22.133 | 59 | 1.1369e-13 |

</details>

<details><summary>SPE1CASE2_SLGOF · OPM Flow</summary>

| Series | Units | RMSE | RMSE / peak | Max abs. | Day | Final Δ |
|---|---|---:|---:|---:|---:|---:|
| BGSAT_1 | fraction | 0.00021969 | 0.03609% | 0.00093811 | 31 | 2.8022e-05 |
| BGSAT_10 | fraction | 0.00026434 | 0.07042% | 0.0013067 | 3650 | 0.0013067 |
| BGSAT_100 | fraction | 0.00062138 | 0.1251% | 0.0046705 | 1185 | 0.00019709 |
| BGSAT_101 | fraction | 0.00019447 | 0.03292% | 0.00094433 | 59 | 8.9347e-05 |
| BGSAT_110 | fraction | 0.00023603 | 1.088% | 0.00085941 | 3193 | 0.00024014 |
| BGSAT_200 | fraction | 0.0007672 | 0.1937% | 0.0074856 | 1215 | 0.00013684 |
| BGSAT_201 | fraction | 0.00026468 | 0.05519% | 0.0010259 | 1338 | 0.00018962 |
| BGSAT_210 | fraction | 0.00015546 | 0.7532% | 0.00055313 | 3619 | 0.00022621 |
| BGSAT_300 | fraction | 0.00050762 | 0.208% | 0.004978 | 1307 | 0.00014188 |
| BPR_1 | psia | 5.661 | 0.07507% | 19.126 | 1338 | -3.4479 |
| BPR_300 | psia | 5.6327 | 0.09027% | 21.163 | 1338 | -1.8156 |
| FGIR | Mscf/d | 1.701e-10 | 1.701e-13% | 3.929e-10 | 1703 | -1.0186e-10 |
| FGIT | Mscf | 4.9893e-08 | 1.367e-14% | 5.9605e-08 | 1246 | -5.9605e-08 |
| FGPR | Mscf/d | 365.02 | 0.2275% | 1863.9 | 1338 | -1.1102 |
| FGPT | Mscf | 1.4413e+05 | 0.04206% | 2.6269e+05 | 1519 | 2.4757e+05 |
| FOPR | STB/d | 20.314 | 0.1016% | 74.521 | 1580 | -16.762 |
| FOPT | STB | 8808.5 | 0.01703% | 17500 | 2006 | -12945 |
| FWIR | STB/d | 0 | — | 0 | 31 | 0 |
| FWIT | STB | 0 | — | 0 | 31 | 0 |
| FWPR | STB/d | 4.129e-05 | — | 6.4601e-05 | 3650 | 6.4601e-05 |
| FWPT | STB | 0.049322 | — | 0.11673 | 3650 | 0.11673 |
| WBHP_INJ | psia | 5.6774 | 0.07289% | 19.499 | 1338 | -3.3865 |
| WBHP_PROD | psia | 11.227 | 0.238% | 69.727 | 1307 | 0 |

</details>

<details><summary>SPE1CASE2_SLGOF · JutulDarcy</summary>

| Series | Units | RMSE | RMSE / peak | Max abs. | Day | Final Δ |
|---|---|---:|---:|---:|---:|---:|
| BGSAT_1 | fraction | 0.004224 | 0.6924% | 0.021334 | 31 | -0.001237 |
| BGSAT_300 | fraction | 0.0067588 | 2.773% | 0.062077 | 1276 | 0.00046417 |
| BPR_1 | psia | 30.58 | 0.407% | 95.451 | 1519 | -3.6896 |
| BPR_300 | psia | 46.343 | 0.7467% | 205.91 | 1307 | -0.28368 |
| FGIR | Mscf/d | 1.701e-10 | 1.701e-13% | 3.929e-10 | 1703 | -1.0186e-10 |
| FGIT | Mscf | 1.1356e-07 | 3.111e-14% | 2.3842e-07 | 3071 | -5.9605e-08 |
| FGPR | Mscf/d | 3052.3 | 1.908% | 20484 | 1307 | -79.145 |
| FGPT | Mscf | 9.4792e+05 | 0.2765% | 2.6292e+06 | 1519 | 1.3471e+05 |
| FOPR | STB/d | 157 | 0.785% | 691.79 | 1580 | -25.877 |
| FOPT | STB | 1.3648e+05 | 0.2648% | 2.1067e+05 | 2371 | 1.5635e+05 |
| FPR | psia | 32.985 | 0.4633% | 104.73 | 1519 | -3.5881 |
| FWIR | STB/d | 0 | — | 0 | 31 | 0 |
| FWIT | STB | 0 | — | 0 | 31 | 0 |
| FWPR | STB/d | 1.2283e-06 | 1.902% | 5.1135e-06 | 1550 | 3.9248e-09 |
| FWPT | STB | 4.0544 | 97.18% | 4.0554 | 3589 | -4.0554 |
| WBHP_INJ | psia | 44.879 | 0.579% | 233.65 | 31 | 8.6412 |
| WBHP_PROD | psia | 92.55 | 1.994% | 617.3 | 1307 | 1.1369e-13 |

</details>

<details><summary>SPE3CASE1 · OPM Flow</summary>

| Series | Units | RMSE | RMSE / peak | Max abs. | Day | Final Δ |
|---|---|---:|---:|---:|---:|---:|
| BOSAT_304 | fraction | 0.00054965 | 0.1985% | 0.0028282 | 2068 | 0 |
| BRS_1 | Mscf/STB | 1.9498e-05 | 0.000638% | 5.6679e-05 | 52 | 4.1697e-06 |
| BRS_252 | Mscf/STB | 1.8593e-05 | 0.0006109% | 8.3906e-05 | 156 | 4.2404e-06 |
| BRS_274 | Mscf/STB | 2.0324e-05 | 0.0006671% | 9.0203e-05 | 156 | 4.3973e-06 |
| BRS_304 | Mscf/STB | 2.0663e-05 | 0.0006839% | 8.2697e-05 | 156 | 4.6763e-06 |
| BRS_73 | Mscf/STB | 1.8247e-05 | 0.0006032% | 8.3061e-05 | 156 | 4.1216e-06 |
| BRS_81 | Mscf/STB | 1.8767e-05 | 0.0006225% | 9.6465e-05 | 156 | 4.2942e-06 |
| FGIR | Mscf/d | 8.0392e-11 | 1.71e-12% | 2.0009e-10 | 208 | 0 |
| FGPR | Mscf/d | 7.4081e-05 | 1.195e-06% | 0.00098 | 2098 | 0 |
| FOPR | STB/d | 0.30028 | 0.02899% | 2.0979 | 2098 | 0.023736 |
| FOPT | STB | 127.42 | 0.005045% | 244.05 | 3316 | 105.9 |
| FWIR | STB/d | 0 | — | 0 | 52 | 0 |
| FWPR | STB/d | 0.023658 | 0.06503% | 0.072546 | 1611 | 0.0030326 |
| WBHP_INJ | psia | 1.8335 | 0.05189% | 5.7165 | 5353 | 5.4365 |
| WBHP_PROD | psia | 0.0552 | 0.001599% | 0.17057 | 156 | 0.0085802 |

</details>

<details><summary>SPE3CASE1 · JutulDarcy</summary>

| Series | Units | RMSE | RMSE / peak | Max abs. | Day | Final Δ |
|---|---|---:|---:|---:|---:|---:|
| BOSAT_304 | fraction | 0.0064735 | 2.329% | 0.030821 | 2068 | 0 |
| BRS_1 | Mscf/STB | 0.013094 | 0.4285% | 0.017682 | 5353 | -0.016439 |
| BRS_252 | Mscf/STB | 0.013234 | 0.4347% | 0.017789 | 5353 | -0.016549 |
| BRS_274 | Mscf/STB | 0.013216 | 0.4337% | 0.017807 | 5353 | -0.016568 |
| BRS_304 | Mscf/STB | 0.013696 | 0.4531% | 0.018455 | 5322 | -0.017507 |
| BRS_73 | Mscf/STB | 0.013138 | 0.4343% | 0.017735 | 5353 | -0.016505 |
| BRS_81 | Mscf/STB | 0.01329 | 0.4407% | 0.017835 | 5322 | -0.016809 |
| FGIR | Mscf/d | 8.0392e-11 | 1.71e-12% | 2.0009e-10 | 208 | 0 |
| FGIT | Mscf | 2.6394e-08 | 1.539e-13% | 4.0978e-08 | 3589 | -3.7253e-08 |
| FGPR | Mscf/d | 7.3323e-11 | 1.183e-12% | 2.0009e-10 | 2098 | 0 |
| FGPT | Mscf | 6.0192e-09 | 1.773e-14% | 1.4901e-08 | 2706 | 1.4901e-08 |
| FOPR | STB/d | 6.6223 | 0.6394% | 29.604 | 1672 | 0.89319 |
| FOPT | STB | 18371 | 0.7195% | 27577 | 5353 | -27509 |
| FPR | psia | 13.63 | 0.3893% | 28.678 | 5475 | -28.678 |
| FWIR | STB/d | 0 | — | 0 | 52 | 0 |
| FWIT | STB | 0 | — | 0 | 52 | 0 |
| FWPR | STB/d | 6.6273 | 24.46% | 9.3081 | 638 | 9.1097 |
| FWPT | STB | 21562 | 20.9% | 35228 | 5475 | 35228 |
| WBHP_INJ | psia | 540.08 | 15.29% | 1557.6 | 5475 | -1557.6 |
| WBHP_PROD | psia | 14.983 | 0.4336% | 32.428 | 5475 | -32.428 |

</details>

<details><summary>SPE3CASE2 · OPM Flow</summary>

| Series | Units | RMSE | RMSE / peak | Max abs. | Day | Final Δ |
|---|---|---:|---:|---:|---:|---:|
| BOSAT_304 | fraction | 0.00057414 | 0.2131% | 0.0042589 | 1732.99999998 | 0 |
| BRS_1 | Mscf/STB | 1.6418e-05 | 0.000533% | 8.3784e-05 | 156.42857142 | 3.9995e-06 |
| BRS_252 | Mscf/STB | 1.8646e-05 | 0.0006089% | 0.00012646 | 156.42857142 | 4.1443e-06 |
| BRS_274 | Mscf/STB | 1.9811e-05 | 0.0006462% | 0.00013464 | 156.42857142 | 4.2164e-06 |
| BRS_304 | Mscf/STB | 1.6028e-05 | 0.0005273% | 0.00011837 | 156.42857142 | 8.2187e-06 |
| BRS_73 | Mscf/STB | 1.8542e-05 | 0.0006093% | 0.00012383 | 156.42857142 | 4.0677e-06 |
| BRS_81 | Mscf/STB | 1.6683e-05 | 0.0005501% | 0.00011528 | 156.42857142 | 2.9562e-06 |
| FGIR | Mscf/d | 8.0036e-11 | 1.404e-12% | 3.0013e-10 | 1094.99999998 | 0 |
| FGPR | Mscf/d | 3.7041e-05 | 5.974e-07% | 0.00049 | 1944.99999998 | 0 |
| FOPR | STB/d | 0.28833 | 0.02784% | 2.4556 | 1763.99999998 | 0.0043356 |
| FOPT | STB | 54.859 | 0.002025% | 226.86 | 1914.99999998 | 6.6238 |
| FWIR | STB/d | 0 | — | 0 | 52.14285714 | 0 |
| FWPR | STB/d | 0.026146 | 0.07535% | 0.119 | 1732.99999998 | -0.0074684 |
| WBHP_INJ | psia | 1.8845 | 0.05297% | 5.8721 | 5443.99999998 | 5.4647 |
| WBHP_PROD | psia | 0.04695 | 0.001353% | 0.21867 | 1732.99999998 | 0.016359 |

</details>

<details><summary>SPE3CASE2 · JutulDarcy</summary>

| Series | Units | RMSE | RMSE / peak | Max abs. | Day | Final Δ |
|---|---|---:|---:|---:|---:|---:|
| BOSAT_304 | fraction | 0.0055981 | 2.075% | 0.031129 | 1732.99999998 | 0 |
| BRS_1 | Mscf/STB | 0.011929 | 0.3873% | 0.017586 | 5352.99999998 | -0.016345 |
| BRS_252 | Mscf/STB | 0.012037 | 0.393% | 0.017695 | 5352.99999998 | -0.016459 |
| BRS_274 | Mscf/STB | 0.012028 | 0.3923% | 0.017709 | 5352.99999998 | -0.016473 |
| BRS_304 | Mscf/STB | 0.012419 | 0.4084% | 0.01829 | 5321.99999998 | -0.017347 |
| BRS_73 | Mscf/STB | 0.011968 | 0.3932% | 0.017642 | 5352.99999998 | -0.016415 |
| BRS_81 | Mscf/STB | 0.012091 | 0.3986% | 0.017784 | 5352.99999998 | -0.016723 |
| FGIR | Mscf/d | 8.0036e-11 | 1.404e-12% | 3.0013e-10 | 1094.99999998 | 0 |
| FGIT | Mscf | 1.738e-08 | 1.013e-13% | 4.0978e-08 | 637.99999998 | -1.8626e-08 |
| FGPR | Mscf/d | 6.5056e-11 | 1.049e-12% | 2.0009e-10 | 2128.99999998 | 0 |
| FGPT | Mscf | 9.025e-09 | 2.659e-14% | 2.4214e-08 | 2523.99999998 | 7.4506e-09 |
| FOPR | STB/d | 6.8025 | 0.6568% | 25.929 | 1793.99999998 | 0.46669 |
| FOPT | STB | 19963 | 0.7289% | 29157 | 5382.99999998 | -29129 |
| FPR | psia | 13.127 | 0.3732% | 28.519 | 5474.99999998 | -28.519 |
| FWIR | STB/d | 0 | — | 0 | 52.14285714 | 0 |
| FWIT | STB | 0 | — | 0 | 52.14285714 | 0 |
| FWPR | STB/d | 6.0113 | 23.28% | 9.0136 | 5474.99999998 | 9.0136 |
| FWPT | STB | 19112 | 20.47% | 31870 | 5474.99999998 | 31870 |
| WBHP_INJ | psia | 533.5 | 15% | 1544 | 5474.99999998 | -1544 |
| WBHP_PROD | psia | 14.305 | 0.4121% | 32.13 | 5474.99999998 | -32.13 |

</details>

<details><summary>SPE9 · OPM Flow</summary>

| Series | Units | RMSE | RMSE / peak | Max abs. | Day | Final Δ |
|---|---|---:|---:|---:|---:|---:|
| BGSAT_289 | fraction | 1.2067e-05 | 0.009113% | 2.6911e-05 | 10 | 1.1402e-05 |
| BPR_1 | psia | 0.14519 | 0.004052% | 0.44345 | 10 | -0.12426 |
| BWSAT_8986 | fraction | 4.6443e-07 | 0.0001308% | 2.4543e-06 | 10 | -3.874e-07 |
| FGIR | Mscf/d | 0 | — | 0 | 10 | 0 |
| FGPR | Mscf/d | 26.642 | 0.01917% | 182.65 | 370 | -7.753 |
| FGPT | Mscf | 6765.2 | 0.007816% | 9417.7 | 700 | 8876.7 |
| FOPR | STB/d | 6.2072 | 0.01718% | 43.61 | 10 | -4.1518 |
| FOPT | STB | 1725.7 | 0.007683% | 3257 | 900 | -3257 |
| FWIR | STB/d | 6.4859 | 0.8929% | 46.816 | 10 | 0.24861 |
| FWPR | STB/d | 0.24831 | 0.1683% | 0.60164 | 410 | -0.47966 |
| FWPT | STB | 35.615 | 0.04426% | 107.31 | 900 | -107.31 |
| WBHP_INJE1 | psia | 0 | 0% | 0 | 10 | 0 |
| WBHP_PRODU10 | psia | 0.42532 | 0.01316% | 1.9477 | 330 | 0 |
| WBHP_PRODU11 | psia | 0.95165 | 0.0372% | 4.1919 | 380 | 0 |
| WBHP_PRODU12 | psia | 1.2129 | 0.04686% | 7.4964 | 320 | 0 |
| WBHP_PRODU13 | psia | 0.98344 | 0.03153% | 8.6109 | 320 | 0 |
| WBHP_PRODU14 | psia | 0.50791 | 0.01505% | 2.985 | 320 | 0 |
| WBHP_PRODU15 | psia | 0.64839 | 0.02066% | 3.7026 | 320 | 0 |
| WBHP_PRODU16 | psia | 1.8508 | 0.07132% | 16.222 | 320 | 0 |
| WBHP_PRODU17 | psia | 2.9514 | 0.09184% | 23.043 | 320 | 0 |
| WBHP_PRODU18 | psia | 1.1801 | 0.0382% | 7.9555 | 320 | 0 |
| WBHP_PRODU19 | psia | 1.0168 | 0.03417% | 5.928 | 330 | 0 |
| WBHP_PRODU2 | psia | 1.4188 | 0.04867% | 11.052 | 320 | 0 |
| WBHP_PRODU20 | psia | 2.4322 | 0.07656% | 20.611 | 320 | 0 |
| WBHP_PRODU21 | psia | 1.4652 | 0.05118% | 12.906 | 320 | 0 |
| WBHP_PRODU22 | psia | 2.0809 | 0.08486% | 12.693 | 10 | 0 |
| WBHP_PRODU23 | psia | 0.85889 | 0.03035% | 6.9486 | 320 | 0 |
| WBHP_PRODU24 | psia | 5.156 | 0.1586% | 47.893 | 310 | 0 |
| WBHP_PRODU25 | psia | 1.4575 | 0.0515% | 9.0328 | 330 | 0 |
| WBHP_PRODU26 | psia | 1.5244 | 0.05201% | 13.443 | 320 | 0 |
| WBHP_PRODU3 | psia | 0.43717 | 0.01493% | 2.7816 | 320 | 0 |
| WBHP_PRODU4 | psia | 0.92341 | 0.02845% | 5.9248 | 320 | 0 |
| WBHP_PRODU5 | psia | 0.56017 | 0.01824% | 2.8937 | 330 | 0 |
| WBHP_PRODU6 | psia | 1.4191 | 0.05403% | 10.027 | 320 | 0 |
| WBHP_PRODU7 | psia | 0.44504 | 0.01404% | 3.5924 | 320 | 0 |
| WBHP_PRODU8 | psia | 0.35196 | 0.01073% | 1.8891 | 320 | 0 |
| WBHP_PRODU9 | psia | 1.2158 | 0.04423% | 7.8304 | 10 | 0 |

</details>

<details><summary>SPE9 · JutulDarcy</summary>

| Series | Units | RMSE | RMSE / peak | Max abs. | Day | Final Δ |
|---|---|---:|---:|---:|---:|---:|
| BGSAT_289 | fraction | 0.093735 | 46.55% | 0.11713 | 510 | -0.068956 |
| BPR_1 | psia | 1073.3 | 30.4% | 1502.6 | 530 | 750.91 |
| BWSAT_8986 | fraction | 0.00043079 | 0.1216% | 0.00091163 | 900 | 0.00091163 |
| FGIR | Mscf/d | 0 | — | 0 | 10 | 0 |
| FGIT | Mscf | 0 | — | 0 | 10 | 0 |
| FGPR | Mscf/d | 39847 | 24.84% | 57543 | 270 | 46094 |
| FGPT | Mscf | 9.4956e+06 | 10.98% | 1.5688e+07 | 530 | 1.0223e+05 |
| FOPR | STB/d | 3540 | 9.44% | 6803.8 | 580 | 1429.4 |
| FOPT | STB | 9.0515e+05 | 4.414% | 1.9527e+06 | 900 | 1.9527e+06 |
| FPR | psia | 127.81 | 3.382% | 205.38 | 520 | 21.659 |
| FWIR | STB/d | 1058.9 | 45.91% | 1579.9 | 900 | -1579.9 |
| FWIT | STB | 4.4915e+05 | 31.7% | 8.9856e+05 | 900 | -8.9856e+05 |
| FWPR | STB/d | 3583.5 | 66.79% | 5311.5 | 370 | -3726 |
| FWPT | STB | 1.5428e+06 | 51.19% | 2.9336e+06 | 900 | -2.9336e+06 |
| WBHP_INJE1 | psia | 4.5475e-13 | 1.137e-14% | 4.5475e-13 | 10 | 4.5475e-13 |
| WBHP_PRODU2 | psia | 286.04 | 8.83% | 823.33 | 310 | 1.1369e-13 |

</details>
