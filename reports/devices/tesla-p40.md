# NVIDIA Tesla P40

[All devices](../README.md) · campaign `6d7cf752`, fixed input volume K = 2^22 · collector output of 26 October 2026

| Property | Value |
|:---|:---|
| Vendor, architecture | NVIDIA, Pascal |
| OpenCL device | `Tesla P40`, OpenCL 3.0 CUDA 13.0.97, driver 580.126.09 |
| Device memory | 23.87 GiB |
| CUDA, for CGBN | compute capability 6.1; CGBN built with CUDA 12.9, driver API 13.0 |
| Run | 25 October 2026, 01:10–01:32 UTC |
| MPA-OpenCL | 485 of 485 configurations verified |
| CGBN | 60 of 60 configurations verified |
| Time | minimum of five timed launches, device-event time |

## Fastest verified MPA-OpenCL time per cell

Time in µs of the fastest verified variant, which is given in parentheses. Every launch processes 16,384 operands at 256 bits, 8,192 at 512, 4,096 at 1024 and 2,048 at 2048.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 5.12 (w32-il, w32-il64) | 5.12 (w32-il64) | 7.01 (w32-il64) | 10.2 (w32-il64) | 15.4 (w32-il, w32-il64) |
| SUBTRACT | 5.12 (w32-il64) | 5.12 (w32-il, w32-il64) | 6.14 (w32-il64) | 11.0 (w32-il) | 15.4 (w32-il, w32-il64) |
| ADDMOD | 7.14 (w32-il64) | 6.14 (w32-il64) | 7.17 (w32-il, w32-il64) | 7.17 (w32-il64) | 11.3 (w32-il64) |
| SUBTRACTMOD | 7.07 (w32-il64) | 6.14 (w32-il) | 7.17 (w32-il64) | 7.17 (w32-il64) | 11.3 (w32-il64) |
| MUL operand scan | 9.22 (w32-il64) | 9.18 (w32-il) | 25.6 (w32-il64) | 47.1 (w32-il64) | 220 (w32-il64) |
| MUL product scan | 27.6 (w32-il64) | 28.4 (w32-il64) | 77.8 (w32-il64) | 315 (w32) | 828 (w32) |
| MONTMUL | 15.4 (w32-il64) | 15.3 (w32-il64) | 32.8 (w32-il) | 63.5 (w32-il64) | 257 (w32-il64) |
| COMPARE | 5.12 (w32-il, w32-il64) | 5.12 (w32-il) | 7.17 (w32-il64) | 12.3 (w32-il, w32-il64) | 18.4 (w32-il) |
| REDUCE | 18.4 (w32-il64) | 19.5 (w32-il, w32-il64) | 55.3 (w32-opt) | 92.2 (w32-il64) | 348 (w32-o64, w32-il64) |
| MODMUL | 124 (w32-o64) | 138 (w32-il64) | 357 (w32-il64) | 926 (w32-il64) | 2,638 (w32-il64) |
| MODEXP | 3,452 (w32-o64) | 3,486 (w32-il64) | 21,624 (w32-opt) | 99,351 (w32-o64) | 909,126 (w32-o64) |
| EXPONENTIATION | 713 (w32-il64) | 713 (w32-il64) | 13,722 (w32-il64) | 89,309 (w32-il64) | 672,245 (w32-o64) |
| DIVIDE | 139 (w32-il) | 147 (w32-il64) | 465 (w32-il64) | 1,368 (w32-il64) | 5,659 (w32-il64) |
| ISQRT | 881 (w32-il64) | 935 (w32-il64) | 2,480 (w32-il64) | 8,984 (w32-il64) | 37,314 (w32-il64) |
| MODMUL_R2 | 40.9 (w32-il64) | 41.0 (w32-il64) | 64.5 (w32-il) | 110 (w32-il64) | 496 (w32-il64) |

## All verified configurations

Minimum time in µs; the fastest variant of each cell is in bold. The reference `w32` kernel implements operations 1–7 only.

| Operation | Modulus | w8 | w16 | w32 | w32-opt | w32-o64 | w32-il | w32-il64 |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| ADD | secp256k1 | 42.0 | 23.2 | 12.3 | 12.2 | 12.3 | **5.12** | **5.12** |
| ADD | RSA-256 | 42.0 | 26.5 | 12.3 | 12.3 | 12.3 | 5.92 | **5.12** |
| ADD | brainpoolP512r1 | 55.3 | 30.5 | 15.4 | 15.3 | 15.4 | 7.17 | **7.01** |
| ADD | p1024 | 69.6 | 36.8 | 20.5 | 23.6 | 23.4 | 10.3 | **10.2** |
| ADD | p2048 | 136 | 67.6 | 35.8 | 37.0 | 36.9 | **15.4** | **15.4** |
| SUBTRACT | secp256k1 | 42.2 | 26.6 | 12.5 | 13.2 | 13.0 | 5.86 | **5.12** |
| SUBTRACT | RSA-256 | 42.0 | 24.4 | 13.3 | 12.3 | 13.2 | **5.12** | **5.12** |
| SUBTRACT | brainpoolP512r1 | 55.3 | 29.7 | 15.3 | 15.2 | 14.3 | 7.17 | **6.14** |
| SUBTRACT | p1024 | 81.9 | 43.0 | 23.4 | 23.3 | 22.8 | **11.0** | 11.3 |
| SUBTRACT | p2048 | 134 | 67.6 | 35.8 | 36.9 | 35.8 | **15.4** | **15.4** |
| ADDMOD | secp256k1 | 55.3 | 34.8 | 16.4 | 19.4 | 19.3 | 7.17 | **7.14** |
| ADDMOD | RSA-256 | 52.2 | 33.6 | 15.4 | 19.4 | 19.5 | 7.01 | **6.14** |
| ADDMOD | brainpoolP512r1 | 75.8 | 36.9 | 19.4 | 24.6 | 24.3 | **7.17** | **7.17** |
| ADDMOD | p1024 | 141 | 71.7 | 30.7 | 27.6 | 27.6 | 8.19 | **7.17** |
| ADDMOD | p2048 | 221 | 112 | 59.4 | 41.0 | 39.9 | 13.3 | **11.3** |
| SUBTRACTMOD | secp256k1 | 55.3 | 34.9 | 16.4 | 19.5 | 19.2 | 7.17 | **7.07** |
| SUBTRACTMOD | RSA-256 | 56.1 | 35.8 | 16.4 | 19.5 | 19.5 | **6.14** | 7.14 |
| SUBTRACTMOD | brainpoolP512r1 | 86.0 | 40.9 | 22.5 | 24.6 | 24.3 | 8.13 | **7.17** |
| SUBTRACTMOD | p1024 | 118 | 60.4 | 30.7 | 27.6 | 27.6 | 8.19 | **7.17** |
| SUBTRACTMOD | p2048 | 195 | 98.3 | 50.5 | 39.9 | 39.9 | 12.3 | **11.3** |
| MUL operand scan | secp256k1 | 1,758 | 550 | 131 | 26.6 | 25.6 | 9.44 | **9.22** |
| MUL operand scan | RSA-256 | 1,750 | 549 | 131 | 26.3 | 26.6 | **9.18** | 9.22 |
| MUL operand scan | brainpoolP512r1 | 4,845 | 1,252 | 347 | 50.2 | 51.2 | 27.6 | **25.6** |
| MUL operand scan | p1024 | 12,114 | 3,154 | 811 | 72.7 | 68.6 | 53.3 | **47.1** |
| MUL operand scan | p2048 | 39,342 | 9,958 | 2,518 | 279 | 242 | 243 | **220** |
| MUL product scan | secp256k1 | 1,171 | 289 | 74.6 | 67.6 | 73.7 | 28.7 | **27.6** |
| MUL product scan | RSA-256 | 1,169 | 289 | 74.8 | 67.6 | 73.7 | 28.7 | **28.4** |
| MUL product scan | brainpoolP512r1 | 2,525 | 635 | 166 | 137 | 138 | 79.0 | **77.8** |
| MUL product scan | p1024 | 4,823 | 1,212 | **315** | 353 | 345 | 351 | 341 |
| MUL product scan | p2048 | 12,619 | 3,225 | **828** | 1,127 | 1,101 | 1,433 | 1,345 |
| MONTMUL | secp256k1 | 159 | 49.2 | 20.5 | 21.2 | 21.4 | 16.4 | **15.4** |
| MONTMUL | RSA-256 | 157 | 48.1 | 20.5 | 20.5 | 20.5 | 16.4 | **15.3** |
| MONTMUL | brainpoolP512r1 | 471 | 111 | 34.8 | 44.0 | 74.8 | **32.8** | 61.4 |
| MONTMUL | p1024 | 1,770 | 321 | 76.8 | 101 | 80.9 | 78.8 | **63.5** |
| MONTMUL | p2048 | 26,146 | 1,454 | 294 | 301 | 283 | 293 | **257** |
| COMPARE | secp256k1 | 30.6 | 19.4 | – | 11.3 | 11.3 | **5.12** | **5.12** |
| COMPARE | RSA-256 | 29.7 | 20.4 | – | 11.3 | 11.3 | **5.12** | 5.79 |
| COMPARE | brainpoolP512r1 | 39.9 | 22.5 | – | 16.4 | 16.4 | 8.16 | **7.17** |
| COMPARE | p1024 | 77.8 | 41.0 | – | 21.5 | 21.5 | **12.3** | **12.3** |
| COMPARE | p2048 | 127 | 64.5 | – | 33.8 | 33.8 | **18.4** | 22.5 |
| REDUCE | secp256k1 | 227 | 119 | – | 22.5 | 22.5 | 19.5 | **18.4** |
| REDUCE | RSA-256 | 227 | 122 | – | 22.5 | 22.5 | **19.5** | **19.5** |
| REDUCE | brainpoolP512r1 | 496 | 282 | – | **55.3** | 79.9 | 56.3 | 81.9 |
| REDUCE | p1024 | 1,831 | 602 | – | 125 | 108 | 111 | **92.2** |
| REDUCE | p2048 | 101,616 | 3,348 | – | 432 | **348** | 412 | **348** |
| MODMUL | secp256k1 | 662 | 323 | – | 143 | **124** | 163 | 137 |
| MODMUL | RSA-256 | 778 | 379 | – | 166 | 145 | 161 | **138** |
| MODMUL | brainpoolP512r1 | 1,867 | 961 | – | 392 | 373 | 379 | **357** |
| MODMUL | p1024 | 6,691 | 2,259 | – | 969 | 933 | 967 | **926** |
| MODMUL | p2048 | 238,934 | 11,203 | – | 3,040 | 2,670 | 3,016 | **2,638** |
| MODEXP | secp256k1 | 28,997 | 6,367 | – | 5,063 | **3,452** | 5,082 | 3,457 |
| MODEXP | RSA-256 | 28,951 | 6,370 | – | 5,037 | 3,508 | 5,065 | **3,486** |
| MODEXP | brainpoolP512r1 | 340,641 | 32,282 | – | **21,624** | 35,215 | 22,001 | 37,364 |
| MODEXP | p1024 | 1,505,313 | 200,539 | – | 147,682 | **99,351** | 146,789 | 99,800 |
| MODEXP | p2048 | 29,632,376 | 4,142,419 | – | 1,063,639 | **909,126** | 1,063,883 | 1,002,013 |
| EXPONENTIATION | secp256k1 | 150,407 | 27,520 | – | 762 | 722 | 758 | **713** |
| EXPONENTIATION | RSA-256 | 150,409 | 27,514 | – | 762 | 722 | 759 | **713** |
| EXPONENTIATION | brainpoolP512r1 | 795,212 | 199,007 | – | 14,612 | 13,787 | 14,658 | **13,722** |
| EXPONENTIATION | p1024 | 3,496,964 | 831,373 | – | 104,551 | 90,117 | 104,926 | **89,309** |
| EXPONENTIATION | p2048 | 28,975,948 | 6,837,218 | – | 784,493 | **672,245** | 790,313 | 678,793 |
| DIVIDE | secp256k1 | 512 | 330 | – | 154 | 157 | **139** | 141 |
| DIVIDE | RSA-256 | 518 | 331 | – | 154 | 157 | 148 | **147** |
| DIVIDE | brainpoolP512r1 | 2,210 | 2,830 | – | 492 | 489 | 467 | **465** |
| DIVIDE | p1024 | 87,861 | 31,243 | – | 3,261 | 1,375 | 3,185 | **1,368** |
| DIVIDE | p2048 | 438,100 | 367,792 | – | 61,356 | 5,662 | 61,307 | **5,659** |
| ISQRT | secp256k1 | 7,517 | 3,766 | – | 1,078 | 890 | 967 | **881** |
| ISQRT | RSA-256 | 7,518 | 3,769 | – | 1,132 | 944 | 1,025 | **935** |
| ISQRT | brainpoolP512r1 | 32,801 | 15,748 | – | 2,775 | 2,782 | 3,162 | **2,480** |
| ISQRT | p1024 | 406,773 | 143,426 | – | 9,546 | 9,735 | 9,064 | **8,984** |
| ISQRT | p2048 | 4,779,657 | 3,266,052 | – | 220,071 | 37,473 | 220,049 | **37,314** |
| MODMUL_R2 | secp256k1 | 196 | 64.5 | – | 61.4 | 46.1 | 53.3 | **40.9** |
| MODMUL_R2 | RSA-256 | 197 | 66.6 | – | 61.5 | 47.1 | 54.3 | **41.0** |
| MODMUL_R2 | brainpoolP512r1 | 496 | 106 | – | 74.8 | 148 | **64.5** | 139 |
| MODMUL_R2 | p1024 | 1,569 | 191 | – | 154 | 123 | 137 | **110** |
| MODMUL_R2 | p2048 | 12,295 | 2,459 | – | 581 | 538 | 558 | **496** |

## Variants

| Variant | Fastest in |
|:---|---:|
| `w8` | 0 of 75 cells |
| `w16` | 0 of 75 cells |
| `w32` | 2 of 35 cells |
| `w32-opt` | 2 of 75 cells |
| `w32-o64` | 6 of 75 cells |
| `w32-il` | 16 of 75 cells |
| `w32-il64` | 58 of 75 cells |

An interleaved variant (`w32-il` or `w32-il64`) is the fastest in 65 of the 75 cells, and in 33 of the 35 cells of operations 1–7, where the reference `w32` also competes. 9 cell(s) have a tie, which counts for each tied variant.

## Effect of `mul_hi()` and other ratios

Time with `MPA_MULHI` divided by time without it: the median over the pairs `w32-opt`/`w32-o64` and `w32-il`/`w32-il64` at the five moduli. Above 1, the build without `mul_hi()` is faster.

| Operations | Ratio |
|:---|---:|
| MODEXP | 1.44 |
| MONTMUL | 1.07 |
| MODMUL | 1.14 |
| MODMUL_R2 | 1.25 |
| ADD, SUBTRACT, ADDMOD, SUBTRACTMOD, COMPARE (control) | 1.00 |

MODMUL takes a median 4.8 times as long as MODMUL_R2 over the 30 configurations where both ran. At 2048 bits, `w8` modular exponentiation takes 33 times as long as the fastest optimised 32-bit variant.

## Comparison with CGBN

CGBN time divided by the time of the fastest verified MPA-OpenCL variant, so above 1 the MPA-OpenCL time is shorter. Both ran on the same inputs with the same output contracts, and every CGBN result was checked against GMP. CGBN used 128 threads per block and 8, 8, 16 and 32 threads per instance at 256, 512, 1024 and 2048 bits; modular exponentiation is the generic `cgbn_modular_power`. MPA-OpenCL has the shorter time in 27 of the 60 comparisons. The ratios describe this workload and these fixed configurations only.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 2.17 (w32-il) | 2.04 (w32-il64) | 2.00 (w32-il64) | 2.11 (w32-il64) | 1.96 (w32-il) |
| SUBTRACT | 1.92 (w32-il64) | 2.04 (w32-il) | 2.19 (w32-il64) | 1.98 (w32-il) | 1.99 (w32-il) |
| ADDMOD | 1.47 (w32-il64) | 1.73 (w32-il64) | 1.92 (w32-il) | 3.08 (w32-il64) | 2.70 (w32-il64) |
| SUBTRACTMOD | 1.51 (w32-il64) | 1.79 (w32-il) | 1.89 (w32-il64) | 3.04 (w32-il64) | 2.72 (w32-il64) |
| MUL product scan | 0.44 (w32-il64) | 0.45 (w32-il64) | 0.23 (w32-il64) | 0.086 (w32) | 0.045 (w32) |
| MONTMUL | 0.97 (w32-il64) | 0.97 (w32-il64) | 0.61 (w32-il) | 0.54 (w32-il64) | 0.19 (w32-il64) |
| COMPARE | 1.94 (w32-il) | 2.18 (w32-il) | 1.95 (w32-il64) | 1.79 (w32-il) | 1.87 (w32-il) |
| REDUCE | 0.76 (w32-il64) | 0.72 (w32-il) | 0.39 (w32-opt) | 0.26 (w32-il64) | 0.091 (w32-o64) |
| MODMUL | 0.32 (w32-o64) | 0.29 (w32-il64) | 0.15 (w32-il64) | 0.097 (w32-il64) | 0.051 (w32-il64) |
| MODEXP | 1.99 (w32-o64) | 1.96 (w32-il64) | 0.90 (w32-opt) | 0.63 (w32-o64) | 0.23 (w32-o64) |
| DIVIDE | 0.13 (w32-il) | 0.14 (w32-il64) | 0.045 (w32-il64) | 0.017 (w32-il64) | 0.0059 (w32-il64) |
| MODMUL_R2 | 0.62 (w32-il64) | 0.63 (w32-il64) | 0.46 (w32-il) | 0.43 (w32-il64) | 0.17 (w32-il64) |

## Data

Every number on this page is computed from the rows with `profile_id` = `tesla-p40` in [`mpa-results.csv`](../mpa-results.csv), [`cgbn-results.csv`](../cgbn-results.csv) and [`comparisons.csv`](../comparisons.csv). Every timing sample and the raw record of each configuration are in the dataset, [10.5281/zenodo.23862619](https://doi.org/10.5281/zenodo.23862619).
