# NVIDIA H100 NVL

[All devices](../README.md) · campaign `6d7cf752`, fixed input volume K = 2^22 · collector output of 26 October 2026

| Property | Value |
|:---|:---|
| Vendor, architecture | NVIDIA, Hopper |
| OpenCL device | `NVIDIA H100 NVL`, OpenCL 3.0 CUDA 13.4.89, driver 615.71.09 |
| Device memory | 93.13 GiB |
| CUDA, for CGBN | compute capability 9.0; CGBN built with CUDA 12.9, driver API 13.4 |
| Run | 24 October 2026 23:57 UTC – 25 October 2026 00:14 UTC |
| MPA-OpenCL | 485 of 485 configurations verified |
| CGBN | 60 of 60 configurations verified |
| Time | minimum of five timed launches, device-event time |

## Fastest verified MPA-OpenCL time per cell

Time in µs of the fastest verified variant, which is given in parentheses. Every launch processes 16,384 operands at 256 bits, 8,192 at 512, 4,096 at 1024 and 2,048 at 2048.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 6.50 (w32-il64) | 6.24 (w32-il64) | 8.13 (w32-il) | 11.2 (w32-il) | 17.5 (w32-il) |
| SUBTRACT | 6.37 (w32-il64) | 6.78 (w32-il) | 8.16 (w32-il) | 11.0 (w32-il) | 17.5 (w32-il) |
| ADDMOD | 5.86 (w32-il) | 5.82 (w32-il) | 6.50 (w32-il64) | 7.78 (w32-il64) | 11.1 (w32-il) |
| SUBTRACTMOD | 5.76 (w32-il) | 5.54 (w32-il64) | 6.62 (w32-il) | 7.97 (w32-il) | 11.8 (w32-il) |
| MUL operand scan | 5.86 (w32-il64) | 6.02 (w32-il64) | 14.8 (w32-il64) | 32.4 (w32-il64) | 93.1 (w32-il64) |
| MUL product scan | 12.5 (w32) | 12.2 (w32-o64) | 30.9 (w32-il64) | 96.0 (w32-il64) | 343 (w32-il64) |
| MONTMUL | 7.14 (w32-il64) | 7.14 (w32-il64) | 10.9 (w32-il64) | 30.3 (w32-il64) | 115 (w32) |
| COMPARE | 5.98 (w32-o64) | 6.27 (w32-o64) | 8.06 (w32-il) | 11.2 (w32-il64) | 17.9 (w32-il) |
| REDUCE | 7.65 (w32-il64) | 7.55 (w32-il64) | 13.9 (w32-il64) | 46.4 (w32-il64) | 191 (w32-il64) |
| MODMUL | 80.0 (w32-o64) | 78.5 (w32-il64) | 227 (w32-il64) | 689 (w32-il64) | 2,151 (w32-il64) |
| MODEXP | 650 (w32-o64) | 644 (w32-o64) | 4,506 (w32-il64) | 48,021 (w32-il64) | 473,240 (w32-o64) |
| EXPONENTIATION | 144 (w32-o64) | 144 (w32-o64) | 6,374 (w32-il64) | 54,163 (w32-il64) | 453,870 (w32-il64) |
| DIVIDE | 85.3 (w32-il64) | 92.9 (w32-il64) | 300 (w32-il64) | 1,138 (w32-il64) | 5,235 (w32-il64) |
| ISQRT | 543 (w32-il64) | 616 (w32-il64) | 1,960 (w32-il64) | 8,140 (w32-o64) | 34,466 (w32-il64) |
| MODMUL_R2 | 8.26 (w32-o64) | 8.32 (w32-il64) | 16.4 (w32-il64) | 56.7 (w32-il64) | 229 (w32-il64) |

## All verified configurations

Minimum time in µs; the fastest variant of each cell is in bold. The reference `w32` kernel implements operations 1–7 only.

| Operation | Modulus | w8 | w16 | w32 | w32-opt | w32-o64 | w32-il | w32-il64 |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| ADD | secp256k1 | 13.4 | 8.96 | 6.88 | 7.17 | 6.88 | 6.69 | **6.50** |
| ADD | RSA-256 | 13.2 | 9.22 | 6.85 | 6.78 | 7.04 | 6.72 | **6.24** |
| ADD | brainpoolP512r1 | 28.0 | 15.7 | 10.3 | 10.3 | 10.4 | **8.13** | 8.38 |
| ADD | p1024 | 106 | 56.0 | 22.3 | 22.1 | 23.3 | **11.2** | 11.4 |
| ADD | p2048 | 202 | 105 | 38.9 | 38.8 | 39.3 | **17.5** | 18.0 |
| SUBTRACT | secp256k1 | 13.2 | 9.06 | 7.01 | 6.46 | 8.74 | 6.40 | **6.37** |
| SUBTRACT | RSA-256 | 13.4 | 9.38 | 6.98 | 6.94 | 7.07 | **6.78** | 6.88 |
| SUBTRACT | brainpoolP512r1 | 28.0 | 16.2 | 10.3 | 10.4 | 10.2 | **8.16** | 8.29 |
| SUBTRACT | p1024 | 107 | 55.6 | 22.5 | 22.2 | 21.9 | **11.0** | 11.0 |
| SUBTRACT | p2048 | 202 | 104 | 38.7 | 38.9 | 39.3 | **17.5** | 18.1 |
| ADDMOD | secp256k1 | 18.2 | 11.7 | 7.30 | 6.98 | 7.01 | **5.86** | 5.92 |
| ADDMOD | RSA-256 | 16.7 | 10.9 | 7.39 | 7.14 | 6.98 | **5.82** | 6.24 |
| ADDMOD | brainpoolP512r1 | 37.2 | 18.9 | 11.3 | 11.8 | 11.6 | 6.69 | **6.50** |
| ADDMOD | p1024 | 145 | 74.2 | 26.9 | 25.3 | 25.1 | 7.94 | **7.78** |
| ADDMOD | p2048 | 259 | 137 | 50.5 | 44.9 | 46.2 | **11.1** | 12.6 |
| SUBTRACTMOD | secp256k1 | 18.3 | 11.1 | 7.07 | 6.88 | 7.33 | **5.76** | 5.95 |
| SUBTRACTMOD | RSA-256 | 18.3 | 11.4 | 6.98 | 6.72 | 6.85 | 5.76 | **5.54** |
| SUBTRACTMOD | brainpoolP512r1 | 40.3 | 19.9 | 12.1 | 11.6 | 11.7 | **6.62** | 6.66 |
| SUBTRACTMOD | p1024 | 140 | 72.5 | 26.6 | 25.2 | 25.2 | **7.97** | 8.10 |
| SUBTRACTMOD | p2048 | 267 | 137 | 53.0 | 45.1 | 46.8 | **11.8** | 12.1 |
| MUL operand scan | secp256k1 | 379 | 107 | 28.6 | 10.4 | 9.47 | 6.56 | **5.86** |
| MUL operand scan | RSA-256 | 379 | 107 | 28.4 | 10.2 | 9.12 | 6.75 | **6.02** |
| MUL operand scan | brainpoolP512r1 | 2,735 | 717 | 160 | 23.6 | 22.0 | 15.6 | **14.8** |
| MUL operand scan | p1024 | 12,866 | 3,272 | 764 | 61.4 | 50.3 | 47.6 | **32.4** |
| MUL operand scan | p2048 | 50,480 | 12,777 | 2,878 | 171 | 133 | 170 | **93.1** |
| MUL product scan | secp256k1 | 93.6 | 32.2 | **12.5** | 14.0 | 12.5 | 13.7 | 13.0 |
| MUL product scan | RSA-256 | 93.1 | 32.3 | 12.7 | 13.3 | **12.2** | 13.9 | 13.0 |
| MUL product scan | brainpoolP512r1 | 647 | 180 | 54.4 | 51.5 | 51.8 | 33.1 | **30.9** |
| MUL product scan | p1024 | 4,829 | 1,241 | 323 | 318 | 319 | 105 | **96.0** |
| MUL product scan | p2048 | 19,075 | 4,845 | 1,224 | 1,219 | 1,220 | 378 | **343** |
| MONTMUL | secp256k1 | 42.9 | 16.5 | 7.58 | 9.34 | 8.06 | 8.70 | **7.14** |
| MONTMUL | RSA-256 | 43.0 | 16.6 | 7.62 | 9.60 | 8.38 | 8.26 | **7.14** |
| MONTMUL | brainpoolP512r1 | 126 | 41.6 | 16.0 | 22.7 | 15.0 | 18.5 | **10.9** |
| MONTMUL | p1024 | 1,028 | 138 | 43.3 | 69.0 | 46.9 | 52.8 | **30.3** |
| MONTMUL | p2048 | 20,784 | 859 | **115** | 218 | 149 | 186 | 117 |
| COMPARE | secp256k1 | 13.5 | 9.22 | – | 6.08 | **5.98** | 6.46 | 6.18 |
| COMPARE | RSA-256 | 13.4 | 9.60 | – | 6.46 | **6.27** | 6.43 | 6.56 |
| COMPARE | brainpoolP512r1 | 23.0 | 13.8 | – | 8.90 | 9.22 | **8.06** | 8.58 |
| COMPARE | p1024 | 53.2 | 29.3 | – | 16.2 | 16.7 | 11.3 | **11.2** |
| COMPARE | p2048 | 102 | 54.4 | – | 27.5 | 28.6 | **17.9** | 18.8 |
| REDUCE | secp256k1 | 81.6 | 74.0 | – | 10.1 | 8.10 | 9.86 | **7.65** |
| REDUCE | RSA-256 | 81.2 | 74.0 | – | 10.0 | 8.16 | 9.98 | **7.55** |
| REDUCE | brainpoolP512r1 | 227 | 229 | – | 28.5 | 17.2 | 25.5 | **13.9** |
| REDUCE | p1024 | 740 | 748 | – | 92.3 | 58.7 | 79.3 | **46.4** |
| REDUCE | p2048 | 46,020 | 2,889 | – | 307 | 214 | 293 | **191** |
| MODMUL | secp256k1 | 214 | 164 | – | 93.1 | **80.0** | 94.3 | 80.2 |
| MODMUL | RSA-256 | 217 | 162 | – | 96.1 | 78.9 | 95.0 | **78.5** |
| MODMUL | brainpoolP512r1 | 663 | 548 | – | 266 | 232 | 265 | **227** |
| MODMUL | p1024 | 3,900 | 1,810 | – | 859 | 706 | 845 | **689** |
| MODMUL | p2048 | 65,298 | 8,252 | – | 2,902 | 2,273 | 2,919 | **2,151** |
| MODEXP | secp256k1 | 9,638 | 1,964 | – | 1,390 | **650** | 1,349 | 657 |
| MODEXP | RSA-256 | 9,546 | 1,910 | – | 1,380 | **644** | 1,339 | 651 |
| MODEXP | brainpoolP512r1 | 99,310 | 12,061 | – | 11,799 | 4,524 | 11,791 | **4,506** |
| MODEXP | p1024 | 1,214,742 | 88,142 | – | 91,407 | 48,064 | 91,756 | **48,021** |
| MODEXP | p2048 | 22,128,942 | 1,146,256 | – | 710,348 | **473,240** | 733,583 | 483,780 |
| EXPONENTIATION | secp256k1 | 12,842 | 3,300 | – | 270 | **144** | 259 | 145 |
| EXPONENTIATION | RSA-256 | 12,844 | 3,299 | – | 270 | **144** | 260 | 145 |
| EXPONENTIATION | brainpoolP512r1 | 104,342 | 25,397 | – | 7,994 | 6,375 | 8,165 | **6,374** |
| EXPONENTIATION | p1024 | 879,374 | 204,695 | – | 63,069 | 54,850 | 62,369 | **54,163** |
| EXPONENTIATION | p2048 | 8,048,809 | 1,749,972 | – | 533,901 | 457,900 | 532,827 | **453,870** |
| DIVIDE | secp256k1 | 327 | 204 | – | 92.0 | 86.5 | 90.7 | **85.3** |
| DIVIDE | RSA-256 | 337 | 212 | – | 99.9 | 95.1 | 98.4 | **92.9** |
| DIVIDE | brainpoolP512r1 | 1,159 | 770 | – | 326 | 305 | 322 | **300** |
| DIVIDE | p1024 | 9,341 | 3,909 | – | 1,243 | 1,152 | 1,226 | **1,138** |
| DIVIDE | p2048 | 142,279 | 39,240 | – | 5,640 | 5,315 | 5,601 | **5,235** |
| ISQRT | secp256k1 | 2,032 | 1,307 | – | 565 | 545 | 576 | **543** |
| ISQRT | RSA-256 | 2,217 | 1,423 | – | 634 | 617 | 644 | **616** |
| ISQRT | brainpoolP512r1 | 9,742 | 5,392 | – | 2,141 | 2,014 | 2,147 | **1,960** |
| ISQRT | p1024 | 108,971 | 21,724 | – | 8,776 | **8,140** | 8,818 | 8,167 |
| ISQRT | p2048 | 1,812,845 | 218,509 | – | 54,553 | 34,877 | 50,730 | **34,466** |
| MODMUL_R2 | secp256k1 | 51.1 | 16.9 | – | 11.4 | **8.26** | 11.3 | 8.42 |
| MODMUL_R2 | RSA-256 | 51.2 | 17.0 | – | 11.4 | 8.58 | 11.7 | **8.32** |
| MODMUL_R2 | brainpoolP512r1 | 188 | 40.9 | – | 35.6 | 20.4 | 30.3 | **16.4** |
| MODMUL_R2 | p1024 | 1,456 | 128 | – | 113 | 73.0 | 96.3 | **56.7** |
| MODMUL_R2 | p2048 | 11,140 | 684 | – | 393 | 263 | 363 | **229** |

## Variants

| Variant | Fastest in |
|:---|---:|
| `w8` | 0 of 75 cells |
| `w16` | 0 of 75 cells |
| `w32` | 2 of 35 cells |
| `w32-opt` | 0 of 75 cells |
| `w32-o64` | 11 of 75 cells |
| `w32-il` | 16 of 75 cells |
| `w32-il64` | 46 of 75 cells |

An interleaved variant (`w32-il` or `w32-il64`) is the fastest in 62 of the 75 cells, and in 32 of the 35 cells of operations 1–7, where the reference `w32` also competes.

## Effect of `mul_hi()` and other ratios

Time with `MPA_MULHI` divided by time without it: the median over the pairs `w32-opt`/`w32-o64` and `w32-il`/`w32-il64` at the five moduli. Above 1, the build without `mul_hi()` is faster.

| Operations | Ratio |
|:---|---:|
| MODEXP | 2.06 |
| MONTMUL | 1.47 |
| MODMUL | 1.21 |
| MODMUL_R2 | 1.52 |
| ADD, SUBTRACT, ADDMOD, SUBTRACTMOD, COMPARE (control) | 0.99 |

MODMUL takes a median 8.8 times as long as MODMUL_R2 over the 30 configurations where both ran. At 2048 bits, `w8` modular exponentiation takes 47 times as long as the fastest optimised 32-bit variant.

## Comparison with CGBN

CGBN time divided by the time of the fastest verified MPA-OpenCL variant, so above 1 the MPA-OpenCL time is shorter. Both ran on the same inputs with the same output contracts, and every CGBN result was checked against GMP. CGBN used 128 threads per block and 8, 8, 16 and 32 threads per instance at 256, 512, 1024 and 2048 bits; modular exponentiation is the generic `cgbn_modular_power`. MPA-OpenCL has the shorter time in 21 of the 60 comparisons. The ratios describe this workload and these fixed configurations only.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 1.10 (w32-il64) | 1.16 (w32-il64) | 0.80 (w32-il) | 0.58 (w32-il) | 0.37 (w32-il) |
| SUBTRACT | 1.12 (w32-il64) | 1.08 (w32-il) | 0.84 (w32-il) | 0.59 (w32-il) | 0.36 (w32-il) |
| ADDMOD | 1.33 (w32-il) | 1.38 (w32-il) | 1.09 (w32-il64) | 0.90 (w32-il64) | 0.58 (w32-il) |
| SUBTRACTMOD | 1.28 (w32-il) | 1.40 (w32-il64) | 1.12 (w32-il) | 0.87 (w32-il) | 0.54 (w32-il) |
| MUL product scan | 0.61 (w32) | 0.60 (w32-o64) | 0.26 (w32-il64) | 0.088 (w32-il64) | 0.03 (w32-il64) |
| MONTMUL | 1.22 (w32-il64) | 1.26 (w32-il64) | 0.84 (w32-il64) | 0.31 (w32-il64) | 0.098 (w32) |
| COMPARE | 1.17 (w32-o64) | 1.23 (w32-o64) | 0.90 (w32-il) | 0.58 (w32-il64) | 0.36 (w32-il) |
| REDUCE | 1.20 (w32-il64) | 1.17 (w32-il64) | 0.67 (w32-il64) | 0.19 (w32-il64) | 0.038 (w32-il64) |
| MODMUL | 0.22 (w32-o64) | 0.22 (w32-il64) | 0.13 (w32-il64) | 0.054 (w32-il64) | 0.016 (w32-il64) |
| MODEXP | 5.09 (w32-o64) | 5.02 (w32-o64) | 1.21 (w32-il64) | 0.29 (w32-il64) | 0.077 (w32-o64) |
| DIVIDE | 0.15 (w32-il64) | 0.13 (w32-il64) | 0.064 (w32-il64) | 0.024 (w32-il64) | 0.0039 (w32-il64) |
| MODMUL_R2 | 1.25 (w32-o64) | 1.30 (w32-il64) | 0.68 (w32-il64) | 0.24 (w32-il64) | 0.077 (w32-il64) |

## Data

Every number on this page is computed from the rows with `profile_id` = `h100-nvl` in [`mpa-results.csv`](../mpa-results.csv), [`cgbn-results.csv`](../cgbn-results.csv) and [`comparisons.csv`](../comparisons.csv). Every timing sample and the raw record of each configuration are in the dataset, [10.5281/zenodo.23862619](https://doi.org/10.5281/zenodo.23862619).
