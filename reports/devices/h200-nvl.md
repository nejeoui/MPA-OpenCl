# NVIDIA H200 NVL

[All devices](../README.md) · campaign `6d7cf752`, fixed input volume K = 2^22 · collector output of 26 October 2026

| Property | Value |
|:---|:---|
| Vendor, architecture | NVIDIA, Hopper |
| OpenCL device | `NVIDIA H200 NVL`, OpenCL 3.0 CUDA 13.4.89, driver 615.71.09 |
| Device memory | 139.84 GiB |
| CUDA, for CGBN | compute capability 9.0; CGBN built with CUDA 12.9, driver API 13.4 |
| Run | 25 October 2026, 02:47–03:01 UTC |
| MPA-OpenCL | 485 of 485 configurations verified |
| CGBN | 60 of 60 configurations verified |
| Time | minimum of five timed launches, device-event time |

## Fastest verified MPA-OpenCL time per cell

Time in µs of the fastest verified variant, which is given in parentheses. Every launch processes 16,384 operands at 256 bits, 8,192 at 512, 4,096 at 1024 and 2,048 at 2048.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 5.86 (w32-il) | 5.79 (w32-il) | 7.49 (w32-il64) | 10.1 (w32-il64) | 16.4 (w32-il) |
| SUBTRACT | 5.70 (w32-il) | 5.76 (w32-il64) | 7.52 (w32-il) | 10.2 (w32-il, w32-il64) | 16.6 (w32-il) |
| ADDMOD | 4.51 (w32-il) | 5.02 (w32-il64) | 5.79 (w32-il64) | 7.07 (w32-il64) | 10.1 (w32-il) |
| SUBTRACTMOD | 4.83 (w32-il, w32-il64) | 4.96 (w32-il) | 5.66 (w32-il64) | 6.98 (w32-il) | 10.7 (w32-il) |
| MUL operand scan | 5.38 (w32-il64) | 5.73 (w32-il64) | 13.0 (w32-il64) | 31.6 (w32-il64) | 92.9 (w32-il64) |
| MUL product scan | 11.4 (w32-o64) | 11.4 (w32-o64) | 30.0 (w32-il64) | 94.0 (w32-il64) | 343 (w32-il64) |
| MONTMUL | 6.21 (w32-il64) | 5.95 (w32-il64) | 9.79 (w32-il64) | 29.5 (w32-il64) | 113 (w32) |
| COMPARE | 4.96 (w32-opt) | 5.31 (w32-o64) | 7.55 (w32-il64) | 9.92 (w32-il) | 17.6 (w32-il) |
| REDUCE | 6.66 (w32-o64) | 6.72 (w32-il64) | 13.1 (w32-il64) | 45.1 (w32-il64) | 191 (w32-il64) |
| MODMUL | 77.4 (w32-o64) | 75.8 (w32-o64) | 225 (w32-il64) | 682 (w32-o64) | 2,144 (w32-il64) |
| MODEXP | 648 (w32-o64) | 639 (w32-o64) | 4,483 (w32-il64) | 47,919 (w32-il64) | 472,572 (w32-o64) |
| EXPONENTIATION | 142 (w32-o64) | 141 (w32-o64) | 6,336 (w32-o64) | 53,902 (w32-il64) | 453,519 (w32-il64) |
| DIVIDE | 83.8 (w32-il64) | 91.6 (w32-il64) | 298 (w32-il64) | 1,134 (w32-il64) | 5,242 (w32-il64) |
| ISQRT | 541 (w32-il64) | 612 (w32-il64) | 1,963 (w32-il64) | 8,171 (w32-o64) | 34,414 (w32-il64) |
| MODMUL_R2 | 7.55 (w32-o64) | 7.68 (w32-o64) | 15.8 (w32-il64) | 55.9 (w32-il64) | 227 (w32-il64) |

## All verified configurations

Minimum time in µs; the fastest variant of each cell is in bold. The reference `w32` kernel implements operations 1–7 only.

| Operation | Modulus | w8 | w16 | w32 | w32-opt | w32-o64 | w32-il | w32-il64 |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| ADD | secp256k1 | 13.1 | 8.64 | 6.18 | 6.37 | 6.53 | **5.86** | 5.98 |
| ADD | RSA-256 | 13.6 | 8.19 | 6.43 | 6.30 | 6.34 | **5.79** | 6.14 |
| ADD | brainpoolP512r1 | 27.0 | 14.8 | 9.63 | 9.12 | 9.06 | 7.58 | **7.49** |
| ADD | p1024 | 105 | 54.1 | 20.9 | 20.8 | 20.9 | 10.2 | **10.1** |
| ADD | p2048 | 201 | 103 | 37.6 | 38.5 | 38.5 | **16.4** | 16.8 |
| SUBTRACT | secp256k1 | 13.1 | 8.03 | 6.14 | 6.37 | 5.98 | **5.70** | 5.92 |
| SUBTRACT | RSA-256 | 13.1 | 8.32 | 5.98 | 6.40 | 6.08 | 5.82 | **5.76** |
| SUBTRACT | brainpoolP512r1 | 27.0 | 14.9 | 8.99 | 9.15 | 9.18 | **7.52** | 7.68 |
| SUBTRACT | p1024 | 105 | 54.5 | 21.0 | 20.9 | 20.7 | **10.2** | **10.2** |
| SUBTRACT | p2048 | 201 | 102 | 37.5 | 37.5 | 38.5 | **16.6** | 17.1 |
| ADDMOD | secp256k1 | 18.3 | 10.6 | 6.43 | 5.60 | 5.79 | **4.51** | 4.96 |
| ADDMOD | RSA-256 | 16.8 | 9.41 | 6.18 | 5.95 | 6.30 | 6.02 | **5.02** |
| ADDMOD | brainpoolP512r1 | 36.1 | 18.5 | 10.3 | 11.0 | 11.6 | 6.11 | **5.79** |
| ADDMOD | p1024 | 142 | 73.4 | 25.7 | 24.9 | 24.5 | 7.30 | **7.07** |
| ADDMOD | p2048 | 257 | 134 | 49.5 | 45.5 | 46.8 | **10.1** | 11.6 |
| SUBTRACTMOD | secp256k1 | 18.1 | 10.3 | 6.02 | 5.89 | 6.11 | **4.83** | **4.83** |
| SUBTRACTMOD | RSA-256 | 17.8 | 10.4 | 5.92 | 5.86 | 5.92 | **4.96** | 5.02 |
| SUBTRACTMOD | brainpoolP512r1 | 39.3 | 19.4 | 10.8 | 10.8 | 10.8 | 5.98 | **5.66** |
| SUBTRACTMOD | p1024 | 138 | 72.2 | 26.4 | 24.4 | 24.5 | **6.98** | 7.10 |
| SUBTRACTMOD | p2048 | 264 | 135 | 51.8 | 46.0 | 46.4 | **10.7** | 11.3 |
| MUL operand scan | secp256k1 | 375 | 105 | 29.2 | 9.86 | 8.93 | 6.46 | **5.38** |
| MUL operand scan | RSA-256 | 377 | 105 | 29.3 | 9.86 | 9.12 | 5.95 | **5.73** |
| MUL operand scan | brainpoolP512r1 | 2,727 | 715 | 158 | 22.8 | 22.0 | 14.6 | **13.0** |
| MUL operand scan | p1024 | 12,834 | 3,263 | 759 | 60.6 | 49.7 | 46.1 | **31.6** |
| MUL operand scan | p2048 | 50,636 | 12,721 | 2,866 | 169 | 134 | 169 | **92.9** |
| MUL product scan | secp256k1 | 91.1 | 30.7 | 11.6 | 12.6 | **11.4** | 12.9 | 12.4 |
| MUL product scan | RSA-256 | 91.6 | 30.8 | 12.3 | 12.2 | **11.4** | 12.6 | 12.3 |
| MUL product scan | brainpoolP512r1 | 645 | 178 | 52.8 | 50.0 | 50.2 | 32.1 | **30.0** |
| MUL product scan | p1024 | 4,823 | 1,233 | 321 | 317 | 316 | 103 | **94.0** |
| MUL product scan | p2048 | 18,983 | 4,821 | 1,218 | 1,217 | 1,213 | 375 | **343** |
| MONTMUL | secp256k1 | 42.4 | 15.7 | 7.04 | 8.29 | 7.14 | 7.52 | **6.21** |
| MONTMUL | RSA-256 | 42.0 | 15.2 | 6.94 | 8.77 | 7.23 | 7.55 | **5.95** |
| MONTMUL | brainpoolP512r1 | 127 | 41.2 | 14.8 | 21.5 | 14.4 | 17.2 | **9.79** |
| MONTMUL | p1024 | 1,043 | 136 | 43.0 | 68.4 | 46.0 | 51.9 | **29.5** |
| MONTMUL | p2048 | 20,651 | 866 | **113** | 216 | 148 | 184 | 115 |
| COMPARE | secp256k1 | 13.2 | 8.03 | – | **4.96** | 5.12 | 5.70 | 5.57 |
| COMPARE | RSA-256 | 13.2 | 8.06 | – | 5.66 | **5.31** | 5.79 | 5.63 |
| COMPARE | brainpoolP512r1 | 22.0 | 13.8 | – | 8.32 | 8.77 | 7.71 | **7.55** |
| COMPARE | p1024 | 52.4 | 29.0 | – | 15.3 | 15.3 | **9.92** | 10.3 |
| COMPARE | p2048 | 100 | 52.9 | – | 26.7 | 27.6 | **17.6** | 18.2 |
| REDUCE | secp256k1 | 77.5 | 71.0 | – | 8.77 | **6.66** | 9.25 | 6.75 |
| REDUCE | RSA-256 | 78.0 | 71.1 | – | 8.83 | 6.82 | 9.25 | **6.72** |
| REDUCE | brainpoolP512r1 | 227 | 225 | – | 27.0 | 16.1 | 24.5 | **13.1** |
| REDUCE | p1024 | 737 | 743 | – | 90.5 | 57.0 | 78.2 | **45.1** |
| REDUCE | p2048 | 45,400 | 2,889 | – | 306 | 213 | 292 | **191** |
| MODMUL | secp256k1 | 210 | 160 | – | 93.2 | **77.4** | 93.2 | 79.1 |
| MODMUL | RSA-256 | 212 | 159 | – | 93.4 | **75.8** | 92.7 | 76.8 |
| MODMUL | brainpoolP512r1 | 657 | 545 | – | 264 | 229 | 261 | **225** |
| MODMUL | p1024 | 3,893 | 1,811 | – | 862 | **682** | 840 | 686 |
| MODMUL | p2048 | 66,006 | 8,213 | – | 2,887 | 2,269 | 2,917 | **2,144** |
| MODEXP | secp256k1 | 9,644 | 1,964 | – | 1,374 | **648** | 1,339 | 655 |
| MODEXP | RSA-256 | 9,533 | 1,900 | – | 1,371 | **639** | 1,335 | 645 |
| MODEXP | brainpoolP512r1 | 99,001 | 11,999 | – | 11,750 | 4,511 | 11,741 | **4,483** |
| MODEXP | p1024 | 1,207,355 | 87,966 | – | 91,243 | 47,963 | 91,497 | **47,919** |
| MODEXP | p2048 | 21,481,006 | 1,155,834 | – | 709,513 | **472,572** | 735,093 | 480,947 |
| EXPONENTIATION | secp256k1 | 12,806 | 3,276 | – | 265 | **142** | 257 | 142 |
| EXPONENTIATION | RSA-256 | 12,785 | 3,285 | – | 266 | **141** | 255 | 142 |
| EXPONENTIATION | brainpoolP512r1 | 103,943 | 25,252 | – | 7,962 | **6,336** | 8,120 | 6,340 |
| EXPONENTIATION | p1024 | 875,920 | 203,718 | – | 63,131 | 55,110 | 62,135 | **53,902** |
| EXPONENTIATION | p2048 | 8,060,376 | 1,744,310 | – | 532,687 | 457,484 | 532,703 | **453,519** |
| DIVIDE | secp256k1 | 325 | 202 | – | 91.1 | 84.5 | 89.6 | **83.8** |
| DIVIDE | RSA-256 | 334 | 212 | – | 98.9 | 93.3 | 97.5 | **91.6** |
| DIVIDE | brainpoolP512r1 | 1,160 | 767 | – | 325 | 304 | 320 | **298** |
| DIVIDE | p1024 | 9,321 | 3,919 | – | 1,239 | 1,146 | 1,228 | **1,134** |
| DIVIDE | p2048 | 144,757 | 39,663 | – | 5,630 | 5,318 | 5,587 | **5,242** |
| ISQRT | secp256k1 | 2,023 | 1,305 | – | 563 | 544 | 574 | **541** |
| ISQRT | RSA-256 | 2,211 | 1,418 | – | 633 | 616 | 642 | **612** |
| ISQRT | brainpoolP512r1 | 9,751 | 5,361 | – | 2,142 | 2,011 | 2,137 | **1,963** |
| ISQRT | p1024 | 108,903 | 21,711 | – | 8,814 | **8,171** | 8,798 | 8,231 |
| ISQRT | p2048 | 1,802,763 | 215,670 | – | 54,626 | 34,626 | 50,287 | **34,414** |
| MODMUL_R2 | secp256k1 | 50.6 | 15.8 | – | 10.5 | **7.55** | 10.8 | 7.90 |
| MODMUL_R2 | RSA-256 | 50.7 | 15.7 | – | 10.3 | **7.68** | 10.6 | 8.22 |
| MODMUL_R2 | brainpoolP512r1 | 189 | 41.4 | – | 33.9 | 20.5 | 29.6 | **15.8** |
| MODMUL_R2 | p1024 | 1,433 | 127 | – | 112 | 71.4 | 95.3 | **55.9** |
| MODMUL_R2 | p2048 | 11,108 | 672 | – | 393 | 261 | 358 | **227** |

## Variants

| Variant | Fastest in |
|:---|---:|
| `w8` | 0 of 75 cells |
| `w16` | 0 of 75 cells |
| `w32` | 1 of 35 cells |
| `w32-opt` | 1 of 75 cells |
| `w32-o64` | 16 of 75 cells |
| `w32-il` | 15 of 75 cells |
| `w32-il64` | 44 of 75 cells |

An interleaved variant (`w32-il` or `w32-il64`) is the fastest in 57 of the 75 cells, and in 32 of the 35 cells of operations 1–7, where the reference `w32` also competes. 2 cell(s) have a tie, which counts for each tied variant.

## Effect of `mul_hi()` and other ratios

Time with `MPA_MULHI` divided by time without it: the median over the pairs `w32-opt`/`w32-o64` and `w32-il`/`w32-il64` at the five moduli. Above 1, the build without `mul_hi()` is faster.

| Operations | Ratio |
|:---|---:|
| MODEXP | 2.06 |
| MONTMUL | 1.47 |
| MODMUL | 1.22 |
| MODMUL_R2 | 1.53 |
| ADD, SUBTRACT, ADDMOD, SUBTRACTMOD, COMPARE (control) | 0.99 |

MODMUL takes a median 9.0 times as long as MODMUL_R2 over the 30 configurations where both ran. At 2048 bits, `w8` modular exponentiation takes 45 times as long as the fastest optimised 32-bit variant.

## Comparison with CGBN

CGBN time divided by the time of the fastest verified MPA-OpenCL variant, so above 1 the MPA-OpenCL time is shorter. Both ran on the same inputs with the same output contracts, and every CGBN result was checked against GMP. CGBN used 128 threads per block and 8, 8, 16 and 32 threads per instance at 256, 512, 1024 and 2048 bits; modular exponentiation is the generic `cgbn_modular_power`. MPA-OpenCL has the shorter time in 17 of the 60 comparisons. The ratios describe this workload and these fixed configurations only.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 0.99 (w32-il) | 1.00 (w32-il) | 0.80 (w32-il64) | 0.50 (w32-il64) | 0.29 (w32-il) |
| SUBTRACT | 1.13 (w32-il) | 0.96 (w32-il64) | 0.69 (w32-il) | 0.55 (w32-il) | 0.29 (w32-il) |
| ADDMOD | 1.39 (w32-il) | 1.39 (w32-il64) | 0.96 (w32-il64) | 0.75 (w32-il64) | 0.47 (w32-il) |
| SUBTRACTMOD | 1.35 (w32-il) | 1.31 (w32-il) | 1.20 (w32-il64) | 0.78 (w32-il) | 0.49 (w32-il) |
| MUL product scan | 0.56 (w32-o64) | 0.56 (w32-o64) | 0.21 (w32-il64) | 0.074 (w32-il64) | 0.026 (w32-il64) |
| MONTMUL | 1.20 (w32-il64) | 1.30 (w32-il64) | 0.74 (w32-il64) | 0.29 (w32-il64) | 0.087 (w32) |
| COMPARE | 1.32 (w32-opt) | 1.14 (w32-o64) | 0.73 (w32-il64) | 0.57 (w32-il) | 0.30 (w32-il) |
| REDUCE | 1.13 (w32-o64) | 1.11 (w32-il64) | 0.60 (w32-il64) | 0.16 (w32-il64) | 0.03 (w32-il64) |
| MODMUL | 0.20 (w32-o64) | 0.21 (w32-o64) | 0.13 (w32-il64) | 0.05 (w32-o64) | 0.015 (w32-il64) |
| MODEXP | 5.08 (w32-o64) | 5.05 (w32-o64) | 1.22 (w32-il64) | 0.29 (w32-il64) | 0.077 (w32-o64) |
| DIVIDE | 0.14 (w32-il64) | 0.13 (w32-il64) | 0.061 (w32-il64) | 0.022 (w32-il64) | 0.0036 (w32-il64) |
| MODMUL_R2 | 1.27 (w32-o64) | 1.30 (w32-o64) | 0.63 (w32-il64) | 0.21 (w32-il64) | 0.069 (w32-il64) |

## Data

Every number on this page is computed from the rows with `profile_id` = `h200-nvl` in [`mpa-results.csv`](../mpa-results.csv), [`cgbn-results.csv`](../cgbn-results.csv) and [`comparisons.csv`](../comparisons.csv). Every timing sample and the raw record of each configuration are in the dataset, [10.5281/zenodo.23862619](https://doi.org/10.5281/zenodo.23862619).
