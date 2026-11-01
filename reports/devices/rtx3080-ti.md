# NVIDIA GeForce RTX 3080 Ti

[All devices](../README.md) · campaign `6d7cf752`, fixed input volume K = 2^22 · collector output of 26 October 2026

| Property | Value |
|:---|:---|
| Vendor, architecture | NVIDIA, Ampere |
| OpenCL device | `NVIDIA GeForce RTX 3080 Ti`, OpenCL 3.0 CUDA 13.2.82, driver 595.71.05 |
| Device memory | 11.63 GiB |
| CUDA, for CGBN | compute capability 8.6; CGBN built with CUDA 12.9, driver API 13.2 |
| Run | 24 October 2026, 18:40–19:01 UTC |
| MPA-OpenCL | 485 of 485 configurations verified |
| CGBN | 60 of 60 configurations verified |
| Time | minimum of five timed launches, device-event time |

## Fastest verified MPA-OpenCL time per cell

Time in µs of the fastest verified variant, which is given in parentheses. Every launch processes 16,384 operands at 256 bits, 8,192 at 512, 4,096 at 1024 and 2,048 at 2048.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 7.17 (w32-il64) | 7.17 (w32-il, w32-il64) | 8.93 (w32-il) | 12.3 (w32-il) | 17.4 (w32-il, w32-il64) |
| SUBTRACT | 6.94 (w32-il) | 7.17 (w32-il) | 8.19 (w32-il) | 11.3 (w32-il, w32-il64) | 17.4 (w32-il64) |
| ADDMOD | 7.17 (w32-il, w32-il64) | 7.17 (w32-il, w32-il64) | 8.00 (w32-il) | 9.22 (w32-il64) | 13.3 (w32-il, w32-il64) |
| SUBTRACTMOD | 7.17 (w32-il64) | 7.17 (w32-il64) | 7.17 (w32-il) | 9.22 (w32-il, w32-il64) | 13.1 (w32-il64) |
| MUL operand scan | 7.17 (w32-il64) | 7.17 (w32-il64) | 15.4 (w32-il64) | 33.8 (w32-il64) | 99.3 (w32-il64) |
| MUL product scan | 14.3 (w32-il64) | 14.3 (w32-il64) | 32.8 (w32-il64) | 102 (w32-il64) | 423 (w32-il64) |
| MONTMUL | 9.22 (w32-o64, w32-il64) | 8.19 (w32-il64) | 12.2 (w32-il64) | 32.7 (w32-il64) | 133 (w32) |
| COMPARE | 7.17 (w32-o64, w32-il) | 7.17 (w32-opt, w32-o64, w32-il, w32-il64) | 8.19 (w32-il64) | 11.3 (w32-il) | 18.4 (w32-il64) |
| REDUCE | 9.06 (w32-o64) | 9.22 (w32-o64, w32-il64) | 15.3 (w32-il64) | 51.2 (w32-il64) | 211 (w32-il64) |
| MODMUL | 72.7 (w32-o64) | 71.6 (w32-o64) | 194 (w32-il64) | 667 (w32-o64) | 2,706 (w32-o64) |
| MODEXP | 724 (w32-o64) | 703 (w32-o64) | 4,941 (w32-o64) | 52,712 (w32-o64) | 613,100 (w32-o64) |
| EXPONENTIATION | 156 (w32-o64) | 155 (w32-o64) | 7,090 (w32-o64) | 62,838 (w32-il64) | 537,543 (w32-o64) |
| DIVIDE | 98.3 (w32-il64) | 104 (w32-il64) | 383 (w32-il64) | 1,869 (w32-il) | 15,239 (w32-o64) |
| ISQRT | 559 (w32-il64) | 652 (w32-il64) | 2,050 (w32-il64) | 8,283 (w32-il64) | 33,609 (w32-il64) |
| MODMUL_R2 | 9.98 (w32-il64) | 10.2 (w32-o64, w32-il64) | 18.4 (w32-il64) | 60.4 (w32-il64) | 269 (w32-il64) |

## All verified configurations

Minimum time in µs; the fastest variant of each cell is in bold. The reference `w32` kernel implements operations 1–7 only.

| Operation | Modulus | w8 | w16 | w32 | w32-opt | w32-o64 | w32-il | w32-il64 |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| ADD | secp256k1 | 19.5 | 12.3 | 9.22 | 9.22 | 9.22 | 7.26 | **7.17** |
| ADD | RSA-256 | 19.5 | 12.3 | 9.22 | 9.22 | 9.22 | **7.17** | **7.17** |
| ADD | brainpoolP512r1 | 30.7 | 18.4 | 11.1 | 11.3 | 10.3 | **8.93** | 8.99 |
| ADD | p1024 | 94.2 | 50.2 | 25.4 | 25.4 | 24.6 | **12.3** | 12.3 |
| ADD | p2048 | 182 | 94.2 | 45.8 | 45.1 | 45.8 | **17.4** | **17.4** |
| SUBTRACT | secp256k1 | 19.5 | 12.3 | 10.2 | 9.15 | 9.22 | **6.94** | 7.17 |
| SUBTRACT | RSA-256 | 19.5 | 12.3 | 10.2 | 9.98 | 9.22 | **7.17** | 8.19 |
| SUBTRACT | brainpoolP512r1 | 30.7 | 17.4 | 11.3 | 11.3 | 11.1 | **8.19** | 9.22 |
| SUBTRACT | p1024 | 93.9 | 50.2 | 25.6 | 25.6 | 25.6 | **11.3** | **11.3** |
| SUBTRACT | p2048 | 181 | 94.2 | 45.1 | 46.0 | 45.0 | 18.4 | **17.4** |
| ADDMOD | secp256k1 | 27.6 | 16.5 | 10.1 | 7.20 | 8.19 | **7.17** | **7.17** |
| ADDMOD | RSA-256 | 25.6 | 15.4 | 10.1 | 8.06 | 9.95 | **7.17** | **7.17** |
| ADDMOD | brainpoolP512r1 | 41.0 | 21.5 | 12.3 | 13.3 | 13.3 | **8.00** | 8.10 |
| ADDMOD | p1024 | 134 | 70.7 | 30.7 | 27.6 | 27.6 | 10.1 | **9.22** |
| ADDMOD | p2048 | 242 | 124 | 58.0 | 49.2 | 50.0 | **13.3** | **13.3** |
| SUBTRACTMOD | secp256k1 | 27.6 | 16.4 | 10.2 | 7.97 | 9.92 | 7.39 | **7.17** |
| SUBTRACTMOD | RSA-256 | 27.6 | 16.4 | 10.2 | 8.16 | 8.19 | 8.19 | **7.17** |
| SUBTRACTMOD | brainpoolP512r1 | 44.0 | 22.5 | 13.3 | 12.3 | 13.3 | **7.17** | 8.00 |
| SUBTRACTMOD | p1024 | 132 | 69.6 | 30.6 | 27.6 | 27.6 | **9.22** | **9.22** |
| SUBTRACTMOD | p2048 | 251 | 130 | 61.4 | 50.2 | 50.0 | 13.6 | **13.1** |
| MUL operand scan | secp256k1 | 569 | 169 | 50.1 | 14.3 | 14.2 | 7.84 | **7.17** |
| MUL operand scan | RSA-256 | 569 | 168 | 49.2 | 14.3 | 14.3 | 8.19 | **7.17** |
| MUL operand scan | brainpoolP512r1 | 2,892 | 743 | 182 | 25.6 | 25.4 | 16.4 | **15.4** |
| MUL operand scan | p1024 | 13,669 | 3,451 | 809 | 64.4 | 56.3 | 43.0 | **33.8** |
| MUL operand scan | p2048 | 54,133 | 13,647 | 3,135 | 183 | 150 | 139 | **99.3** |
| MUL product scan | secp256k1 | 101 | 36.8 | 15.4 | 15.4 | 14.6 | 15.2 | **14.3** |
| MUL product scan | RSA-256 | 101 | 36.9 | 15.4 | 15.4 | 15.2 | 15.1 | **14.3** |
| MUL product scan | brainpoolP512r1 | 700 | 191 | 57.3 | 56.3 | 57.3 | 35.8 | **32.8** |
| MUL product scan | p1024 | 5,280 | 1,346 | 348 | 348 | 348 | 114 | **102** |
| MUL product scan | p2048 | 20,972 | 5,372 | 1,343 | 1,357 | 1,359 | 469 | **423** |
| MONTMUL | secp256k1 | 53.2 | 21.5 | 10.2 | 10.2 | **9.22** | 10.2 | **9.22** |
| MONTMUL | RSA-256 | 54.3 | 22.5 | 10.1 | 10.2 | 9.95 | 9.22 | **8.19** |
| MONTMUL | brainpoolP512r1 | 159 | 48.1 | 16.4 | 22.5 | 16.1 | 18.2 | **12.2** |
| MONTMUL | p1024 | 874 | 163 | 46.1 | 68.5 | 50.4 | 48.9 | **32.7** |
| MONTMUL | p2048 | 23,220 | 775 | **133** | 203 | 165 | 179 | 137 |
| COMPARE | secp256k1 | 20.3 | 13.3 | – | 7.39 | **7.17** | **7.17** | 7.90 |
| COMPARE | RSA-256 | 19.5 | 13.3 | – | **7.17** | **7.17** | **7.17** | **7.17** |
| COMPARE | brainpoolP512r1 | 25.6 | 15.4 | – | 10.2 | 10.2 | 8.96 | **8.19** |
| COMPARE | p1024 | 57.3 | 31.7 | – | 17.4 | 18.1 | **11.3** | 12.0 |
| COMPARE | p2048 | 109 | 58.4 | – | 30.5 | 29.7 | 19.5 | **18.4** |
| REDUCE | secp256k1 | 91.9 | 63.4 | – | 10.2 | **9.06** | 11.2 | 9.22 |
| REDUCE | RSA-256 | 92.2 | 63.5 | – | 11.2 | **9.22** | 11.3 | **9.22** |
| REDUCE | brainpoolP512r1 | 243 | 201 | – | 27.6 | 17.6 | 25.6 | **15.3** |
| REDUCE | p1024 | 1,326 | 721 | – | 87.0 | 63.5 | 76.5 | **51.2** |
| REDUCE | p2048 | 53,325 | 3,219 | – | 285 | 239 | 272 | **211** |
| MODMUL | secp256k1 | 236 | 143 | – | 81.9 | **72.7** | 81.2 | 73.7 |
| MODMUL | RSA-256 | 237 | 143 | – | 79.9 | **71.6** | 79.9 | 71.7 |
| MODMUL | brainpoolP512r1 | 722 | 509 | – | 244 | 195 | 238 | **194** |
| MODMUL | p1024 | 5,461 | 1,961 | – | 859 | **667** | 839 | 677 |
| MODMUL | p2048 | 66,543 | 8,764 | – | 3,146 | **2,706** | 3,147 | 2,841 |
| MODEXP | secp256k1 | 10,621 | 2,136 | – | 1,354 | **724** | 1,358 | 726 |
| MODEXP | RSA-256 | 10,483 | 2,066 | – | 1,329 | **703** | 1,326 | 716 |
| MODEXP | brainpoolP512r1 | 140,209 | 13,792 | – | 10,929 | **4,941** | 10,840 | 4,948 |
| MODEXP | p1024 | 1,200,824 | 187,298 | – | 84,624 | **52,712** | 84,978 | 52,993 |
| MODEXP | p2048 | 25,620,409 | 3,646,459 | – | 641,485 | **613,100** | 676,224 | 625,644 |
| EXPONENTIATION | secp256k1 | 16,607 | 4,638 | – | 266 | **156** | 261 | 159 |
| EXPONENTIATION | RSA-256 | 16,634 | 4,631 | – | 267 | **155** | 263 | 158 |
| EXPONENTIATION | brainpoolP512r1 | 104,210 | 26,139 | – | 8,710 | **7,090** | 9,050 | 7,090 |
| EXPONENTIATION | p1024 | 882,176 | 206,938 | – | 67,688 | 64,954 | 66,559 | **62,838** |
| EXPONENTIATION | p2048 | 12,009,969 | 1,859,935 | – | 557,020 | **537,543** | 552,667 | 559,821 |
| DIVIDE | secp256k1 | 375 | 267 | – | 105 | 99.3 | 103 | **98.3** |
| DIVIDE | RSA-256 | 382 | 273 | – | 111 | 106 | 109 | **104** |
| DIVIDE | brainpoolP512r1 | 1,303 | 1,319 | – | 404 | 393 | 389 | **383** |
| DIVIDE | p1024 | 12,320 | 10,418 | – | 1,882 | 2,062 | **1,869** | 2,045 |
| DIVIDE | p2048 | 250,349 | 148,889 | – | 19,548 | **15,239** | 19,512 | 15,276 |
| ISQRT | secp256k1 | 2,262 | 1,882 | – | 591 | 562 | 593 | **559** |
| ISQRT | RSA-256 | 2,487 | 2,070 | – | 682 | 655 | 684 | **652** |
| ISQRT | brainpoolP512r1 | 10,851 | 11,179 | – | 2,207 | 2,071 | 2,457 | **2,050** |
| ISQRT | p1024 | 148,479 | 78,969 | – | 9,985 | 8,332 | 9,241 | **8,283** |
| ISQRT | p2048 | 3,006,980 | 1,313,005 | – | 98,377 | 33,631 | 108,668 | **33,609** |
| MODMUL_R2 | secp256k1 | 62.1 | 20.2 | – | 12.3 | 10.2 | 12.3 | **9.98** |
| MODMUL_R2 | RSA-256 | 60.4 | 20.5 | – | 12.3 | **10.2** | 13.2 | **10.2** |
| MODMUL_R2 | brainpoolP512r1 | 240 | 45.0 | – | 33.8 | 22.3 | 30.7 | **18.4** |
| MODMUL_R2 | p1024 | 1,416 | 186 | – | 108 | 77.8 | 91.1 | **60.4** |
| MODMUL_R2 | p2048 | 11,389 | 902 | – | 369 | 310 | 340 | **269** |

## Variants

| Variant | Fastest in |
|:---|---:|
| `w8` | 0 of 75 cells |
| `w16` | 0 of 75 cells |
| `w32` | 1 of 35 cells |
| `w32-opt` | 1 of 75 cells |
| `w32-o64` | 20 of 75 cells |
| `w32-il` | 18 of 75 cells |
| `w32-il64` | 49 of 75 cells |

An interleaved variant (`w32-il` or `w32-il64`) is the fastest in 54 of the 75 cells, and in 33 of the 35 cells of operations 1–7, where the reference `w32` also competes. 12 cell(s) have a tie, which counts for each tied variant.

## Effect of `mul_hi()` and other ratios

Time with `MPA_MULHI` divided by time without it: the median over the pairs `w32-opt`/`w32-o64` and `w32-il`/`w32-il64` at the five moduli. Above 1, the build without `mul_hi()` is faster.

| Operations | Ratio |
|:---|---:|
| MODEXP | 1.86 |
| MONTMUL | 1.27 |
| MODMUL | 1.14 |
| MODMUL_R2 | 1.27 |
| ADD, SUBTRACT, ADDMOD, SUBTRACTMOD, COMPARE (control) | 1.00 |

MODMUL takes a median 7.3 times as long as MODMUL_R2 over the 30 configurations where both ran. At 2048 bits, `w8` modular exponentiation takes 42 times as long as the fastest optimised 32-bit variant.

## Comparison with CGBN

CGBN time divided by the time of the fastest verified MPA-OpenCL variant, so above 1 the MPA-OpenCL time is shorter. Both ran on the same inputs with the same output contracts, and every CGBN result was checked against GMP. CGBN used 128 threads per block and 8, 8, 16 and 32 threads per instance at 256, 512, 1024 and 2048 bits; modular exponentiation is the generic `cgbn_modular_power`. MPA-OpenCL has the shorter time in 23 of the 60 comparisons. The ratios describe this workload and these fixed configurations only.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 1.29 (w32-il64) | 1.42 (w32-il) | 0.95 (w32-il) | 0.66 (w32-il) | 0.47 (w32-il) |
| SUBTRACT | 1.30 (w32-il) | 1.29 (w32-il) | 1.07 (w32-il) | 0.75 (w32-il) | 0.47 (w32-il64) |
| ADDMOD | 1.64 (w32-il) | 1.46 (w32-il) | 1.28 (w32-il) | 0.93 (w32-il64) | 0.62 (w32-il) |
| SUBTRACTMOD | 1.76 (w32-il64) | 1.47 (w32-il64) | 1.33 (w32-il) | 0.95 (w32-il) | 0.67 (w32-il64) |
| MUL product scan | 0.77 (w32-il64) | 0.74 (w32-il64) | 0.37 (w32-il64) | 0.13 (w32-il64) | 0.036 (w32-il64) |
| MONTMUL | 1.35 (w32-o64) | 1.71 (w32-il64) | 0.91 (w32-il64) | 0.41 (w32-il64) | 0.14 (w32) |
| COMPARE | 1.41 (w32-o64) | 1.52 (w32-opt) | 1.08 (w32-il64) | 0.78 (w32-il) | 0.45 (w32-il64) |
| REDUCE | 1.58 (w32-o64) | 1.64 (w32-o64) | 0.94 (w32-il64) | 0.23 (w32-il64) | 0.049 (w32-il64) |
| MODMUL | 0.44 (w32-o64) | 0.43 (w32-o64) | 0.23 (w32-il64) | 0.084 (w32-o64) | 0.022 (w32-o64) |
| MODEXP | 12.19 (w32-o64) | 12.99 (w32-o64) | 1.89 (w32-o64) | 0.49 (w32-o64) | 0.12 (w32-o64) |
| DIVIDE | 0.17 (w32-il64) | 0.19 (w32-il64) | 0.061 (w32-il64) | 0.016 (w32-il) | 0.0017 (w32-o64) |
| MODMUL_R2 | 1.88 (w32-il64) | 1.74 (w32-o64) | 0.74 (w32-il64) | 0.34 (w32-il64) | 0.10 (w32-il64) |

## Data

Every number on this page is computed from the rows with `profile_id` = `rtx3080-ti` in [`mpa-results.csv`](../mpa-results.csv), [`cgbn-results.csv`](../cgbn-results.csv) and [`comparisons.csv`](../comparisons.csv). Every timing sample and the raw record of each configuration are in the dataset, [10.5281/zenodo.23862619](https://doi.org/10.5281/zenodo.23862619).
