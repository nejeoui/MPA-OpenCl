# NVIDIA GeForce GTX 1660 SUPER

[All devices](../README.md) · campaign `6d7cf752`, fixed input volume K = 2^22 · collector output of 26 October 2026

| Property | Value |
|:---|:---|
| Vendor, architecture | NVIDIA, Turing |
| OpenCL device | `NVIDIA GeForce GTX 1660 SUPER`, OpenCL 3.0 CUDA 13.0.100, driver 580.178.04 |
| Device memory | 5.61 GiB |
| CUDA, for CGBN | compute capability 7.5; CGBN built with CUDA 12.9, driver API 13.0 |
| Run | 24 October 2026, 15:14–15:36 UTC |
| MPA-OpenCL | 485 of 485 configurations verified |
| CGBN | 60 of 60 configurations verified |
| Time | minimum of five timed launches, device-event time |

## Fastest verified MPA-OpenCL time per cell

Time in µs of the fastest verified variant, which is given in parentheses. Every launch processes 16,384 operands at 256 bits, 8,192 at 512, 4,096 at 1024 and 2,048 at 2048.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 8.42 (w32-il64) | 8.03 (w32-il) | 10.2 (w32-il) | 13.7 (w32-il) | 24.3 (w32-il64) |
| SUBTRACT | 8.19 (w32-il) | 8.16 (w32-il) | 10.4 (w32-il, w32-il64) | 13.0 (w32-il64) | 23.3 (w32-il64) |
| ADDMOD | 12.3 (w32-il, w32-il64) | 11.3 (w32-il) | 12.3 (w32-il) | 13.3 (w32-il64) | 14.7 (w32-il64) |
| SUBTRACTMOD | 12.3 (w32-il) | 12.0 (w32-il64) | 12.0 (w32-il64) | 14.0 (w32-il64) | 14.3 (w32-il64) |
| MUL operand scan | 10.7 (w32-il64) | 10.7 (w32-il64) | 34.8 (w32-il) | 53.4 (w32-il) | 97.7 (w32-il64) |
| MUL product scan | 26.8 (w32-il64) | 26.6 (w32-il64) | 52.2 (w32-il64) | 137 (w32-il64) | 758 (w32-il64) |
| MONTMUL | 14.3 (w32) | 14.3 (w32) | 20.6 (w32-il64) | 41.0 (w32-il64) | 107 (w32) |
| COMPARE | 6.88 (w32-il64) | 6.18 (w32-il) | 8.19 (w32-il64) | 12.1 (w32-il64) | 18.4 (w32-il64) |
| REDUCE | 16.4 (w32-il64) | 16.8 (w32-il64) | 29.5 (w32-il64) | 65.6 (w32-il64) | 203 (w32-il64) |
| MODMUL | 134 (w32-o64) | 145 (w32-o64) | 327 (w32-il64) | 719 (w32-o64) | 2,372 (w32-o64) |
| MODEXP | 2,063 (w32-o64) | 1,651 (w32-o64) | 11,043 (w32-o64) | 45,603 (w32-o64) | 545,081 (w32-o64) |
| EXPONENTIATION | 366 (w32-o64) | 367 (w32-o64) | 13,913 (w32-il64) | 66,255 (w32-opt) | 490,059 (w32-il) |
| DIVIDE | 126 (w32-il64) | 119 (w32-opt) | 445 (w32-opt) | 1,766 (w32-il) | 21,802 (w32-il64) |
| ISQRT | 918 (w32-o64) | 918 (w32-o64) | 2,004 (w32-il64) | 6,776 (w32-il64) | 27,245 (w32-o64) |
| MODMUL_R2 | 23.2 (w32-il64) | 22.5 (w32-il64) | 40.3 (w32-il64) | 72.0 (w32-il64) | 247 (w32-il64) |

## All verified configurations

Minimum time in µs; the fastest variant of each cell is in bold. The reference `w32` kernel implements operations 1–7 only.

| Operation | Modulus | w8 | w16 | w32 | w32-opt | w32-o64 | w32-il | w32-il64 |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| ADD | secp256k1 | 53.6 | 30.6 | 18.4 | 18.5 | 18.8 | 8.80 | **8.42** |
| ADD | RSA-256 | 47.1 | 27.7 | 16.9 | 17.9 | 18.4 | **8.03** | 9.41 |
| ADD | brainpoolP512r1 | 90.6 | 47.1 | 24.4 | 24.2 | 23.8 | **10.2** | 11.8 |
| ADD | p1024 | 183 | 94.2 | 48.1 | 47.5 | 47.0 | **13.7** | 13.9 |
| ADD | p2048 | 290 | 139 | 65.1 | 65.5 | 65.1 | 24.6 | **24.3** |
| SUBTRACT | secp256k1 | 53.2 | 29.9 | 18.6 | 18.4 | 18.4 | **8.19** | 8.77 |
| SUBTRACT | RSA-256 | 53.5 | 30.5 | 18.7 | 18.4 | 18.1 | **8.16** | 8.70 |
| SUBTRACT | brainpoolP512r1 | 89.5 | 47.1 | 24.6 | 23.1 | 24.0 | **10.4** | **10.4** |
| SUBTRACT | p1024 | 182 | 95.5 | 47.3 | 46.0 | 46.0 | 13.1 | **13.0** |
| SUBTRACT | p2048 | 295 | 147 | 64.4 | 65.0 | 65.2 | 24.6 | **23.3** |
| ADDMOD | secp256k1 | 80.1 | 44.1 | 22.5 | 16.6 | 17.4 | **12.3** | **12.3** |
| ADDMOD | RSA-256 | 69.8 | 41.5 | 21.2 | 16.4 | 18.4 | **11.3** | 12.4 |
| ADDMOD | brainpoolP512r1 | 103 | 51.6 | 24.6 | 28.9 | 28.6 | **12.3** | 12.5 |
| ADDMOD | p1024 | 254 | 130 | 58.6 | 48.8 | 49.2 | 14.3 | **13.3** |
| ADDMOD | p2048 | 383 | 186 | 80.7 | 55.1 | 55.3 | 15.4 | **14.7** |
| SUBTRACTMOD | secp256k1 | 78.9 | 44.4 | 21.1 | 16.8 | 17.1 | **12.3** | 12.7 |
| SUBTRACTMOD | RSA-256 | 80.7 | 44.9 | 22.5 | 17.0 | 16.4 | 12.2 | **12.0** |
| SUBTRACTMOD | brainpoolP512r1 | 131 | 61.6 | 29.6 | 31.8 | 27.2 | 12.3 | **12.0** |
| SUBTRACTMOD | p1024 | 250 | 129 | 58.3 | 51.1 | 49.5 | 14.6 | **14.0** |
| SUBTRACTMOD | p2048 | 331 | 164 | 71.8 | 49.3 | 53.4 | 18.4 | **14.3** |
| MUL operand scan | secp256k1 | 2,075 | 750 | 238 | 36.6 | 34.8 | 11.4 | **10.7** |
| MUL operand scan | RSA-256 | 2,075 | 816 | 237 | 35.2 | 34.8 | 12.4 | **10.7** |
| MUL operand scan | brainpoolP512r1 | 8,210 | 2,575 | 698 | 71.9 | 70.2 | **34.8** | 35.2 |
| MUL operand scan | p1024 | 31,715 | 8,776 | 1,347 | 93.8 | 92.5 | **53.4** | 61.9 |
| MUL operand scan | p2048 | 57,756 | 15,033 | 3,280 | 166 | 136 | 152 | **97.7** |
| MUL product scan | secp256k1 | 587 | 171 | 53.5 | 76.3 | 51.2 | 27.3 | **26.8** |
| MUL product scan | RSA-256 | 586 | 171 | 53.2 | 75.8 | 50.9 | 27.3 | **26.6** |
| MUL product scan | brainpoolP512r1 | 2,884 | 761 | 158 | 164 | 165 | 55.8 | **52.2** |
| MUL product scan | p1024 | 11,117 | 2,824 | 719 | 723 | 723 | 148 | **137** |
| MUL product scan | p2048 | 22,029 | 4,706 | 1,182 | 1,231 | 1,231 | 781 | **758** |
| MONTMUL | secp256k1 | 162 | 42.8 | **14.3** | 18.1 | 17.1 | 17.7 | 16.7 |
| MONTMUL | RSA-256 | 163 | 42.9 | **14.3** | 18.0 | 18.5 | 17.1 | 16.4 |
| MONTMUL | brainpoolP512r1 | 394 | 114 | 30.4 | 43.4 | 30.7 | 34.9 | **20.6** |
| MONTMUL | p1024 | 1,115 | 218 | 64.4 | 95.6 | 76.6 | 59.6 | **41.0** |
| MONTMUL | p2048 | 24,808 | 690 | **107** | 184 | 143 | 164 | 131 |
| COMPARE | secp256k1 | 48.7 | 26.6 | – | 12.7 | 14.3 | 7.04 | **6.88** |
| COMPARE | RSA-256 | 52.1 | 29.1 | – | 12.4 | 12.8 | **6.18** | 6.53 |
| COMPARE | brainpoolP512r1 | 74.7 | 39.4 | – | 19.1 | 19.2 | 8.29 | **8.19** |
| COMPARE | p1024 | 97.9 | 53.0 | – | 28.8 | 29.0 | 12.6 | **12.1** |
| COMPARE | p2048 | 132 | 68.5 | – | 31.1 | 30.7 | 18.6 | **18.4** |
| REDUCE | secp256k1 | 276 | 172 | – | 30.1 | 19.2 | 21.4 | **16.4** |
| REDUCE | RSA-256 | 279 | 174 | – | 28.9 | 18.3 | 22.7 | **16.8** |
| REDUCE | brainpoolP512r1 | 558 | 434 | – | 55.0 | 39.1 | 49.2 | **29.5** |
| REDUCE | p1024 | 1,489 | 807 | – | 115 | 88.4 | 94.2 | **65.6** |
| REDUCE | p2048 | 107,057 | 2,639 | – | 249 | 203 | 244 | **203** |
| MODMUL | secp256k1 | 649 | 361 | – | 154 | **134** | 170 | 142 |
| MODMUL | RSA-256 | 758 | 421 | – | 178 | **145** | 178 | 147 |
| MODMUL | brainpoolP512r1 | 1,558 | 1,100 | – | 412 | 344 | 404 | **327** |
| MODMUL | p1024 | 5,953 | 2,172 | – | 936 | **719** | 890 | 730 |
| MODMUL | p2048 | 157,401 | 7,479 | – | 2,719 | **2,372** | 2,699 | 2,871 |
| MODEXP | secp256k1 | 26,846 | 6,215 | – | 4,114 | **2,063** | 4,149 | 2,080 |
| MODEXP | RSA-256 | 26,870 | 4,989 | – | 3,289 | **1,651** | 3,266 | 1,667 |
| MODEXP | brainpoolP512r1 | 251,909 | 29,076 | – | 21,256 | **11,043** | 22,140 | 11,047 |
| MODEXP | p1024 | 1,099,331 | 157,597 | – | 75,691 | **45,603** | 75,425 | 45,854 |
| MODEXP | p2048 | 35,228,788 | 6,741,889 | – | 572,719 | **545,081** | 605,080 | 555,606 |
| EXPONENTIATION | secp256k1 | 43,083 | 13,713 | – | 631 | **366** | 629 | 369 |
| EXPONENTIATION | RSA-256 | 42,666 | 13,651 | – | 632 | **367** | 629 | 369 |
| EXPONENTIATION | brainpoolP512r1 | 214,981 | 56,981 | – | 15,612 | 14,752 | 15,035 | **13,913** |
| EXPONENTIATION | p1024 | 999,543 | 222,712 | – | **66,255** | 81,089 | 66,508 | 83,408 |
| EXPONENTIATION | p2048 | 11,947,483 | 1,939,089 | – | 492,136 | 593,022 | **490,059** | 749,174 |
| DIVIDE | secp256k1 | 549 | 348 | – | 134 | 132 | 132 | **126** |
| DIVIDE | RSA-256 | 471 | 301 | – | **119** | 138 | 135 | 132 |
| DIVIDE | brainpoolP512r1 | 1,365 | 1,413 | – | **445** | 461 | 449 | 447 |
| DIVIDE | p1024 | 31,091 | 12,685 | – | 1,767 | 1,806 | **1,766** | 1,828 |
| DIVIDE | p2048 | 361,696 | 161,270 | – | 23,355 | 22,010 | 23,382 | **21,802** |
| ISQRT | secp256k1 | 6,542 | 5,195 | – | 1,176 | **918** | 1,212 | 1,034 |
| ISQRT | RSA-256 | 6,542 | 5,196 | – | 1,193 | **918** | 1,228 | 1,042 |
| ISQRT | brainpoolP512r1 | 21,785 | 17,559 | – | 2,407 | 2,193 | 2,277 | **2,004** |
| ISQRT | p1024 | 383,754 | 79,837 | – | 8,088 | 6,861 | 7,553 | **6,776** |
| ISQRT | p2048 | 4,513,964 | 2,029,460 | – | 31,021 | **27,245** | 31,029 | 27,327 |
| MODMUL_R2 | secp256k1 | 191 | 43.4 | – | 39.5 | 26.2 | 30.6 | **23.2** |
| MODMUL_R2 | RSA-256 | 193 | 43.6 | – | 38.8 | 25.7 | 29.5 | **22.5** |
| MODMUL_R2 | brainpoolP512r1 | 568 | 122 | – | 69.4 | 53.7 | 61.7 | **40.3** |
| MODMUL_R2 | p1024 | 1,538 | 245 | – | 146 | 110 | 104 | **72.0** |
| MODMUL_R2 | p2048 | 14,644 | 666 | – | 336 | 265 | 301 | **247** |

## Variants

| Variant | Fastest in |
|:---|---:|
| `w8` | 0 of 75 cells |
| `w16` | 0 of 75 cells |
| `w32` | 3 of 35 cells |
| `w32-opt` | 3 of 75 cells |
| `w32-o64` | 14 of 75 cells |
| `w32-il` | 15 of 75 cells |
| `w32-il64` | 42 of 75 cells |

An interleaved variant (`w32-il` or `w32-il64`) is the fastest in 55 of the 75 cells, and in 32 of the 35 cells of operations 1–7, where the reference `w32` also competes. 2 cell(s) have a tie, which counts for each tied variant.

## Effect of `mul_hi()` and other ratios

Time with `MPA_MULHI` divided by time without it: the median over the pairs `w32-opt`/`w32-o64` and `w32-il`/`w32-il64` at the five moduli. Above 1, the build without `mul_hi()` is faster.

| Operations | Ratio |
|:---|---:|
| MODEXP | 1.94 |
| MONTMUL | 1.25 |
| MODMUL | 1.21 |
| MODMUL_R2 | 1.32 |
| ADD, SUBTRACT, ADDMOD, SUBTRACTMOD, COMPARE (control) | 1.00 |

MODMUL takes a median 6.5 times as long as MODMUL_R2 over the 30 configurations where both ran. At 2048 bits, `w8` modular exponentiation takes 65 times as long as the fastest optimised 32-bit variant.

## Comparison with CGBN

CGBN time divided by the time of the fastest verified MPA-OpenCL variant, so above 1 the MPA-OpenCL time is shorter. Both ran on the same inputs with the same output contracts, and every CGBN result was checked against GMP. CGBN used 128 threads per block and 8, 8, 16 and 32 threads per instance at 256, 512, 1024 and 2048 bits; modular exponentiation is the generic `cgbn_modular_power`. MPA-OpenCL has the shorter time in 26 of the 60 comparisons. The ratios describe this workload and these fixed configurations only.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 1.68 (w32-il64) | 1.68 (w32-il) | 1.12 (w32-il) | 0.91 (w32-il) | 0.46 (w32-il64) |
| SUBTRACT | 1.71 (w32-il) | 1.72 (w32-il) | 1.19 (w32-il) | 0.94 (w32-il64) | 0.52 (w32-il64) |
| ADDMOD | 1.23 (w32-il) | 1.51 (w32-il) | 1.10 (w32-il) | 0.96 (w32-il64) | 0.84 (w32-il64) |
| SUBTRACTMOD | 1.20 (w32-il) | 1.29 (w32-il64) | 1.09 (w32-il64) | 0.92 (w32-il64) | 0.79 (w32-il64) |
| MUL product scan | 0.70 (w32-il64) | 0.67 (w32-il64) | 0.37 (w32-il64) | 0.19 (w32-il64) | 0.052 (w32-il64) |
| MONTMUL | 1.33 (w32) | 1.42 (w32) | 0.89 (w32-il64) | 0.68 (w32-il64) | 0.40 (w32) |
| COMPARE | 2.15 (w32-il64) | 2.37 (w32-il) | 1.66 (w32-il64) | 1.07 (w32-il64) | 0.63 (w32-il64) |
| REDUCE | 1.12 (w32-il64) | 1.07 (w32-il64) | 0.64 (w32-il64) | 0.28 (w32-il64) | 0.081 (w32-il64) |
| MODMUL | 0.36 (w32-o64) | 0.33 (w32-o64) | 0.21 (w32-il64) | 0.15 (w32-o64) | 0.076 (w32-o64) |
| MODEXP | 34.39 (w32-o64) | 41.54 (w32-o64) | 21.67 (w32-o64) | 7.09 (w32-o64) | 0.42 (w32-o64) |
| DIVIDE | 0.25 (w32-il64) | 0.27 (w32-opt) | 0.082 (w32-opt) | 0.018 (w32-il) | 0.0011 (w32-il64) |
| MODMUL_R2 | 1.09 (w32-il64) | 1.19 (w32-il64) | 0.71 (w32-il64) | 0.61 (w32-il64) | 0.31 (w32-il64) |

## Data

Every number on this page is computed from the rows with `profile_id` = `gtx1660-super` in [`mpa-results.csv`](../mpa-results.csv), [`cgbn-results.csv`](../cgbn-results.csv) and [`comparisons.csv`](../comparisons.csv). Every timing sample and the raw record of each configuration are in the dataset, [10.5281/zenodo.23862619](https://doi.org/10.5281/zenodo.23862619).
