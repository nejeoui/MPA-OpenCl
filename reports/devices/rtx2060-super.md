# NVIDIA GeForce RTX 2060 SUPER

[All devices](../README.md) · campaign `6d7cf752`, fixed input volume K = 2^22 · collector output of 26 October 2026

| Property | Value |
|:---|:---|
| Vendor, architecture | NVIDIA, Turing |
| OpenCL device | `NVIDIA GeForce RTX 2060 SUPER`, OpenCL 3.0 CUDA 13.0.97, driver 580.126.09 |
| Device memory | 7.60 GiB |
| CUDA, for CGBN | compute capability 7.5; CGBN built with CUDA 12.9, driver API 13.0 |
| Run | 25 October 2026, 01:23–01:59 UTC |
| MPA-OpenCL | 485 of 485 configurations verified |
| CGBN | 60 of 60 configurations verified |
| Time | minimum of five timed launches, device-event time |

## Fastest verified MPA-OpenCL time per cell

Time in µs of the fastest verified variant, which is given in parentheses. Every launch processes 16,384 operands at 256 bits, 8,192 at 512, 4,096 at 1024 and 2,048 at 2048.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 6.66 (w32-il64) | 6.30 (w32-il) | 8.19 (w32-il64) | 11.2 (w32-il) | 16.9 (w32-il64) |
| SUBTRACT | 6.56 (w32-il) | 6.59 (w32-il) | 8.19 (w32-il, w32-il64) | 11.2 (w32-il) | 17.2 (w32-il64) |
| ADDMOD | 8.19 (w32-il64) | 8.19 (w32-il, w32-il64) | 8.19 (w32-il) | 10.2 (w32-il) | 12.4 (w32-il64) |
| SUBTRACTMOD | 8.19 (w32-il64) | 8.06 (w32-il) | 8.26 (w32-il64) | 9.09 (w32-il) | 12.8 (w32-il64) |
| MUL operand scan | 8.35 (w32-il64) | 7.20 (w32-il64) | 22.8 (w32-il64) | 39.5 (w32-il64) | 113 (w32-il64) |
| MUL product scan | 16.9 (w32-il64) | 16.7 (w32-il64) | 36.7 (w32-il64) | 133 (w32-il64) | 785 (w32-il64) |
| MONTMUL | 10.2 (w32-il64) | 10.5 (w32-il64) | 15.0 (w32-il64) | 37.3 (w32-il64) | 139 (w32) |
| COMPARE | 6.66 (w32-il) | 6.94 (w32-il) | 8.42 (w32-il) | 11.3 (w32-il) | 18.8 (w32-il64) |
| REDUCE | 12.1 (w32-il64) | 12.1 (w32-il64) | 22.3 (w32-il64) | 60.3 (w32-il64) | 256 (w32-il64) |
| MODMUL | 107 (w32-il64) | 109 (w32-il64) | 220 (w32-il64) | 727 (w32-o64) | 3,066 (w32-il64) |
| MODEXP | 1,505 (w32-o64) | 1,495 (w32-o64) | 6,970 (w32-o64) | 46,787 (w32-o64) | 544,597 (w32-o64) |
| EXPONENTIATION | 327 (w32-il64) | 328 (w32-il64) | 11,188 (w32-o64) | 60,238 (w32-il) | 499,154 (w32-il) |
| DIVIDE | 117 (w32-il64) | 123 (w32-il64) | 421 (w32-il64) | 2,372 (w32-o64) | 23,556 (w32-il64) |
| ISQRT | 709 (w32-o64) | 778 (w32-o64) | 2,230 (w32-il64) | 8,829 (w32-il64) | 27,681 (w32-il64) |
| MODMUL_R2 | 14.8 (w32-il64) | 15.2 (w32-il64) | 27.4 (w32-il64) | 69.9 (w32-il64) | 307 (w32-il64) |

## All verified configurations

Minimum time in µs; the fastest variant of each cell is in bold. The reference `w32` kernel implements operations 1–7 only.

| Operation | Modulus | w8 | w16 | w32 | w32-opt | w32-o64 | w32-il | w32-il64 |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| ADD | secp256k1 | 39.2 | 21.3 | 13.0 | 14.3 | 12.8 | 6.72 | **6.66** |
| ADD | RSA-256 | 38.9 | 22.6 | 14.2 | 13.7 | 13.2 | **6.30** | 6.78 |
| ADD | brainpoolP512r1 | 51.0 | 27.9 | 15.1 | 15.3 | 16.1 | 8.38 | **8.19** |
| ADD | p1024 | 138 | 71.9 | 36.9 | 36.0 | 36.9 | **11.2** | 11.7 |
| ADD | p2048 | 277 | 141 | 69.6 | 69.7 | 69.6 | 18.4 | **16.9** |
| SUBTRACT | secp256k1 | 39.4 | 22.5 | 13.8 | 13.7 | 14.2 | **6.56** | 7.90 |
| SUBTRACT | RSA-256 | 39.1 | 22.3 | 13.8 | 13.1 | 14.0 | **6.59** | 7.07 |
| SUBTRACT | brainpoolP512r1 | 50.9 | 27.3 | 15.0 | 14.6 | 15.0 | **8.19** | **8.19** |
| SUBTRACT | p1024 | 137 | 69.9 | 36.8 | 36.0 | 36.4 | **11.2** | 11.4 |
| SUBTRACT | p2048 | 277 | 145 | 68.0 | 69.6 | 71.7 | 18.3 | **17.2** |
| ADDMOD | secp256k1 | 59.3 | 32.6 | 16.4 | 13.1 | 12.3 | 8.51 | **8.19** |
| ADDMOD | RSA-256 | 53.6 | 29.2 | 15.9 | 14.3 | 13.9 | **8.19** | **8.19** |
| ADDMOD | brainpoolP512r1 | 70.2 | 34.8 | 18.4 | 22.5 | 21.4 | **8.19** | 8.29 |
| ADDMOD | p1024 | 188 | 96.9 | 41.6 | 32.1 | 32.4 | **10.2** | 10.9 |
| ADDMOD | p2048 | 371 | 184 | 84.0 | 55.3 | 55.4 | 13.1 | **12.4** |
| SUBTRACTMOD | secp256k1 | 59.3 | 32.8 | 16.4 | 16.2 | 13.0 | 8.32 | **8.19** |
| SUBTRACTMOD | RSA-256 | 59.4 | 32.8 | 17.2 | 15.1 | 13.9 | **8.06** | 8.26 |
| SUBTRACTMOD | brainpoolP512r1 | 79.9 | 38.8 | 21.1 | 22.2 | 21.4 | 8.77 | **8.26** |
| SUBTRACTMOD | p1024 | 179 | 94.1 | 42.8 | 31.5 | 31.4 | **9.09** | 10.0 |
| SUBTRACTMOD | p2048 | 379 | 186 | 87.4 | 56.8 | 57.1 | 14.3 | **12.8** |
| MUL operand scan | secp256k1 | 1,437 | 385 | 109 | 24.6 | 24.4 | 8.48 | **8.35** |
| MUL operand scan | RSA-256 | 1,439 | 387 | 110 | 24.6 | 25.3 | 9.22 | **7.20** |
| MUL operand scan | brainpoolP512r1 | 5,257 | 1,358 | 322 | 50.8 | 49.9 | 24.3 | **22.8** |
| MUL operand scan | p1024 | 15,207 | 4,657 | 1,048 | 74.7 | 65.5 | 49.1 | **39.5** |
| MUL operand scan | p2048 | 55,591 | 14,648 | 3,985 | 208 | 173 | 177 | **113** |
| MUL product scan | secp256k1 | 410 | 121 | 34.8 | 36.2 | 35.1 | 18.0 | **16.9** |
| MUL product scan | RSA-256 | 410 | 121 | 35.6 | 36.8 | 35.8 | 18.0 | **16.7** |
| MUL product scan | brainpoolP512r1 | 1,517 | 402 | 109 | 109 | 109 | 39.0 | **36.7** |
| MUL product scan | p1024 | 6,059 | 1,583 | 401 | 402 | 402 | 145 | **133** |
| MUL product scan | p2048 | 18,672 | 6,179 | 1,556 | 1,603 | 1,605 | 836 | **785** |
| MONTMUL | secp256k1 | 117 | 35.3 | 12.3 | 14.3 | 14.1 | 12.4 | **10.2** |
| MONTMUL | RSA-256 | 116 | 35.6 | 12.3 | 14.3 | 12.4 | 14.2 | **10.5** |
| MONTMUL | brainpoolP512r1 | 215 | 64.3 | 24.8 | 33.0 | 24.6 | 22.6 | **15.0** |
| MONTMUL | p1024 | 1,118 | 203 | 52.1 | 77.7 | 58.0 | 57.4 | **37.3** |
| MONTMUL | p2048 | 18,450 | 899 | **139** | 240 | 182 | 205 | 141 |
| COMPARE | secp256k1 | 36.8 | 20.5 | – | 12.2 | 10.5 | **6.66** | 7.04 |
| COMPARE | RSA-256 | 35.9 | 20.5 | – | 10.7 | 10.5 | **6.94** | 6.98 |
| COMPARE | brainpoolP512r1 | 42.9 | 24.0 | – | 14.0 | 14.1 | **8.42** | 8.54 |
| COMPARE | p1024 | 69.6 | 37.7 | – | 18.9 | 19.4 | **11.3** | 12.1 |
| COMPARE | p2048 | 137 | 71.7 | – | 32.6 | 31.4 | 20.3 | **18.8** |
| REDUCE | secp256k1 | 200 | 125 | – | 16.4 | 12.3 | 16.0 | **12.1** |
| REDUCE | RSA-256 | 199 | 127 | – | 16.4 | 13.0 | 16.1 | **12.1** |
| REDUCE | brainpoolP512r1 | 301 | 234 | – | 38.7 | 28.6 | 34.8 | **22.3** |
| REDUCE | p1024 | 1,496 | 810 | – | 105 | 72.4 | 90.7 | **60.3** |
| REDUCE | p2048 | 84,437 | 3,429 | – | 320 | 262 | 311 | **256** |
| MODMUL | secp256k1 | 533 | 302 | – | 132 | 110 | 130 | **107** |
| MODMUL | RSA-256 | 532 | 301 | – | 131 | 110 | 130 | **109** |
| MODMUL | brainpoolP512r1 | 830 | 588 | – | 270 | 227 | 267 | **220** |
| MODMUL | p1024 | 6,279 | 2,214 | – | 955 | **727** | 913 | 747 |
| MODMUL | p2048 | 72,685 | 9,930 | – | 3,547 | 3,135 | 3,522 | **3,066** |
| MODEXP | secp256k1 | 23,364 | 4,430 | – | 2,937 | **1,505** | 2,916 | 1,515 |
| MODEXP | RSA-256 | 19,879 | 4,467 | – | 2,941 | **1,495** | 2,913 | 1,508 |
| MODEXP | brainpoolP512r1 | 132,971 | 15,991 | – | 13,017 | **6,970** | 13,183 | 7,010 |
| MODEXP | p1024 | 1,099,038 | 162,617 | – | 75,918 | **46,787** | 75,938 | 46,810 |
| MODEXP | p2048 | 23,018,719 | 5,624,611 | – | 575,054 | **544,597** | 623,835 | 552,777 |
| EXPONENTIATION | secp256k1 | 28,407 | 10,823 | – | 565 | 329 | 561 | **327** |
| EXPONENTIATION | RSA-256 | 28,250 | 10,832 | – | 565 | 328 | 561 | **328** |
| EXPONENTIATION | brainpoolP512r1 | 115,200 | 32,323 | – | 12,129 | **11,188** | 12,242 | 11,438 |
| EXPONENTIATION | p1024 | 833,364 | 189,317 | – | 60,371 | 75,096 | **60,238** | 87,565 |
| EXPONENTIATION | p2048 | 12,218,153 | 2,013,284 | – | 505,107 | 613,610 | **499,154** | 753,027 |
| DIVIDE | secp256k1 | 410 | 358 | – | 129 | 123 | 124 | **117** |
| DIVIDE | RSA-256 | 414 | 367 | – | 135 | 128 | 129 | **123** |
| DIVIDE | brainpoolP512r1 | 1,536 | 1,588 | – | 450 | 431 | 424 | **421** |
| DIVIDE | p1024 | 16,127 | 17,698 | – | 2,505 | **2,372** | 2,500 | 2,412 |
| DIVIDE | p2048 | 293,532 | 130,341 | – | 25,240 | 23,595 | 25,180 | **23,556** |
| ISQRT | secp256k1 | 4,560 | 3,740 | – | 868 | **709** | 883 | 776 |
| ISQRT | RSA-256 | 4,561 | 3,841 | – | 899 | **778** | 912 | 828 |
| ISQRT | brainpoolP512r1 | 14,080 | 12,663 | – | 2,445 | 2,259 | 2,384 | **2,230** |
| ISQRT | p1024 | 302,696 | 81,396 | – | 10,532 | 8,994 | 9,877 | **8,829** |
| ISQRT | p2048 | 3,644,635 | 1,440,104 | – | 31,947 | 27,703 | 31,686 | **27,681** |
| MODMUL_R2 | secp256k1 | 136 | 35.8 | – | 26.1 | 16.4 | 19.2 | **14.8** |
| MODMUL_R2 | RSA-256 | 137 | 35.6 | – | 25.4 | 18.0 | 20.2 | **15.2** |
| MODMUL_R2 | brainpoolP512r1 | 301 | 68.3 | – | 47.1 | 37.8 | 38.7 | **27.4** |
| MODMUL_R2 | p1024 | 1,527 | 220 | – | 129 | 92.4 | 109 | **69.9** |
| MODMUL_R2 | p2048 | 12,571 | 850 | – | 429 | 338 | 383 | **307** |

## Variants

| Variant | Fastest in |
|:---|---:|
| `w8` | 0 of 75 cells |
| `w16` | 0 of 75 cells |
| `w32` | 1 of 35 cells |
| `w32-opt` | 0 of 75 cells |
| `w32-o64` | 10 of 75 cells |
| `w32-il` | 17 of 75 cells |
| `w32-il64` | 49 of 75 cells |

An interleaved variant (`w32-il` or `w32-il64`) is the fastest in 64 of the 75 cells, and in 34 of the 35 cells of operations 1–7, where the reference `w32` also competes. 2 cell(s) have a tie, which counts for each tied variant.

## Effect of `mul_hi()` and other ratios

Time with `MPA_MULHI` divided by time without it: the median over the pairs `w32-opt`/`w32-o64` and `w32-il`/`w32-il64` at the five moduli. Above 1, the build without `mul_hi()` is faster.

| Operations | Ratio |
|:---|---:|
| MODEXP | 1.87 |
| MONTMUL | 1.34 |
| MODMUL | 1.20 |
| MODMUL_R2 | 1.36 |
| ADD, SUBTRACT, ADDMOD, SUBTRACTMOD, COMPARE (control) | 1.00 |

MODMUL takes a median 7.2 times as long as MODMUL_R2 over the 30 configurations where both ran. At 2048 bits, `w8` modular exponentiation takes 42 times as long as the fastest optimised 32-bit variant.

## Comparison with CGBN

CGBN time divided by the time of the fastest verified MPA-OpenCL variant, so above 1 the MPA-OpenCL time is shorter. Both ran on the same inputs with the same output contracts, and every CGBN result was checked against GMP. CGBN used 128 threads per block and 8, 8, 16 and 32 threads per instance at 256, 512, 1024 and 2048 bits; modular exponentiation is the generic `cgbn_modular_power`. MPA-OpenCL has the shorter time in 26 of the 60 comparisons. The ratios describe this workload and these fixed configurations only.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 1.61 (w32-il64) | 1.68 (w32-il) | 1.09 (w32-il64) | 0.88 (w32-il) | 0.57 (w32-il64) |
| SUBTRACT | 1.64 (w32-il) | 1.55 (w32-il) | 1.14 (w32-il) | 0.86 (w32-il) | 0.51 (w32-il64) |
| ADDMOD | 1.45 (w32-il64) | 1.46 (w32-il) | 1.26 (w32-il) | 0.99 (w32-il) | 0.74 (w32-il64) |
| SUBTRACTMOD | 1.39 (w32-il64) | 1.45 (w32-il) | 1.25 (w32-il64) | 1.43 (w32-il) | 0.69 (w32-il64) |
| MUL product scan | 0.87 (w32-il64) | 0.85 (w32-il64) | 0.42 (w32-il64) | 0.15 (w32-il64) | 0.039 (w32-il64) |
| MONTMUL | 1.42 (w32-il64) | 1.44 (w32-il64) | 0.98 (w32-il64) | 0.58 (w32-il64) | 0.26 (w32) |
| COMPARE | 1.73 (w32-il) | 1.80 (w32-il) | 1.19 (w32-il) | 0.87 (w32-il) | 0.50 (w32-il64) |
| REDUCE | 1.19 (w32-il64) | 1.17 (w32-il64) | 0.65 (w32-il64) | 0.25 (w32-il64) | 0.053 (w32-il64) |
| MODMUL | 0.34 (w32-il64) | 0.34 (w32-il64) | 0.24 (w32-il64) | 0.11 (w32-o64) | 0.042 (w32-il64) |
| MODEXP | 31.64 (w32-o64) | 30.78 (w32-o64) | 29.03 (w32-o64) | 5.32 (w32-o64) | 0.27 (w32-o64) |
| DIVIDE | 0.21 (w32-il64) | 0.19 (w32-il64) | 0.068 (w32-il64) | 0.011 (w32-o64) | 0.0012 (w32-il64) |
| MODMUL_R2 | 1.35 (w32-il64) | 1.47 (w32-il64) | 0.80 (w32-il64) | 0.51 (w32-il64) | 0.20 (w32-il64) |

## Data

Every number on this page is computed from the rows with `profile_id` = `rtx2060-super` in [`mpa-results.csv`](../mpa-results.csv), [`cgbn-results.csv`](../cgbn-results.csv) and [`comparisons.csv`](../comparisons.csv). Every timing sample and the raw record of each configuration are in the dataset, [10.5281/zenodo.23862619](https://doi.org/10.5281/zenodo.23862619).
