# NVIDIA TITAN Xp

[All devices](../README.md) · campaign `6d7cf752`, fixed input volume K = 2^22 · collector output of 26 October 2026

| Property | Value |
|:---|:---|
| Vendor, architecture | NVIDIA, Pascal |
| OpenCL device | `NVIDIA TITAN Xp`, OpenCL 3.0 CUDA 13.0.100, driver 580.173.02 |
| Device memory | 11.90 GiB |
| CUDA, for CGBN | compute capability 6.1; CGBN built with CUDA 12.9, driver API 13.0 |
| Run | 24 October 2026, 15:46–16:07 UTC |
| MPA-OpenCL | 485 of 485 configurations verified |
| CGBN | 60 of 60 configurations verified |
| Time | minimum of five timed launches, device-event time |

## Fastest verified MPA-OpenCL time per cell

Time in µs of the fastest verified variant, which is given in parentheses. Every launch processes 16,384 operands at 256 bits, 8,192 at 512, 4,096 at 1024 and 2,048 at 2048.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 5.12 (w32-il, w32-il64) | 5.12 (w32-il) | 6.14 (w32-il, w32-il64) | 10.3 (w32-il) | 13.2 (w32-il, w32-il64) |
| SUBTRACT | 5.12 (w32-il64) | 5.12 (w32-il, w32-il64) | 6.14 (w32-il, w32-il64) | 10.2 (w32-il64) | 13.2 (w32-il64) |
| ADDMOD | 6.14 (w32-il, w32-il64) | 6.14 (w32-il, w32-il64) | 6.14 (w32-il64) | 8.19 (w32-il64) | 9.22 (w32-il64) |
| SUBTRACTMOD | 6.98 (w32-il) | 6.14 (w32-il, w32-il64) | 8.03 (w32-il) | 8.19 (w32-il, w32-il64) | 11.3 (w32-il64) |
| MUL operand scan | 10.2 (w32-il, w32-il64) | 10.2 (w32-il) | 29.7 (w32-il) | 44.0 (w32-il64) | 179 (w32-il64) |
| MUL product scan | 31.7 (w32-il64) | 35.8 (w32-il64) | 85.0 (w32-il64) | 301 (w32) | 681 (w32) |
| MONTMUL | 15.4 (w32-il64) | 15.4 (w32-il64) | 35.8 (w32-il) | 59.4 (w32-il64) | 216 (w32-il64) |
| COMPARE | 6.14 (w32-il) | 6.14 (w32-il64) | 9.22 (w32-il) | 12.3 (w32-il64) | 16.4 (w32-il64) |
| REDUCE | 19.5 (w32-il64) | 20.4 (w32-il64) | 52.2 (w32-il) | 85.0 (w32-il64) | 284 (w32-il64) |
| MODMUL | 128 (w32-il64) | 130 (w32-il64) | 336 (w32-il64) | 876 (w32-il64) | 2,146 (w32-il64) |
| MODEXP | 3,219 (w32-il64) | 3,474 (w32-il64) | 21,523 (w32-opt) | 91,801 (w32-o64) | 744,143 (w32-o64) |
| EXPONENTIATION | 629 (w32-il64) | 580 (w32-il64) | 13,464 (w32-il64) | 83,180 (w32-o64) | 559,787 (w32-o64) |
| DIVIDE | 131 (w32-il) | 130 (w32-il) | 441 (w32-il64) | 1,120 (w32-il64) | 4,635 (w32-il64) |
| ISQRT | 824 (w32-il64) | 879 (w32-il64) | 2,042 (w32-il64) | 7,426 (w32-il64) | 30,377 (w32-il64) |
| MODMUL_R2 | 36.9 (w32-il64) | 36.8 (w32-il64) | 49.2 (w32-il) | 87.0 (w32-il64) | 402 (w32-il64) |

## All verified configurations

Minimum time in µs; the fastest variant of each cell is in bold. The reference `w32` kernel implements operations 1–7 only.

| Operation | Modulus | w8 | w16 | w32 | w32-opt | w32-o64 | w32-il | w32-il64 |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| ADD | secp256k1 | 35.8 | 19.5 | 11.3 | 11.3 | 11.3 | **5.12** | **5.12** |
| ADD | RSA-256 | 34.8 | 19.5 | 11.3 | 11.3 | 11.3 | **5.12** | 6.02 |
| ADD | brainpoolP512r1 | 46.1 | 24.6 | 13.3 | 13.3 | 13.3 | **6.14** | **6.14** |
| ADD | p1024 | 57.3 | 29.7 | 24.6 | 22.5 | 22.5 | **10.3** | 11.3 |
| ADD | p2048 | 111 | 56.3 | 30.6 | 30.6 | 30.7 | **13.2** | **13.2** |
| SUBTRACT | secp256k1 | 35.8 | 19.5 | 11.3 | 11.3 | 11.3 | 6.14 | **5.12** |
| SUBTRACT | RSA-256 | 34.8 | 20.5 | 11.3 | 12.2 | 11.3 | **5.12** | **5.12** |
| SUBTRACT | brainpoolP512r1 | 46.1 | 25.6 | 12.3 | 12.3 | 12.3 | **6.14** | **6.14** |
| SUBTRACT | p1024 | 77.8 | 42.0 | 22.5 | 22.5 | 22.5 | 11.3 | **10.2** |
| SUBTRACT | p2048 | 110 | 56.3 | 29.7 | 29.7 | 29.7 | 13.3 | **13.2** |
| ADDMOD | secp256k1 | 46.1 | 29.7 | 15.3 | 17.4 | 17.4 | **6.14** | **6.14** |
| ADDMOD | RSA-256 | 44.0 | 27.6 | 14.2 | 17.2 | 17.4 | **6.14** | **6.14** |
| ADDMOD | brainpoolP512r1 | 63.5 | 32.7 | 16.4 | 20.5 | 20.5 | 7.04 | **6.14** |
| ADDMOD | p1024 | 136 | 69.6 | 29.7 | 26.6 | 26.6 | 9.22 | **8.19** |
| ADDMOD | p2048 | 183 | 91.1 | 49.2 | 34.6 | 33.8 | 10.2 | **9.22** |
| SUBTRACTMOD | secp256k1 | 46.1 | 29.7 | 14.3 | 17.3 | 22.5 | **6.98** | 13.3 |
| SUBTRACTMOD | RSA-256 | 47.1 | 29.7 | 14.3 | 16.4 | 16.4 | **6.14** | **6.14** |
| SUBTRACTMOD | brainpoolP512r1 | 69.6 | 34.8 | 18.4 | 21.3 | 20.5 | **8.03** | 8.19 |
| SUBTRACTMOD | p1024 | 112 | 58.3 | 28.7 | 27.6 | 26.6 | **8.19** | **8.19** |
| SUBTRACTMOD | p2048 | 160 | 110 | 57.3 | 45.2 | 45.1 | 13.3 | **11.3** |
| MUL operand scan | secp256k1 | 1,437 | 452 | 109 | 21.5 | 29.7 | **10.2** | **10.2** |
| MUL operand scan | RSA-256 | 1,940 | 613 | 145 | 29.7 | 29.7 | **10.2** | 11.3 |
| MUL operand scan | brainpoolP512r1 | 5,496 | 1,412 | 384 | 54.3 | 61.4 | **29.7** | 31.7 |
| MUL operand scan | p1024 | 11,608 | 2,950 | 767 | 67.6 | 64.5 | 50.2 | **44.0** |
| MUL operand scan | p2048 | 37,873 | 8,854 | 2,043 | 227 | 198 | 197 | **179** |
| MUL product scan | secp256k1 | 1,312 | 319 | 86.0 | 76.8 | 83.0 | 31.8 | **31.7** |
| MUL product scan | RSA-256 | 1,302 | 322 | 82.9 | 74.8 | 82.0 | 37.9 | **35.8** |
| MUL product scan | brainpoolP512r1 | 2,797 | 709 | 183 | 153 | 153 | 88.1 | **85.0** |
| MUL product scan | p1024 | 4,507 | 1,140 | **301** | 334 | 330 | 330 | 321 |
| MUL product scan | p2048 | 10,401 | 2,661 | **681** | 926 | 904 | 1,187 | 1,113 |
| MONTMUL | secp256k1 | 172 | 54.3 | 23.6 | 24.6 | 22.5 | 16.4 | **15.4** |
| MONTMUL | RSA-256 | 173 | 54.3 | 22.5 | 25.6 | 23.6 | 17.4 | **15.4** |
| MONTMUL | brainpoolP512r1 | 524 | 123 | 37.9 | 49.2 | 72.7 | **35.8** | 60.4 |
| MONTMUL | p1024 | 1,673 | 305 | 73.7 | 97.3 | 77.8 | 73.7 | **59.4** |
| MONTMUL | p2048 | 21,294 | 1,230 | 249 | 256 | 239 | 245 | **216** |
| COMPARE | secp256k1 | 33.7 | 20.5 | – | 13.3 | 13.3 | **6.14** | 7.17 |
| COMPARE | RSA-256 | 32.8 | 21.5 | – | 13.3 | 13.3 | 7.17 | **6.14** |
| COMPARE | brainpoolP512r1 | 45.1 | 26.6 | – | 17.4 | 16.4 | **9.22** | 11.3 |
| COMPARE | p1024 | 73.7 | 38.9 | – | 21.5 | 20.5 | 13.3 | **12.3** |
| COMPARE | p2048 | 108 | 55.5 | – | 28.7 | 28.7 | 17.2 | **16.4** |
| REDUCE | secp256k1 | 253 | 132 | – | 24.6 | 25.6 | 21.5 | **19.5** |
| REDUCE | RSA-256 | 252 | 135 | – | 25.6 | 25.6 | 21.5 | **20.4** |
| REDUCE | brainpoolP512r1 | 552 | 312 | – | 56.3 | 86.0 | **52.2** | 75.8 |
| REDUCE | p1024 | 1,734 | 570 | – | 117 | 100 | 102 | **85.0** |
| REDUCE | p2048 | 88,621 | 2,729 | – | 349 | 285 | 335 | **284** |
| MODMUL | secp256k1 | 731 | 353 | – | 156 | 135 | 150 | **128** |
| MODMUL | RSA-256 | 731 | 354 | – | 156 | 136 | 151 | **130** |
| MODMUL | brainpoolP512r1 | 1,776 | 915 | – | 369 | 350 | 358 | **336** |
| MODMUL | p1024 | 6,350 | 2,130 | – | 918 | 882 | 915 | **876** |
| MODMUL | p2048 | 206,494 | 9,113 | – | 2,479 | 2,165 | 2,490 | **2,146** |
| MODEXP | secp256k1 | 26,778 | 5,660 | – | 4,718 | 3,238 | 4,736 | **3,219** |
| MODEXP | RSA-256 | 28,806 | 6,328 | – | 5,014 | 3,485 | 5,011 | **3,474** |
| MODEXP | brainpoolP512r1 | 291,860 | 30,159 | – | **21,523** | 31,664 | 24,424 | 35,067 |
| MODEXP | p1024 | 1,232,538 | 170,903 | – | 136,091 | **91,801** | 135,545 | 92,504 |
| MODEXP | p2048 | 22,902,241 | 3,417,470 | – | 867,119 | **744,143** | 877,039 | 820,223 |
| EXPONENTIATION | secp256k1 | 124,134 | 23,173 | – | 676 | 640 | 674 | **629** |
| EXPONENTIATION | RSA-256 | 124,016 | 23,013 | – | 621 | 591 | 616 | **580** |
| EXPONENTIATION | brainpoolP512r1 | 657,419 | 165,031 | – | 14,141 | 15,324 | 15,643 | **13,464** |
| EXPONENTIATION | p1024 | 2,839,067 | 676,670 | – | 96,073 | **83,180** | 95,885 | 83,748 |
| EXPONENTIATION | p2048 | 23,392,717 | 5,553,459 | – | 651,952 | **559,787** | 658,318 | 566,807 |
| DIVIDE | secp256k1 | 481 | 302 | – | 143 | 145 | **131** | 133 |
| DIVIDE | RSA-256 | 480 | 309 | – | 145 | 145 | **130** | 132 |
| DIVIDE | brainpoolP512r1 | 2,108 | 2,688 | – | 462 | 463 | 442 | **441** |
| DIVIDE | p1024 | 69,638 | 25,345 | – | 2,672 | 1,124 | 2,608 | **1,120** |
| DIVIDE | p2048 | 358,909 | 298,938 | – | 49,589 | 4,636 | 49,888 | **4,635** |
| ISQRT | secp256k1 | 7,042 | 3,533 | – | 1,010 | 835 | 909 | **824** |
| ISQRT | RSA-256 | 7,046 | 3,536 | – | 1,062 | 886 | 963 | **879** |
| ISQRT | brainpoolP512r1 | 30,368 | 12,857 | – | 2,287 | 2,299 | 2,599 | **2,042** |
| ISQRT | p1024 | 345,825 | 117,550 | – | 7,857 | 8,014 | 7,466 | **7,426** |
| ISQRT | p2048 | 3,940,728 | 2,275,030 | – | 178,785 | 30,490 | 179,433 | **30,377** |
| MODMUL_R2 | secp256k1 | 184 | 61.4 | – | 55.3 | 41.0 | 46.1 | **36.9** |
| MODMUL_R2 | RSA-256 | 185 | 62.5 | – | 54.3 | 41.0 | 47.1 | **36.8** |
| MODMUL_R2 | brainpoolP512r1 | 407 | 88.1 | – | 58.4 | 121 | **49.2** | 113 |
| MODMUL_R2 | p1024 | 1,294 | 158 | – | 125 | 100 | 112 | **87.0** |
| MODMUL_R2 | p2048 | 9,548 | 1,998 | – | 472 | 435 | 455 | **402** |

## Variants

| Variant | Fastest in |
|:---|---:|
| `w8` | 0 of 75 cells |
| `w16` | 0 of 75 cells |
| `w32` | 2 of 35 cells |
| `w32-opt` | 1 of 75 cells |
| `w32-o64` | 4 of 75 cells |
| `w32-il` | 23 of 75 cells |
| `w32-il64` | 55 of 75 cells |

An interleaved variant (`w32-il` or `w32-il64`) is the fastest in 68 of the 75 cells, and in 33 of the 35 cells of operations 1–7, where the reference `w32` also competes. 10 cell(s) have a tie, which counts for each tied variant.

## Effect of `mul_hi()` and other ratios

Time with `MPA_MULHI` divided by time without it: the median over the pairs `w32-opt`/`w32-o64` and `w32-il`/`w32-il64` at the five moduli. Above 1, the build without `mul_hi()` is faster.

| Operations | Ratio |
|:---|---:|
| MODEXP | 1.44 |
| MONTMUL | 1.09 |
| MODMUL | 1.14 |
| MODMUL_R2 | 1.25 |
| ADD, SUBTRACT, ADDMOD, SUBTRACTMOD, COMPARE (control) | 1.00 |

MODMUL takes a median 4.9 times as long as MODMUL_R2 over the 30 configurations where both ran. At 2048 bits, `w8` modular exponentiation takes 31 times as long as the fastest optimised 32-bit variant.

## Comparison with CGBN

CGBN time divided by the time of the fastest verified MPA-OpenCL variant, so above 1 the MPA-OpenCL time is shorter. Both ran on the same inputs with the same output contracts, and every CGBN result was checked against GMP. CGBN used 128 threads per block and 8, 8, 16 and 32 threads per instance at 256, 512, 1024 and 2048 bits; modular exponentiation is the generic `cgbn_modular_power`. MPA-OpenCL has the shorter time in 30 of the 60 comparisons. The ratios describe this workload and these fixed configurations only.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 1.81 (w32-il) | 2.74 (w32-il) | 1.98 (w32-il) | 2.03 (w32-il) | 2.00 (w32-il) |
| SUBTRACT | 1.75 (w32-il64) | 1.80 (w32-il) | 2.00 (w32-il) | 2.02 (w32-il64) | 1.91 (w32-il64) |
| ADDMOD | 1.56 (w32-il) | 1.51 (w32-il) | 1.93 (w32-il64) | 2.61 (w32-il64) | 2.69 (w32-il64) |
| SUBTRACTMOD | 1.26 (w32-il) | 1.46 (w32-il) | 1.85 (w32-il) | 2.63 (w32-il) | 2.96 (w32-il64) |
| MUL product scan | 0.44 (w32-il64) | 0.37 (w32-il64) | 0.23 (w32-il64) | 0.085 (w32) | 0.045 (w32) |
| MONTMUL | 1.07 (w32-il64) | 1.08 (w32-il64) | 0.59 (w32-il) | 0.53 (w32-il64) | 0.19 (w32-il64) |
| COMPARE | 1.90 (w32-il) | 1.88 (w32-il64) | 1.69 (w32-il) | 1.70 (w32-il64) | 1.56 (w32-il64) |
| REDUCE | 0.78 (w32-il64) | 0.69 (w32-il64) | 0.33 (w32-il) | 0.27 (w32-il64) | 0.093 (w32-il64) |
| MODMUL | 0.30 (w32-il64) | 0.29 (w32-il64) | 0.15 (w32-il64) | 0.098 (w32-il64) | 0.051 (w32-il64) |
| MODEXP | 2.00 (w32-il64) | 1.92 (w32-il64) | 1.04 (w32-opt) | 0.85 (w32-o64) | 0.44 (w32-o64) |
| DIVIDE | 0.13 (w32-il) | 0.14 (w32-il) | 0.047 (w32-il64) | 0.017 (w32-il64) | 0.006 (w32-il64) |
| MODMUL_R2 | 0.66 (w32-il64) | 0.66 (w32-il64) | 0.51 (w32-il) | 0.45 (w32-il64) | 0.17 (w32-il64) |

## Data

Every number on this page is computed from the rows with `profile_id` = `titan-xp` in [`mpa-results.csv`](../mpa-results.csv), [`cgbn-results.csv`](../cgbn-results.csv) and [`comparisons.csv`](../comparisons.csv). Every timing sample and the raw record of each configuration are in the dataset, [10.5281/zenodo.23862619](https://doi.org/10.5281/zenodo.23862619).
