# NVIDIA GeForce RTX 4070 Ti

[All devices](../README.md) · campaign `6d7cf752`, fixed input volume K = 2^22 · collector output of 26 October 2026

| Property | Value |
|:---|:---|
| Vendor, architecture | NVIDIA, Ada |
| OpenCL device | `NVIDIA GeForce RTX 4070 Ti`, OpenCL 3.0 CUDA 13.2.82, driver 595.71.05 |
| Device memory | 11.60 GiB |
| CUDA, for CGBN | compute capability 8.9; CGBN built with CUDA 12.9, driver API 13.2 |
| Run | 24 October 2026, 20:47–21:10 UTC |
| MPA-OpenCL | 485 of 485 configurations verified |
| CGBN | 60 of 60 configurations verified |
| Time | minimum of five timed launches, device-event time |

## Fastest verified MPA-OpenCL time per cell

Time in µs of the fastest verified variant, which is given in parentheses. Every launch processes 16,384 operands at 256 bits, 8,192 at 512, 4,096 at 1024 and 2,048 at 2048.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 9.22 (w32-il) | 10.2 (w32-il, w32-il64) | 10.2 (w32-il) | 12.3 (w32-il, w32-il64) | 16.4 (w32-il, w32-il64) |
| SUBTRACT | 9.22 (w32-il) | 10.2 (w32-il, w32-il64) | 10.2 (w32-il) | 12.3 (w32-il, w32-il64) | 16.4 (w32-il64) |
| ADDMOD | 10.2 (w32-il, w32-il64) | 10.2 (w32-opt, w32-il, w32-il64) | 10.2 (w32-il64) | 11.3 (w32-il, w32-il64) | 12.3 (w32-il) |
| SUBTRACTMOD | 10.2 (w32-il64) | 10.2 (w32-il64) | 10.2 (w32-il64) | 11.3 (w32-il, w32-il64) | 12.3 (w32-il64) |
| MUL operand scan | 11.3 (w32-il, w32-il64) | 10.2 (w32-il64) | 20.5 (w32-il) | 32.8 (w32-il, w32-il64) | 66.6 (w32-il64) |
| MUL product scan | 15.4 (w32-il64) | 15.4 (w32-il64) | 27.6 (w32-il64) | 69.6 (w32-il64) | 280 (w32-il64) |
| MONTMUL | 11.3 (w32-o64, w32-il64) | 11.3 (w32, w32-o64, w32-il64) | 14.3 (w32-il64) | 25.6 (w32-il64) | 88.1 (w32) |
| COMPARE | 10.2 (w32-opt, w32-o64, w32-il, w32-il64) | 10.2 (w32-opt, w32-o64, w32-il, w32-il64) | 11.3 (w32-il, w32-il64) | 12.3 (w32-il, w32-il64) | 16.4 (w32-il64) |
| REDUCE | 12.3 (w32-o64, w32-il64) | 12.3 (w32-o64, w32-il64) | 16.4 (w32-il64) | 36.9 (w32-il64) | 136 (w32-il64) |
| MODMUL | 65.5 (w32-o64) | 65.5 (w32-o64) | 127 (w32-il64) | 415 (w32-o64) | 1,576 (w32-o64) |
| MODEXP | 807 (w32-o64) | 806 (w32-o64) | 3,073 (w32-o64) | 31,064 (w32-o64) | 361,906 (w32-o64) |
| EXPONENTIATION | 175 (w32-o64) | 175 (w32-o64) | 5,366 (w32-opt) | 37,599 (w32-il64) | 322,620 (w32-o64) |
| DIVIDE | 73.7 (w32-il64) | 76.8 (w32-il64) | 245 (w32-il64) | 1,165 (w32-il) | 8,684 (w32-o64) |
| ISQRT | 404 (w32-il64) | 444 (w32-il64) | 1,280 (w32-il64) | 4,908 (w32-o64) | 19,749 (w32-il64) |
| MODMUL_R2 | 14.3 (w32-o64, w32-il64) | 14.3 (w32-o64, w32-il64) | 18.4 (w32-il64) | 43.0 (w32-il64) | 172 (w32-il64) |

## All verified configurations

Minimum time in µs; the fastest variant of each cell is in bold. The reference `w32` kernel implements operations 1–7 only.

| Operation | Modulus | w8 | w16 | w32 | w32-opt | w32-o64 | w32-il | w32-il64 |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| ADD | secp256k1 | 28.7 | 17.4 | 13.3 | 13.3 | 13.3 | **9.22** | 10.2 |
| ADD | RSA-256 | 27.6 | 17.4 | 12.3 | 13.3 | 12.3 | **10.2** | **10.2** |
| ADD | brainpoolP512r1 | 28.7 | 19.5 | 15.4 | 14.3 | 14.3 | **10.2** | 11.3 |
| ADD | p1024 | 62.5 | 35.8 | 20.5 | 20.5 | 20.5 | **12.3** | **12.3** |
| ADD | p2048 | 117 | 63.5 | 32.8 | 31.7 | 33.8 | **16.4** | **16.4** |
| SUBTRACT | secp256k1 | 27.6 | 16.4 | 13.3 | 13.3 | 12.3 | **9.22** | 10.2 |
| SUBTRACT | RSA-256 | 26.6 | 17.4 | 13.3 | 13.3 | 12.3 | **10.2** | **10.2** |
| SUBTRACT | brainpoolP512r1 | 28.7 | 19.5 | 14.3 | 13.3 | 14.3 | **10.2** | 11.3 |
| SUBTRACT | p1024 | 62.5 | 36.9 | 19.5 | 20.5 | 20.5 | **12.3** | **12.3** |
| SUBTRACT | p2048 | 118 | 63.5 | 32.8 | 33.8 | 32.8 | 17.4 | **16.4** |
| ADDMOD | secp256k1 | 38.9 | 21.5 | 13.3 | 11.3 | 11.3 | **10.2** | **10.2** |
| ADDMOD | RSA-256 | 35.8 | 20.5 | 13.3 | **10.2** | 11.3 | **10.2** | **10.2** |
| ADDMOD | brainpoolP512r1 | 35.8 | 23.6 | 15.4 | 16.4 | 17.4 | 11.3 | **10.2** |
| ADDMOD | p1024 | 88.1 | 49.2 | 24.6 | 22.5 | 22.5 | **11.3** | **11.3** |
| ADDMOD | p2048 | 156 | 82.9 | 42.0 | 35.8 | 35.8 | **12.3** | 13.3 |
| SUBTRACTMOD | secp256k1 | 37.9 | 21.5 | 14.3 | 11.3 | 11.3 | 11.3 | **10.2** |
| SUBTRACTMOD | RSA-256 | 38.9 | 21.5 | 13.3 | 11.3 | 11.3 | 11.3 | **10.2** |
| SUBTRACTMOD | brainpoolP512r1 | 43.0 | 26.6 | 16.4 | 18.4 | 17.4 | 11.3 | **10.2** |
| SUBTRACTMOD | p1024 | 86.0 | 47.1 | 25.6 | 22.5 | 21.5 | **11.3** | **11.3** |
| SUBTRACTMOD | p2048 | 161 | 85.0 | 43.0 | 34.8 | 37.9 | 13.3 | **12.3** |
| MUL operand scan | secp256k1 | 751 | 216 | 62.5 | 17.4 | 18.4 | **11.3** | **11.3** |
| MUL operand scan | RSA-256 | 759 | 216 | 63.5 | 17.4 | 18.4 | 11.3 | **10.2** |
| MUL operand scan | brainpoolP512r1 | 1,929 | 520 | 139 | 34.8 | 37.9 | **20.5** | 21.5 |
| MUL operand scan | p1024 | 8,459 | 2,161 | 510 | 46.1 | 43.0 | **32.8** | **32.8** |
| MUL operand scan | p2048 | 31,641 | 8,051 | 1,840 | 117 | 97.3 | 94.2 | **66.6** |
| MUL product scan | secp256k1 | 134 | 47.1 | 20.5 | 20.5 | 20.5 | 16.4 | **15.4** |
| MUL product scan | RSA-256 | 128 | 46.1 | 20.5 | 20.5 | 20.5 | 16.4 | **15.4** |
| MUL product scan | brainpoolP512r1 | 443 | 127 | 42.0 | 42.0 | 42.0 | 28.7 | **27.6** |
| MUL product scan | p1024 | 3,290 | 843 | 221 | 220 | 221 | 77.8 | **69.6** |
| MUL product scan | p2048 | 13,021 | 3,157 | 791 | 803 | 848 | 304 | **280** |
| MONTMUL | secp256k1 | 67.6 | 25.6 | 12.3 | 13.3 | **11.3** | 13.3 | **11.3** |
| MONTMUL | RSA-256 | 67.6 | 25.6 | **11.3** | 12.3 | **11.3** | 13.3 | **11.3** |
| MONTMUL | brainpoolP512r1 | 119 | 42.0 | 18.4 | 22.5 | 19.5 | 17.4 | **14.3** |
| MONTMUL | p1024 | 552 | 108 | 33.8 | 46.1 | 36.9 | 34.8 | **25.6** |
| MONTMUL | p2048 | 14,502 | 497 | **88.1** | 130 | 118 | 118 | 91.1 |
| COMPARE | secp256k1 | 26.6 | 16.4 | – | **10.2** | **10.2** | **10.2** | **10.2** |
| COMPARE | RSA-256 | 25.6 | 16.4 | – | **10.2** | **10.2** | **10.2** | **10.2** |
| COMPARE | brainpoolP512r1 | 32.8 | 20.5 | – | 14.3 | 14.3 | **11.3** | **11.3** |
| COMPARE | p1024 | 39.9 | 24.6 | – | 16.4 | 16.4 | **12.3** | **12.3** |
| COMPARE | p2048 | 71.7 | 39.9 | – | 23.6 | 24.6 | 17.4 | **16.4** |
| REDUCE | secp256k1 | 113 | 75.8 | – | 13.3 | **12.3** | 15.4 | **12.3** |
| REDUCE | RSA-256 | 114 | 76.8 | – | 14.3 | **12.3** | 14.3 | **12.3** |
| REDUCE | brainpoolP512r1 | 170 | 134 | – | 25.6 | 18.4 | 22.5 | **16.4** |
| REDUCE | p1024 | 829 | 451 | – | 60.4 | 44.0 | 52.2 | **36.9** |
| REDUCE | p2048 | 31,873 | 1,955 | – | 172 | 146 | 175 | **136** |
| MODMUL | secp256k1 | 290 | 173 | – | 76.8 | **65.5** | 75.8 | 67.6 |
| MODMUL | RSA-256 | 292 | 172 | – | 76.8 | **65.5** | 75.8 | 66.6 |
| MODMUL | brainpoolP512r1 | 462 | 326 | – | 158 | 129 | 159 | **127** |
| MODMUL | p1024 | 3,398 | 1,226 | – | 540 | **415** | 526 | 420 |
| MODMUL | p2048 | 39,782 | 5,240 | – | 1,846 | **1,576** | 1,962 | 1,778 |
| MODEXP | secp256k1 | 13,014 | 2,463 | – | 1,523 | **807** | 1,521 | 820 |
| MODEXP | RSA-256 | 13,010 | 2,455 | – | 1,522 | **806** | 1,519 | 818 |
| MODEXP | brainpoolP512r1 | 82,279 | 8,599 | – | 6,803 | **3,073** | 6,744 | 3,079 |
| MODEXP | p1024 | 704,382 | 109,844 | – | 49,743 | **31,064** | 49,960 | 31,207 |
| MODEXP | p2048 | 16,425,603 | 2,220,711 | – | 375,027 | **361,906** | 400,202 | 366,653 |
| EXPONENTIATION | secp256k1 | 22,764 | 5,575 | – | 302 | **175** | 297 | 190 |
| EXPONENTIATION | RSA-256 | 21,576 | 5,578 | – | 301 | **175** | 315 | 188 |
| EXPONENTIATION | brainpoolP512r1 | 81,573 | 25,503 | – | **5,366** | 6,922 | 5,503 | 6,238 |
| EXPONENTIATION | p1024 | 528,029 | 124,557 | – | 39,869 | 38,795 | 39,166 | **37,599** |
| EXPONENTIATION | p2048 | 7,177,739 | 1,109,033 | – | 330,569 | **322,620** | 327,516 | 340,752 |
| DIVIDE | secp256k1 | 248 | 212 | – | 76.8 | 74.8 | 76.8 | **73.7** |
| DIVIDE | RSA-256 | 250 | 214 | – | 79.9 | 77.8 | 78.8 | **76.8** |
| DIVIDE | brainpoolP512r1 | 834 | 834 | – | 261 | 256 | 249 | **245** |
| DIVIDE | p1024 | 7,796 | 6,199 | – | 1,174 | 1,286 | **1,165** | 1,275 |
| DIVIDE | p2048 | 122,534 | 98,330 | – | 10,892 | **8,684** | 10,850 | 9,215 |
| ISQRT | secp256k1 | 2,672 | 2,103 | – | 488 | 410 | 486 | **404** |
| ISQRT | RSA-256 | 2,668 | 2,143 | – | 505 | 447 | 517 | **444** |
| ISQRT | brainpoolP512r1 | 6,775 | 6,969 | – | 1,388 | 1,298 | 1,543 | **1,280** |
| ISQRT | p1024 | 88,638 | 46,564 | – | 5,888 | **4,908** | 5,449 | 5,157 |
| ISQRT | p2048 | 1,194,482 | 826,319 | – | 57,748 | 19,788 | 63,830 | **19,749** |
| MODMUL_R2 | secp256k1 | 73.7 | 23.6 | – | 16.4 | **14.3** | 16.4 | **14.3** |
| MODMUL_R2 | RSA-256 | 73.7 | 23.6 | – | 16.4 | **14.3** | 16.4 | **14.3** |
| MODMUL_R2 | brainpoolP512r1 | 171 | 41.0 | – | 27.6 | 23.6 | 27.6 | **18.4** |
| MODMUL_R2 | p1024 | 886 | 121 | – | 71.7 | 53.2 | 62.5 | **43.0** |
| MODMUL_R2 | p2048 | 7,173 | 536 | – | 232 | 198 | 218 | **172** |

## Variants

| Variant | Fastest in |
|:---|---:|
| `w8` | 0 of 75 cells |
| `w16` | 0 of 75 cells |
| `w32` | 2 of 35 cells |
| `w32-opt` | 4 of 75 cells |
| `w32-o64` | 22 of 75 cells |
| `w32-il` | 22 of 75 cells |
| `w32-il64` | 52 of 75 cells |

An interleaved variant (`w32-il` or `w32-il64`) is the fastest in 50 of the 75 cells, and in 31 of the 35 cells of operations 1–7, where the reference `w32` also competes. 21 cell(s) have a tie, which counts for each tied variant.

## Effect of `mul_hi()` and other ratios

Time with `MPA_MULHI` divided by time without it: the median over the pairs `w32-opt`/`w32-o64` and `w32-il`/`w32-il64` at the five moduli. Above 1, the build without `mul_hi()` is faster.

| Operations | Ratio |
|:---|---:|
| MODEXP | 1.86 |
| MONTMUL | 1.18 |
| MODMUL | 1.17 |
| MODMUL_R2 | 1.18 |
| ADD, SUBTRACT, ADDMOD, SUBTRACTMOD, COMPARE (control) | 1.00 |

MODMUL takes a median 5.7 times as long as MODMUL_R2 over the 30 configurations where both ran. At 2048 bits, `w8` modular exponentiation takes 45 times as long as the fastest optimised 32-bit variant.

## Comparison with CGBN

CGBN time divided by the time of the fastest verified MPA-OpenCL variant, so above 1 the MPA-OpenCL time is shorter. Both ran on the same inputs with the same output contracts, and every CGBN result was checked against GMP. CGBN used 128 threads per block and 8, 8, 16 and 32 threads per instance at 256, 512, 1024 and 2048 bits; modular exponentiation is the generic `cgbn_modular_power`. MPA-OpenCL has the shorter time in 35 of the 60 comparisons. The ratios describe this workload and these fixed configurations only.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 1.79 (w32-il) | 1.79 (w32-il) | 1.47 (w32-il) | 1.26 (w32-il) | 0.95 (w32-il) |
| SUBTRACT | 1.64 (w32-il) | 1.51 (w32-il) | 1.52 (w32-il) | 1.12 (w32-il) | 0.89 (w32-il64) |
| ADDMOD | 1.53 (w32-il) | 1.50 (w32-opt) | 1.54 (w32-il64) | 1.53 (w32-il) | 1.23 (w32-il) |
| SUBTRACTMOD | 1.54 (w32-il64) | 1.50 (w32-il64) | 1.36 (w32-il64) | 1.42 (w32-il) | 1.27 (w32-il64) |
| MUL product scan | 1.00 (w32-il64) | 1.30 (w32-il64) | 0.52 (w32-il64) | 0.26 (w32-il64) | 0.07 (w32-il64) |
| MONTMUL | 1.52 (w32-o64) | 1.50 (w32) | 1.14 (w32-il64) | 0.69 (w32-il64) | 0.24 (w32) |
| COMPARE | 1.59 (w32-opt) | 1.51 (w32-opt) | 1.36 (w32-il) | 1.23 (w32-il) | 0.93 (w32-il64) |
| REDUCE | 1.44 (w32-o64) | 1.69 (w32-o64) | 1.11 (w32-il64) | 0.47 (w32-il64) | 0.10 (w32-il64) |
| MODMUL | 0.48 (w32-o64) | 0.47 (w32-o64) | 0.47 (w32-il64) | 0.18 (w32-o64) | 0.036 (w32-o64) |
| MODEXP | 7.44 (w32-o64) | 7.29 (w32-o64) | 3.41 (w32-o64) | 0.66 (w32-o64) | 0.15 (w32-o64) |
| DIVIDE | 0.27 (w32-il64) | 0.27 (w32-il64) | 0.11 (w32-il64) | 0.025 (w32-il) | 0.0028 (w32-o64) |
| MODMUL_R2 | 1.35 (w32-o64) | 1.41 (w32-o64) | 0.98 (w32-il64) | 0.52 (w32-il64) | 0.17 (w32-il64) |

## Data

Every number on this page is computed from the rows with `profile_id` = `rtx4070-ti` in [`mpa-results.csv`](../mpa-results.csv), [`cgbn-results.csv`](../cgbn-results.csv) and [`comparisons.csv`](../comparisons.csv). Every timing sample and the raw record of each configuration are in the dataset, [10.5281/zenodo.23862619](https://doi.org/10.5281/zenodo.23862619).
