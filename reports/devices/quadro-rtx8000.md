# NVIDIA Quadro RTX 8000

[All devices](../README.md) · campaign `6d7cf752`, fixed input volume K = 2^22 · collector output of 26 October 2026

| Property | Value |
|:---|:---|
| Vendor, architecture | NVIDIA, Turing |
| OpenCL device | `Quadro RTX 8000`, OpenCL 3.0 CUDA 13.0.100, driver 580.178.04 |
| Device memory | 44.29 GiB |
| CUDA, for CGBN | compute capability 7.5; CGBN built with CUDA 12.9, driver API 13.0 |
| Run | 25 October 2026, 01:36–01:57 UTC |
| MPA-OpenCL | 485 of 485 configurations verified |
| CGBN | 60 of 60 configurations verified |
| Time | minimum of five timed launches, device-event time |

## Fastest verified MPA-OpenCL time per cell

Time in µs of the fastest verified variant, which is given in parentheses. Every launch processes 16,384 operands at 256 bits, 8,192 at 512, 4,096 at 1024 and 2,048 at 2048.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 8.64 (w32-il) | 10.6 (w32-il) | 12.2 (w32-il64) | 13.3 (w32-il64) | 20.5 (w32-il64) |
| SUBTRACT | 10.5 (w32-il64) | 9.92 (w32-il64) | 11.2 (w32-il) | 12.8 (w32-il64) | 23.9 (w32-il64) |
| ADDMOD | 8.54 (w32-il64) | 8.48 (w32-il64) | 8.67 (w32-il) | 13.2 (w32-il) | 18.3 (w32-il64) |
| SUBTRACTMOD | 8.61 (w32-il) | 8.10 (w32-il64) | 8.10 (w32-il) | 13.4 (w32-il) | 14.9 (w32-il64) |
| MUL operand scan | 10.2 (w32-il64) | 8.26 (w32-il64) | 22.7 (w32-il64) | 49.6 (w32-il64) | 101 (w32-il64) |
| MUL product scan | 20.9 (w32-il64) | 18.9 (w32-il) | 42.3 (w32-il64) | 156 (w32-il64) | 839 (w32-il64) |
| MONTMUL | 11.5 (w32-il) | 12.2 (w32-il64) | 14.3 (w32-il64) | 43.0 (w32-il64) | 127 (w32) |
| COMPARE | 8.13 (w32-il) | 8.74 (w32-o64) | 10.1 (w32-il) | 16.0 (w32-il64) | 22.0 (w32-il64) |
| REDUCE | 13.8 (w32-il64) | 10.2 (w32-il64) | 21.9 (w32-il64) | 67.5 (w32-il64) | 240 (w32-o64) |
| MODMUL | 90.7 (w32-o64) | 89.2 (w32-il64) | 258 (w32-il64) | 884 (w32-il64) | 2,801 (w32-o64) |
| MODEXP | 971 (w32-il64) | 746 (w32-o64) | 8,129 (w32-o64) | 54,239 (w32-o64) | 634,116 (w32-o64) |
| EXPONENTIATION | 159 (w32-il64) | 160 (w32-il64) | 8,968 (w32-il64) | 69,737 (w32-il) | 574,351 (w32-il) |
| DIVIDE | 129 (w32-il64) | 138 (w32-il64) | 494 (w32-il64) | 2,124 (w32-o64) | 27,555 (w32-il64) |
| ISQRT | 739 (w32-o64) | 848 (w32-il64) | 2,011 (w32-o64) | 7,959 (w32-il64) | 31,952 (w32-o64) |
| MODMUL_R2 | 15.0 (w32-il64) | 12.9 (w32-il64) | 28.4 (w32-il64) | 87.8 (w32-il64) | 303 (w32-o64) |

## All verified configurations

Minimum time in µs; the fastest variant of each cell is in bold. The reference `w32` kernel implements operations 1–7 only.

| Operation | Modulus | w8 | w16 | w32 | w32-opt | w32-o64 | w32-il | w32-il64 |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| ADD | secp256k1 | 26.4 | 16.4 | 12.6 | 14.1 | 13.9 | **8.64** | 9.95 |
| ADD | RSA-256 | 29.4 | 18.4 | 13.7 | 12.7 | 14.7 | **10.6** | 10.8 |
| ADD | brainpoolP512r1 | 39.1 | 24.6 | 14.1 | 14.6 | 15.8 | 12.3 | **12.2** |
| ADD | p1024 | 170 | 88.6 | 43.1 | 45.2 | 44.7 | 14.2 | **13.3** |
| ADD | p2048 | 334 | 171 | 84.1 | 89.4 | 82.0 | 26.2 | **20.5** |
| SUBTRACT | secp256k1 | 30.3 | 17.9 | 12.6 | 14.1 | 14.5 | 11.0 | **10.5** |
| SUBTRACT | RSA-256 | 28.2 | 17.0 | 14.3 | 13.9 | 12.3 | 10.2 | **9.92** |
| SUBTRACT | brainpoolP512r1 | 33.2 | 22.8 | 14.1 | 13.1 | 13.1 | **11.2** | 12.1 |
| SUBTRACT | p1024 | 168 | 85.8 | 45.1 | 45.8 | 44.9 | 15.1 | **12.8** |
| SUBTRACT | p2048 | 340 | 170 | 79.9 | 83.5 | 82.9 | 24.6 | **23.9** |
| ADDMOD | secp256k1 | 37.0 | 22.8 | 16.2 | 14.2 | 12.7 | 10.3 | **8.54** |
| ADDMOD | RSA-256 | 38.6 | 22.5 | 14.3 | 12.6 | 14.3 | 9.70 | **8.48** |
| ADDMOD | brainpoolP512r1 | 53.8 | 29.6 | 16.4 | 18.0 | 18.0 | **8.67** | 16.1 |
| ADDMOD | p1024 | 213 | 110 | 54.0 | 37.2 | 36.6 | **13.2** | 14.3 |
| ADDMOD | p2048 | 392 | 195 | 90.1 | 67.6 | 65.1 | 20.5 | **18.3** |
| SUBTRACTMOD | secp256k1 | 33.4 | 22.1 | 13.5 | 11.9 | 15.3 | **8.61** | 10.2 |
| SUBTRACTMOD | RSA-256 | 38.9 | 23.3 | 15.9 | 12.3 | 12.5 | 10.3 | **8.10** |
| SUBTRACTMOD | brainpoolP512r1 | 57.8 | 30.7 | 18.8 | 18.2 | 18.5 | **8.10** | 9.25 |
| SUBTRACTMOD | p1024 | 219 | 116 | 55.1 | 38.6 | 36.8 | **13.4** | 14.4 |
| SUBTRACTMOD | p2048 | 449 | 224 | 103 | 64.7 | 61.5 | 16.4 | **14.9** |
| MUL operand scan | secp256k1 | 846 | 231 | 66.4 | 19.4 | 19.1 | 10.4 | **10.2** |
| MUL operand scan | RSA-256 | 850 | 231 | 65.5 | 19.2 | 19.4 | 9.95 | **8.26** |
| MUL operand scan | brainpoolP512r1 | 3,572 | 934 | 200 | 36.4 | 34.8 | 23.4 | **22.7** |
| MUL operand scan | p1024 | 18,610 | 4,687 | 1,037 | 72.4 | 67.5 | 59.4 | **49.6** |
| MUL operand scan | p2048 | 64,338 | 16,345 | 3,623 | 190 | 157 | 161 | **101** |
| MUL product scan | secp256k1 | 245 | 75.8 | 29.2 | 28.9 | 30.7 | 22.1 | **20.9** |
| MUL product scan | RSA-256 | 245 | 75.5 | 27.5 | 30.3 | 26.7 | **18.9** | 19.5 |
| MUL product scan | brainpoolP512r1 | 989 | 273 | 76.2 | 77.8 | 77.5 | 47.0 | **42.3** |
| MUL product scan | p1024 | 7,102 | 1,995 | 506 | 506 | 472 | 171 | **156** |
| MUL product scan | p2048 | 28,321 | 5,591 | 1,409 | 1,442 | 1,443 | 861 | **839** |
| MONTMUL | secp256k1 | 69.6 | 29.1 | 12.3 | 15.5 | 15.4 | **11.5** | 12.6 |
| MONTMUL | RSA-256 | 75.1 | 29.9 | 12.6 | 18.2 | 14.3 | 14.0 | **12.2** |
| MONTMUL | brainpoolP512r1 | 238 | 61.3 | 22.6 | 32.8 | 22.8 | 23.4 | **14.3** |
| MONTMUL | p1024 | 1,293 | 256 | 66.4 | 94.2 | 72.4 | 69.6 | **43.0** |
| MONTMUL | p2048 | 25,901 | 813 | **127** | 220 | 169 | 184 | 149 |
| COMPARE | secp256k1 | 26.6 | 15.1 | – | 9.06 | 10.2 | **8.13** | 8.19 |
| COMPARE | RSA-256 | 26.4 | 15.2 | – | 10.8 | **8.74** | 9.76 | 8.86 |
| COMPARE | brainpoolP512r1 | 29.6 | 20.5 | – | 14.3 | 12.3 | **10.1** | 11.0 |
| COMPARE | p1024 | 77.2 | 45.7 | – | 23.5 | 22.8 | 16.4 | **16.0** |
| COMPARE | p2048 | 138 | 73.0 | – | 33.1 | 34.4 | 24.7 | **22.0** |
| REDUCE | secp256k1 | 123 | 83.9 | – | 20.5 | 15.0 | 16.4 | **13.8** |
| REDUCE | RSA-256 | 131 | 88.9 | – | 18.4 | 13.2 | 16.7 | **10.2** |
| REDUCE | brainpoolP512r1 | 321 | 256 | – | 38.8 | 26.8 | 34.4 | **21.9** |
| REDUCE | p1024 | 1,745 | 949 | – | 121 | 86.1 | 104 | **67.5** |
| REDUCE | p2048 | 47,209 | 3,085 | – | 289 | **240** | 273 | 280 |
| MODMUL | secp256k1 | 317 | 187 | – | 110 | **90.7** | 104 | 91.0 |
| MODMUL | RSA-256 | 274 | 162 | – | 92.9 | 90.4 | 104 | **89.2** |
| MODMUL | brainpoolP512r1 | 856 | 629 | – | 291 | 274 | 322 | **258** |
| MODMUL | p1024 | 7,019 | 2,454 | – | 1,051 | 901 | 1,116 | **884** |
| MODMUL | p2048 | 71,280 | 8,960 | – | 3,230 | **2,801** | 3,204 | 3,469 |
| MODEXP | secp256k1 | 14,025 | 2,888 | – | 1,816 | 972 | 1,894 | **971** |
| MODEXP | RSA-256 | 10,862 | 2,237 | – | 1,374 | **746** | 1,630 | 932 |
| MODEXP | brainpoolP512r1 | 150,973 | 18,598 | – | 15,256 | **8,129** | 15,335 | 8,189 |
| MODEXP | p1024 | 1,222,288 | 188,045 | – | 87,566 | **54,239** | 87,968 | 54,571 |
| MODEXP | p2048 | 26,538,826 | 6,521,897 | – | 674,136 | **634,116** | 730,861 | 643,354 |
| EXPONENTIATION | secp256k1 | 15,965 | 4,629 | – | 268 | 163 | 269 | **159** |
| EXPONENTIATION | RSA-256 | 20,889 | 4,628 | – | 271 | 163 | 272 | **160** |
| EXPONENTIATION | brainpoolP512r1 | 109,333 | 34,814 | – | 9,795 | 9,156 | 9,689 | **8,968** |
| EXPONENTIATION | p1024 | 958,553 | 218,286 | – | 70,053 | 87,121 | **69,737** | 99,684 |
| EXPONENTIATION | p2048 | 14,219,045 | 2,366,618 | – | 584,795 | 724,589 | **574,351** | 884,033 |
| DIVIDE | secp256k1 | 498 | 361 | – | 141 | 131 | 138 | **129** |
| DIVIDE | RSA-256 | 486 | 368 | – | 144 | 144 | 139 | **138** |
| DIVIDE | brainpoolP512r1 | 1,777 | 1,925 | – | 532 | 518 | 498 | **494** |
| DIVIDE | p1024 | 14,045 | 16,300 | – | 2,248 | **2,124** | 2,252 | 2,165 |
| DIVIDE | p2048 | 296,149 | 151,423 | – | 29,612 | 27,746 | 29,583 | **27,555** |
| ISQRT | secp256k1 | 3,013 | 2,550 | – | 803 | **739** | 795 | 764 |
| ISQRT | RSA-256 | 3,312 | 2,798 | – | 911 | 859 | 867 | **848** |
| ISQRT | brainpoolP512r1 | 14,821 | 13,762 | – | 2,181 | **2,011** | 2,159 | 2,019 |
| ISQRT | p1024 | 229,831 | 92,057 | – | 9,501 | 8,047 | 8,864 | **7,959** |
| ISQRT | p2048 | 3,587,305 | 1,514,652 | – | 36,603 | **31,952** | 36,640 | 31,998 |
| MODMUL_R2 | secp256k1 | 82.8 | 31.3 | – | 24.6 | 15.3 | 20.5 | **15.0** |
| MODMUL_R2 | RSA-256 | 74.4 | 28.7 | – | 22.3 | 16.1 | 20.9 | **12.9** |
| MODMUL_R2 | brainpoolP512r1 | 315 | 61.5 | – | 47.7 | 34.8 | 42.8 | **28.4** |
| MODMUL_R2 | p1024 | 1,898 | 270 | – | 158 | 114 | 129 | **87.8** |
| MODMUL_R2 | p2048 | 11,359 | 772 | – | 393 | **303** | 414 | 344 |

## Variants

| Variant | Fastest in |
|:---|---:|
| `w8` | 0 of 75 cells |
| `w16` | 0 of 75 cells |
| `w32` | 1 of 35 cells |
| `w32-opt` | 0 of 75 cells |
| `w32-o64` | 13 of 75 cells |
| `w32-il` | 14 of 75 cells |
| `w32-il64` | 47 of 75 cells |

An interleaved variant (`w32-il` or `w32-il64`) is the fastest in 61 of the 75 cells, and in 34 of the 35 cells of operations 1–7, where the reference `w32` also competes.

## Effect of `mul_hi()` and other ratios

Time with `MPA_MULHI` divided by time without it: the median over the pairs `w32-opt`/`w32-o64` and `w32-il`/`w32-il64` at the five moduli. Above 1, the build without `mul_hi()` is faster.

| Operations | Ratio |
|:---|---:|
| MODEXP | 1.80 |
| MONTMUL | 1.28 |
| MODMUL | 1.16 |
| MODMUL_R2 | 1.38 |
| ADD, SUBTRACT, ADDMOD, SUBTRACTMOD, COMPARE (control) | 1.01 |

MODMUL takes a median 6.5 times as long as MODMUL_R2 over the 30 configurations where both ran. At 2048 bits, `w8` modular exponentiation takes 42 times as long as the fastest optimised 32-bit variant.

## Comparison with CGBN

CGBN time divided by the time of the fastest verified MPA-OpenCL variant, so above 1 the MPA-OpenCL time is shorter. Both ran on the same inputs with the same output contracts, and every CGBN result was checked against GMP. CGBN used 128 threads per block and 8, 8, 16 and 32 threads per instance at 256, 512, 1024 and 2048 bits; modular exponentiation is the generic `cgbn_modular_power`. MPA-OpenCL has the shorter time in 26 of the 60 comparisons. The ratios describe this workload and these fixed configurations only.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 1.59 (w32-il) | 1.27 (w32-il) | 0.87 (w32-il64) | 0.81 (w32-il64) | 0.64 (w32-il64) |
| SUBTRACT | 1.31 (w32-il64) | 1.50 (w32-il64) | 0.92 (w32-il) | 1.12 (w32-il64) | 0.54 (w32-il64) |
| ADDMOD | 1.72 (w32-il64) | 1.71 (w32-il64) | 1.21 (w32-il) | 1.12 (w32-il) | 0.58 (w32-il64) |
| SUBTRACTMOD | 1.33 (w32-il) | 1.69 (w32-il64) | 1.39 (w32-il) | 0.92 (w32-il) | 0.72 (w32-il64) |
| MUL product scan | 0.78 (w32-il64) | 0.91 (w32-il) | 0.34 (w32-il64) | 0.14 (w32-il64) | 0.033 (w32-il64) |
| MONTMUL | 1.21 (w32-il) | 1.49 (w32-il64) | 1.23 (w32-il64) | 0.50 (w32-il64) | 0.21 (w32) |
| COMPARE | 1.73 (w32-il) | 1.45 (w32-o64) | 1.10 (w32-il) | 0.74 (w32-il64) | 0.72 (w32-il64) |
| REDUCE | 1.22 (w32-il64) | 1.57 (w32-il64) | 0.62 (w32-il64) | 0.22 (w32-il64) | 0.087 (w32-o64) |
| MODMUL | 0.29 (w32-o64) | 0.31 (w32-il64) | 0.16 (w32-il64) | 0.063 (w32-il64) | 0.034 (w32-o64) |
| MODEXP | 28.51 (w32-il64) | 36.38 (w32-o64) | 16.12 (w32-o64) | 2.96 (w32-o64) | 0.15 (w32-o64) |
| DIVIDE | 0.16 (w32-il64) | 0.17 (w32-il64) | 0.057 (w32-il64) | 0.012 (w32-o64) | 0.00099 (w32-il64) |
| MODMUL_R2 | 1.31 (w32-il64) | 1.37 (w32-il64) | 0.79 (w32-il64) | 0.36 (w32-il64) | 0.14 (w32-o64) |

## Data

Every number on this page is computed from the rows with `profile_id` = `quadro-rtx8000` in [`mpa-results.csv`](../mpa-results.csv), [`cgbn-results.csv`](../cgbn-results.csv) and [`comparisons.csv`](../comparisons.csv). Every timing sample and the raw record of each configuration are in the dataset, [10.5281/zenodo.23862619](https://doi.org/10.5281/zenodo.23862619).
