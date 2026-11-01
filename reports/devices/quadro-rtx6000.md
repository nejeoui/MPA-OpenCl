# NVIDIA Quadro RTX 6000

[All devices](../README.md) · campaign `6d7cf752`, fixed input volume K = 2^22 · collector output of 26 October 2026

| Property | Value |
|:---|:---|
| Vendor, architecture | NVIDIA, Turing |
| OpenCL device | `Quadro RTX 6000`, OpenCL 3.0 CUDA 13.4.89, driver 615.71.09 |
| Device memory | 23.47 GiB |
| CUDA, for CGBN | compute capability 7.5; CGBN built with CUDA 12.9, driver API 13.4 |
| Run | 25 October 2026, 02:18–02:46 UTC |
| MPA-OpenCL | 485 of 485 configurations verified |
| CGBN | 60 of 60 configurations verified |
| Time | minimum of five timed launches, device-event time |

## Fastest verified MPA-OpenCL time per cell

Time in µs of the fastest verified variant, which is given in parentheses. Every launch processes 16,384 operands at 256 bits, 8,192 at 512, 4,096 at 1024 and 2,048 at 2048.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 15.6 (w32-il64) | 15.3 (w32-il) | 16.9 (w32-il) | 18.1 (w32-il64) | 26.5 (w32-il64) |
| SUBTRACT | 14.3 (w32-il64) | 14.3 (w32-il64) | 17.1 (w32-il64) | 20.2 (w32-il) | 27.1 (w32-il64) |
| ADDMOD | 16.1 (w32-il) | 16.4 (w32-il, w32-il64) | 14.8 (w32-il) | 18.4 (w32-il64) | 22.5 (w32-il64) |
| SUBTRACTMOD | 14.7 (w32-il) | 14.3 (w32-il) | 15.2 (w32-il64) | 16.9 (w32-il64) | 22.8 (w32-il64) |
| MUL operand scan | 18.9 (w32-il) | 19.0 (w32-il64) | 26.6 (w32-il64) | 49.2 (w32-il64) | 130 (w32-il64) |
| MUL product scan | 26.5 (w32-il64) | 26.5 (w32-il64) | 47.8 (w32-il64) | 146 (w32-il64) | 815 (w32-il64) |
| MONTMUL | 17.2 (w32-il64) | 16.9 (w32-il64) | 22.6 (w32-il64) | 46.6 (w32-il64) | 117 (w32) |
| COMPARE | 14.3 (w32-il64) | 14.4 (w32-il) | 16.5 (w32-il) | 19.1 (w32-il64) | 28.7 (w32-il) |
| REDUCE | 17.5 (w32-il64) | 18.1 (w32-il64) | 27.6 (w32-il64) | 69.6 (w32-il64) | 225 (w32-o64) |
| MODMUL | 106 (w32-il64) | 107 (w32-il64) | 293 (w32-il64) | 848 (w32-o64) | 2,446 (w32-o64) |
| MODEXP | 852 (w32-o64) | 878 (w32-o64) | 7,105 (w32-il64) | 46,559 (w32-o64) | 543,844 (w32-o64) |
| EXPONENTIATION | 193 (w32-o64) | 146 (w32-o64) | 7,758 (w32-o64) | 59,852 (w32-il) | 490,568 (w32-il) |
| DIVIDE | 117 (w32-il64) | 124 (w32-il64) | 371 (w32-il64) | 1,375 (w32-il64) | 5,022 (w32-o64) |
| ISQRT | 664 (w32-il64) | 740 (w32-il64) | 2,423 (w32-il64) | 7,692 (w32-o64) | 31,883 (w32-o64) |
| MODMUL_R2 | 19.2 (w32-il64) | 19.1 (w32-il64) | 30.9 (w32-il64) | 78.7 (w32-il64) | 328 (w32-il64) |

## All verified configurations

Minimum time in µs; the fastest variant of each cell is in bold. The reference `w32` kernel implements operations 1–7 only.

| Operation | Modulus | w8 | w16 | w32 | w32-opt | w32-o64 | w32-il | w32-il64 |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| ADD | secp256k1 | 32.7 | 22.5 | 17.2 | 17.7 | 18.4 | 16.4 | **15.6** |
| ADD | RSA-256 | 32.6 | 23.5 | 18.5 | 16.4 | 18.3 | **15.3** | 15.8 |
| ADD | brainpoolP512r1 | 42.9 | 30.7 | 20.0 | 19.5 | 21.0 | **16.9** | 17.3 |
| ADD | p1024 | 149 | 84.0 | 46.9 | 47.1 | 44.6 | 20.5 | **18.1** |
| ADD | p2048 | 300 | 154 | 76.4 | 80.5 | 82.1 | 28.7 | **26.5** |
| SUBTRACT | secp256k1 | 31.2 | 21.2 | 18.4 | 18.5 | 18.2 | 15.3 | **14.3** |
| SUBTRACT | RSA-256 | 31.7 | 21.1 | 20.2 | 19.4 | 18.7 | 15.3 | **14.3** |
| SUBTRACT | brainpoolP512r1 | 43.0 | 28.7 | 19.1 | 18.7 | 20.5 | 17.3 | **17.1** |
| SUBTRACT | p1024 | 153 | 86.0 | 47.3 | 47.1 | 45.1 | **20.2** | 20.5 |
| SUBTRACT | p2048 | 297 | 156 | 79.9 | 80.6 | 80.9 | 28.7 | **27.1** |
| ADDMOD | secp256k1 | 41.0 | 27.3 | 20.0 | 18.6 | 18.4 | **16.1** | 16.4 |
| ADDMOD | RSA-256 | 38.8 | 26.6 | 18.6 | 20.5 | 20.3 | **16.4** | **16.4** |
| ADDMOD | brainpoolP512r1 | 56.3 | 32.8 | 20.7 | 22.7 | 23.4 | **14.8** | 15.9 |
| ADDMOD | p1024 | 205 | 106 | 52.6 | 40.8 | 40.8 | 19.6 | **18.4** |
| ADDMOD | p2048 | 393 | 197 | 95.1 | 67.6 | 68.0 | 24.6 | **22.5** |
| SUBTRACTMOD | secp256k1 | 40.3 | 26.6 | 19.1 | 19.2 | 20.3 | **14.7** | 15.8 |
| SUBTRACTMOD | RSA-256 | 40.8 | 27.1 | 19.5 | 19.1 | 19.4 | **14.3** | 14.6 |
| SUBTRACTMOD | brainpoolP512r1 | 57.7 | 34.8 | 22.8 | 22.6 | 22.2 | 16.4 | **15.2** |
| SUBTRACTMOD | p1024 | 196 | 108 | 53.3 | 40.8 | 40.8 | 18.4 | **16.9** |
| SUBTRACTMOD | p2048 | 399 | 201 | 99.6 | 67.6 | 67.6 | 25.3 | **22.8** |
| MUL operand scan | secp256k1 | 739 | 215 | 69.9 | 28.4 | 27.6 | **18.9** | 19.3 |
| MUL operand scan | RSA-256 | 745 | 219 | 69.6 | 26.7 | 27.6 | 20.4 | **19.0** |
| MUL operand scan | brainpoolP512r1 | 3,415 | 903 | 201 | 43.7 | 40.7 | 29.3 | **26.6** |
| MUL operand scan | p1024 | 18,309 | 3,621 | 827 | 67.0 | 77.8 | 59.4 | **49.2** |
| MUL operand scan | p2048 | 55,223 | 14,084 | 3,078 | 174 | 145 | 199 | **130** |
| MUL product scan | secp256k1 | 223 | 78.1 | 32.8 | 33.8 | 33.1 | 27.3 | **26.5** |
| MUL product scan | RSA-256 | 223 | 77.8 | 32.9 | 32.8 | 33.3 | 27.2 | **26.5** |
| MUL product scan | brainpoolP512r1 | 823 | 234 | 73.2 | 73.9 | 74.2 | 51.7 | **47.8** |
| MUL product scan | p1024 | 6,107 | 1,606 | 426 | 426 | 427 | 158 | **146** |
| MUL product scan | p2048 | 24,566 | 4,804 | 1,214 | 1,249 | 1,634 | 875 | **815** |
| MONTMUL | secp256k1 | 73.1 | 32.7 | 19.0 | 22.7 | 19.4 | 19.1 | **17.2** |
| MONTMUL | RSA-256 | 70.2 | 32.8 | 19.8 | 22.5 | 18.4 | 20.2 | **16.9** |
| MONTMUL | brainpoolP512r1 | 195 | 62.4 | 27.0 | 35.4 | 26.5 | 32.4 | **22.6** |
| MONTMUL | p1024 | 1,048 | 203 | 62.9 | 90.1 | 66.5 | 69.8 | **46.6** |
| MONTMUL | p2048 | 23,104 | 655 | **117** | 203 | 150 | 236 | 155 |
| COMPARE | secp256k1 | 30.7 | 22.5 | – | 15.2 | 16.4 | 15.7 | **14.3** |
| COMPARE | RSA-256 | 29.9 | 22.1 | – | 16.0 | 16.9 | **14.4** | 16.3 |
| COMPARE | brainpoolP512r1 | 34.8 | 24.6 | – | 20.5 | 20.4 | **16.5** | 18.2 |
| COMPARE | p1024 | 81.0 | 48.9 | – | 28.6 | 26.6 | 20.5 | **19.1** |
| COMPARE | p2048 | 146 | 82.2 | – | 43.0 | 41.4 | **28.7** | 28.8 |
| REDUCE | secp256k1 | 120 | 103 | – | 24.6 | 18.4 | 20.7 | **17.5** |
| REDUCE | RSA-256 | 120 | 105 | – | 25.5 | 18.5 | 20.5 | **18.1** |
| REDUCE | brainpoolP512r1 | 311 | 291 | – | 42.4 | 32.6 | 38.4 | **27.6** |
| REDUCE | p1024 | 983 | 959 | – | 117 | 81.6 | 103 | **69.6** |
| REDUCE | p2048 | 56,036 | 2,669 | – | 266 | **225** | 260 | 274 |
| MODMUL | secp256k1 | 303 | 218 | – | 121 | 109 | 123 | **106** |
| MODMUL | RSA-256 | 308 | 223 | – | 125 | 109 | 125 | **107** |
| MODMUL | brainpoolP512r1 | 848 | 701 | – | 326 | 293 | 328 | **293** |
| MODMUL | p1024 | 5,563 | 2,462 | – | 1,094 | **848** | 1,092 | 864 |
| MODMUL | p2048 | 63,239 | 8,970 | – | 2,839 | **2,446** | 3,669 | 3,210 |
| MODEXP | secp256k1 | 12,057 | 2,562 | – | 1,569 | **852** | 1,602 | 854 |
| MODEXP | RSA-256 | 9,265 | 1,972 | – | 1,624 | **878** | 1,591 | 882 |
| MODEXP | brainpoolP512r1 | 99,108 | 16,130 | – | 13,502 | 7,107 | 13,535 | **7,105** |
| MODEXP | p1024 | 896,203 | 82,089 | – | 76,769 | **46,559** | 78,408 | 46,781 |
| MODEXP | p2048 | 22,839,747 | 1,171,644 | – | 610,283 | **543,844** | 643,368 | 548,970 |
| EXPONENTIATION | secp256k1 | 14,423 | 4,019 | – | 240 | **193** | 324 | 195 |
| EXPONENTIATION | RSA-256 | 18,989 | 4,026 | – | 242 | **146** | 241 | 196 |
| EXPONENTIATION | brainpoolP512r1 | 93,887 | 29,680 | – | 8,325 | **7,758** | 8,241 | 10,170 |
| EXPONENTIATION | p1024 | 833,294 | 194,755 | – | 60,348 | 75,648 | **59,852** | 74,745 |
| EXPONENTIATION | p2048 | 12,276,905 | 1,904,434 | – | 500,198 | 748,019 | **490,568** | 731,764 |
| DIVIDE | secp256k1 | 412 | 262 | – | 121 | 117 | 119 | **117** |
| DIVIDE | RSA-256 | 414 | 270 | – | 132 | 126 | 129 | **124** |
| DIVIDE | brainpoolP512r1 | 1,452 | 940 | – | 403 | 378 | 395 | **371** |
| DIVIDE | p1024 | 15,326 | 5,806 | – | 1,486 | 1,389 | 1,464 | **1,375** |
| DIVIDE | p2048 | 256,188 | 55,708 | – | 5,356 | **5,022** | 5,295 | 6,449 |
| ISQRT | secp256k1 | 2,472 | 1,626 | – | 690 | 668 | 685 | **664** |
| ISQRT | RSA-256 | 2,709 | 1,750 | – | 767 | 746 | 754 | **740** |
| ISQRT | brainpoolP512r1 | 13,397 | 6,492 | – | 2,667 | 2,495 | 2,673 | **2,423** |
| ISQRT | p1024 | 198,362 | 20,716 | – | 8,120 | **7,692** | 8,309 | 10,113 |
| ISQRT | p2048 | 3,348,401 | 351,271 | – | 46,488 | **31,883** | 44,524 | 31,899 |
| MODMUL_R2 | secp256k1 | 80.2 | 34.7 | – | 30.7 | 22.3 | 24.6 | **19.2** |
| MODMUL_R2 | RSA-256 | 80.5 | 34.5 | – | 28.3 | 20.5 | 26.1 | **19.1** |
| MODMUL_R2 | brainpoolP512r1 | 253 | 66.8 | – | 51.0 | 35.4 | 45.5 | **30.9** |
| MODMUL_R2 | p1024 | 1,400 | 178 | – | 144 | 102 | 123 | **78.7** |
| MODMUL_R2 | p2048 | 9,836 | 674 | – | 353 | 373 | 438 | **328** |

## Variants

| Variant | Fastest in |
|:---|---:|
| `w8` | 0 of 75 cells |
| `w16` | 0 of 75 cells |
| `w32` | 1 of 35 cells |
| `w32-opt` | 0 of 75 cells |
| `w32-o64` | 13 of 75 cells |
| `w32-il` | 14 of 75 cells |
| `w32-il64` | 48 of 75 cells |

An interleaved variant (`w32-il` or `w32-il64`) is the fastest in 61 of the 75 cells, and in 34 of the 35 cells of operations 1–7, where the reference `w32` also competes. 1 cell(s) have a tie, which counts for each tied variant.

## Effect of `mul_hi()` and other ratios

Time with `MPA_MULHI` divided by time without it: the median over the pairs `w32-opt`/`w32-o64` and `w32-il`/`w32-il64` at the five moduli. Above 1, the build without `mul_hi()` is faster.

| Operations | Ratio |
|:---|---:|
| MODEXP | 1.82 |
| MONTMUL | 1.34 |
| MODMUL | 1.16 |
| MODMUL_R2 | 1.38 |
| ADD, SUBTRACT, ADDMOD, SUBTRACTMOD, COMPARE (control) | 1.00 |

MODMUL takes a median 6.5 times as long as MODMUL_R2 over the 30 configurations where both ran. At 2048 bits, `w8` modular exponentiation takes 42 times as long as the fastest optimised 32-bit variant.

## Comparison with CGBN

CGBN time divided by the time of the fastest verified MPA-OpenCL variant, so above 1 the MPA-OpenCL time is shorter. Both ran on the same inputs with the same output contracts, and every CGBN result was checked against GMP. CGBN used 128 threads per block and 8, 8, 16 and 32 threads per instance at 256, 512, 1024 and 2048 bits; modular exponentiation is the generic `cgbn_modular_power`. MPA-OpenCL has the shorter time in 4 of the 60 comparisons. The ratios describe this workload and these fixed configurations only.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 0.81 (w32-il64) | 0.73 (w32-il) | 0.74 (w32-il) | 0.70 (w32-il64) | 0.44 (w32-il64) |
| SUBTRACT | 0.84 (w32-il64) | 0.87 (w32-il64) | 0.74 (w32-il64) | 0.61 (w32-il) | 0.44 (w32-il64) |
| ADDMOD | 0.78 (w32-il) | 0.81 (w32-il) | 0.82 (w32-il) | 0.69 (w32-il64) | 0.57 (w32-il64) |
| SUBTRACTMOD | 0.87 (w32-il) | 0.87 (w32-il) | 0.77 (w32-il64) | 0.77 (w32-il64) | 0.57 (w32-il64) |
| MUL product scan | 0.65 (w32-il64) | 0.60 (w32-il64) | 0.35 (w32-il64) | 0.13 (w32-il64) | 0.03 (w32-il64) |
| MONTMUL | 0.85 (w32-il64) | 0.88 (w32-il64) | 0.69 (w32-il64) | 0.39 (w32-il64) | 0.22 (w32) |
| COMPARE | 0.91 (w32-il64) | 0.91 (w32-il) | 0.78 (w32-il) | 0.67 (w32-il64) | 0.43 (w32-il) |
| REDUCE | 0.77 (w32-il64) | 0.74 (w32-il64) | 0.55 (w32-il64) | 0.22 (w32-il64) | 0.064 (w32-o64) |
| MODMUL | 0.25 (w32-il64) | 0.25 (w32-il64) | 0.13 (w32-il64) | 0.061 (w32-o64) | 0.034 (w32-o64) |
| MODEXP | 27.55 (w32-o64) | 25.89 (w32-o64) | 15.92 (w32-il64) | 3.00 (w32-o64) | 0.16 (w32-o64) |
| DIVIDE | 0.19 (w32-il64) | 0.19 (w32-il64) | 0.081 (w32-il64) | 0.022 (w32-il64) | 0.0068 (w32-o64) |
| MODMUL_R2 | 0.89 (w32-il64) | 0.91 (w32-il64) | 0.61 (w32-il64) | 0.34 (w32-il64) | 0.12 (w32-il64) |

## Data

Every number on this page is computed from the rows with `profile_id` = `quadro-rtx6000` in [`mpa-results.csv`](../mpa-results.csv), [`cgbn-results.csv`](../cgbn-results.csv) and [`comparisons.csv`](../comparisons.csv). Every timing sample and the raw record of each configuration are in the dataset, [10.5281/zenodo.23862619](https://doi.org/10.5281/zenodo.23862619).
