# NVIDIA Tesla V100-PCIE-32GB

[All devices](../README.md) · campaign `6d7cf752`, fixed input volume K = 2^22 · collector output of 26 October 2026

| Property | Value |
|:---|:---|
| Vendor, architecture | NVIDIA, Volta |
| OpenCL device | `Tesla V100-PCIE-32GB`, OpenCL 3.0 CUDA 13.0.100, driver 580.173.02 |
| Device memory | 31.73 GiB |
| CUDA, for CGBN | compute capability 7.0; CGBN built with CUDA 12.9, driver API 13.0 |
| Run | 24 October 2026, 19:35–20:01 UTC |
| MPA-OpenCL | 485 of 485 configurations verified |
| CGBN | 60 of 60 configurations verified |
| Time | minimum of five timed launches, device-event time |

## Fastest verified MPA-OpenCL time per cell

Time in µs of the fastest verified variant, which is given in parentheses. Every launch processes 16,384 operands at 256 bits, 8,192 at 512, 4,096 at 1024 and 2,048 at 2048.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 8.19 (w32-il, w32-il64) | 7.17 (w32-il64) | 9.22 (w32-il64) | 13.3 (w32-il64) | 18.4 (w32-il64) |
| SUBTRACT | 8.19 (w32-il, w32-il64) | 8.19 (w32-il, w32-il64) | 9.22 (w32-il64) | 13.3 (w32-il64) | 19.5 (w32-il, w32-il64) |
| ADDMOD | 8.19 (w32-il, w32-il64) | 8.19 (w32-il, w32-il64) | 8.19 (w32-il, w32-il64) | 11.2 (w32-il64) | 15.4 (w32-il, w32-il64) |
| SUBTRACTMOD | 8.19 (w32-il, w32-il64) | 8.19 (w32-il, w32-il64) | 9.18 (w32-il) | 10.2 (w32-il64) | 15.4 (w32-il64) |
| MUL operand scan | 8.19 (w32-il64) | 8.19 (w32-il64) | 18.4 (w32-il64) | 38.9 (w32-il64) | 119 (w32-il64) |
| MUL product scan | 16.4 (w32-il64) | 16.4 (w32-il64) | 39.9 (w32-il64) | 119 (w32-il64) | 456 (w32-il64) |
| MONTMUL | 9.22 (w32-il64) | 10.2 (w32-il64) | 14.3 (w32-il64) | 42.0 (w32-il64) | 156 (w32) |
| COMPARE | 8.19 (w32-il, w32-il64) | 8.19 (w32-il, w32-il64) | 10.2 (w32-il) | 13.3 (w32-il, w32-il64) | 20.5 (w32-il, w32-il64) |
| REDUCE | 10.2 (w32-il64) | 11.3 (w32-il64) | 18.4 (w32-il64) | 63.5 (w32-il64) | 258 (w32-il64) |
| MODMUL | 93.2 (w32-il64) | 93.2 (w32-o64) | 253 (w32-il64) | 753 (w32-il64) | 3,090 (w32-o64) |
| MODEXP | 842 (w32-il64) | 835 (w32-il64) | 5,705 (w32-o64) | 64,775 (w32-il64) | 628,281 (w32-o64) |
| EXPONENTIATION | 186 (w32-il64) | 189 (w32-il64) | 8,820 (w32-il64) | 75,818 (w32-o64) | 623,869 (w32-il64) |
| DIVIDE | 124 (w32-il64) | 132 (w32-il64) | 464 (w32-il64) | 3,505 (w32-o64) | 24,547 (w32-il64) |
| ISQRT | 715 (w32-o64) | 830 (w32-o64) | 2,328 (w32-il64) | 9,412 (w32-il64) | 37,727 (w32-il64) |
| MODMUL_R2 | 12.3 (w32-il64) | 12.3 (w32-il64) | 21.5 (w32-il64) | 81.9 (w32-il64) | 317 (w32-il64) |

## All verified configurations

Minimum time in µs; the fastest variant of each cell is in bold. The reference `w32` kernel implements operations 1–7 only.

| Operation | Modulus | w8 | w16 | w32 | w32-opt | w32-o64 | w32-il | w32-il64 |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| ADD | secp256k1 | 24.6 | 15.3 | 11.3 | 11.3 | 10.2 | **8.19** | **8.19** |
| ADD | RSA-256 | 24.5 | 15.3 | 10.2 | 11.3 | 10.2 | 8.19 | **7.17** |
| ADD | brainpoolP512r1 | 36.9 | 21.5 | 13.3 | 13.3 | 12.3 | 10.2 | **9.22** |
| ADD | p1024 | 134 | 69.6 | 31.7 | 31.7 | 30.7 | 14.3 | **13.3** |
| ADD | p2048 | 239 | 121 | 50.2 | 51.2 | 51.2 | 19.5 | **18.4** |
| SUBTRACT | secp256k1 | 25.6 | 16.4 | 11.3 | 10.3 | 11.3 | **8.19** | **8.19** |
| SUBTRACT | RSA-256 | 24.5 | 15.4 | 11.3 | 11.3 | 11.3 | **8.19** | **8.19** |
| SUBTRACT | brainpoolP512r1 | 36.9 | 21.5 | 12.3 | 13.3 | 12.3 | 10.2 | **9.22** |
| SUBTRACT | p1024 | 133 | 69.6 | 31.7 | 31.7 | 31.7 | 14.3 | **13.3** |
| SUBTRACT | p2048 | 239 | 121 | 50.2 | 51.2 | 51.2 | **19.5** | **19.5** |
| ADDMOD | secp256k1 | 35.8 | 20.5 | 14.3 | 13.3 | 13.3 | **8.19** | **8.19** |
| ADDMOD | RSA-256 | 34.8 | 20.5 | 13.3 | 13.3 | 13.3 | **8.19** | **8.19** |
| ADDMOD | brainpoolP512r1 | 52.2 | 27.6 | 15.4 | 16.4 | 15.4 | **8.19** | **8.19** |
| ADDMOD | p1024 | 190 | 98.3 | 37.9 | 35.8 | 34.8 | 11.3 | **11.2** |
| ADDMOD | p2048 | 316 | 160 | 67.6 | 58.4 | 59.4 | **15.4** | **15.4** |
| SUBTRACTMOD | secp256k1 | 35.8 | 20.4 | 13.3 | 13.3 | 13.3 | **8.19** | **8.19** |
| SUBTRACTMOD | RSA-256 | 35.8 | 21.5 | 13.3 | 13.3 | 13.3 | **8.19** | **8.19** |
| SUBTRACTMOD | brainpoolP512r1 | 55.3 | 28.6 | 15.4 | 16.4 | 15.4 | **9.18** | 9.22 |
| SUBTRACTMOD | p1024 | 186 | 96.3 | 37.9 | 35.8 | 35.8 | 11.3 | **10.2** |
| SUBTRACTMOD | p2048 | 333 | 167 | 69.6 | 59.4 | 60.4 | 16.4 | **15.4** |
| MUL operand scan | secp256k1 | 767 | 227 | 67.6 | 19.5 | 18.4 | 9.22 | **8.19** |
| MUL operand scan | RSA-256 | 767 | 226 | 67.6 | 19.5 | 17.4 | 10.2 | **8.19** |
| MUL operand scan | brainpoolP512r1 | 4,110 | 1,059 | 214 | 31.7 | 30.7 | 20.5 | **18.4** |
| MUL operand scan | p1024 | 17,809 | 4,486 | 901 | 73.7 | 66.6 | 49.2 | **38.9** |
| MUL operand scan | p2048 | 68,108 | 17,123 | 3,513 | 206 | 173 | 196 | **119** |
| MUL product scan | secp256k1 | 134 | 46.0 | 19.4 | 19.5 | 18.4 | 17.4 | **16.4** |
| MUL product scan | RSA-256 | 134 | 45.0 | 19.4 | 19.5 | 18.4 | 17.4 | **16.4** |
| MUL product scan | brainpoolP512r1 | 929 | 255 | 69.6 | 71.7 | 71.6 | 44.0 | **39.9** |
| MUL product scan | p1024 | 6,335 | 1,622 | 412 | 416 | 418 | 131 | **119** |
| MUL product scan | p2048 | 24,603 | 6,236 | 1,563 | 1,583 | 1,583 | 505 | **456** |
| MONTMUL | secp256k1 | 70.7 | 27.6 | 14.3 | 16.4 | 14.3 | 12.3 | **9.22** |
| MONTMUL | RSA-256 | 70.7 | 27.6 | 14.3 | 15.4 | 15.3 | 11.3 | **10.2** |
| MONTMUL | brainpoolP512r1 | 273 | 61.4 | 21.5 | 30.7 | 20.4 | 22.5 | **14.3** |
| MONTMUL | p1024 | 1,078 | 264 | 55.3 | 82.9 | 65.5 | 60.4 | **42.0** |
| MONTMUL | p2048 | 25,868 | 964 | **156** | 257 | 200 | 223 | 167 |
| COMPARE | secp256k1 | 24.6 | 16.4 | – | 11.3 | 11.3 | **8.19** | **8.19** |
| COMPARE | RSA-256 | 25.6 | 15.4 | – | 11.3 | 11.3 | **8.19** | **8.19** |
| COMPARE | brainpoolP512r1 | 31.7 | 19.5 | – | 12.3 | 12.3 | **10.2** | 11.3 |
| COMPARE | p1024 | 77.8 | 42.0 | – | 19.5 | 20.5 | **13.3** | **13.3** |
| COMPARE | p2048 | 151 | 76.8 | – | 32.8 | 33.8 | **20.5** | **20.5** |
| REDUCE | secp256k1 | 118 | 84.0 | – | 16.4 | 14.3 | 14.3 | **10.2** |
| REDUCE | RSA-256 | 119 | 84.0 | – | 17.4 | 14.3 | 14.3 | **11.3** |
| REDUCE | brainpoolP512r1 | 314 | 255 | – | 37.9 | 23.5 | 32.7 | **18.4** |
| REDUCE | p1024 | 1,604 | 879 | – | 105 | 78.8 | 92.2 | **63.5** |
| REDUCE | p2048 | 55,300 | 3,943 | – | 355 | 287 | 323 | **258** |
| MODMUL | secp256k1 | 318 | 189 | – | 109 | 94.2 | 110 | **93.2** |
| MODMUL | RSA-256 | 319 | 190 | – | 108 | **93.2** | 108 | 94.2 |
| MODMUL | brainpoolP512r1 | 934 | 662 | – | 305 | 256 | 308 | **253** |
| MODMUL | p1024 | 7,043 | 2,367 | – | 1,020 | 780 | 1,006 | **753** |
| MODMUL | p2048 | 79,012 | 11,742 | – | 3,660 | **3,090** | 3,730 | 3,096 |
| MODEXP | secp256k1 | 13,322 | 2,473 | – | 1,773 | 847 | 1,786 | **842** |
| MODEXP | RSA-256 | 13,412 | 2,399 | – | 1,762 | 838 | 1,776 | **835** |
| MODEXP | brainpoolP512r1 | 180,861 | 16,202 | – | 13,515 | **5,705** | 13,488 | 6,401 |
| MODEXP | p1024 | 1,401,218 | 224,992 | – | 110,035 | 65,817 | 108,530 | **64,775** |
| MODEXP | p2048 | 29,352,483 | 3,843,164 | – | 802,170 | **628,281** | 848,026 | 643,017 |
| EXPONENTIATION | secp256k1 | 20,165 | 5,773 | – | 324 | 188 | 324 | **186** |
| EXPONENTIATION | RSA-256 | 22,618 | 5,879 | – | 331 | 193 | 329 | **189** |
| EXPONENTIATION | brainpoolP512r1 | 139,835 | 30,100 | – | 10,803 | 8,846 | 10,220 | **8,820** |
| EXPONENTIATION | p1024 | 1,156,040 | 271,020 | – | 81,197 | **75,818** | 81,228 | 76,016 |
| EXPONENTIATION | p2048 | 11,386,442 | 2,246,986 | – | 681,047 | 636,941 | 677,182 | **623,869** |
| DIVIDE | secp256k1 | 478 | 347 | – | 136 | 132 | 130 | **124** |
| DIVIDE | RSA-256 | 484 | 354 | – | 142 | 139 | 137 | **132** |
| DIVIDE | brainpoolP512r1 | 2,118 | 2,526 | – | 511 | 470 | 493 | **464** |
| DIVIDE | p1024 | 15,057 | 14,317 | – | 3,939 | **3,505** | 3,925 | 3,580 |
| DIVIDE | p2048 | 319,953 | 237,502 | – | 26,069 | 24,629 | 26,026 | **24,547** |
| ISQRT | secp256k1 | 2,932 | 2,486 | – | 754 | **715** | 781 | 738 |
| ISQRT | RSA-256 | 3,223 | 2,744 | – | 864 | **830** | 893 | 854 |
| ISQRT | brainpoolP512r1 | 14,293 | 14,464 | – | 2,528 | 2,390 | 2,505 | **2,328** |
| ISQRT | p1024 | 214,795 | 100,968 | – | 11,679 | 9,480 | 10,416 | **9,412** |
| ISQRT | p2048 | 4,411,926 | 1,792,519 | – | 45,031 | 37,905 | 45,256 | **37,727** |
| MODMUL_R2 | secp256k1 | 80.9 | 27.6 | – | 21.5 | 16.4 | 16.4 | **12.3** |
| MODMUL_R2 | RSA-256 | 79.9 | 28.6 | – | 20.4 | 17.4 | 16.4 | **12.3** |
| MODMUL_R2 | brainpoolP512r1 | 316 | 59.4 | – | 48.1 | 27.6 | 40.0 | **21.5** |
| MODMUL_R2 | p1024 | 1,599 | 224 | – | 131 | 97.3 | 111 | **81.9** |
| MODMUL_R2 | p2048 | 12,412 | 1,060 | – | 468 | 361 | 418 | **317** |

## Variants

| Variant | Fastest in |
|:---|---:|
| `w8` | 0 of 75 cells |
| `w16` | 0 of 75 cells |
| `w32` | 1 of 35 cells |
| `w32-opt` | 0 of 75 cells |
| `w32-o64` | 8 of 75 cells |
| `w32-il` | 16 of 75 cells |
| `w32-il64` | 64 of 75 cells |

An interleaved variant (`w32-il` or `w32-il64`) is the fastest in 66 of the 75 cells, and in 34 of the 35 cells of operations 1–7, where the reference `w32` also competes. 14 cell(s) have a tie, which counts for each tied variant.

## Effect of `mul_hi()` and other ratios

Time with `MPA_MULHI` divided by time without it: the median over the pairs `w32-opt`/`w32-o64` and `w32-il`/`w32-il64` at the five moduli. Above 1, the build without `mul_hi()` is faster.

| Operations | Ratio |
|:---|---:|
| MODEXP | 2.10 |
| MONTMUL | 1.31 |
| MODMUL | 1.19 |
| MODMUL_R2 | 1.33 |
| ADD, SUBTRACT, ADDMOD, SUBTRACTMOD, COMPARE (control) | 1.00 |

MODMUL takes a median 7.6 times as long as MODMUL_R2 over the 30 configurations where both ran. At 2048 bits, `w8` modular exponentiation takes 47 times as long as the fastest optimised 32-bit variant.

## Comparison with CGBN

CGBN time divided by the time of the fastest verified MPA-OpenCL variant, so above 1 the MPA-OpenCL time is shorter. Both ran on the same inputs with the same output contracts, and every CGBN result was checked against GMP. CGBN used 128 threads per block and 8, 8, 16 and 32 threads per instance at 256, 512, 1024 and 2048 bits; modular exponentiation is the generic `cgbn_modular_power`. MPA-OpenCL has the shorter time in 25 of the 60 comparisons. The ratios describe this workload and these fixed configurations only.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 1.29 (w32-il) | 1.36 (w32-il64) | 1.08 (w32-il64) | 0.68 (w32-il64) | 0.51 (w32-il64) |
| SUBTRACT | 1.32 (w32-il) | 1.25 (w32-il) | 1.03 (w32-il64) | 0.70 (w32-il64) | 0.48 (w32-il) |
| ADDMOD | 1.31 (w32-il) | 1.33 (w32-il) | 1.28 (w32-il) | 0.91 (w32-il64) | 0.64 (w32-il) |
| SUBTRACTMOD | 1.32 (w32-il) | 1.27 (w32-il) | 1.15 (w32-il) | 1.02 (w32-il64) | 0.60 (w32-il64) |
| MUL product scan | 0.70 (w32-il64) | 0.70 (w32-il64) | 0.35 (w32-il64) | 0.12 (w32-il64) | 0.041 (w32-il64) |
| MONTMUL | 1.24 (w32-il64) | 1.14 (w32-il64) | 0.86 (w32-il64) | 0.37 (w32-il64) | 0.14 (w32) |
| COMPARE | 1.50 (w32-il) | 1.23 (w32-il) | 1.04 (w32-il) | 0.74 (w32-il) | 0.46 (w32-il) |
| REDUCE | 1.16 (w32-il64) | 0.99 (w32-il64) | 0.69 (w32-il64) | 0.18 (w32-il64) | 0.044 (w32-il64) |
| MODMUL | 0.25 (w32-il64) | 0.25 (w32-o64) | 0.15 (w32-il64) | 0.062 (w32-il64) | 0.025 (w32-o64) |
| MODEXP | 39.89 (w32-il64) | 38.84 (w32-il64) | 30.23 (w32-o64) | 3.26 (w32-il64) | 0.21 (w32-o64) |
| DIVIDE | 0.15 (w32-il64) | 0.14 (w32-il64) | 0.054 (w32-il64) | 0.0072 (w32-o64) | 0.0012 (w32-il64) |
| MODMUL_R2 | 1.10 (w32-il64) | 1.19 (w32-il64) | 0.75 (w32-il64) | 0.30 (w32-il64) | 0.11 (w32-il64) |

## Data

Every number on this page is computed from the rows with `profile_id` = `v100-pcie-32gb` in [`mpa-results.csv`](../mpa-results.csv), [`cgbn-results.csv`](../cgbn-results.csv) and [`comparisons.csv`](../comparisons.csv). Every timing sample and the raw record of each configuration are in the dataset, [10.5281/zenodo.23862619](https://doi.org/10.5281/zenodo.23862619).
