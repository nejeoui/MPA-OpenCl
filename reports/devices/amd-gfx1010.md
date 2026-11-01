# AMD Radeon RX 5700 XT

[All devices](../README.md) · campaign `6d7cf752`, fixed input volume K = 2^22 · collector output of 26 October 2026

| Property | Value |
|:---|:---|
| Vendor, architecture | AMD, RDNA1 (gfx1010) |
| OpenCL device | `gfx1010:xnack-`, OpenCL 2.1 AMD-APP (3581.0), driver 3581.0 (HSA1.1,LC) |
| Device memory | 7.98 GiB |
| Run | 26 October 2026, 10:44–11:05 UTC |
| MPA-OpenCL | 485 of 485 configurations verified |
| CGBN | not run (CUDA only) |
| Time | minimum of five timed launches, device-event time |

## Fastest verified MPA-OpenCL time per cell

Time in µs of the fastest verified variant, which is given in parentheses. Every launch processes 16,384 operands at 256 bits, 8,192 at 512, 4,096 at 1024 and 2,048 at 2048.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 6.76 (w32-il64) | 6.72 (w32-il) | 11.0 (w32-il) | 14.2 (w32-il) | 24.4 (w32-il) |
| SUBTRACT | 8.60 (w32-il64) | 8.64 (w32-il64) | 11.2 (w32-il64) | 17.1 (w32-il) | 28.7 (w32-il64) |
| ADDMOD | 6.32 (w32-il) | 7.36 (w32-opt) | 6.44 (w32-opt) | 9.96 (w32-opt) | 14.9 (w32-il64) |
| SUBTRACTMOD | 6.16 (w32-il64) | 8.48 (w32-o64) | 8.68 (w32-o64) | 6.36 (w32-il) | 11.0 (w32-il64) |
| MUL operand scan | 7.96 (w32-il64) | 9.44 (w32-il) | 17.8 (w32-il64) | 40.3 (w32-il64) | 151 (w32-il64) |
| MUL product scan | 22.3 (w32-il64) | 22.1 (w32-il) | 58.6 (w32-il64) | 164 (w32-il64) | 627 (w32-il) |
| MONTMUL | 10.4 (w32-o64) | 8.56 (w32-o64) | 19.5 (w32-o64) | 28.2 (w32-il64) | 83.5 (w32-o64) |
| COMPARE | 6.92 (w32-il64) | 5.72 (w32-il64) | 8.44 (w32-il) | 11.1 (w32-opt) | 15.9 (w32-o64) |
| REDUCE | 9.64 (w32-il64) | 10.5 (w32-o64) | 18.9 (w32-o64) | 34.8 (w32-il64) | 102 (w32-il64) |
| MODMUL | 113 (w32-o64) | 102 (w32-il) | 219 (w32-il) | 467 (w32-il) | 1,343 (w32-o64) |
| MODEXP | 1,997 (w32-o64) | 1,987 (w32-o64) | 8,340 (w32-o64) | 33,940 (w32-il64) | 268,561 (w32-il64) |
| EXPONENTIATION | 459 (w32-o64) | 455 (w32-il64) | 4,334 (w16) | 34,138 (w32-opt) | 1,184,191 (w32-o64) |
| DIVIDE | 84.4 (w32-opt) | 85.8 (w32-o64) | 310 (w32-o64) | 1,242 (w32-o64) | 8,731 (w32-il) |
| ISQRT | 804 (w32-opt) | 802 (w32-il) | 2,222 (w32-opt) | 8,013 (w32-o64) | 48,221 (w32-opt) |
| MODMUL_R2 | 13.0 (w32-o64) | 13.4 (w32-o64) | 27.9 (w32-il64) | 44.8 (w32-il64) | 140 (w32-il64) |

## All verified configurations

Minimum time in µs; the fastest variant of each cell is in bold. The reference `w32` kernel implements operations 1–7 only.

| Operation | Modulus | w8 | w16 | w32 | w32-opt | w32-o64 | w32-il | w32-il64 |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| ADD | secp256k1 | 25.7 | 17.3 | 13.6 | 13.6 | 13.7 | 8.96 | **6.76** |
| ADD | RSA-256 | 26.0 | 19.7 | 13.5 | 13.6 | 13.6 | **6.72** | 8.92 |
| ADD | brainpoolP512r1 | 61.2 | 33.4 | 17.5 | 20.9 | 20.1 | **11.0** | 11.3 |
| ADD | p1024 | 104 | 57.3 | 31.7 | 32.2 | 32.2 | **14.2** | 17.2 |
| ADD | p2048 | 198 | 112 | 53.9 | 54.1 | 50.4 | **24.4** | 29.2 |
| SUBTRACT | secp256k1 | 28.6 | 19.6 | 13.6 | 11.0 | 11.2 | 8.80 | **8.60** |
| SUBTRACT | RSA-256 | 28.4 | 19.6 | 11.1 | 13.6 | 13.6 | 8.80 | **8.64** |
| SUBTRACT | brainpoolP512r1 | 61.4 | 30.1 | 20.0 | 20.0 | 19.9 | 11.3 | **11.2** |
| SUBTRACT | p1024 | 117 | 57.3 | 32.2 | 29.6 | 29.6 | **17.1** | 17.3 |
| SUBTRACT | p2048 | 193 | 98.8 | 50.6 | 54.1 | 50.8 | 28.9 | **28.7** |
| ADDMOD | secp256k1 | 29.8 | 21.6 | 13.8 | 8.44 | 7.32 | **6.32** | 8.84 |
| ADDMOD | RSA-256 | 29.5 | 21.6 | 14.0 | **7.36** | 8.56 | 9.08 | 8.76 |
| ADDMOD | brainpoolP512r1 | 113 | 34.2 | 20.8 | **6.44** | 6.48 | 10.4 | 8.96 |
| ADDMOD | p1024 | 509 | 59.3 | 31.2 | **9.96** | 10.5 | 12.2 | 11.0 |
| ADDMOD | p2048 | 211 | 128 | 57.1 | 17.6 | 15.6 | 33.4 | **14.9** |
| SUBTRACTMOD | secp256k1 | 29.8 | 21.9 | 14.5 | 8.44 | 8.52 | 6.24 | **6.16** |
| SUBTRACTMOD | RSA-256 | 29.7 | 20.6 | 15.5 | 8.64 | **8.48** | 8.84 | 8.80 |
| SUBTRACTMOD | brainpoolP512r1 | 62.5 | 33.6 | 20.7 | 8.92 | **8.68** | 8.96 | 8.84 |
| SUBTRACTMOD | p1024 | 213 | 58.8 | 33.4 | 10.2 | 8.88 | **6.36** | 9.08 |
| SUBTRACTMOD | p2048 | 194 | 112 | 51.7 | 16.2 | 15.2 | 16.6 | **11.0** |
| MUL operand scan | secp256k1 | 1,750 | 328 | 92.7 | 11.6 | 11.8 | 12.8 | **7.96** |
| MUL operand scan | RSA-256 | 1,759 | 337 | 79.3 | 12.0 | 11.5 | **9.44** | 11.6 |
| MUL operand scan | brainpoolP512r1 | 5,232 | 1,015 | 277 | 20.9 | 18.1 | 19.8 | **17.8** |
| MUL operand scan | p1024 | 16,916 | 3,555 | 905 | 41.0 | 125 | 42.2 | **40.3** |
| MUL operand scan | p2048 | 76,805 | 15,291 | 3,925 | 400 | 553 | 462 | **151** |
| MUL product scan | secp256k1 | 205 | 157 | 48.9 | 50.5 | 49.8 | 22.3 | **22.3** |
| MUL product scan | RSA-256 | 192 | 155 | 50.0 | 50.2 | 50.6 | **22.1** | 22.3 |
| MUL product scan | brainpoolP512r1 | 2,110 | 535 | 159 | 153 | 145 | 58.8 | **58.6** |
| MUL product scan | p1024 | 10,360 | 2,624 | 664 | 664 | 665 | 172 | **164** |
| MUL product scan | p2048 | 25,082 | 6,400 | 1,697 | 1,636 | 1,624 | **627** | 639 |
| MONTMUL | secp256k1 | 81.7 | 25.6 | 14.1 | 12.1 | **10.4** | 11.0 | 10.9 |
| MONTMUL | RSA-256 | 87.0 | 25.4 | 14.1 | 12.0 | **8.56** | 13.2 | 11.0 |
| MONTMUL | brainpoolP512r1 | 163 | 56.6 | 22.7 | 25.0 | **19.5** | 25.3 | 19.6 |
| MONTMUL | p1024 | 357 | 87.4 | 38.2 | 40.3 | 28.9 | 40.7 | **28.2** |
| MONTMUL | p2048 | 13,009 | 4,070 | 109 | 128 | **83.5** | 128 | 84.2 |
| COMPARE | secp256k1 | 10.0 | 9.16 | – | 8.88 | 8.88 | 6.96 | **6.92** |
| COMPARE | RSA-256 | 9.96 | 9.36 | – | 8.80 | 8.80 | 6.96 | **5.72** |
| COMPARE | brainpoolP512r1 | 16.3 | 11.1 | – | 9.08 | 9.32 | **8.44** | 10.0 |
| COMPARE | p1024 | 22.2 | 12.2 | – | **11.1** | 11.3 | 16.0 | 16.4 |
| COMPARE | p2048 | 36.9 | 23.3 | – | 16.0 | **15.9** | 25.4 | 29.1 |
| REDUCE | secp256k1 | 261 | 125 | – | 14.3 | 10.6 | 15.2 | **9.64** |
| REDUCE | RSA-256 | 265 | 125 | – | 14.6 | **10.5** | 15.3 | 11.2 |
| REDUCE | brainpoolP512r1 | 312 | 154 | – | 29.8 | **18.9** | 28.4 | 21.5 |
| REDUCE | p1024 | 957 | 309 | – | 51.3 | 35.2 | 52.4 | **34.8** |
| REDUCE | p2048 | 11,949 | 1,912 | – | 188 | 117 | 184 | **102** |
| MODMUL | secp256k1 | 654 | 243 | – | 118 | **113** | 115 | 123 |
| MODMUL | RSA-256 | 653 | 243 | – | 120 | 122 | **102** | 123 |
| MODMUL | brainpoolP512r1 | 970 | 435 | – | 219 | 225 | **219** | 228 |
| MODMUL | p1024 | 2,745 | 1,012 | – | 468 | 598 | **467** | 600 |
| MODMUL | p2048 | 151,865 | 34,934 | – | 1,674 | **1,343** | 1,687 | 1,416 |
| MODEXP | secp256k1 | 24,179 | 6,265 | – | 3,041 | **1,997** | 3,043 | 2,088 |
| MODEXP | RSA-256 | 24,172 | 6,239 | – | 3,036 | **1,987** | 3,038 | 2,084 |
| MODEXP | brainpoolP512r1 | 101,463 | 25,311 | – | 13,581 | **8,340** | 13,892 | 8,417 |
| MODEXP | p1024 | 1,780,744 | 116,304 | – | 53,775 | 34,139 | 57,221 | **33,940** |
| MODEXP | p2048 | 21,306,333 | 8,699,580 | – | 459,105 | 272,362 | 467,779 | **268,561** |
| EXPONENTIATION | secp256k1 | 4,220 | 996 | – | 624 | **459** | 627 | 463 |
| EXPONENTIATION | RSA-256 | 4,216 | 982 | – | 637 | 468 | 640 | **455** |
| EXPONENTIATION | brainpoolP512r1 | 1,262,471 | **4,334** | – | 5,664 | 4,854 | 5,655 | 4,857 |
| EXPONENTIATION | p1024 | 28,379,387 | 3,385,328 | – | **34,138** | 34,874 | 34,214 | 34,845 |
| EXPONENTIATION | p2048 | 21,735,026 | 4,710,100 | – | 1,219,709 | **1,184,191** | 1,220,796 | 1,184,616 |
| DIVIDE | secp256k1 | 406 | 211 | – | **84.4** | 98.7 | 98.1 | 87.2 |
| DIVIDE | RSA-256 | 406 | 203 | – | 87.2 | **85.8** | 86.5 | 93.6 |
| DIVIDE | brainpoolP512r1 | 2,023 | 846 | – | 317 | **310** | 326 | 323 |
| DIVIDE | p1024 | 16,860 | 3,636 | – | 1,281 | **1,242** | 1,327 | 1,247 |
| DIVIDE | p2048 | 65,796 | 49,838 | – | 9,315 | 10,168 | **8,731** | 9,659 |
| ISQRT | secp256k1 | 5,767 | 2,049 | – | **804** | 824 | 805 | 822 |
| ISQRT | RSA-256 | 5,757 | 2,081 | – | 814 | 831 | **802** | 849 |
| ISQRT | brainpoolP512r1 | 15,068 | 6,071 | – | **2,222** | 2,285 | 2,234 | 2,265 |
| ISQRT | p1024 | 119,060 | 25,983 | – | 8,299 | **8,013** | 8,424 | 8,047 |
| ISQRT | p2048 | 508,020 | 383,610 | – | **48,221** | 66,791 | 58,616 | 65,063 |
| MODMUL_R2 | secp256k1 | 103 | 26.7 | – | 18.1 | **13.0** | 19.0 | 13.5 |
| MODMUL_R2 | RSA-256 | 90.1 | 25.4 | – | 16.8 | **13.4** | 19.2 | 13.7 |
| MODMUL_R2 | brainpoolP512r1 | 233 | 48.2 | – | 38.5 | 28.3 | 38.7 | **27.9** |
| MODMUL_R2 | p1024 | 444 | 90.4 | – | 69.0 | 45.6 | 69.1 | **44.8** |
| MODMUL_R2 | p2048 | 9,847 | 3,277 | – | 242 | 153 | 242 | **140** |

## Variants

| Variant | Fastest in |
|:---|---:|
| `w8` | 0 of 75 cells |
| `w16` | 1 of 75 cells |
| `w32` | 0 of 35 cells |
| `w32-opt` | 9 of 75 cells |
| `w32-o64` | 22 of 75 cells |
| `w32-il` | 16 of 75 cells |
| `w32-il64` | 27 of 75 cells |

An interleaved variant (`w32-il` or `w32-il64`) is the fastest in 43 of the 75 cells, and in 26 of the 35 cells of operations 1–7, where the reference `w32` also competes.

## Effect of `mul_hi()` and other ratios

Time with `MPA_MULHI` divided by time without it: the median over the pairs `w32-opt`/`w32-o64` and `w32-il`/`w32-il64` at the five moduli. Above 1, the build without `mul_hi()` is faster.

| Operations | Ratio |
|:---|---:|
| MODEXP | 1.60 |
| MONTMUL | 1.34 |
| MODMUL | 0.97 |
| MODMUL_R2 | 1.40 |
| ADD, SUBTRACT, ADDMOD, SUBTRACTMOD, COMPARE (control) | 1.00 |

MODMUL takes a median 8.1 times as long as MODMUL_R2 over the 30 configurations where both ran. At 2048 bits, `w8` modular exponentiation takes 79 times as long as the fastest optimised 32-bit variant.

## Notes

- ROCm reports this card as `gfx1010:xnack-`.

## Data

Every number on this page is computed from the rows with `profile_id` = `amd-gfx1010` in [`mpa-results.csv`](../mpa-results.csv). Every timing sample and the raw record of each configuration are in the dataset, [10.5281/zenodo.23862619](https://doi.org/10.5281/zenodo.23862619).
