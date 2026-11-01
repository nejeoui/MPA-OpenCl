# Intel Core Ultra 7 265U, integrated GPU

[All devices](../README.md) · campaign `6d7cf752`, fixed input volume K = 2^22 · collector output of 26 October 2026

| Property | Value |
|:---|:---|
| Vendor, architecture | Intel, Xe (iGPU) |
| OpenCL device | `Intel(R) Graphics`, OpenCL 3.0, driver 26.09.37435.12 |
| Device memory | 28.01 GiB |
| Run | 25 October 2026, 11:05–13:02 UTC |
| MPA-OpenCL | 485 of 485 configurations verified |
| CGBN | not run (CUDA only) |
| Time | minimum of five timed launches, device-event time |

## Fastest verified MPA-OpenCL time per cell

Time in µs of the fastest verified variant, which is given in parentheses. Every launch processes 16,384 operands at 256 bits, 8,192 at 512, 4,096 at 1024 and 2,048 at 2048.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 74.0 (w32-il64) | 75.0 (w32-il64) | 51.4 (w32-il64) | 55.3 (w32-il64) | 88.6 (w32-il64) |
| SUBTRACT | 68.6 (w32-il64) | 71.8 (w32-il) | 50.4 (w32-il) | 52.8 (w32-il) | 90.3 (w32-il64) |
| ADDMOD | 72.1 (w32-opt) | 72.2 (w32-opt) | 98.4 (w32-il) | 127 (w32-il64) | 156 (w32-o64) |
| SUBTRACTMOD | 68.3 (w32-o64) | 68.1 (w32-o64) | 98.0 (w32-il) | 121 (w32-il) | 158 (w32-o64) |
| MUL operand scan | 84.2 (w32-opt) | 68.1 (w32-il) | 412 (w32-il64) | 668 (w32-il64) | 1,226 (w32-opt) |
| MUL product scan | 118 (w32-il) | 118 (w32-il64) | 161 (w32-il) | 310 (w32-il) | 969 (w32-il) |
| MONTMUL | 92.7 (w32) | 88.1 (w32) | 92.9 (w32) | 151 (w32) | 5,690 (w32-il) |
| COMPARE | 45.0 (w32-il64) | 44.7 (w32-il64) | 34.6 (w32-il) | 43.4 (w32-il) | 54.4 (w32-o64) |
| REDUCE | 96.8 (w32-o64) | 94.8 (w32-o64) | 2,473 (w32-o64) | 3,548 (w32-il64) | 6,687 (w32-il64) |
| MODMUL | 759 (w32-il64) | 620 (w32-il) | 19,328 (w32-il) | 45,001 (w32-opt) | 117,913 (w32-o64) |
| MODEXP | 8,017 (w32-o64, w32-il64) | 8,030 (w32-il64) | 1,055,039 (w32-o64) | 3,875,181 (w32-il) | 15,305,168 (w32-il64) |
| EXPONENTIATION | 2,116 (w32-il64) | 2,122 (w32-il64) | 515,913 (w32-il) | 1,808,330 (w32-opt) | 6,058,749 (w32-o64) |
| DIVIDE | 840 (w16) | 819 (w16) | 9,414 (w32-opt) | 40,683 (w32-il) | 56,087 (w32-opt) |
| ISQRT | 7,918 (w16) | 7,926 (w16) | 130,013 (w32-il64) | 368,386 (w32-o64) | 488,480 (w32-opt) |
| MODMUL_R2 | 154 (w32-o64) | 148 (w32-o64) | 2,162 (w32-il64) | 3,876 (w32-o64) | 7,534 (w32-o64) |

## All verified configurations

Minimum time in µs; the fastest variant of each cell is in bold. The reference `w32` kernel implements operations 1–7 only.

| Operation | Modulus | w8 | w16 | w32 | w32-opt | w32-o64 | w32-il | w32-il64 |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| ADD | secp256k1 | 142 | 96.4 | 77.6 | 81.6 | 84.2 | 85.8 | **74.0** |
| ADD | RSA-256 | 265 | 145 | 97.3 | 103 | 100 | 80.1 | **75.0** |
| ADD | brainpoolP512r1 | 385 | 236 | 151 | 168 | 205 | 54.4 | **51.4** |
| ADD | p1024 | 432 | 282 | 177 | 215 | 233 | 55.8 | **55.3** |
| ADD | p2048 | 207 | 137 | 101 | 128 | 136 | 104 | **88.6** |
| SUBTRACT | secp256k1 | 269 | 144 | 97.8 | 103 | 101 | 77.0 | **68.6** |
| SUBTRACT | RSA-256 | 267 | 143 | 97.5 | 98.0 | 98.5 | **71.8** | 72.6 |
| SUBTRACT | brainpoolP512r1 | 842 | 444 | 229 | 236 | 233 | **50.4** | 51.6 |
| SUBTRACT | p1024 | 839 | 442 | 230 | 235 | 238 | **52.8** | 52.9 |
| SUBTRACT | p2048 | 458 | 252 | 146 | 164 | 142 | 102 | **90.3** |
| ADDMOD | secp256k1 | 488 | 206 | 103 | **72.1** | 72.5 | 79.1 | 76.5 |
| ADDMOD | RSA-256 | 449 | 177 | 101 | **72.2** | 72.6 | 80.5 | 77.0 |
| ADDMOD | brainpoolP512r1 | 1,046 | 548 | 238 | 135 | 138 | **98.4** | 106 |
| ADDMOD | p1024 | 1,037 | 631 | 271 | 163 | 151 | 128 | **127** |
| ADDMOD | p2048 | 803 | 422 | 229 | 174 | **156** | 176 | 166 |
| SUBTRACTMOD | secp256k1 | 486 | 185 | 109 | 70.8 | **68.3** | 73.9 | 74.2 |
| SUBTRACTMOD | RSA-256 | 489 | 187 | 108 | 74.1 | **68.1** | 77.5 | 78.1 |
| SUBTRACTMOD | brainpoolP512r1 | 973 | 596 | 252 | 138 | 154 | **98.0** | 110 |
| SUBTRACTMOD | p1024 | 1,138 | 508 | 239 | 162 | 157 | **121** | 129 |
| SUBTRACTMOD | p2048 | 762 | 403 | 220 | 171 | **158** | 164 | 163 |
| MUL operand scan | secp256k1 | 9,537 | 1,908 | 409 | **84.2** | 91.5 | 95.7 | 91.3 |
| MUL operand scan | RSA-256 | 9,526 | 1,524 | 391 | 73.6 | 77.2 | **68.1** | 69.7 |
| MUL operand scan | brainpoolP512r1 | 23,774 | 5,946 | 1,330 | 546 | 527 | 452 | **412** |
| MUL operand scan | p1024 | 47,002 | 11,860 | 2,601 | 781 | 814 | 670 | **668** |
| MUL operand scan | p2048 | 67,250 | 17,000 | 4,384 | **1,226** | 1,303 | 1,298 | 1,297 |
| MUL product scan | secp256k1 | 2,231 | 694 | 220 | 219 | 214 | **118** | 120 |
| MUL product scan | RSA-256 | 1,541 | 480 | 175 | 197 | 217 | 123 | **118** |
| MUL product scan | brainpoolP512r1 | 8,422 | 2,289 | 294 | 810 | 916 | **161** | 175 |
| MUL product scan | p1024 | 17,283 | 4,517 | 1,200 | 1,214 | 1,357 | **310** | 389 |
| MUL product scan | p2048 | 18,148 | 4,596 | 1,413 | 1,328 | 1,303 | **969** | 1,092 |
| MONTMUL | secp256k1 | 22,869 | 104 | **92.7** | 184 | 162 | 210 | 219 |
| MONTMUL | RSA-256 | 22,775 | 123 | **88.1** | 150 | 167 | 222 | 222 |
| MONTMUL | brainpoolP512r1 | 77,780 | 20,834 | **92.9** | 1,917 | 2,079 | 1,900 | 1,888 |
| MONTMUL | p1024 | 150,507 | 42,369 | **151** | 4,117 | 3,205 | 3,191 | 3,160 |
| MONTMUL | p2048 | 300,995 | 76,466 | 19,440 | 5,849 | 5,837 | **5,690** | 5,807 |
| COMPARE | secp256k1 | 271 | 104 | – | 68.0 | 71.5 | 45.7 | **45.0** |
| COMPARE | RSA-256 | 271 | 102 | – | 67.6 | 65.8 | 50.0 | **44.7** |
| COMPARE | brainpoolP512r1 | 231 | 155 | – | 65.6 | 67.9 | **34.6** | 36.9 |
| COMPARE | p1024 | 230 | 143 | – | 55.8 | 56.5 | **43.4** | 45.3 |
| COMPARE | p2048 | 194 | 137 | – | 63.2 | **54.4** | 86.7 | 73.4 |
| REDUCE | secp256k1 | 34,087 | 595 | – | 166 | **96.8** | 167 | 110 |
| REDUCE | RSA-256 | 34,173 | 473 | – | 153 | **94.8** | 145 | 98.3 |
| REDUCE | brainpoolP512r1 | 119,178 | 61,243 | – | 2,501 | **2,473** | 2,473 | 2,734 |
| REDUCE | p1024 | 232,889 | 122,385 | – | 3,676 | 3,586 | 3,562 | **3,548** |
| REDUCE | p2048 | 479,616 | 233,098 | – | 6,742 | 6,751 | 6,748 | **6,687** |
| MODMUL | secp256k1 | 109,160 | 1,251 | – | 829 | 854 | 808 | **759** |
| MODMUL | RSA-256 | 109,207 | 962 | – | 699 | 636 | **620** | 659 |
| MODMUL | brainpoolP512r1 | 351,080 | 167,715 | – | 19,348 | 19,851 | **19,328** | 19,808 |
| MODMUL | p1024 | 691,148 | 335,199 | – | **45,001** | 45,121 | 45,020 | 45,041 |
| MODMUL | p2048 | 1,401,032 | 655,368 | – | 119,407 | **117,913** | 119,384 | 117,979 |
| MODEXP | secp256k1 | 4,286,134 | 22,772 | – | 13,162 | **8,017** | 12,618 | **8,017** |
| MODEXP | RSA-256 | 4,269,558 | 23,284 | – | 13,018 | 8,868 | 13,048 | **8,030** |
| MODEXP | brainpoolP512r1 | 29,001,047 | 7,618,475 | – | 1,064,716 | **1,055,039** | 1,064,734 | 1,057,640 |
| MODEXP | p1024 | 101,943,682 | 26,449,490 | – | 3,881,127 | 3,894,616 | **3,875,181** | 3,880,918 |
| MODEXP | p2048 | 157,439,749 | 94,747,179 | – | 17,372,551 | 15,315,378 | 17,369,424 | **15,305,168** |
| EXPONENTIATION | secp256k1 | 1,056,601 | 102,661 | – | 2,475 | 2,503 | 2,284 | **2,116** |
| EXPONENTIATION | RSA-256 | 1,058,037 | 102,667 | – | 2,283 | 2,183 | 2,346 | **2,122** |
| EXPONENTIATION | brainpoolP512r1 | 7,883,846 | 2,093,887 | – | 516,147 | 528,733 | **515,913** | 528,151 |
| EXPONENTIATION | p1024 | 29,263,407 | 7,684,220 | – | **1,808,330** | 1,985,759 | 1,812,577 | 1,890,462 |
| EXPONENTIATION | p2048 | 95,288,238 | 23,911,365 | – | 6,066,565 | **6,058,749** | 6,068,535 | 6,064,998 |
| DIVIDE | secp256k1 | 66,722 | **840** | – | 2,908 | 1,195 | 2,670 | 1,251 |
| DIVIDE | RSA-256 | 67,290 | **819** | – | 3,066 | 1,209 | 2,956 | 1,208 |
| DIVIDE | brainpoolP512r1 | 242,874 | 123,053 | – | **9,414** | 9,476 | 9,442 | 9,483 |
| DIVIDE | p1024 | 500,397 | 252,973 | – | 40,743 | 40,766 | **40,683** | 40,990 |
| DIVIDE | p2048 | 1,104,286 | 548,679 | – | **56,087** | 58,006 | 56,100 | 57,842 |
| ISQRT | secp256k1 | 575,858 | **7,918** | – | 31,470 | 8,587 | 31,614 | 8,561 |
| ISQRT | RSA-256 | 575,196 | **7,926** | – | 31,440 | 8,592 | 31,564 | 8,547 |
| ISQRT | brainpoolP512r1 | 2,170,871 | 1,097,935 | – | 132,441 | 131,876 | 133,569 | **130,013** |
| ISQRT | p1024 | 4,850,515 | 2,508,059 | – | 387,142 | **368,386** | 389,775 | 375,728 |
| ISQRT | p2048 | 11,286,072 | 5,514,794 | – | **488,480** | 505,477 | 488,658 | 504,245 |
| MODMUL_R2 | secp256k1 | 19,357 | 323 | – | 179 | **154** | 199 | 215 |
| MODMUL_R2 | RSA-256 | 19,365 | 311 | – | 191 | **148** | 207 | 235 |
| MODMUL_R2 | brainpoolP512r1 | 78,910 | 20,605 | – | 2,469 | 2,402 | 2,518 | **2,162** |
| MODMUL_R2 | p1024 | 153,455 | 39,786 | – | 4,380 | **3,876** | 4,223 | 3,892 |
| MODMUL_R2 | p2048 | 247,382 | 59,805 | – | 7,833 | **7,534** | 7,834 | 7,577 |

## Variants

| Variant | Fastest in |
|:---|---:|
| `w8` | 0 of 75 cells |
| `w16` | 4 of 75 cells |
| `w32` | 4 of 35 cells |
| `w32-opt` | 9 of 75 cells |
| `w32-o64` | 17 of 75 cells |
| `w32-il` | 19 of 75 cells |
| `w32-il64` | 23 of 75 cells |

An interleaved variant (`w32-il` or `w32-il64`) is the fastest in 41 of the 75 cells, and in 23 of the 35 cells of operations 1–7, where the reference `w32` also competes. 1 cell(s) have a tie, which counts for each tied variant.

## Effect of `mul_hi()` and other ratios

Time with `MPA_MULHI` divided by time without it: the median over the pairs `w32-opt`/`w32-o64` and `w32-il`/`w32-il64` at the five moduli. Above 1, the build without `mul_hi()` is faster.

| Operations | Ratio |
|:---|---:|
| MODEXP | 1.13 |
| MONTMUL | 1.00 |
| MODMUL | 1.00 |
| MODMUL_R2 | 1.06 |
| ADD, SUBTRACT, ADDMOD, SUBTRACTMOD, COMPARE (control) | 1.01 |

MODMUL takes a median 6.7 times as long as MODMUL_R2 over the 30 configurations where both ran. At 2048 bits, `w8` modular exponentiation takes 10 times as long as the fastest optimised 32-bit variant.

## Notes

- Run with the driver's time limits disabled and the desktop stopped. With the default limits the driver stopped the eight longest exponentiations; every configuration runs in its own process, so each reset stayed with its own configuration.

## Data

Every number on this page is computed from the rows with `profile_id` = `intel-ultra7-265u` in [`mpa-results.csv`](../mpa-results.csv). Every timing sample and the raw record of each configuration are in the dataset, [10.5281/zenodo.23862619](https://doi.org/10.5281/zenodo.23862619).
