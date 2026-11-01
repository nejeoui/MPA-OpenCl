# Apple M2, integrated GPU

[All devices](../README.md) · campaign `6d7cf752`, fixed input volume K = 2^22 · collector output of 26 October 2026

| Property | Value |
|:---|:---|
| Vendor, architecture | Apple, Apple (iGPU) |
| OpenCL device | `Apple M2`, OpenCL 1.2 (Jan 16 2026 07:20:58), driver 1.2 1.0 |
| Device memory | 11.84 GiB |
| Run | 24 October 2026, 13:28–13:44 UTC |
| MPA-OpenCL | 485 of 485 configurations verified |
| CGBN | not run (CUDA only) |
| Time | minimum of five timed launches, host-measured launch time (see the note below) |

## Fastest verified MPA-OpenCL time per cell

Time in µs of the fastest verified variant, which is given in parentheses. Every launch processes 16,384 operands at 256 bits, 8,192 at 512, 4,096 at 1024 and 2,048 at 2048.

| Operation | secp256k1 | RSA-256 | brainpoolP512r1 | p1024 | p2048 |
|:---|---:|---:|---:|---:|---:|
| ADD | 249 (w32-il64) | 213 (w32-il) | 246 (w32-il) | 247 (w32-il) | 259 (w32-il64) |
| SUBTRACT | 249 (w32-il) | 241 (w32-il) | 248 (w32-il) | 239 (w32-il64) | 252 (w32-il) |
| ADDMOD | 233 (w32-il) | 246 (w32-o64) | 240 (w32-o64) | 246 (w32-o64) | 227 (w32-o64) |
| SUBTRACTMOD | 224 (w32-il) | 245 (w32-il) | 244 (w32-il) | 248 (w32-il) | 250 (w32-opt) |
| MUL operand scan | 260 (w32-o64) | 247 (w32-il64) | 451 (w32-il) | 339 (w32-o64) | 525 (w32-opt) |
| MUL product scan | 398 (w32-il) | 382 (w32-il64) | 603 (w32-il) | 1,091 (w32) | 689 (w32-o64) |
| MONTMUL | 250 (w32) | 237 (w32) | 298 (w32) | 407 (w32-o64) | 1,156 (w32-opt) |
| COMPARE | 222 (w32-il64) | 234 (w8) | 238 (w32-il64) | 237 (w32-il) | 238 (w32-o64) |
| REDUCE | 269 (w32-o64) | 282 (w32-o64) | 380 (w32-o64) | 499 (w32-il64) | 1,034 (w32-il64) |
| MODMUL | 1,578 (w32-opt) | 1,581 (w32-opt) | 976 (w32-il) | 1,693 (w32-il) | 33,948 (w32-opt) |
| MODEXP | 9,673 (w32-o64) | 9,651 (w32-o64) | 36,370 (w32-opt) | 132,006 (w32-o64) | 2,797,955 (w32-o64) |
| EXPONENTIATION | 10,931 (w32-il64) | 10,935 (w32-il64) | 83,475 (w32-il64) | 443,129 (w32-opt) | 1,990,000 (w32-o64) |
| DIVIDE | 763 (w16) | 900 (w32-opt) | 1,125 (w32-il) | 4,664 (w32-il64) | 33,252 (w32-il) |
| ISQRT | 5,544 (w32-opt) | 5,465 (w32-opt) | 12,269 (w32-opt) | 53,406 (w32-opt) | 314,591 (w32-opt) |
| MODMUL_R2 | 324 (w32-il64) | 308 (w32-il64) | 444 (w32-o64) | 586 (w32-o64) | 1,684 (w32-il) |

## All verified configurations

Minimum time in µs; the fastest variant of each cell is in bold. The reference `w32` kernel implements operations 1–7 only.

| Operation | Modulus | w8 | w16 | w32 | w32-opt | w32-o64 | w32-il | w32-il64 |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| ADD | secp256k1 | 478 | 350 | 253 | 301 | 295 | 255 | **249** |
| ADD | RSA-256 | 478 | 357 | 256 | 280 | 222 | **213** | 244 |
| ADD | brainpoolP512r1 | 734 | 478 | 314 | 342 | 359 | **246** | 256 |
| ADD | p1024 | 738 | 465 | 341 | 349 | 342 | **247** | 259 |
| ADD | p2048 | 756 | 471 | 344 | 346 | 330 | 259 | **259** |
| SUBTRACT | secp256k1 | 476 | 350 | 251 | 296 | 285 | **249** | 256 |
| SUBTRACT | RSA-256 | 466 | 365 | 266 | 294 | 291 | **241** | 251 |
| SUBTRACT | brainpoolP512r1 | 735 | 479 | 326 | 327 | 363 | **248** | 259 |
| SUBTRACT | p1024 | 742 | 465 | 354 | 346 | 343 | 250 | **239** |
| SUBTRACT | p2048 | 757 | 482 | 353 | 330 | 351 | **252** | 263 |
| ADDMOD | secp256k1 | 487 | 366 | 262 | 253 | 256 | **233** | 252 |
| ADDMOD | RSA-256 | 465 | 367 | 263 | 255 | **246** | 249 | 256 |
| ADDMOD | brainpoolP512r1 | 735 | 485 | 334 | 247 | **240** | 245 | 260 |
| ADDMOD | p1024 | 919 | 486 | 346 | 253 | **246** | 253 | 258 |
| ADDMOD | p2048 | 853 | 597 | 419 | 249 | **227** | 382 | 398 |
| SUBTRACTMOD | secp256k1 | 486 | 348 | 249 | 245 | 262 | **224** | 246 |
| SUBTRACTMOD | RSA-256 | 475 | 355 | 253 | 251 | 253 | **245** | 249 |
| SUBTRACTMOD | brainpoolP512r1 | 748 | 485 | 326 | 253 | 257 | **244** | 251 |
| SUBTRACTMOD | p1024 | 884 | 475 | 346 | 252 | 256 | **248** | 260 |
| SUBTRACTMOD | p2048 | 850 | 552 | 392 | **250** | 256 | 330 | 385 |
| MUL operand scan | secp256k1 | 4,196 | 1,183 | 956 | 277 | **260** | 271 | 264 |
| MUL operand scan | RSA-256 | 4,196 | 1,145 | 956 | 277 | 274 | 271 | **247** |
| MUL operand scan | brainpoolP512r1 | 11,860 | 3,133 | 1,465 | 467 | 542 | **451** | 511 |
| MUL operand scan | p1024 | 22,610 | 5,955 | 1,626 | 339 | **339** | 464 | 791 |
| MUL operand scan | p2048 | 47,090 | 11,994 | 3,200 | **525** | 531 | 684 | 617 |
| MUL product scan | secp256k1 | 2,148 | 1,799 | 651 | 665 | 685 | **398** | 399 |
| MUL product scan | RSA-256 | 2,136 | 1,799 | 640 | 651 | 669 | 398 | **382** |
| MUL product scan | brainpoolP512r1 | 7,794 | 2,214 | 1,006 | 1,685 | 1,049 | **603** | 712 |
| MUL product scan | p1024 | 14,155 | 3,946 | **1,091** | 1,164 | 1,362 | 1,141 | 1,122 |
| MUL product scan | p2048 | 29,576 | 7,552 | 2,048 | 2,056 | **689** | 952 | 1,033 |
| MONTMUL | secp256k1 | 895 | 358 | **250** | 280 | 271 | 297 | 281 |
| MONTMUL | RSA-256 | 879 | 337 | **237** | 289 | 257 | 292 | 279 |
| MONTMUL | brainpoolP512r1 | 5,106 | 452 | **298** | 341 | 338 | 325 | 453 |
| MONTMUL | p1024 | 5,486 | 3,005 | 607 | 491 | **407** | 507 | 435 |
| MONTMUL | p2048 | 41,188 | 5,039 | 1,734 | **1,156** | 1,220 | 1,325 | 1,191 |
| COMPARE | secp256k1 | 245 | 286 | – | 253 | 255 | 249 | **222** |
| COMPARE | RSA-256 | **234** | 275 | – | 239 | 238 | 254 | 237 |
| COMPARE | brainpoolP512r1 | 268 | 253 | – | 246 | 244 | 239 | **238** |
| COMPARE | p1024 | 280 | 240 | – | 239 | 239 | **237** | 238 |
| COMPARE | p2048 | 305 | 259 | – | 238 | **238** | 256 | 263 |
| REDUCE | secp256k1 | 1,852 | 912 | – | 315 | **269** | 319 | 285 |
| REDUCE | RSA-256 | 1,838 | 937 | – | 300 | **282** | 303 | 290 |
| REDUCE | brainpoolP512r1 | 2,493 | 643 | – | 398 | **380** | 399 | 409 |
| REDUCE | p1024 | 3,516 | 1,182 | – | 601 | 506 | 641 | **499** |
| REDUCE | p2048 | 17,719 | 10,893 | – | 1,956 | 1,615 | 1,935 | **1,034** |
| MODMUL | secp256k1 | 1,595 | 1,870 | – | **1,578** | 2,012 | 1,622 | 2,043 |
| MODMUL | RSA-256 | 2,330 | 1,906 | – | **1,581** | 1,614 | 1,673 | 2,046 |
| MODMUL | brainpoolP512r1 | 3,441 | 1,210 | – | 2,329 | 1,341 | **976** | 1,380 |
| MODMUL | p1024 | 14,812 | 8,505 | – | 1,710 | 2,341 | **1,693** | 2,339 |
| MODMUL | p2048 | 78,474 | 51,866 | – | **33,948** | 35,200 | 36,786 | 35,724 |
| MODEXP | secp256k1 | 84,811 | 11,947 | – | 10,260 | **9,673** | 10,411 | 9,708 |
| MODEXP | RSA-256 | 84,836 | 11,884 | – | 10,230 | **9,651** | 10,402 | 9,666 |
| MODEXP | brainpoolP512r1 | 678,664 | 48,728 | – | **36,370** | 66,963 | 38,391 | 68,871 |
| MODEXP | p1024 | 6,178,053 | 1,263,921 | – | 170,857 | **132,006** | 167,485 | 132,815 |
| MODEXP | p2048 | 29,006,824 | 14,354,120 | – | 3,038,920 | **2,797,955** | 3,056,213 | 2,986,889 |
| EXPONENTIATION | secp256k1 | 230,383 | 48,272 | – | 11,834 | 11,082 | 11,927 | **10,931** |
| EXPONENTIATION | RSA-256 | 238,674 | 48,198 | – | 11,827 | 11,080 | 11,925 | **10,935** |
| EXPONENTIATION | brainpoolP512r1 | 1,531,539 | 308,099 | – | 89,914 | 84,151 | 88,792 | **83,475** |
| EXPONENTIATION | p1024 | 4,771,177 | 2,021,705 | – | **443,129** | 466,777 | 446,255 | 493,391 |
| EXPONENTIATION | p2048 | 32,179,716 | 9,123,875 | – | 2,137,532 | **1,990,000** | 2,062,870 | 2,022,292 |
| DIVIDE | secp256k1 | 1,142 | **763** | – | 954 | 1,151 | 912 | 1,127 |
| DIVIDE | RSA-256 | 3,102 | 1,953 | – | **900** | 1,162 | 902 | 1,112 |
| DIVIDE | brainpoolP512r1 | 4,734 | 1,358 | – | 1,129 | 1,128 | **1,125** | 1,305 |
| DIVIDE | p1024 | 24,373 | 9,771 | – | 14,876 | 7,790 | 4,944 | **4,664** |
| DIVIDE | p2048 | 108,193 | 63,633 | – | 36,417 | 35,788 | **33,252** | 36,637 |
| ISQRT | secp256k1 | 16,369 | 8,335 | – | **5,544** | 7,064 | 5,655 | 7,103 |
| ISQRT | RSA-256 | 16,354 | 8,265 | – | **5,465** | 7,050 | 5,667 | 7,115 |
| ISQRT | brainpoolP512r1 | 94,912 | 15,454 | – | **12,269** | 17,312 | 15,709 | 17,364 |
| ISQRT | p1024 | 206,834 | 59,298 | – | **53,406** | 72,956 | 55,040 | 73,852 |
| ISQRT | p2048 | 869,495 | 556,848 | – | **314,591** | 353,337 | 336,965 | 323,995 |
| MODMUL_R2 | secp256k1 | 1,259 | 376 | – | 353 | 327 | 357 | **324** |
| MODMUL_R2 | RSA-256 | 1,251 | 358 | – | 344 | 318 | 361 | **308** |
| MODMUL_R2 | brainpoolP512r1 | 3,961 | 504 | – | 456 | **444** | 466 | 557 |
| MODMUL_R2 | p1024 | 6,137 | 1,981 | – | 720 | **586** | 922 | 620 |
| MODMUL_R2 | p2048 | 14,380 | 7,133 | – | 2,109 | 2,406 | **1,684** | 1,950 |

## Variants

| Variant | Fastest in |
|:---|---:|
| `w8` | 1 of 75 cells |
| `w16` | 1 of 75 cells |
| `w32` | 4 of 35 cells |
| `w32-opt` | 14 of 75 cells |
| `w32-o64` | 19 of 75 cells |
| `w32-il` | 21 of 75 cells |
| `w32-il64` | 15 of 75 cells |

An interleaved variant (`w32-il` or `w32-il64`) is the fastest in 36 of the 75 cells, and in 20 of the 35 cells of operations 1–7, where the reference `w32` also competes.

## Effect of `mul_hi()` and other ratios

Time with `MPA_MULHI` divided by time without it: the median over the pairs `w32-opt`/`w32-o64` and `w32-il`/`w32-il64` at the five moduli. Above 1, the build without `mul_hi()` is faster.

| Operations | Ratio |
|:---|---:|
| MODEXP | 1.07 |
| MONTMUL | 1.05 |
| MODMUL | 0.81 |
| MODMUL_R2 | 1.08 |
| ADD, SUBTRACT, ADDMOD, SUBTRACTMOD, COMPARE (control) | 0.99 |

MODMUL takes a median 4.6 times as long as MODMUL_R2 over the 30 configurations where both ran. At 2048 bits, `w8` modular exponentiation takes 10 times as long as the fastest optimised 32-bit variant.

## Notes

- Apple's runtime reports profiling-event times in Mach ticks, so the host-measured launch time is the primary metric; a calibrated device time is given alongside (`calibrated_device_minimum_seconds`).

## Data

Every number on this page is computed from the rows with `profile_id` = `apple-m2` in [`mpa-results.csv`](../mpa-results.csv). Every timing sample and the raw record of each configuration are in the dataset, [10.5281/zenodo.23862619](https://doi.org/10.5281/zenodo.23862619).
