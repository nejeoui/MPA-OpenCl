# Benchmark results

These are the results of the fixed input-volume campaign (K = 2^22) behind every number in the MPA-OpenCL paper, revised version: 26 GPUs from four vendors, each running the full sweep of 485 configurations, and, on the 23 NVIDIA GPUs, the 60 matching CGBN configurations. Every output word of every launch was checked against GMP, and all 12,610 MPA-OpenCL and 1,380 CGBN configurations verified.

The files are generated from the collector output of 26 October 2026 (campaign `6d7cf752`). The raw records with every timing sample, the input fixtures and the campaign packages are in the dataset, [10.5281/zenodo.23862619](https://doi.org/10.5281/zenodo.23862619).

`6d7cf752` is the first eight hex digits of the campaign identifier, `6d7cf752a4132f7bf1935c297a717f779fa42c1838b4ad9928ffbb161918eb35`: the SHA-256 of the campaign's definition (`campaign.json` in its package, without the identifier itself), which fixes the protocol, the input volume, the seed and the hashes of the 75 fixtures, the engine sources, the device profiles and the CGBN configuration. A change to any of them would give a different identifier, and every run record carries it.

## Protocol

- **Workload.** Every launch processes n = K/b operands of b bits with K = 2^22: 16,384 operands at 256 bits, 8,192 at 512, 4,096 at 1024 and 2,048 at 2048, the same for every device, operation and implementation.
- **Inputs.** 75 fixtures, one per operation and modulus, with stored GMP results, generated from seed 88172645463325252 and checked by SHA-256 on every device.
- **Launches.** Each configuration runs in its own process: two warm-up and five timed launches. The output buffer is poisoned before each launch, and every output word is compared with GMP after it, warm-ups included.
- **Time.** The device-event interval around the kernel; the reported time is the minimum of the five timed launches, and every sample is kept. On the Apple M2 the host-measured launch time is primary (see note a).
- **Controls.** Before its sweep is accepted, each device must detect negative controls: a skipped launch and a launch with one corrupted output word.

A *configuration* is one device, operation, modulus and kernel variant. A *cell* is one operation and modulus, 75 in all. A *full sweep* is six variants on all 75 cells plus the reference `w32`, which implements operations 1–7, on 35: 485 configurations.

## Devices

| GPU | Architecture | Runtime / driver | MPA-OpenCL | CGBN |
|:---|:---|:---|---:|---:|
| [GTX 1060 3GB](devices/gtx1060-3gb.md)<sup>c</sup> | Pascal | NVIDIA 570.211.01 | 485/485 | 60/60 |
| [Tesla P40](devices/tesla-p40.md) | Pascal | NVIDIA 580.126.09 | 485/485 | 60/60 |
| [TITAN Xp](devices/titan-xp.md) | Pascal | NVIDIA 580.173.02 | 485/485 | 60/60 |
| [Tesla V100-PCIE-32GB](devices/v100-pcie-32gb.md) | Volta | NVIDIA 580.173.02 | 485/485 | 60/60 |
| [GTX 1660 SUPER](devices/gtx1660-super.md) | Turing | NVIDIA 580.178.04 | 485/485 | 60/60 |
| [RTX 2060 SUPER](devices/rtx2060-super.md) | Turing | NVIDIA 580.126.09 | 485/485 | 60/60 |
| [RTX 2070](devices/rtx2070.md) | Turing | NVIDIA 580.159.03 | 485/485 | 60/60 |
| [Quadro RTX 6000](devices/quadro-rtx6000.md) | Turing | NVIDIA 615.71.09 | 485/485 | 60/60 |
| [Quadro RTX 8000](devices/quadro-rtx8000.md) | Turing | NVIDIA 580.178.04 | 485/485 | 60/60 |
| [RTX 3060](devices/rtx3060.md) | Ampere | NVIDIA 580.159.03 | 485/485 | 60/60 |
| [RTX 3080 Ti](devices/rtx3080-ti.md) | Ampere | NVIDIA 595.71.05 | 485/485 | 60/60 |
| [RTX A2000](devices/rtx-a2000.md) | Ampere | NVIDIA 580.95.05 | 485/485 | 60/60 |
| [A40](devices/a40.md) | Ampere | NVIDIA 595.99.02 | 485/485 | 60/60 |
| [A100-SXM4-40GB](devices/a100-sxm4-40gb.md) | Ampere | NVIDIA 580.159.03 | 485/485 | 60/60 |
| [RTX 4070 Ti](devices/rtx4070-ti.md) | Ada | NVIDIA 595.71.05 | 485/485 | 60/60 |
| [H100 NVL](devices/h100-nvl.md) | Hopper | NVIDIA 615.71.09 | 485/485 | 60/60 |
| [H100 80GB HBM3](devices/h100-80gb-hbm3.md) | Hopper | NVIDIA 615.71.09 | 485/485 | 60/60 |
| [H200 NVL](devices/h200-nvl.md) | Hopper | NVIDIA 615.71.09 | 485/485 | 60/60 |
| [RTX 5080](devices/rtx5080.md) | Blackwell | NVIDIA 595.71.05 | 485/485 | 60/60 |
| [RTX 5090](devices/rtx5090.md) | Blackwell | NVIDIA 595.71.05 | 485/485 | 60/60 |
| [B200](devices/b200.md) | Blackwell | NVIDIA 580.126.09 | 485/485 | 60/60 |
| [B300 SXM6 AC](devices/b300.md) | Blackwell | NVIDIA 595.84 | 485/485 | 60/60 |
| [GB10](devices/gb10.md) | Blackwell | NVIDIA 580.173.02 | 485/485 | 60/60 |
| [Radeon RX 5700 XT](devices/amd-gfx1010.md) | RDNA1 (gfx1010) | ROCm 7.2.4 | 485/485 | – |
| [Core Ultra 7 265U](devices/intel-ultra7-265u.md)<sup>b</sup> | Xe (iGPU) | NEO 26.09.37435.12 | 485/485 | – |
| [Apple M2](devices/apple-m2.md)<sup>a</sup> | Apple (iGPU) | Apple OpenCL 1.2 | 485/485 | – |

<sup>a</sup> Apple's runtime reports profiling-event times in Mach ticks, so the host-measured launch time is the primary metric; a calibrated device time is given alongside (`calibrated_device_minimum_seconds`).  
<sup>b</sup> Run with the driver's time limits disabled and the desktop stopped. With the default limits the driver stopped the eight longest exponentiations; every configuration runs in its own process, so each reset stayed with its own configuration.  
<sup>c</sup> CGBN's CUDA 12.9 build ran through CUDA minor-version compatibility on driver 570.  

## Files

| File | Contents |
|:---|:---|
| [`campaign-status.md`](campaign-status.md) | completion per device |
| [`mpa-results.csv`](mpa-results.csv) | one row per verified MPA-OpenCL configuration (12,610) |
| [`cgbn-results.csv`](cgbn-results.csv) | one row per verified CGBN configuration (1,380) |
| [`comparisons.csv`](comparisons.csv) | one row per CGBN comparison (1,380) |
| `devices/<profile_id>.md` | one page per GPU |

In the result files, `profile_id` names the device and `key` the configuration. `modulus_id` 0–4 is secp256k1, RSA-256, brainpoolP512r1, p1024 and p2048; `items` is the number of operands per launch; `minimum_seconds`, `median_seconds`, `mean_seconds` and `maximum_seconds` summarise the five timed launches in the metric named by `timing_metric`; `checked_results` counts the results compared with GMP over all seven launches; and `ops_per_second` is `items` divided by `minimum_seconds`. In `comparisons.csv`, `best_variant` is the fastest verified MPA-OpenCL variant and `ratio_cgbn_over_mpa` is `cgbn_seconds` divided by `mpa_seconds`, above 1 when the MPA-OpenCL time is shorter.

## Summary

- **Interleaved layout.** An interleaved variant is the fastest in the majority of the 75 cells on 25 of the 26 GPUs (41 to 68 cells; 36 on the Apple M2), and in 20 to 34 of the 35 cells where `w32` also competes.
- **`mul_hi()`.** Modular exponentiation is faster without it on all 26 GPUs: median 1.82 times (1.07 to 2.10). The operations that never reach the multiply–accumulate path stay at 0.98 to 1.01.
- **MODMUL_R2.** It is a median 7.2 times faster than MODMUL (0.87 to 22.5) over 780 configurations.
- **`w8`.** At 2048 bits its modular exponentiation takes a median 43 times as long as the fastest optimised 32-bit variant (10 to 79).
- **CGBN.** MPA-OpenCL has the shorter time in 525 of the 1,380 comparisons and CGBN in 855. The ratio is above 1 at 256 bits for most operations, including modular exponentiation on every NVIDIA GPU, mixed at 512 bits and below 1 at 1024 and 2048 bits; product-scanning multiplication, MODMUL and DIVIDE are below 1 at every width. The ratios describe this workload only and do not show that either library is faster in general.

## CPUs through PoCL

The same protocol and inputs were also run through PoCL on the CPUs below, with one PoCL worker per physical core.

| Device | Runtime | Verified | Campaign |
|:---|:---|---:|:---|
| 2 × Intel Xeon X5660 | PoCL 1.8, x86-64 (12 workers) | 485/485 | `1f500ab4` |
| 2 × Intel Xeon E5-2680 v4 | PoCL 1.8, x86-64 (9 workers) | 485/485 | `9e2a2cb2` |
| AMD EPYC 7702 | PoCL 1.8, x86-64 (64 workers) | 485/485 | `e9d3196e` |
| AMD Ryzen 5 1400 | PoCL 5.0, x86-64 (4 workers) | 485/485 | `8b9f9c61` |
| AMD Ryzen 7 5800X | PoCL 5.0, x86-64 (8 workers) | 485/485 | `8af69061` |
| NVIDIA GB10 CPU (Arm) | PoCL 1.8, aarch64 (20 workers) | 485/485 | `1f500ab4` |
| Apple M2 CPU (Arm) | PoCL 1.8, aarch64 in a Linux VM (8 workers) | 485/485 | `8b20e76d` |
| Apple M3 Pro CPU (Arm) | PoCL 1.8, aarch64 in a Linux VM (12 workers) | 485/485 | `8b20e76d` |

## Reproducing

1. Install an OpenCL 1.2 runtime for the device, GMP and a C99 compiler; the CGBN comparison also needs CUDA 12.9 and the CGBN sources.
2. Verify the device: `make test` must report `0 failed`.
3. Check the 75 input fixtures of the dataset against its `SHA256SUMS`.
4. Run the campaign for the device profile (`campaign.py verify`, `prepare`, `run`). It first detects the negative controls, then runs all 485 configurations, and the 60 CGBN configurations on NVIDIA.
5. Collect: `collector.py` re-checks every record against the hashes of the sources and fixtures and against the plan, and writes `campaign-status.md` and the result files from the raw records.

`docs/REPRODUCE.md` gives the commands and expected output, and every campaign package in the dataset contains the harness. Timings vary with the device, driver and host.

## Earlier reports

The per-device reports that `GPU_Host` wrote for version 1.0.0 are kept at [v1.0.0/reports](https://github.com/nejeoui/MPA-OpenCl/tree/v1.0.0/reports). They are superseded by this campaign and should not be compared with it: their batch sizes were chosen per device, each configuration was checked on one verification launch rather than on every timed launch, and their CGBN comparison did not use identical inputs or output contracts. `GPU_Host` remains the tool for sweeping your own devices; it writes its report to the working directory.
