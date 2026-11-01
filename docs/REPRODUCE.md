# Reproducing the results of the MPA-OpenCL paper

This guide reproduces the results of the paper *MPA-OpenCL: A Differentially Verified
Multiple-Precision Arithmetic Library for Heterogeneous Devices* in two ways:

- **on your own OpenCL GPU or CPU** (steps 1 to 5): one command runs the campaign of the paper, the
  same 485 configurations on the same 75 input files, on the device of your host;
- **without the hardware** (last section): the archived runs of the 26 GPUs regenerate the paper's
  counts, ratios and tables.

It uses two folders:

- `MPA-OpenCl/`, this repository at version 1.0.1:

  ```sh
  git clone --branch v1.0.1 https://github.com/nejeoui/MPA-OpenCl
  ```

- `data/`, every file of the data record of the paper, [10.5281/zenodo.23862619](https://doi.org/10.5281/zenodo.23862619). Zenodo keeps
  no subfolders, so its 56 files sit side by side in `data/`.

Each group of commands below runs in the folder named before it.

## 1. Install

Debian or Ubuntu:

```sh
sudo apt install build-essential ocl-icd-opencl-dev libgmp-dev libssl-dev python3
sudo apt install pocl-opencl-icd        # for a CPU device
```

For a GPU, also install the vendor's OpenCL runtime (the NVIDIA driver, ROCm or the Intel compute
runtime). On macOS, install the command-line developer tools (`xcode-select --install`) and
`brew install gmp openssl@3`.

## 2. Verify the device

In `MPA-OpenCl/`:

```sh
make test
```

This builds and runs the correctness suite (`mpa_test`), which compares every output word with GMP
for the 485 configurations of the device. It must end with
`35 kernel builds, 298470 cases checked, 0 failed`.

The output names the device it tests near the top, for example `device : [GPU] Apple M2`. `mpa_test`
prefers a GPU but falls back to any other OpenCL device, such as a CPU through PoCL; to require the
GPU, run `MPA_DEVICE_TYPE=gpu make test`, which stops instead of falling back.

## 3. Check the record and its inputs

In `data/`:

```sh
shasum -a 256 -c SHA256SUMS            # every file of the record
mkdir -p work
cd work
tar -xzf ../mpa-k22-dataset.tar.gz
```

then, in `data/work/mpa-k22-dataset/`:

```sh
shasum -a 256 -c SHA256SUMS            # the 75 input fixtures
```

Every line must end with `OK` (on Linux, `sha256sum -c` is the same check). The `README.md` of
`mpa-k22-dataset/` gives the commands that build the fixture generator and regenerate any of the 75
fixtures from the seed, byte for byte.

## 4. Run the campaign on your GPU or CPU

In `data/work/`:

```sh
tar -xzf ../fixed-volume-fleet26-k22.tar.gz        # for --gpu
tar -xzf ../fixed-volume-cpu-k22.tar.gz            # for --cpu
tar -xzf ../paper-analysis.tar.gz
python3 tools/run_k22.py --gpu --output my-run     # or --cpu
```

`run_k22.py` (the same file as `MPA-OpenCl/tools/run_k22.py`) copies the engine of the campaign package
to `local-gpu/` (or `local-cpu/`), adds a profile that names the device of the host, builds it, and runs
the same 485 configurations on the same 75 input files. The run first detects its negative controls (a
kernel that writes nothing and one that corrupts its output, before and during timing), then makes two
warm-up and five timed launches per configuration, compares every output word with GMP and keeps every
timing sample. It then checks the input files against the campaign's 75 SHA-256 hashes. The packages
themselves are not changed. The last line must read:

```
run_k22: inputs identical to the campaign's 75 fixtures: 75/75; negative controls detected: True; configurations verified: 485 of 485; results in ...
```

Options: `--opencl-index N` selects one device when the host has several (the tool lists them);
`--resume` continues an interrupted run in the same output folder; `--timeout S` limits each
configuration (default 14,400 s); `--package DIR` names the package folder if it is not in the current
folder.

Typical run times, from the archived runs of the paper (the sum of the configurations' run times, build
excluded):

| Device | Minutes |
|---|---|
| NVIDIA GPUs, MPA-OpenCL and CGBN | 11 to 35 (median 20) |
| Apple M2 GPU | 16 |
| AMD Radeon RX 5700 XT | 20 |
| Intel Core Ultra 7 265U graphics | 117 |
| CPUs through PoCL | 11 (AMD EPYC 7702) to 95 (AMD Ryzen 5 1400) |

## 5. Read the results

In `data/work/my-run/`: `report.md` and `mpa-results.csv` give the outcome and times of each
configuration, and `timings.csv` every timing sample. Every configuration must be `verified`. For a GPU
of the paper, its page in `MPA-OpenCl/reports/` gives the archived times; for any device, timings vary
with the device, the driver and the host.

## Without the hardware: regenerate the paper's results

In `data/` (about 8 GB of free disk; the commands take about a minute after the download):

```sh
shasum -a 256 -c SHA256SUMS            # every file of the record
mkdir -p work
cd work
tar -xzf ../fixed-volume-fleet26-k22.tar.gz
tar -xzf ../paper-analysis.tar.gz
cd fixed-volume-fleet26-k22
python3 campaign.py verify             # checks the release
cd ..
mkdir -p runs
for f in ../fixed-volume-fleet26-k22--*.tar.gz; do tar -xzf "$f" -C runs; done
python3 tools/local_registry.py fixed-volume-fleet26-k22/registry.json runs registry-local.json
cd fixed-volume-fleet26-k22
python3 collector.py --registry ../registry-local.json --output ../collected
cd ..
python3 paper/tools/paper_numbers.py collected registry-local.json numbers
diff -r -I '^% Generated by' numbers paper/generated     # prints nothing: identical
python3 tools/make_public_reports.py collected registry-local.json numbers/numbers.json \
  reports --only-26-gpus
```

The collector re-checks every archived record against the hashes of the engine sources and fixtures and
against the plan. Its output in `data/work/collected/` equals the archived
`fixed-volume-fleet26-k22-collector.tar.gz` except for the paths where it read each raw file;
`data/work/numbers/` equals `data/work/paper/generated/` (the paper's counts, ratios and Tables 6 and 7)
except for the first comment line of each table; and `data/work/reports/` equals `MPA-OpenCl/reports/`.

## Notes

- **CGBN.** The comparison with CGBN runs only through the device profiles of the campaign package, on
  the 23 NVIDIA GPUs of the paper, with CUDA 12.9: `campaign.py prepare` and `run` in
  `data/work/fixed-volume-fleet26-k22/`, as its `LAUNCH_GUIDE.md` describes.
- **Display GPUs.** On a GPU that drives a display, a driver watchdog can stop the longest kernels; a
  GPU without a display, or with the watchdog disabled, avoids it.
- **Containers.** Docker with the NVIDIA container toolkit, and cloud GPU containers such as vast.ai,
  mount the driver's OpenCL library without registering it with the OpenCL loader. If
  `MPA_DEVICE_TYPE=gpu make test` finds no GPU, or `run_k22.py --gpu` lists none, register it:

  ```sh
  sudo mkdir -p /etc/OpenCL/vendors
  echo libnvidia-opencl.so.1 | sudo tee /etc/OpenCL/vendors/nvidia.icd
  ```
- **Apple GPUs.** Their OpenCL runtime reports event times in Mach ticks, so `run_k22.py` times them on
  the host clock, as the campaign did for the Apple M2.
