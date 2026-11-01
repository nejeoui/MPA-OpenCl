#!/usr/bin/env python3
"""Run the K = 2^22 campaign on the OpenCL GPU or CPU of this host, with the campaign's inputs and checks.

usage: run_k22.py (--gpu | --cpu) --output RUN_DIR [--package DIR] [--opencl-index N] [--timeout S] [--resume]

A campaign package runs only on the devices it was prepared for, since each of its profiles names
its device. This tool runs the same engine on the device of this host instead. It copies the engine
of a package (fixed-volume-fleet26-k22 for --gpu, fixed-volume-cpu-k22 for --cpu, both in the
current folder unless --package says otherwise) to local-gpu/ or local-cpu/, adds a profile that
names the local device, builds it, and runs the campaign's runner: the same 485 configurations, the
same 75 input fixtures, two warm-up and five timed launches per configuration, and every output
word compared with GMP. The package itself is left unchanged. For --gpu, the copy of pilot.py takes
the rule of the CPU campaigns, which time every Apple device on the host clock rather than the
Apple M2 alone; the result is checked byte for byte against the CPU campaigns' pilot.py. After the
run, the fixtures are checked against the campaign's 75 SHA-256 hashes. RUN_DIR then holds
report.md, mpa-results.csv and timings.csv. --resume continues an interrupted run in the same
RUN_DIR with the same build.
"""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

VOLUME_BITS = 2 ** 22
SEED = 88172645463325252
PACKAGES = {'gpu': 'fixed-volume-fleet26-k22', 'cpu': 'fixed-volume-cpu-k22'}
CPU_PILOT_SHA256 = '3439febeadf33ae7ab8e7ddf7a453fab395790a6b00fe71fefe9bb49ccffa8c5'
APPLE_RULE = [   # the only lines in which the CPU campaigns' pilot.py differs from the GPU campaign's
    ('    if profile == "apple-m2":', '    if e.profile_config(profile)["vendor"] == "Apple":'),
    ('    expected_metric = "host_seconds" if plan["profile_id"] == "apple-m2" else "device_seconds"',
     '    apple = e.profile_config(plan["profile_id"])["vendor"] == "Apple"\n'
     '    expected_metric = "host_seconds" if apple else "device_seconds"'),
    ('        e.need(plan["profile_id"] == "apple-m2" and isinstance(plan["apple_calibration_sha256"], str) and',
     '        e.need(apple and isinstance(plan["apple_calibration_sha256"], str) and'),
    ('    e.need(plan["profile_id"] == "apple-m2", "Apple calibration applies only to Apple M2")',
     '    e.need(e.profile_config(plan["profile_id"])["vendor"] == "Apple", '
     '"Apple calibration applies only to Apple devices")'),
]
VENDORS = [('Apple', 'Apple'), ('NVIDIA', 'NVIDIA'), ('Advanced Micro Devices', 'AMD'), ('AuthenticAMD', 'AMD'),
           ('AMD', 'AMD'), ('Intel', 'Intel'), ('GenuineIntel', 'Intel'), ('ARM', 'Arm')]


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def stop(message):
    sys.exit('run_k22: ' + message)


def vendor(device):
    for text in (device.get('platform_vendor', ''), device.get('vendor', '')):
        for key, name in VENDORS:
            if key.lower() in text.lower():
                return name
    return device.get('vendor') or 'unknown'


def set_profile(engine, profile_id, device):
    """profiles.json of the copy, with one profile that names the local device (or a placeholder)."""
    path = engine / 'profiles.json'
    data = json.loads(path.read_text())
    name = device['name'] if device else 'device not selected yet'
    data['devices'] = [p for p in data['devices'] if p['id'] != profile_id] + [{
        'number': 0, 'id': profile_id, 'name': name, 'names': [name],
        'vendor': vendor(device) if device else 'unknown', 'mode': 'opencl', 'cuda_arch': None,
        'historical_cells': 0, 'historical_status': 'run on the local device by run_k22.py',
        'expected_mpa_cells': 485, 'expected_cgbn_cells': 0, 'recommended_cuda': None}]
    path.write_text(json.dumps(data, indent=1) + '\n')


def build(engine, profile_id, log):
    with open(log, 'a') as out:
        code = subprocess.call(['make', '-C', str(engine), 'PROFILE=' + profile_id, 'MODE=opencl'],
                               stdout=out, stderr=subprocess.STDOUT)
    if code:
        stop(f'the build failed; see {log}')


def devices(engine):
    result = subprocess.run([str(engine / 'build' / 'opencl_runner'), '--list'], capture_output=True, text=True)
    if result.returncode:
        stop('OpenCL device discovery failed: ' + result.stderr.strip())
    return json.loads(result.stdout)['devices']


def prepare(kind, package, local, index):
    """Copy, adapt and build the engine for the local device; return the selected device."""
    engine = local / 'engine'
    if local.exists():
        shutil.rmtree(local)
    shutil.copytree(package / 'engine', engine, ignore=shutil.ignore_patterns('build', '__pycache__', '*.pyc'))
    if kind == 'gpu':
        pilot = engine / 'pilot.py'
        text = pilot.read_text()
        for old, new in APPLE_RULE:
            if text.count(old) != 1:
                stop('pilot.py of the package is not the GPU campaign\'s')
            text = text.replace(old, new)
        pilot.write_text(text)
        if sha256(pilot) != CPU_PILOT_SHA256:
            stop('the adapted pilot.py differs from the CPU campaigns\' pilot.py')
    profile_id = 'local-' + kind
    log = local / 'build.log'
    set_profile(engine, profile_id, None)
    build(engine, profile_id, log)
    found = devices(engine)
    chosen = [d for d in found if index is None or d.get('index') == index]
    if len(chosen) != 1:
        listing = '\n'.join(f"  --opencl-index {d.get('index')}: {d.get('name')} ({d.get('platform_name')})"
                            for d in found) or '  none'
        stop(f'{"no" if not chosen else "more than one"} OpenCL {kind.upper()} device to choose from; '
             f'pass one of:\n{listing}')
    set_profile(engine, profile_id, chosen[0])
    build(engine, profile_id, log)
    (local / 'device.json').write_text(json.dumps(chosen[0], indent=1) + '\n')
    return chosen[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    kind = parser.add_mutually_exclusive_group(required=True)
    kind.add_argument('--gpu', action='store_const', const='gpu', dest='kind', help='the OpenCL GPU of this host')
    kind.add_argument('--cpu', action='store_const', const='cpu', dest='kind', help='the OpenCL CPU of this host (PoCL)')
    parser.add_argument('--output', required=True, help='new folder for the results')
    parser.add_argument('--package', help='campaign package folder (default: %s or %s)' % tuple(PACKAGES.values()))
    parser.add_argument('--opencl-index', type=int, help='device index, when the host has several devices')
    parser.add_argument('--timeout', type=float, default=14400, help='per configuration, in seconds')
    parser.add_argument('--resume', action='store_true', help='continue an interrupted run')
    args = parser.parse_args()

    package = Path(args.package or PACKAGES[args.kind]).resolve()
    if not (package / 'campaign.py').is_file():
        stop(f'{package} is not a campaign package; extract {PACKAGES[args.kind]}.tar.gz first')
    subprocess.run([sys.executable, 'campaign.py', 'verify'], cwd=package, check=True)
    campaign = json.loads((package / 'campaign.json').read_text())
    output = Path(args.output).resolve()
    if output.exists() and not args.resume:
        stop(f'{output} exists; choose a new folder, or pass --resume to continue that run')
    local = Path('local-' + args.kind).resolve()
    if args.resume:
        device = json.loads((local / 'device.json').read_text())
    else:
        device = prepare(args.kind, package, local, args.opencl_index)
    print(f"run_k22: {device['name']} ({device.get('platform_name')}), OpenCL index {device.get('index')}", flush=True)
    command = [sys.executable, str(local / 'engine' / 'pilot.py'), 'run', '--profile', 'local-' + args.kind,
               '--volume-bits', str(VOLUME_BITS), '--seed', str(SEED), '--output', str(output),
               '--timeout', str(args.timeout), '--opencl-index', str(device.get('index'))]
    code = subprocess.call(command + (['--resume'] if args.resume else []),
                           env={**os.environ, 'PYTHONDONTWRITEBYTECODE': '1'})

    ledger = json.loads((output / 'datasets.json').read_text()) if (output / 'datasets.json').exists() else {}
    expected = campaign['fixture_sha256']
    same = sum(ledger.get(k) == v for k, v in expected.items())
    summary = json.loads((output / 'pilot-summary.json').read_text()) if (output / 'pilot-summary.json').exists() else {}
    print(f'run_k22: inputs identical to the campaign\'s 75 fixtures: {same}/75; negative controls detected: '
          f'{summary.get("qualification_passed", "?")}; configurations verified: '
          f'{summary.get("verified", {}).get("opencl", "?")} of 485; results in {output / "report.md"} '
          f'and {output / "mpa-results.csv"}')
    return code if same == len(expected) else 1


if __name__ == '__main__':
    sys.exit(main())
