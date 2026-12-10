#!/usr/bin/env python3
import os
import sys
import subprocess

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, "..", "..", ".."))

bin_name = "MPM-Geomechanics.exe" if os.name == "nt" else "MPM-Geomechanics"
BIN = os.path.join(REPO_ROOT, "build", "msbuild","x64", "Release", bin_name)

if not os.path.isfile(BIN):
    sys.exit(f"Error: Simulator binary not found at: {BIN}")

cases = {
    "explicit": "consolidation_explicit.json",
    "semi_implicit": "consolidation_semi_implicit.json",
    "undrained_explicit": "undrained_explicit.json",
    "undrained_semi_implicit": "undrained_semi_implicit.json",
}

for folder, json_file in cases.items():
    case_dir = os.path.join(SCRIPT_DIR, folder)
    json_path = os.path.join(case_dir, json_file)

    if not os.path.isfile(json_path):
        print(f"[SKIP] Input file not found: {json_path}", flush=True)
        continue

    print(f"Running {folder}...", flush=True)
    subprocess.run([BIN, json_path], cwd=case_dir, check=False)