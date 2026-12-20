#!/usr/bin/env python3
"""
Generates the hydraulic conductivity (k) sensitivity study comparing
'semi_implicit' and 'full_explicit' hydro-mechanical formulations
directly inside examples/verification/semi-implicit-two-phase/sensitivity/,
along with a cross-platform Python runner (run_all.py).
"""

import copy
import json
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
BASE_JSON = BASE_DIR / "consolidation_semi_implicit.json"
OUT_DIR = BASE_DIR

K_VALUES = [5e-3, 5e-4, 1e-4, 1e-5, 1e-6, 1e-7,1e-9]
FORMULATIONS = ["semi_implicit", "full_explicit"]
CFL_MULTIPLIER = 0.20


def format_k_label(k: float) -> str:
    """Formats k in compact scientific notation (e.g., 5e-3, 1e-5)."""
    mantissa, exp = f"{k:.0e}".split("e")
    return f"{mantissa}e{int(exp)}"


def generate_cases() -> None:
    if not BASE_JSON.exists():
        raise FileNotFoundError(f"Reference file not found: '{BASE_JSON}'")

    with BASE_JSON.open("r", encoding="utf-8") as f:
        base_cfg = json.load(f)

    # Switch from fixed manual time_step to automatic critical time step scaling
    base_cfg.pop("time_step", None)
    base_cfg["critical_time_step_multiplier"] = CFL_MULTIPLIER

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    case_names = []

    for scheme in FORMULATIONS:
        for k in K_VALUES:
            # Skip full_explicit at k = 1e-7 (~300M steps)
            if scheme == "full_explicit" and k < 1e-6:
                continue

            case_name = f"{scheme}_k_{format_k_label(k)}"
            case_dir = OUT_DIR / case_name
            case_dir.mkdir(parents=True, exist_ok=True)

            cfg = copy.deepcopy(base_cfg)
            cfg["hydro_mechanical_coupling"]["type"] = scheme

            if scheme == "full_explicit":
                cfg["hydro_mechanical_coupling"].pop("pressure_projection_factor", None)
                # Cap k = 1e-6 explicit run to 0.035 s (1% window) to benchmark Steps/s
                if k <= 1e-6:
                    cfg["time"] = 0.035
                    cfg["results"]["print"] = 10
            else:
                cfg["hydro_mechanical_coupling"]["pressure_projection_factor"] = 0.0

            cfg["material"]["elastic"]["hydraulic_conductivity"] = [k, k, k]

            json_path = case_dir / f"{case_name}.json"
            with json_path.open("w", encoding="utf-8") as f:
                json.dump(cfg, f, indent=4)

            case_names.append(case_name)

    runner_path = OUT_DIR / "run_all.py"
    cases_literal = ",\n    ".join(f'"{name}"' for name in case_names)

    runner_code = f'''#!/usr/bin/env python3
"""
Auto-generated runner for the hydraulic conductivity (k) sensitivity study.
Usage: python3 run_all.py [num_threads] [--bin /path/to/MPM-Geomechanics]
"""

import argparse
import os
import re
import subprocess
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
CASE_NAMES = [
    {cases_literal},
]

SUMMARY_PATTERN = re.compile(
    r"(Time step|Crit\\. step|Status|Elapsed time|Total time|Steps/s)",
    re.IGNORECASE,
)


def find_repo_root(start: Path) -> Path:
    try:
        out = subprocess.check_output(
            ["git", "-C", str(start), "rev-parse", "--show-toplevel"],
            stderr=subprocess.DEVNULL,
            text=True,
        ).strip()
        if out:
            return Path(out)
    except (subprocess.SubprocessError, FileNotFoundError):
        pass
    return (start / "../../../..").resolve()


def find_binary(repo_root: Path, custom_bin: str | None) -> Path:
    if custom_bin:
        p = Path(custom_bin).expanduser().resolve()
        if p.is_file():
            return p
        raise FileNotFoundError(f"Binary not found at '{{p}}'")

    candidates = [
        repo_root / "build" / "CMake" / "MPM-Geomechanics",
        repo_root / "build" / "CMake" / "MPM-Geomechanics.exe",
        repo_root / "build" / "msbuild" / "x64" / "Release" / "MPM-Geomechanics.exe",
    ]
    for cand in candidates:
        if cand.is_file():
            return cand

    raise FileNotFoundError(
        "MPM-Geomechanics binary not found. Checked:\\n"
        + "\\n".join(f"  - {{c}}" for c in candidates)
        + "\\nPass it explicitly with --bin <path>."
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Run generated k-sensitivity cases.")
    parser.add_argument("threads", nargs="?", type=int, default=16, help="OpenMP threads (default: 16)")
    parser.add_argument("--bin", dest="binary", default=None, help="Explicit path to MPM-Geomechanics executable")
    args = parser.parse_args()

    repo_root = find_repo_root(SCRIPT_DIR)
    bin_path = find_binary(repo_root, args.binary)

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(args.threads)
    env["OMP_PROC_BIND"] = "true"
    env["OMP_PLACES"] = "cores"

    print(f"=== Starting k-sensitivity benchmark ({{args.threads}} OpenMP threads) ===")
    print(f"Binary: {{bin_path}}")

    failed = []
    for name in CASE_NAMES:
        case_dir = SCRIPT_DIR / name
        json_file = f"{{name}}.json"
        console_path = case_dir / "console.out"

        print(f"\\n>>> Running {{name}}...")
        with console_path.open("w", encoding="utf-8", errors="replace") as log_file:
            proc = subprocess.run(
                [str(bin_path), json_file],
                cwd=str(case_dir),
                env=env,
                stdout=log_file,
                stderr=subprocess.STDOUT,
            )

        if proc.returncode != 0:
            print(f"  [ERROR] {{name}} exited with code {{proc.returncode}} (see {{console_path}})")
            failed.append(name)

        text = console_path.read_text(encoding="utf-8", errors="ignore")
        for line in text.splitlines():
            if SUMMARY_PATTERN.search(line):
                print(f"  {{line.strip()}}")

    print("\\n=== All sensitivity runs completed ===")
    if failed:
        print(f"Failed cases ({{len(failed)}}): {{', '.join(failed)}}")
        sys.exit(1)


if __name__ == "__main__":
    main()
'''

    with runner_path.open("w", encoding="utf-8", newline="\n") as f:
        f.write(runner_code)
    runner_path.chmod(0o755)

    print(f"Generated {len(case_names)} cases in '{OUT_DIR}/' and runner '{runner_path}'.")


if __name__ == "__main__":
    generate_cases()