#!/usr/bin/env python3
"""
Generates the hydraulic conductivity (k) sensitivity study comparing
'semi_implicit' and 'full_explicit' hydro-mechanical formulations
inside examples/verification/semi-implicit-two-phase/sensitivity/.
"""

import copy
import json
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
BASE_JSON = BASE_DIR / "semi_implicit" / "consolidation_semi_implicit.json"
OUT_DIR = BASE_DIR / "sensitivity"

K_VALUES = [5e-3, 5e-4, 1e-4, 1e-5, 1e-6, 1e-7]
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
                cfg["hydro_mechanical_coupling"]["pressure_projection_factor"] = 1.0

            cfg["material"]["elastic"]["hydraulic_conductivity"] = [k, k, k]

            json_path = case_dir / f"{case_name}.json"
            with json_path.open("w", encoding="utf-8") as f:
                json.dump(cfg, f, indent=4)

            case_names.append(case_name)

    runner_path = OUT_DIR / "run_all.sh"
    runner_lines = [
        "#!/bin/bash",
        "set -e",
        "",
        'THREADS="${1:-16}"',
        'SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"',
        'REPO_ROOT="$(git -C "$SCRIPT_DIR" rev-parse --show-toplevel 2>/dev/null || (cd "${SCRIPT_DIR}/../../../.." && pwd))"',
        'BIN_PATH="${REPO_ROOT}/build/CMake/MPM-Geomechanics"',
        "",
        'if [ ! -f "$BIN_PATH" ]; then',
        '    echo "Error: Binary not found at $BIN_PATH"',
        "    exit 1",
        "fi",
        "",
        'export OMP_NUM_THREADS="$THREADS"',
        "export OMP_PROC_BIND=true",
        "export OMP_PLACES=cores",
        "ulimit -s unlimited",
        "",
        'echo "=== Starting k-sensitivity benchmark (${THREADS} OpenMP threads) ==="',
    ]

    for name in case_names:
        runner_lines += [
            'echo ""',
            f'echo ">>> Running {name}..."',
            f'cd "${{SCRIPT_DIR}}/{name}"',
            f'"$BIN_PATH" "{name}.json" > console.out 2>&1',
            'grep -E "Time step|Crit. step|Status|Elapsed time|Total time|Steps/s" console.out || true',
        ]

    runner_lines += [
        "",
        'echo ""',
        'echo "=== All sensitivity runs completed ==="',
    ]

    with runner_path.open("w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(runner_lines) + "\n")
    runner_path.chmod(0o755)

    print(f"Generated {len(case_names)} cases in '{OUT_DIR}/' and runner '{runner_path}'.")


if __name__ == "__main__":
    generate_cases()