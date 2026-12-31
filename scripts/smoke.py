"""Run the 21 order-128 correctness cases without recording benchmark times."""

import subprocess
from runtime import ROOT, environment, available_cpu


def main():
    env = environment()
    binary = ROOT / "build/smoke"
    if not binary.is_file():
        raise SystemExit("Build first with make build/smoke.")
    command = ["taskset", "-c", str(available_cpu()), str(binary)]
    result = subprocess.run(
        command, cwd=ROOT, env=env, text=True, stdout=subprocess.PIPE, check=True
    )
    print(result.stdout, end="")
    lines = result.stdout.splitlines()
    if lines[-1:] != ["TOTAL_PASS 21"] or sum(t.startswith("PASS ") for t in lines) != 21:
        raise SystemExit("The native test suite did not finish all 21 cases.")


if __name__ == "__main__":
    main()
