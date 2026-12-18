"""Master Python runner for all isolated experiments (--dry-run | --live | --only)."""
import argparse
import subprocess
import sys
from pathlib import Path

EXP_ROOT = Path(__file__).resolve().parent
EXPERIMENTS = sorted(p.name for p in EXP_ROOT.iterdir() if p.is_dir() and p.name.startswith("exp_"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true", help="Offline verification of all experiment folders and tables.")
    ap.add_argument("--live", action="store_true", help="Execute live analysis scripts.")
    ap.add_argument("--only", nargs="*", help="Subset of experiment folder names to run.")
    args = ap.parse_args()

    mode = "--live" if args.live else "--dry-run"
    targets = args.only if args.only else EXPERIMENTS
    for name in targets:
        run_py = EXP_ROOT / name / "run.py"
        if not run_py.exists():
            raise FileNotFoundError(f"Missing {run_py}")
        subprocess.run([sys.executable, str(run_py), mode], check=True)
    print(f"All {len(targets)} experiments passed ({mode}).")


if __name__ == "__main__":
    main()
