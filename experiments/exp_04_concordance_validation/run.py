"""Isolated experiment runner for exp_04_concordance_validation."""
import argparse
import subprocess
import sys
from pathlib import Path

EXP_DIR = Path(__file__).resolve().parent
REPO_ROOT = EXP_DIR.parents[1]
sys.path.insert(0, str(REPO_ROOT / "experiments" / "harness"))
from eval_core import load_json, verify_experiment_folder


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true", help="Verify config, required tables, and cached metrics offline.")
    ap.add_argument("--live", action="store_true", help="Re-run the underlying analysis script.")
    args = ap.parse_args()
    if args.live:
        cfg = load_json(EXP_DIR / "config.json")
        script = REPO_ROOT / cfg["live_script"]
        subprocess.run([sys.executable, str(script)], check=True)
    res = verify_experiment_folder(EXP_DIR)
    print(f"[{res['status']}] {res['experiment']} (tables checked: {res['tables_checked']})")


if __name__ == "__main__":
    main()
