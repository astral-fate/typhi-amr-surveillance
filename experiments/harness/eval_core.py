"""Shared verification, statistics, and leakage/QC guards for all experiment folders."""
import json
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
RESULTS_TABLES = REPO_ROOT / "results" / "tables"
MASTER_SUMMARY = REPO_ROOT / "results" / "summary_master.json"


def load_json(path: Path) -> dict:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def verify_required_tables(table_names: list[str]) -> list[str]:
    missing = [t for t in table_names if not (RESULTS_TABLES / t).exists()]
    return missing


def verify_experiment_folder(exp_dir: Path) -> dict:
    cfg = load_json(exp_dir / "config.json")
    metrics = load_json(exp_dir / "results" / "metrics.json")
    missing = verify_required_tables(cfg.get("required_tables", []))
    assert not missing, f"Missing required result tables in {exp_dir.name}: {missing}"
    assert metrics.get("status") == "verified", f"Unverified metrics in {exp_dir.name}"
    return {"experiment": exp_dir.name, "status": "PASS", "tables_checked": len(cfg.get("required_tables", []))}
