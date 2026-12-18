"""Resumable pilot pipeline: ENA run -> reads -> SPAdes assembly -> AMRFinderPlus -> delete reads.

Every step writes a marker file, so re-running the same command skips finished work.
Per-run logs:   pilot/logs/<run>.log
Per-run state:  pilot/state/<run>.json   (step -> status, timestamps, versions)
Run summary:    pilot/summary.tsv        (one row per finished run; rewritten on each call)

Usage:
    python 06_pilot_pipeline.py RUN1 [RUN2 ...]          # explicit runs
    python 06_pilot_pipeline.py --list pilot_runs.txt    # one run accession per line
    python 06_pilot_pipeline.py --status                 # show progress, no work
Add --keep-reads to retain FASTQ files after assembly (default: delete to save disk).
"""
import argparse
import datetime as dt
import glob
import json
import os
import shutil
import subprocess
import sys
import time
import threading
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PILOT = os.path.join(ROOT, "pilot")
WORK = os.path.join(PILOT, "work")
LOGS = os.path.join(PILOT, "logs")
STATE = os.path.join(PILOT, "state")
SUMMARY = os.path.join(PILOT, "summary.tsv")
THREADS = 8
MEM_GB = 12

IMG = {
    "sra": "quay.io/biocontainers/sra-tools:3.0.10--h9f5acd7_0",
    "spades": "staphb/spades:latest",
    "amr": "ncbi/amr:latest",
}
for d in (WORK, LOGS, STATE):
    os.makedirs(d, exist_ok=True)


def now():
    return dt.datetime.now().isoformat(timespec="seconds")


def log(run, msg):
    line = f"{now()} {msg}"
    with open(os.path.join(LOGS, f"{run}.log"), "a", encoding="utf-8") as f:
        f.write(line + "\n")
    print(f"[{run}] {msg}", flush=True)


def load_state(run):
    p = os.path.join(STATE, f"{run}.json")
    if os.path.exists(p):
        with open(p, encoding="utf-8") as f:
            return json.load(f)
    return {"run": run, "steps": {}}


def save_state(st):
    with open(os.path.join(STATE, f"{st['run']}.json"), "w", encoding="utf-8") as f:
        json.dump(st, f, indent=2)


def docker(image, args, run, step):
    """Run a container with the work directory mounted at /w, streaming output to the run log."""
    env = dict(os.environ, MSYS_NO_PATHCONV="1")
    cmd = ["docker", "run", "--rm", "-v", f"{WORK}:/w", "-w", "/w", IMG[image]] + args
    log(run, f"{step}: {' '.join(args)[:200]}")
    t0 = time.time()
    with open(os.path.join(LOGS, f"{run}.log"), "a", encoding="utf-8") as lf:
        p = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT, env=env)
    log(run, f"{step}: exit={p.returncode} in {time.time() - t0:.0f}s")
    return p.returncode


def step_done(st, name):
    return st["steps"].get(name, {}).get("status") == "done"


def mark(st, name, status, **extra):
    st["steps"][name] = dict(status=status, at=now(), **extra)
    save_state(st)


_DL_LOCK = threading.Lock()


def download(run, st):
    # Serialised: only one fasterq-dump at a time, and the state is re-read under the lock
    with _DL_LOCK:
        st = load_state(run)
        if step_done(st, "download"):
            return True
        return _download(run, st)


def _download(run, st):
    rd = os.path.join(WORK, run)
    os.makedirs(rd, exist_ok=True)
    rc = docker("sra", ["fasterq-dump", "-e", str(THREADS), "--split-3", "-O", f"/w/{run}", run],
                run, "download")
    fq = glob.glob(os.path.join(rd, f"{run}_1.fastq")) + glob.glob(os.path.join(rd, f"{run}.fastq"))
    if rc == 0 and fq:
        mark(st, "download", "done", files=[os.path.basename(x) for x in fq])
        return True
    mark(st, "download", "failed", returncode=rc)
    return False


def assemble(run, st):
    if step_done(st, "assemble"):
        return True
    rd = os.path.join(WORK, run)
    out = f"{run}_spades"
    stale = os.path.join(WORK, out)
    if st["steps"].get("assemble", {}).get("status") == "failed" and os.path.isdir(stale):
        shutil.rmtree(stale)  # a failed partial assembly cannot be resumed; start clean
    r1, r2 = f"/w/{run}/{run}_1.fastq", f"/w/{run}/{run}_2.fastq"
    args = ["spades.py", "--isolate", "-t", str(THREADS), "-m", str(MEM_GB), "-o", f"/w/{out}"]
    if os.path.exists(os.path.join(rd, f"{run}_2.fastq")):
        args += ["-1", r1, "-2", r2]
    else:
        args += ["-s", f"/w/{run}/{run}.fastq"]
    rc = docker("spades", args, run, "assemble")
    contigs = os.path.join(WORK, out, "contigs.fasta")
    if rc == 0 and os.path.exists(contigs):
        n = sum(1 for line in open(contigs, encoding="utf-8") if line.startswith(">"))
        mark(st, "assemble", "done", contigs=n, path=contigs)
        return True
    mark(st, "assemble", "failed", returncode=rc)
    return False


def amr(run, st):
    if step_done(st, "amrfinder"):
        return True
    contigs = f"/w/{run}_spades/contigs.fasta"
    out = f"/w/{run}_amrfinder.tsv"
    rc = docker("amr", ["amrfinder", "-n", contigs, "--organism", "Salmonella", "--plus",
                        "--threads", str(THREADS), "-o", out], run, "amrfinder")
    if rc == 0 and os.path.exists(os.path.join(WORK, f"{run}_amrfinder.tsv")):
        ver = subprocess.run(["docker", "run", "--rm", IMG["amr"], "amrfinder", "--database_version"],
                             capture_output=True, text=True, env=dict(os.environ, MSYS_NO_PATHCONV="1"))
        dbv = [l.split(":")[-1].strip() for l in ver.stdout.splitlines() if "Database version" in l]
        mark(st, "amrfinder", "done", db_version=dbv[0] if dbv else None)
        return True
    mark(st, "amrfinder", "failed", returncode=rc)
    return False


BUCKET = "hf://buckets/FatimahEmadEldin/typhi-amr-pilot/pilot"


def upload(run, st):
    """Copy this run's assembly, AMR calls, log and state to the private HF bucket.
    Local files are kept. Uses the hf CLI's existing login (no token in project files)."""
    if step_done(st, "upload"):
        return True
    files = [os.path.join(WORK, f"{run}_spades", "contigs.fasta"),
             os.path.join(WORK, f"{run}_amrfinder.tsv"),
             os.path.join(LOGS, f"{run}.log"),
             os.path.join(STATE, f"{run}.json")]
    failed = []
    for f in files:
        if not os.path.exists(f):
            failed.append(os.path.basename(f))
            continue
        dest = f"{BUCKET}/{run}/{os.path.basename(f)}"
        p = subprocess.run(["hf", "buckets", "cp", f, dest], capture_output=True, text=True)
        if p.returncode != 0:
            failed.append(os.path.basename(f))
            log(run, f"upload failed: {os.path.basename(f)}: {p.stderr.strip()[:200]}")
    if failed:
        mark(st, "upload", "failed", missing_or_failed=failed)
        return False
    mark(st, "upload", "done", bucket=BUCKET)
    log(run, "uploaded to bucket")
    return True


def cleanup(run, st, delete):
    # Nothing is deleted unless --delete-reads is given. Default keeps every file.
    if not delete or not step_done(st, "assemble") or step_done(st, "cleanup"):
        return
    rd = os.path.join(WORK, run)
    if os.path.isdir(rd):
        shutil.rmtree(rd, ignore_errors=True)
    mark(st, "cleanup", "done")
    log(run, "reads deleted (assembly and AMR kept)")


def process(run, delete, pre=None):
    if pre is not None:
        # download was started ahead of time in a background thread; wait for it
        pre.result()
    st = load_state(run)  # re-read AFTER waiting, so the saved download step is seen
    log(run, "start/resume")
    for fn in (download, assemble, amr, upload):
        if not fn(run, st):
            log(run, f"stopped at {fn.__name__}; rerun the same command to resume")
            return False
    cleanup(run, st, delete)
    log(run, "complete")
    return True


def status():
    rows = []
    for p in sorted(glob.glob(os.path.join(STATE, "*.json"))):
        st = json.load(open(p, encoding="utf-8"))
        s = {k: v.get("status") for k, v in st["steps"].items()}
        rows.append((st["run"], s.get("download", "-"), s.get("assemble", "-"),
                     s.get("amrfinder", "-"), s.get("cleanup", "-")))
    print("run\tdownload\tassemble\tamrfinder\tcleanup")
    for r in rows:
        print("\t".join(r))


def write_summary():
    lines = ["run\tcontigs\tamrfinder_db\tcompleted_at"]
    for p in sorted(glob.glob(os.path.join(STATE, "*.json"))):
        st = json.load(open(p, encoding="utf-8"))
        if st["steps"].get("amrfinder", {}).get("status") == "done":
            a = st["steps"]["assemble"]
            lines.append(f"{st['run']}\t{a.get('contigs')}\t{st['steps']['amrfinder'].get('db_version')}\t"
                         f"{st['steps']['amrfinder']['at']}")
    with open(SUMMARY, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", nargs="*")
    ap.add_argument("--list")
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--delete-reads", action="store_true",
                    help="delete FASTQ after assembly (off by default; nothing is deleted otherwise)")
    a = ap.parse_args()
    if a.status:
        status()
        return
    runs = list(a.runs)
    if a.list:
        runs += [l.strip() for l in open(a.list, encoding="utf-8") if l.strip() and not l.startswith("#")]
    if not runs:
        ap.error("give run accessions or --list")
    # Download-ahead: while run i assembles, run i+1 downloads in a background thread.
    # Download writes only to its own run folder and state file, so the two never share files.
    # Assembly and AMR stay one-at-a-time, which keeps memory and CPU use as before.
    ex = ThreadPoolExecutor(max_workers=1)
    pending = {}
    try:
        for i, r in enumerate(runs):
            if i + 1 < len(runs):
                nxt = runs[i + 1]
                if not step_done(load_state(nxt), "download") and nxt not in pending:
                    pending[nxt] = ex.submit(download, nxt, load_state(nxt))
            process(r, a.delete_reads, pre=pending.pop(r, None))
    finally:
        ex.shutdown(wait=True)
    write_summary()


if __name__ == "__main__":
    sys.exit(main())
