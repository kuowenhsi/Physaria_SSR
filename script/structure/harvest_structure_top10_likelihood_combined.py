"""Harvest the ten highest-likelihood STRUCTURE runs per K."""
from pathlib import Path
import subprocess
import sys


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[2]
    selected = (
        root / "results" / "structure_batches" / "combined_bofx_k7r_b408r7gc"
        / "Top10_Likelihood_rep"
    )
    expected = {f"K{k:02d}": 10 for k in range(1, 14)}
    counts = {}
    for path in selected.glob("*_f"):
        k = path.name.split("_")[1]
        counts[k] = counts.get(k, 0) + 1
    if counts != expected:
        raise SystemExit(f"Expected ten files per K, found {counts}")
    subprocess.run(
        [
            sys.executable, "-B",
            str(root / "tools" / "structureHarvester" / "structureHarvester.py"),
            "--dir", str(selected), "--out", str(selected / "harvester"),
            "--evanno", "--clumpp",
        ],
        check=True,
    )
