"""Prepare and collect population-wise SMM bottleneck runs in the INEst 2 GUI."""

import argparse
import csv
import re
import subprocess
from pathlib import Path


PROJECT = Path(__file__).resolve().parents[2]
INPUTS = PROJECT / "data/microsatellite/inest_by_population"
DEFAULT_EXE = Path.home() / "Downloads/INEST_2/INEST2.exe"
EXCLUDED = {"EX_01", "EX_02", "EX_03"}
SUFFIX = "_INEST.txt"


def read_motifs(path):
    motifs = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for marker, step in csv.reader(handle):
            if marker in motifs or int(step) < 1:
                raise ValueError(f"Invalid or duplicate repeat step for {marker}")
            motifs[marker] = int(step)
    return motifs


def read_inputs(folder, motifs):
    for path in sorted(folder.glob(f"*{SUFFIX}")):
        population = path.name.removesuffix(SUFFIX)
        if population in EXCLUDED:
            continue
        lines = [line.split() for line in path.read_text(encoding="utf-8-sig").splitlines()
                 if line.strip()]
        n, loci, missing = map(int, lines[0])
        marker_rows = lines[1:loci + 1]
        genotypes = lines[loci + 1:]
        if (missing != 0 or len(marker_rows) != loci or len(genotypes) != n
                or any(len(row) != 1 for row in marker_rows)
                or any(len(row) != 1 + 2 * loci for row in genotypes)):
            raise ValueError(f"Unexpected INEst input layout in {path}")
        marker_steps = [(row[0], motifs[row[0]]) for row in marker_rows]
        yield population, path, n, marker_steps


def validate_log(log, simulations, marker_steps):
    if len(re.findall(r"(?m)^\s*Summary:\s*$", log)) != 1:
        raise ValueError("Copy the output from exactly one completed run.")
    if not re.search(r"(?im)^\s*\+Mutation model:\s*smm\s*$", log):
        raise ValueError("The copied run does not report SMM.")
    if not re.search(rf"(?m)^\s*\+Number of coalescent simulations:\s*{simulations}\s*$", log):
        raise ValueError(f"The copied run does not report {simulations:,} simulations.")
    if "[The analysis run-time:" not in log:
        raise ValueError("The copied run is missing its completion line.")
    summary = re.split(r"(?m)^\s*Summary:\s*$", log)[1]
    summary = re.split(r"(?m)^\s*1\.", summary, maxsplit=1)[0]
    observed = [line.split("\t")[0].strip() for line in summary.splitlines() if "\t" in line]
    expected = [marker for marker, _ in marker_steps]
    if observed[-len(expected):] != expected:
        raise ValueError("The copied summary does not list the input markers in order.")


def collect_runs(plan, executable, output, simulations):
    import tkinter as tk

    if not executable.is_file():
        raise FileNotFoundError(executable)
    output.mkdir(parents=True, exist_ok=True)
    clipboard = tk.Tk()
    clipboard.withdraw()
    try:
        subprocess.Popen([str(executable)], cwd=executable.parent)
        for population, path, _, marker_steps in plan:
            result = output / f"{population}_bottleneck.txt"
            if result.exists():
                validate_log(result.read_text(encoding="utf-8"), simulations, marker_steps)
                print(f"Skipping existing result: {result.name}")
                continue
            print(f"\nLoad {path}")
            print("Open Miscellanea > Bottleneck test. Select Step-wise Mutation Model (SMM).")
            print("Under Options > Set mofitf lengths, enter these lengths in row order:")
            print("  " + ", ".join(f"{marker}={step}" for marker, step in marker_steps))
            print(f"Set Number of coalescent simulations to {simulations}, then click Start.")
            print("When it finishes, select and copy the full output for this run.")
            while True:
                choice = input("Press Enter to save the clipboard, or type q to stop: ")
                if choice.strip().lower() == "q":
                    return
                try:
                    log = clipboard.clipboard_get()
                    validate_log(log, simulations, marker_steps)
                except (tk.TclError, ValueError) as error:
                    print(f"{error} Copy the complete output and try again.")
                    continue
                with result.open("x", encoding="utf-8") as handle:
                    handle.write(log.rstrip() + "\n")
                print(f"Saved {result}")
                break
    finally:
        clipboard.destroy()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=DEFAULT_EXE)
    parser.add_argument("--input-dir", type=Path, default=INPUTS)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--simulations", type=int, default=10_000)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    if args.simulations < 1:
        parser.error("--simulations must be positive")
    folder = args.input_dir.resolve()
    motifs = read_motifs(folder / "microsatellite_motif.csv")
    plan = list(read_inputs(folder, motifs))
    if not plan:
        parser.error(f"No eligible population inputs in {folder}")
    print(f"{len(plan)} populations, SMM, {args.simulations:,} simulations per population")
    for population, _, n, steps in plan:
        print(f"{population}: {n} individuals, " + " ".join(f"{m}:{s}" for m, s in steps))
    if not args.dry_run:
        output = args.output_dir or folder / "bottleneck_smm"
        collect_runs(plan, args.exe.resolve(), output, args.simulations)


if __name__ == "__main__":
    main()
