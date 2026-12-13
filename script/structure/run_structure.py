r"""Run a batch with the Windows command-line executable for STRUCTURE 2.3.4.

From the project root in PowerShell:
    py .\script\structure\run_structure.py --k-min 1 --k-max 13 --replicates 100 --burnin 600000 --mcmc 1000000 --updatefreq 1000 --jobs 20

Examples (assume structure.exe is on PATH):
  Inspect the interrupted 100-replicate batch. Omit --dry-run to resume it:
    py .\script\structure\run_structure.py --resume results/structure_batches/batch_c2jjru_l --k-min 1 --k-max 13 --replicates 100 --jobs 20 --dry-run

  Quick K=5 smoke test with one run and frequent log checkpoints:
    py .\script\structure\run_structure.py --k-min 5 --k-max 5 --replicates 1 --burnin 10000 --mcmc 20000 --updatefreq 1000

  Five independent K=5 runs with the settings used in the diagnostic report:
    py .\script\structure\run_structure.py --k-min 5 --k-max 5 --replicates 5 --burnin 600000 --mcmc 1000000 --updatefreq 1000

  Check sensitivity to a longer burn-in and sampling phase at K=5:
    py .\script\structure\run_structure.py --k-min 5 --k-max 5 --replicates 5 --burnin 900000 --mcmc 2000000 --updatefreq 1000

  Run five replicates per K from 2 through 5, with two jobs at a time:
    py .\script\structure\run_structure.py --k-min 2 --k-max 5 --replicates 5 --jobs 2

--replicates sets the number of independent runs per K. --mcmc sets the number
of sampling iterations in each run. --updatefreq sets the logging interval.
"""

import argparse
import random
import re
from contextlib import contextmanager
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from functools import partial
from pathlib import Path
from tempfile import mkdtemp


PROJECT_ROOT = Path(__file__).resolve().parents[2]
INPUT_FILE = PROJECT_ROOT / "data" / "microsatellite" / "Physaria_globosa_with_all_18_markers_named.txt"
OUTPUT_ROOT = PROJECT_ROOT / "results" / "structure_batches"


def write_params(path, settings):
    with path.open("w", encoding="ascii") as stream:
        for name, value in settings.items():
            stream.write(f"#define {name} {value}\n")


@contextmanager
def batch_lock(batch_dir):
    # Windows releases the byte-range lock even if the runner is interrupted.
    import msvcrt
    with (batch_dir / ".runner.lock").open("a+b") as stream:
        stream.seek(0)
        try:
            msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, 1)
        except OSError:
            raise SystemExit(f"Another runner holds the lock for {batch_dir}")
        try:
            yield
        finally:
            stream.seek(0)
            msvcrt.locking(stream.fileno(), msvcrt.LK_UNLCK, 1)


def finished(report, name, k, seed):
    if not report.is_file():
        return False
    data = report.read_bytes()
    footer = data.partition(b"Values of parameters used in structure:")[2]
    if not re.search(rb"\[STRAT parameters\]:[^\r\n]*MISSINGPHENO=-?\d+,\s*\Z", footer):
        return False
    for key, expected in (("OUTFILE", name), ("MAXPOPS", k), ("SEED", seed), ("RANDOMIZE", 0)):
        if not re.search(rb"\b" + key.encode() + b"=" + str(expected).encode() + b",", footer):
            raise ValueError(f"{report.name}: {key} disagrees with the run plan")
    return True


def scan_batch(batch_dir, runs):
    planned = {(k, rep) for k, rep, _ in runs}
    for file in batch_dir.iterdir():
        match = re.fullmatch(r"K(\d+)_run(\d+)(?:\.log|_f)", file.name)
        if match and tuple(map(int, match.groups())) not in planned:
            raise ValueError(f"{file.name} falls outside the requested grid")
    pending = []
    partial_count = 0
    for k, rep, seed in runs:
        name = f"K{k:02d}_run{rep:02d}"
        log = batch_dir / f"{name}.log"
        report = batch_dir / f"{name}_f"
        if log.is_file():
            with log.open("rb") as stream:
                line = stream.readline(256)
                header = line.rstrip(b"\r\n")
            expected = f"K={k}  replicate={rep}  seed={seed}".encode()
            if header != expected and (line.endswith(b"\n") or not expected.startswith(header)):
                raise ValueError(f"{log.name}: header disagrees with expected seed {seed} or run ID")
        if not finished(report, name, k, seed):
            partial_count += int(log.exists() or report.exists())
            pending.append((k, rep, seed))
    return pending, partial_count


def run_structure(run, *, exe, batch_dir):
    k, replicate, seed = run
    name = f"K{k:02d}_run{replicate:02d}"
    log_path = batch_dir / f"{name}.log"
    print(f"Running K={k}, replicate {replicate} (seed {seed})", flush=True)
    command = [
        exe, "-m", "mainparams", "-e", "extraparams",
        "-K", str(k), "-D", str(seed), "-o", name,
    ]
    (batch_dir / f"{name}_f").unlink(missing_ok=True)
    with log_path.open("w", encoding="utf-8") as log:
        log.write(f"K={k}  replicate={replicate}  seed={seed}\n")
        log.flush()
        try:
            result = subprocess.run(
                command, cwd=batch_dir, stdout=log, stderr=subprocess.STDOUT
            )
        except OSError as error:
            log.write(f"Could not launch STRUCTURE: {error}\n")
            return f"{name} could not start. See {log_path}"
    if result.returncode != 0 or not finished(batch_dir / f"{name}_f", name, k, seed):
        return f"{name} failed (exit code {result.returncode}). See {log_path}"
    return None


def main():
    description, _, examples = __doc__.partition("\n\n")
    parser = argparse.ArgumentParser(
        description=description,
        epilog=examples.strip(),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--exe", default="structure.exe",
                        help="path to the CLI executable (default: search PATH)")
    parser.add_argument("--k-min", type=int, default=1)
    parser.add_argument("--k-max", type=int, default=13)
    parser.add_argument("--replicates", type=int, default=5, help="runs per K")
    parser.add_argument("--jobs", type=int, default=1,
                        help="maximum simultaneous STRUCTURE processes (default: 1)")
    parser.add_argument("--burnin", type=int, default=600_000)
    parser.add_argument("--mcmc", type=int, default=1_000_000,
                        help="MCMC iterations after burn-in per run")
    parser.add_argument("--updatefreq", type=int, default=10_000,
                        help="iterations between STRUCTURE progress updates (default: 10000)")
    parser.add_argument("--seed", type=int, default=2026,
                        help="Python seed used to generate distinct STRUCTURE seeds")
    parser.add_argument("--resume", type=Path, metavar="BATCH",
                        help="reuse batch inputs and original seed grid; specify original K bounds and replicate count")
    parser.add_argument("--dry-run", action="store_true", help="inspect a resume without writing files")
    args = parser.parse_args()
    if args.dry_run and not args.resume:
        parser.error("--dry-run requires --resume")

    if not 1 <= args.k_min <= args.k_max:
        parser.error("require 1 <= --k-min <= --k-max")
    if min(args.replicates, args.burnin, args.mcmc) < 1:
        parser.error("--replicates, --burnin, and --mcmc must be positive")
    if args.updatefreq < 1:
        parser.error("--updatefreq must be positive")
    if args.jobs < 1:
        parser.error("--jobs must be positive")

    exe = shutil.which(args.exe)
    if exe is None and not args.dry_run:
        parser.error("provide the Windows command-line executable with --exe")
    if exe:
        exe = str(Path(exe).resolve())

    if args.resume:
        batch_dir = args.resume.resolve()
        for filename in ("genotypes.txt", "mainparams", "extraparams"):
            if not (batch_dir / filename).is_file():
                parser.error(f"missing batch input: {batch_dir / filename}")
        if not re.search(r"(?m)^#define\s+RANDOMIZE\s+0\s*$",
                         (batch_dir / "extraparams").read_text()):
            parser.error("resume requires RANDOMIZE 0")
    else:
        OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)
        batch_dir = Path(mkdtemp(prefix="batch_", dir=OUTPUT_ROOT))
        prepare_batch(args, parser, batch_dir)
    print(f"Batch directory: {batch_dir}", flush=True)
    if args.dry_run:
        execute_batch(args, batch_dir, exe)
    else:
        with batch_lock(batch_dir):
            execute_batch(args, batch_dir, exe)


def prepare_batch(args, parser, batch_dir):
    if not INPUT_FILE.is_file():
        parser.error(f"input file not found: {INPUT_FILE}")
    with INPUT_FILE.open(encoding="utf-8-sig") as stream:
        loci = stream.readline().split()
        num_individuals = 0
        for line_number, line in enumerate(stream, start=2):
            fields = line.split()
            if not fields:
                continue
            if len(fields) != 3 + 2 * len(loci):
                parser.error(f"unexpected column count on input line {line_number}")
            num_individuals += 1
    if not loci or not num_individuals:
        parser.error("input must contain a marker header and genotype rows")

    # Short relative filenames avoid passing the long OneDrive path to STRUCTURE.
    shutil.copyfile(INPUT_FILE, batch_dir / "genotypes.txt")
    write_params(batch_dir / "mainparams", {
        "INFILE": "genotypes.txt",
        "OUTFILE": "result",
        "MAXPOPS": args.k_min,
        "BURNIN": args.burnin,
        "NUMREPS": args.mcmc,
        "NUMINDS": num_individuals,
        "NUMLOCI": len(loci),
        "PLOIDY": 2,
        "MISSING": -9,
        "ONEROWPERIND": 1,
        "LABEL": 1,
        "POPDATA": 1,
        "POPFLAG": 1,
        "LOCDATA": 0,
        "PHENOTYPE": 0,
        "EXTRACOLS": 0,
        "MARKERNAMES": 1,
        "RECESSIVEALLELES": 0,
        "MAPDISTANCES": 0,
        "PHASED": 0,
        "PHASEINFO": 0,
    })
    write_params(batch_dir / "extraparams", {
        "NOADMIX": 0,
        "FREQSCORR": 1,
        "FPRIORMEAN": 0.01,
        "FPRIORSD": 0.05,
        "INFERALPHA": 1,
        "ALPHA": 1.0,
        "ALPHAPROPSD": 0.025,
        "LAMBDA": 1.0,
        "USEPOPINFO": 0,
        "LOCPRIOR": 0,
        "LINKAGE": 0,
        "METROFREQ": 10,
        "COMPUTEPROB": 1,
        "RANDOMIZE": 0,
        "UPDATEFREQ": args.updatefreq,
    })


def execute_batch(args, batch_dir, exe):
    total_runs = (args.k_max - args.k_min + 1) * args.replicates
    seeds = iter(random.Random(args.seed).sample(range(1, 2**31 - 1), total_runs))

    runs = [
        (k, replicate, next(seeds))
        for k in range(args.k_min, args.k_max + 1)
        for replicate in range(1, args.replicates + 1)
    ]
    if args.resume:
        try:
            runs, incomplete = scan_batch(batch_dir, runs)
        except ValueError as error:
            raise SystemExit(str(error))
        print(f"{total_runs - len(runs)} complete, {incomplete} partial, "
              f"{len(runs) - incomplete} unstarted.")
        if runs:
            k, rep, seed = runs[0]
            print(f"First pending: K={k}, replicate {rep}, seed {seed}")
        if args.dry_run or not runs:
            return
    run_one = partial(run_structure, exe=exe, batch_dir=batch_dir)
    workers = min(args.jobs, len(runs))
    if workers == 1:
        for run in runs:
            failure = run_one(run)
            if failure:
                raise SystemExit(failure)
    else:
        print(f"Running up to {workers} STRUCTURE processes at once.", flush=True)
        # Each worker waits on a separate executable with its own output prefix.
        with ThreadPoolExecutor(max_workers=workers) as executor:
            failures = [failure for failure in executor.map(run_one, runs) if failure]
        if failures:
            raise SystemExit("\n".join(failures))

    print(f"Finished {total_runs} runs. Results: {batch_dir}")


if __name__ == "__main__":
    main()
