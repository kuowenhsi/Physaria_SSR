"""Run the geographic SAMOVA scan for K=2 through 6 using all 18 loci."""

import csv
import math
import re
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path
from tempfile import mkdtemp


BASE = Path(__file__).resolve().parent
INPUT = "Physaria_globosa_with_all_18_markers_named"


RUNTIME = BASE / "SAMOVA_final_20261208_142055_qge1c9e5" / "Physaria_K02_geo_all_loci"

def run(k, batch, arp_lines, names, runtime_files):
    name = f"Physaria_K{k:02d}_geo_all_loci"
    folder = Path(mkdtemp(prefix=f"pg{k}_"))
    short_input = "pg18"
    for path in runtime_files:
        shutil.copy2(path, folder / path.name)
    if (RUNTIME / "images").is_dir():
        shutil.copytree(RUNTIME / "images", folder / "images")
    shutil.copy2(BASE / f"{INPUT}.geo", folder / f"{short_input}.geo")
    (folder / f"{short_input}.arp").write_text(
        "\n".join(arp_lines).rstrip() + "\n\n\n", encoding="ascii"
    )
    settings = {
        "FILE_NAME": short_input,
        "DATATYPE": 2,
        "DISTMETAMOVA": 0,
        "GAMMAVALUE": "0.17",
        "MISSING_LEVEL": "1.0",
        "TRANSITION_WEIGHT": 1,
        "TRANSVERSION_WEIGHT": 1,
        "DELETION_WEIGHT": 1,
        "NUM_GROUPS": k,
        "NUM_INIT_CONDS": 100,
        "NO_GEO_STRUCTURE": 0,
        "SA_NUM_STEPS": 10000,
        "SA_EXP_FACTOR": "0.915811421",
        "SIMULATIONS": 0,
    }
    sar = folder / f"{name}.sar"
    sar.write_text(
        "".join(f"{key}\t{value}\n" for key, value in settings.items()),
        encoding="ascii",
    )
    console = folder / f"{name}_console.txt"
    with console.open("wb") as output:
        subprocess.run(
            [str(folder / "samova2_console.exe"), sar.name],
            cwd=folder, stdout=output, stderr=subprocess.STDOUT, check=True,
        )

    log = (folder / "SAMOVA2.log").read_text(errors="replace")
    _, separator, final = log.rpartition("Final configuration of groups")
    report_path = folder / "SAMOVA2_finaltruct_geo.res" / "SAMOVA2_finaltruct_geo.htm"
    if not separator or not report_path.is_file():
        raise RuntimeError(f"K={k} produced incomplete output. See {console}")
    report = report_path.read_text(errors="replace")
    if not re.search(r"Number of usable loci for distance computation\s*:\s*18\b", report):
        raise RuntimeError(f"K={k} did not use all 18 loci. See {report_path}")
    groups = [
        [int(index) for index in members.split()]
        for members in re.findall(r"Group \d+\t\d+\t([\d ]+)", final)
    ]
    if len(groups) != k or sorted(n for group in groups for n in group) != list(range(len(names))):
        raise RuntimeError(f"K={k} returned unexpected population assignments.")
    fct = float(final.split()[-1])
    amova_fct = re.search(r"(?m)^\s+FCT\s*:\s*(-?[0-9.]+)", report)
    if not amova_fct or not math.isclose(fct, float(amova_fct[1]), abs_tol=0.0000051):
        raise RuntimeError(f"K={k} returned inconsistent FCT values.")
    shutil.move(str(folder), batch / name)
    membership = " | ".join(" ".join(names[n] for n in group) for group in groups)
    print(f"K={k} complete. FCT={fct:.6f}", flush=True)
    return k, f"{fct:.6f}", sum(len(group) == 1 for group in groups), membership, name


def main():
    arp = (BASE / f"{INPUT}.arp").read_text(encoding="ascii")
    names = re.findall(r'^SampleName="([^"]+)"$', arp, re.MULTILINE)
    geo = (BASE / f"{INPUT}.geo").read_text(encoding="ascii")
    geo_names = [row.split("\t")[1].strip('"') for row in geo.splitlines()]
    if names != geo_names or len(set(names)) != 14 or set(names) & {"TR_01", "TR_02", "EX_01"}:
        raise ValueError("Expected the 14 matching populations in the filtered ARP and GEO files.")
    if re.search(r"(?im)^\s*\[\[Structure\]\]", arp):
        raise ValueError("SAMOVA requires an ARP input without a predefined genetic structure.")

    # Match the genotype whitespace used in the successful runs.
    genotype = re.compile(r"^\s*(?:\w+_\d+_\d+\s+1\s+)?[0-9?]+\s")
    arp_lines = [
        re.sub(r" +", "\t", line) if genotype.match(line) else line
        for line in arp.splitlines()
    ]
    runtime_files = [
        path for path in RUNTIME.iterdir()
        if path.is_file() and path.suffix.lower() in {".exe", ".dll", ".bpl"}
    ]
    for exe in ("samova2_console.exe", "arlecore35_first.exe", "arlecore35_final.exe"):
        if not (RUNTIME / exe).is_file():
            raise FileNotFoundError(RUNTIME / exe)
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    batch = Path(mkdtemp(prefix=f"SAMOVA_final_{timestamp}_", dir=BASE))
    print(f"Results directory: {batch}", flush=True)
    with ThreadPoolExecutor(max_workers=3) as pool:
        results = list(pool.map(lambda k: run(k, batch, arp_lines, names, runtime_files), range(2, 7)))
    summary = batch / "Physaria_geo_all_loci_summary.csv"
    with summary.open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(["K", "FCT", "Singleton_groups", "Population_groups", "Run_folder"])
        writer.writerows(results)
    print(f"Summary: {summary}")


if __name__ == "__main__":
    main()
