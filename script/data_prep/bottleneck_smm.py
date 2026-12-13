"""Test for heterozygosity excess and M-ratio deficiency under a strict stepwise mutation model.

PowerShell examples (start in the Physaria_SSR project directory)
----------------------------------------------------------------
Use a Python interpreter with NumPy installed. On this workstation:

    $python = "$HOME/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe"
    $script = "./script/data_prep/bottleneck_smm.py"

Run the three reference populations (IN_01, KY_01, KY_02) at the default
1,000,000 accepted simulations per informative locus:

    & $python $script

Try one population at lower precision, then run two selected populations
at full precision. Separate directories preserve the results of each run:

    & $python $script KY_02 --reps 10000 --seed 42 --output results/KY_02_trial
    & $python $script IN_01 KY_02 --output results/IN_01_KY_02_1M

Run every population with a genotype file, in reproducible name order:

    $inputs = "./data/microsatellite/inest_by_population"
    $pops = Get-ChildItem $inputs -File -Filter "*_INEST.txt" |
        Sort-Object Name |
        ForEach-Object { $_.BaseName -replace '_INEST$', '' }
    & $python $script @pops --reps 1000000 --output results/bottleneck_smm_all_1M

Inputs and outputs
------------------
Input paths are resolved from the script location. Each <population>_INEST.txt
starts with the individual count, locus count and missing-allele code, followed
by marker names and one row per individual (ID, then two allele sizes per locus).
microsatellite_motif.csv supplies the repeat length in base pairs for each marker.

loci.csv contains sample size in gene copies (ns), distinct alleles (ko),
observed gene diversity (He) and M-ratio (MR). Heq and MReq are equilibrium
means. sd_H and sd_M measure the spread of individual equilibrium draws.
H95 and M05 are the upper 95th and lower 5th percentiles, respectively.
Loci with fewer than two distinct alleles or fewer than two complete diploid
genotypes retain their counts and have blank statistic fields.

tests.csv gives two one-sided tests per population. Positive differences
support He excess; negative differences support MR deficiency. combined_Z
and combined_p use locus differences standardized by their equilibrium SDs.
Sr is the signed-rank sum; variance, rank_Z and rank_normal_p summarize its
normal approximation. rank_exact_p includes equal outcomes in the exact
tail. archive_tail_p uses a strict lower tail for MR, as inferred from the
archived INEst runs. Both exact tails are computed from sign assignments.

Reproducibility and runtime
---------------------------
The simulation draws theta log-uniformly from 1e-5 to 1e3 and conditions on
ns and ko. INEst reports locus-specific likelihood grids; its exact weighting
of theta is undocumented in the user manual. Fresh equilibrium estimates can
therefore differ from the archives. Increasing --reps reduces sampling noise.
To reproduce a run, retain the same inputs, population order, seed, --reps
and software versions. The seed initializes one stream for the whole run.

The script runs silently and writes both CSVs at the end. Reusing an output
directory replaces its two result files. At one million draws per locus, the
all-population run can require substantial time and memory because accepted
draws for loci sharing a sample size are held in memory together.
"""
import argparse
import csv
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/microsatellite/inest_by_population"


def observed(path, motifs):
    """Compute He across individuals and MR using the allele span in repeat units.

    A missing allele excludes the whole diploid genotype at that locus.
    Fractional repeat spans are retained, so observed MR can exceed one.
    """
    lines = path.read_text().splitlines()
    size, loci, missing = map(int, lines[0].split())
    genos = np.array([line.split()[1:] for line in lines[1+loci:] if line.strip()], int)
    genos = genos.reshape(size, loci, 2)
    for marker, pairs in zip(lines[1:1+loci], genos.transpose(1, 0, 2)):
        pairs = pairs[(pairs != missing).all(axis=1)]
        n = pairs.size
        alleles, counts = np.unique(pairs, return_counts=True)
        k = len(alleles)
        row = dict(marker=marker, ns=n, ko=k)
        if k > 1 and n > 2:
            # Remove ordered within-individual pairs from the comparison.
            row["He"] = (n*n - counts @ counts - 2 * sum(pairs[:, 0] != pairs[:, 1])) / (n*(n-2))
            row["MR"] = k / (1 + np.ptp(alleles) / motifs[marker])
        yield row


def draw(rng, n, batch, bounds):
    """Generate equilibrium samples of n gene copies under constant population size.

    bounds are base-10 logarithms of theta. Independent Poisson counts of
    upward and downward single-repeat mutations give each edge's net change.
    Simulated gene diversity is the fraction of distinct-copy pairs that differ.
    """
    # Forward ranked Kingman tree. Split a uniformly selected lineage.
    # Mutate each edge at its endpoint, at rate theta/2 in coalescent time.
    theta = 10 ** rng.uniform(*bounds, batch)
    idx = np.arange(batch)
    state = np.zeros((batch, n), int)
    birth = np.zeros((batch, n))
    time = np.zeros(batch)
    for j in range(2, n):
        time += rng.exponential(2/(j*(j-1)), batch)
        parent = rng.integers(j, size=batch)
        rate = (time-birth[idx, parent]) * theta/4
        value = state[idx, parent] + rng.poisson(rate) - rng.poisson(rate)
        state[idx, parent] = state[:, j] = value
        birth[idx, parent] = birth[:, j] = time
    time += rng.exponential(2/(n*(n-1)), batch)
    rate = (time[:, None]-birth)*theta[:, None]/4
    state += rng.poisson(rate) - rng.poisson(rate)
    state.sort(axis=1)
    changes = np.ones_like(state, bool)
    changes[:, 1:] = np.diff(state) != 0
    k = changes.sum(axis=1)
    starts = np.flatnonzero(changes)
    sizes = np.diff(starts, append=batch*n)
    squares = np.bincount(starts//n, weights=sizes**2, minlength=batch)
    return k, (n*n-squares)/(n*(n-1)), k/(1+np.ptp(state, axis=1))


def simulate(rng, n, targets, reps):
    """Keep draws with the observed allele count and assign disjoint sets to loci.

    reps counts accepted samples for each locus. More trees must be proposed
    when the target allele count is uncommon under the simulated model.
    """
    ks = list(targets)
    samples = {k: [] for k in ks}
    obtained = Counter()
    while any(obtained[k] < reps * len(targets[k]) for k in ks):
        keys, h, m = draw(rng, n, 4096, (-5, 3))
        for k in ks:
            if obtained[k] < reps * len(targets[k]):
                values = np.column_stack((h[keys == k], m[keys == k]))[:reps*len(targets[k])-obtained[k]]
                samples[k].append(values)
                obtained[k] += len(values)
    for k, batches in samples.items():
        draws = np.concatenate(batches)
        for locus, values in zip(targets[k], np.split(draws, len(targets[k]))):
            h, m = values.T
            yield locus, dict(Heq=h.mean(), sd_H=h.std(ddof=1), H95=np.quantile(h,.95),
                              MReq=m.mean(), sd_M=m.std(ddof=1), M05=np.quantile(m,.05))

def test(rows, metric, eq, sd, direction):
    """Combine locus Z scores and compute signed ranks of raw observed-minus-mean differences.

    Signed ranks omit zero differences and average tied absolute differences.
    The sign-flip distribution counts both signs for every retained rank.
    """
    delta = [r[metric]-r[eq] for r in rows]
    z = sum(d/r[sd] for d,r in zip(delta,rows))/math.sqrt(len(rows))
    magnitudes = sorted(abs(d) for d in delta if d)
    ranks = {v: 1+(i+magnitudes.index(v))/2 for i,v in enumerate(magnitudes)}
    signed = sum(math.copysign(ranks[abs(d)], d) for d in delta if d)
    var = sum(ranks[v]**2 for v in magnitudes)
    rank_z = signed/math.sqrt(var)
    dist = Counter({0:1})
    for v in magnitudes:
        after = Counter()
        for s,c in dist.items():
            after[s+ranks[v]] += c
            after[s-ranks[v]] += c
        dist = after
    def tail(value):
        return math.erfc(direction*value/math.sqrt(2))/2
    exact = sum(c for s,c in dist.items() if direction*(s-signed)>=0)/sum(dist.values())
    # Archived lower-tail permutations use a strict inequality.
    archive_tail = exact if direction == 1 else exact - dist[signed]/sum(dist.values())
    return dict(test=metric, loci=len(rows), combined_Z=z, combined_p=tail(z), Sr=signed,
                variance=var, rank_Z=rank_z, rank_normal_p=tail(rank_z), rank_exact_p=exact, archive_tail_p=archive_tail)


def save(path, rows):
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('populations', nargs='*', default=['IN_01','KY_01','KY_02'])
    parser.add_argument('--seed', type=int, default=20261204)
    parser.add_argument('--reps', type=int, default=1_000_000,
                        help='Accepted coalescent simulations per informative locus (default: %(default)s)')
    parser.add_argument('--output', type=Path, default=ROOT/'results/bottleneck_smm_python')
    args = parser.parse_args()
    motifs = {m:int(s) for m,s in csv.reader((DATA/'microsatellite_motif.csv').read_text().splitlines())}
    rows = [dict(population=p, **r) for p in args.populations
            for r in observed(DATA/f'{p}_INEST.txt', motifs)]
    groups = defaultdict(lambda: defaultdict(list))
    for r in rows:
        if 'He' in r:
            groups[r['ns']][r['ko']].append((r['population'], r['marker']))
    rng = np.random.default_rng(args.seed)
    null = dict(pair for n, ks in sorted(groups.items()) for pair in simulate(rng,n,ks,args.reps))
    for r in rows:
        if 'He' in r:
            r.update(null[r['population'],r['marker']])
    results = []
    for p in args.populations:
        pop = [r for r in rows if r['population']==p and 'He' in r]
        for spec in [('He','Heq','sd_H',1),('MR','MReq','sd_M',-1)]:
            results.append(dict(population=p, **test(pop,*spec), seed=args.seed, accepted=args.reps))
    args.output.mkdir(parents=True, exist_ok=True)
    save(args.output/'loci.csv', rows)
    save(args.output/'tests.csv', results)


if __name__ == '__main__':
    main()


