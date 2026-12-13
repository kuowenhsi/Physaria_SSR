"""Compare standalone results with the three original reports and replay their null moments."""
import csv
import re

from bottleneck_smm import DATA, ROOT, save, test


def read_table(path):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream))


def main():
    folder = ROOT/'results/bottleneck_smm_python'
    fresh = {(r['population'],r['test']): r for r in read_table(folder/'tests.csv')}
    loci = {(r['population'],r['marker']): r for r in read_table(folder/'loci.csv')}
    checks, comparisons = [], []
    for path in sorted((DATA/'bottleneck_smm').glob('*_bottleneck.txt')):
        pop = path.name.split('_bottleneck')[0]
        summary = path.read_text().split('Summary:')[1]
        table, tests = summary.split('1.  Tests')
        replay = []
        for line in table.strip().splitlines()[1:]:
            marker, *values = line.split('\t')
            row = loci[pop,marker]
            if 'Uninformative' in values[0]:
                assert int(row['ko']) == 1
                continue
            ref = dict(zip(('ns','ko','He','Heq','sd_H','MR','MReq','sd_M'),map(float,values)))
            assert all(abs(float(row[m])-ref[m]) <= .000050001 for m in ('ns','ko','He','MR')), (pop,marker)
            replay.append(dict(ref, He=float(row['He']), MR=float(row['MR'])))
            for m in ref:
                checks.append(dict(population=pop, marker=marker, statistic=m, archived=ref[m],
                                   python=float(row[m]), difference=float(row[m])-ref[m]))
        for block,spec in zip(tests.split('2. Tests'), [('He','Heq','sd_H',1),('MR','MReq','sd_M',-1)]):
            replayed = test(replay,*spec)
            values = re.findall(r':\s*\t([-\d.]+)',block.split('Assumptions:')[0])
            fields = ['combined_Z','combined_p','Sr','variance','rank_Z','rank_normal_p','archive_tail_p']
            assert len(values) == len(fields)
            for field,value in zip(fields,values):
                comparisons.append(dict(population=pop, test=spec[0], statistic=field,
                    archived=value, replay_from_archived_moments=replayed[field],
                    independent_python=fresh[pop,spec[0]][field]))
    save(folder/'locus_comparison.csv', checks)
    save(folder/'test_comparison.csv', comparisons)


if __name__ == '__main__':
    main()

