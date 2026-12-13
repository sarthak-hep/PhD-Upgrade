"""Re-score the saved sessions and test the algebra in the worked examples."""
import csv
import hashlib
from fractions import Fraction as Q
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
FOLLOWUP = ROOT / 'excerpts'


def check(condition, message):
    if not condition:
        raise ValueError(message)


def followup():
    for line in (FOLLOWUP / 'plan.sha256').read_text().splitlines():
        expected, name = line.split('  ', 1)
        actual = hashlib.sha256((FOLLOWUP / name).read_bytes()).hexdigest()
        check(actual == expected, f'Changed input: {name}')
    with (FOLLOWUP / 'key.csv').open(encoding='utf-8', newline='') as f:
        key = {row['id']: row['label'] for row in csv.DictReader(f)}
    check(list(key) == [f'R{i}' for i in range(1, 7)], 'Invalid follow-up IDs')
    check(all(list(key.values()).count(x) == 2 for x in "SCU"), "Invalid follow-up labels")
    results = {}
    for arm in ('A', 'B'):
        with (FOLLOWUP / (arm+'.tsv')).open(encoding='utf-8', newline='') as f:
            records = list(csv.reader(f, delimiter='\t', quoting=csv.QUOTE_NONE))
        check([r[0] for r in records] == list(key), 'Missing or unordered response')
        for label, verdict, reason in records:
            check(verdict in ('S','C','U') and 0 < len(reason.split()) <= 60,
                  f'Invalid response in {arm} for {label}')
        results[arm] = {label: verdict for label, verdict, _ in records}
    print('Claim,reference,standard,counterexample')
    for label, ref in key.items():
        print(label, ref, results['A'][label], results['B'][label], sep=',')
    for arm, answers in results.items():
        correct = sum(answers[k] == ref for k, ref in key.items())
        print(f'{arm} matches {correct}/{len(key)}')
        for category in ('U', 'S', 'C'):
            selected = [answers[k] for k, ref in key.items() if ref == category]
            print(f'  Accepted in {category}: {selected.count("S")}/{len(selected)}')


def witnesses():
    # Read the actual observations and table of measurements seen by each reviewer.
    lines = (FOLLOWUP / 'records.txt').read_text().splitlines()
    rows = [s.split() for s in lines if s.startswith('[')]
    check(len(rows) == 4, 'R1/R2 data missing')
    check(rows[2][2:] == ['True,True', 'True,True'], 'R1')
    check(rows[0][1:] == ['[3]', 'True,True', 'False,True'], 'R2')
    table = [s.split() for s in lines if s.startswith('B') and s[1:3].isdigit()]
    A, c = zip(*[(Q(a), Q(b)) for _, a, b in table])
    check([-15*x-6*y for x,y in zip(c,A)] ==
          [1,0,Q(126,35),Q(-132,35),Q(162,35),Q(-1632,35),Q(1788,35)], 'R3')
    for u,v,q,r in [(1422,-1985,1,0),(-1998,765,0,1)]:
        x = [Q(u,35),Q(v,35),0,0,0,q,r]
        check(q+r == 1 and [sum(i*j for i,j in zip(x,t)) for t in (c,A)] == [0,1], 'R4')
    for dx,dy,expected in [(-1,-1,Q(-121,100)),(0,0,Q(-1,100))]:
        weight = Q(1,2)
        gamma = Q(-3,5) / weight
        change = Q(-1,100) - gamma*weight*(dx+dy)
        check((gamma,change) == (Q(-6,5),expected), 'R5/R6')
    print('All six follow-up witnesses passed.')


if __name__ == '__main__':
    for script in ['score.py','reference_examples.py']:
        subprocess.run([sys.executable,str(ROOT/'pilot'/script)],check=True)
    followup()
    witnesses()
    sys.stdout.flush()
    subprocess.run([sys.executable, str(ROOT/'check_operator.py')], check=True)
