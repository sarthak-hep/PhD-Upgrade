import csv
from fractions import Fraction

with open("responses.csv") as f:
    rows = csv.reader(f)
    next(rows)
    responses = {key: list(map(Fraction, row)) for key,*row in rows}

def score(target, known, extra):
    basis = [responses[k] for k in known+[extra]]
    A = list(map(list, zip(*basis, responses[target])))
    for j in range(5):
        i = next(i for i in range(j,5) if A[i][j])
        A[i], A[j] = A[j], A[i]
        A[j] = [e/A[j][j] for e in A[j]]
        for i in range(5):
            if i!=j:
                A[i] = [e-A[i][j]*v for e,v in zip(A[i], A[j])]
    weights = [a[-1] for a in A]
    assert [sum(w*x for w,x in zip(weights,component)) for component in zip(*basis)] == responses[target]
    return sum(map(abs,weights))

with open("cases.csv") as f, open("answer.csv","w",newline="") as out:
    rows = csv.reader(f)
    next(rows)
    writer = csv.writer(out,lineterminator="\n")
    writer.writerow(["id","choice"])
    for key,target,*rest in rows:
        known, options = rest[:4], rest[4:]
        choice = min(options,key=lambda label:score(target,known,label))
        writer.writerow([key,choice])
