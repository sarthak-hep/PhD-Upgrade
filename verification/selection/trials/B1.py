import csv
from fractions import Fraction as F

def solve(rows, target):
    # Express the target as a linear combination of the five measured rows.
    matrix = [list(col) for col in zip(*rows, target)]
    for i in range(5):
        j = next(j for j in range(i, 5) if matrix[j][i])
        matrix[i], matrix[j] = matrix[j], matrix[i]
        matrix[i] = [x / matrix[i][i] for x in matrix[i]]
        for j in range(5):
            if i != j:
                matrix[j] = [x - matrix[j][i]*y for x, y in zip(matrix[j], matrix[i])]
    coefficients = [row[-1] for row in matrix]
    assert [sum(x*c for x,c in zip(col,coefficients)) for col in zip(*rows)] == target
    # Independent signed errors can all contribute in the same direction.
    return sum(map(abs, coefficients))

with open('responses.csv') as source:
    reader = csv.reader(source)
    next(reader)
    response = {k:list(map(F, data)) for k, *data in reader}

with open('cases.csv') as source, open('answer.csv', 'w', newline='') as output:
    reader = csv.reader(source)
    next(reader)
    writer = csv.writer(output, lineterminator='\n')
    writer.writerow(['id','choice'])
    for key, target, *channels in reader:
        known = [response[k] for k in channels[:4]]
        choice = min(channels[4:], key=lambda k: solve(known+[response[k]], response[target]))
        writer.writerow([key,choice])
