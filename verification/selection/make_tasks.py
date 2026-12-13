"""Build the decision table and two presentation orders from check_ope.py."""
import csv
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tower-and-anomaly"))
import check_ope as ope


def channels():
    data = ope.contacts(34)
    columns = [ope.recover(data[k]) for k in ope.COLUMNS[1:]]
    result = {}
    for name in sorted(columns[0]):
        if name.startswith("gamma["):
            h, k = name[6:-1].split(",")
            if h <= k:
                result["g" + h + k] = tuple(c[name] for c in columns)
    if len(result) != 9 or not all(isinstance(q, Fraction) for row in result.values() for q in row):
        raise ArithmeticError("Unexpected input table")
    return result


def key(label):
    return sha256(label.encode("ascii")).digest()


def tasks(rows):
    """Stable case IDs and option order, independent of Python's random module."""
    records = {}
    for target in rows:
        others = [k for k in rows if k != target]
        for given in combinations(others, 4):
            label = target + "-" + "-".join(given)
            options = [k for k in others if k not in given]
            options.sort(key=lambda k: key(label + "/" + k))
            records[label] = (target, given, options)
    return records


def subset(records):
    picked = []
    for target in sorted({v[0] for v in records.values()}):
        group = [k for k, v in records.items() if v[0] == target]
        picked.extend(sorted(group, key=key)[:2])
    return sorted(picked, key=lambda k: key("order/" + k))


def write_tasks(path, records, ids, reverse=False):
    with path.open("w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["id", "target", "known1", "known2", "known3", "known4",
                         "option1", "option2", "option3", "option4"])
        for label in ids:
            target, given, options = records[label]
            writer.writerow([label, target, *given, *(options[::-1] if reverse else options)])


if __name__ == "__main__":
    rows = channels()
    records = tasks(rows)
    ids = subset(records)
    with (HERE / "responses.csv").open("w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["channel", "H13", "H15", "H17", "H19a", "H19b"])
        writer.writerows([name, *v] for name, v in rows.items())
    write_tasks(HERE / "tasks.csv", records, records)
    write_tasks(HERE / "order1.csv", records, ids)
    write_tasks(HERE / "order2.csv", records, ids[::-1], reverse=True)
    print(f"{len(records)} decisions, {len(ids)} in each presentation order.")
