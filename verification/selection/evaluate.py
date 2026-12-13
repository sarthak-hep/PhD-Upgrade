"""Score the fixed development runs or new channel choices. Python 3.9+."""
import argparse
import csv
import json
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from io import StringIO
from itertools import combinations
from pathlib import Path
from statistics import median

from make_tasks import HERE, channels, subset, tasks


def require(test, message):
    if not test:
        raise ValueError(message)


def read_table(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.reader(f))


def validate(rows, records, ids):
    for line in (HERE / "trials/manifest.sha256").read_text().splitlines():
        expected, name = line.split("  ")
        require(sha256((HERE / name).read_bytes()).hexdigest() == expected,
                f"Checksum failed for {name}")
    table = read_table(HERE / "responses.csv")
    require(table[1:] == [[name, *map(str, row)] for name, row in rows.items()],
            "Response table changed")
    for name, labels in [("tasks", list(records)), ("order1", ids), ("order2", ids[::-1])]:
        data = read_table(HERE / (name + ".csv"))[1:]
        expected = []
        for k in labels:
            target, given, options = records[k]
            expected.append([k, target, *given, *(options[::-1] if name == "order2" else options)])
        require(data == expected, f"Changes in {name}")


def multipliers(rows, records):
    """Cramer's rule for w S = t. All determinants use exact fractions."""
    @lru_cache(None)
    def det(labels):
        n = len(labels)
        if not n:
            return Q(1)
        return sum((-1)**(i+n-1) * rows[k][n-1] * det(labels[:i] + labels[i+1:])
                   for i, k in enumerate(labels))

    for keys in combinations(rows, 5):
        require(det(keys) != 0, f"Dependent channels {keys}")
    result = {}
    for label, (target, known, options) in records.items():
        costs = {}
        for option in options:
            inputs = (*known, option)
            denom = det(inputs)
            weights = [det(inputs[:i] + (target,) + inputs[i+1:]) / denom for i in range(5)]
            for j in range(5):
                reproduced = sum(w * rows[k][j] for w, k in zip(weights, inputs))
                require(reproduced == rows[target][j], f"Reconstruction failed for {label}")
            # Errors with the signs of the weights attain this bound.
            costs[option] = sum(map(abs, weights))
        result[label] = costs
    return result


def load_choices(path, records, ids):
    data = read_table(path)
    require(data and data[0] == ["id", "choice"], f"Expected id,choice in {path}")
    answers = {}
    for line in data[1:]:
        require(len(line) == 2, f"Malformed line {line}")
        label, choice = line
        require(label in records and label not in answers, f"Unknown or repeated ID {label}")
        require(choice in records[label][2], f"Invalid option {choice} for {label}")
        answers[label] = choice
    require(set(answers) in (set(ids), set(records)), "Submit the entire 18- or 630-case set")
    return answers


def report(name, answers, costs):
    ratios = {k: costs[k][answer] / min(costs[k].values()) for k, answer in answers.items()}
    hits = sum(v == 1 for v in ratios.values())
    print(f"{name}: {hits}/{len(answers)} optimal, median ratio {float(median(ratios.values())):.5g}")
    return ratios


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", type=Path, help="CSV of id,choice for the 18 or all 630 decisions")
    parser.add_argument("--write", action="store_true", help="Regenerate trials/by_case.csv")
    args = parser.parse_args()
    rows = channels()
    records = tasks(rows)
    ids = subset(records)
    validate(rows, records, ids)
    costs = multipliers(rows, records)
    print(f"Checked {len(records)} decisions and {sum(map(len, costs.values()))} reconstructions.")
    if args.score:
        report("Submission", load_choices(args.score, records, ids), costs)
        return

    record = json.loads((HERE / "record.json").read_text(encoding="utf-8"))
    example = costs[record["id"]]
    require({k: str(q) for k, q in example.items()} == record["absolute_error_multipliers"],
            "Evidence record has stale multipliers")
    require(record["choice"] == min(example, key=example.get), "Incorrect recorded choice")
    for k, value in sorted(example.items()):
        print(f"  {k}: {value} (approximately {float(value):.9g})")
    for group in (list(records), ids):
        expected = sum(Q(sum(v == min(costs[k].values()) for v in costs[k].values()), 4)
                       for k in group)
        print(f"Uniform selection: expected {expected} optimal out of {len(group)}")
    runs, ratios = {}, {}
    for name in ("A1", "A2", "B1", "B2"):
        runs[name] = load_choices(HERE / "trials" / (name + ".csv"), records, ids)
        require(list(runs[name]) == (ids if name.endswith("1") else ids[::-1]), "Order mismatch")
        ratios[name] = report(name, runs[name], costs)
    for arm in ("A", "B"):
        same = sum(runs[arm+"1"][k] == runs[arm+"2"][k] for k in ids)
        print(f"{arm}: identical choices after reversal {same}/{len(ids)}")

    buf = StringIO()
    out = csv.writer(buf, lineterminator="\n")
    out.writerow(["id", "best", "minimum_gain", *runs, *(n+"_ratio" for n in runs)])
    for k in ids:
        best = min(costs[k].values())
        names = sorted(c for c, val in costs[k].items() if val == best)
        out.writerow([k, "|".join(names), str(best), *(v[k] for v in runs.values()),
                      *(format(float(v[k]), ".9g") for v in ratios.values())])
    path = HERE / "trials/by_case.csv"
    if args.write:
        path.write_bytes(buf.getvalue().encode("ascii"))
    require(buf.getvalue() == path.read_text(), "Saved scores differ from recomputation")


if __name__ == "__main__":
    main()
