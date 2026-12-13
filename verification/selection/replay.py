"""Replay the two saved Python submissions on fresh copies of the inputs.

Run after inspecting trials/B1.py and trials/B2.py. No model calls.
"""
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from evaluate import HERE, channels, load_choices, multipliers, report, require, subset, tasks


def main():
    rows = channels()
    records = tasks(rows)
    ids = subset(records)
    costs = multipliers(rows, records)
    for order in ("1", "2"):
        name = "B" + order
        source = HERE / "trials" / (name + ".py")
        for casefile in ("order" + order, "tasks"):
            with TemporaryDirectory() as work:
                directory = Path(work)
                shutil.copy(source, directory / "solve.py")
                shutil.copy(HERE / "responses.csv", directory)
                shutil.copy(HERE / (casefile + ".csv"), directory / "cases.csv")
                subprocess.run([sys.executable, "-I", "solve.py"], cwd=directory, check=True)
                answers = load_choices(directory / "answer.csv", records, ids)
                if casefile == "tasks":
                    require(len(answers) == len(records), "Incomplete full replay")
                else:
                    saved = load_choices(HERE / "trials" / (name + ".csv"), records, ids)
                    require(answers == saved, f"{name} did not reproduce saved choices")
                report(name + "/" + casefile, answers, costs)


if __name__ == "__main__":
    main()
