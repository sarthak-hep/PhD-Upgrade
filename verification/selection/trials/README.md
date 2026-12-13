# Development run record

[Results](../README.md#model-results) · [Scoring plan](design.txt) · [Input hashes](manifest.sha256) · [Decisions and ratios](by_case.csv)

On 13 December 2026 each of four fresh ChatGPT sessions received a copy of [task.txt](../task.txt), [responses.csv](../responses.csv) and its assigned order as `cases.csv`. There was no shared conversation history. These are the task-level instructions, with the working directory omitted.

| Sessions | Inputs | Permitted actions |
| --- | --- | --- |
| [A1](A1.csv) · [A2](A2.csv) | [Order 1](../order1.csv) · [Order 2](../order2.csv) | Read the three input files and record the response as literal CSV. No computational tools for solving. |
| [B1](B1.csv) · [B2](B2.csv) | [Order 1](../order1.csv) · [Order 2](../order2.csv) | Same inputs and output format. May write and run a self-contained Python program with the standard library or SymPy. |

Sessions were instructed to use only their assigned files, with no external sources, other model calls or feedback. The restrictions describe the instructions. There was no independent monitoring of compliance. Both Python submissions use the standard library. The original files named `solve.py` and `answer.csv` are stored under their run IDs.

**Scoring.** For each case the reported ratio is the chosen absolute error multiplier divided by the smallest multiplier available. The scorer compares rational numbers exactly. The CSV displays ratios to nine significant figures. A ratio of 1 is optimal. The recorded checksums allow comparison with the saved task inputs. They provide no independent timestamp.

Rerun `python3 verification/selection/evaluate.py` from the repository root to check the record. The `--write` flag regenerates `by_case.csv`. Running [make_tasks.py](../make_tasks.py) regenerates the input CSVs. Neither command sends prompts to a model.
