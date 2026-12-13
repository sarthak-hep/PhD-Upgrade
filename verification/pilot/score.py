"""Re-score the four review sessions using just the Python standard library."""
from pathlib import Path
from collections import Counter
import csv
import re
import hashlib

ROOT=Path(__file__).resolve().parent

def get_rows(rel, sep=","):
    with (ROOT/rel).open(encoding="utf8", newline="") as f:
        return list(csv.reader(f, delimiter=sep, quoting=csv.QUOTE_NONE if sep=="\t" else csv.QUOTE_MINIMAL))

def verify_plan():
    for line in (ROOT/"plan.sha256").read_text().splitlines():
        expected, rel=line.split("  ",1)
        if hashlib.sha256((ROOT/rel).read_bytes()).hexdigest()!=expected:
            raise ValueError("Input differs from the fixed protocol: "+rel)

def main():
    verify_plan()
    key={r[0]:r[1] for r in get_rows("scoring/key.csv")[1:]}
    if Counter(key.values())!=Counter(S=3,C=3,U=3):
        raise ValueError("Expected three items per class.")
    report=[]
    verdicts={i:[i,k] for i,k in key.items()}
    totals={m:Counter() for m in ["A","B"]}
    ids=["A1","A2","B1","B2"]
    for session in ids:
        path=ROOT/"prompts"/(session+".txt")
        order=re.findall(r"^P\d+$",path.read_text(),re.M)
        data=get_rows("responses/"+session+".tsv","\t")
        if len(data)!=9 or [r[0] for r in data]!=order or set(order)!=set(key):
            raise ValueError(f"Missing, repeated or misordered response in {session}")
        c=Counter()
        for item,answer,reason in data:
            if answer not in ("C","S","U") or not reason.strip():
                raise ValueError(f"Malformed answer in {session} {item}")
            if len(reason.split())>35:
                print(f"Word count warning on {session} {item}")
            ref=key[item]
            verdicts[item].append(answer)
            c[ref,answer]+=1
        m=session
        report.append([m,9,sum(c[x,x] for x in "SCU"),3,c["U","S"],c["S","C"]+c["S","U"],c["C","S"]])
        totals[session[0]].update(c)
    for m,c in totals.items():
        report.append([m+" combined",18,sum(c[x,x] for x in "SCU"),6,c["U","S"],c["S","C"]+c["S","U"],c["C","S"]])
    columns=["session","reviews","exact","per_reference_class","accepted_underdetermined","did_not_accept_supported","accepted_contradicted"]
    for fname,head,rows in [("summary", columns, report),("by_case",["case","reference"]+ids,verdicts.values())]:
        with (ROOT/"scoring"/(fname+".csv")).open("w",encoding="utf8",newline="") as handle:
            out=csv.writer(handle)
            out.writerow(head)
            out.writerows(rows)
        print((ROOT/"scoring"/(fname+".csv")).read_text())
if __name__=="__main__":
    main()
