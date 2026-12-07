"""Collect exact versioned receipts; distinguish technical and scientific completion."""
import json,collections,pathlib,sys
import batch003 as b
root=pathlib.Path("collected");reg=b.reg();expected={t["id"]:t for t in reg}
by=collections.defaultdict(list);invalid=[]
for p in root.rglob("result.json"):
    try:
        r=json.loads(p.read_text());tid=r["task"]
        if tid not in expected or r.get("task_sha256")!=b.digest(expected[tid]) or r.get("scientific_status")!="HOLD":
            invalid.append(str(p));continue
        by[tid].append(r)
    except Exception:invalid.append(str(p))
missing=[tid for tid in expected if len(by[tid])!=1]
rows=[by[tid][0] for tid in expected if len(by[tid])==1]
counts=collections.Counter(r["status"] for r in rows)
topics={k:dict(collections.Counter(r["status"] for r in rows if r["topic"]==k)) for k in sorted({t["topic"] for t in reg})}
s={"schema_version":1,"batch":"003","registered":len(reg),"received":len(rows),"status_counts":dict(counts),"topics":topics,"missing_or_duplicate":missing,"invalid_receipts":invalid,"scientific_status":"HOLD","results":rows}
pathlib.Path("summary.json").write_text(json.dumps(s,indent=2,allow_nan=False)+"\n",encoding="utf-8")
print(json.dumps({k:v for k,v in s.items() if k!="results"}))
if missing or invalid or any(x in counts for x in ("failed","started","input_validated")):sys.exit(1)

