import json, collections, pathlib, sys
import batch004 as b
reg=b.registry();expected={t["id"]:t for t in reg};by=collections.defaultdict(list);invalid=[]
for p in pathlib.Path("collected").rglob("result.json"):
    try:
        r=json.loads(p.read_text());t=r["task"]
        if t not in expected or r.get("task_sha256")!=b.digest(expected[t]) or r.get("scientific_status")!="HOLD":
            invalid.append(str(p));continue
        by[t].append(r)
    except Exception:invalid.append(str(p))
missing=[t for t in expected if len(by[t])!=1]
rows=[by[t][0] for t in expected if len(by[t])==1]
counts=collections.Counter(r["status"] for r in rows)
s={"schema_version":1,"batch":"004","registered":len(reg),"received":len(rows),"status_counts":dict(counts),"topics":{k:dict(collections.Counter(r["status"] for r in rows if r["topic"]==k)) for k in sorted({t["topic"] for t in reg})},"recovery":dict(collections.Counter(r["status"] for r in rows if "retry_of" in expected[r["task"]])),"new":dict(collections.Counter(r["status"] for r in rows if "retry_of" not in expected[r["task"]])),"missing_or_duplicate":missing,"invalid_receipts":invalid,"scientific_status":"HOLD","results":rows}
pathlib.Path("summary.json").write_text(json.dumps(s,indent=2,allow_nan=False)+"\n",encoding="utf8")
print(json.dumps({k:v for k,v in s.items() if k!="results"}))
if missing or invalid or any(x in counts for x in ("failed","started")):sys.exit(1)

