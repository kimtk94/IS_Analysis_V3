from pathlib import Path
import csv,json,hashlib,statistics,zipfile
p=Path(__file__).parent
src=p/"glau_effect_magnitude_cross_platform_20261207"/"gene_evidence.tsv"
rows=list(csv.DictReader(src.open(encoding="utf-8-sig"),delimiter="\t"))
assert len(rows)==159 and len({r["gene_id"] for r in rows})==159
s=[r for r in rows if r["direction_class"]=="same"]; assert len(s)==155
def flag(r,k): return r[k]=="True"
def bounds(g,eligible,agree):
 n=len(g); e=sum(eligible(r) for r in g); a=sum(eligible(r) and agree(r) for r in g)
 return dict(n=n,eligible=e,agree=a,discordant=e-a,missing=n-e,complete_case=a/e if e else None,lower=a/n,upper=(a+n-e)/n)
def summarize(g):
 ar=lambda r:flag(r,"array_eligible")
 bo=lambda r:flag(r,"bovine_tested")
 aa=lambda r:flag(r,"array_all7_units_same")
 bb=lambda r:flag(r,"both_contrasts_all14_dir")
 return {"array":bounds(g,ar,aa),"bovine":bounds(g,bo,bb),"joint":bounds(g,lambda r:ar(r) and bo(r),lambda r:aa(r) and bb(r))}
groups={"same155":s,"up":[r for r in s if float(r["primary_logFC"])>0],"down":[r for r in s if float(r["primary_logFC"])<0],"ECM16_overlap":[r for r in s if flag(r,"ECM16")],"adhesion":[r for r in s if flag(r,"GO:0007155")],"cytokine":[r for r in s if flag(r,"GO:0071345")],"opposite4":[r for r in rows if r["direction_class"]!="same"]}
assert len(groups["up"])+len(groups["down"])==155
out={"scope":"Post hoc descriptive missingness bounds, not confidence intervals, not new panel or donor replication; both bovine models are one study. Joint eligibility requires both mappings and a tested bovine gene; missing is unknown.","source_sha256":hashlib.sha256(src.read_bytes()).hexdigest(),"groups":{k:summarize(g) for k,g in groups.items()}}
assert out["groups"]["same155"]["array"]["agree"]==79 and out["groups"]["same155"]["bovine"]["agree"]==23 and out["groups"]["same155"]["joint"]["agree"]==14
out["loo_worst_fdr"]={k:{"n":len(g),"median_max_FDR":statistics.median(max(float(r[f"LOO{i}_FDR"]) for i in range(1,6)) for r in g),"median_min_abs_logFC":statistics.median(min(abs(float(r[f"LOO{i}_logFC"])) for i in range(1,6)) for r in g)} for k,g in groups.items()}
dest=p/"glau_cross_platform_missingness_20261207.json"; dest.write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")
assert json.loads(dest.read_text())==out
z=p/"glau_cross_platform_missingness_20261207.zip"
with zipfile.ZipFile(z,"w",zipfile.ZIP_DEFLATED) as f:
 f.write(dest,dest.name);f.write(__file__,Path(__file__).name)
with zipfile.ZipFile(z) as f: assert f.testzip() is None
print(json.dumps(out));print("ARCHIVE_SHA256",hashlib.sha256(z.read_bytes()).hexdigest())
