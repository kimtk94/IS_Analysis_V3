from pathlib import Path
import csv,gzip,collections as C,json,hashlib,re,statistics as S,zipfile
p=Path(__file__).parent
cf=p/"GSE313736_HTMC_scRNA_cell_metadata.tsv.gz"; df=p/"GSE313736_HTMC_scRNA_donor_metadata.tsv.gz"
def read(f):
 with gzip.open(f,"rt",encoding="utf-8-sig") as q:yield from csv.DictReader(q,delimiter="\t")
don=list(read(df)); dk=C.Counter((r["sampleid"],r["donor_id_demuxlet"]) for r in don)
dm=set(dk); d1=C.defaultdict(set)
for sid,did in dm:d1[sid].add(did)
n=0; unmatched=0; cells=set(); dup=0; samplepool=C.defaultdict(set); ds=C.Counter(); cls=C.defaultdict(C.Counter); cross=C.Counter(); errors=0; score_fail=C.Counter(); poolkeys=C.defaultdict(set)
for r in read(cf):
 n+=1; lib=r["library_id"]; m=re.fullmatch(r"HTMC_pool-(dex)?([A-I])_GRCh38",lib); assert m
 tr="dex" if m[1] else "no-dex"; pool=m[2]; assert tr==r["DEX Treatment"] and r["droplet_type"]=="SNG"
 key=(lib,r["barcode"]); dup+=key in cells; cells.add(key)
 sid=r["sampleid"]; did=r["donor_id_demuxlet"]; unmatched+=(sid,did) not in dm; samplepool[sid].add(pool); poolkeys[pool].add(sid)
 ds[sid,tr]+=1
 for field in ("scpred_vanzyl2022","celltypist_chen2025_fine"):
  cls[field,sid,tr][r[field]]+=1
  try:
   x=float(r[field+"_score"]); assert 0<=x<=1
  except: score_fail[field]+=1
 cross[r["scpred_vanzyl2022"]=="TM_Fibro",r["celltypist_chen2025_fine"] in ("BeamA","BeamB","JCT")]+=1
assert n==169398 and dup==0
sids=set(samplepool); paired={s for s in sids if ds[s,"dex"] and ds[s,"no-dex"]}; assert all(len(x)==1 for x in samplepool.values())
def med(x):return S.median(x) if x else None
def comp(field,labels,minimum):
 g=[s for s in paired if min(ds[s,"dex"],ds[s,"no-dex"])>=minimum]
 def frac(s,t):return sum(cls[field,s,t][l] for l in labels)/ds[s,t]
 dd={s:frac(s,"dex")-frac(s,"no-dex") for s in g}
 v=list(dd.values()); loo=[med([d for s,d in dd.items() if pool not in samplepool[s]]) for pool in sorted(poolkeys)]
 return {"n":len(g),"median_delta_pp":100*med(v) if v else None,"positive":sum(x>0 for x in v),"negative":sum(x<0 for x in v),"zero":sum(x==0 for x in v),"loo_pool_median_range_pp":[100*min(loo),100*max(loo)] if all(x is not None for x in loo) else None,"both_arms_celltype_minimum":{"20":sum(min(sum(cls[field,s,t][l] for l in labels) for t in ("dex","no-dex"))>=20 for s in g),"50":sum(min(sum(cls[field,s,t][l] for l in labels) for t in ("dex","no-dex"))>=50 for s in g),"100":sum(min(sum(cls[field,s,t][l] for l in labels) for t in ("dex","no-dex"))>=100 for s in g)}}
targets=[("scpred_vanzyl2022",["TM_Fibro"]),("scpred_vanzyl2022",["Uveal_Fibro"]),("celltypist_chen2025_fine",["BeamA","BeamB","JCT"]),("celltypist_chen2025_fine",["BeamA"]),("celltypist_chen2025_fine",["JCT"]),("celltypist_chen2025_fine",["Schlemm_Endothelium"])]
out={"scope":"Published processed singlet annotation only; donor labels author-assigned, not independently genotyped. No matrix barcode linkage, expression DE, external donor independence, or inference of cell fate. Composition is descriptive; classifier labels differ. No individual-level data exported.","source_sha256":{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in (cf,df)},"n_cells":n,"duplicate_library_barcode":dup,"donor_metadata_rows":len(don),"unique_donor_metadata_keys":len(dm),"metadata_duplicate_keys":sum(v-1 for v in dk.values()),"sampleid_multi_demuxlet":sum(len(v)>1 for v in d1.values()),"unmatched_cells":unmatched,"sampleids":len(sids),"paired_sampleids":len(paired),"unpaired_sampleids":len(sids-paired),"pool_paired_counts":{k:len(v&paired) for k,v in sorted(poolkeys.items())},"paired_min_cells":{str(t):sum(min(ds[s,"dex"],ds[s,"no-dex"])>=t for s in paired) for t in (20,50,100,200,500)},"classifier_cross_tab":{"scpred_TM_and_celltypist_TM":cross[True,True],"scpred_TM_only":cross[True,False],"celltypist_TM_only":cross[False,True],"neither":cross[False,False]},"score_invalid":dict(score_fail),"composition":{field+":"+"+".join(labels):{str(t):comp(field,labels,t) for t in (20,50,100)} for field,labels in targets}}
assert sum(out["classifier_cross_tab"].values())==n
dest=p/"glau_sc_donor_composition_20261207.json";dest.write_text(json.dumps(out,indent=2)+"\n",encoding="utf8")
assert json.loads(dest.read_text())==out
z=p/"glau_sc_donor_composition_20261207.zip"
with zipfile.ZipFile(z,"w",zipfile.ZIP_DEFLATED) as f:
 for x in [dest,Path(__file__)]:f.write(x,x.name)
with zipfile.ZipFile(z) as f:assert f.testzip() is None
print(json.dumps(out),flush=True);print("ZIP",hashlib.sha256(z.read_bytes()).hexdigest(),flush=True)
