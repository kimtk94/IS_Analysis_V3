import json,subprocess,zipfile,hashlib,io,csv,math,gzip
from pathlib import Path
P=Path(__file__).resolve().parent
out=Path('evidence');out.mkdir(exist_ok=True)
work=Path('quant');work.mkdir(exist_ok=True)
pins=json.loads((P/'pins_5pair.json').read_text())
def sha(b):return hashlib.sha256(b).hexdigest()
for pin in pins:
    r=pin['run'];aid=pin['artifact']
    b=subprocess.check_output(['gh','api',f'repos/kimtk94/IS_Analysis_V3/actions/artifacts/{aid}/zip'],timeout=100)
    assert sha(b)==pin['sha256']
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None
        def read(n):
            ns=[x for x in z.namelist() if x.split('/')[-1]==n];assert len(ns)==1
            return z.read(ns[0])
        a=json.loads(read('result.json'))
        assert a['run']==r and a['technical_status']=='TECHNICAL_PASS_SINGLE_RUN_TRANSCRIPT_QUANT'
        assert a['reference']['sha256']=='34f848e2dd9c2a4e30d6ff2c7918a3e06c51fe1716c1e955e71e0c36ce28d5ad'
        assert a['index']['sha256']=='e69cabc41b41bba2a8c2b391ceba8bd4e8d11c62bf1c33cad4b7c66b97d0a952'
        assert a['paired_spot_fraction']==1.0
        ab=read('abundance.tsv')
        seen=set();total=0
        for row in csv.DictReader(io.StringIO(ab.decode()),delimiter='	'):
            k=row['target_id'];assert k not in seen;seen.add(k)
            x=[float(row[n]) for n in ['length','eff_length','est_counts','tpm']]
            assert all(math.isfinite(v) and v>=0 for v in x);total+=x[-1]
        assert len(seen)==207133 and abs(total-1e6)<=200
        (work/(r+'.tsv')).write_bytes(ab)
    print('verified',r,aid,flush=True)
for n,h in [('tx2gene','a19f7d801405f0ea734bb1f3bc2501102b609a8f3fc7c8ea33684d32e9db79ef'),('discovery_ql','aee2f6fff409c390bfc41911a589bd3e7944ecf3c9c32c8be97bef85154f486b')]:
    b=gzip.decompress((P/(n+'.tsv.gz')).read_bytes());assert sha(b)==h
    (work/(n+'.tsv')).write_bytes(b)
with (work/'samples.tsv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['run','pair','condition'],delimiter='	',extrasaction='ignore');w.writeheader();w.writerows(pins)
(out/'source_manifest.json').write_text(json.dumps(pins,indent=2))
