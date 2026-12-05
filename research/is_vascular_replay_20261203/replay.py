"""Recompute selected published browser summaries; no individual data exported."""
import csv, io, json, hashlib, math, statistics, struct, zlib, urllib.request, collections
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

ROOT=Path(__file__).resolve().parent
EXPECTED=ROOT.parent/'is_vascular_figure_20261203'/'supplementary_vascular_evidence.csv'
SOURCES={
 'U':('https://brain-vasc.cells.ucsc.edu/brain-vasc/unsorted/adult-control/',80515,
 '55a174c5fce92135d584f376baa4bedd94395e8c273d0dd5a24addf90c1ef3b9','8bf696a1e945f48edd84f422687d217481108d75e3321a47ff8b39523de2c22f','750248cc852e130d38597e14a3d3bc620c93f2aa10e1573ef398ffc4a3aeea8c','Cell_clusters',
 {'CCNY':'14a35451ae75c18fbf1774021b980c528c2de3b13dc954a79693c79bec4d1a58','FZD8':'c48faddd82176bd7a5137dd9e8863c44129759f3967bda1e26dafa86a0c34726'}),
 'F':('https://brain-vasc.cells.ucsc.edu/brain-vasc/facs/adult-control/',76125,
 '44871e7ca0e1799f8c31bb5595e44b42dfb491ef9ead2bb19ff5825a1a7840e7','40123e172f3fe6fa95b10fba099270a883e62c5160d2c156406c727c21681a7b','2b05bbfa515bdf0250225284f7abecef718b82956ba15d18b4a0b02b0c80c1a5','EC_clusters',
 {'CCNY':'2076de1b428e1ffeab6e90dc41885e4fab728f87a745cd0a1329cbdd79a23883','FZD8':'c64a67a3c872065c61873ca8776a6ad2653a3247a5b2749096436ff7b3fb4128','AL117336.3':'cf67da474c3dce023844390e803f25d3be1a49d77069de5519bb7231548cd719'}),
 'Y':('https://cells.ucsc.edu/brain-vasc-atlas/',143793,
 '902db3edd2c0b5f0bbb03d3e5d0174a6c39463fdca3260fd2037738f717450c9','5b936e1649b695a4c68e811de7050b89f76a44fc5d0e36f36b626d50a7f27d40','ece2bca4dd093c92c2db9bbad648edd6f9c77b1b1bb109c9ec7a0ca6ba9ec14d','Cell_Type',
 {'CCNY':'a34d5d3ac22d43eef0eb12a626b1724ed40b7d3c9e0f99a32360726a65c33642','FZD8':'74f7946a50ea50918fc3aa92fbe5ffbd983fc3655a859ffe4e25fa1d26eb64cb','AL117336.3':'3ab84d68cda42fd64d7a647ed12a195326b98510162788712a4da99a440242e5','CLDN5':'f79790e27076c215349f009e21367a22b21fccc898ab0cfe925365f164558614','GJA5':'2533d96ba23f7f350421dc5bdf57f5eb626553e897046d0dd1eaf5e88c5e2199','MFSD2A':'853380d1edc27e81b2a76baca72f9217618f067c503e16282be93a28c0db6807','ACKR1':'65fe9928b2db0e8f22964ef720ef9ce2f03a11027c9e3c3f058c1787af0d678f'})
}
def sha(x): return hashlib.sha256(x).hexdigest()
def fetch(url,cap,digest,range_=None):
    h={'Accept-Encoding':'identity'}
    if range_: h['Range']='bytes=%d-%d'%range_
    with urllib.request.urlopen(urllib.request.Request(url,headers=h),timeout=40) as r:
        if range_:
            assert r.status==206 and r.headers['Content-Range'].startswith('bytes %d-%d/'%range_), 'Range response mismatch'
        else: assert r.status==200
        b=r.read(cap+1)
    assert len(b)<=cap and sha(b)==digest, 'Pinned source mismatch: '+url
    return b

def load(key):
    base,N,cd,id_,md,field,pins=SOURCES[key]
    cfg=json.loads(fetch(base+'dataset.json',2000000,cd))
    idx=json.loads(fetch(base+'exprMatrix.json',4000000,id_))
    rows=list(csv.DictReader(io.StringIO(fetch(base+'meta.tsv',50000000,md).decode('utf-8-sig')),delimiter='\t'))
    assert len(rows)==N==cfg['sampleCount']==len({r['Cell'] for r in rows})
    assert cfg['matrixArrType']=='Uint32'
    for f in [field]+(['Treat','Sample','Region'] if key=='Y' else ['Patient','Age']):
        assert collections.Counter(r[f] for r in rows)==dict(next(x for x in cfg['metaFields'] if x['name']==f)['valCounts'])
    def gene(g):
        s,n=idx[g]; b=fetch(base+'exprMatrix.bin?'+g,n,pins[g],(s,s+n-1))
        assert len(b)==n
        x=zlib.decompress(b);l=struct.unpack_from('<H',x)[0]
        assert x[2:2+l].decode()==g and len(x)==2+l+4*N
        return g,struct.unpack_from('<'+str(N)+'I',x,2+l)
    with ThreadPoolExecutor(max_workers=3) as ex: v=dict(ex.map(gene,pins))
    return rows,v

def group(key,r):
    if key=='U': return 'Endothelial' if r['Cell_clusters']=='Endothelial cells' else r['Cell_clusters']
    if key=='F':
        c=r['EC_clusters']
        if c in ('Arteriole','Artery','Large artery'):return 'Arterial'
        if c in ('Venule','Vein','Large vein'):return 'Venous'
        return c
    c=r['Cell_Type']
    return {'Veinous':'Venous','Microglia/Mφ':'Microglia/macrophage','P. Fibro':'Fibroblast','M. Fibro':'Fibroblast','Oligo':'Oligodendrocyte'}.get(c,c)
def subset(key,rows,adult=False):
    return [j for j,r in enumerate(rows) if (key!='Y' or r['Treat']=='Control') and (not adult or int(r['Age'].split()[0])>=18)]
def matches(c,target):
    return c in ('Arterial','Capillary','Venous') if target in ('EC','Endothelial') else c==target
def rate(v,js): return sum(v[j]>0 for j in js)/len(js)
def pairs(key,rows,v,a,b,adult=False,depth=None,width=1):
    gr=collections.defaultdict(lambda:[[],[]])
    for j in subset(key,rows,adult):
        r=rows[j];c=group(key,r)
        arm=0 if matches(c,a) else 1 if matches(c,b) else None
        if arm is None:continue
        p=r['Sample'] if key=='Y' else r['Patient']
        k=(p,r['Region'],math.floor(math.log2(float(r[depth]))/width)) if depth else (p,)
        gr[k][arm].append(j)
    by=collections.defaultdict(list)
    for k,(x,y) in gr.items():
        w=min(len(x),len(y))
        if w<(20 if depth else 50):continue
        by[k[0]].append((w,rate(v,x)-rate(v,y)))
    d=[sum(w*t for w,t in z)/sum(w for w,t in z) for z in by.values() if sum(w for w,t in z)>=(100 if depth else 50)]
    return len(d),sum(t>0 for t in d),100*statistics.median(d)

def main():
    expected=list(csv.DictReader(EXPECTED.open(newline='')))
    assert len(expected)==41
    all_results=[]; sensitivity=[]
    for key in SOURCES:
        rows,vs=load(key)
        for e in expected:
            s=e['study_subset']
            if not s.startswith({'U':'Waelchli unsorted','F':'Waelchli FACS','Y':'Yang'}[key]):continue
            gene=e['gene']; v=vs['AL117336.3' if gene=='CCNY-AS1' else gene]
            c=e['contrast_or_class']
            if e['metric']=='pooled_detection':
                js=[j for j in subset(key,rows) if (group(key,rows[j])==c or (key=='Y' and c=='Endothelial' and matches(group(key,rows[j]),c)))]
                n=len(js);k=sum(v[j]>0 for j in js);value=100*k/n
                assert (n,k)==(int(e['n_cells']),int(e['detected_cells']))
            else:
                a,b=c.split(' - ');depth='nCount_RNA' if 'stratified' in s and 'unstratified' not in s else None
                n,k,value=pairs(key,rows,v,a,b,adult=key=='F',depth=depth)
                assert (n,k)==(int(e['eligible_donors']),int(e['positive_donors']))
            delta=abs(value-float(e['value_percent_or_pp']))
            assert delta<=0.000051,(s,c,gene,value,e['value_percent_or_pp'])
            all_results.append(dict(study=s,contrast=c,gene=gene,n=n,k=k,value=value,abs_delta=delta))
        if key=='Y':
            for depth,width in [('nCount_RNA',1),('nCount_RNA',.5),('nFeature_RNA',1),('nCount_SCT',1)]:
                for gene,v in vs.items():
                    for a,b in [('EC','SMC'),('EC','Pericyte'),('EC','Microglia/macrophage'),('EC','Fibroblast'),('EC','Oligodendrocyte'),('EC','Astrocyte'),('Arterial','Capillary'),('Arterial','Venous')]:
                        n,k,value=pairs(key,rows,v,a,b,depth=depth,width=width)
                        sensitivity.append(dict(depth=depth,width=width,gene=gene,contrast=a+' - '+b,n=n,k=k,value=value))
        print(key,'source and rows verified',flush=True)
    assert len(all_results)==41 and len(sensitivity)==224
    cc=[x for x in sensitivity if x['gene']=='CCNY' and x['contrast'].startswith('EC -')]
    assert sum(x['n'] for x in cc)==sum(x['k'] for x in cc)==169
    art=[x for x in sensitivity if x['gene']=='CCNY' and x['contrast'].startswith('Arterial -')]
    assert len(art)==8 and all(x['n']==8 and x['k']==0 and x['value']<0 for x in art)
    report=dict(status='PASS',selected_rows=len(all_results),max_absolute_delta_pp=max(x['abs_delta'] for x in all_results),sensitivity_rows=len(sensitivity),ccny_positive=169,ccny_total=169,results=all_results,sensitivity=sensitivity,scope='same-source selected-summary replay; no independent disease association or causal inference')
    (ROOT/'replay_report.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print('PASS',report['selected_rows'],report['max_absolute_delta_pp'],report['sensitivity_rows'],flush=True)
if __name__=='__main__':main()
