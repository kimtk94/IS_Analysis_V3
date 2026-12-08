import csv, hashlib, io, json, sys, zipfile
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

out=Path(sys.argv[3]);out.mkdir(parents=True,exist_ok=True)
expected=['c2a92f6517bc1e99a71b1e4ff3d4acced4d9cca7d3a9e10a8c5cd242285611b4','926460e489147b266ea13e1a6fa23603c5b59d2a73188fad76423c1c00c7b720']
zs=[]
for p,h in zip(sys.argv[1:3],expected):
    raw=Path(p).read_bytes();assert hashlib.sha256(raw).hexdigest()==h
    z=zipfile.ZipFile(io.BytesIO(raw));assert z.testzip() is None;zs.append(z)
z1,z2=zs
a=json.loads(z1.read('IS_Figure2_audit.json'));b=json.loads(z2.read('audit.json'))
candidates=sorted(a['common_candidates']);assert candidates==sorted(b['prior_common']) and len(candidates)==5
initial=list(csv.DictReader(io.StringIO(z1.read('IS_Figure2_candidate_summary.tsv').decode()),delimiter='\t'))
follow=list(csv.DictReader(io.StringIO(z2.read('selfcheck.csv').decode())))
rows=[]
for rel in ['phase3','30x']:
    for c in candidates:
        x=[r for r in initial if r['release']==rel and r['candidate']==c];assert len(x)==1 and x[0]['all_three_bands']=='True'
        for pop in ['EAS','EUR']:
            y=[r for r in follow if r['release']==rel and r['rsid']==c and r['pop']==pop];assert len(y)==1 and y[0]['prior']=='True' and y[0]['duplicate']=='False'
            score=float(y[0]['score']);assert y[0]['passed']=='False' and abs(score)>1.96
            rows.append(dict(release=rel,candidate=c,pop=pop,initial_max_gap=float(x[0]['max_abs_gap_over_max_se']),own_score=score,passed=False))
assert len(rows)==20 and len({(r['release'],r['candidate'],r['pop']) for r in rows})==20
with (out/'figure2_followup_data.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
fig,ax=plt.subplots(1,3,figsize=(12.8,5.4),gridspec_kw={'width_ratios':[1,1.55,1.55]})
colors={'EAS':'#24558c','EUR':'#d07837'}
assert a['counts']['phase3'][-1]==7 and a['counts']['30x'][-1]==5 and b['survivors']=={'phase3':[],'30x':[]}
ax[0].bar([0,1],[7,5],color='#72859b',width=.55);ax[0].bar([3,4],[0,0],color='#24558c',width=.55)
for x,v in [(0,7),(1,5),(3,0),(4,0)]:ax[0].text(x,v+.2,str(v),ha='center',weight='bold')
ax[0].set_xticks([0,1,3,4],['P3','30x','P3','30x']);ax[0].set_ylim(0,8.6);ax[0].set_ylabel('Candidates');ax[0].set_title('A  Screening counts',loc='left',weight='bold');ax[0].text(.5,8,'Initial',ha='center');ax[0].text(3.5,8,'Added check',ha='center')
for j,rel in enumerate(['phase3','30x'],1):
    q=ax[j];q.axvspan(-1.96,1.96,color='#e2e8f0');q.axvline(0,color='#758393',lw=.7)
    for k,pop in enumerate(['EAS','EUR']):
        xx=[next(r['own_score'] for r in rows if r['release']==rel and r['candidate']==c and r['pop']==pop) for c in candidates]
        q.scatter(xx,np.arange(5)+(k-.5)*.24,s=42,color=colors[pop],label=pop,zorder=3)
    q.set_yticks(range(5),candidates);q.invert_yaxis();q.set_xlim(-5.8,5.8);q.set_xticks([-5,-2,0,2,5]);q.set_xlabel('Signed own-coefficient discrepancy');q.set_title(('B  Phase3' if j==1 else 'C  30x'),loc='left',weight='bold');q.legend(loc='lower center',bbox_to_anchor=(.5,-.28),ncol=2,frameon=False)
fig.suptitle('Shared-effect tagging: initial compatibility and added own-coefficient checks',fontsize=14,weight='bold')
fig.text(.04,.025,'Shaded band: descriptive |score| ≤ 1.96, not a calibrated confidence interval. Five common candidates; 0/20 added population–release checks pass.\nSame GWAS inputs; reference releases share participants. Results do not exclude all shared-effect or LD explanations.',fontsize=9)
fig.subplots_adjust(left=.07,right=.98,top=.83,bottom=.27,wspace=.72)
for ext in ['png','svg']:fig.savefig(out/f'figure2_followup.{ext}',dpi=300,bbox_inches='tight',facecolor='white')
(out/'audit.json').write_text(json.dumps({'source_sha256':expected,'initial_counts':a['counts'],'common_candidates':candidates,'checks':len(rows),'passed':0,'scientific_status':'HOLD'},indent=2)+'\n')
print('PASS 20/20 joined; 0/20 pass added checks')
