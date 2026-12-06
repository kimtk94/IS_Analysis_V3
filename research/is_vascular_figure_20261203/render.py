import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
P=Path(__file__).parent
with (P/'supplementary_vascular_evidence.csv').open(newline='') as f:
    rows=list(csv.DictReader(f))
assert len(rows)==41
assert len({(r['study_subset'],r['contrast_or_class'],r['gene'],r['metric']) for r in rows})==41
for r in rows:
    r['v']=float(r['value_percent_or_pp'])
    if r['metric']=='pooled_detection':
        assert 0<=int(r['detected_cells'])<=int(r['n_cells'])
        assert abs(r['v']-100*int(r['detected_cells'])/int(r['n_cells']))<1e-10
    else:
        assert 0<=int(r['positive_donors'])<=int(r['eligible_donors'])
        assert -100<=r['v']<=100
def get(s,c,g):
    return next(r for r in rows if (r['study_subset'],r['contrast_or_class'],r['gene'])==(s,c,g))
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','font.family':'DejaVu Sans'})
fig,axs=plt.subplots(1,3,figsize=(13.6,5.1),gridspec_kw={'width_ratios':[1,1.15,1.24]})
blue,teal,grey='#24558C','#29837C','#7C8794'
ax=axs[0]; xx=np.arange(2)
for j,(g,color) in enumerate([('CCNY',blue),('FZD8',teal)]):
    vv=[get(s,'Endothelial',g)['v'] for s in ['Waelchli unsorted','Yang control']]
    bars=ax.bar(xx+(j-.5)*.34,vv,.32,label=g,color=color);ax.bar_label(bars,fmt='%.1f',padding=3,fontsize=9)
ax.set_xticks(xx,['Waelchli\nunsorted','Yang\ncontrol']);ax.set_ylim(0,90);ax.set_ylabel('Detected nuclei/cells (%)');ax.set_title('A  Endothelial detection',loc='left',fontweight='bold');ax.legend(frameon=False,loc='upper left')
ax=axs[1]; labels=['SMC','Pericyte','Microglia /\nmacrophage','Fibroblast','Oligodendrocyte','Astrocyte']
rr=[get('Yang RNA-depth stratified','EC - '+c,'CCNY') for c in ['SMC','Pericyte','Microglia/macrophage','Fibroblast','Oligodendrocyte','Astrocyte']]
yy=np.arange(len(rr));ax.barh(yy,[r['v'] for r in rr],color=blue,height=.58);ax.set_yticks(yy,labels);ax.invert_yaxis();ax.set_xlim(0,62);ax.set_xlabel('Median difference (percentage points)');ax.set_title('B  CCNY depth sensitivity',loc='left',fontweight='bold')
for y,r in zip(yy,rr):ax.text(r['v']+.8,y,f"{r['v']:.1f}  ({r['positive_donors']}/{r['eligible_donors']})",va='center',fontsize=8.5)
ax=axs[2];ss=['Waelchli FACS age >=18','Yang control unstratified','Yang RNA-depth stratified'];yy=np.arange(3)
for j,(c,color) in enumerate([('Arterial - Capillary',blue),('Arterial - Venous',teal)]):
    rr=[get(s,c,'CCNY') for s in ss];ax.scatter([r['v'] for r in rr],yy+(j-.5)*.25,color=color,s=45,label=c.replace(' - ',' − '),zorder=3)
    for y,r in zip(yy+(j-.5)*.25,rr):ax.text(r['v']+.5,y,f"{r['positive_donors']}/{r['eligible_donors']}",va='center',fontsize=8.5)
ax.axvline(0,color=grey,ls='--',lw=1);ax.set_yticks(yy,['Waelchli 18+','Yang unstratified','Yang depth-stratified']);ax.set_xlim(-19,9);ax.set_xlabel('Median difference (percentage points)');ax.set_title('C  Arterial enrichment',loc='left',fontweight='bold');ax.legend(frameon=False,fontsize=8,loc='lower right');ax.set_ylim(2.7,-.6)
fig.suptitle('CCNY vascular localization and limits of arterial specificity',fontsize=15,fontweight='bold',y=.97)
fig.text(.02,.025,'Descriptive reference data; donor ratios indicate positive paired detection differences. No inferential P values or causal mediation.\nWaelchli scRNA-seq and Yang snRNA-seq differ in sample composition and platform; donor non-overlap is not certified.',fontsize=9,color='#414B56')
fig.subplots_adjust(left=.06,right=.98,bottom=.22,top=.83,wspace=.73)
for ext in ['png','svg']:fig.savefig(P/f'figure_vascular_localization.{ext}',dpi=300,bbox_inches='tight',facecolor='white')
print('PASS: 41 source-summary rows and 3 panels')
