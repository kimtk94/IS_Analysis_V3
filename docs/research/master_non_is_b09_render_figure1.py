import argparse,pathlib,matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.text import Text

def main():
 p=argparse.ArgumentParser();p.add_argument("out",type=pathlib.Path);a=p.parse_args()
 a.out.mkdir(parents=True,exist_ok=True)
 plt.rcParams.update({"font.family":"DejaVu Sans","svg.fonttype":"none","svg.hashsalt":"master_non_is_b09"})
 fig,ax=plt.subplots(figsize=(11.6,7.4));fig.subplots_adjust(left=.02,right=.98,bottom=.025,top=.97)
 ax.set(xlim=(0,12),ylim=(0,8));ax.axis("off")
 ax.text(.25,7.76,"Figure 1 | Evidence provenance and analysis boundaries",fontsize=16,fontweight="bold",va="top")
 def box(x,y,w,h,title,lines,edge="#64748b",face="#f8fafc"):
  ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.04,rounding_size=0.10",linewidth=1.2,edgecolor=edge,facecolor=face))
  ax.text(x+.18,y+h-.17,title,fontsize=10.5,fontweight="bold",va="top",color="#172033")
  ax.text(x+.18,y+h-.50,lines,fontsize=9.1,va="top",linespacing=1.35,color="#263341")
 def arr(x1,y1,x2,y2):
  ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle="-|>",mutation_scale=12,lw=1.1,color="#64748b"))
 box(.25,5.95,5.55,1.15,"Shared discovery lineage","Prior Ocular 241-gene panel; retrospective fixed 13\nPRJNA729873: 16 runs; donor pairing conditional","#1d6b70","#ecf8f6")
 box(6.2,5.95,5.55,1.15,"Fixed candidate identity","13 exact stable Ensembl IDs and symbols\nAll 13 are members of the prior 241-gene panel","#1d6b70","#ecf8f6")
 arr(5.8,6.53,6.2,6.53)
 ax.text(.25,5.59,"PERTURBATION EVIDENCE",fontweight="bold",fontsize=10,color="#1d6b70")
 box(.25,4.15,5.55,1.17,"Human 2-day / time course","PRJNA1243143: 6 contrasts, 78 gene-condition cells\n68 concordant; 44 concordant and author FDR < 0.05","#1d6b70","#f0fdfa")
 box(6.2,4.15,5.55,1.17,"Human 7-day TM","GSE301517: 14 profiles, 3 strains, 13/13 directions\nPreviously examined source; no new inference","#1d6b70","#f0fdfa")
 arr(8.9,5.95,8.9,5.32);arr(3,5.95,3,5.32)
 ax.text(.25,3.80,"DISEASE AND REGULATORY EVIDENCE",fontweight="bold",fontsize=10,color="#8f6126")
 box(.25,2.23,3.7,1.30,"PNAS GWAS targets","Final 67 genes; overlap 0/13\nSpecified target list only","#b78948","#fffbeb")
 box(4.15,2.23,3.7,1.30,"Clinical tissue cohorts","GSE27276 / GSE138125\nConfounding / mapping HOLD","#b78948","#fffbeb")
 box(8.05,2.23,3.7,1.30,"2026 disease comparators","Selected list: ADAMTSL4 only\nFDR 0.9985; native TM access HOLD","#b78948","#fffbeb")
 for x in (2.10,6,9.9):arr(x,2.23,x,1.86)
 box(.25,.49,11.50,1.31,"Interpretation boundary","Descriptive DEX-response concordance and time/cell-type heterogeneity only.\nNo pooled effect, independent validation, disease diagnosis, IOP causality or responder mechanism.\nSource lineage, donor independence and qualified clinical outcome remain unresolved.","#536273","#f1f5f9")
 fig.canvas.draw();ren=fig.canvas.get_renderer();w,h=fig.canvas.get_width_height()
 for t in fig.findobj(match=Text):
  if t.get_visible() and t.get_text():
   b=t.get_window_extent(ren);assert b.x0>=0 and b.y0>=0 and b.x1<=w and b.y1<=h, t.get_text()
 fig.savefig(a.out/"figure1_provenance.png",dpi=300,facecolor="white")
 fig.savefig(a.out/"figure1_provenance.svg",facecolor="white",metadata={"Date":None})
if __name__=="__main__":main()
