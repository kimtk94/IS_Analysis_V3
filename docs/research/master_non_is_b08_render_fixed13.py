import argparse,csv,math
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D

def main():
    p=argparse.ArgumentParser()
    p.add_argument("tsv",type=Path)
    p.add_argument("out",type=Path)
    args=p.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    with args.tsv.open(encoding="utf-8",newline="") as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    assert len(rows)==13 and len({r["gene_id"] for r in rows})==13
    rows.sort(key=lambda r:float(r["TM_2d_log2FC"]),reverse=True)
    labels=[r["symbol"] for r in rows]
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.spines.top":False,"axes.spines.right":False,"svg.fonttype":"none","svg.hashsalt":"master_non_is_b08"})
    fig,ax=plt.subplots(figsize=(9.2,5.8))
    fig.subplots_adjust(left=.18,right=.97,bottom=.19,top=.78)
    y=np.arange(len(rows));a=[float(r["TM_2d_log2FC"]) for r in rows];b=[float(r["seven_day_mean_log2_CPM_plus1_ratio"]) for r in rows]
    ax.scatter(a,y-.13,label="2-day TM (published log2 fold change)",marker="o",s=48,c="#225A91",zorder=3)
    ax.scatter(b,y+.13,label="7-day TM (mean log2 CPM+1 ratio)",marker="D",s=38,c="#AD632B",zorder=3)
    ax.set_xlim(-2.6,3.6);ax.set_xticks([-2,-1,0,1,2,3]);ax.axvline(0,color="#4B5563",lw=.9)
    ax.set_yticks(y,labels);ax.invert_yaxis();ax.set_xlabel("Signed effect (source-specific scales; not pooled)")
    ax.grid(axis="x",color="#e4e7eb",lw=.8);ax.set_axisbelow(True)
    fig.suptitle("Figure 2 | Directional agreement across two TM studies",x=.18,ha="left",y=.965,fontsize=15,fontweight="bold")
    fig.legend(loc="upper left",bbox_to_anchor=(.17,.907),ncol=1,frameon=False,fontsize=9)
    fig.text(.18,.06,"Frozen 13-gene panel; 7-day data previously used in the Ocular 241-gene analysis.\nTwo effect estimators are different. Direction only; no independent validation or pooled inference.",fontsize=8.6,color="#454545")
    save(fig,args.out/"figure2_fixed13_direction")
    plt.close(fig)
    contrasts=["TM_1h","TM_6h","TM_2d","SCE_1h","SCE_6h","SCE_2d"]
    mat=np.array([[float(r[c+"_log2FC"]) for c in contrasts] for r in rows])
    q=np.array([[float(r[c+"_FDR"]) for c in contrasts] for r in rows])
    assert mat.shape==q.shape==(13,6) and np.isfinite(mat).all() and ((q>=0)&(q<=1)).all()
    fig,ax=plt.subplots(figsize=(8.7,6.7));fig.subplots_adjust(left=.18,right=.86,bottom=.19,top=.84)
    limit=max(abs(mat.min()),abs(mat.max()))
    im=ax.imshow(mat,cmap="RdBu_r",norm=TwoSlopeNorm(vmin=-limit,vcenter=0,vmax=limit),aspect="auto")
    ax.set_xticks(range(6),["1 h","6 h","2 d","1 h","6 h","2 d"]);ax.set_yticks(range(13),labels)
    ax.text(1,-1.25,"Trabecular meshwork",ha="center",va="center",fontsize=10,fontweight="bold")
    ax.text(4,-1.25,"Schlemm's canal",ha="center",va="center",fontsize=10,fontweight="bold")
    ax.axvline(2.5,color="#222",lw=1.7)
    ax.set_xticks(np.arange(-.5,6,1),minor=True);ax.set_yticks(np.arange(-.5,13,1),minor=True)
    ax.grid(which="minor",color="white",lw=.7);ax.tick_params(which="minor",bottom=False,left=False)
    for i in range(13):
        for j in range(6):
            v=mat[i,j]
            color="white" if abs(v)>limit*.61 else "#1a1a1a"
            ax.text(j,i,f"{v:+.2f}"+("*" if q[i,j]<.05 else ""),ha="center",va="center",fontsize=8,color=color)
    cax=fig.add_axes([.885,.20,.025,.60]);cb=fig.colorbar(im,cax=cax);cb.set_ticks([-3,-2,-1,0,1,2,3]);cb.set_label("Published log2 fold change",fontsize=9)
    fig.suptitle("Figure 3 | DEX response by cell type and exposure time",x=.18,ha="left",y=.965,fontsize=14,fontweight="bold")
    fig.text(.18,.075,"* Author-reported FDR < 0.05 within each contrast.\nRepeated contrasts within one published study; not independent tests.\nFrozen panel selected retrospectively; no new FDR or disease-causality claim.",fontsize=8.6,color="#454545")
    save(fig,args.out/"figure3_fixed13_time_cell")
    plt.close(fig)

def save(fig,path):
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    w,h=fig.canvas.get_width_height()
    for t in fig.findobj(match=matplotlib.text.Text):
        if not t.get_visible() or not t.get_text():continue
        b=t.get_window_extent(renderer)
        assert b.x0>=-2 and b.y0>=-2 and b.x1<=w+2 and b.y1<=h+2,("clipped text",t.get_text(),b.bounds,w,h)
    fig.savefig(path.with_suffix(".png"),dpi=300,facecolor="white",metadata={"Software":"master_non_is_b08"})
    fig.savefig(path.with_suffix(".svg"),facecolor="white",metadata={"Date":None})
if __name__=="__main__":main()
