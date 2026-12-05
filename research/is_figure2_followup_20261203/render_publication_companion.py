"""Reconstruct publication figure companion from three exact archived ZIPs.
Usage: python render_publication_companion.py INPUT_DIR OUTPUT_DIR
No GWAS refit or scientific promotion. Input filenames are artifact-ID.zip.
"""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import zipfile
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PINS = {
    15455550989: "3c02bd1d6c7c88e849238bfe4be102bfe7419ef893a707e94c4389672ceea604",
    15452666108: "c2a92f6517bc1e99a71b1e4ff3d4acced4d9cca7d3a9e10a8c5cd242285611b4",
    15527224635: "926460e489147b266ea13e1a6fa23603c5b59d2a73188fad76423c1c00c7b720",
}
MEMBERS = {
    15455550989: ["Figure1.png","Figure1.svg","Figure1_plot_data.tsv","Figure1_audit.json","S1_fixed192.tsv"],
    15452666108: ["IS_Figure2_shared_tagging.png","IS_Figure2_shared_tagging.svg","IS_Figure2_candidate_summary.tsv","IS_Figure2_audit.json"],
    15527224635: ["selfcheck.csv","audit.json"],
}

def require(condition, label):
    if not condition:
        raise ValueError(label)

def sha(b):
    return hashlib.sha256(b).hexdigest()

def rows(b, delimiter):
    return list(csv.DictReader(io.StringIO(b.decode("utf-8-sig")), delimiter=delimiter))

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_dir", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=False)
    for aid, members in MEMBERS.items():
        raw = (args.input_dir / (str(aid)+".zip")).read_bytes()
        require(sha(raw)==PINS[aid], "source hash mismatch: "+str(aid))
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            require(z.testzip() is None, "source CRC failure")
            for name in members:
                require(z.namelist().count(name)==1, "missing or duplicate member")
                (out/name).write_bytes(z.read(name))
    f1 = rows((out/"Figure1_plot_data.tsv").read_bytes(), "\t")
    s1 = rows((out/"S1_fixed192.tsv").read_bytes(), "\t")
    require(len(s1)==192 and len(f1)==4 and all(x in s1 for x in f1), "Figure1 row parity")
    initial = rows((out/"IS_Figure2_candidate_summary.tsv").read_bytes(), "\t")
    own = rows((out/"selfcheck.csv").read_bytes(), ",")
    rels = ["phase3","30x"]
    ids = sorted(set.intersection(*[{x["candidate"] for x in initial if x["release"]==rel and x["all_three_bands"]=="True"} for rel in rels]))
    require(ids==["rs10827532","rs12251391","rs34796844","rs4534521","rs606623"],"candidate identity")
    arows = [x for x in initial if x["candidate"] in ids and x["release"] in rels]
    a = {(x["release"],x["candidate"]):float(x["max_abs_gap_over_max_se"]) for x in arows}
    brows = [x for x in own if x["rsid"] in ids and x["release"] in rels and x["prior"]=="True" and x["duplicate"]=="False"]
    b = {(x["release"],x["rsid"],x["pop"]):float(x["score"]) for x in brows}
    require(len(a)==len(arows)==10 and len(b)==len(brows)==20, "key cardinality")
    require(all(abs(x)<=1.96 for x in a.values()) and all(abs(x)>1.96 for x in b.values()),"descriptive score contract")
    require(all(x["passed"]=="False" for x in brows),"published check status")
    with (out/"Figure2_companion_plot_data.csv").open("w",newline="") as f:
        w=csv.writer(f)
        w.writerow(["release","rsid","initial_max_abs_score","EAS_own_score","EUR_own_score"])
        for rel in rels:
            for rs in ids:
                w.writerow([rel,rs,a[rel,rs],b[rel,rs,"EAS"],b[rel,rs,"EUR"]])
    fig,axs=plt.subplots(1,2,figsize=(11,5.6),layout="constrained",sharey=True)
    y=list(range(5))
    for ax in axs:
        ax.axvspan(-1.96 if ax is axs[1] else 0,1.96,color="#e4e8ec",zorder=0)
        ax.axvline(1.96,color="#666666",ls="--",lw=1)
        ax.set_yticks(y,ids)
        if ax is axs[0]:
            ax.invert_yaxis()
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="x",alpha=.15)
    for j,rel in enumerate(rels):
        off=(j-.5)*.18
        axs[0].scatter([a[rel,rs] for rs in ids],[v+off for v in y],label=rel,marker=["o","s"][j],facecolors="none",edgecolors=["#245a81","#925e25"][j],s=65)
        for p,pop in enumerate(["EAS","EUR"]):
            axs[1].scatter([b[rel,rs,pop] for rs in ids],[v+off+(p-.5)*.38 for v in y],label=rel+" "+pop,marker=["o","s"][j],facecolors="none",edgecolors=["#245a81","#925e25"][p],s=55)
    axs[0].set(xlim=(0,2.4),xlabel="Maximum absolute descriptive score",title="A  Initial screen: 10/10 candidate-release pairs")
    axs[1].axvline(-1.96,color="#666666",ls="--",lw=1)
    axs[1].axvline(0,color="#999999",lw=.7)
    axs[1].set(xlim=(-5.6,5.6),xlabel="Signed own-coefficient discrepancy score",title="B  Added check: 0/20 population-release checks")
    for ax in axs:
        ax.legend(loc="upper center",bbox_to_anchor=(.5,-.14),ncol=2,frameon=False,fontsize=8)
    fig.suptitle("Restricted shared-effect tagging diagnostics",fontsize=15,fontweight="bold")
    for ext in ["png","svg"]:
        fig.savefig(out/("Figure2_companion."+ext),dpi=300)
    plt.close(fig)
    report={"scientific_status":"HOLD","source_artifacts":PINS,"figure1_selected_rows":len(f1),"family_rows":len(s1),"figure2_common_candidates":ids,"initial_pass":10,"own_pass":0,"own_total":20,"matplotlib":matplotlib.__version__,"scope":"Assembly from archived data, not fresh association or independent validation. Gray bands descriptive, not confidence intervals. Reference releases share participants."}
    (out/"assembly_report.json").write_text(json.dumps(report,indent=2),encoding="utf-8")
    print(json.dumps(report))

if __name__=="__main__":
    main()
