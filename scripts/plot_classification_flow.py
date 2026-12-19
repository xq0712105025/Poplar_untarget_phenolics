#!/usr/bin/env python3
"""Three-level direction-specific alluvial figure; one scan, one nonduplicated path."""
import argparse
from collections import Counter
import json
from pathlib import Path
import textwrap
import pandas as pd
from classify import VERSION, UNKNOWN, valid_np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.path import Path as MPath
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.colors import to_rgb

# Explicit local taxonomy only: not NPClassifier superclass assignments.
LOCAL_SUPERCLASS = {
    "Hydroxycinnamic acids and derivatives":"C6–C3 phenylpropanoids",
    "Coumarins":"Coumarin family",
    **dict.fromkeys(["Flavonols","Flavones","Flavanones","Dihydroflavonols",
                      "Flavan-3-ols","Anthocyanins and anthocyanidins"],"Flavonoids"),
    "Salicinoids":"Phenolic glycosides",
    "Benzenoids":"Simple benzenoids",
    "Phenylethanoids":"C6–C2 aromatics",
    "Phenylalanine derivatives":"Phenylalanine-related compounds",
    "Organic acids":"Non-lipid organic acids",
    "Lipids and lipid derivatives":"Lipids",
    "Sugars and sugar phosphates":"Carbohydrates",
    "Nucleosides, nucleotides and nucleotide sugars":"Nucleotide-related compounds",
    "Other amino acids and derivatives":"Amino acid derivatives",
}
PALETTE = ["#437AA5","#B66BA1","#38A38C","#E2A33B","#A36D50","#7E80C2",
           "#609A4A","#C86D63","#3F9EBB","#9479AA","#838A93","#ABA045"]
COLS=["Direction","Scan_ID","Compound_Name","Pathway","Superclass","Class",
      "Taxonomy","Hierarchy_status","Hierarchy_basis"]

def single_label(value):
    """Do not synthesize links from unpaired multi-label cells."""
    if not valid_np(value):
        return "", "Missing"
    s=str(value).strip()
    if s.startswith("["):
        labels=json.loads(s.replace("'",'"'))
    else:
        labels=s.split(";")
    labels=sorted(set(str(x).strip() for x in labels if valid_np(x)))
    return (labels[0],"Single") if len(labels)==1 else ("","Ambiguous")

def flow_records(direct, taxonomy):
    """Consume QC-passing direct features only. All remain represented once."""
    rows=[]
    for r in direct.itertuples(index=False):
        if r.Direction not in ("Up","Down"): continue
        if taxonomy==VERSION:
            p,c=r.Analysis_Pathway,r.Analysis_Class
            s=LOCAL_SUPERCLASS.get(c)
            # Broader figure-only grouping; do not change enrichment.
            if p=="Flavonoid families":p="Phenylpropanoid-related families"
            if not (valid_np(p) and valid_np(c) and s):
                p=s=c=UNKNOWN; status="Unclassified"; basis="No supported local hierarchy"
            else:
                status="Classified";basis="Local figure hierarchy from "+str(r.Analysis_Pathway)+"; "+r.Classification_Basis
        else:
            parts=[single_label(x) for x in (r.NP_Pathway,r.NP_Superclass,r.NP_Class)]
            if any(st=="Ambiguous" for _,st in parts):
                p=s=c="Ambiguous hierarchy";status="Ambiguous";basis="Unpaired multiple labels; no Cartesian product"
            elif parts[0][1]!="Single" or parts[2][1]!="Single":
                p=s=c=UNKNOWN;status="Unclassified";basis="Missing supplied pathway or class"
            elif parts[1][1]!="Single":
                p,s,c=parts[0][0],"Unresolved superclass",parts[2][0]
                status="Incomplete";basis="Supplied pathway/class; superclass missing"
            else:
                p,s,c=[v for v,_ in parts];status="Classified";basis="Supplied single NPClassifier labels"
        rows.append([r.Direction,str(r.Scan_ID),r.Compound_Name,p,s,c,taxonomy,status,basis])
    frame=pd.DataFrame(rows,columns=COLS)
    if frame.Scan_ID.duplicated().any():raise ValueError("Duplicate Scan IDs in classification-flow input")
    return frame

def flow_counts(records):
    cols=["Direction","Pathway","Superclass","Class","Taxonomy","Hierarchy_status"]
    if records.empty:return pd.DataFrame(columns=cols+["Feature_count"])
    counts=records.groupby(cols,dropna=False,sort=True).size().reset_index(name="Feature_count")
    assert counts.Feature_count.sum()==len(records)
    return counts

def tree_paths(records):
    counts=Counter(tuple(x) for x in records[["Pathway","Superclass","Class"]].itertuples(index=False,name=None))
    nodes=[Counter() for _ in range(3)]
    for key,n in counts.items():
        for i in range(3):nodes[i][key[:i+1]]+=n
    order=[]
    for i,layer in enumerate(nodes):
        if i==0: order.append(sorted(layer,key=lambda k:(k[0] in (UNKNOWN,"Ambiguous hierarchy"),-layer[k],k)))
        else:
            order.append([k for parent in order[-1] for k in sorted(layer,key=lambda x:(-layer[x],x)) if k[:-1]==parent])
    assert all(sum(c.values())==len(records) for c in nodes)
    return nodes,order

def panel_geometry(records):
    nodes,order=tree_paths(records)
    n=len(records); gap=max(1.8,n*.018)
    span=max([n+gap*max(0,len(layer)-1) for layer in order]+[1])
    # At least 0.48 inches for the closest label centres, including wrapped captions.
    closest=min([float(nodes[i][a]+nodes[i][b])/2+gap for i,layer in enumerate(order)
                 for a,b in zip(layer,layer[1:])]+[span])
    h=max(1.5,span/closest*.55)
    return nodes,order,gap,span,h

def label_name(s,n,width):
    return textwrap.fill(f"{s} ({n})",width=width,break_long_words=False,break_on_hyphens=False)

def ribbon(ax,x0,x1,y0,y1,h,color):
    dx=(x1-x0)*.48
    verts=[(x0,y0),(x0+dx,y0),(x1-dx,y1),(x1,y1),
           (x1,y1+h),(x1-dx,y1+h),(x0+dx,y0+h),(x0,y0+h),(x0,y0)]
    codes=[MPath.MOVETO]+[MPath.CURVE4]*3+[MPath.LINETO]+[MPath.CURVE4]*3+[MPath.CLOSEPOLY]
    ax.add_patch(PathPatch(MPath(verts,codes),facecolor=color,edgecolor="none",alpha=.43,zorder=1))

def paint(ax,records,taxonomy,direction,colors):
    nodes,order,gap,span,h=panel_geometry(records)
    n=len(records); complete=int(records.Hierarchy_status.eq("Classified").sum())
    ax.set_xlim(0,1); ax.set_ylim(span+gap*.8,-gap*.8);ax.axis("off")
    title=f"{'A' if direction=='Up' else 'B'}   {'Increased' if direction=='Up' else 'Decreased'} features"
    ax.text(0,1.10,title,transform=ax.transAxes,fontsize=15,fontweight="bold",ha="left")
    ax.text(1,1.10,f"{n} QC-passing direct features  |  {complete} fully classified",
            transform=ax.transAxes,fontsize=10,ha="right",color="#4C5863")
    headings=("Pathway","Superclass","Class") if taxonomy!=VERSION else ("Pathway family","Superclass (local)","Class (local)")
    for x,t in zip((.005,.405,.785),headings):ax.text(x,1.015,t,transform=ax.transAxes,fontsize=11,fontweight="bold",ha="left")
    if not n:
        ax.text(.5,.5,"No QC-passing direct annotations",transform=ax.transAxes,ha="center",color="#68717A",fontsize=12)
        return
    # Preserve node width as count; use equal gaps but centre each layer.
    pos=[]
    for i,layer in enumerate(order):
        total=n+gap*max(0,len(layer)-1); y=(span-total)/2;p={}
        for k in layer:p[k]=y;y+=nodes[i][k]+gap
        pos.append(p)
    left=[.25,.405,.755]; right=[.263,.595,.768]
    for i in (0,1):
        offsets={k:0 for k in order[i]}
        for child in order[i+1]:
            parent=child[:-1];v=nodes[i+1][child]
            ribbon(ax,right[i],left[i+1],pos[i][parent]+offsets[parent],pos[i+1][child],v,colors[child[0]])
            offsets[parent]+=v
        assert offsets==dict(nodes[i])
    for i,layer in enumerate(order):
        for k in layer:
            y=pos[i][k];v=nodes[i][k];c=colors[k[0]]
            if i==1:
                rgb=to_rgb(c);tint=tuple(.14*q+.86 for q in rgb)
                ax.add_patch(Rectangle((left[i],y),right[i]-left[i],v,facecolor=tint,edgecolor=c,linewidth=.65,zorder=3))
                ax.text((left[i]+right[i])/2,y+v/2,label_name(k[-1],v,25),ha="center",va="center",fontsize=9,
                        color="#202B34",zorder=4,bbox=dict(facecolor="white",alpha=.88,edgecolor="none",pad=1))
            else:
                ax.add_patch(Rectangle((left[i],y),right[i]-left[i],v,facecolor=c,edgecolor="none",zorder=3))
                x=.005 if i==0 else .781
                ax.text(x,y+v/2,label_name(k[-1],v,32),ha="left",va="center",fontsize=9.5,color="#202B34")

def render_flows(records, taxonomy, out, prefix="Classification_flow"):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({"font.family":"DejaVu Sans","svg.fonttype":"none","pdf.fonttype":42})
    dirs=["Up","Down"]
    parts=[records[records.Direction.eq(d)] for d in dirs]
    ordered=records.Pathway.value_counts().sort_index()
    keys=sorted(ordered.index,key=lambda k:(-ordered[k],k))
    colors={k:("#A9ADB2" if k in (UNKNOWN,"Ambiguous hierarchy") else PALETTE[i%len(PALETTE)]) for i,k in enumerate(keys)}
    paths=[]
    for indices,name in [([0],"Up"),([1],"Down"),([0,1],"Up_Down")]:
        heights=[panel_geometry(parts[i])[-1]+1.05 for i in indices]
        fig,axs=plt.subplots(len(indices),1,figsize=(14.6,sum(heights)+.5),gridspec_kw={"height_ratios":heights},squeeze=False)
        fig.subplots_adjust(left=.027,right=.973,top=1-.70/fig.get_figheight(),bottom=.58/fig.get_figheight(),hspace=.44)
        for ax,i in zip(axs[:,0],indices):paint(ax,parts[i],taxonomy,dirs[i],colors)
        foot=("Local name-based hierarchy (not NPClassifier); " if taxonomy==VERSION else "Supplied NPClassifier taxonomy; ")
        fig.text(.027,.18/fig.get_figheight(),foot+"counts are LC–MS Scan IDs, not unique compounds. Ribbon widths scale independently within each panel.",
                 fontsize=9,color="#505C66")
        for ext in ("png","svg"):
            target=out/f"{prefix}_{name}.{ext}"
            fig.savefig(target,dpi=300,facecolor="white",bbox_inches="tight",pad_inches=.16)
            paths.append(str(target))
        plt.close(fig)
    return paths

def from_workbook(path,out):
    f=pd.ExcelFile(path)
    summary=pd.read_excel(f,sheet_name="Summary")
    taxonomy=summary.loc[summary.Metric.eq("Taxonomy used"),"Value"].iloc[0]
    d=pd.concat([pd.read_excel(f,sheet_name=f"{dr}_Direct",dtype={"Scan_ID":str}) for dr in ("Up","Down")],ignore_index=True)
    frame=flow_records(d,taxonomy);out=Path(out);out.mkdir(parents=True,exist_ok=True)
    frame.to_csv(out/"Classification_flow_features.tsv",sep="\t",index=False)
    flow_counts(frame).to_csv(out/"Classification_flow_counts.tsv",sep="\t",index=False)
    return render_flows(frame,taxonomy,out)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--workbook",required=True);parser.add_argument("--output-dir",required=True)
    parser.add_argument("--overwrite",action="store_true")
    args=parser.parse_args()
    if not args.overwrite and list(Path(args.output_dir).glob("Classification_flow_*")):
        parser.error("Flow outputs already exist; select a new directory or explicitly set --overwrite")
    print(json.dumps(from_workbook(args.workbook,args.output_dir),indent=2))
