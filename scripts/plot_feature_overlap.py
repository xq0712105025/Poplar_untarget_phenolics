"""Exact volcano-feature overlaps; schematic Venn (2–4 lines), UpSet (5+)."""
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd

SCOPES = ("All", "Up", "Down")
COLORS = ("#a1a8ef", "#ffc28a", "#a9adb0", "#b3e79b")
GEOMETRY = {
    2: [(-.36, 0, .68, .68, 0), (.36, 0, .68, .68, 0)],
    3: [(-.32, .20, .68, .68, 0), (.32, .20, .68, .68, 0), (0, -.35, .68, .68, 0)],
    # Four interleaved broad ellipses: top pair crosses, lower pair is offset.
    # Each of the 15 exclusive regions has a nonzero interior.
    4: [(-.03, .26, 1.13, .65, -43),
        (.03, .26, 1.13, .65, 43),
        (-.40, -.26, 1.13, .65, -43),
        (.40, -.26, 1.13, .65, 43)],
}

def overlap_tables(frames, labels):
    """Use validated indexed volcano tables, not the reduced common-feature table."""
    n = len(labels)
    keys = sorted(set().union(*(set(f.index) for f in frames)))
    membership = pd.DataFrame({"Original_Feature": keys})
    for i, f in enumerate(frames):
        membership[f"Line_{i+1}_log2FC"] = f["log2(FC)"].reindex(keys).to_numpy()
    values = membership.iloc[:, 1:].to_numpy()
    regions, summary, counts_by_scope = [], [], {}
    for scope in SCOPES:
        present = ~np.isnan(values) if scope == "All" else (values > 0 if scope == "Up" else values < 0)
        masks = [sum(1 << i for i, yes in enumerate(row) if yes) for row in present]
        membership[scope+"_Region"] = ["+".join(str(i+1) for i in range(n) if mask & (1 << i)) for mask in masks]
        counts = Counter(m for m in masks if m)
        # Explicit zeros for all regions on Venn diagrams. For large n, observed regions
        # plus singleton and all-line regions, avoiding exponential expansion.
        codes = list(range(1, 1 << n)) if n <= 4 else sorted(set(counts) | {1 << i for i in range(n)} | {(1 << n)-1})
        counts_by_scope[scope] = {m: counts[m] for m in codes}
        for m in codes:
            idx = [i for i in range(n) if m & (1 << i)]
            regions.append([scope, "+".join(str(i+1) for i in idx), " | ".join(labels[i] for i in idx), len(idx), counts[m]])
        for i, label in enumerate(labels):
            total = int(present[:, i].sum())
            unique = counts[1 << i]
            summary.append([scope, i+1, label, total, unique, total-unique, counts[(1 << n)-1]])
            assert total == sum(c for m,c in counts.items() if m & (1 << i))
        assert sum(counts.values()) == int(present.any(axis=1).sum())
    return (membership, pd.DataFrame(regions, columns=["Scope","Region","Lines","Number_of_lines","Feature_count"]),
            pd.DataFrame(summary, columns=["Scope","Line_ID","Line","Total","Exclusive","Shared_with_other_lines","Shared_all_lines"]),
            counts_by_scope)

def venn_plot(counts, labels, scope):
    import matplotlib.pyplot as plt
    from matplotlib.patches import Ellipse, Patch
    from scipy.ndimage import distance_transform_edt
    geom = GEOMETRY[len(labels)]
    fig, ax = plt.subplots(figsize=(8.4, 7.4))
    x, y = np.meshgrid(np.linspace(-1.65, 1.65, 900), np.linspace(-1.65, 1.65, 900))
    mask = np.zeros(x.shape, dtype=np.uint8)
    for i, (cx, cy, w, h, degree) in enumerate(geom):
        rad = np.deg2rad(degree)
        u, v = x-cx, y-cy
        inside = ((u*np.cos(rad)+v*np.sin(rad))/w)**2 + ((-u*np.sin(rad)+v*np.cos(rad))/h)**2 <= 1
        mask |= inside.astype(np.uint8) << i
        ax.add_patch(Ellipse((cx, cy), 2*w, 2*h, angle=degree, facecolor=COLORS[i], alpha=.44, edgecolor="none"))
    # Draw every outline above the transparent fills so region boundaries stay visible.
    for cx, cy, w, h, degree in geom:
        ax.add_patch(Ellipse((cx, cy), 2*w, 2*h, angle=degree, facecolor="none", edgecolor="#202020", lw=1.05))
    for m, count in counts.items():
        d = distance_transform_edt(mask == m)
        assert d.max() > 0, f"Venn geometry missing region {m}"
        loc = np.unravel_index(d.argmax(), d.shape)
        ax.text(x[loc], y[loc], f"{count:,}", ha="center", va="center", fontsize=14 if len(labels)<4 else 12,
                color="#181818", fontweight="medium")
    # Bound the actual ellipses, preventing cropped outlines and preserving aspect ratio.
    extents = [(cx, cy, np.hypot(w*np.cos(np.deg2rad(degree)), h*np.sin(np.deg2rad(degree))),
                np.hypot(w*np.sin(np.deg2rad(degree)), h*np.cos(np.deg2rad(degree))))
               for cx, cy, w, h, degree in geom]
    ax.set(xlim=(min(cx-dx for cx,cy,dx,dy in extents)-.08, max(cx+dx for cx,cy,dx,dy in extents)+.08),
           ylim=(min(cy-dy for cx,cy,dx,dy in extents)-.08, max(cy+dy for cx,cy,dx,dy in extents)+.08),
           aspect="equal")
    ax.axis("off")
    handles = [Patch(facecolor=COLORS[i], alpha=.65, edgecolor="#202020", linewidth=.8, label=f"{lab}  ({sum(c for m,c in counts.items() if m & (1<<i)):,})") for i, lab in enumerate(labels)]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5, .065), ncol=min(2,len(labels)), frameon=False, fontsize=11)
    fig.suptitle(f"{scope} differential features", fontsize=22, fontweight="bold", y=.96)
    fig.text(.5,.895,f"Union: {sum(counts.values()):,}  |  All-line intersection: {counts[(1<<len(labels))-1]:,}",ha="center",fontsize=12)
    fig.text(.5,.035,"Numbers are exclusive region counts; areas are not proportional.",ha="center",fontsize=10,color="#45566a")
    fig.subplots_adjust(top=.87,bottom=.19,left=.07,right=.93)
    return fig

def upset_plot(counts, labels, scope):
    import matplotlib.pyplot as plt
    observed = sorted((m for m in counts if counts[m]), key=lambda m:(-counts[m],m))
    codes = observed[:30]
    fig,(ax,mat) = plt.subplots(2,1,figsize=(max(9,.49*len(codes)+4), max(5,3+.35*len(labels))),
                                  gridspec_kw={"height_ratios":[2,max(1,len(labels)*.26)]},sharex=True)
    ax.bar(range(len(codes)),[counts[m] for m in codes],color="#377eb8")
    for j,m in enumerate(codes): ax.text(j,counts[m],str(counts[m]),ha="center",va="bottom",fontsize=8)
    ax.set_ylabel("Exclusive feature count");ax.margins(y=.15)
    for j,m in enumerate(codes):
        ii=[i for i in range(len(labels)) if m & (1<<i)]
        mat.scatter([j]*len(labels),range(len(labels)),s=15,color="#dce3e8")
        if ii:
            mat.plot([j,j],[min(ii),max(ii)],color="#24556b",lw=1.6)
            mat.scatter([j]*len(ii),ii,s=29,color="#24556b")
    mat.set_yticks(range(len(labels)),labels=[f"{l} ({sum(c for m,c in counts.items() if m & (1<<i)):,})" for i,l in enumerate(labels)])
    mat.set_ylim(len(labels)-.5,-.5);mat.set_xticks([])
    if not codes: ax.text(.5,.5,"No features in this scope",transform=ax.transAxes,ha="center")
    ax.set_xlim(-.6,max(.6,len(codes)-.4))
    fig.suptitle(f"{scope} differential features — UpSet",fontweight="bold",fontsize=17)
    fig.text(.5,.015,f"Showing {len(codes)} of {len(observed)} nonempty regions; union {sum(counts.values()):,}. Full counts in TSV.",ha="center",fontsize=9)
    fig.tight_layout(rect=(0,.04,1,.94))
    return fig

def export_overlap(frames, labels, output_dir, overwrite=False):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams["svg.fonttype"]="none"
    out = Path(output_dir)
    tables = overlap_tables(frames, labels)
    membership, regions, summary, counts = tables
    files = [out/f"Feature_overlap_{s}.{ext}" for s in SCOPES for ext in ("png","svg")]
    files += [out/f"Feature_overlap_{s}.tsv" for s in ("membership","regions","summary")]
    if not overwrite and any(p.exists() for p in files):
        raise ValueError("Feature overlap output exists; use a fresh output_dir or authorize overwrite=true.")
    for scope in SCOPES:
        fig = (venn_plot if len(labels)<=4 else upset_plot)(counts[scope], labels, scope)
        for ext in ("png","svg"):
            fig.savefig(out/f"Feature_overlap_{scope}.{ext}",dpi=300,facecolor="white",bbox_inches="tight")
        plt.close(fig)
    for name,table in zip(("membership","regions","summary"),tables[:3]):
        table.to_csv(out/f"Feature_overlap_{name}.tsv",sep="\t",index=False)
    return tables[:3], [str(p) for p in files]
