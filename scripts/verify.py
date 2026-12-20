#!/usr/bin/env python3
"""Run isolated four-file, empty-intersection, polarity and duplicate-hit checks."""
import tempfile
from pathlib import Path
import pandas as pd
from analyze import run, enrich
from classify import classify_run, local_classify, DIRECT, UNKNOWN, VERSION

def verify():
    with tempfile.TemporaryDirectory(prefix='poplar-skill-check-') as tmp:
        t=Path(tmp);paths=[]
        keys=['1/100.0000mz/1.00min','2/200.0000mz/2.00min','3/300.0000mz/3.00min']
        for i in range(4):
            p=t/f'line{i}.csv';fc=[2,-2,(-1 if i==3 else 1)]
            pd.DataFrame({'Feature':keys,'FC':[2**v for v in fc],'log2(FC)':fc,'raw.pval':[.01,.02,.03],'-log10(p)':[2,1.69897,1.522879]}).to_csv(p,index=False);paths.append(str(p))
        gp=t/'gnps.tsv'
        g=pd.DataFrame({'#Scan#':['1.0','2','3'],'Compound_Name':['Test compound [M+H]+','Suspect related to Test [M+H]+','Opposite [M-H]-'],'SpecCharge':[1,1,1],'SpecMZ':[100,200,300],'MQScore':[.9,.9,.9],'SharedPeaks':[8,8,8],'MZErrorPPM':[2,2,2],'npclassifier_class':['Class A','Class B','Class C'],'npclassifier_pathway':['Path A','Path B','Path C']})
        g.to_csv(gp,sep='\t',index=False)
        cfg={'volcano_files':paths,'mode':'positive','gnps_file':str(gp),'output_dir':str(t/'four')}
        r=run(cfg);assert r['directions']=={'Up':1,'Down':1,'Mixed':1};assert r['matched']==3;assert r['qc_by_direction']=={'Up':1,'Down':1};assert r['direct_by_direction']=={'Up':1}
        assert pd.read_excel(r['analysis_file'],sheet_name='Down_Class_Enrich').empty
        # Duplicate GNPS hits must fail instead of losing alternatives.
        pd.concat([g,g.iloc[:1]]).to_csv(gp,sep='\t',index=False)
        try:run({**cfg,'output_dir':str(t/'duplicates')})
        except ValueError as e:assert 'multiple rows per Scan ID' in str(e)
        else:raise AssertionError('Duplicate hits accepted')
        # Empty full-key intersection must remain a valid header-only report.
        g.to_csv(gp,sep='\t',index=False)
        d=pd.read_csv(paths[3]);d['Feature']=['99/100.0000mz/1.00min','98/200.0000mz/2.00min','97/300.0000mz/3.00min'];d.to_csv(paths[3],index=False)
        r=run({**cfg,'output_dir':str(t/'empty')});assert r['intersection_count']==0 and r['matched']==0
    print('Four-file, Mixed, polarity conflict, empty foreground, duplicate GNPS and empty intersection checks passed.')

def verify_fallback():
    expected = [
        ("Chlorogenic acid - 30 eV M-H","Hydroxycinnamic acids and derivatives"),
        ("kaempferol-3-O-rutinoside [M-H]-","Flavonols"),
        ("apigenin-7-glucoside","Flavones"),
        ("naringenin","Flavanones"),
        ("taxifolin","Dihydroflavonols"),
        ("salicortin","Salicinoids"),
        ("gentisic acid 5-O-glucoside","Benzenoids"),
        ("N-Acetyl-L-phenylalanine","Phenylalanine derivatives"),
        ("D-SACCHARIC ACID","Organic acids"),
        ("PE(18:2/0:0)","Lipids and lipid derivatives"),
        ("2-Phenylethyl D-rutinoside","Phenylethanoids"),
        ("UDP-glucose","Nucleosides, nucleotides and nucleotide sugars"),
        ("MEGxp0_000108",UNKNOWN),
        ("quercetin and naringenin",UNKNOWN),
    ]
    for name,category in expected:
        assert local_classify(name,DIRECT)[0] == category,(name,category)
    assert local_classify("Conjugate of quercetin","Network propagated conjugate")[0]==UNKNOWN
    assert local_classify("Suspect related to rutin","Suspect related annotation")[0]==UNKNOWN
    g=pd.DataFrame({"Scan_ID":["1","2","3"],"Compound_Name":["rutin","salicortin","unknown"],"Annotation_Type":[DIRECT]*3,"NP_Class":["Supplied",None,"Supplied"],"NP_Pathway":["Supplied","Supplied","Supplied"]})
    g,taxonomy=classify_run(g);assert taxonomy==VERSION
    assert list(g.Analysis_Class)==["Flavonols","Salicinoids",UNKNOWN]
    assert g.NP_Class.iloc[0]=="Supplied"
    result=enrich(g.iloc[[0,2]],g,"Analysis_Class");assert set(result.Category)=={"Flavonols","Salicinoids"}
    assert (result.Foreground_total==1).all() and (result.Background_total==2).all()
    assert enrich(g.iloc[[2]],g,"Analysis_Class").empty
    g["NP_Class"]="Original class";g["NP_Pathway"]="Original pathway"
    g,taxonomy=classify_run(g);assert taxonomy=="NPClassifier (supplied)" and set(g.Analysis_Class)=={"Original class"}
    print("Fallback taxonomy, all ten target classes, tentative/unknown exclusion, preserved NP labels, consistent denominators and complete NP mode verified.")

def verify_flow():
    from plot_classification_flow import flow_records, flow_counts, tree_paths, render_flows
    f=pd.DataFrame({"Direction":["Up","Up","Down","Down","Mixed"],"Scan_ID":["1","2","3","4","5"],
        "Compound_Name":["a","b","c","d","e"],"NP_Pathway":["P","P","P","P","P"],
        "NP_Superclass":["S","T","S;T",None,"S"],"NP_Class":["A","B","C","D","E"]})
    r=flow_records(f,"NPClassifier (supplied)")
    assert len(r)==4 and set(r.Hierarchy_status)=={"Classified","Incomplete","Ambiguous"}
    assert flow_counts(r).Feature_count.sum()==4
    for dr in ["Up","Down"]:
        nodes,_=tree_paths(r[r.Direction==dr]);assert all(sum(c.values())==2 for c in nodes)
    local=pd.DataFrame({"Direction":["Down","Down","Down"],"Scan_ID":["1","2","3"],"Compound_Name":["a","b","c"],
                        "Analysis_Pathway":["Flavonoid families","Phenylpropanoid-related families",UNKNOWN],
                        "Analysis_Class":["Flavonols","Hydroxycinnamic acids and derivatives",UNKNOWN],
                        "Classification_Basis":["FOL","HCA","No rule"]})
    r=flow_records(local,VERSION);assert len(r)==3 and (r.Pathway=="Phenylpropanoid-related families").sum()==2
    assert (r.Hierarchy_status=="Unclassified").sum()==1
    with tempfile.TemporaryDirectory() as tmp:
        files=render_flows(r,VERSION,tmp)
        assert len(files)==6 and all(Path(f).stat().st_size>0 for f in files)
    print("Flow tests passed: branch counts, ambiguous/missing hierarchy, local grouping, empty direction, PNG/SVG.")

def verify_overlap():
    from plot_feature_overlap import overlap_tables, export_overlap
    for n in (2,3,4,5):
        labels=[f"L{i}" for i in range(n)]
        frames=[pd.DataFrame({"log2(FC)":[1,(-1 if i else 1),0,-2]}, index=["all","discordant","zero",f"unique{i}"]) for i in range(n)]
        m,r,t,c=overlap_tables(frames,labels)
        assert len(m)==n+3
        assert c["All"][(1<<n)-1]==3
        assert c["Up"][(1<<n)-1]==1
        assert c["Down"][(1<<n)-1]==0
        assert all(c["All"][1<<i]==1 for i in range(n))
        assert all(c["Down"][1<<i]==(2 if n==2 and i==1 else 1) for i in range(n))
        with tempfile.TemporaryDirectory() as tmp:
            _,files=export_overlap(frames,labels,tmp)
            assert len(files)==9 and all(Path(f).stat().st_size>0 for f in files)
            try:
                export_overlap(frames,labels,tmp)
            except ValueError: pass
            else: raise AssertionError("Existing overlaps must not be overwritten")
    empty=pd.DataFrame({"log2(FC)":pd.Series(dtype=float)})
    assert not sum(overlap_tables([empty,empty],["A","B"])[3]["All"].values())
    print("Feature overlap tests passed (2–5 lines, zero/discordant/unique/shared, empty, all outputs, overwrite guard).")

if __name__=='__main__':
    from verify_annotation_export import main as verify_annotation_export
    verify_annotation_export()
    verify_overlap()
    verify_flow()
    verify_fallback()
    verify()
