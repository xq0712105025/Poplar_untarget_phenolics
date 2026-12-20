#!/usr/bin/env python3
"""Deterministic volcano intersection, exact GNPS matching, and directional ORA."""
import argparse, hashlib, json, re
from pathlib import Path
from decimal import Decimal, InvalidOperation
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from openpyxl import load_workbook
from openpyxl.styles import Alignment, Font, PatternFill

from classify import classify_run, FIELDS, UNKNOWN, valid_np, VERSION
from annotation_export import all_gnps_fold_changes, with_conventional_names, NAME_VERSION

EC = ['Category','Foreground_hits','Foreground_total','Background_hits','Background_total','Fold_enrichment','Odds_ratio','P_value','FDR_BH','MinusLog10FDR']

def scan_id(value):
    try:
        n = Decimal(str(value).strip())
        if not n.is_finite() or n != n.to_integral_value(): raise ValueError()
        return str(int(n))
    except (InvalidOperation, ValueError):
        raise ValueError(f'Invalid integer Scan ID: {value!r}')

def read_table(path):
    p = Path(path)
    return pd.read_excel(p) if p.suffix.lower() in ['.xlsx','.xls'] else pd.read_csv(p,sep='\t' if p.suffix.lower() in ['.tsv','.txt'] else ',',low_memory=False)

def annotation_type(name):
    if pd.isna(name) or not str(name).strip(): return 'Unannotated'
    s = str(name).lstrip(' "\'').lower()
    if s.startswith('conjugate of'): return 'Network propagated conjugate'
    if s.startswith('suspect related'): return 'Suspect related annotation'
    if any(t in s for t in ['analog of','analogue of','putative analog','propagated']): return 'Other tentative annotation'
    return 'Direct library match (putative)'

def enrich(fg,bg,col):
    bg=bg.loc[bg[col].map(valid_np).astype(bool)].copy()
    fg=fg[fg.Scan_ID.isin(bg.Scan_ID)]
    if fg.empty or bg.empty: return pd.DataFrame(columns=EC)
    def labels(v):
        s=str(v).strip()
        if s.startswith('['):
            try: return set(str(x).strip() for x in json.loads(s.replace("'",'"')) if valid_np(str(x)))
            except (ValueError,TypeError): pass
        return set(x.strip() for x in s.split(';') if valid_np(x))
    bs=bg[col].map(labels);fs=fg[col].map(labels);N=len(bg);n=len(fg);rows=[]
    for cat in sorted(set().union(*bs)):
        K=sum(cat in a for a in bs);k=sum(cat in a for a in fs)
        table=[[k,n-k],[K-k,N-K-n+k]]
        assert min(sum(table,[]))>=0
        odds,p=fisher_exact(table,alternative='greater')
        rows.append([cat,k,n,K,N,(k/n)/(K/N),odds,p])
    o=pd.DataFrame(rows,columns=EC[:8]);p=o.P_value.to_numpy();ix=np.argsort(p)
    q=np.minimum.accumulate((p[ix]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]
    adjusted=np.empty(len(p));adjusted[ix]=np.minimum(q,1)
    o['FDR_BH']=adjusted;o['MinusLog10FDR']=-np.log10(np.maximum(adjusted,1e-300))
    return o.sort_values(['FDR_BH','P_value','Category'])

def workbook(path,sheets):
    with pd.ExcelWriter(path,engine='openpyxl') as w:
        for name,frame in sheets.items():
            frame.to_excel(w,sheet_name=name,index=False);s=w.sheets[name];s.freeze_panes='A2';s.auto_filter.ref=s.dimensions
            for c in s[1]:c.font=Font(bold=True,color='FFFFFF');c.fill=PatternFill('solid',fgColor='24556B')
            for col in s.columns:
                s.column_dimensions[col[0].column_letter].width=65 if col[0].value in ['Description','Compound_Name','Recommendation'] else 23
            for row in s.iter_rows(min_row=2):
                for c in row:
                    if isinstance(c.value,str): c.alignment=Alignment(vertical='top',wrap_text=True)

def run(cfg):
    paths=[Path(p).resolve() for p in cfg['volcano_files']]
    if len(paths)<2: raise ValueError('Provide at least two volcano tables (normally 3 or 4).')
    labels=cfg.get('labels') or [p.stem for p in paths]
    if len(set(labels))!=len(paths) or len(labels)!=len(paths):raise ValueError('Labels must be unique and match file count.')
    out=Path(cfg['output_dir']).resolve();out.mkdir(parents=True,exist_ok=True)
    frames=[];source_stats=[]
    metrics=['FC','log2(FC)','raw.pval','-log10(p)']
    for p,label in zip(paths,labels):
        a=read_table(p)
        if a.shape[1]<5 or any(c not in a for c in metrics):raise ValueError(f'Missing required columns in {p.name}: {metrics}')
        first=a.iloc[:,0]
        if first.isna().any() or first.astype(str).duplicated().any(): raise ValueError(f'Blank/duplicate full feature keys in {p.name}; resolve explicitly before merging.')
        a=a.copy();a.index=first.astype(str) # Match full first-column value exactly; do not match m/z or scan alone.
        a=a[metrics].apply(pd.to_numeric,errors='raise')
        if a.isna().any().any() or not np.isfinite(a.to_numpy()).all(): raise ValueError(f'Missing/nonfinite numerical values in {p.name}; review explicitly.')
        if (a.FC<=0).any() or ((a['raw.pval']<0)|(a['raw.pval']>1)).any():raise ValueError(f'Invalid FC/p value in {p.name}')
        frames.append(a);source_stats.append((label,len(a),int((a['log2(FC)']>0).sum()),int((a['log2(FC)']<0).sum())))
    keys=sorted(set.intersection(*(set(a.index) for a in frames)));n=len(keys)
    b=pd.DataFrame({'Original_Feature':pd.Series(keys,dtype='string')})
    b['Scan_ID']=pd.Series([scan_id(s.split('/')[0]) for s in keys],dtype='object')
    if b.Scan_ID.duplicated().any():raise ValueError('Multiple full features share a Scan ID; resolve before GNPS matching.')
    b['mz']=b.Original_Feature.str.extract(r'/([\d.]+)mz',expand=False).astype(float)
    b['RT_min']=b.Original_Feature.str.extract(r'/([\d.]+)min',expand=False).astype(float)
    for label,a in zip(labels,frames):
        b[label+'_log2FC']=a.loc[keys,'log2(FC)'].to_numpy();b[label+'_rawP']=a.loc[keys,'raw.pval'].to_numpy()
    fc=b[[l+'_log2FC' for l in labels]]
    b['Mean_log2FC']=fc.mean(axis=1);b['Min_rawP']=b[[l+'_rawP' for l in labels]].min(axis=1)
    b['Direction']=np.select([(fc>0).all(axis=1),(fc<0).all(axis=1)],['Up','Down'],default='Mixed')
    # Empty intersection must not be assigned all-up by vacuous truth.
    mode=cfg.get('mode');suffix='_'+mode if mode else ''
    ip=out/f'intersection_{n}_{"".join(chr(65+i) for i in range(len(paths)))}_from_{len(paths)}_files{suffix}.xlsx'
    if ip.exists() and not cfg.get('overwrite',False):raise ValueError('Intersection output exists; use a fresh output_dir or explicitly authorized overwrite=true.')
    from openpyxl import Workbook
    w=Workbook();s=w.active;s.title=f'Intersection_{n}'
    for k,(label,a) in enumerate(zip(labels,frames)):
        start=k*5+1;s.merge_cells(start_row=1,start_column=start,end_row=1,end_column=start+4);s.cell(1,start,label)
        for j,h in enumerate(['Feature']+metrics):s.cell(2,start+j,h)
        for i,(key,row) in enumerate(zip(keys,a.loc[keys].itertuples(index=False,name=None)),3):
            for j,v in enumerate((key,*row)):s.cell(i,start+j,v)
    for row in s.iter_rows(min_row=1,max_row=2):
        for c in row:c.font=Font(bold=True,color='FFFFFF');c.fill=PatternFill('solid',fgColor='24556B')
    for k in range(len(paths)*5):s.column_dimensions[__import__('openpyxl').utils.get_column_letter(k+1)].width=35 if k%5==0 else 16
    s.freeze_panes='B3';s.auto_filter.ref=f'A2:{__import__("openpyxl").utils.get_column_letter(len(paths)*5)}{n+2}';w.save(ip)
    # Reload exported intersection and compare EVERY numeric cell and key to source.
    check=load_workbook(ip,data_only=True).active
    for k,a in enumerate(frames):
        for i,key in enumerate(keys,3):
            assert check.cell(i,k*5+1).value==key
            for j,v in enumerate(a.loc[key],2):assert np.isclose(check.cell(i,k*5+j).value,v,rtol=1e-12,atol=1e-15)
    report={'intersection_file':str(ip),'intersection_count':n,'directions':b.Direction.value_counts().to_dict(),'source_counts':source_stats}
    overlap_sheets={}
    if cfg.get('venn_diagram',True):
        from plot_feature_overlap import export_overlap
        tables,files=export_overlap(frames,labels,out,overwrite=cfg.get('overwrite',False))
        overlap_sheets=dict(zip(('Venn_Membership','Venn_Region_Counts','Venn_Line_Summary'),tables))
        report['feature_overlap_files']=files
        report['feature_overlap_summary']=tables[2].to_dict('records')
        assert int(tables[1].loc[(tables[1].Scope=='All') & (tables[1].Number_of_lines==len(labels)), 'Feature_count'].sum())==n
    if not cfg.get('gnps_file'):
        print(json.dumps(report));return report
    if mode not in ['positive','negative']:raise ValueError('Set mode explicitly to positive or negative before GNPS QC.')
    gp=Path(cfg['gnps_file']).resolve();g=read_table(gp)
    needed=['#Scan#','Compound_Name','MQScore','SharedPeaks','MZErrorPPM']
    if any(c not in g for c in needed):raise ValueError(f'GNPS requires {needed}')
    g=g.rename(columns={'#Scan#':'Scan_ID','npclassifier_class':'NP_Class','npclassifier_superclass':'NP_Superclass','npclassifier_pathway':'NP_Pathway'})
    g['Scan_ID']=g.Scan_ID.map(scan_id)
    if g.Scan_ID.duplicated().any():
        g[g.Scan_ID.duplicated(False)].to_csv(out/'GNPS_duplicate_scans_review.csv',index=False)
        raise ValueError('GNPS contains multiple rows per Scan ID; review exported duplicate rows and choose a documented ranking, never silently discard hits.')
    for c in ['MQScore','SharedPeaks','MZErrorPPM']:g[c]=pd.to_numeric(g[c],errors='coerce')
    sign=1 if mode=='positive' else -1
    charge=pd.to_numeric(g.get('SpecCharge',pd.Series(np.nan,index=g.index)),errors='coerce')
    names=g.Compound_Name.fillna('').astype(str)
    positive=names.str.contains(r'\[M[^\]]*\]\+|\bM\+H|\bM\+Na|\bM\+NH4',regex=True)
    negative=names.str.contains(r'\[M[^\]]*\]-|\bM-H',regex=True)
    polarity=pd.Series('Unknown',index=g.index)
    polarity.loc[positive & ~negative]='positive';polarity.loc[negative & ~positive]='negative'
    # Query charge establishes acquisition polarity; explicit opposite library labels are excluded.
    compatible=((charge*sign>0) | (charge.isna() & polarity.eq(mode))) & ~polarity.eq('negative' if mode=='positive' else 'positive')
    g['Polarity_Status']=np.where(compatible,'Compatible',np.where((charge*sign<0)|polarity.eq('negative' if mode=='positive' else 'positive'),'Conflict','Unknown'))
    g['Annotation_Type']=g.Compound_Name.map(annotation_type)
    qc=(g.MQScore>=cfg.get('min_score',.75))&(g.SharedPeaks>=cfg.get('min_peaks',6))&(g.MZErrorPPM.abs()<=cfg.get('max_ppm',10))&compatible&g.Annotation_Type.ne('Unannotated')
    g['High_Confidence']=np.where(qc,'Yes','No')
    g['QC_Failure_Reason']=['; '.join(t for ok,t in [(pd.notna(r.MQScore) and r.MQScore>=cfg.get('min_score',.75),'MQScore'),(pd.notna(r.SharedPeaks) and r.SharedPeaks>=cfg.get('min_peaks',6),'SharedPeaks'),(pd.notna(r.MZErrorPPM) and abs(r.MZErrorPPM)<=cfg.get('max_ppm',10),'MZErrorPPM'),(r.Polarity_Status=='Compatible','Polarity'),(r.Annotation_Type!='Unannotated','No name')] if not ok) for r in g.itertuples()]
    for c in ['Adduct','IonMode','Formula','InChIKey','NP_Superclass','NP_Class','NP_Pathway','SpectrumID','SpecMZ']:
        if c not in g:g[c]=np.nan
    g,taxonomy=classify_run(g)
    g['Library_USI']=g.SpectrumID.map(lambda x:'mzspec:GNPS:GNPS-LIBRARY:'+str(x) if pd.notna(x) else '')
    all_gnps = all_gnps_fold_changes(g, frames, labels, scan_id, cfg.get('precursor_review_da',.02))
    ac=['Compound_Name','Annotation_Type','High_Confidence','QC_Failure_Reason','Polarity_Status','MQScore','SharedPeaks','MZErrorPPM','Adduct','IonMode','Formula','InChIKey','NP_Superclass','NP_Class','NP_Pathway','Library_USI','SpecMZ']+FIELDS
    d=b.merge(g[['Scan_ID']+ac],on='Scan_ID',how='left',validate='one_to_one',indicator=True)
    d['GNPS_Matched']=np.where(d['_merge'].eq('both'),'Yes','No');d=d.drop(columns='_merge')
    d.loc[d.GNPS_Matched.eq('No'),FIELDS]=[UNKNOWN,UNKNOWN,'No GNPS match','No annotation available','Unclassified']
    d['Precursor_difference_Da']=d.mz-pd.to_numeric(d.SpecMZ,errors='coerce')
    mismatch=d[d.Precursor_difference_Da.abs()>cfg.get('precursor_review_da',.02)]
    if len(mismatch):
        mismatch.to_excel(out/'ID_precursor_mismatch_review.xlsx',index=False)
        raise ValueError('Scan IDs matched but precursor masses disagree; review possible MZmine renumbering/run mismatch before annotating.')
    matched=d[d.GNPS_Matched=='Yes'];hc=d[d.High_Confidence=='Yes'];direct=hc[hc.Annotation_Type.eq('Direct library match (putative)')]
    legacy=d[d.Annotation_Type.eq('Direct library match (putative)')]
    full=g[g.High_Confidence.eq('Yes')&g.Annotation_Type.eq('Direct library match (putative)')]
    notes=[('Method','Exact full first-column intersection; exact integer Scan ID before slash matched to GNPS #Scan#. No additional differential p/FC threshold.'),('Mode',mode),('Direction','Up: every supplied log2FC >0; Down: every log2FC <0; Mixed: any discordance or zero. Mixed excluded from directional ORA.'),('QC',f'MQScore >= {cfg.get("min_score",.75)}, SharedPeaks >= {cfg.get("min_peaks",6)}, abs(MZErrorPPM) <= {cfg.get("max_ppm",10)}; polarity compatible. High_Confidence is a spectral QC flag, not a confirmed structure.'),('Reference enrichment','*_Enrich: HY5-compatible background includes all direct putative library annotations among common features with assigned category; foreground is QC-passing direction-specific direct matches. Unequal QC filtering is a possible bias; exploratory only.'),('Recommended sensitivity','*_QCCommon: same QC applied to foreground and common-feature background. Tests directional association within annotated common features, not enrichment versus all measured metabolites.'),('Full background','*_FullBG: all QC-passing direct annotations in supplied GNPS file; absent a full measured-feature table this is exploratory. Do not substitute previous-run or opposite-polarity IDs.'),('Statistics','One-sided Fisher exact greater; BH FDR separately per sheet across ALL categories in each background, including zero foreground hits. Counting unit is Scan ID, not unique molecule. Empty foreground/background: not calculable, never p=0.'),('Categories','Use a single run-wide taxonomy for all foregrounds and backgrounds. If either NP_Class or NP_Pathway is missing on any direct annotation, use the local name-rule taxonomy throughout; preserve input NP labels separately. Unclassified excluded from ORA denominators and reported. Local pathways are broad family bins, not NPClassifier/KEGG pathways or demonstrated biosynthetic flux.'),('Summary statistics','Mean_log2FC is arithmetic mean; Min_rawP is descriptive minimum, not combined significance. No synthetic statistics or assumed p-value cutoff.'),('Identity','Preserve all hits and non-hits. Conjugates/suspects are not confirmed parent structures. Leave unavailable formulas/InChIKeys blank; do not repurpose INCHI_AUX or copy suspect predicted formulas as confirmed.'),('Source checks','Every exported intersection numerical value checked against source after Excel reload; unique full keys and Scan IDs enforced. GNPS precursor m/z agreement checked within documented tolerance.')]
    notes.append(('Taxonomy used',taxonomy))
    notes.append(('Classification evidence','See Analysis_Class, Analysis_Pathway, Classification_Source, Classification_Basis and Classification_Confidence. Local rules are conditional on putative library names; no identity confirmation or structure prediction. Non-direct annotations are not classified.'))
    notes.append(('Classification flow','Optional three-level count-based Sankey: QC-passing direct Up/Down features; one path per Scan ID, missing/ambiguous hierarchies retained explicitly; no Cartesian pairing or abundance weighting. Local hierarchies are not NPClassifier.'))
    notes.append(('All GNPS fold changes','GNPS_All_FoldChanges retains every GNPS row before QC and outside the common intersection. Per comparison: original Feature, FC, log2(FC), raw.pval, -log10(p), membership and precursor difference. Blank means absent from a prescreened list, not FC=1, no change or biological absence. These are contrast values, not replicate abundances.'))
    notes.append(('Conventional names','Conventional_Name immediately follows Compound_Name in annotation sheets. Presentation-only cleanup of reported names and supplied synonyms; retain suspect/conjugate/analogue qualifiers and mass shifts. Leave unsupported structural/catalogue names blank; never change raw names, QC or classification. Rule version: '+NAME_VERSION))
    notes.append(('Parameters',json.dumps(cfg,ensure_ascii=False)))
    notes.append(('Feature overlap','All uses every prescreened feature in each volcano table; Up/Down use signed log2FC per line. Regions are exclusive; counts reflect full feature identifiers, not structures or metabolite abundance. Venn areas are schematic; 5+ lines use UpSet. Line_ID maps membership columns/region codes to comparison labels.'))
    sheets={'README':pd.DataFrame(notes,columns=['Item','Description'])}
    sheets['GNPS_All_FoldChanges']=all_gnps
    sheets.update(overlap_sheets)
    summary=[('All common features',n),('GNPS file unique scans',len(g)),('GNPS matched',len(matched)),('Unmatched',n-len(matched))]
    for dr in ['Up','Down','Mixed']:
        sub=d[d.Direction.eq(dr)];sheets[f'{dr}_All_{len(sub)}']=sub
        summary.extend([(dr+' features',len(sub)),(dr+' GNPS matches',int(sub.GNPS_Matched.eq('Yes').sum())),(dr+' QC matches',int(sub.High_Confidence.eq('Yes').sum()))])
    sheets[f'GNPS_Matched_{len(matched)}']=matched;sheets['Unmatched']=d[d.GNPS_Matched=='No']
    coverage=[]
    for dr in ['Down','Up']:
        fg=direct[direct.Direction.eq(dr)];sheets[dr+'_HC']=hc[hc.Direction.eq(dr)];sheets[dr+'_Direct']=fg
        summary.append((dr+' QC direct',len(fg)))
        for label,col in [('Pathway','Analysis_Pathway'),('Class','Analysis_Class')]:
            for ending,bg in [('Enrich',legacy),('QCCommon',direct),('FullBG',full)]:
                result=enrich(fg,bg,col)
                result['Taxonomy']=taxonomy
                sheets[f'{dr}_{label}_{ending}']=result
                coverage.append((dr,label,ending,taxonomy,len(fg),int(fg[col].map(valid_np).sum()),len(bg),int(bg[col].map(valid_np).sum()),'Calculated' if len(result) else 'Not calculable'))
    summary.extend([('Taxonomy used',taxonomy),('QC direct classified (common)',int(direct.Analysis_Class.map(valid_np).sum())),('QC direct unclassified (common)',int((~direct.Analysis_Class.map(valid_np).astype(bool)).sum())),('QC direct classified (full GNPS)',int(full.Analysis_Class.map(valid_np).sum())),('QC direct unclassified (full GNPS)',int((~full.Analysis_Class.map(valid_np).astype(bool)).sum()))])
    sheets['Classification_Coverage']=pd.DataFrame(coverage,columns=['Direction','Level','Background','Taxonomy','Foreground_all','Foreground_classified','Background_all','Background_classified','Status'])
    sheets['Summary']=pd.DataFrame(summary,columns=['Metric','Value']);sheets['GNPS_Raw_Matched']=g[g.Scan_ID.isin(b.Scan_ID)];sheets['GNPS_Background_QC_Direct']=full
    sheets['PBJ_Plan']=pd.DataFrame([('Reporting','Describe features and putative annotations; report Up/Down/Mixed, matching coverage, QC rule, backgrounds and FDR. Do not claim pathway activation or significant metabolite changes without supporting thresholds/validation.'),('Priority','Review extreme fold changes using raw peak areas and WT detection; validate key identities using standards. Small foregrounds (<3) are particularly exploratory.')],columns=['Item','Recommendation'])
    ap=out/(cfg.get('analysis_filename') or 'Poplar_untarget_phenolics_'+mode+'_analysis.xlsx')
    if ap.resolve()==ip.resolve():raise ValueError('Output filenames must differ')
    if ap.exists() and not cfg.get('overwrite',False):raise ValueError('Analysis output exists; use a fresh output_dir or explicitly authorized overwrite=true.')
    if cfg.get('classification_flow',True):
        from plot_classification_flow import flow_records, flow_counts, render_flows
        flow=flow_records(direct,taxonomy)
        counts=flow_counts(flow)
        assert len(flow)==int(direct.Direction.isin(['Up','Down']).sum())
        sheets['Flow_Features']=flow
        sheets['Flow_Counts']=counts
        report['classification_flow_files']=render_flows(flow,taxonomy,out,prefix=ap.stem+'_flow')
        report['classification_flow_status']=[{'Direction':dr,'Total':int((flow.Direction==dr).sum()),'Fully_classified':int(((flow.Direction==dr)&(flow.Hierarchy_status=='Classified')).sum())} for dr in ['Up','Down']]
    sheets={sn:with_conventional_names(frame) for sn,frame in sheets.items()}
    workbook(ap,sheets)
    for sn,frame in sheets.items():assert len(pd.read_excel(ap,sheet_name=sn))==len(frame)
    assert len(matched)==len(set(b.Scan_ID)&set(g.Scan_ID))
    report.update(analysis_file=str(ap),matched=len(matched),matches_by_direction=matched.Direction.value_counts().to_dict(),qc_by_direction=hc.Direction.value_counts().to_dict(),direct_by_direction=direct.Direction.value_counts().to_dict())
    report.update(all_gnps_rows=len(all_gnps), conventional_name_version=NAME_VERSION, taxonomy=taxonomy, classification_rule_version=VERSION, classification_coverage=coverage)
    provenance={'inputs':[{ 'file':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in paths+[gp]],'report':report,'configuration':cfg}
    (out/'analysis_provenance.json').write_text(json.dumps(provenance,indent=2,ensure_ascii=False))
    print(json.dumps(report,ensure_ascii=False));return report

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--config',required=True);args=parser.parse_args()
    run(json.loads(Path(args.config).read_text()))
