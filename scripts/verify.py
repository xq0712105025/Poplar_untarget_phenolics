#!/usr/bin/env python3
"""Run isolated four-file, empty-intersection, polarity and duplicate-hit checks."""
import tempfile
from pathlib import Path
import pandas as pd
from analyze import run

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

if __name__=='__main__':verify()
