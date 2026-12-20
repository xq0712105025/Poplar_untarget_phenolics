"""Regression checks for full-run GNPS export and presentation-only names."""
import pandas as pd
from annotation_export import all_gnps_fold_changes, conventional_name
from analyze import scan_id

def main():
    g=pd.DataFrame({'Scan_ID':['1','2','3'],'Compound_Name':['Sucrose [M-H]-','NCGC00381184-01 [M-H]-','Chlorogenic acid M-H'],'SpecMZ':[100.,200.,300.]})
    def frame(keys):
        return pd.DataFrame({'FC':[2.]*len(keys),'log2(FC)':[1.]*len(keys),'raw.pval':[.01]*len(keys),'-log10(p)':[2.]*len(keys)},index=keys)
    a=frame(['1/100.0000mz/1.00min']);b=frame(['2/200.0000mz/2.00min'])
    x=all_gnps_fold_changes(g,[a,b],['A','B'],scan_id)
    assert len(x)==3 and x.Scan_ID.tolist()==['1','2','3']
    assert x.A_FC.iloc[0]==2 and pd.isna(x.B_FC.iloc[0]) and pd.isna(x.A_FC.iloc[2])
    assert x.Volcano_membership.tolist()==['A','B','None']
    assert x.columns[x.columns.get_loc('Compound_Name')+1]=='Conventional_Name'
    assert x.Conventional_Name.iloc[0]=='Sucrose' and pd.isna(x.Conventional_Name.iloc[1])
    assert conventional_name('Conjugate of Sucrose (delta mass: 162.05 Da; putative annotation: N/A) M-H')=='Conjugate of Sucrose (delta m/z 162.05 Da)'
    assert conventional_name('Suspect related to Sucrose (predicted molecular formula SIRIUS: unknown) with delta m/z 14.016 [M-H]-')=='Suspect related to Sucrose (delta m/z 14.016 Da)'
    for bad in [frame(['1/100.0000mz/1.00min','1/100.0000mz/2.00min']),frame(['1/101.0000mz/1.00min'])]:
        try:all_gnps_fold_changes(g,[bad,b],['A','B'],scan_id)
        except ValueError:pass
        else:raise AssertionError('Invalid scan/mass accepted')
    print('All-GNPS export, numeric blanks, qualifiers, name order, duplicate and precursor checks passed.')

if __name__=='__main__':main()
