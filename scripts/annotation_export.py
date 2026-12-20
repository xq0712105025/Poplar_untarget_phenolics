"""Presentation-only names and full-run GNPS/contrast export; no identity inference."""
import re
import numpy as np
import pandas as pd

NAME_VERSION = 'reported-name-cleanup-v1.0'

def conventional_name(value):
    if pd.isna(value) or not str(value).strip():
        return None
    text = str(value).strip().strip('"')
    qualifier = ''
    for prefix in ('Suspect related to ', 'Conjugate of ', 'Analog of ', 'Analogue of ', 'Putative analog of '):
        if text.lower().startswith(prefix.lower()):
            qualifier = text[:len(prefix)]
            text = text[len(prefix):]
            break
    delta = re.search(r'(?:delta m/z |delta mass: )([-+\d.]+)', text)
    text = re.split(r' \(predicted molecular formula| \(delta mass:', text)[0]
    text = re.sub(r'^(?:Massbank|MoNA|ReSpect):\s*(?:[A-Z]*\d+\s+)?', '', text, flags=re.I)
    text = re.sub(r'^Spectral Match to ', '', text)
    text = re.sub(r' from NIST\d+', '', text)
    text = re.sub(r'\s*\[M[^\]]*\][+-]?', '', text)
    text = re.sub(r'\s+(?:\d*M[+-][A-Za-z0-9+-]+|Unknown)\s*$', '', text, flags=re.I)
    text = re.sub(r'\s*(?:CollisionEnergy:.*|; LC-tDDA.*|\(known (?:structural )?isomers:.*)$', '', text)
    text = re.sub(r'\s*(?:-\s*)?\d+(?:\.\d+)?\s*eV\s*$', '', text, flags=re.I)
    text = re.sub(r'\s*\(NMR\)', '', text)
    text = re.sub(r'\s+', ' ', text).strip(' "')
    if '|' in text:
        # Use a supplied textual synonym, not a newly inferred structure/name.
        options = [s.strip() for s in text.split('|') if s.strip() and s.strip() != 'SPECIES']
        simple = [s for s in options if not re.search(r'^(?:Quer|Kaem)-|^\(', s)]
        text = min(simple or options, key=len) if options else ''
    # Long systematic structures and catalogue-only identifiers need separate curation.
    if not text or len(text) > 160 or '!' in text or re.match(r'^(?:NCGC\d|AKOS\d|Z\d|\d{2,7}-\d\d-\d$)', text):
        return None
    if re.match(r'^\(?\d+[a-z]?[RS]?[),-]', text):
        return None
    return qualifier + text + (f' (delta m/z {delta.group(1)} Da)' if qualifier and delta else '')

def with_conventional_names(frame):
    if 'Compound_Name' not in frame:
        return frame
    frame = frame.drop(columns='Conventional_Name', errors='ignore').copy()
    frame.insert(frame.columns.get_loc('Compound_Name') + 1,
                 'Conventional_Name', frame.Compound_Name.map(conventional_name))
    return frame

def all_gnps_fold_changes(gnps, frames, labels, normalize_scan, precursor_review_da=.02):
    """Retain all GNPS rows, including no-volcano and QC-failing records."""
    result = gnps.copy()
    memberships = []
    full_key_by_scan = {}
    for label, source in zip(labels, frames):
        table = source.copy()
        table.insert(0, 'Feature', table.index.astype(str))
        table.insert(0, 'Scan_ID', [normalize_scan(k.split('/')[0]) for k in table.Feature])
        if table.Scan_ID.duplicated().any():
            raise ValueError(f'Multiple full feature keys share a Scan ID in {label}; resolve before all-GNPS export.')
        for scan, key in zip(table.Scan_ID, table.Feature):
            if scan in full_key_by_scan and full_key_by_scan[scan] != key:
                raise ValueError(f'Conflicting full feature keys for Scan ID {scan} across volcano lists.')
            full_key_by_scan[scan] = key
        table = table.rename(columns={c: f'{label}_{c}' for c in table if c != 'Scan_ID'})
        result = result.merge(table, on='Scan_ID', how='left', validate='one_to_one', sort=False)
        present = result[f'{label}_Feature'].notna()
        memberships.append(present)
        result[f'{label}_In_volcano'] = np.where(present, 'Yes', 'No')
        if 'SpecMZ' in result:
            mz = pd.to_numeric(result[f'{label}_Feature'].str.extract(r'/([\d.]+)mz', expand=False), errors='coerce')
            delta = mz - pd.to_numeric(result.SpecMZ, errors='coerce')
            result[f'{label}_Precursor_difference_Da'] = delta
            if (delta.abs() > precursor_review_da).any():
                raise ValueError(f'GNPS/volcano precursor conflict outside common intersection in {label}; review input run consistency.')
    result['Volcano_membership'] = [
        '; '.join(label for label, mask in zip(labels, memberships) if mask.iloc[i]) or 'None'
        for i in range(len(result))]
    result['In_all_volcano_lists'] = np.where(np.logical_and.reduce(memberships), 'Yes', 'No')
    assert len(result) == len(gnps)
    assert result.Scan_ID.tolist() == gnps.Scan_ID.tolist()
    return with_conventional_names(result)
