# Analysis rules and output schema

## Inputs and matching

Require Feature (first column), FC, log2(FC), raw.pval, -log10(p). Match the exact first-column feature value across all selected lists. Do not apply a new significance or fold-change cutoff unless instructed; source lists may use user-specific thresholds. Reject blank/duplicate keys and invalid numerical values for explicit review. Sort full keys lexicographically for reproducibility.

Parse the integer before the first slash as Scan_ID, and parse m/z and retention time from `123/353.1234mz/8.50min`. Normalize integer string formatting only for GNPS IDs; do not alter full-key intersection logic. Detect duplicate Scan IDs across different feature keys and GNPS multi-hits before merging. Compare feature m/z with GNPS SpecMZ; the default 0.02 Da absolute review threshold is a coarse run-consistency check, not an identification mass-accuracy criterion. Record it; inspect the actual differences. Do not match previous processing runs by identical IDs alone.

## Direction and annotation

Use every comparison's log2(FC): all >0 Up; all <0 Down; otherwise Mixed. Mean_log2FC is arithmetic mean, 2^mean is geometric mean fold change; Min_rawP is descriptive, not a combined test. Preserve individual raw p values.

Extract all GNPS hits before QC. Default QC is MQScore >=0.75, SharedPeaks >=6, abs(MZErrorPPM)<=10, compatible polarity. Query SpecCharge establishes acquisition polarity; explicit opposite library-name adducts are conflicts; missing query charge may be supported by unambiguous name adducts. Preserve polarity conflicts and missingness in the full table. Do not confuse the library Charge column with query polarity. If the source schema differs, inspect it and document any adjustment.

Classify names beginning with Conjugate of as network propagated conjugates, Suspect related as suspect annotations, other explicitly propagated/analogue labels as tentative. Other reported library names are putative direct matches, not standard-confirmed identities. Preserve original names verbatim. Do not turn "Conjugate of X" into "X". Leave unavailable Formula/InChIKey blank; INCHI_AUX is not a verified InChIKey. Record confidence limitations and review spectral/adduct consistency before biological interpretation.

## Enrichment

Match the HY5 reference structure but expose its statistical limitation:

- `*_Enrich`: legacy/HY5-compatible analysis: foreground = direction-specific QC-passing direct matches; background = all direct annotations in common features having a valid category in the selected run-wide taxonomy. Quality filtering differs between foreground/background; interpret cautiously.
- `*_QCCommon`: preferred sensitivity with equal QC on both foreground and background. Background = QC-passing direct common features, including both directions and Mixed. This tests association of category with direction within the annotated differential intersection, not enrichment versus the whole metabolome.
- `*_FullBG`: supplementary background = all QC-passing direct GNPS annotations with assigned category in this uploaded run. Because the GNPS table is not necessarily the complete measured-feature universe, describe this as exploratory. If a complete feature universe is uploaded, restrict background to measured/tested IDs and record that choice; do not use other runs or acquisition modes.

For each category use one-sided Fisher exact (greater), table [[k,n-k],[K-k,N-K-n+k]], where foreground is a subset of background. Apply BH independently per sheet across all background categories, including zero foreground hits. Count Scan IDs; do not claim unique-molecule counts. Split semicolon or JSON-array multiclass labels; count a feature at most once per category. Do not infer missing categories from an analogue's parent name. NP_Pathway is an NPClassifier biosynthetic classification, not a KEGG pathway. Use Analysis_Class and Analysis_Pathway for ORA. Refer to [fallback classification](fallback-classification.md) for selection, rule evidence, confidence, coverage and exclusions.

Report foreground/background counts, fold enrichment, odds ratio, raw P, FDR_BH and -log10(FDR). Empty foreground/background: keep header-only table, explain not calculable. Foregrounds below three features are particularly exploratory. Do not report raw p significance after FDR fails.

## Workbooks

Intersection: one five-column group per source, merged comparison label in row 1, row 2 = Feature, FC, log2(FC), raw.pval, -log10(p). Align every group to the same ordered keys. Freeze headers, enable filters, retain source numeric precision; no index column.

Directional analysis: README, Summary, Up_All_N, Down_All_N, Mixed_All_N, GNPS_Matched_N, Unmatched, Down_HC, Down_Direct, Up_HC, Up_Direct, directional Pathway/Class enrichment for each background, GNPS_Raw_Matched, GNPS_Background_QC_Direct, Classification_Coverage, PBJ_Plan, Flow_Features and Flow_Counts (when plotting enabled). Preserve headers even when a sheet is empty. Include source filenames, mode, parameters, thresholds, background definitions, limitations, and input checksums in provenance. Use user-requested filenames where supplied; otherwise include mode to prevent overwriting.

## Verification

Reopen both XLSX files. Compare each intersection key and every numerical cell to source tables, verify directional totals and agreement with source log2FC, and verify all matched ID sets equal the direct set intersection before QC. Test a three-file and four-file case, zero/discordant directions, no-match/empty foreground, invalid IDs, duplicates, positive/negative charge, and duplicate GNPS hits. Do not accept a column-shift workaround that only validates counts.

## Classification flow
Generate direction-specific three-level count-based alluvial diagrams by default with QC-passing direct Up/Down feature records. See [classification flow](classification-flow.md) for exact hierarchy, ambiguity handling, and output checks. This does not change enrichment categories or statistics.

## All-run annotation export

Export GNPS_All_FoldChanges before QC and intersection filtering, retaining the uploaded GNPS row order and metadata. Join each list by validated integer Scan ID only after full-key intersection has been computed independently. Reject duplicate Scan IDs, cross-list full-key conflicts and precursor mismatches, including features outside the intersection. Include original FC (do not reconstruct from rounded log2FC), log2(FC), raw P, -log10(P), original feature and membership per comparison. Missing comparisons remain blank. Add presentation-only Conventional_Name directly after Compound_Name in all annotation sheets; preserve tentative qualifiers, raw annotations and unsupported-name blanks. Verify every numeric cell and ID on Excel reload.
