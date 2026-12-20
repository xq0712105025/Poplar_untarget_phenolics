---
name: poplar-untarget-phenolics
description: "Poplar_untarget_phenolics: Intersect uploaded untargeted phenolic metabolomics volcano lists (usually 3 or 4), create an intersection_1830_ABCD_from_4_files-style Excel table, match Scan IDs to uploaded merged_results_with_gnps, and produce HY5-double-ko_undigest_up_down_separate_analysis-style Up/Down annotation and enrichment workbooks. Use for positive or negative LC–MS data, GNPS annotation extraction, direction-specific chemical class/pathway analysis including automatic offline fallback classification when NPClassifier is incomplete, three-level direction-specific Sankey/alluvial classification diagrams, exact line-wise Venn/UpSet feature overlaps, or user requests naming Poplar_untarget_phenolics."
---
# Poplar_untarget_phenolics

## Execute the workflow

1. Identify only the volcano files and GNPS TSV selected for the current run. Never mix runs or modes; rerunning MZmine can renumber IDs. Resolve named Library files through the current Library workflow; read uploaded local copies directly.
2. Confirm positive/negative acquisition mode from the user or explicit task context. Ask only if unknown and GNPS annotation is requested; continue intersection-only work meanwhile. Derive comparison labels from filenames or user labels. Accept any count >=2, normally 3 or 4.
3. Read [analysis rules](references/analysis-rules.md), [fallback classification](references/fallback-classification.md), [classification flow](references/classification-flow.md), and [feature overlap](references/feature-overlap.md). Inspect source columns and the user's reference workbooks when available. Bundled header-only assets preserve both requested schemas without historical data.
4. Create a JSON configuration outside the skill directory with `volcano_files` (absolute paths), `labels` (unique comparison names), `output_dir`, `mode` (`positive`/`negative`), optional `gnps_file`, and optional `analysis_filename`. Example:

```json
{
  "volcano_files": ["/work/Ko3.csv", "/work/Ko6.csv", "/work/Ko7.csv"],
  "labels": ["Ko3vsWT", "Ko6vsWT", "Ko7vsWT"],
  "mode": "positive",
  "gnps_file": "/work/current_merged_results_with_gnps.tsv",
  "output_dir": "/work/results",
  "analysis_filename": "FBX215ko_leaf_undigest_up_down_separate_analysis_positive.xlsx"
}
```

5. Run `python <skill-root>/scripts/analyze.py --config /absolute/config.json`. Dependencies: pandas, numpy, scipy, openpyxl, matplotlib (for flow and overlap plots). Do not install or invoke external annotation services unless separately requested. This workflow extracts existing GNPS annotations; it does not run SIRIUS or identify unknown structures. If NPClassifier class/pathway data are incomplete, the script automatically applies versioned local name-based classification to the entire run, including foreground and backgrounds.
6. Inspect the generated summary, raw matched rows, QC failures, direct annotations and enrichment sheets. Preserve the distinctions between all matches, QC-passing matches and direct matches. Review data exceptions rather than bypassing validation. If duplicate GNPS Scan IDs are present, inspect every hit and establish a documented ranking before producing one-row-per-feature summaries; never silently discard alternatives.
7. Deliver two Excel files (intersection and directional analysis) and the generated directional classification flow figure (combined PNG and editable SVG; individual panels when requested) using current Library saving instructions. Set classification_flow to false in JSON to skip plotting. To plot an existing current-version analysis workbook without repeating analysis, run python scripts/plot_classification_flow.py --workbook /path/analysis.xlsx --output-dir /path/figures from the skill root. Inspect all panels and report coverage. The automatic feature overlap module exports All/Up/Down Venn diagrams (2–4 lines) or UpSet diagrams (5+ lines), PNG and SVG plus membership, region, and line-summary TSVs; also adds three Venn sheets to the directional workbook. Set `venn_diagram: false` to skip. For intersection-only requests omit `gnps_file`; deliver the intersection and overlap outputs. Preserve prior results unless replacement is requested. Save the provenance JSON with the results when useful for reproducibility.
8. Report Up/Down/Mixed counts, all GNPS matches by direction, QC/direct counts, classification taxonomy and coverage, and whether any category has BH FDR <0.05. Say "not calculable" when no eligible foreground exists. Do not describe empty tests as a negative statistical result. For flow plots, clearly distinguish NPClassifier versus local figure hierarchy; state that widths show Scan ID counts within each panel, not unique structures, abundance, or metabolic flux. For overlap plots state exact exclusive region counts, schematic (not area-proportional) geometry, input significance filtering, and per-line sign-specific membership; report all-line and line-exclusive counts. Provide manuscript prose only when requested, using "features", "putatively annotated" and "exploratory" where appropriate.

## Required safeguards

- Intersect full first-column strings exactly before parsing Scan IDs. Never replace this with scan-only, rounded-mass or fuzzy matching.
- Retain only one copy of each key when writing Excel: use `itertuples(index=False)`; reload and compare every exported number against every source. Do not copy private cross-workbook style IDs.
- Determine directions using named `log2(FC)` columns, never `FC` or positional assumptions. Up requires all positive; Down all negative; discordant/zero is Mixed.
- Match all common Scan IDs before quality filtering. Report unmatched IDs explicitly. Stop on precursor-mass conflicts that could indicate another MZmine run.
- Apply polarity-aware QC; never use the old negative-only M-H rule on positive data. Leave unknown/conflicting polarity flagged rather than guessing.
- Treat `High_Confidence` as a legacy spectral-QC column, not confirmed metabolite identity. Preserve suspect/conjugate wording; exclude them from direct-match enrichment.
- Preserve empty directional worksheets with headers. Never fabricate missing names, formulas, categories, test values or pathway conclusions. Preserve supplied NPClassifier labels separately; record source, basis and classification confidence, with Unclassified for unsupported or conflicting rules. Exclude Unclassified from tests and report exclusions. Treat local pathway bins as broad families, not NPClassifier or demonstrated pathways.

## Full GNPS and readable-name outputs

Always include `GNPS_All_FoldChanges` in GNPS analysis workbooks. Retain every uploaded GNPS row before QC, including features outside the common intersection. Include each comparison’s original Feature, FC, log2(FC), raw.pval and -log10(p), list membership and precursor checks. Leave unavailable comparison values blank; never equate absence from a prescreened list with biological absence or FC=1. Do not describe contrast values as individual sample or replicate abundances.

Insert `Conventional_Name` immediately after `Compound_Name` in every annotation sheet. Use the versioned offline `scripts/annotation_export.py` to remove database/adduct/collision metadata and select supplied readable synonyms. Preserve suspect/conjugate/analogue qualifiers and mass shifts. Leave unsupported structural names or catalogue-only identifiers blank; do not infer trivial identities. Keep original names, QC, enrichment and classification unchanged. Document these columns and their limitations in README and provenance. Verify all GNPS IDs, all per-comparison exported values, blank handling and exact name-column position after reloading Excel.
