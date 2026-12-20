# Poplar_untarget_phenolics

A reproducible workflow for intersecting untargeted LC–MS volcano lists, extracting GNPS annotations, and analyzing increased and decreased features separately.

Designed for poplar phenolic profiling in **positive- or negative-ion mode**, typically using three or four independent lines compared with WT. The script accepts two or more comparisons.

## Integrated untargeted metabolomics workflow

This overview places the repository in a general untargeted LC–MS/MS analysis pipeline. The upstream tools generate compatible statistical feature lists and spectral annotations; **Poplar_untarget_phenolics** integrates these outputs across independent line-versus-control comparisons.

![Integrated untargeted metabolomics workflow](assets/untargeted-metabolomics-workflow.svg)

*Figure. General untargeted metabolomics workflow showing the upstream analytical tools and the downstream integration module implemented in this repository.*

| Stage | Purpose | Output |
|---|---|---|
| Sample preparation and LC–MS/MS | Generate quality-controlled mass spectrometry data from comparable biological samples. | Raw LC–MS/MS data |
| MZmine | Process and align LC–MS features, retaining stable feature identifiers and associated spectra. | Quantitative feature table and MS/MS spectra |
| MetaboAnalyst | Perform statistical screening for each independent line versus WT. | Prescreened volcano lists |
| GNPS2 | Perform molecular networking and spectral-library matching. | GNPS annotation results |
| Poplar_untarget_phenolics | Reconcile full feature identifiers and GNPS Scan IDs; assign directions, compare feature sets, filter spectral matches, classify and perform exploratory enrichment. | Auditable workbooks, Venn/UpSet and Sankey/alluvial diagrams |
| Interpretation | Prioritize candidates and validate key putative annotations with authentic standards. | Feature-level evidence for follow-up |

The repository does not execute upstream LC–MS/MS acquisition, MZmine, GNPS2 or MetaboAnalyst. Supply prescreened volcano lists from the same feature-processing run and polarity. GNPS results are optional for intersection and feature-overlap analysis but required for annotation-dependent outputs. See the detailed repository workflow and input requirements below.

## Repository analysis workflow

1. Intersect the **complete first-column feature strings** across the supplied volcano lists.
2. Export an intersection workbook with aligned five-column blocks for each comparison.
3. Extract the integer before the first slash and match it exactly to GNPS `#Scan#`.
4. Classify common features as Up, Down, or Mixed using all comparisons.
5. Retain all matches and apply polarity-aware spectral-quality screening.
6. Select supplied NPClassifier labels when complete; otherwise use a versioned offline name-based chemical taxonomy across the entire run.
7. Perform separate chemical-class and broad pathway-family enrichment analyses for Up and Down features.
8. Generate separate and combined three-level classification flow diagrams (Sankey/alluvial plots).
9. Compare all prescreened volcano lists using line-wise Venn diagrams (or UpSet for five or more lines), independently of the GNPS intersection.
10. Export the analysis workbook, figures and input checksums, including all-run GNPS annotations with per-comparison fold changes and conventional-name columns.

**This workflow extracts existing GNPS annotations. It does not run spectral-library searches, SIRIUS, or de novo structure identification.**

## Required inputs

### Volcano lists

Provide CSV, TSV, or Excel tables with these columns:

| Column | Description |
|---|---|
| First column | Feature identifier, e.g. `123/353.1234mz/8.50min`; its header can vary |
| `FC` | Positive fold change |
| `log2(FC)` | Signed log2 fold change |
| `raw.pval` | Raw p value |
| `-log10(p)` | Supplied transformed p value |

Apply your intended differential-feature criteria before supplying the lists. The workflow **does not impose an additional p-value or fold-change cutoff**.

Full feature strings must match exactly. Blank or duplicate keys require review.

### GNPS results

Provide the corresponding `*_merged_results_with_gnps.tsv` file. Required fields are `#Scan#`, `Compound_Name`, `MQScore`, `SharedPeaks`, and `MZErrorPPM`. Query charge or unambiguous adduct information is needed for polarity screening.

Optional fields include `SpecMZ`, `SpectrumID`, `Adduct`, and NPClassifier superclass, class, and pathway annotations. Missing or incomplete class/pathway annotations automatically activate the offline fallback; no additional inputs or external API calls are required.

Use files from the **same processing run and ionization mode**. MZmine reprocessing may change feature IDs. Multiple GNPS rows per Scan ID trigger a review rather than silent hit selection.

## Use in ChatGPT

**Version note:** The all-GNPS fold-change and conventional-name additions are available in the current `main` source and updated installed skill; the fixed v1.0.1 release package predates them.

Download the complete skill from the [v1.0.1 stable release](https://github.com/xq0712105025/Poplar_untarget_phenolics/releases/tag/v1.0.1), install and enable it in a ChatGPT workspace that supports Skills, and upload the prescreened volcano lists and the corresponding GNPS results from the same LC–MS processing run and ionization mode.

### Copy-and-paste prompts

You can invoke the installed skill by typing its name, `poplar-untarget-phenolics`, in your request. Explicitly identify the ionization mode and, where necessary, which uploaded files correspond to each line-versus-WT comparison.

**Quick command**

```text
Use the poplar-untarget-phenolics skill to analyze my uploaded volcano lists and matched GNPS results in negative-ion mode. Generate all standard Excel workbooks, enrichment analyses, Sankey/alluvial diagrams, and Venn/UpSet diagrams.
```

For positive-ion LC–MS data, replace `negative-ion mode` with `positive-ion mode`.

**Full analysis and reporting (recommended)**

```text
Use the poplar-untarget-phenolics skill to analyze the uploaded
prescreened volcano lists for each independent transgenic line versus
WT, together with the matching GNPS merged_results_with_gnps file,
in negative-ion mode.

1. Intersect the complete MZmine feature identifiers across all lines.
2. Classify common features as consistently Up, Down, or Mixed from
   the signed log2 fold changes.
3. Match GNPS Scan IDs, perform polarity-aware spectral QC, and
   distinguish putative direct library matches from tentative matches.
4. If NPClassifier information is incomplete, apply the same fallback
   classification rules to foreground and background, retaining
   classification source, basis, confidence and Unclassified entries.
5. Perform separate pathway and chemical-class enrichment for Up
   and Down features using the documented backgrounds and BH-FDR.
6. Generate separate and combined Up/Down Sankey/alluvial diagrams
   and All, Up and Down Venn/UpSet feature-overlap diagrams.
7. Export both Excel workbooks, PNG and editable SVG figures,
   feature-overlap TSV tables, and analysis_provenance.json.
8. Include GNPS_All_FoldChanges with every GNPS record and each comparison's\n   original FC, log2FC, P value and membership. Add Conventional_Name\n   immediately after Compound_Name, preserving tentative qualifiers and blanks.\n9. Summarize feature counts, annotation QC, classification coverage,
   enrichment results, and interpretation limitations.

Preserve the input significance filtering; do not impose additional
p-value or fold-change cutoffs.
```

**Intersection and feature-overlap analysis only (without GNPS)**

```text
Use the poplar-untarget-phenolics skill to analyze the uploaded
line-versus-WT volcano lists in positive-ion mode. Generate the
exact full-feature intersection workbook and All, Up and Down
Venn/UpSet diagrams with membership and region-count tables.
Skip GNPS annotation, chemical classification, enrichment and Sankey
diagrams because no GNPS file is supplied.
```

**Regenerate Sankey/alluvial diagrams from an existing workbook**

```text
Use the poplar-untarget-phenolics skill to generate separate and
combined Up and Down Pathway → Superclass → Class Sankey/alluvial
diagrams from my uploaded compatible directional analysis workbook.
Export 300-dpi PNG and editable SVG figures with feature and
classification-path count tables. Preserve the original taxonomy
and show unresolved classifications explicitly.
```

The last command requires a compatible analysis workbook containing the selected taxonomy and QC-passing direct-match records. See the [worked output example](#worked-output-example-and-interpretation) for how to interpret the generated results.

## Run locally

Clone this repository and install the Python dependencies:

```bash
git clone https://github.com/xq0712105025/Poplar_untarget_phenolics.git
cd Poplar_untarget_phenolics
python -m pip install pandas numpy scipy openpyxl matplotlib
```

Create a configuration file, for example `config.json`. Use paths valid on your computer:

```json
{
  "volcano_files": [
    "/path/to/Ko3vsWT_volcano.csv",
    "/path/to/Ko6vsWT_volcano.csv",
    "/path/to/Ko7vsWT_volcano.csv"
  ],
  "labels": ["Ko3vsWT", "Ko6vsWT", "Ko7vsWT"],
  "mode": "positive",
  "gnps_file": "/path/to/current_merged_results_with_gnps.tsv",
  "output_dir": "/path/to/results",
  "analysis_filename": "FBX215ko_leaf_undigest_up_down_separate_analysis_positive.xlsx"
}
```

Run:

```bash
python scripts/analyze.py --config config.json
```

For four comparisons, add a fourth path and label. For intersection-only analysis, omit `gnps_file`. Use a fresh output directory for each run; existing output files are protected unless `"overwrite": true` is explicitly set.

### Optional settings

| Setting | Default | Purpose |
|---|---:|---|
| `min_score` | 0.75 | Minimum GNPS MQScore |
| `min_peaks` | 6 | Minimum shared peaks |
| `max_ppm` | 10 | Maximum absolute reported mass error |
| `precursor_review_da` | 0.02 | Coarse feature/GNPS precursor consistency check |
| `classification_flow` | `true` | Generate Up, Down and combined classification diagrams; set `false` to skip plotting |
| `venn_diagram` | `true` | Generate All, Up and Down feature-overlap diagrams and tables; set `false` to skip |

The 0.02 Da check detects possible run mismatches; it is **not** the identification mass-accuracy criterion.

## Direction and annotation rules

| Group | Rule |
|---|---|
| Up | Every comparison has `log2(FC) > 0` |
| Down | Every comparison has `log2(FC) < 0` |
| Mixed | Discordant signs or any zero |

Mixed features remain in the output but are excluded from directional foregrounds.

All ID matches are counted **before** quality filtering. Quality screening uses the configured score, shared-peak, and mass-error limits plus polarity compatibility. Explicit polarity conflicts and missing evidence are flagged.

The legacy `High_Confidence` column means **spectral QC passed**, not that a metabolite identity is confirmed. Direct library annotations remain putative. Suspect, analogue, and conjugate names are preserved and excluded from direct-match enrichment.

## Automatic fallback chemical classification

The workflow selects one consistent taxonomy per run. If valid NPClassifier class and pathway labels are present for every putative direct library annotation, it uses them. Otherwise it applies the same local, versioned name-based rules to every eligible direct annotation in the run, before selecting the directional foregrounds and backgrounds. Original NPClassifier fields are retained separately, including partially supplied labels.

The fallback supports chemical families relevant to poplar phenolic profiling, including hydroxycinnamic acids and derivatives, flavonols, flavones, flavanones, dihydroflavonols, salicinoids, benzenoids, phenylalanine derivatives, organic acids, lipids and lipid derivatives, phenylethanoids, and additional plant metabolite families. Unsupported or conflicting names, non-direct annotations, and unmatched features remain `Unclassified`; they are not assigned a parent compound's category.

Five columns document the selected classification: `Analysis_Class`, `Analysis_Pathway`, `Classification_Source`, `Classification_Basis`, and `Classification_Confidence`. The `Classification_Coverage` sheet records classified and total feature counts for each foreground and background and whether the test is calculable. Unclassified entries are excluded from both enrichment denominators. See [fallback classification](references/fallback-classification.md) for detailed rules.

Local classifications are conditional on the putative library names, not structure-confirmed identities or independent NPClassifier predictions. Local pathway labels represent broad chemical/biosynthetic-family bins, not database pathways or evidence of pathway activation. Interpret the resulting enrichment as exploratory.

## Enrichment analysis

Use a one-sided Fisher exact test (greater) and Benjamini–Hochberg correction separately within each output sheet, testing all background categories.

| Sheet suffix | Background | Interpretation |
|---|---|---|
| `_Enrich` | All direct annotations among common features with assigned categories | HY5-reference-compatible; foreground and background have unequal QC filtering |
| `_QCCommon` | QC-passing direct annotations among common features | Consistent-QC sensitivity analysis of category association with direction |
| `_FullBG` | All QC-passing direct annotations in the supplied GNPS file | Exploratory comparison with the annotated GNPS background |

Foregrounds are direction-specific, QC-passing direct matches. These backgrounds do not automatically represent the complete measured metabolome.

Counts refer to **Scan IDs, not unique compounds**. NPClassifier pathways are biosynthetic classifications, not KEGG pathways; local pathway-family bins are distinct from NPClassifier and are clearly labeled by taxonomy. Empty eligible foregrounds produce header-only sheets and mean **not calculable**. Small foregrounds, particularly fewer than three features, require cautious interpretation.

## Sankey / alluvial diagrams

### Principle

A **Sankey diagram** is a graphical representation of a quantitative flow. Nodes represent groups and ribbons connect groups, with ribbon width proportional to the quantity carried by each link. An **alluvial diagram** is a closely related representation of categorical data across ordered levels or dimensions. In this workflow, the ribbons track membership of LC–MS features across a hierarchical chemical taxonomy rather than physical transport or metabolic flux.

Each panel contains three ordered columns:

```text
Pathway → Superclass → Class
```

- **Pathway:** broad chemical or biosynthetic-family classification.
- **Superclass:** intermediate chemical family within its parent pathway.
- **Class:** more specific chemical or structural category.
- **Node count:** number of eligible features assigned to the node, shown in parentheses.
- **Ribbon width:** number of eligible features following that specific parent-to-child link. Colors identify pathway families consistently in both panels.

For example, in a hypothetical dataset containing five features under one shared pathway, if three belong to superclass A and two belong to superclass B, their outgoing ribbon widths have a 3:2 ratio. At each subsequent level, the child links divide the corresponding superclass count. With one path assigned per Scan ID, the total count is conserved across the three levels. This example is illustrative, not experimental data.

![Illustrative three-level Sankey / alluvial diagram showing five hypothetical features divided among pathway, superclass and class nodes](assets/sankey-alluvial-example.svg)

*Figure. Synthetic illustration of count conservation across the three classification levels. The numbers in parentheses are feature counts. Ribbon widths reflect the number of features following each path; colors distinguish the illustrative branches.*

### Application to untargeted metabolomics

The module produces separate **Up** and **Down** panels using QC-passing putative direct GNPS library matches from the corresponding consistently increased or decreased features. Mixed, unmatched, suspect, and propagated annotations are excluded from this visualization. The counts represent **distinct LC–MS Scan IDs**, not necessarily distinct molecular structures.

When supplied NPClassifier labels are the selected run-wide taxonomy, the plot uses their pathway, superclass and class labels. If the offline fallback is selected, it instead uses an explicitly labeled local figure hierarchy; this is not an NPClassifier prediction. For the local figure, flavonoids and C6–C3 phenylpropanoids share a broad phenylpropanoid-related parent for visual organization only; the grouping does not modify the original enrichment categories or statistics.

Missing or ambiguous hierarchical assignments remain visible as unresolved or unclassified nodes. Unpaired multiple labels are not expanded into hypothetical links; every eligible feature is counted once. Node identity is contextual to its full parent path. Each direction has an independent ribbon-width scale, so compare the printed counts rather than absolute ribbon widths between Up and Down panels.

### Interpretation and limitations

A wide ribbon means that more eligible features share a classification path; it does **not** imply a larger fold change, greater total abundance, higher metabolic flux, pathway activation, or significant pathway enrichment. The plot is descriptive; enrichment significance is tested separately using Fisher's exact test and BH-FDR. Coverage and annotation uncertainty should be reported alongside the diagram.

### Generate or regenerate figures

The analysis script produces the flow diagrams automatically when a GNPS file is supplied. To regenerate them separately from an existing compatible analysis workbook, without reprocessing the volcano tables:

```bash
python scripts/plot_classification_flow.py --workbook /path/to/analysis.xlsx --output-dir /path/to/figures
```

Use a fresh output directory or explicitly specify `--overwrite`. The module produces individual Up and Down figures and a combined Up_Down figure as 300-dpi PNG and editable SVG. The full analysis workbook additionally records `Flow_Features` (one row per plotted feature, with its hierarchy and basis) and `Flow_Counts` (counts for each three-level path). The standalone plotting command exports the equivalent TSV tables. See [classification flow](references/classification-flow.md) for the exact mapping, multi-label handling and validation rules.

## Venn / UpSet feature-overlap diagrams

### Principle and interpretation

A **Venn diagram** represents how sets overlap. Each shape represents one transgenic line's prescreened differential-feature list, and each region shows the exact number of features present in that combination of lines **and absent from all other lists** in the same analysis scope. The central region represents the all-line intersection. These diagrams are schematic: area is not proportional to feature count. Four-line plots use interleaved broad ellipses with translucent pastel fills and thin dark outlines to keep all 15 exclusive regions visually distinct.

![Synthetic four-line Venn diagram with 15 exclusive regions](assets/feature-overlap-example.svg)

*Figure. Four hypothetical lines, with synthetic counts for all 15 exclusive regions. The legend shows each line's total; the center shows the 20 features shared by all four lines. This is illustrative, not experimental data.*

For two to four comparisons, the module generates Venn diagrams. At five or more comparisons it switches to an **UpSet diagram**: bars encode exclusive intersection counts and the connected dots below each bar identify the lines in that intersection. The plot displays up to 30 nonempty regions; the tables retain all observed combinations, as well as singleton and all-line combinations.

### Automatic analysis

The module compares the exact complete first-column MZmine feature identifiers from every supplied volcano list, rather than only the all-line intersection. It works even without a GNPS file and preserves the original significance filtering.

| Figure | Membership rule |
|---|---|
| All | Feature is present in the line's prescreened volcano list |
| Up | Feature is present with positive signed `log2(FC)` |
| Down | Feature is present with negative signed `log2(FC)` |

An Up-exclusive feature can be Down in another line; a zero belongs only to All. These counts represent LC–MS features, not necessarily distinct metabolites. Absence from a prescreened list does not imply biological absence.

### Full GNPS annotation and fold-change export

The analysis workbook now includes `GNPS_All_FoldChanges`, containing every row from the supplied GNPS result table before QC or all-line intersection filtering. This preserves annotations that occur in only one volcano list or in none of the prescreened lists.

| Output field | Meaning |
| --- | --- |
| `Compound_Name` | Original reported GNPS annotation, preserved verbatim |
| `Conventional_Name` | Readable reported name or supplied synonym, directly after `Compound_Name` |
| `<comparison>_Feature` | Exact original feature identifier in that comparison |
| `<comparison>_FC` / `<comparison>_log2(FC)` | Original comparison fold change / signed log2 fold change |
| `<comparison>_raw.pval` / `<comparison>_-log10(p)` | Original statistical values from the uploaded volcano table |
| `<comparison>_In_volcano` | Whether the feature occurs in that prescreened comparison list |
| `Volcano_membership` / `In_all_volcano_lists` | Comparison membership and all-list presence |
| `<comparison>_Precursor_difference_Da` | Feature m/z minus GNPS query precursor m/z |

Missing comparison values remain blank. Absence from a prescreened volcano list does **not** mean FC=1, no biological change, or absence from LC–MS data. Comparison fold changes are not individual replicate abundances. Supply a full quantified feature table separately if values outside the volcano lists are needed.

`Conventional_Name` is presentation-only offline cleanup: database prefixes, adducts and collision-energy metadata are removed; supplied readable synonyms may be selected. Suspect/conjugate/analogue qualifiers and mass shifts are retained. Unsupported systematic structural names and catalogue-only identifiers remain blank. This does not identify unknown structures, confirm library matches, or change spectral QC, chemical classification or enrichment statistics.

The full-GNPS export also checks duplicate Scan IDs, cross-list identifier consistency and precursor agreement outside the common intersection. Tests include exported numerical values, missing values, membership, qualifier retention and name-column placement. Run `python scripts/verify.py` for the full regression suite or `python scripts/verify_annotation_export.py` for the new export checks.

### Example: reading all-run annotations

The following rows are **synthetic examples**, not experimental results. Column names are abbreviated for display; the workbook uses full comparison labels and retains all GNPS metadata and QC evidence.

| Compound_Name | Conventional_Name | Line A FC | Line A log2FC | Line B FC | Line B log2FC | Membership |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| Spectral Match to Chlorogenic acid from NIST14 M-H | Chlorogenic acid | 2.0 | 1.0 | 4.0 | 2.0 | Line A; Line B |
| Suspect related to Sucrose (predicted molecular formula SIRIUS: unknown) with delta m/z 14.016 [M-H]- | Suspect related to Sucrose (delta m/z 14.016 Da) | 0.5 | -1.0 | — | — | Line A |
| NCGC00381184-01 [M-H]- | — | — | — | — | — | None |

The first row illustrates metadata removal without changing the reported identity. The second preserves the suspect relationship and mass shift; it must not be reported as sucrose itself. The third has only a catalogue identifier, so its conventional name remains blank. Dashes in this illustration correspond to empty Excel cells, not zero or an assumed fold change.

This sheet is broader than `GNPS_Matched_N`: the latter contains only GNPS matches among the all-line common features; `GNPS_All_FoldChanges` includes the entire supplied GNPS result table, even records without a listed comparison value or passing QC. Neither sheet represents all measured features unless the upstream input provides that universe.

These additions are available on the current `main` branch and in the updated installed ChatGPT skill. The previously published **v1.0.1 release package remains unchanged** and does not contain these later additions.

## Outputs

- `Feature_overlap_All`, `Feature_overlap_Up`, and `Feature_overlap_Down` as 300-dpi PNG and editable SVG.
- `Feature_overlap_membership.tsv`: every union feature, each line's signed log2 fold change, and its exclusive region in each scope.
- `Feature_overlap_regions.tsv`: counts for exclusive combinations, including zero-count Venn regions.
- `Feature_overlap_summary.tsv`: per-line totals, exclusive features, shared-with-other-lines counts and all-line intersection.
- When GNPS is supplied, the same tables are also included in the analysis workbook as `Venn_Membership`, `Venn_Region_Counts` and `Venn_Line_Summary`.

The module is enabled by default; set `"venn_diagram": false` in the JSON configuration to disable it. See [feature overlap](references/feature-overlap.md) for exact counting rules and limitations.

## Outputs

- **Intersection workbook:** `intersection_<N>_<ABC…>_from_<K>_files_<mode>.xlsx`. Each comparison occupies five columns: Feature, FC, log2(FC), raw.pval, and -log10(p).
- **Directional analysis workbook:** README, Summary, Up/Down/Mixed feature lists, matched and unmatched records, QC-passing and direct-match subsets, enrichment results, raw GNPS matches, background annotations, classification evidence, classification coverage, flow feature and count tables (when plotting is enabled), feature-overlap worksheets (when enabled), and reporting notes.
- **Classification flow figures:** separate Up, Down and combined Up_Down panels in PNG (300 dpi) and SVG (editable text and vector ribbons); standalone command also exports feature and count TSVs.
- **Feature overlap figures and tables:** All, Up and Down PNG/SVG plus membership, region and summary TSVs, independent of GNPS.
- **Provenance:** `analysis_provenance.json`, including configuration, source-file SHA-256 checksums, summary counts, taxonomy, rule version, classification coverage, and flow-figure paths and coverage where enabled.

Layouts follow the intersection reference and the HY5 directional-analysis reference used to develop this workflow. Bundled Excel assets contain headers/layouts rather than experimental datasets.

## Worked output example and interpretation

The following self-contained example illustrates how to read the generated workbooks, enrichment tables and figures. **All feature identifiers, fold changes, spectral scores, names and counts in this example are synthetic demonstration records, not measured poplar data.** The classification, enrichment and figures were calculated from the illustrative records using the repository's analysis modules. Tables below show selected columns or reformatted summaries for readability, not the complete workbook.

### 1. Intersection workbook: consistent changes across independent lines

Suppose four prescreened line-versus-WT lists (Lines A–D) each contain 19 features. There are 26 distinct features in their union and 12 exact feature identifiers present in all four lists. The workflow retains the supplied FC, log2(FC), raw p value and transformed p value for every comparison in `intersection_12_ABCD_from_4_files_negative.xlsx`.

**Example: selected intersection rows (log2 fold change only)**

| Full MZmine feature identifier | Line A | Line B | Line C | Line D | Direction |
|---|---:|---:|---:|---:|---|
| `1/300.0001mz/5.00min` | 1.30 | 1.10 | 1.50 | 1.20 | Up |
| `5/300.0005mz/5.00min` | −1.40 | −1.30 | −1.80 | −1.60 | Down |
| `11/300.0011mz/5.00min` | 0.60 | 0.70 | 0.80 | −0.70 | Mixed |

Each comparison occupies a five-column block aligned to exactly the same complete feature identifier. The Direction column is reported in the directional analysis workbook, not added to the intersection layout. The first feature is consistently increased; the second is consistently decreased; the third is directionally discordant and excluded from Up/Down enrichment. No additional significance or fold-change cutoff is imposed.

### 2. Directional analysis workbook: Summary and annotation evidence

Open the `Summary` sheet first in the directional analysis workbook (e.g. `Poplar_untarget_phenolics_negative_analysis.xlsx`). The following rearranges its key metrics into one compact table; the numbers are feature counts, not necessarily distinct metabolites.

| Stage | Up | Down | Mixed | Total |
|---|---:|---:|---:|---:|
| Shared differential features | 4 | 6 | 2 | 12 |
| GNPS matches before QC | 3 | 5 | 2 | 10 |
| QC-passing GNPS matches | 3 | 4 | 1 | 8 |
| QC-passing putative direct matches | 2 | 4 | 1 | 7 |
| QC-passing direct matches classified by selected taxonomy | 2 | 3 | 1 | 6 |

Ten of 12 common features (83.3%) have GNPS matches; two remain unmatched. Eight matches pass spectral QC, but one of these is a suspect annotation, leaving seven QC-passing putative direct matches (including one Mixed feature). Only the Up and Down direct subsets contribute to their respective directional foregrounds.

**Example: selected annotation records**

| Scan_ID | Direction | Compound_Name (putative) | MQScore | SharedPeaks | MZErrorPPM | High_Confidence | Annotation_Type |
|---:|---|---|---:|---:|---:|---|---|
| 1 | Up | N-Acetyl-L-phenylalanine | 0.91 | 8 | 2 | Yes | Direct library match (putative) |
| 3 | Up | Suspect related to rutin | 0.85 | 7 | 2 | Yes | Suspect related annotation |
| 5 | Down | Chlorogenic acid | 0.94 | 9 | 2 | Yes | Direct library match (putative) |
| 9 | Down | Salicortin | 0.60 | 8 | 4 | No | Direct library match (putative) |
| 12 | Mixed | Naringenin | 0.80 | 4 | 2 | No | Direct library match (putative) |

For illustration, polarity is assumed compatible for these records. Scan 3 passes QC but is not a direct match; it is not assigned the parent compound's class. Scan 9 fails the MQScore threshold, while scan 12 fails the shared-peaks threshold. Both remain traceable in the matched records and are excluded from QC-passing subsets. `High_Confidence` is a legacy spectral-QC flag, not a confirmed compound identity.

### 3. Automatic classification and coverage

In this example, NPClassifier labels are absent, so the local rule taxonomy `poplar-local-name-rules-v1.0` is selected consistently for foreground and background. The workbook preserves the original NPClassifier fields and adds the following evidence fields.

| Compound_Name | Analysis_Class | Analysis_Pathway | Classification_Basis (excerpt) | Classification_Confidence |
|---|---|---|---|---|
| N-Acetyl-L-phenylalanine | Phenylalanine derivatives | Aromatic amino acid families | PHE: phenylalanine | Rule-supported (conditional on putative identity) |
| Chlorogenic acid | Hydroxycinnamic acids and derivatives | Phenylpropanoid-related families | HCA: chlorogenic acid | Rule-supported (conditional on putative identity) |
| Rutin | Flavonols | Flavonoid families | FOL: rutin | Rule-supported (conditional on putative identity) |
| Unknown library entry X | Unclassified | Unclassified | No supported name rule | Unclassified |
| Suspect related to rutin | Unclassified | Unclassified | Non-direct annotation; parent not classified | Unclassified |

All rows above use `Classification_Source = poplar-local-name-rules-v1.0`. Rule-supported classification is conditional on the reported name; it is not an independently confirmed structure or an NPClassifier prediction.

**Example: `Classification_Coverage` (class-level QCCommon tests)**

| Direction | Foreground_all | Foreground_classified | Background_all | Background_classified | Status |
|---|---:|---:|---:|---:|---|
| Up | 2 | 2 | 7 | 6 | Calculated |
| Down | 4 | 3 | 7 | 6 | Calculated |

For Down, three of four QC-passing direct matches are classified (75%). One unresolved direct match is excluded from the enrichment denominator but retained in the Sankey diagram. The QCCommon background includes all seven QC-passing direct common features, including Mixed, six of which are classified (85.7%).

### 4. Enrichment results: how to read the statistical columns

The following is an illustrative excerpt of `Down_Class_QCCommon`, calculated by the same one-sided Fisher exact test and BH correction used by the workflow. For readability, odds ratio, minus-log10(FDR) and taxonomy columns are omitted here.

| Category | Foreground_hits | Foreground_total | Background_hits | Background_total | Fold_enrichment | P_value | FDR_BH |
|---|---:|---:|---:|---:|---:|---:|---:|
| Hydroxycinnamic acids and derivatives | 2 | 3 | 2 | 6 | 2.00 | 0.20 | 0.80 |
| Flavonols | 1 | 3 | 2 | 6 | 1.00 | 0.80 | 1.00 |
| Organic acids | 0 | 3 | 1 | 6 | 0.00 | 1.00 | 1.00 |
| Phenylalanine derivatives | 0 | 3 | 1 | 6 | 0.00 | 1.00 | 1.00 |

- `Foreground_hits / Foreground_total`: proportion of classified Down features in the category.
- `Background_hits / Background_total`: corresponding proportion among classified background features.
- `Fold_enrichment`: ratio of those proportions. Here (2/3)/(2/6) = 2.00; this is **not** a metabolite abundance fold change.
- `Odds_ratio`: odds ratio of the Fisher contingency table; may be infinite if a comparison cell is zero.
- `P_value` and `FDR_BH`: unadjusted and BH-adjusted significance, respectively. Zero-hit background categories are retained in the multiple-testing correction.
- `MinusLog10FDR`: transformed adjusted significance, useful for making a downstream enrichment plot.

Despite a twofold category over-representation, FDR = 0.80; no category is significant at an illustrative FDR < 0.05 threshold. Do not infer pathway activation or suppression solely from this result. A header-only enrichment sheet instead indicates that no eligible classified foreground/background was available; inspect `Classification_Coverage` for "Not calculable," rather than interpreting it as no significant enrichment.

### 5. Sankey / alluvial output: separate increased and decreased classifications

![Generated synthetic combined Up and Down classification flow](assets/examples/synthetic-classification-up-down.svg)

*Figure. Example of the combined classification-flow output from the plotting module. Panel A contains two eligible increased features, both classified. Panel B contains four eligible decreased features: two hydroxycinnamic-acid-related features, one flavonol and one unclassified feature. Here the hierarchy is the local name-based hierarchy, not NPClassifier. Counts are conserved within each panel.*

The grey unresolved ribbon makes the missing classification visible. Compare printed counts between panels: each direction uses an independent width scale. See `Flow_Features` for individual Scan IDs and `Flow_Counts` for the exact path counts.

### 6. Venn output: line-specific and shared differential features

![Generated synthetic four-line Venn diagram for all differential features](assets/examples/synthetic-venn-all.svg)

*Figure. Example of the All feature-overlap output. Of 26 features in the union, 12 occur in all four lines; each of the other 14 exclusive regions contains one feature. Each line contains 19 features. Counts are calculated from complete input volcano lists before GNPS matching.*

| Scope | Line A total | Line B total | Line C total | Line D total | All-line intersection |
|---|---:|---:|---:|---:|---:|
| All | 19 | 19 | 19 | 19 | 12 |
| Up | 12 | 8 | 9 | 8 | 4 |
| Down | 7 | 11 | 10 | 11 | 6 |

The 12 all-line features comprise 4 consistently Up, 6 consistently Down and 2 Mixed; the latter can belong to different direction-specific intersections. The outer exclusive region of each line in the All panel contains one line-specific feature. Other regions encode exact pairwise or three-line exclusive membership, not inclusive pairwise totals. Diagrams are schematic, not area-proportional.

View the corresponding [Up diagram](assets/examples/synthetic-venn-up.svg) and [Down diagram](assets/examples/synthetic-venn-down.svg). Use `Venn_Membership`, `Venn_Region_Counts` and `Venn_Line_Summary` (or their TSV equivalents) to recover the exact IDs and counts rather than estimating from region areas. UpSet is automatically selected for five or more lines.

### 7. Which output should I inspect?

| Output or worksheet group | Use it to answer |
|---|---|
| Intersection workbook | Which exact features are differential in every line, and what are their individual FC and p values? |
| `Summary`, `Up_All_N`, `Down_All_N`, `Mixed_All_N` | How many common features change consistently or discordantly? |
| `GNPS_All_FoldChanges` and `Conventional_Name` | Which GNPS records exist across the full uploaded run, which comparisons contain them, and what readable reported names and original fold changes are available? |\n| `GNPS_Matched_N`, `Unmatched`, `GNPS_Raw_Matched` | Which Scan IDs have existing annotations, and which are missing? |
| `Up_HC`, `Down_HC`, `Up_Direct`, `Down_Direct` | Which spectral matches pass QC, and which are eligible putative direct matches? |
| `Classification_Coverage` and classification evidence columns | How reliable and complete is the selected taxonomy, and are the enrichment tests calculable? |
| `Up/Down_Pathway_*`, `Up/Down_Class_*` | Which categories are over-represented under each documented background? |
| `Flow_Features`, `Flow_Counts`, classification-flow PNG/SVG | How do eligible features distribute across the selected hierarchy? |
| Venn/UpSet PNG/SVG and membership, region and summary TSVs/sheets | Which features are unique to a line or shared by a specific combination, with or without GNPS annotations? |
| `analysis_provenance.json` | Which exact inputs, checksums, thresholds, taxonomy and settings produced the results? |

`N` in a worksheet name indicates the corresponding feature count, not a fixed sheet suffix. The PNG and editable SVG figures are generated from the analysis tables; the example figures above are demonstrations, not publication results. Obtain the [v1.0.1 stable release](https://github.com/xq0712105025/Poplar_untarget_phenolics/releases/tag/v1.0.1) for a fixed version of the analysis code.

## Validation

Run the bundled checks:

```bash
python scripts/verify.py
```

The analysis script reloads the exported intersection and checks every key and numerical value against the input tables. Additional checks cover directional totals, exact GNPS matching, duplicate IDs, polarity conflicts, empty foregrounds, empty intersections, the fallback families, preservation of supplied NPClassifier labels, consistent classified denominators, three-level node and link counts, ambiguous or missing hierarchies, empty-direction panels, PNG/SVG generation, exact exclusive region counts, signed membership, two-to-five-line overlaps, empty sets and overwrite protection.

## Repository contents

| Path | Contents |
|---|---|
| [SKILL.md](SKILL.md) | Instructions for the assistant |
| [scripts/analyze.py](scripts/analyze.py) | Analysis workflow |
| [scripts/annotation_export.py](scripts/annotation_export.py) | Full-run GNPS comparison export and conservative readable-name cleanup |\n| [scripts/verify_annotation_export.py](scripts/verify_annotation_export.py) | Checks for full-run annotations, missing values, membership and name qualifiers |\n| [scripts/classify.py](scripts/classify.py) | Versioned offline chemical classification |
| [scripts/plot_classification_flow.py](scripts/plot_classification_flow.py) | Three-level directional Sankey/alluvial diagrams |
| [scripts/plot_feature_overlap.py](scripts/plot_feature_overlap.py) | Exact line-wise Venn/UpSet overlap and membership exports |
| [scripts/verify.py](scripts/verify.py) | Isolated verification cases |
| [references/analysis-rules.md](references/analysis-rules.md) | Detailed methods and interpretation rules |
| [references/fallback-classification.md](references/fallback-classification.md) | Taxonomy selection, classification evidence, and coverage rules |
| [references/classification-flow.md](references/classification-flow.md) | Flow diagram principles, hierarchy handling, and figure checks |
| [references/feature-overlap.md](references/feature-overlap.md) | Feature overlap, signed membership and interpretation |
| [assets/](assets/) | Header-only Excel layouts, skill icon and synthetic Sankey and Venn diagrams |
| [agents/openai.yaml](agents/openai.yaml) | Skill interface metadata |

## Reporting guidance

Describe unconfirmed signals as **features** or **putatively annotated features**. Do not treat a conjugate or suspect match as its named parent compound. Distinguish all GNPS matches from QC-passing and direct matches, state the enrichment background and FDR correction, and verify key structures with authentic standards before making definitive biological claims.
