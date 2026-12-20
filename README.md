# Poplar_untarget_phenolics

A reproducible workflow for intersecting untargeted LC–MS volcano lists, extracting GNPS annotations, and analyzing increased and decreased features separately.

Designed for poplar phenolic profiling in **positive- or negative-ion mode**, typically using three or four independent lines compared with WT. The script accepts two or more comparisons.

## Integrated untargeted metabolomics workflow

This overview places the repository in a general untargeted LC–MS/MS analysis pipeline. The upstream tools generate compatible statistical feature lists and spectral annotations; **Poplar_untarget_phenolics** integrates these outputs across independent line-versus-control comparisons.

```mermaid
flowchart TD
    A["Experimental design and sample collection"] --> B["Sample extraction and analytical quality control"]
    B --> C["LC–MS/MS data acquisition"]
    C --> D["MZmine<br/>Feature detection, alignment and export"]
    D --> E["MetaboAnalyst<br/>Normalization, PCA and volcano analysis"]
    D --> F["GNPS2<br/>Feature-based molecular networking and library matching"]
    E --> G["Prescreened volcano tables<br/>One per line-versus-WT comparison"]
    F --> H["merged_results_with_gnps.tsv"]
    G --> I
    H --> J
    subgraph P["Poplar_untarget_phenolics — downstream integration"]
        I["Exact feature-string intersection<br/>Up / Down / Mixed"] --> J["GNPS Scan ID matching and spectral QC"]
        I --> L["Venn / UpSet<br/>All, Up and Down feature overlap"]
        J --> K["Chemical classification and exploratory enrichment"]
        K --> M["Sankey / alluvial<br/>Pathway → Superclass → Class"]
    end
    I --> N["Auditable Excel, TSV, figures and input provenance"]
    L --> N
    K --> N
    M --> N
    N --> O["Candidate prioritization and targeted validation"]
    classDef upstream fill:#E8F1F7,stroke:#527A94,color:#142F42,stroke-width:1.4px;
    classDef branch fill:#F6F0DF,stroke:#A78B42,color:#473914,stroke-width:1.4px;
    classDef module fill:#E1F3E9,stroke:#368565,color:#124A38,stroke-width:1.7px;
    classDef outcome fill:#F1E9F6,stroke:#82639B,color:#352348,stroke-width:1.4px;
    class A,B,C,D upstream;
    class E,F,G,H branch;
    class I,J,K,L,M module;
    class N,O outcome;
```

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
10. Export the analysis workbook, figures and input checksums.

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

Install the skill, upload the volcano lists and matching GNPS file, and specify the acquisition mode.

> Use Poplar_untarget_phenolics to analyze the uploaded volcano lists and GNPS results in positive-ion mode. Generate the intersection table, separate annotation and enrichment analyses, three-level classification flow diagrams for increased and decreased features, and Venn diagrams for line-specific and shared features.

Replace “positive-ion mode” with “negative-ion mode” as appropriate.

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

A **Venn diagram** represents how sets overlap. Each shape represents one transgenic line's prescreened differential-feature list, and each region shows the exact number of features present in that combination of lines **and absent from all other lists** in the same analysis scope. The central region represents the all-line intersection. These diagrams are schematic: area is not proportional to feature count.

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

### Outputs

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
| [scripts/classify.py](scripts/classify.py) | Versioned offline chemical classification |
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
