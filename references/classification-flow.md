# Direction-specific classification alluvial diagrams

Run automatically after annotation with classification_flow: true (default). Install matplotlib alongside pandas, numpy, scipy and openpyxl for figures. Set false to skip. For an already analysed workbook with Summary, Up_Direct, Down_Direct and existing classification fields, use:
python scripts/plot_classification_flow.py --workbook analysis.xlsx --output-dir figures
Use a fresh output directory; explicit --overwrite is available for this standalone command.

## Data and hierarchy
- Count only QC-passing direct putatively annotated Up/Down Scan IDs, not all significant features or unique compounds. Mixed, unmatched, propagated and suspect hits are not included. Count each eligible Scan ID once.
- Use the selected run-wide taxonomy. With supplied NPClassifier, plot its single pathway, superclass, and class labels. Do not form Cartesian products from multi-label cells; unpaired multi-label records are shown once in a grey Ambiguous hierarchy lane. For valid single pathway and class with missing superclass, use an Unresolved superclass node (incomplete hierarchy). Missing pathway/class is Unclassified.
- With local name rules, use documented figure-specific hierarchy from scripts/plot_classification_flow.py. Aggregate the existing Flavonoid families bin and Phenylpropanoid-related families bin under the broad local Phenylpropanoid-related families parent for visualization, and distinguish Flavonoids and C6–C3 phenylpropanoids as superclasses. Other local parent labels remain as assigned and use explicit local superclass mapping. This grouping is for the figure only, not a change to Analysis_Pathway, ORA or NPClassifier.
- Keep unsupported features in a grey Unclassified path and report classified versus total counts. Node identity is contextual (full parent prefix), so repeated class labels under different parents remain distinct; counts reconcile to their branches. The two panels have independent within-panel width scales, with shared pathway colors, so compare printed counts for absolute changes.
- This is a descriptive count visualization, not a test of enrichment, metabolic flux, or expression. Do not call local diagrams NPC/NPClassifier.

## Outputs and checks
PNG at 300 dpi and SVG with editable text: Up, Down, combined Up_Down. A flow plot always has three ranked columns and each node displays its feature count in parentheses. Empty direction shows a clear empty-data label. Excel Flow_Features records every plotted ID and exact hierarchy/status/basis; Flow_Counts records per-path cardinality. Standalone CLI exports corresponding TSV files. Validate node sums at each level, unique Scan IDs, paths against the direct-annotation tables, and figures for clipping/overlap. Verify independent panels and shared colors before delivery.
