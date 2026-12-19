"""Local, versioned name-based chemical taxonomy; not NPClassifier or identification."""
import re
import json
import pandas as pd

VERSION = "poplar-local-name-rules-v1.0"
DIRECT = "Direct library match (putative)"
UNKNOWN = "Unclassified"
FIELDS = ["Analysis_Class", "Analysis_Pathway", "Classification_Source",
          "Classification_Basis", "Classification_Confidence"]
# Specific aliases and named families; no generic 'acid', 'flavonoid' or glycoside guess.
# Pathway values are broad chemical/biosynthetic-family bins, NOT measured pathways.
RULES = [
    ("HCA", "Hydroxycinnamic acids and derivatives", "Phenylpropanoid-related families",
     r"\b(?:neo|crypto)?chlorogenic[ -]?acid\b|\b(?:caffeoyl|feruloyl|coumaroyl|sinapoyl)(?:[ -]?quinic|[ -]?shikimic|\b)|\b(?:caffeic|ferulic|coumaric|sinapic|hydroxycinnamic)[ -]acid\b|\b(?:caffeate|ferulate|coumarate|sinapate)\b"),
    ("DHF", "Dihydroflavonols", "Flavonoid families",
     r"\b(?:dihydroflavonol|dihydroquercetin|dihydrokaempferol|dihydromyricetin|taxifolin|aromadendrin|ampelopsin)\b"),
    ("FOL", "Flavonols", "Flavonoid families",
     r"\b(?:flavonol|quercetin|kaempferol|isorhamnetin|myricetin|fisetin|rutin|hyperoside|guajavarin|quercitrin|isoquercitrin|astragalin|nicotiflorin|avicularin|robinin)\b"),
    ("FONE", "Flavones", "Flavonoid families",
     r"\b(?:flavone|apigenin|luteolin|chrysin|tricin|acacetin|orientin|isoorientin|vitexin|isovitexin|baicalein|baicalin)\b"),
    ("FAN", "Flavanones", "Flavonoid families",
     r"\b(?:flavanone|naringenin|naringin|hesperetin|hesperidin|eriodictyol|pinocembrin|liquiritigenin)\b"),
    ("F3OL", "Flavan-3-ols", "Flavonoid families",
     r"\b(?:catechin|epicatechin|gallocatechin|epigallocatechin|procyanidin|prodelphinidin)\b"),
    ("ANTH", "Anthocyanins and anthocyanidins", "Flavonoid families",
     r"\b(?:cyanidin|delphinidin|pelargonidin|malvidin|peonidin|petunidin|anthocyanin|anthocyanidin)\b"),
    ("SAL", "Salicinoids", "Salicinoid families",
     r"\b(?:salicin|salicortin|tremulacin|tremuloidin|populin|salireposide|salicinoid)\b"),
    ("BEN", "Benzenoids", "Benzenoid families",
     r"\b(?:benzoic|hydroxybenzoic|gentisic|salicylic|vanillic|syringic|gallic|protocatechuic)[ -]acid\b|\b(?:benzoate|gentisate|salicylate|vanillate|syringate|benzaldehyde|vanillin|syringaldehyde|benzyl[ -]alcohol)\b"),
    ("PE", "Phenylethanoids", "Aromatic specialized metabolite families",
     r"\b(?:phenylethyl|phenethyl|phenylethanol|hydroxytyrosol|tyrosol)\b|\bphenethyl[ -]alcohol\b"),
    ("PHE", "Phenylalanine derivatives", "Aromatic amino acid families",
     r"\bphenylalanine\b|\bphenylpyruv(?:ate|ic[ -]acid)\b|\bphenyllactic[ -]acid\b"),
    ("OA", "Organic acids", "Organic acid families",
     r"\b(?:citric|isocitric|malic|succinic|fumaric|tartaric|oxalic|quinic|shikimic|saccharic|glucaric|gluconic|lactic|pyruvic|malonic|ascorbic)[ -]?acid\b|\b(?:citrate|isocitrate|malate|succinate|fumarate|quinate|shikimate|gluconate|glucarate|lactate|pyruvate|ascorbate)\b"),
    ("LIP", "Lipids and lipid derivatives", "Lipid families",
     r"\b(?:fatty[ -]acid|phosphatidyl\w+|lysophosphatidyl\w+|glycerolipid|ceramide|sphingomyelin|galactolipid|oxylipin|traumatic[ -]acid|jasmonic[ -]acid|linoleic[ -]acid|linolenic[ -]acid|oleic[ -]acid|palmitic[ -]acid|stearic[ -]acid)\b|\b(?:octadeca\w*|hexadeca\w*)[ -]acid\b|\b(?:fa|pe|pc|pg|pi|ps|pa|lpe|lpc|dgmg|mgdg|dgdg|dg|tg)\s*\(?\d{1,2}:\d"),
    ("COUM", "Coumarins", "Phenylpropanoid-related families",
     r"\b(?:coumarin|scopoletin|scopolin|aesculin|esculin|esculetin|umbelliferone|fraxetin)\b"),
    ("SUGAR", "Sugars and sugar phosphates", "Carbohydrate families",
     r"\b(?:sucrose|raffinose|stachyose|trehalose|maltose|cellobiose|fructose|glucose|galactose|ribose)(?:[ -]\d[ -]phosphate)?\b"),
    ("NUC", "Nucleosides, nucleotides and nucleotide sugars", "Nucleotide families",
     r"\b(?:uridine|adenosine|guanosine|cytidine|thymidine|inosine|(?:udp|adp|gdp|utp|atp|gtp|ctp|ump|amp|gmp|cmp)(?:[ -](?:glucose|galactose|sugar))?)\b"),
    ("AA", "Other amino acids and derivatives", "Amino acid families",
     r"\b(?:glutamic[ -]acid|glutamate|glutamine|aspartic[ -]acid|aspartate|asparagine|alanine|valine|leucine|isoleucine|serine|threonine|lysine|arginine|proline|glycine|histidine|methionine|cysteine|tryptophan|tyrosine)\b"),
]
COMPILED = [(i,c,p,re.compile(x,re.I)) for i,c,p,x in RULES]
PLACEHOLDERS = {"", "nan", "none", "null", "na", "n/a", "unknown", "unclassified", "not classified", "-", "[]"}
def valid_np(v):
    if pd.isna(v) or str(v).strip().lower() in PLACEHOLDERS:
        return False
    s = str(v).strip()
    if s.startswith("["):
        try:
            a=json.loads(s.replace("'", '"'))
            return isinstance(a,list) and any(str(x).strip().lower() not in PLACEHOLDERS for x in a)
        except (ValueError,TypeError):
            return False
    return any(x.strip().lower() not in PLACEHOLDERS for x in s.split(";"))

def local_classify(name, annotation):
    if annotation != DIRECT:
        return (UNKNOWN, UNKNOWN, VERSION, "Non-direct or absent annotation; parent not classified", "Unclassified")
    s = str(name).lower().replace("_", " ")
    hits = {i:(c,p,m.group(0)) for i,c,p,rx in COMPILED if (m:=rx.search(s))}
    # Explicitly specific families outrank their constituent names only in these documented cases.
    if "HCA" in hits: hits.pop("OA", None)  # quinic acid ester
    if "NUC" in hits: hits.pop("SUGAR", None)  # nucleotide sugar
    if "DHF" in hits: hits.pop("FOL", None)
    if len(hits) != 1:
        reason = "No supported name rule" if not hits else "Conflicting rules: " + "; ".join(f"{i}:{v[2]}" for i,v in hits.items())
        return (UNKNOWN, UNKNOWN, VERSION, reason, "Unclassified")
    i,(c,p,evidence)=next(iter(hits.items()))
    return (c,p,VERSION,f"{i}: matched '{evidence}' in GNPS Compound_Name","Rule-supported (conditional on putative identity)")

def classify_run(g):
    """Select ONE coherent taxonomy for the entire run; preserve original NP columns."""
    direct = g[g.Annotation_Type.eq(DIRECT)]
    # Require both levels on every direct hit (even lower-QC legacy background).
    use_local = direct.empty or not all(direct[c].map(valid_np).all() for c in ("NP_Class","NP_Pathway"))
    taxonomy = VERSION if use_local else "NPClassifier (supplied)"
    rows=[]
    for r in g.itertuples(index=False):
        if use_local:
            rows.append(local_classify(r.Compound_Name,r.Annotation_Type))
        elif r.Annotation_Type == DIRECT:
            rows.append((r.NP_Class,r.NP_Pathway,taxonomy,"Supplied NPClassifier class and pathway labels","As supplied; not independently verified"))
        else:
            rows.append((UNKNOWN,UNKNOWN,taxonomy,"Non-direct annotation excluded", "Unclassified"))
    g=g.copy()
    g[FIELDS]=pd.DataFrame(rows,index=g.index,columns=FIELDS)
    return g,taxonomy
