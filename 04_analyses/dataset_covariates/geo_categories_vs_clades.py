"""Condition categories of the 106 series from the GEO sample characteristics, tested against the clades.

For every series, the characteristics that differ between its E. coli samples in GEO are listed. A fixed table assigns each
type of characteristic to a category (genotype or strain, time or growth phase, medium or nutrient, treatment or stress,
library or assay). Neither the clades nor any other result of the study is used; a series can belong to several categories.
Each category is then tested against the three clades (exact Fisher-Freeman-Halton test, Benjamini-Hochberg over five tests).

Input:  folder with the GEO sample records, one text file per series (written by download_geo_sample_records.sh)
        Additional file 2 (.xlsx; sheet "Supp. Table S1", columns Dataset and Clade)
Usage:  python geo_categories_vs_clades.py <folder with the GEO records> <Additional file 2, .xlsx> <output.csv>
Output: geo_categories_per_dataset.csv (the columns GEO_... of Table S1)
Needs:  openpyxl"""
import collections, csv, glob, os, sys
from math import comb
import openpyxl

CATEGORIES = {
    "Genotype or strain": "genotype|genotype/variation|strain|strain background|srain|strain id|plasmid|synthetic circuit|resistance|"
                          "mutations|mutation(s)|individual|disease state|cell type",
    "Time or growth phase": "time|time point|timepoint|time point (minutes)|time point (h)|time-point|time incubated|time post-infection|"
                            "infection time|time after_rifampicin_addition_(minutes)|time induction|induction|hour|age|growth phase|"
                            "growth condition|phase|od600|growth time (hours)",
    "Medium or nutrient": "media|medium|carbon source|growth carbon source|nitrogen source|nitrogen condition|culture|culture type|"
                          "growth mode|sample port",
    "Treatment or stress": "treatment|agent|supplement|supplement added|temperature|temperature treatment|treatment concentration|moa|"
                           "arabinose concentration|antibiotic|gentamycin concentration (ug/ml)|ethanol treatment|culture/growth condition|"
                           "oxic/anoxic|location|phage name|phage moi|bacteriophage|t7 strain|t7 genotype|mg+2 (mm)|mg+2 (levels)|"
                           "na+1 (mm)|na+1 (levels)",
    "Library or assay": "molecule subtype|ribosome depletion|sample type|starting total rna|method|tex treatment|ercc standard|"
                        "ribosome-protected",
}
IGNORED = set("replicate|replicates|replicate number|biological replicate|technical replicate|batch|passed qc_mapped_reads|facs gate|"
              "(no tag)".split("|"))
CATEGORY_OF = {tag: (name,) for name, tags in CATEGORIES.items() for tag in tags.split("|")}


def categories(tag, values):
    """Category of a characteristic; two unspecific tags are assigned by their values."""
    if tag == "growth":
        return ("Time or growth phase", "Medium or nutrient") if any("minimal medium" in v for v in values) else ("Treatment or stress",)
    if tag == "condition":
        return ("Time or growth phase",) if any("h of growth" in v for v in values) else ("Treatment or stress",)
    if tag in IGNORED:
        return ()
    if tag not in CATEGORY_OF:
        sys.exit(f"characteristic without a category: {tag}")
    return CATEGORY_OF[tag]


def read_samples(path):
    samples = []
    with open(path, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith("^SAMPLE"):
                samples.append({"characteristics": [], "organism": "", "strategy": ""})
            elif samples and line.startswith("!Sample_"):
                key, _, value = line[8:].partition(" = ")
                if key.startswith("characteristics_ch"):
                    samples[-1]["characteristics"].append(value)
                elif key == "organism_ch1" and not samples[-1]["organism"]:
                    samples[-1]["organism"] = value
                elif key == "library_strategy":
                    samples[-1]["strategy"] = value
    return [s for s in samples if s["organism"].startswith("Escherichia coli") and s["strategy"] != "ChIP-Seq"]


def varying(samples):
    """Characteristics with at least two different values among the samples (samples without the tag are left out)."""
    values = collections.defaultdict(lambda: collections.defaultdict(list))
    for i, sample in enumerate(samples):
        for text in sample["characteristics"]:
            tag, sep, value = text.partition(": ")
            tag, value = (tag.strip().lower(), value.strip()) if sep else ("(no tag)", text.strip())
            values[tag][i].append(value)
    out = {tag: sorted({" + ".join(v) for v in d.values()}) for tag, d in values.items()}
    return {tag: v for tag, v in out.items() if len(v) > 1}


def exact_test(a, n):
    """Fisher-Freeman-Halton test of a 3 x 2 table; a = datasets with the category, n = datasets per clade."""
    t, total = sum(a), comb(sum(n), sum(a))
    weight = lambda i, j, k: comb(n[0], i) * comb(n[1], j) * comb(n[2], k)
    observed = weight(*a)
    return sum(w for i in range(min(n[0], t) + 1) for j in range(min(n[1], t - i) + 1)
               if t - i - j <= n[2] and (w := weight(i, j, t - i - j)) <= observed) / total


def benjamini_hochberg(p):
    order, q, low = sorted(range(len(p)), key=lambda i: -p[i]), [0] * len(p), 1
    for rank, i in zip(range(len(p), 0, -1), order):
        low = q[i] = min(low, p[i] * len(p) / rank)
    return q


folder, workbook, output = sys.argv[1:4]
rows = list(openpyxl.load_workbook(workbook, read_only=True)["Supp. Table S1"].iter_rows(min_row=2, max_row=108, values_only=True))
clade = {r[rows[0].index("Dataset")]: r[rows[0].index("Clade")] for r in rows[1:]}
names, table = list(CATEGORIES), {}
for path in sorted(glob.glob(os.path.join(folder, "GSE*.txt"))):
    series = os.path.basename(path)[:-4]
    found, tags = set(), []
    for tag, values in varying(read_samples(path)).items():
        new = categories(tag, values)
        found.update(new)
        tags += [tag] if new else []
    table[series] = ("; ".join(tags), [name in found for name in names])
assert set(table) == set(clade), "the series of the folder and of Table S1 differ"

with open(output, "w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["Dataset", "GEO_varying_characteristics"] + ["GEO_" + n.replace(" ", "_") for n in names])
    writer.writerows([s, tags] + flags for s, (tags, flags) in table.items())

clades = sorted(set(clade.values()))
n = [sum(c == k for c in clade.values()) for k in clades]
counts = [[sum(flags[i] for s, (_, flags) in table.items() if clade[s] == k) for k in clades] for i in range(len(names))]
p = [exact_test(a, n) for a in counts]
print("datasets per clade", dict(zip(clades, n)))
for name, a, p_value, q_value in zip(names, counts, p, benjamini_hochberg(p)):
    print(f"{name:22s} {a}  p = {p_value:.4f}  q = {q_value:.4f}")
print("series without a category:", sum(not any(f) for _, f in table.values()), "| with more than one:", sum(sum(f) > 1 for _, f in table.values()))
