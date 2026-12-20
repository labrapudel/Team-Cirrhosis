"""Audit published aggregates without private inputs or third-party packages."""
from pathlib import Path
import csv
from math import isclose
from zipfile import ZipFile
from xml.etree import ElementTree as ET

root = Path(__file__).resolve().parent

def rows(path):
    with (root/path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def legacy():
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    with ZipFile(root/"results/geo/gse25097_deg_results.xlsx") as book:
        sheets = list(ET.fromstring(book.read("xl/workbook.xml")).find(ns+"sheets"))
        assert sheets[1].get("name") == "Significant DEG"
        strings = ["".join(el.itertext()) for el in ET.fromstring(book.read("xl/sharedStrings.xml"))] if "xl/sharedStrings.xml" in book.namelist() else []
        data = ET.fromstring(book.read("xl/worksheets/sheet2.xml")).find(ns+"sheetData")
        for row in data:
            cells = {}
            for c in row.findall(ns+"c"):
                v = c.findtext(ns+"v")
                if c.get("t") == "s":
                    v = strings[int(v)]
                elif c.get("t") == "inlineStr":
                    v = "".join(c.itertext())
                cells[c.get("r")[0]] = v
            if row.get("r") == "1":
                assert cells["A"] == "Gene Symbol" and cells["I"] == "Regulation"
            else:
                yield cells.get("A"), cells.get("I")

def overlap(a,b):
    return [len({g for g,v in a if g and v==d} & {g for g,v in b if g and v==d}) for d in ("up","down")]

if not __debug__:
    raise RuntimeError("Run without -O")
a = [(r["GeneSymbol"], r["sig"]) for r in rows("results/venn/geo_genes.csv")]
b = [(r["Gene Symbol"], r["Regulation"]) for r in rows("results/venn/tcga_genes.csv")]
full = list(legacy())
tcga = rows("results/tcga/lihc_deseq2_degs.csv")
assert len(full)==2129 and len(tcga)==8860
assert overlap(a,b)==[24,55]
assert overlap(full,[(r["Symbol"],"up" if float(r["log2FoldChange"])>0 else "down") for r in tcga])==[136,286]
print("Historical GEO 2129, TCGA 8860. Venn UP/DOWN 24/55. Full tables 136/286.")
assert len(rows("results/geo/log2/GEO_DEG_log2_sig.csv"))==2504
panel = rows("data/processed/reference767.csv")
assert len(panel)==767 and sum(r["direction"]=="up" for r in panel)==350
comp = rows("results/ml/comparison.csv")
assert len(comp)==767 and {r["gene"] for r in comp}=={r["symbol"] for r in panel}
assert sum(r["beta563"]!="" for r in comp)==563
assert len(rows("results/ml/rf_svm_comparison.csv"))==9
scores = rows("results/ml/e7.csv")
assert len(scores)==3 and {r["cohort"] for r in scores}=={"GSE63898","GSE14520","GSE144269"}
for r in scores:
    tn,fp,fn,tp = (int(r[k]) for k in ("TN","FP","FN","TP"))
    assert tn+fp+fn+tp==int(r["n"]) and float(r["threshold"])==.5
    assert isclose(float(r["balanced_accuracy"]), (tn/(tn+fp)+tp/(tp+fn))/2)
assert sum(int(r["n"]) for r in scores)==981
assert sum(int(r["FP"]) for r in scores)==447
print("Panel 767/563, three external cohorts, 981 predictions, 447 false positives. OK")
