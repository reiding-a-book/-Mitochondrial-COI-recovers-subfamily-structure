import sys
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.formatting.rule import ColorScaleRule
from openpyxl.utils import get_column_letter

def readfa(path):
    seqs, name = {}, None
    for line in open(path, encoding="utf-8"):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]; seqs[name] = []
        elif name:
            seqs[name].append(line.upper())
    return {k: "".join(v) for k, v in seqs.items()}

def pdist(a, b):
    # uncorrected p-distance, pairwise deletion of gaps and ambiguous bases
    n = d = 0
    for x, y in zip(a, b):
        if x in "ACGT" and y in "ACGT":
            n += 1; d += x != y
    return d / n if n else float("nan")

aln = readfa(sys.argv[1]); names = list(aln)
short = [n.split("|")[0].replace("_", " ") for n in names]
wb = openpyxl.Workbook(); ws = wb.active; ws.title = "p-distance"
hdr = Font(name="Arial", size=9, bold=True, color="FFFFFF"); fill = PatternFill("solid", fgColor="2F5597")
ws.cell(row=1, column=1, value="species").font = hdr; ws.cell(row=1, column=1).fill = fill
for j, s_ in enumerate(short, start=2):
    c = ws.cell(row=1, column=j, value=s_); c.font = hdr; c.fill = fill
    c.alignment = Alignment(textRotation=90, vertical="bottom")
    ws.column_dimensions[get_column_letter(j)].width = 6
ws.row_dimensions[1].height = 150; ws.column_dimensions["A"].width = 30
for i, a in enumerate(names, start=2):
    c = ws.cell(row=i, column=1, value=short[i-2]); c.font = hdr; c.fill = fill
    for j, b in enumerate(names, start=2):
        v = 0.0 if a == b else pdist(aln[a], aln[b])
        cc = ws.cell(row=i, column=j, value=round(v, 4)); cc.number_format = "0.0%"
        cc.font = Font(name="Arial", size=8)
last = get_column_letter(len(names) + 1)
ws.conditional_formatting.add(f"B2:{last}{len(names)+1}",
    ColorScaleRule(start_type="min", start_color="FDE725", mid_type="percentile", mid_value=50,
                   mid_color="21918C", end_type="max", end_color="440154"))
ws.freeze_panes = "B2"
wb.save(sys.argv[2])
print(f"{sys.argv[2]}: {len(names)}x{len(names)} p-distances")
