import sys, os

def parse_mldist(path):
    with open(path, encoding="utf-8") as f:
        lines = [l.rstrip("\n") for l in f if l.strip()]
    n = int(lines[0].split()[0])
    names, mat = [], []
    for l in lines[1:n+1]:
        parts = l.split()
        names.append(parts[0])
        mat.append([float(x) for x in parts[1:]])
    return names, mat

class Node:
    __slots__ = ("name","length","support","children","parent")
    def __init__(self):
        self.name=""; self.length=0.0; self.support=""; self.children=[]; self.parent=None
    @property
    def is_leaf(self): return not self.children
    def leaves(self):
        if self.is_leaf: yield self; return
        for c in self.children: yield from c.leaves()
    def walk(self):
        yield self
        for c in self.children: yield from c.walk()

def parse_newick(s):
    s = s.strip().rstrip(";")
    i = 0
    def node():
        nonlocal i
        n = Node()
        if s[i] == "(":
            i += 1
            while True:
                ch = node(); ch.parent = n; n.children.append(ch)
                if s[i] == ",": i += 1; continue
                if s[i] == ")": i += 1; break
                raise ValueError(f"char {s[i]!r} at {i}")
        j = i
        while j < len(s) and s[j] not in ",():;": j += 1
        label = s[i:j]; i = j
        if n.is_leaf: n.name = label
        else: n.support = label
        if i < len(s) and s[i] == ":":
            j = i + 1
            while j < len(s) and (s[j].isdigit() or s[j] in ".eE+-"): j += 1
            n.length = float(s[i+1:j]); i = j
        return n
    return node()

def root_to_tip(root):
    out = {}
    def rec(n, acc):
        acc += n.length
        if n.is_leaf: out[n.name] = acc
        for c in n.children: rec(c, acc)
    rec(root, 0.0)
    return out

def sister_of(tip):
    p = tip.parent
    if p is None: return "", ""
    sibs = [c for c in p.children if c is not tip]
    if not sibs: return "", ""
    s = sibs[0]
    if s.is_leaf:
        return s.name.split("|")[0], p.support
    names = sorted(l.name.split("|")[0] for l in s.leaves())
    return f"clade of {len(names)} ({names[0]} ... {names[-1]})", p.support

def read_xlsx_rows(path):
    import openpyxl
    ws = openpyxl.load_workbook(path, read_only=True, data_only=True).active
    it = ws.iter_rows(values_only=True)
    header = [str(h).strip() if h is not None else "" for h in next(it)]
    for vals in it:
        r = {h: ("" if v is None else str(v).strip()) for h, v in zip(header, vals) if h}
        if r.get("species"):
            yield r

def build(mldist, treefile, outdir, meta_files):
    names, mat = parse_mldist(mldist)
    root = parse_newick(open(treefile, encoding="utf-8").read())
    tips = {t.name: t for t in root.leaves()}
    r2t = root_to_tip(root)

    meta = {}
    for p in meta_files:
        if not os.path.exists(p): continue
        for r in read_xlsx_rows(p):
            meta[r["species"].replace(" ", "_")] = r

    idx = {n: i for i, n in enumerate(names)}
    rows = []
    for name in names:
        base = name.split("|")[0]
        m = meta.get(base, {})
        d = [(mat[idx[name]][idx[o]], o) for o in names if o != name]
        nd, nn = min(d)
        t = tips.get(name)
        sis, sup = sister_of(t) if t else ("", "")
        rows.append({
            "species": base.replace("_", " "),
            "accession": name.split("|")[1] if "|" in name else "",
            "subfamily": m.get("subfamily", ""),
            "genus": m.get("genus", ""),
            "length_bp": m.get("length_bp", ""),
            "terminal_branch_length": round(t.length, 6) if t else "",
            "root_to_tip_distance": round(r2t.get(name, 0.0), 6),
            "nearest_relative": nn.split("|")[0].replace("_", " "),
            "nearest_distance": round(nd, 6),
            "sister_on_tree": sis.replace("_", " "),
            "sister_support": sup,
        })
    rows.sort(key=lambda r: (r["subfamily"], r["genus"], r["species"]))
    return names, mat, rows

def write_xlsx(names, mat, rows, out_matrix, out_summary):
    import openpyxl
    from openpyxl.styles import Font, PatternFill, Alignment
    from openpyxl.utils import get_column_letter
    from openpyxl.formatting.rule import ColorScaleRule

    hdr  = Font(name="Arial", size=9, bold=True, color="FFFFFF")
    body = Font(name="Arial", size=10)
    small= Font(name="Arial", size=8)
    fill = PatternFill("solid", fgColor="2F5597")

    wb = openpyxl.Workbook(); ws = wb.active; ws.title = "Pairwise distance"
    short = [n.split("|")[0].replace("_", " ") for n in names]
    ws.cell(row=1, column=1, value="species").font = hdr
    ws.cell(row=1, column=1).fill = fill
    for j, s in enumerate(short, start=2):
        c = ws.cell(row=1, column=j, value=s)
        c.font = hdr; c.fill = fill
        c.alignment = Alignment(textRotation=90, vertical="bottom")
        ws.column_dimensions[get_column_letter(j)].width = 6
    ws.row_dimensions[1].height = 150
    for i, s in enumerate(short, start=2):
        c = ws.cell(row=i, column=1, value=s); c.font = hdr; c.fill = fill
        for j in range(len(short)):
            v = mat[i-2][j]
            cc = ws.cell(row=i, column=j+2, value=round(v, 5))
            cc.font = small; cc.number_format = "0.000"
    ws.column_dimensions["A"].width = 30
    ws.freeze_panes = "B2"
    last = get_column_letter(len(short) + 1)
    ws.conditional_formatting.add(
        f"B2:{last}{len(short)+1}",
        ColorScaleRule(start_type="min", start_color="F8696B",
                       mid_type="percentile", mid_value=50, mid_color="FFEB84",
                       end_type="max", end_color="63BE7B"))
    wb.save(out_matrix)

    wb2 = openpyxl.Workbook(); ws2 = wb2.active; ws2.title = "Species summary"
    fields = list(rows[0].keys())
    widths = {"species":28,"accession":14,"subfamily":20,"genus":18,"length_bp":10,
              "terminal_branch_length":22,"root_to_tip_distance":21,
              "nearest_relative":28,"nearest_distance":17,
              "sister_on_tree":34,"sister_support":15}
    for j, h in enumerate(fields, 1):
        c = ws2.cell(row=1, column=j, value=h)
        c.font = Font(name="Arial", size=10, bold=True, color="FFFFFF"); c.fill = fill
        c.alignment = Alignment(vertical="center", wrap_text=True)
        ws2.column_dimensions[get_column_letter(j)].width = widths.get(h, 18)
    ws2.row_dimensions[1].height = 30
    for i, r in enumerate(rows, start=2):
        for j, h in enumerate(fields, 1):
            v = r[h]
            if h in ("length_bp","sister_support") and str(v).isdigit():
                v = int(v)
            c = ws2.cell(row=i, column=j, value=v); c.font = body
    nd = fields.index("nearest_distance") + 1
    ws2.conditional_formatting.add(
        f"{get_column_letter(nd)}2:{get_column_letter(nd)}{len(rows)+1}",
        ColorScaleRule(start_type="min", start_color="63BE7B",
                       end_type="max", end_color="F8696B"))
    ws2.freeze_panes = "A2"; ws2.auto_filter.ref = ws2.dimensions
    wb2.save(out_summary)

if __name__ == "__main__":
    if len(sys.argv) < 6:
        sys.exit(1)
    mldist, treefile, out_matrix, out_summary = sys.argv[1:5]
    names, mat, rows = build(mldist, treefile, os.path.dirname(out_matrix), sys.argv[5:])
    write_xlsx(names, mat, rows, out_matrix, out_summary)
    print(f"{out_matrix}: {len(names)}x{len(names)} distances")
    print(f"{out_summary}: {len(rows)} species")
