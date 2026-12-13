#!/usr/bin/env bash
set -euo pipefail

#modify <desired_folder>, <personal email>, <your_username>, <download_folder> to personal path

TREE_DIR="$HOME/<desired_folder>"
EMAIL=<personal email>
MARKER="COI"
MIN_BP=400
MAX_BP=900
THREADS="AUTO"
BOOTSTRAP=1000
ROOT_CANDIDATES="Rhinelepis_aspera Pseudorinelepis_genibarbis"
WIN_DOWNLOADS="/mnt/c/Users/<your_user>/<download_folder>"
CORE="$TREE_DIR/Gene_data"

# Input species lists (Excel)
INPUT_DIR="${INPUT_DIR:-$WIN_DOWNLOADS/Gene_data/Base}"
TARGETS_XLSX="$INPUT_DIR/targets_Loricariidae.xlsx"
OUTGROUP_XLSX="$INPUT_DIR/outgroup.xlsx"

SELF="$(cd "$(dirname "$0")" && pwd)/$(basename "$0")"

mkdir -p "$TREE_DIR"; cd "$TREE_DIR"

cat > "$TREE_DIR/fetch_sequences.py" <<'FETCHEOF'
import argparse, json, sys, time, urllib.parse, urllib.request
from xml.etree import ElementTree

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

MARKERS = {
    "COI":        ('("COI"[Gene] OR "COX1"[Gene] OR "cytochrome c oxidase subunit I"[Title])',
                   (400, 2500), 655),
    "cytb":       ('("cytb"[Gene] OR "CYTB"[Gene] OR "cytochrome b"[Title])',
                   (400, 2000), 1140),
    "16S":        ('("16S"[Title] OR "16S ribosomal RNA"[Title])',
                   (350, 2500), 1550),
    "mitogenome": ('("complete genome"[Title] AND "mitochondrion"[Filter])',
                   (13000, 22000), 16500),
    "any":        ("", (1, 10**9), 1000),
}

def eutils(endpoint, params, email, api_key=None, retries=3):
    p = dict(params); p["tool"] = "loricariidae-fetch"; p["email"] = email
    if api_key:
        p["api_key"] = api_key
    url = f"{EUTILS}/{endpoint}?" + urllib.parse.urlencode(p)
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as exc:
            if attempt == retries - 1:
                raise
            sys.stderr.write(f"    retry {attempt+1} after {exc}\n")
            time.sleep(2 * (attempt + 1))

def search(species, marker, email, api_key, retmax=25):
    q, _, _ = MARKERS[marker]
    term = f'"{species}"[Organism]'
    if q:
        term += " AND " + q
    term += " NOT UNVERIFIED[Keyword]"
    raw = eutils("esearch.fcgi",
                 {"db": "nuccore", "term": term, "retmax": retmax, "retmode": "json"},
                 email, api_key)
    return json.loads(raw)["esearchresult"].get("idlist", [])

def summaries(uids, email, api_key):
    raw = eutils("esummary.fcgi",
                 {"db": "nuccore", "id": ",".join(uids), "retmode": "xml"},
                 email, api_key)
    out = []
    for doc in ElementTree.fromstring(raw).iter("DocSum"):
        rec = {"Id": (doc.findtext("Id") or "").strip()}
        for item in doc.iter("Item"):
            if item.get("Name") in ("Caption", "Title", "Slen", "Length", "AccessionVersion"):
                rec[item.get("Name")] = (item.text or "").strip()
        try:
            rec["len"] = int(rec.get("Length") or rec.get("Slen") or 0)
        except ValueError:
            rec["len"] = 0
        out.append(rec)
    return out

def choose(cands, marker):
    _, (lo, hi), ideal = MARKERS[marker]
    inrange = [c for c in cands if lo <= c["len"] <= hi]
    pool, flag = (inrange, "OK") if inrange else (cands, "OUT OF RANGE")
    if not pool:
        return None, "NOT FOUND"
    return min(pool, key=lambda c: abs(c["len"] - ideal)), flag

def fasta(uid, email, api_key):
    return eutils("efetch.fcgi",
                  {"db": "nuccore", "id": uid, "rettype": "fasta", "retmode": "text"},
                  email, api_key)

def read_xlsx(path):
    """(header, rows) from the first sheet of an .xlsx; header in row 1, blank rows skipped."""
    import openpyxl
    ws = openpyxl.load_workbook(path, read_only=True, data_only=True).active
    it = ws.iter_rows(values_only=True)
    header = [str(h).strip() if h is not None else "" for h in next(it)]
    rows = []
    for vals in it:
        r = {h: ("" if v is None else str(v).strip()) for h, v in zip(header, vals) if h}
        if r.get("species"):
            rows.append(r)
    return [h for h in header if h], rows

def load_targets(path):
    return read_xlsx(path)[1]

SOURCE_FIELDS = ["species", "genus", "subfamily", "sequencing_category",
                 "accession", "length_bp", "marker_searched", "n_candidates",
                 "ncbi_title", "source_url", "retrieved_utc", "status"]

def write_sources(rows, path):
    import openpyxl
    from openpyxl.styles import Font, PatternFill
    wb = openpyxl.Workbook(); ws = wb.active; ws.title = "Sources"
    ws.append(SOURCE_FIELDS)
    for c in ws[1]:
        c.font = Font(bold=True, color="FFFFFF"); c.fill = PatternFill("solid", fgColor="2F5597")
    for r in rows:
        ws.append(r)
    ws.freeze_panes = "A2"
    wb.save(path)

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--targets", default="targets_Loricariidae.xlsx")
    p.add_argument("--email", required=True)
    p.add_argument("--api-key", default=None)
    p.add_argument("--marker", default="COI", choices=sorted(MARKERS))
    p.add_argument("--tier", default="genome", choices=["genome", "sequenced", "all"])
    p.add_argument("--out-fasta", default="sequences_Loricariidae.fasta")
    p.add_argument("--out-sources", default="sources_Loricariidae.xlsx")
    p.add_argument("--limit", type=int, default=0)
    a = p.parse_args()

    keep = {"genome":    {"Complete genome", "Mitochondrial genome only"},
            "sequenced": {"Complete genome", "Mitochondrial genome only",
                          "Partial DNA sequences"},
            "all":       None}[a.tier]

    targets = [r for r in load_targets(a.targets)
               if keep is None or r.get("sequencing_category", "") in keep]
    if a.limit:
        targets = targets[:a.limit]

    _, (lo, hi), ideal = MARKERS[a.marker]
    print(f"{len(targets)} species | {a.marker} | {lo}-{hi} bp, ideal {ideal}")

    delay = 0.11 if a.api_key else 0.34
    found = flagged = missing = 0
    lengths = []

    src_rows = []
    class _Rows:
        def writerow(self, row): src_rows.append(row)
    w = _Rows()
    with open(a.out_fasta, "w", encoding="utf-8") as fa:

        for i, t in enumerate(targets, 1):
            sp = t["species"]
            stamp = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
            base = [sp, t["genus"], t["subfamily"], t["sequencing_category"]]
            try:
                uids = search(sp, a.marker, a.email, a.api_key); time.sleep(delay)
                if not uids:
                    missing += 1
                    print(f"[{i}/{len(targets)}] {sp:34s} none")
                    w.writerow(base + ["", "", a.marker, 0, "", "", stamp, "NOT FOUND"])
                    continue
                cands = summaries(uids, a.email, a.api_key); time.sleep(delay)
                best, flag = choose(cands, a.marker)
                if best is None:
                    missing += 1
                    print(f"[{i}/{len(targets)}] {sp:34s} none")
                    w.writerow(base + ["", "", a.marker, len(uids), "", "", stamp, "NOT FOUND"])
                    continue
                rec = fasta(best["Id"], a.email, a.api_key).strip(); time.sleep(delay)
                acc = best.get("AccessionVersion") or best.get("Caption", best["Id"])
                body = "\n".join(rec.split("\n")[1:])
                fa.write(f">{sp.replace(' ', '_')}|{acc}\n{body}\n")
                w.writerow(base + [acc, best["len"], a.marker, len(uids),
                                   best.get("Title", ""),
                                   f"https://www.ncbi.nlm.nih.gov/nuccore/{acc}",
                                   stamp, flag])
                lengths.append(best["len"]); found += 1
                if flag != "OK":
                    flagged += 1
                mark = "" if flag == "OK" else "  OUT OF RANGE"
                print(f"[{i}/{len(targets)}] {sp:34s} {acc:14s} {best['len']:>7} bp{mark}")
            except Exception as exc:
                missing += 1
                print(f"[{i}/{len(targets)}] {sp:34s} ERROR {exc}")
                w.writerow(base + ["", "", a.marker, "", "", "", stamp, f"ERROR: {exc}"])

    write_sources(src_rows, a.out_sources)
    print(f"{found} written, {flagged} out of range, {missing} missing")
    if lengths:
        lengths.sort()
        print(f"min {lengths[0]} median {lengths[len(lengths)//2]} max {lengths[-1]} bp")

if __name__ == "__main__":
    main()
FETCHEOF

cat > "$TREE_DIR/filter_fasta.py" <<'FILTEREOF'
import sys

def records(path):
    name, seq = None, []
    for line in open(path, encoding="utf-8"):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq)
            name, seq = line, []
        elif name is not None:
            seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)

def main(src, dst, lo, hi):
    kept, dropped = [], []
    for name, seq in records(src):
        (kept if lo <= len(seq) <= hi else dropped).append((name, seq))
    with open(dst, "w", encoding="utf-8") as f:
        for name, seq in kept:
            f.write(name + "\n")
            for i in range(0, len(seq), 60):
                f.write(seq[i:i+60] + "\n")
    print(f"kept {len(kept)} ({lo}-{hi} bp)")
    for name, seq in sorted(dropped, key=lambda r: -len(r[1])):
        print(f"dropped {len(seq):>7} bp {name[1:]}")
    if kept:
        lens = sorted(len(s) for _, s in kept)
        print(f"min {lens[0]} median {lens[len(lens)//2]} max {lens[-1]} bp")

if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit(1)
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
FILTEREOF

cat > "$TREE_DIR/relationships.py" <<'RELEOF'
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
RELEOF

cat > "$TREE_DIR/enrich_base.py" <<'ENRICHEOF'
import sys

EXTRA = ["accession", "length_bp", "ncbi_title", "source_url", "retrieved_utc", "status"]
WIDTHS = {"species": 30, "genus": 20, "subfamily": 20, "sequencing_category": 26,
          "accession": 16, "length_bp": 11, "ncbi_title": 52, "source_url": 46,
          "retrieved_utc": 22, "status": 14}

def read_xlsx(path):
    """(header, rows) from the first sheet of an .xlsx; header in row 1, blank rows skipped."""
    import openpyxl
    ws = openpyxl.load_workbook(path, read_only=True, data_only=True).active
    it = ws.iter_rows(values_only=True)
    header = [str(h).strip() if h is not None else "" for h in next(it)]
    rows = []
    for vals in it:
        r = {h: ("" if v is None else str(v).strip()) for h, v in zip(header, vals) if h}
        if r.get("species"):
            rows.append(r)
    return [h for h in header if h], rows

def load(targets_path, sources_path):
    src = {r["species"]: r for r in read_xlsx(sources_path)[1]}
    header, rows = read_xlsx(targets_path)
    fields = [h for h in header if h not in EXTRA] + EXTRA
    for r in rows:
        s = src.get(r["species"], {})
        for k in EXTRA:
            r[k] = s.get(k, "")
    return fields, rows

def write_xlsx(fields, rows, path):
    import openpyxl
    from openpyxl.styles import Font, PatternFill, Alignment
    from openpyxl.utils import get_column_letter

    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Base"
    hdr = Font(name="Arial", size=10, bold=True, color="FFFFFF")
    body = Font(name="Arial", size=10)
    link = Font(name="Arial", size=10, color="0563C1", underline="single")
    fill = PatternFill("solid", fgColor="2F5597")
    miss = PatternFill("solid", fgColor="FCE4D6")

    for j, h in enumerate(fields, 1):
        c = ws.cell(row=1, column=j, value=h)
        c.font = hdr; c.fill = fill
        c.alignment = Alignment(vertical="center", wrap_text=True)
        ws.column_dimensions[get_column_letter(j)].width = WIDTHS.get(h, 18)
    ws.row_dimensions[1].height = 28

    url_col = fields.index("source_url") + 1 if "source_url" in fields else None
    len_col = fields.index("length_bp") + 1 if "length_bp" in fields else None

    for i, r in enumerate(rows, start=2):
        for j, h in enumerate(fields, 1):
            v = r.get(h, "")
            if h == "length_bp" and v:
                try:
                    v = int(v)
                except ValueError:
                    pass
            c = ws.cell(row=i, column=j, value=v)
            c.font = body
            c.alignment = Alignment(vertical="top", wrap_text=(h == "ncbi_title"))
        if url_col and r.get("source_url"):
            c = ws.cell(row=i, column=url_col)
            c.hyperlink = r["source_url"]
            c.font = link
        if len_col:
            ws.cell(row=i, column=len_col).number_format = "#,##0"
        if not r.get("accession"):
            for j in range(1, len(fields) + 1):
                ws.cell(row=i, column=j).fill = miss

    ws.freeze_panes = "A2"
    ws.auto_filter.ref = ws.dimensions
    wb.save(path)

def main(targets_path, sources_path, out_path):
    fields, rows = load(targets_path, sources_path)
    linked = sum(1 for r in rows if r.get("accession"))
    write_xlsx(fields, rows, out_path)
    print(f"{out_path}: {len(rows)} rows, {linked} with accessions")

if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(1)
    main(sys.argv[1], sys.argv[2], sys.argv[3])
ENRICHEOF

cat > "$TREE_DIR/pdistance.py" <<'PDISTEOF'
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
PDISTEOF

mkdir -p "$TREE_DIR/input"
for WB in "$TARGETS_XLSX" "$OUTGROUP_XLSX"; do
  if [ ! -f "$WB" ]; then
    echo "ERROR: input workbook not found: $WB"
    exit 1
  fi
done
cp "$TARGETS_XLSX" "$TREE_DIR/input/targets_Loricariidae.xlsx"
cp "$OUTGROUP_XLSX" "$TREE_DIR/input/outgroup.xlsx"
TARGETS="$TREE_DIR/input/targets_Loricariidae.xlsx"
OUTGROUP="$TREE_DIR/input/outgroup.xlsx"
echo "in-group list:  $TARGETS_XLSX"
echo "out-group list: $OUTGROUP_XLSX"

# remove CSV files written by earlier versions of this script
rm -f "$TREE_DIR"/sources_*.csv "$TREE_DIR"/outgroup.csv

rm -f "$TREE_DIR"/aligned_Loricariidae.fasta.* "$TREE_DIR"/with_outgroup.fasta

python "$TREE_DIR/fetch_sequences.py" \
  --email "$EMAIL" --tier genome --marker "$MARKER" \
  --targets     "$TARGETS" \
  --out-fasta   "$TREE_DIR/ingroup.fasta" \
  --out-sources "$TREE_DIR/sources_ingroup.xlsx"

python "$TREE_DIR/fetch_sequences.py" \
  --email "$EMAIL" --tier all --marker "$MARKER" \
  --targets     "$OUTGROUP" \
  --out-fasta   "$TREE_DIR/outgroup.fasta" \
  --out-sources "$TREE_DIR/sources_outgroup.xlsx"

cat "$TREE_DIR/ingroup.fasta" "$TREE_DIR/outgroup.fasta" > "$TREE_DIR/all_raw.fasta"
python "$TREE_DIR/filter_fasta.py" \
  "$TREE_DIR/all_raw.fasta" "$TREE_DIR/sequences_Loricariidae.fasta" "$MIN_BP" "$MAX_BP"

N=$(grep -c '>' "$TREE_DIR/sequences_Loricariidae.fasta")
if [ "$N" -lt 4 ]; then
  echo "only $N sequences after filtering"; exit 1
fi

mafft --auto --quiet "$TREE_DIR/sequences_Loricariidae.fasta" \
  > "$TREE_DIR/aligned_Loricariidae.fasta"

ROOT_ON=""
for CAND in $ROOT_CANDIDATES; do
  if grep -q "^>${CAND}|" "$TREE_DIR/aligned_Loricariidae.fasta"; then
    ROOT_ON=$(grep -o "^>${CAND}|[^ ]*" "$TREE_DIR/aligned_Loricariidae.fasta" \
              | head -1 | cut -c2-)
    break
  fi
done

if [ -n "$ROOT_ON" ]; then
  iqtree3 -s "$TREE_DIR/aligned_Loricariidae.fasta" -B "$BOOTSTRAP" \
          -o "$ROOT_ON" -nt "$THREADS" \
          --prefix "$TREE_DIR/Loricariidae_ML" -redo -quiet
else
  iqtree3 -s "$TREE_DIR/aligned_Loricariidae.fasta" -B "$BOOTSTRAP" \
          -nt "$THREADS" --prefix "$TREE_DIR/Loricariidae_ML" -redo -quiet
fi

rm -rf "$CORE"
mkdir -p "$CORE/Base" "$CORE/Data" "$CORE/Vital" "$CORE/Analysis"

cp "$SELF" "$CORE/run_all.sh"

python "$TREE_DIR/enrich_base.py" \
  "$TARGETS" "$TREE_DIR/sources_ingroup.xlsx" \
  "$CORE/Base/targets_Loricariidae.xlsx"
python "$TREE_DIR/enrich_base.py" \
  "$OUTGROUP" "$TREE_DIR/sources_outgroup.xlsx" \
  "$CORE/Base/outgroup.xlsx"

cp "$TREE_DIR/ingroup.fasta"                "$CORE/Data/"
cp "$TREE_DIR/outgroup.fasta"               "$CORE/Data/"
cp "$TREE_DIR/all_raw.fasta"                "$CORE/Data/"
cp "$TREE_DIR/sequences_Loricariidae.fasta" "$CORE/Data/"
cp "$TREE_DIR/aligned_Loricariidae.fasta"   "$CORE/Data/"
cp "$TREE_DIR"/sources_*.xlsx               "$CORE/Data/"
cp "$TREE_DIR"/Loricariidae_ML.*            "$CORE/Data/"

python "$TREE_DIR/relationships.py" \
  "$TREE_DIR/Loricariidae_ML.mldist" "$TREE_DIR/Loricariidae_ML.treefile" \
  "$CORE/Vital/pairwise_distances.xlsx" "$CORE/Vital/species_relationships.xlsx" \
  "$TREE_DIR/sources_ingroup.xlsx" "$TREE_DIR/sources_outgroup.xlsx"

python "$TREE_DIR/pdistance.py" \
  "$TREE_DIR/aligned_Loricariidae.fasta" "$CORE/Data/pdistance_matrix.xlsx"

# analysis scripts: the helpers written above, plus the figure/stats scripts from Final_project/code
cp "$TREE_DIR"/fetch_sequences.py "$TREE_DIR"/filter_fasta.py "$TREE_DIR"/relationships.py \
   "$TREE_DIR"/enrich_base.py "$TREE_DIR"/pdistance.py "$CORE/Analysis/"
for PY in make_figures.py pdistance_stats.py; do
  if [ -f "$WIN_DOWNLOADS/Final_project/code/$PY" ]; then
    cp "$WIN_DOWNLOADS/Final_project/code/$PY" "$CORE/Analysis/"
  fi
done

cp "$TREE_DIR/Loricariidae_ML.treefile"   "$CORE/Vital/"
cp "$TREE_DIR/Loricariidae_ML.iqtree"     "$CORE/Vital/"
cp "$TREE_DIR/aligned_Loricariidae.fasta" "$CORE/Vital/"
cp "$TREE_DIR"/sources_*.xlsx           "$CORE/Vital/"

if [ -d "$WIN_DOWNLOADS" ]; then
  rm -rf "$WIN_DOWNLOADS/Gene_data" 2>/dev/null || true
  mkdir -p "$WIN_DOWNLOADS/Gene_data"
  cp -rf "$CORE/." "$WIN_DOWNLOADS/Gene_data/"
  find "$WIN_DOWNLOADS/Gene_data" -name '*.part' -delete 2>/dev/null || true
  echo "copied to $WIN_DOWNLOADS/Gene_data"
else
  echo "$WIN_DOWNLOADS not found; skipped Windows copy"
fi

echo
echo "sequences: $(grep -c '>' "$TREE_DIR/aligned_Loricariidae.fasta")"
grep -m1 'Input data:'                 "$TREE_DIR/Loricariidae_ML.iqtree" || true
grep -m1 'Model of substitution:'      "$TREE_DIR/Loricariidae_ML.iqtree" || true
grep -m1 'Log-likelihood of the tree:' "$TREE_DIR/Loricariidae_ML.iqtree" || true
grep -m1 'Total tree length'           "$TREE_DIR/Loricariidae_ML.iqtree" || true
echo "root: ${ROOT_ON:-none}"
echo
find "$CORE" -type f | sort
