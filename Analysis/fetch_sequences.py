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
