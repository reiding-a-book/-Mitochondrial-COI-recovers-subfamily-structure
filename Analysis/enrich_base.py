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
