"""Check published Figure 1e against its archived triplicates.

Default runs offline using only the standard library and two CSV files.
--pdf tmp/B.pdf checks stored raster measurements (requires pypdf and Pillow).
--xlsx tmp/41467_2024_51857_MOESM15_ESM.xlsx checks the archived numeric cells.
"""
import argparse
import csv
import hashlib
import itertools
import json
from fractions import Fraction as Q
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

BASE = Path(__file__).resolve().parent
PDF_HASH = "7961ee2d532000dd4bfe6bc4c4a930ea1d15bbc9f1ebaea5d70e9780c755efb0"
XLSX_HASH = "546b21fbc008bb94b80c09ed3e48c0daf4b72d293fc162c9f247562bc33c8d07"
COLS = "DEFGHIJKL"
XS = (142, 194, 246, 350, 402, 455, 558, 611, 662)
# Coordinates in the 2000 x 1714 page-3 image. All intervals are inclusive.
TICKS = ((1294, 1296), (1364, 1367), (1436, 1438), (1506, 1509),
         (1578, 1580), (1648, 1651))
TOPS = ((1611, 1614), (1612, 1616), (1604, 1607), (1462, 1466),
        (1561, 1565), (1396, 1400), (1434, 1437), (1566, 1570), (1292, 1297))
WALLS = ((120, 123), (161, 164), (172, 175), (213, 216), (224, 226), (266, 268),
         (328, 331), (370, 373), (380, 383), (422, 425), (432, 435), (474, 476),
         (537, 539), (578, 581), (589, 592), (630, 633), (641, 644), (682, 685))
PAD = 2


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def middle(pair):
    return Q(sum(pair), 2)


def intervals(domain, predicate, width=1):
    out = []
    for flag, run in itertools.groupby(domain, key=predicate):
        if flag:
            r = list(run)
            if len(r) >= width:
                out.append((r[0], r[-1]))
    return tuple(out)


def check_image(pdf):
    from pypdf import PdfReader
    require(hashlib.sha256(pdf.read_bytes()).hexdigest() == PDF_HASH, "Unexpected PDF")
    image, = [obj.image for obj in PdfReader(pdf).pages[2].images
              if obj.image.size == (2000, 1714)]
    gray = image.convert("L")
    px = gray.load()
    ticks = [intervals(range(1280, 1655), lambda y: px[x, y] < 128)
             for x in range(101, 109)]
    require(intervals(range(118, 698), lambda x: px[x, 1643] < 128) == WALLS, "Walls")
    require(ticks.count(TICKS) >= 5, "Tick positions")
    require(all(t[1:] == TICKS[1:] and t[0] in ((1294, 1296), (1294, 1297))
                for t in ticks), "Tick sensitivity")
    for x, expected in zip(XS, TOPS):
        for cut, dx in itertools.product((100, 128, 160), (-1, 0, 1)):
            def long_line(y):
                return sum(px[x+dx+i, y] < cut for i in range(-18, 19)) >= 27
            top, = intervals(range(1280, 1647), long_line, 3)
            if (cut, dx) == (128, 0) or x == XS[2]:
                require(top == expected, f"Bar at {x}: {top} vs {expected}")
            require(abs(middle(top) - middle(expected)) <= Q(1, 2), "Contour shift")
    return {"upper_tick_1295_columns": ticks.count(TICKS), "contour_checks": 81}


def source():
    def rows(name):
        with (BASE / "source" / name).open(encoding="utf-8-sig", newline="") as f:
            return [r for r in csv.DictReader(f) if r["id"].startswith("B1e_")]
    ids = {r["cells"]: r["id"] for r in rows("groups.csv")
           if r["sheet"] == "Figure 1e" and r["panel"] == "B1e"}
    triplets = {r["id"]: [r[k] for k in ("y1", "y2", "y3")] for r in rows("triplets.csv")}
    require(len(ids) == len(triplets) == 9, "Expected nine bars")
    data = {}
    for col in COLS:
        key = ids[" ".join(col + str(i) for i in (5, 6, 7))]
        data[col] = key, triplets[key]
    return data


def check_sheet(path, data):
    require(hashlib.sha256(path.read_bytes()).hexdigest() == XLSX_HASH, "Unexpected workbook")
    with ZipFile(path) as z:
        rel = {r.get("Id"): r.get("Target")
               for r in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
        sheet, = [s for s in ET.fromstring(z.read("xl/workbook.xml")).findall(".//{*}sheet")
                  if s.get("name") == "Figure 1e"]
        target = rel[sheet.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")]
        root = ET.fromstring(z.read(target[1:] if target.startswith("/") else "xl/" + target))
        wanted = {col + str(i): v for col, (_, values) in data.items()
                  for i, v in enumerate(values, 5)}
        cells = {c.get("r"): c for c in root.findall(".//{*}c") if c.get("r") in wanted}
        for addr, value in wanted.items():
            c = cells[addr]
            require(c.get("t", "n") == "n" and Q(c.findtext("{*}v")) == Q(value), addr)
        styles = ET.fromstring(z.read("xl/styles.xml"))
        idx = int(cells["F7"].get("s"))
        fmt = styles.find("{*}cellXfs")[idx]
        require(idx == 9 and fmt.get("numFmtId") == "17"
                and fmt.get("applyNumberFormat") == "1", "F7 style")
        require(not any(n.get("numFmtId") == "17" for n in styles.findall(".//{*}numFmt")),
                "F7 style overridden")
        require(cells["F7"].findtext("{*}v") == "1444870", "F7 value")
    return {"cell_count": len(wanted), "F7_style": idx, "F7_numFmtId": 17}


def fmt(n):
    return f"{float(n):.9f}".rstrip("0").rstrip(".")


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdf", type=Path)
    parser.add_argument("--xlsx", type=Path)
    arg = parser.parse_args()
    data = source()
    checks = {}
    if arg.pdf:
        checks["image"] = check_image(arg.pdf)
    if arg.xlsx:
        checks["workbook"] = check_sheet(arg.xlsx, data)

    y0, y100 = middle(TICKS[-1]), middle(TICKS[0])
    scale = (y0 - y100) / 100
    results, errors, bad = [], [], []
    for i, (col, x, (a, b)) in enumerate(zip(COLS, XS, TOPS, strict=True)):
        key, values = data[col]
        v1, v2, v3 = map(Q, values)
        table = (v1 + v2 + v3) / 3
        ymid = middle((a, b))
        xmid = middle(tuple(map(middle, WALLS[2*i:2*i+2])))
        predicted_y = y0 - table * scale
        error = ymid - predicted_y
        lo, central, hi = ((y0-y)/scale for y in (b + PAD, ymid, a - PAD))
        third_lo, third_hi = (3*m - v1 - v2 for m in (lo, hi))
        fits = lo <= table <= hi
        require(fits == (third_lo <= v3 <= third_hi), "Interval consistency")
        if fits:
            errors.append(abs(error))
        else:
            bad.append(col)
        results.append([key, col, *values, x, *map(fmt, (xmid, xmid-x)), a, b,
                        *map(fmt, (ymid, central, lo, hi, table, predicted_y, error, abs(error))),
                        int(fits), *map(fmt, (third_lo, third_hi))])
    with (BASE / "figure_check.csv").open("w", encoding="utf-8", newline="") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(("id col raw5 raw6 raw7 x_probe x_center x_center_minus_probe_px "
                    "top_first top_last top_center figure_mean figure_lo figure_hi "
                    "table_mean table_projected_y figure_minus_table_y_px abs_error_px "
                    "fits third_lo_if_5_6_fixed third_hi_if_5_6_fixed").split())
        w.writerows(results)
    print(json.dumps(dict(compatible=len(errors), incompatible=bad,
                          max_compatible_error_px=fmt(max(errors)), checks=checks)))


if __name__ == "__main__":
    run()
