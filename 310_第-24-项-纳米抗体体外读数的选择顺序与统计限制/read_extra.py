"""Extract only two published in-vitro receptor-binding panels. No fitting."""
from pathlib import Path
from fractions import Fraction
from hashlib import sha256
from zipfile import ZipFile
from xml.etree import ElementTree as ET
import json, posixpath, re

BASE = Path(__file__).resolve().parent
TARGET = BASE / "source" / "extra.json"

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def source(name,digest,other=()):
    for d in [BASE]+[BASE.parent / key for key in other]:
        p=d/"source"/name
        if p.is_file() and sha256(p.read_bytes()).hexdigest()==digest:
            return p
    raise FileNotFoundError("Missing original or unexpected hash: "+name)

def panel(path, sheet):
    with ZipFile(path) as z:
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        chosen, = [s for s in wb.findall(".//{*}sheet") if s.get("name")==sheet]
        rel, = [v for k,v in chosen.attrib.items() if k.endswith("}id")]
        links=ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        ref, = [a.get("Target") for a in links if a.get("Id")==rel]
        part=posixpath.normpath(posixpath.join("xl",ref)).lstrip("/")
        ws=ET.fromstring(z.read(part))
        shared=ET.fromstring(z.read("xl/sharedStrings.xml"))
        merged={r.get("ref") for r in ws.findall(".//{*}mergeCell")}
        values={}
        for cell in ws.findall(".//{*}sheetData/{*}row/{*}c"):
            addr=cell.get("r")
            require(cell.find("{*}f") is None, "Unexpected formula in "+addr)
            val=cell.findtext("{*}v")
            if val is None:
                continue
            if cell.get("t")=="s":
                val="".join(
                    t.text or "" for t in shared[int(val)].findall(".//{*}t"))
            else:
                require(cell.get("t","n")=="n","Unexpected cell type "+addr)
            require(addr not in values,"Repeated address "+addr)
            values[addr]=val.strip()
        return values,merged

def extract(path,sheet,layout,rows):
    d,merged=panel(path,sheet)
    if sheet=="Extended data 1e":
        require(d["B1"]=="Binding (% max)" and d["B3"]=="[Nanobody] nM","Unexpected units")
        require({"C3:F3","G3:J3","K3:N3"} <= merged,"Unexpected 2025 headers")
        for i,cols in enumerate(layout.values(),5):
            require(d[cols[0]+"3"]==d["P"+str(i)] and d["Q"+str(i)]=="n = 4 biological replicates","Unexpected 2025 sample size")
        require(d["F8"]=="18.3681934*", "Unexpected F8 flag")
    else:
        require(d["B5"]=="α1AAR [nM]" and "flow cytometry" in d["B2"],"Unexpected 2023 header")
        require({"C5:E5","F5:H5","I5:K5","L5:N5","O5:Q5"} <= merged,"Unexpected 2023 groups")
        require(len(set(d[k[0]+"5"] for k in layout.values()))==5,"Missing 2023 label")

    def read(addr):
        value=d[addr]
        if sheet=="Extended data 1e" and addr=="F8":
            value=value[:-1]  # Prespecified reading. Retain the flag in the original workbook.
        require(re.fullmatch(r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?",value),"Unexpected text "+addr)
        return Fraction(value)

    levels={row:read("B"+str(row)) for row in rows}
    require(len(set(levels.values()))==len(rows) and min(levels.values())>=0,"Invalid abscissae")
    require((min(levels.values())==0)==(sheet=="Extended data 1e"),"Unexpected origin")
    return {k:[[str(levels[r]),r,[str(read(c+str(r))) for c in cols]]
               for r in sorted(levels,key=levels.get)] for k,cols in layout.items()}

def main():
    old=source("41586_2025_9265_MOESM4_ESM.xlsx",
               "00508f871fc80600a623a70b02316138809997a9d3ac09869920f6f875286baf",
               ("23_mixture","nanobody_mixture_20261228"))
    new=source("41467_2023_39310_MOESM4_ESM.xlsx",
               "66c7ccad37287d98d43a5cc903de0cfbfeb1d8042bc2af22bef1c4f7aa7a575a")
    data=extract(old,"Extended data 1e",{"E1":"CDEF","E2":"GHIJ","E3":"KLMN"},range(5,13))
    data.update(extract(new,"Fig 1b",{"C1":"CDE","C2":"FGH","C3":"IJK","C4":"LMN","C5":"OPQ"},range(6,10)))
    TARGET.write_bytes((json.dumps(data,indent=1)+"\n").encode("utf8"))
    print("Extracted",len(data),"series,",sum(len(q)for q in data.values()),"rows,",
          sum(len(row[2])for group in data.values()for row in group),"responses")
    print("extra.json SHA-256",sha256(TARGET.read_bytes()).hexdigest())

if __name__=="__main__":
    main()
