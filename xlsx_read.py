import zipfile, re
import xml.etree.ElementTree as ET
N = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
def col(ref):
    n = 0
    for ch in re.match(r"[A-Z]+", ref).group():
        n = n*26 + ord(ch)-64
    return n-1
def load(path):
    z = zipfile.ZipFile(path)
    ss = []
    if "xl/sharedStrings.xml" in z.namelist():
        ss = ["".join(t.text or "" for t in si.iter(N+"t")) for si in ET.fromstring(z.read("xl/sharedStrings.xml"))]
    names = [s.get("name") for s in ET.fromstring(z.read("xl/workbook.xml")).iter(N+"sheet")]
    out = {}
    for i, name in enumerate(names, 1):
        rows = []
        for _, el in ET.iterparse(z.open(f"xl/worksheets/sheet{i}.xml")):
            if el.tag != N+"row": continue
            d = {}
            for c in el.findall(N+"c"):
                v = c.find(N+"v"); t = c.get("t")
                if t == "inlineStr": val = "".join(x.text or "" for x in c.iter(N+"t"))
                elif v is None: continue
                elif t == "s": val = ss[int(v.text)]
                elif t in ("str", "e"): val = v.text
                else: val = float(v.text)
                d[col(c.get("r"))] = val
            rows.append([d.get(k) for k in range(max(d, default=-1)+1)])
            el.clear()
        w = max(map(len, rows))
        out[name] = [r+[None]*(w-len(r)) for r in rows]
    return out
