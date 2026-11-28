"""Scientific calculations and input validation for LongiPersist."""
import math, json, struct, hashlib, io, csv, copy, time
from pathlib import Path
from fractions import Fraction as F
from collections.abc import Mapping
from types import SimpleNamespace
import numpy as np
def need(value, message):
    if not value: raise ValueError(message)
I = SimpleNamespace(need=need)
import zipfile,re
def source(p):
    from public_support import verified_bytes
    return io.BytesIO(verified_bytes(p))

from xml.etree import ElementTree as ET

def xlsx(p):
    p=source(p);z=zipfile.ZipFile(p);ss=[]
    if "xl/sharedStrings.xml" in z.namelist():
        for si in ET.fromstring(z.read("xl/sharedStrings.xml")):ss.append("".join(si.itertext()))
    out=[]
    for row in ET.fromstring(z.read("xl/worksheets/sheet1.xml")).iter():
        if row.tag.rsplit("}",1)[-1]!="row":continue
        vals={}
        for c in row:
            txt="".join(t.text or "" for t in c.iter() if t.tag.rsplit("}",1)[-1] in ("v","t"))
            vals[re.sub(r"\d","",c.attrib.get("r",""))]=ss[int(txt)] if c.attrib.get("t")=="s" and txt else txt
        out.append((int(row.attrib["r"]),vals))
    return out

def fq(vals,weights,q):
    running=F(0)
    for val,w in sorted(zip(map(F,vals),weights)):
        running+=w
        if running>=q:return val
    raise ValueError("weighted_quantile")

def std(z,w):
    th=[];sc=[]
    for c in range(3):
        v=[r[c] for r in z];th.append(fq(v,w,F(1,2)));sc.append(fq(v,w,F(3,4))-fq(v,w,F(1,4)))
    assert all(v>0 for v in sc)
    return th,sc

def mscore(z,th,sc):return min((F(float(z[c]))-th[c])/sc[c] for c in range(3))

def summ(v):
    a=np.sort(np.asarray(v,float));assert len(a)>0 and np.isfinite(a).all()
    return dict(numerical_draws=len(a),q025=float(a[math.ceil(.025*len(a))-1]),q25=float(a[math.ceil(.25*len(a))-1]),median=float(a[math.ceil(.5*len(a))-1]),q75=float(a[math.ceil(.75*len(a))-1]),q975=float(a[math.ceil(.975*len(a))-1]),fraction_gt_zero=float(np.mean(a>0)))

def csv_bytes(rows):
    fields=list(dict.fromkeys(k for r in rows for k in r));stream=io.StringIO(newline="")
    w=csv.DictWriter(stream,fields,lineterminator="\n");w.writeheader();w.writerows(rows)
    return stream.getvalue().encode()
