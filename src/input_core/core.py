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
from fractions import Fraction

class Hold(RuntimeError): pass

def need(ok,reason):
    if not ok: raise Hold(reason)

def finite(xs):
    need(all(type(x) in (int,float) and math.isfinite(x) for x in xs),"NONFINITE")

def rational(x):
    if isinstance(x,F): return x
    if isinstance(x,dict) and set(x)=={"num_hex","den_hex"}:
        return F(int(x["num_hex"],16),int(x["den_hex"],16))
    need(not isinstance(x,bool),"BOOLEAN_AS_NUMBER")
    return F(x)

def wire(x):
    if isinstance(x,F): return {"num_hex":hex(x.numerator),"den_hex":hex(x.denominator)}
    if isinstance(x,float):
        need(math.isfinite(x),"NONFINITE_WIRE")
        return {"float64":(0.0 if x==0 else x).hex()}
    if isinstance(x,dict): return {str(k):wire(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)): return [wire(v) for v in x]
    need(x is None or type(x) in (str,int,bool),"WIRE_TYPE")
    return x

def un_wire(x):
    if isinstance(x,dict):
        if set(x)=={"float64"}:
            v=float.fromhex(x["float64"]);finite([v]);return v
        if set(x)=={"num_hex","den_hex"}: return rational(x)
        return {k:un_wire(v) for k,v in x.items()}
    if isinstance(x,list):return [un_wire(v) for v in x]
    return x

def json_bytes(x):
    return (json.dumps(x,ensure_ascii=False,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode()

def strict_json(raw):
    def pairs(items):
        out={}
        for k,v in items: need(k not in out,"DUPLICATE_JSON_KEY");out[k]=v
        return out
    def bad(x):raise Hold("NONFINITE_JSON:"+x)
    return json.loads(raw,object_pairs_hook=pairs,parse_constant=bad)

def digest(x):return hashlib.sha256(json_bytes(wire(x))).hexdigest()

def jcs_ascii(x):
    """Exact JCS subset: ASCII keys/text, safe integers, bool/null, no JSON floats."""
    def check(v):
        if isinstance(v,dict):
            need(all(type(k)is str and k.isascii() for k in v),"JCS_ASCII_KEYS")
            for w in v.values():check(w)
        elif isinstance(v,list):
            for w in v:check(w)
        elif type(v)is str:need(v.isascii(),"JCS_ASCII_TEXT")
        else:need(v is None or type(v)is bool or type(v)is int and abs(v)<=2**53-1,"JCS_SUBSET")
    check(x)
    return json.dumps(x,ensure_ascii=False,sort_keys=True,separators=(",",":"),allow_nan=False).encode()

def lse(v):
    finite(v);need(v,"EMPTY_LSE");m=max(v)
    return m+math.log(math.fsum(math.exp(x-m) for x in v))

def sigmoid(x):
    finite([x])
    return 1/(1+math.exp(-x)) if x>=0 else math.exp(x)/(1+math.exp(x))

def validate_counts(d):
    required={"P","J","N","G","patient","site","TS","TR","NL","nR","w","kappa"}
    need(required<=set(d) and not ({"truth","latent","oracle"}&set(d)),"OBSERVATION_FIELDS")
    need(all(type(d[k])is int and d[k]>0 for k in ("P","J","N","G")) and d["G"]==100,"DIMENSION")
    n=d["N"]
    need(all(len(d[k])==n for k in ("patient","site","TS","TR","NL","nR")),"DATA_LENGTH")
    need(len(d["w"])==100 and all(v>=0 for v in d["w"]) and d["kappa"]==10000,"PROGRAM")
    finite(d["w"]); owners={};seen=set()
    for i in range(n):
        p,j=d["patient"][i],d["site"][i]
        need(type(p)is int and type(j)is int and 1<=p<=d["P"] and 1<=j<=d["J"],"LAYOUT_RANGE")
        need((p,j) not in seen and (j not in owners or owners[j]==p),"SITE_OWNERSHIP")
        owners[j]=p;seen.add((p,j))
        need(all(type(d[k][i])is int for k in ("TS","TR","NL")),"COUNT_INTEGER")
        need(d["TS"][i]>0 and d["TR"][i]>0 and 0<=d["NL"][i]<=d["TS"][i],"SENDER_SUPPORT")
        row=d["nR"][i]
        need(len(row)==102 and all(type(x)is int and x>=0 for x in row) and sum(row)==d["TR"][i],"RECEIVER_TOTAL")
    return d

def take_sites(d,indices):
    out=dict(d)
    for k in ("patient","site","TS","TR","NL","nR"):out[k]=[d[k][i] for i in indices]
    out["N"]=len(indices);return validate_counts(out)
