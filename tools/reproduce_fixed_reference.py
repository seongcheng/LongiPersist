"""Recompute fixed-reference sensitivities from archived conditional draws."""
import argparse,json
from fractions import Fraction
from pathlib import Path
from public_support import *
from scientific_context import context
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);p.add_argument('--method',choices=['fixed_all32768','fixed_selected16'],required=True);args=p.parse_args()
out=output_directory(args.output);need(not any(out.iterdir()),'Choose an empty output directory.')
ctx=context();G=load('aggregate_fixed',MAIN/'aggregate.py');G.C=ctx.C
m=functions(PILOT/'real_analysis.py',['chunk','zpost','summarize','score_fixed'],dict(read=read,guard=lambda:None,OLD=MAIN,ledger=ctx.LEDGER,S=ctx.S,C=ctx.C,G=G))
ref=read(PILOT/'FIXED_REFERENCES.json')[args.method];th,sc=[[Fraction(x) for x in part] for part in ref['exact']]
groups=[];components=[]
for o in range(1,17):
    od,z=m.zpost(o);g,cc=m.score_fixed(o,od,z,th,sc);groups.append(g);components+=cc;print('Scored state',o,flush=True)
(out/'SCORES.json').write_bytes(encode(dict(method=args.method,patients=m.summarize(groups),components=components,reference=ref)))
