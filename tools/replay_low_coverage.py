"""Replay one selected low-coverage example using complete fitted compact arrays."""
import argparse,json,hashlib,gc
from pathlib import Path
from public_support import *
from scientific_context import context
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--replicates',type=Path,required=True);p.add_argument('--dataset',required=True);p.add_argument('--output',type=Path,required=True);args=p.parse_args()
need(len(Path(args.dataset).parts)==2 and Path(args.dataset).parts[0] in {'C1','Z0'},'Use C1/rNNNN or Z0/rNNNN.')
root=args.replicates.resolve();case=root/args.dataset
need((case/'SUMMARY.json').is_file() and (case/'TRUTH.json').is_file(),'Supply full summary, truth, per-state diagnostics, omega inputs and compact Z arrays.')
out=output_directory(args.output);need(not any(out.iterdir()),'Choose an empty output directory.')
ctx=context();projection=functions(SCHEME/'common.py',['independent_reference'],vars(ctx))
def raw(p,ref=None):
    need(Path(p).is_file(),'Missing fitted input: '+Path(p).name);b=Path(p).read_bytes()
    if ref:need(hashlib.sha256(b).hexdigest()==ref['sha256'],'Input hash mismatch.')
    return b
m=functions(DATA/'coverage/audit.py',['replay'],dict(vars(ctx),R=root,FP=ctx.PLAN,IP=projection,Q=ctx.Q,gc=gc,raw=raw,read=lambda p,ref=None:json.loads(raw(p,ref)),getref=lambda *a:None,digest=lambda b:hashlib.sha256(b).hexdigest(),guard=lambda *a:None,event=lambda *a,**k:None))
d=dict(summary=read(case/'SUMMARY.json'),truth=read(case/'TRUTH.json'),refs={});checks=[]
result=m.replay(args.dataset,d,[],checks)
(out/'RESULTS.json').write_bytes(encode(result));(out/'scalar_checks.json').write_bytes(encode(checks))
