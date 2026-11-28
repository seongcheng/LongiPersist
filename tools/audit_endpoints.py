"""Recompute endpoint events from explicitly supplied complete compact simulation draws."""
import argparse,hashlib,gc,json
from pathlib import Path
from public_support import *
from scientific_context import context
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--replicates',type=Path,required=True);p.add_argument('--dataset',required=True);p.add_argument('--output',type=Path,required=True);args=p.parse_args()
need(len(Path(args.dataset).parts)==2 and Path(args.dataset).parts[0] in {'C1','Z0'},'Use C1/rNNNN or Z0/rNNNN.')
root=args.replicates.resolve();case=root/args.dataset
need(case.is_dir() and (case/'SUMMARY.json').is_file(),'Supply a complete fitted simulation directory, including diagnostics and compact draws.')
out=output_directory(args.output);need(not any(out.iterdir()),'Choose an empty output directory.')
ctx=context()
def raw(p,ref=None):
    need(Path(p).is_file(),'Missing fitted input: '+Path(p).name);b=Path(p).read_bytes()
    if ref:need(hashlib.sha256(b).hexdigest()==ref['sha256'],'Input checksum mismatch.')
    return b
def read_input(p,ref=None):
    if Path(p).name=='FINAL_STATUS.json':
        q=json.loads(raw(Path(p).parent/'SUMMARY.json'));need(q['status']=='ALL_16_STRICT_GATES_PASS','Saved scientific gate failed.');return {'status':'S'}
    return json.loads(raw(p,ref))
m=functions(DATA/'endpoint/analysis.py',['endpoint_case'],dict(vars(ctx),R=root,gc=gc,raw=raw,read=read_input,mref=lambda *a:None,digest=lambda b:hashlib.sha256(b).hexdigest(),guard=lambda *a:None,event=lambda *a,**k:None))
result,events,blocks=m.endpoint_case(args.dataset)
(out/'RESULTS.json').write_bytes(encode(result));(out/'events.csv').write_bytes(m.as_csv(events));(out/'blocks.csv').write_bytes(m.as_csv(blocks))
