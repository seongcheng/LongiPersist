"""Recompute the prespecified 241-dataset coverage summaries from recorded inputs."""
import argparse,copy,hashlib,json,zipfile
from pathlib import Path
from public_support import *
from scientific_context import context
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);args=p.parse_args()
out=output_directory(args.output);need(not any(out.iterdir()),'Choose an empty output directory.')
ctx=context();templates=[read((SIX if o==6 else T1)/f'omega_{o}.json') for o in range(1,17)]
archive=zipfile.ZipFile(runtime.DATA_DIR/'simulation/B_SOURCE_DATA_REPRODUCIBILITY.zip')
R=Path('replicates')
def from_archive(path,ref=None):
    key=path.as_posix()
    if path.name=='FINAL_STATUS.json':
        summary=json.loads(archive.read(str(path.parent/'SUMMARY.json')))
        need(summary['status']=='ALL_16_STRICT_GATES_PASS','Recorded simulation is not complete.');return {'status':'S'}
    if path.name.startswith('omega_'):
        o=int(path.stem.split('_')[1]);case=path.parts[1];rep=int(path.parts[2][1:]);jd=copy.deepcopy(templates[o-1])
        inp=json.loads(archive.read(str(path.parent/'INPUT.json')))['post_raw'];d=ctx.A2.conditional_data(inp,jd['omega'])
        for c,j in enumerate(jd['jobs'],1):
            j.update(data=d,init=ctx.A2.initial_post(d,c),seed=ctx.Q.seeds(case,rep)['chains'][str(o)][c-1]);j['data_sha256']=hashlib.sha256(json.dumps(d,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
        return jd
    need(key in archive.namelist(),'Missing archived scientific input: '+key)
    return json.loads(archive.read(key))
def write(name,v):(out/name).write_bytes(v if isinstance(v,bytes) else encode(v))
projection=functions(SCHEME/'common.py',['independent_projection','independent_reference'],vars(ctx))
mod=functions(DATA/'coverage/audit.py',['audit_summaries'],dict(vars(ctx),R=R,FP=ctx.PLAN,IP=projection,BASE_INPUTS=templates,read=from_archive,write=write,guard=lambda *a:None,event=lambda *a,**k:None,getref=lambda *a:None,digest=lambda b:hashlib.sha256(b).hexdigest(),encode=encode))
_,_,records,result=mod.audit_summaries()
print(json.dumps(dict(datasets=241,patient_rows=len(records),replay_performed=False)))
