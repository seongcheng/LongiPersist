"""Recompute four-chain diagnostics; preserve constant targets and failures."""
import argparse,json,math
from pathlib import Path
import numpy as np
from public_support import *
from scientific_context import context,chunk

def calculate(doc,root,kind,selection,strict=False):
    ctx=context();jobs=[j for j in doc['jobs'] if j['kind']==kind and j['id'].startswith('baseline_c' if kind=='baseline' else 'post_o')];need(len(jobs)==4,'Four chains are required.')
    n=jobs[0]['saved'];need(all(j['saved']==n for j in jobs),'Uniform chain length required.')
    columns=ctx.S.columns(jobs[0]);matrix=None;sample=np.empty((4,n,3))
    for ch,j in enumerate(jobs):
        step=128 if kind=='baseline' else 512
        for part in range(math.ceil(n/step)):
            path=root/(j['id']+f'_p{part}.bin');need(path.is_file(),'Missing draw part: '+path.name)
            h,a=chunk(path)
            need(h['chain']==ch+1 and h['part']==part and h['start']==part*step and h['data_sha256']==j['data_sha256'] and h['columns']==columns,'Draw identity mismatch.')
            for k,row in enumerate(a):
                rr=dict(zip(columns,map(float,row)));ix=part*step+k
                if kind=='baseline':
                    st,og,view=ctx.A2.baseline_record(rr,j['data'])
                    t=ctx.D.baseline_targets(st,og,j['data'],ctx.LEDGER,ctx.CB)
                else:
                    st,view=ctx.A2.post_record(rr,j['data'])
                    t=ctx.D.conditional_targets(st,doc['omega'],ctx.PLAN['baseline_data'],j['data'],ctx.LEDGER,ctx.CB)
                if matrix is None:
                    names=sorted(t) if selection=='all' else sorted(x for x in t if x.startswith(('Z.','M.','C.','Delta.','beta.')))
                    matrix=np.empty((4,n,len(names)));look={v:i for i,v in enumerate(names)}
                matrix[ch,ix]=[t[x] for x in names]
                sample[ch,ix]=[rr[x] for x in ['divergent__','treedepth__','energy__']]
        print('Reconstructed chain',ch+1,flush=True)
    chains=[[dict(targets=ctx.L.VectorMap(matrix[c,k],names,look),divergent__=sample[c,k,0],treedepth__=sample[c,k,1],energy__=sample[c,k,2]) for k in range(n)] for c in range(4)]
    d=ctx.D.diagnose(chains,names,expected_draws=n)
    if strict:
        bad=[name for name,m in d['metrics'].items() if any(m[k] is None or not math.isfinite(m[k]) or (m[k]>1.01 if k=='rhat' else m[k]<400) for k in ['rhat','bulk_ess','tail_ess'])]
        d['strict_failed_targets']=bad;d['gate_pass']=bool(d['gate_pass'] and not bad)
    d['target_scope']=selection;d['complete_target_family']=selection=='all'
    d['energy_scope']='Retained draws; full-transition BFMI cannot be recovered from thinned draws.' if jobs[0]['thin']>1 else 'All retained post-warmup transitions.'
    if selection!='all':d['full_analysis_gate_pass']=None
    return d

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--analysis',choices=['baseline','main','COPY','T0','T1-short','T1-long'],default='main')
    p.add_argument('--outer',type=int,choices=range(1,17),default=1)
    p.add_argument('--targets',choices=['all','scores'],default='all')
    p.add_argument('--draws-root',type=Path);p.add_argument('--output',type=Path,required=True)
    args=p.parse_args();out=output_directory(args.output);need(not any(out.iterdir()),'Choose an empty output directory.')
    file=next(f for f,o in analysis_inputs(args.analysis) if o in (None,args.outer));doc=read(file)
    d=calculate(doc,args.draws_root or file.parent,'baseline' if args.analysis=='baseline' else 'conditional',args.targets,True)
    (out/'DIAGNOSTICS.json').write_bytes(encode(d))
    print(json.dumps({k:d[k] for k in ['gate_pass','target_count','undefined','divergences','depth_hits','rhat_max','target_scope']}))
if __name__=='__main__':main()
