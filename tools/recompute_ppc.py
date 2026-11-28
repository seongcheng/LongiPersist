"""Recompute the frozen 16-state posterior predictive checks."""
import argparse,hashlib,json,struct,time
from pathlib import Path
import numpy as np
from public_support import *
from scientific_context import context,chunk
ctx=context();globals().update(vars(ctx));SEEDS=read(SCHEME/'SEEDS.json');OLD=MAIN
PLAN=ctx.PLAN

def omega(o):return read(MAIN/f'omega_{o}.json')
def baseline_at(c,i):
    st,og,loc=Q.baseline_at(c,i)
    return st,og,None,loc
class CaptureRNG:
 def __init__(self,seed):self.rng=np.random.Generator(np.random.PCG64(seed));self.counts=[];self.probs=[]
 def standard_normal(self,*a,**kw):return self.rng.standard_normal(*a,**kw)
 def multinomial(self,n,p):
  y=self.rng.multinomial(n,p);self.counts.append(y);self.probs.append(np.array(p));return y

def calculate():
 summaries={};posit=PLAN['positive87_zero_based'];assert len(posit)==87
 for phase in ['baseline','post']:
  start=time.time();recs=[];observed=None;counts=[];ids=[]
  for o in range(1,17):
   od=omega(o);cache={}
   if phase=='baseline':
    st,oo,v,loc=baseline_at(od['source_chain'],od['source_saved_index']);d=PLAN['baseline_data'];kind='baseline';assert np.allclose(oo['Z0'],od['omega']['Z0'],atol=1e-9,rtol=1e-10),'PPC_SOURCE_STATE_MISMATCH'
   else:d=od['jobs'][0]['data'];kind='conditional'
   for lev in ['conditional','fresh_residual']:
    for r in range(8):
     seed=next(x['seed'] for x in SEEDS['ppc'] if x['phase']==phase and x['level']==lev and x['outer']==o and x['replicate']==r)
     if phase=='post':
      c=r//2+1;idx=[1023,3071][r%2];j=od['jobs'][c-1]
      if (c,idx) not in cache:
       h,a=chunk(OLD/f'{j["id"]}_p{idx//512}.bin');assert h['chain']==c and h['start']==idx//512*512 and h['data_sha256']==j['data_sha256'] and h['columns']==S.columns(j)
       row=dict(zip(h['columns'],map(float,a[idx%512])));cache[c,idx]=A2.post_record(row,d)[0]
      st=cache[c,idx];loc=dict(chain=c,index=idx,path=f'analysis/main/{j["id"]}_p{idx//512}.bin')
     rng=CaptureRNG(seed);rep,obs=A2.ppc(d,st,kind,lev,rng,posit);yy=np.array(rng.counts);pp=np.array(rng.probs);assert yy.shape==(d['N'],102) and np.all(yy.sum(1)==np.array(d['TR']))
     # Cross-check observed and replicate deviances with the same pi used by the original implementation.
     independent_obs=M.ppc_statistics(d,d['nR'],pp,posit);independent_rep=M.ppc_statistics(d,yy,pp,posit)
     assert obs['deviance_by_site']==independent_obs['deviance_by_site'] and rep['deviance_by_site']==independent_rep['deviance_by_site'],'PPC_PROBABILITY_MAPPING_CONFLICT'
     common={k:obs[k] for k in ['spectrum100_half','spectrum87_no_pseudocount','spectrum87_status','empirical_ZD','zero_program_by_site','zero_frozen87_by_site']}
     if observed is None:observed=common
     else:assert common==observed,'PPC_OBSERVED_DATA_CONFLICT'
     recs.append(dict(level=lev,outer=o,replicate_id=r,seed=seed,source=loc,replicate=rep,observed_deviance_by_site=obs['deviance_by_site'],observed_empirical_minus_predicted_ZD=obs['empirical_minus_predicted_ZD'],count_record_index=len(counts)));counts.append(yy.astype('<i8'));ids.append(dict(outer=o,level=lev,seed=seed,source=loc))
   print('PPC',phase,'outer',o,flush=True)
  undefined=[dict(index=i,level=x['level'],outer=x['outer'],field='spectrum87_no_pseudocount',status=x['replicate']['spectrum87_status']) for i,x in enumerate(recs) if x['replicate']['spectrum87_no_pseudocount'] is None]
  if observed['spectrum100_half'] is None or any(x['replicate']['spectrum100_half'] is None for x in recs):summary=dict(status='UNKNOWN_REQUIRED_PRIMARY_STATISTIC',fit_pass=None)
  else:summary=A2.ppc_summary(recs,observed,phase)
  sub=[]
  for lev in ['conditional','fresh_residual']:
   for o in range(1,17):
    rr=[x for x in recs if x['outer']==o and x['level']==lev];sub.append(dict(level=lev,outer=o,replicates=len(rr),scope='descriptive only; no subgroup pass/fail',deviance_mean_by_site=np.mean([x['replicate']['deviance_by_site'] for x in rr],axis=0).tolist(),undefined87=sum(x['replicate']['spectrum87_no_pseudocount'] is None for x in rr)))
  raw=np.stack(counts).tobytes();header=E.encoded(dict(format='PPC_COUNT_I64LE_V1',shape=[256,d['N'],102],dtype='<i8',records=ids,payload_sha256=hashlib.sha256(raw).hexdigest()));E.write('PPC_'+phase.upper()+'_COUNTS.bin',b'PPC64V1\n'+struct.pack('<I',len(header))+header+raw)
  E.write('PPC_'+phase.upper()+'_RECORDS.json',dict(phase=phase,observed=observed,records=recs,undefined=undefined,subgroups=sub))
  summaries[phase]=dict(**summary,replicates_per_level=128,undefined87_count=len(undefined),observed87_status=observed['spectrum87_status'],scope='16 selected baseline states only' if phase=='baseline' else '16 states, 4 chains, fixed1023/3071 indices',fresh_residual='program residual redraw only, latent coordinates held; common fresh pi for obs/rep',limitations='Posterior predictive compatibility only; subgroup summaries descriptive; no interval coverage or calibrated p value')
  E.write('PPC_SUMMARY.json',dict(phases=summaries,completed_phases=list(summaries),sampling_starts=0,total_replications=256*len(summaries)))
 print('PPC_COMPLETE',json.dumps(summaries),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    out=output_directory(args.output);need(not any(out.iterdir()),'Choose an empty output directory.')
    def write(n,v):
        (out/n).write_bytes(v if isinstance(v,bytes) else encode(runtime.portable(v)))
    E.write=write
    calculate()
