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
from statistics import NormalDist

SITES=[3,6,9,11,19]

LABELS=['P04','P05','P15','P16','P34']

class Conflict(RuntimeError):pass

def need(x,msg):
 if not x:raise Conflict(msg)

def decode_raw(path,job,part):
 b=raw(path);need(b[:8]==b'A1F64V1\n','RAW_MAGIC');hn=struct.unpack('<I',b[8:12])[0];h=json.loads(b[12:12+hn]);payload=b[12+hn:]
 need(h['chain']==job['chain'] and h['part']==part and h['start']==part*512 and h['rows']==512,'RAW_IDENTITY')
 need(h['columns']==S.columns(job) and h['data_sha256']==job['data_sha256'],'RAW_SCHEMA')
 need(digest(payload)==h['payload_sha256'] and len(payload)==512*1067*8,'RAW_HASH_SIZE')
 return h,np.frombuffer(payload,dtype='<f8').reshape(512,1067)

def evstats(ev):
 ev=np.asarray(ev,float);sp=D.split(ev);ess=D.ess_rows(sp);rr=D.raw_rhat(D.ranks(sp));p=float(ev.mean())
 return dict(fraction=p,rhat=rr,ess=ess,conditional_mcse=None if ess is None else math.sqrt(p*(1-p)/ess),constant=bool(np.all(ev==ev.flat[0])),rhat_le_1_01=None if rr is None else rr<=1.01,ess_ge_400=None if ess is None else ess>=400,mcse_le_0_01=None if ess is None else math.sqrt(p*(1-p)/ess)<=.01,
  chains=[float(x.mean()) for x in ev],halves=[[float(x[:2048].mean()),float(x[2048:].mean())] for x in ev],blocks=[[float(x[k*1024:(k+1)*1024].mean()) for k in range(4)] for x in ev],unobserved_sign_probability_not_established=p in (0.,1.))

def compact(ds,o,c,dg,refs):
 name=f'Z_o{o}_c{c}.bin';b=raw(R/ds/name,mref(ds,name,refs));need(b[:8]==b'A1F64V1\n','COMPACT_MAGIC')
 n=struct.unpack('<I',b[8:12])[0];h=json.loads(b[12:12+n]);payload=b[12+n:];cert=dg['compact_certificates'][c-1]
 need(h['outer']==o and h['chain']==c and h['rows']==4096 and h['dtype']=='<f8','COMPACT_IDENTITY')
 cols=[f'{kind}_Z.{j}.{k}' for kind in ['native','reconstructed'] for j in range(1,6) for k in range(1,4)]
 need(h['columns']==cols and len(payload)==4096*30*8 and digest(payload)==h['payload_sha256'],'COMPACT_LAYOUT')
 a=np.frombuffer(payload,dtype='<f8').reshape(4096,30);need(np.isfinite(a).all(),'COMPACT_NONFINITE')
 for k,v in [('native_source_sha256',a[:,:15]),('reconstructed_source_sha256',a[:,15:])]:
  need(digest(v.copy().tobytes())==h[k]==cert[k],'COMPACT_CERTIFICATE')
 need(np.allclose(a[:,:15],a[:,15:],atol=1e-8,rtol=1e-10),'FROZEN_Z_RECOVERY')
 return a

def as_csv(rows,fields=None,header=True):
 if not rows:return b''
 fields=fields or list(rows[0]);f=io.StringIO();w=csv.DictWriter(f,fieldnames=fields)
 if header:w.writeheader()
 for row in rows:w.writerow({k:json.dumps(v,separators=(',',':')) if isinstance(v,(list,dict)) else v for k,v in row.items()})
 return f.getvalue().encode()

def endpoint_case(ds):
 started=time.time();cpu0=time.process_time();root=R/ds
 need(read(root/'FINAL_STATUS.json')['status']=='S','DATASET_NOT_COMPLETE')
 refs={};old=read(root/'SUMMARY.json');truth=read(root/'TRUTH.json',mref(ds,'TRUTH.json',refs))
 need(old['weights']==[1/16]*16 and old['mixture_draws']==262144,'WEIGHT_CONFLICT')
 delta=np.empty((16,4,4096,5));erows=[];state_events=[]
 for o in range(1,17):
  guard(True);jd=read(root/f'omega_{o}.json',mref(ds,f'omega_{o}.json',refs));dg=read(root/f'DIAGNOSTICS_{o}.json',mref(ds,f'DIAGNOSTICS_{o}.json',refs))
  d=dg['diagnostics'];need(d['gate_pass'] and d['target_count']==1571 and not d['strict_failed_targets'] and d['divergences']==d['depth_hits']==0,'SAVED_GATE_CONFLICT')
  # Saved original diagnosis is inspected, never recomputed here.
  need(all(v['rhat'] is not None and v['rhat']<=1.01 and v['bulk_ess'] is not None and v['bulk_ess']>=400 and v['tail_ess'] is not None and v['tail_ess']>=400 for v in d['metrics'].values()),'SAVED_METRIC_CONFLICT')
  aa=np.stack([compact(ds,o,c,dg,refs) for c in range(1,5)])
  nat=aa[:,:,:15].reshape(4,4096,5,3);g,comp=L.contrasts(o,jd['omega'],nat,SITES,COHORT,guard)
  delta[o-1]=g['delta'].reshape(4,4096,5)
  need(comp==old['states'][o-1]['components'],'SAME_PATH_COMPONENT_CONFLICT')
  events=[]
  for j in range(5):
   now=L.empirical(g['delta'][:,j]);oldq=old['states'][o-1]['patients'][j]
   need(all(now[k]==oldq[k] for k in now),'SAME_PATH_STATE_SCORE_CONFLICT')
   v=delta[o-1,:,:,j];pair={}
   for name,indicator in [('delta_le_truth',v<=truth['delta'][j]),('delta_gt_zero',v>0)]:
    guard();q=evstats(indicator);row=dict(dataset=ds,outer=o,patient=LABELS[j],event=name,truth=truth['delta'][j],**q);erows.append(row);pair[name]=q
   events.append(pair)
  state_events.append(events)
  event('ENDPOINT_STATE_COMPLETE',dataset=ds,outer=o,event_targets=10,cpu_seconds=time.process_time()-cpu0)
  del aa,nat,g,dg;gc.collect()
 blocks=[];patients=[]
 for j,label in enumerate(LABELS):
  v=delta[:,:,:,j];full=L.empirical(v.ravel());oldq=old['patients'][j]
  need(all(full[k]==oldq[k] for k in full),'SAME_PATH_MIXTURE_CONFLICT')
  pieces=[('full',v)]+[(f'chain{c+1}',v[:,c,:]) for c in range(4)]+[(f'half{h+1}',v[:,:,h*2048:(h+1)*2048]) for h in range(2)]+[(f'block{k+1}',v[:,:,k*1024:(k+1)*1024]) for k in range(4)]
  qs=[]
  for name,a in pieces:
   guard();q=L.empirical(a.ravel());row=dict(dataset=ds,patient=label,part=name,truth=truth['delta'][j],covered=q['q025']<=truth['delta'][j]<=q['q975'],**q);blocks.append(row);qs.append(row)
  mixed_events={}
  for name in ['delta_le_truth','delta_gt_zero']:
   es=[s[j][name] for s in state_events];mc=[e['conditional_mcse'] for e in es]
   mixed_events[name]=dict(fraction=sum(e['fraction'] for e in es)/16,conditional_mcse=None if any(x is None for x in mc) else math.sqrt(sum(x*x for x in mc))/16,undefined_states=[i+1 for i,e in enumerate(es) if e['ess'] is None or e['rhat'] is None],scope='fixed16 conditional MCSE only; no cross-state ESS')
  endpoints={k:dict(min=min(q[k] for q in qs[1:]),max=max(q[k] for q in qs[1:]),full=full[k]) for k in ['q025','q975']}
  patients.append(dict(patient=label,truth=truth['delta'][j],summary=full,mixed_events=mixed_events,subset_endpoints=endpoints,subset_coverage=[dict(part=q['part'],covered=q['covered']) for q in qs],truth_ties=int(np.sum(v==truth['delta'][j])),scope='subset spread is descriptive, not quantile MCSE or a new coverage estimate'))
 return dict(dataset=ds,status='COMPLETE',states=16,event_targets=len(erows),patients=patients,cpu_seconds=time.process_time()-cpu0,wall_seconds=time.time()-started),erows,blocks


def oracle_summary(jd,diagnostic,arrays,truth,old,dataset):
 d=diagnostic['diagnostics']
 need(d['gate_pass'] and not d['strict_failed_targets'],'Oracle diagnostic failure.')
 nat=np.stack(arrays)[:,:,:15].reshape(4,4096,5,3)
 g,components=L.contrasts(1,jd['omega'],nat,SITES,COHORT)
 rows=[]
 for j,label in enumerate(LABELS):
  q=L.empirical(g['delta'][:,j]);ev=evstats((g['delta'][:,j].reshape(4,4096)>0));oq=old['patients'][j];tt=truth['delta'][j]
  rows.append(dict(dataset=dataset,patient=label,truth=tt,oracle_median=q['median'],oracle_q025=q['q025'],oracle_q975=q['q975'],oracle_width=q['q975']-q['q025'],oracle_error=q['median']-tt,oracle_covered=q['q025']<=tt<=q['q975'],oracle_positive=q['fraction_gt_zero'],old_median=oq['median'],old_q025=oq['q025'],old_q975=oq['q975'],old_error=oq['median']-tt,old_covered=oq['q025']<=tt<=oq['q975'],median_difference=q['median']-oq['median'],interval_width_difference=(q['q975']-q['q025'])-(oq['q975']-oq['q025']),positive_event=ev))
 return dict(dataset=dataset,patients=rows,components=components,numerical_draws=16384,baseline_states=1,scope='Truth-assisted baseline mechanism control; not a deployable patient method or a performance repetition.')
