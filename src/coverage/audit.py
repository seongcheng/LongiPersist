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

SITES=[3,6,9,11,19]

LABELS=['P04','P05','P15','P16','P34']

class Conflict(RuntimeError):pass

def need(x,msg):
 if not x:raise Conflict(msg)

def independent_score(z,th,sc):
 vals=[(F.from_float(float(v))-th[k])/sc[k] for k,v in enumerate(z)]
 m=min(vals);return m,[i for i,v in enumerate(vals) if v==m]

def nums(v):
 a=np.asarray(v,float);return dict(mean=float(a.mean()),sd=float(a.std(ddof=0)),**L.empirical(a.ravel()))

def seeds(case,r):
 b=600000000+1000000*(1 if case=='C1' else 2)+1000*r
 return dict(case=case,replicate=r,draw_state=b+1,latent=b+2,counts=b+3,chains={str(o):[b+100+10*o+c for c in range(1,5)] for o in range(1,17)})

def check_job(jd,rawinput,o,case,rep,baseline):
 need(jd['omega']==baseline[o-1]['omega'],'FIXED_OMEGA_CHANGED')
 need(jd['source_chain']==baseline[o-1]['source_chain'] and jd['source_saved_index']==baseline[o-1]['source_saved_index'],'FIXED_STATE_INDEX_CHANGED')
 need(len(jd['jobs'])==4,'CHAIN_COUNT')
 for c,j in enumerate(jd['jobs'],1):
  need(j['chain']==c and j['seed']==seeds(case,rep)['chains'][str(o)][c-1],'CHAIN_SEED')
  for k,v in dict(warmup=1500,saved=4096,thin=1,adapt_delta=.95,max_depth=12).items():need(j[k]==v,'CONFIG:'+k)
  d=j['data'];need(d['site']==SITES,'JOB_SITES')
  need(digest(json.dumps(d,sort_keys=True,separators=(',',':'),allow_nan=False).encode())==j['data_sha256'],'JOB_DATA_HASH')
  for k in ['P','J','N','G','patient','site','TS','TR','NL','nR','w','kappa']:need(d[k]==rawinput[k],'INPUT_FIELD:'+k)
  for k in ['a','b','mu0','L_Sigma','rho','u','v','tau','d_scale','Lambda']:need(d[k]==jd['omega'][k],'OMEGA_FIELD:'+k)

def compact(path,ref,o,c,cert):
 b=raw(path,ref);need(b[:8]==b'A1F64V1\n','COMPACT_MAGIC');n=struct.unpack('<I',b[8:12])[0];need(0<n<262144,'COMPACT_HEADER');h=json.loads(b[12:12+n]);payload=b[12+n:]
 need(h['outer']==o and h['chain']==c and h['rows']==4096 and h['dtype']=='<f8','COMPACT_IDENTITY')
 cols=[f'{which}_Z.{j}.{k}' for which in ['native','reconstructed'] for j in range(1,6) for k in range(1,4)]
 need(h['columns']==cols and len(payload)==4096*30*8 and digest(payload)==h['payload_sha256'],'COMPACT_LAYOUT_OR_HASH')
 a=np.frombuffer(payload,dtype='<f8').reshape(4096,30)
 need(np.isfinite(a).all(),'COMPACT_NONFINITE')
 for key,sl in [('native_source_sha256',a[:,:15]),('reconstructed_source_sha256',a[:,15:])]:
  need(digest(sl.copy().tobytes())==h[key]==cert[key],'COMPACT_SOURCE_CERTIFICATE')
 need(np.allclose(a[:,:15],a[:,15:],atol=1e-8,rtol=1e-10),'DUAL_Z_RECOVERY')
 return a

def compare(q,old,message):
 need(all(k in q and q[k]==v for k,v in old.items()),message)

import gc
LAST_PARTIAL=None
def audit_summaries():
 data={};records=[];inherited=[];versions={};base=[]
 for o in range(1,17):
  jd=read(R/f'C1/r0001/omega_{o}.json');original=BASE_INPUTS[o-1];need(jd['omega']==original['omega'],'ORIGINAL_FIXED_OMEGA')
  base.append(jd)
 fixed_refs=[C.standardize(b['omega']['Z0'],W) for b in base]
 for case,number in [('C1',121),('Z0',120)]:
  for rep in range(1,number+1):
   guard(True);ds=f'{case}/r{rep:04d}';dr=R/ds
   final=read(dr/'FINAL_STATUS.json');need(final['status']=='S','FIXED_SET_NOT_COMPLETE:'+ds)
   summary=read(dr/'SUMMARY.json');refs={}
   vh='recorded_scientific_summary'
   inputs={n:read(dr/n,getref(ds,n,refs)) for n in ['GENERATOR.json','TRUTH.json','TRUTH_CHECK.json','INPUT.json','SEEDS.json']}
   g=inputs['GENERATOR.json'];t=inputs['TRUTH.json'];tc=inputs['TRUTH_CHECK.json'];inp=inputs['INPUT.json']['post_raw']
   need(inputs['INPUT.json']['generator_truth_isolated'] is True,'TRUTH_ISOLATION')
   need(g['seeds']==t['seeds']==inputs['SEEDS.json']==seeds(case,rep),'GENERATOR_SEEDS')
   need(g['baseline_Z']==t['baseline_Z'] and np.allclose(g['baseline_Z'],g['omega']['Z0'],atol=1e-9,rtol=1e-10),'TRUTH_BASELINE')
   need(t['sites']==inp['site']==SITES and tc['status']=='PASS' and tc['scale_safe'],'TRUTH_CERTIFICATE')
   need((g['source']['chain'],g['source']['index']) not in {(b['source_chain'],b['source_saved_index']) for b in base},'GENERATOR_IN_FIT_SET')
   need(g['probability']==1/32752,'GENERATOR_SELECTION_PROBABILITY')
   need(g['weights']==[str(v) for v in W] and g['C1_beta']==[.5,0.,0.],'GENERATOR_SCIENTIFIC_SETTINGS')
   th,sc=C.standardize(g['baseline_Z'],W)
   need([str(x) for x in th]==g['theta_exact'] and [str(x) for x in sc]==g['scale_exact'],'GENERATOR_REFERENCE')
   postpi,postz=IP.independent_projection(inp,t['post_x'],t['post_q_program'])
   need(np.allclose(postz,t['post_Z'],atol=1e-9,rtol=1e-10),'TRUTH_PROJECTION')
   true_d=[float(independent_score(t['post_Z'][j],th,sc)[0]-independent_score(t['baseline_Z'][s-1],th,sc)[0]) for j,s in enumerate(SITES)]
   need(np.allclose(true_d,t['delta'],atol=1e-9,rtol=1e-10) and np.allclose(t['delta'],t['independent_delta'],atol=1e-9,rtol=1e-10),'TRUTH_DELTA')
   if case=='Z0':
    need(t['delta']==[0.]*5,'ZERO_TRUTH')
    need(np.array_equal(np.asarray(t['post_x']),np.asarray(g['baseline_x'])[np.asarray(SITES)-1]) and np.array_equal(np.asarray(t['post_q_program']),np.asarray(g['baseline_q_program'])[np.asarray(SITES)-1]),'ZERO_LATENT_MATCH')
   need(summary['weights']==[1/16]*16 and summary['mixture_draws']==262144 and len(summary['states'])==len(summary['diagnostics'])==16,'MIXTURE_CONFIGURATION')
   for o in range(1,17):
    st=summary['states'][o-1];dg=summary['diagnostics'][o-1]
    need(st['outer']==o and dg['outer']==o and st['sites']==SITES,'STATE_ALIGNMENT')
    need(dg['pass_gate'] and dg['rhat_max']<=1.01 and dg['bulk_ess_min']>=400 and dg['tail_ess_min']>=400 and dg['divergences']==dg['depth_hits']==0,'SAVED_DIAGNOSTIC_CONFLICT')
    jd=read(dr/f'omega_{o}.json',getref(ds,f'omega_{o}.json',refs));check_job(jd,inp,o,case,rep,base)
    for comp in st['components']:
     c=int(comp['coordinate'][1:])-1
     need(comp['theta']==float(fixed_refs[o-1][0][c]) and comp['baseline_IQR']==float(fixed_refs[o-1][1][c]),'SUMMARY_REFERENCE')
   # This records inherited raw/bank checks, not a claim of reading deleted arrays.
   inherited.append(dict(dataset=ds,bank_source=g['source'],raw_arrays_reverified=False,parameter_diagnostics='read saved gate summaries; full target metrics read only for replay cases',version_group=vh))
   data[ds]=dict(summary={'patients':summary['patients']},truth={'delta':t['delta']})
   for j,(s,label) in enumerate(zip(SITES,LABELS)):
    q=summary['patients'][j];truth=float(t['delta'][j]);need(q['site']==s and q['artificial_mapping_label']==label,'PATIENT_MAPPING')
    covered=q['q025']<=truth<=q['q975'];side='covered' if covered else 'truth_below_interval' if truth<q['q025'] else 'truth_above_interval'
    row=dict(dataset=ds,scenario=case,replicate=rep,patient=label,site=s,truth=truth,median=q['median'],q025=q['q025'],q975=q['q975'],width=q['q975']-q['q025'],error=q['median']-truth,covered=int(covered),side=side,positive_fraction=q['fraction_gt_zero'],saved_event_mcse=q['positive_event_conditional_mcse'])
    p=1/(1+math.exp(-t['post_x'][j][0]));var=inp['TS'][j]*p*(1-p)
    row['binomial_standardized_deviation']=None if var==0 else (inp['NL'][j]-inp['TS'][j]*p)/math.sqrt(var)
    pi=postpi[j];expect=inp['TR'][j]*pi;v=inp['TR'][j]*pi*(1-pi);res=np.divide(np.asarray(inp['nR'][j])-expect,np.sqrt(v),out=np.full(len(v),np.nan),where=v>0)
    finite=res[np.isfinite(res)];row['multinomial_rms_marginal_residual']=None if not len(finite) else float(np.sqrt(np.mean(finite**2)));row['multinomial_max_abs_marginal_residual']=None if not len(finite) else float(np.abs(finite).max());row['zero_count_variance_items']=int((v==0).sum())
    for c in range(3):
     z=float(t['baseline_Z'][s-1][c]);vals=np.array([b['omega']['Z0'][s-1][c] for b in base]);scs=np.array([float(x[1][c]) for x in fixed_refs])
     row[f'Z{c+1}_true_pre']=z;row[f'Z{c+1}_baseline_gap_to_fixed_median']=z-L.empirical(vals)['median'];row[f'Z{c+1}_outside_fixed_range']=int(z<vals.min() or z>vals.max());row[f's{c+1}_generator_to_fixed_median_ratio']=float(sc[c])/L.empirical(scs)['median']
     row[f'baseline_limiting_Z{c+1}']=q[f'baseline_limiting_Z{c+1}'];row[f'post_limiting_Z{c+1}']=q[f'post_limiting_Z{c+1}'];row[f'limiting_fraction_change_Z{c+1}']=q[f'post_limiting_Z{c+1}']-q[f'baseline_limiting_Z{c+1}']
    records.append(row)
   if rep%10==0:event('SUMMARY_PROGRESS',scenario=case,completed=rep)
 want={'C1':[112,111,110,110,117],'Z0':[104,111,116,114,115]};aggregates=[]
 for case in ['C1','Z0']:
  for j,label in enumerate(LABELS):
   rows=[r for r in records if r['scenario']==case and r['patient']==label];n=len(rows);cover=sum(r['covered'] for r in rows)
   need(cover==want[case][j],'INTERIM_COVERAGE_REPLAY_CONFLICT')
   e=np.array([r['error'] for r in rows]);w=np.array([r['width'] for r in rows])
   aggregates.append(dict(scenario=case,patient=label,n=n,covered=cover,coverage=cover/n,truth_below_interval=sum(r['side']=='truth_below_interval' for r in rows),truth_above_interval=sum(r['side']=='truth_above_interval' for r in rows),bias=float(e.mean()),error_sd=float(e.std(ddof=0)),rmse=float(np.sqrt(np.mean(e*e))),mean_width=float(w.mean()),positive_fraction_mean=float(np.mean([r['positive_fraction'] for r in rows]))))
 selected_groups=[]
 for side in ['truth_below_interval','truth_above_interval','covered']:
  selected_groups.append([r['dataset'] for r in records if r['scenario']=='Z0' and r['patient']=='P04' and r['side']==side][:2])
 cm=[ds for ds,d in data.items() if ds.startswith('C1/') and any(not (d['summary']['patients'][j]['q025']<=d['truth']['delta'][j]<=d['summary']['patients'][j]['q975']) for j in [2,3])][:1]
 cc=[ds for ds,d in data.items() if ds.startswith('C1/') and all(q['q025']<=t<=q['q975'] for q,t in zip(d['summary']['patients'],d['truth']['delta']))][:1]
 selected=[g[0] for g in selected_groups if g]+cm+cc+[g[1] for g in selected_groups if len(g)>1]
 need(len(selected)==len(set(selected))<=8,'CASE_SELECTION')
 fields=list(records[0]);out=io.StringIO();cw=csv.DictWriter(out,fieldnames=fields);cw.writeheader();cw.writerows(records);write('cases.csv',out.getvalue().encode())
 # No exploratory p values. Predetermined feature summaries and simple descriptive associations only.
 associations=[]
 for case in ['C1','Z0']:
  for label in LABELS:
   rows=[r for r in records if r['scenario']==case and r['patient']==label]
   for feat in ['Z1_baseline_gap_to_fixed_median','Z2_baseline_gap_to_fixed_median','Z3_baseline_gap_to_fixed_median','s3_generator_to_fixed_median_ratio','binomial_standardized_deviation','multinomial_rms_marginal_residual','limiting_fraction_change_Z1','limiting_fraction_change_Z2','limiting_fraction_change_Z3']:
    rr=[r for r in rows if r[feat] is not None];x=np.array([r[feat] for r in rr]);y=np.array([r['error'] for r in rr])
    corr=None if len(x)<2 or x.std()==0 or y.std()==0 else float(np.corrcoef(x,y)[0,1])
    groups={s:dict(n=sum(r['side']==s for r in rr),mean=None if not any(r['side']==s for r in rr) else float(np.mean([r[feat] for r in rr if r['side']==s]))) for s in ['covered','truth_below_interval','truth_above_interval']}
    associations.append(dict(scenario=case,patient=label,feature=feat,n=len(rr),correlation_with_error=corr,groups=groups,scope='exploratory association; no significance test or causal attribution'))
 results=dict(status='SUMMARIES_COMPLETE',fixed_set={'C1':'r0001-r0121','Z0':'r0001-r0120'},aggregates=aggregates,associations=associations,selected=selected,replay=[],partial=[],failures=[],limitations=['conditional fixed16 empirical process only','all8 outcome-selected cases are diagnostic examples, not independent performance sample','Rhat/ESS/event MCSE not recomputed','deleted full parameter arrays cannot be recreated from compact Z'])
 write('RESULTS.json',results);event('SUMMARY_GATE_PASS',datasets=241,patient_rows=1205,selected=selected,Z0_P04_covered=104)
 return data,base,records,results
def replay(ds,d,base,checkrows):
 global LAST_PARTIAL
 started=time.time();cpu0=time.process_time();states=[];groups=[];AA=[];BB=[];CC=[];posts=[];maxerr=0.;truth=np.asarray(d['truth']['delta']);z0star=np.asarray(d['truth']['baseline_Z'])[np.asarray(SITES)-1];z1star=np.asarray(d['truth']['post_Z']);partial={}
 LAST_PARTIAL=dict(dataset=ds,status='PARTIAL_NO_MIXTURE',states=states)
 for o in range(1,17):
  guard(True);st_wall=time.time();st_cpu=time.process_time()
  jd=read(R/ds/f'omega_{o}.json',getref(ds,f'omega_{o}.json',d['refs']))
  dg=read(R/ds/f'DIAGNOSTICS_{o}.json',getref(ds,f'DIAGNOSTICS_{o}.json',d['refs']))
  met=dg['diagnostics'];need(dg['targets']==met['target_count']==len(met['metrics'])==1571 and met['gate_pass'] and not met['strict_failed_targets'] and met['divergences']==met['depth_hits']==0,'FULL_SAVED_GATE')
  for name,v in met['metrics'].items():need(v['rhat'] is not None and v['rhat']<=1.01 and v['bulk_ess'] is not None and v['bulk_ess']>=400 and v['tail_ess'] is not None and v['tail_ess']>=400,'SAVED_METRIC_FAIL:'+name)
  arrays=[compact(R/ds/f'Z_o{o}_c{c}.bin',getref(ds,f'Z_o{o}_c{c}.bin',d['refs']),o,c,dg['compact_certificates'][c-1]) for c in range(1,5)]
  a=np.stack(arrays);nat=a[:,:,:15].reshape(4,4096,5,3);rec=a[:,:,15:].reshape(4,4096,5,3);del arrays
  rr=Q.score_arrays(rec,jd['omega'],SITES,guard)
  for j in range(5):
   for k,name in enumerate(['M','C','Delta']):compare(L.empirical(rr[:,:,j,k].ravel()),dg['key_summaries'][f'{name}.{j+1}'],'RECOVERED_SCORE_REPLAY')
  del rr;guard(True)
  g,components=L.contrasts(o,jd['omega'],nat,SITES,COHORT,guard)
  old=d['summary']['states'][o-1]
  need(components==old['components'],'NATIVE_COMPONENT_REPLAY')
  for j in range(5):
   original={k:v for k,v in old['patients'][j].items() if k not in ['site','positive_event']};compare(L.empirical(g['delta'][:,j]),original,'NATIVE_STATE_REPLAY')
  th,sc=C.standardize(jd['omega']['Z0'],W);m0=C.margins(jd['omega']['Z0'],th,sc);m_pre=C.margins(z0star,th,sc);m_post=C.margins(z1star,th,sc)
  b=np.array([float(m_post[j]-m_pre[j])-truth[j] for j in range(5)]);c=np.array([float(m_pre[j]-m0[s-1]) for j,s in enumerate(SITES)])
  aa=g['postM']-np.array([float(x) for x in m_post])[None,:]
  total=aa+b+c;target=g['delta']-truth
  err=float(np.max(np.abs(total-target)));maxerr=max(maxerr,err);need(np.allclose(total,target,atol=1e-9,rtol=1e-10),'DECOMPOSITION_IDENTITY')
  if ds.startswith('Z0/'):need(np.array_equal(b,np.zeros(5)),'ZERO_REFERENCE_COMPONENT')
  ith,isc=IP.independent_reference(np.asarray(jd['omega']['Z0']))
  need(th==ith and sc==isc,'INDEPENDENT_REFERENCE')
  for ch in range(4):
   for k in [0,4095]:
    for j,s in enumerate(SITES):
     q,lim=independent_score(nat[ch,k,j],ith,isc);qb,_=independent_score(jd['omega']['Z0'][s-1],ith,isc);sv=float(q-qb);main=float(g['delta'][ch*4096+k,j])
     need(math.isclose(sv,main,rel_tol=1e-10,abs_tol=1e-9),'INDEPENDENT_SCALAR_SCORE')
     checkrows.append(dict(dataset=ds,outer=o,chain=ch+1,index=k,patient=LABELS[j],site=s,independent_delta=sv,replayed_delta=main,absolute_difference=abs(sv-main),limiting_coordinates=';'.join(str(x+1) for x in lim)))
  per=[]
  for j,s in enumerate(SITES):
   vz=nat[:,:,j,:].reshape(-1,3)
   per.append(dict(patient=LABELS[j],delta=L.empirical(g['delta'][:,j]),post_coordinate_error=[float(L.empirical(vz[:,k])['median']-z1star[j,k]) for k in range(3)],post_Z=[{k:v for k,v in L.empirical(vz[:,cc]).items() if k in ['q025','median','q975']} for cc in range(3)],A={k:v for k,v in nums(aa[:,j]).items() if k in ['mean','sd','q025','median','q975']},B=float(b[j]),C=float(c[j]),post_limiting=[x['post_limiting_fraction'] for x in components if x['site_id']==s],baseline_limiting=[x['baseline_limiting'] for x in components if x['site_id']==s]))
  st=dict(outer=o,patients=per,same_path_replays_pass=True,saved_full_diagnostic_targets=1571,diagnostics_recomputed=False,scalar_checks=40,identity_max_abs=err,cpu_seconds=time.process_time()-st_cpu,wall_seconds=time.time()-st_wall)
  states.append(st);groups.append(g['delta']);AA.append(aa);BB.append(b);CC.append(c);posts.append(nat.copy())
  event('REPLAY_STATE_COMPLETE',dataset=ds,outer=o,cpu_seconds=st['cpu_seconds'],wall_seconds=st['wall_seconds'],identity_max_abs=err,state_result=st)
  if o==1:event('FIRST_STATE_COST',dataset=ds,cpu_seconds=st['cpu_seconds'],wall_seconds=st['wall_seconds'])
  del a,nat,rec,g,dg;gc.collect()
 delta=np.concatenate(groups);groups.clear();avec=np.concatenate(AA);AA.clear();zz=np.concatenate([z.reshape(-1,5,3) for z in posts]);posts.clear();rows=[]
 need(delta.shape==(262144,5),'MIXTURE_SIZE')
 for j,label in enumerate(LABELS):
  q=L.empirical(delta[:,j]);old=d['summary']['patients'][j]
  compare(q,{k:old[k] for k in q},'ORIGINAL_MIXTURE_REPLAY')
  blocks=delta[:,j].reshape(16,16384);means=blocks.mean(axis=1);within=float(blocks.var(axis=1,ddof=0).mean());between=float(means.var(ddof=0));variance=float(delta[:,j].var(ddof=0))
  need(math.isclose(within+between,variance,rel_tol=1e-10,abs_tol=1e-12),'VARIANCE_IDENTITY')
  bv=np.repeat(np.array(BB)[:,j],16384);cv=np.repeat(np.array(CC)[:,j],16384);v=np.column_stack([avec[:,j],bv,cv]);cov=np.cov(v,rowvar=False,ddof=0)
  rows.append(dict(patient=label,truth=float(truth[j]),delta=q,error=nums(delta[:,j]-truth[j]),A=nums(avec[:,j]),B=nums(bv),C=nums(cv),component_covariance=cov.tolist(),variance=dict(total=variance,within=within,between=between,between_fraction=None if variance==0 else between/variance),post_Z=[nums(zz[:,j,k]) for k in range(3)],true_post_Z=z1star[j].tolist(),true_pre_Z=z0star[j].tolist(),scope='per-draw algebraic identity; medians and intervals of components are not additive causal effects'))
 return dict(dataset=ds,status='COMPLETE_16_STATE_REPLAY',states=states,patients=rows,scalar_checks=640,identity_max_abs=maxerr,cpu_seconds=time.process_time()-cpu0,wall_seconds=time.time()-started)
