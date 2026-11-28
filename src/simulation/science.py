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

def source(path):
 p=Path(path);r=E.ref(p)
 if str(p) in BANKREFS:assert r['sha256']==BANKREFS[str(p)]['sha256'] and r['bytes']==BANKREFS[str(p)]['bytes'],'SOURCE_CONFLICT'
 return r

def baseline_at(chain,index):
 p=BASE/f'baseline_c{chain}_p{index//128}.bin';source(p);b=p.read_bytes();n=struct.unpack('<I',b[8:12])[0];h=json.loads(b[12:12+n]);raw=b[12+n:];assert h['chain']==chain and h['rows']==128 and h['start']==index//128*128 and hashlib.sha256(raw).hexdigest()==h['payload_sha256'];row=np.frombuffer(raw,dtype='<f8').reshape(128,len(h['columns']))[index%128];st,og,view=A2.baseline_record(dict(zip(h['columns'],map(float,row))),PLAN['baseline_data']);return st,og,dict(chain=chain,index=index,part=index//128,local_row=index%128,source=source(p))

def seeds(case,r):
 s=1 if case=='C1' else 2;B=600000000+1000000*s+1000*r;return dict(case=case,replicate=r,draw_state=B+1,latent=B+2,counts=B+3,chains={str(o):[B+100+10*o+c for c in range(1,5)] for o in range(1,17)})

def compact_blob(a,header):
 raw=np.asarray(a,dtype='<f8').tobytes();h=dict(header,rows=len(a),columns=[f'native_Z.{i}.{k}' for i in range(1,6) for k in range(1,4)]+[f'reconstructed_Z.{i}.{k}' for i in range(1,6) for k in range(1,4)],dtype='<f8',payload_sha256=hashlib.sha256(raw).hexdigest());hb=E.encoded(h);return b'A1F64V1\n'+struct.pack('<I',len(hb))+hb+raw

def diagnose(root,o,jobdoc,emit,guard=lambda:None):
 started=time.time();ns=TARGETS;look={n:i for i,n in enumerate(ns)};matrix=np.empty((4,4096,len(ns)));sd=np.empty((4,4096,3));native=np.empty((4,4096,15));d=jobdoc['jobs'][0]['data']
 for c,j in enumerate(jobdoc['jobs']):
  cols=S.columns(j);zix=[cols.index(f'Z.{i}.{k}') for i in range(1,6) for k in range(1,4)]
  for part in range(8):
   h,a=decode(raw_path(root,o,c+1,part),j,part);assert np.isfinite(a).all();native[c,part*512:(part+1)*512]=a[:,zix]
   for k,row in enumerate(a):
    if k%64==0:guard()
    rr=dict(zip(cols,map(float,row)));st,view=A2.post_record(rr,d);target=D.conditional_targets(st,jobdoc['omega'],PLAN['baseline_data'],d,LEDGER,CB);assert set(target)==set(ns);ix=part*512+k;matrix[c,ix]=[target[x] for x in ns];sd[c,ix]=[rr[x] for x in ['divergent__','treedepth__','energy__']]
 chains=[[dict(targets=L.VectorMap(matrix[c,i],ns,look),divergent__=sd[c,i,0],treedepth__=sd[c,i,1],energy__=sd[c,i,2]) for i in range(4096)] for c in range(4)]
 full=D.diagnose(chains,ns,guard,expected_draws=4096);bad=[n for n,m in full['metrics'].items() if any(m[k] is None or not math.isfinite(m[k]) or (m[k]>1.01 if k=='rhat' else m[k]<400) for k in ['rhat','bulk_ess','tail_ess'])];full['gate_pass']=bool(full['gate_pass'] and not bad and full['divergences']==full['depth_hits']==0);full['strict_failed_targets']=bad;full['status']='DIAGNOSTICS_PASS' if full['gate_pass'] else 'SCIENTIFIC_STOP'
 iz=[look[f'Z.{i}.{k}'] for i in range(1,6) for k in range(1,4)];cert=[]
 for c in range(4):
  rec=matrix[c][:,iz].copy();nat=native[c];assert np.allclose(nat,rec,atol=1e-8,rtol=1e-10),'FROZEN_Z_RECOVERY';a=np.column_stack([nat,rec]);assert np.array_equal(a[:,:15].view('u8'),nat.view('u8')) and np.array_equal(a[:,15:].view('u8'),rec.view('u8'))
  h=dict(outer=o,chain=c+1,native_source_sha256=hashlib.sha256(nat.astype('<f8').tobytes()).hexdigest(),reconstructed_source_sha256=hashlib.sha256(rec.astype('<f8').tobytes()).hexdigest());blob=compact_blob(a,h);emit('compact',chain=c+1,blob=blob,certificate=h);cert.append(h)
 summaries={n:L.empirical(matrix[:,:,look[n]].ravel()) for n in ns if n.startswith(('Z.','M.','C.','Delta.','beta.','beta_mean.'))}
 return dict(outer=o,chains=4,saved=4096,targets=1571,diagnostics=full,key_summaries=summaries,compact_certificates=cert,seconds=time.time()-started)

class StateGenerationBlocked(Exception):pass

def generate(case,r,emit):
 import copy
 sd=seeds(case,r);rg=np.random.Generator(np.random.PCG64(sd['draw_state']));idx=int(rg.integers(len(ELIGIBLE)));chain,index=ELIGIBLE[idx]
 emit('GENERATOR.json',dict(status='STATE_DRAWN',case=case,replicate=r,eligible_index=idx,chain=chain,index=index,probability=1/32752,seeds=sd,state_rng_end=rg.bit_generator.state))
 ss,og,loc=baseline_at(chain,index);xb=np.asarray(og['x0']);qb=np.asarray(ss['q_program'])
 pi0,z0=pure_projection(PLAN['baseline_data'],xb,qb);ip0,iz0=independent_projection(PLAN['baseline_data'],xb,qb)
 assert np.allclose(z0,og['Z0'],atol=1e-9,rtol=1e-10) and np.allclose(z0,iz0,atol=1e-9,rtol=1e-10) and np.allclose(pi0,ip0,atol=1e-9,rtol=1e-10),'GENERATOR_BASELINE_PROJECTION_CONFLICT'
 try:th,sc=C.standardize(z0,W);ith,isc=independent_reference(iz0)
 except (RuntimeError,AssertionError) as e:
  if str(e)=='SCALE_UNDEFINED':raise StateGenerationBlocked('SELECTED_OMEGA_SCALE_UNDEFINED')
  raise
 assert np.allclose(list(map(float,th)),list(map(float,ith)),atol=1e-9,rtol=1e-10) and np.allclose(list(map(float,sc)),list(map(float,isc)),atol=1e-9,rtol=1e-10),'GENERATOR_REFERENCE_CONFLICT'
 post=copy.deepcopy(PLAN['post_raw']);sites=post['site'];assert sites==[3,6,9,11,19];ix=[PLAN['baseline_data']['site'].index(s) for s in sites];assert post['patient']==[PLAN['baseline_data']['patient'][i] for i in ix]
 emit('GENERATOR.json',dict(status='BASELINE_RESTORED',case=case,replicate=r,eligible_index=idx,source=loc,omega=og,baseline_x=xb.tolist(),baseline_q_program=qb.tolist(),baseline_Z=z0.tolist(),theta=list(map(float,th)),scale=list(map(float,sc)),theta_exact=list(map(str,th)),scale_exact=list(map(str,sc)),weights=list(map(str,W)),C1_beta=[.5,0,0],probability=1/32752,seeds=sd,state_rng_end=rg.bit_generator.state))
 latent=np.random.Generator(np.random.PCG64(sd['latent']));counts=np.random.Generator(np.random.PCG64(sd['counts']))
 if case=='Z0':xp=xb[ix].copy();qp=qb[ix].copy();normals={};latent_used=False
 else:
  off=np.asarray(og['mu0'])[None,:]+np.asarray(og['u'])[:,np.asarray(post['patient'])-1].T+np.asarray(og['v'])[:,np.asarray(sites)-1].T
  nx=latent.standard_normal((5,3));ne=latent.standard_normal((5,100));nf=latent.standard_normal((5,2));xp=off+np.array([.5,0,0])+math.sqrt(og['rho'][2])*nx@np.asarray(og['L_Sigma']).T
  residual=ne*np.asarray(og['d_scale'])+nf@np.asarray(og['Lambda']).T;qp=np.asarray(og['a'])+xp[:,2,None]*np.asarray(og['b'])+residual
  normals=dict(normal_x=nx.tolist(),normal_e=ne.tolist(),normal_f=nf.tolist());latent_used=True
 pi,zp=pure_projection(post,xp,qp);ipi,izp=independent_projection(post,xp,qp)
 if not np.isfinite(zp).all():raise StateGenerationBlocked('GENERATED_TRUTH_NONFINITE')
 assert np.allclose(zp,izp,atol=1e-9,rtol=1e-10) and np.allclose(pi,ipi,atol=1e-9,rtol=1e-10),'TRUTH_PROJECTION_CONFLICT'
 mb=C.margins(z0,th,sc);mp=C.margins(zp,th,sc);delta=[float(mp[j]-mb[i]) for j,i in enumerate(ix)]
 im0=[min((F(float(z[c]))-ith[c])/isc[c] for c in range(3)) for z in iz0];imp=[min((F(float(z[c]))-ith[c])/isc[c] for c in range(3)) for z in izp];idelta=[float(imp[j]-im0[i]) for j,i in enumerate(ix)]
 assert np.allclose(delta,idelta,atol=1e-9,rtol=1e-10),'TRUTH_SCORE_CONFLICT'
 limits=lambda ZZ,tt,ss:[[c+1 for c in range(3) if (F(float(z[c]))-tt[c])/ss[c]==min((F(float(z[k]))-tt[k])/ss[k] for k in range(3))] for z in ZZ]
 assert limits(z0,th,sc)==limits(iz0,ith,isc) and limits(zp,th,sc)==limits(izp,ith,isc),'TRUTH_LIMITING_CONFLICT'
 if case=='Z0':assert delta==idelta==[0.]*5,'Z0_NOT_ZERO'
 post['NL']=[int(counts.binomial(n,1/(1+math.exp(-float(x))))) for n,x in zip(post['TS'],xp[:,0])];post['nR']=[counts.multinomial(n,p).tolist() for n,p in zip(post['TR'],pi)];M.validate_data(post)
 emit('TRUTH.json',dict(case=case,replicate=r,seeds=sd,generator_source=loc,sites=sites,post_x=xp.tolist(),post_q_program=qp.tolist(),post_Z=zp.tolist(),baseline_Z=z0.tolist(),theta=list(map(float,th)),scale=list(map(float,sc)),delta=delta,independent_delta=idelta,baseline_limiting=limits(z0,th,sc),post_limiting=limits(zp,th,sc),normals=normals,latent_stream_used=latent_used,latent_end=latent.bit_generator.state,counts_end=counts.bit_generator.state))
 emit('TRUTH_CHECK.json',dict(status='PASS',delta=delta,independent_delta=idelta,atol=1e-9,rtol=1e-10,analytic_zero_checked=case=='Z0',formula_and_limiting_checked=True,scale_safe=True))
 emit('INPUT.json',dict(post_raw=post,scope='existing16 conditional process only',generator_truth_isolated=True))
 for o in range(1,17):
  root=SIX if o==6 else PRIOR;template=E.read(root/f'omega_{o}.json');dd=A2.conditional_data(post,template['omega']);jobs=[]
  for c in range(1,5):
   j=copy.deepcopy(template['jobs'][c-1]);j.update(data=dd,init=A2.initial_post(dd,c),seed=sd['chains'][str(o)][c-1])
   j['data_sha256']=hashlib.sha256(json.dumps(dd,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
   assert j['warmup']==1500 and j['saved']==4096 and j['thin']==1 and len(S.columns(j))==1067
   jobs.append(j)
  emit(f'omega_{o}.json',dict(omega=template['omega'],source_chain=template['source_chain'],source_saved_index=template['source_saved_index'],source_omega=E.ref(root/f'omega_{o}.json'),jobs=jobs))
 return dict(case=case,replicate=r,source=loc)

def read_compact(path):
 b=Path(path).read_bytes();n=struct.unpack('<I',b[8:12])[0];h=json.loads(b[12:12+n]);raw=b[12+n:];assert b[:8]==b'A1F64V1\n' and h['rows']==4096 and hashlib.sha256(raw).hexdigest()==h['payload_sha256']
 a=np.frombuffer(raw,dtype='<f8').reshape(4096,30)
 assert np.isfinite(a).all()
 for k,p in [('native_source_sha256',a[:,:15]),('reconstructed_source_sha256',a[:,15:])]:assert hashlib.sha256(p.copy().tobytes()).hexdigest()==h[k]
 return h,a

def score_arrays(z,omega,sites,guard=lambda:None):
 th,sc=C.standardize(omega['Z0'],W);m0=C.margins(omega['Z0'],th,sc);a=np.empty((4,4096,5,3))
 for ch in range(4):
  for k in range(4096):
   if k%64==0:guard()
   mm=C.margins(z[ch,k],th,sc)
   for j,m in enumerate(mm):a[ch,k,j]=[float(m),float(m-CB),float(m-m0[PLAN['baseline_data']['site'].index(sites[j])])]
 return a

def event_summary(v):
 ev=(v>0).astype(float);sp=D.split(ev);ess=D.ess_rows(sp);rr=D.raw_rhat(D.ranks(sp));p=float(ev.mean())
 return dict(observed_positive_fraction=p,event_rhat=rr,event_ess=ess,conditional_mcse=None if ess is None else math.sqrt(p*(1-p)/ess),constant=bool(np.all(ev==ev.flat[0])),ESS_ge_400=None if ess is None else ess>=400,probability_zero_or_one_not_established=p in (0.,1.),chains=[float(x.mean()) for x in ev],halves=[[float(x[:2048].mean()),float(x[2048:].mean())] for x in ev])

def score_state(root,o,jobdoc,diagnostic,guard=lambda:None):
 comp=[read_compact(Path(root)/f'Z_o{o}_c{c}.bin')[1] for c in range(1,5)];a=np.stack(comp);nat=a[:,:,:15].reshape(4,4096,5,3);rec=a[:,:,15:].reshape(4,4096,5,3);sites=jobdoc['jobs'][0]['data']['site']
 replay=score_arrays(rec,jobdoc['omega'],sites,guard)
 for j in range(5):
  for k,name in enumerate(['M','C','Delta']):
   now=L.empirical(replay[:,:,j,k].ravel());old=diagnostic['key_summaries'][f'{name}.{j+1}'];assert old=={q:now[q] for q in old},'SAME_PATH_SCORE_REPLAY_CONFLICT'
 g,components=L.contrasts(o,jobdoc['omega'],nat,sites,LEDGER,guard)
 ev=[event_summary(g['delta'][:,j].reshape(4,4096)) for j in range(5)]
 return dict(outer=o,sites=sites,same_path_score_replay=True,patients=[dict(site=s,**L.empirical(g['delta'][:,j]),positive_event=ev[j]) for j,s in enumerate(sites)],components=components),g['delta']

def mixed(root,guard=lambda:None):
 groups=[];states=[];components=[];diagnostics=[]
 for o in range(1,17):
  guard()
  d=E.read(Path(root)/f'DIAGNOSTICS_{o}.json');assert d['diagnostics']['gate_pass'] and d['targets']==d['diagnostics']['target_count']==len(d['diagnostics']['metrics'])==1571 and set(d['diagnostics']['metrics'])==set(TARGETS)
  job=E.read(Path(root)/f'omega_{o}.json');s,g=score_state(root,o,job,d,guard);groups.append(g);states.append(s);components.extend(s['components']);diagnostics.append(dict(outer=o,rhat_max=d['diagnostics']['rhat_max'],bulk_ess_min=d['diagnostics']['bulk_ess_min'],tail_ess_min=d['diagnostics']['tail_ess_min'],divergences=d['diagnostics']['divergences'],depth_hits=d['diagnostics']['depth_hits'],pass_gate=True))
 delta=np.concatenate(groups);assert delta.shape==(262144,5);rows=[]
 for j,(site,label) in enumerate(zip([3,6,9,11,19],['P04','P05','P15','P16','P34'])):
  q=L.empirical(delta[:,j]);row=dict(site=site,artificial_mapping_label=label,**q,interval_width=q['q975']-q['q025'])
  for key,p in [('q025',.025),('median',.5),('q975',.975)]:ix=math.ceil(p*len(delta))-1;assert float(np.partition(delta[:,j],ix)[ix])==q[key]
  ev=[s['patients'][j]['positive_event'] for s in states];row['positive_event_conditional_mcse']=None if any(x['conditional_mcse'] is None for x in ev) else math.sqrt(sum(x['conditional_mcse']**2 for x in ev))/16
  row['event_mcse_scope']='conditional on fixed16 empirical mixture; no cross-state ESS'
  for coord in ['Z1','Z2','Z3']:
   cs=[x for x in components if x['site_id']==site and x['coordinate']==coord];assert len(cs)==16;row['baseline_limiting_'+coord]=sum(x['baseline_limiting'] for x in cs)/16;row['post_limiting_'+coord]=sum(x['post_limiting_fraction'] for x in cs)/16
  rows.append(row)
 return dict(status='ALL_16_STRICT_GATES_PASS',states=states,weights=[1/16]*16,patients=rows,diagnostics=diagnostics,mixture_draws=262144,quantiles='inverse empirical CDF, independently partition-checked',scope='formal conditional-flow evaluation only; no complete cut or SBC claim')

def raw_path(root,o,c,part):
 flat=Path(root)/f'post_o{o}_c{c}_p{part}.bin'
 return flat if flat.is_file() else Path(root)/f'post_o{o}_c{c}'/flat.name
