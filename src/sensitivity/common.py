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

def post_job(data,c,o,case,smoke=None):
 template=omega(o)['jobs'][c-1];j=copy.deepcopy(template);j.update(data=data,init=A2.initial_post(data,c),seed=SEEDS['production'][case][str(o)][c-1],warmup=1500,saved=1024,thin=1)
 if smoke is not None:j.update(id=f'validation_task_{c}',seed=smoke,warmup=16,saved=8)
 j['data_sha256']=hashlib.sha256(json.dumps(data,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest();assert len(S.columns(j))==1067;return j

def pure_projection(d,x,q):
 eta=np.column_stack([np.asarray(x)[:,1],q,np.zeros(len(x))]);rows=[M.projection(d,np.asarray(x)[i:i+1],eta[i:i+1]) for i in range(len(x))];return np.concatenate([r[0] for r in rows]),np.concatenate([r[1] for r in rows])

def independent_projection(d,x,q):
 pp=[];zz=[]
 for xx,qq in zip(x,q):
  eta=[float(xx[1])]+list(map(float,qq))+[0.];mx=max(eta);e=[math.exp(v-mx) for v in eta];den=math.fsum(e);pr=[v/den for v in e];rr=eta[1:];mm=max(rr)
  z=[float(xx[0]),eta[0]-mm-math.log(math.fsum(math.exp(v-mm) for v in rr)),math.fsum(math.log1p(d['kappa']*pr[k+1])*float(d['w'][k]) for k in range(100))];pp.append(pr);zz.append(z)
 return np.array(pp),np.array(zz)

def independent_reference(Z):
 # Independently derive patient-equal sampling-unit weights and cumulative CDF crossings.
 patients=[s['patient'] for s in LEDGER['baseline_sites']];w=[F(1,len(set(patients))*patients.count(p)) for p in patients];assert w==W
 def quant(v,p):
  support=sorted(set(map(float,v)))
  for x in support:
   if sum((ww for vv,ww in zip(v,w) if vv<=x),F(0))>=p:return F(x)
  raise ValueError('CDF_EMPTY')
 th=[];sc=[]
 for k in range(3):
  lo=quant(Z[:,k],F(1,4));hi=quant(Z[:,k],F(3,4));s=hi-lo
  assert s>0 and float(s)>32*max(math.ulp(float(lo)),math.ulp(float(hi))),'SCALE_UNDEFINED'
  th.append(quant(Z[:,k],F(1,2)));sc.append(s)
 return th,sc
