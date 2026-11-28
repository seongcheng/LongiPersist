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

def summary(v):
 a=np.sort(np.asarray(v,float).ravel());n=len(a);assert n and np.isfinite(a).all()
 return dict(numerical_draws=n,**{k:float(a[math.ceil(p*n)-1]) for k,p in [('q025',.025),('q25',.25),('median',.5),('q75',.75),('q975',.975)]},fraction_gt_zero=float(np.mean(a>0)))

def scalar_stats(v):
 a=np.asarray(v);return dict(mean=float(a.mean()),sd=float(a.std(ddof=1)),minimum=float(a.min()),maximum=float(a.max()),**summary(a))

def metric_old(doc,n):
 t=doc['diagnostics']['metric_table'];return dict(zip(t['columns'],t['values'][t['targets'].index(n)]))

def near(a,b,kind):
 if a is None or b is None:assert a is b,(kind,a,b);return
 if kind=='rhat':assert math.isclose(a,b,rel_tol=0,abs_tol=1e-12),(kind,a,b)
 else:assert math.isclose(a,b,rel_tol=1e-10,abs_tol=1e-8),(kind,a,b)

def alt_rank(a):
 vals=sorted(set(map(float,a.ravel())));counts={v:0 for v in vals}
 for v in a.ravel():counts[float(v)]+=1
 cumulative=0;lut={};normal=NormalDist();n=a.size
 for v in vals:
  count=counts[v];rank=cumulative+(count+1)/2;lut[v]=normal.inv_cdf((rank-.375)/(n+.25));cumulative+=count
 return np.array([lut[float(v)] for v in a.ravel()]).reshape(a.shape)

def alt_rhat(a):
 n=a.shape[1];means=[math.fsum(row)/n for row in a];vars=[math.fsum((float(x)-mu)**2 for x in row)/(n-1) for row,mu in zip(a,means)];w=math.fsum(vars)/len(a)
 if w==0:return None
 mu=math.fsum(means)/len(means);b=n*math.fsum((x-mu)**2 for x in means)/(len(a)-1)
 return math.sqrt(((n-1)*w/n+b/n)/w)

def alt_ess(a):
 m,n=a.shape;mu=a.mean(1);z=a-mu[:,None];w=np.var(a,axis=1,ddof=1).mean();vp=(n-1)*w/n+np.var(mu,ddof=1)
 if vp<=0:return None
 rho=[]
 for lag in range(n):
  ac=sum(float(np.dot(row[:n-lag],row[lag:])) for row in z)/(m*n);rho.append(1-(w-ac)/vp)
 rho[0]=1.;pairs=[]
 for k in range(0,n-1,2):
  v=rho[k]+rho[k+1]
  if v<0:break
  pairs.append(min(v,pairs[-1]) if pairs else v)
 tau=max(1/math.log10(max(10,m*n)),-1+2*sum(pairs));return min(m*n*math.log10(m*n),m*n/tau)

def alt_metric(v):
 a=np.vstack([v[:,:512],v[:,512:]]);r=alt_rank(a);f=alt_rank(abs(a-np.median(a)));rr=alt_rhat(r);ff=alt_rhat(f);q=np.quantile(a,[.05,.95],method='linear');tails=[alt_ess((a<=z).astype(float)) for z in q]
 return dict(rhat=None if rr is None or ff is None else max(rr,ff),rank_rhat=rr,folded_rhat=ff,bulk_ess=alt_ess(r),tail_ess=None if None in tails else min(tails))

def independent_ref(z,ledger):
 patients=[a['patient'] for a in ledger['baseline_sites']];w=[F(1,len(set(patients))*patients.count(a)) for a in patients];th=[];sc=[]
 for c in range(3):
  support=sorted(set(float(a[c]) for a in z));qs=[]
  for p in [F(1,4),F(1,2),F(3,4)]:
   qs.append(next(F(v) for v in support if sum((ww for row,ww in zip(z,w) if row[c]<=v),F(0))>=p))
  assert qs[2]>qs[0] and float(qs[2]-qs[0])>32*max(math.ulp(float(qs[0])),math.ulp(float(qs[2])))
  th.append(qs[1]);sc.append(qs[2]-qs[0])
 return th,sc

def independent_projection(row,d,j):
 x=[row[f'x.{j}.{c}'] for c in [1,2,3]];q=[row[f'q_program.{j}.{g}'] for g in range(1,101)];eta=[x[1]]+q+[0.];mx=max(eta);den=math.fsum(math.exp(e-mx) for e in eta);pi=[math.exp(e-mx)/den for e in eta];rmax=max(q+[0.])
 return [x[0],x[1]-rmax-math.log(math.fsum(math.exp(e-rmax) for e in q+[0.])),math.fsum(float(d['w'][g])*math.log1p(d['kappa']*pi[g+1]) for g in range(100))]
