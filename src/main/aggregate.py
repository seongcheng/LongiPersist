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

def empirical(v):
 v=np.sort(np.asarray(v,float));I.need(v.ndim==1 and len(v)>0 and np.isfinite(v).all(),"EMPIRICAL_SUPPORT")
 return dict(numerical_draws=len(v),q025=float(v[math.ceil(.025*len(v))-1]),q25=float(v[math.ceil(.25*len(v))-1]),median=float(v[math.ceil(.5*len(v))-1]),
  q75=float(v[math.ceil(.75*len(v))-1]),q975=float(v[math.ceil(.975*len(v))-1]),fraction_gt_zero=float(np.mean(v>0)))

def contrasts(outer,omega,Z,siteids,ledger,guard=lambda:None):
 Z=np.asarray(Z,float);n=Z.shape[1];I.need(n in (1024,4096) and Z.shape==(4,n,5,3) and np.isfinite(Z).all(),"CONTRAST_LAYOUT");pooled=4*n
 w=C.weights(ledger);theta,scale=C.standardize(omega["Z0"],w);m0=C.margins(omega["Z0"],theta,scale)
 allsites=[r["site"] for r in ledger["baseline_sites"]]
 fitted=[s["site"] for s in ledger["baseline_sites"] if s["status"]=="JOINT_OBSERVATION_AVAILABLE"]
 I.need(siteids==fitted and len(set(siteids))==5,"PAIR_SITE_ORDER")
 delta=np.empty((pooled,5));postM=np.empty_like(delta);components=[]
 flat=Z.reshape(pooled,5,3)
 for j,site in enumerate(siteids):
  base=[(F(float(omega["Z0"][site-1][c]))-theta[c])/scale[c] for c in range(3)]
  change=np.empty((pooled,3));active=np.zeros(3,dtype=np.int64)
  for k,z in enumerate(flat[:,j,:]):
   if k%64==0:guard()
   post=[(F(float(z[c]))-theta[c])/scale[c] for c in range(3)];m1=min(post)
   delta[k,j]=float(m1-m0[allsites.index(site)]);postM[k,j]=float(m1)
   for c in range(3):change[k,c]=float(post[c]-base[c]);active[c]+=int(post[c]==m1)
  for c in range(3):
   components.append(dict(outer=outer,patient=ledger["baseline_sites"][site-1]["patient_id"],site_id=site,coordinate=f"Z{c+1}",
    theta=float(theta[c]),baseline_IQR=float(scale[c]),baseline_standardized=float(base[c]),baseline_limiting=int(base[c]==min(base)),post_limiting_fraction=float(active[c]/pooled),
    **empirical(change[:,c]),interpretation="Coordinate change, not additive causal contribution"))
 return dict(outer=outer,delta=delta,postM=postM,sites=siteids),components

def gate(full):
 # Reuse the exact existing ESS gate; do not rely solely on summary minima.
 TP.apply(full)
 I.need(len(full["metrics"])==1571,"CONDITIONAL_TARGET_COUNT")
 numeric=True
 for n,m in full["metrics"].items():
  for key,lim,upper in [("rhat",1.01,True),("bulk_ess",400,False),("tail_ess",400,False)]:
   v=m.get(key)
   if not isinstance(v,(float,int)) or not math.isfinite(v) or (v>lim if upper else v<lim):numeric=False
 full["gate_pass"]=bool(full["gate_pass"] and numeric and full["divergences"]==0 and full["depth_hits"]==0)
 full["strict_per_metric_finite_gate"]=numeric
 return full

def validate_groups(groups,expected):
 I.need(len(groups)==len(expected) and [g["outer"] for g in groups]==list(expected),"EXACT_OUTER_MEMBERSHIP")
 I.need(len(set(expected))==len(expected),"DUPLICATE_OUTERS")
 sites=groups[0]["sites"];pooled=len(groups[0]["delta"]);I.need(pooled in (4096,16384),"ALLOWED_GROUP_COUNT")
 I.need(len(sites)==5 and len(set(sites))==5,"SITE_COUNT")
 for g in groups:
  I.need(g["sites"]==sites and np.asarray(g["delta"]).shape==(pooled,5) and np.isfinite(g["delta"]).all(),"FULL_EQUAL_GROUP_LAYOUT")
 return sites

def mixture(groups,ids):
 by={g["outer"]:g for g in groups}
 I.need(len(ids)>0 and len(set(ids))==len(ids) and set(ids)<=set(by),"MIXTURE_MEMBERSHIP")
 n={len(by[i]["delta"]) for i in ids};I.need(len(n)==1 and next(iter(n)) in (4096,16384),"EQUAL_OUTER_CONDITIONAL_COUNTS")
 return np.concatenate([by[i]["delta"] for i in ids])
