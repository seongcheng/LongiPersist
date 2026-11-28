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

class VectorMap(Mapping):
 def __init__(self,v,ns,lookup):self.v=v;self.ns=ns;self.lookup=lookup
 def __getitem__(self,k):return float(self.v[self.lookup[k]])
 def __iter__(self):return iter(self.ns)
 def __len__(self):return len(self.ns)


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

def read_new_chunk(p,job,part):
 b=p.read_bytes();n=struct.unpack('<I',b[8:12])[0];h=json.loads(b[12:12+n]);raw=b[12+n:];assert b[:8]==b'A1F64V1\n' and h['chain']==job['chain'] and h['part']==part and h['start']==part*512 and h['rows']==512 and h['columns']==S.columns(job) and h['data_sha256']==job['data_sha256'];assert hashlib.sha256(raw).hexdigest()==h['payload_sha256'];return h,np.frombuffer(raw,dtype='<f8').reshape(512,1067)
