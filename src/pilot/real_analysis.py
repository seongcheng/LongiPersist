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
import pathlib

def chunk(p):
 blob=p.read_bytes();assert blob[:8]==C.MAGIC
 n=struct.unpack('<I',blob[8:12])[0];h=json.loads(blob[12:12+n]);payload=blob[12+n:]
 assert len(blob)<=8388608 and h['dtype']=='<f8' and h['format']=='A1_F64LE_V1'
 assert hashlib.sha256(payload).hexdigest()==h['payload_sha256'] and len(set(h['columns']))==len(h['columns'])
 a=np.frombuffer(payload,dtype='<f8').reshape(h['rows'],len(h['columns']));assert np.isfinite(a).all()
 guard();return h,a

def zpost(o):
 od=read(OLD/f'omega_{o}.json');Z=np.empty((4,4096,5,3))
 for c,j in enumerate(od['jobs']):
  assert j['saved']==4096 and j['chain']==c+1
  cols=S.columns(j);ix=[cols.index(f'Z.{p+1}.{k+1}') for p in range(5) for k in range(3)]
  for k in range(8):
   h,a=chunk(OLD/f'{j["id"]}_p{k}.bin')
   assert h['columns']==cols and h['chain']==c+1 and h['part']==k and h['start']==512*k and h['rows']==512 and h['data_sha256']==j['data_sha256']
   Z[c,k*512:(k+1)*512]=a[:,ix].reshape(512,5,3)
 return od,Z

def summarize(groups):
 v=np.concatenate([g['delta'] for g in groups]);return [dict(patient=ledger['baseline_sites'][site-1]['patient_id'],**G.empirical(v[:,j]),width=G.empirical(v[:,j])['q975']-G.empirical(v[:,j])['q025']) for j,site in enumerate(groups[0]['sites'])]

def score_fixed(o,od,Z,theta,scale):
 omega=od['omega'];siteids=od['jobs'][0]['data']['site'];pooled=Z.shape[0]*Z.shape[1];delta=np.empty((pooled,5));postM=np.empty_like(delta);components=[]
 for j,site in enumerate(siteids):
  base=[(F(float(omega['Z0'][site-1][c]))-theta[c])/scale[c] for c in range(3)];m0=min(base);active=np.zeros(3,dtype=int);changes=np.empty((pooled,3))
  for k,z in enumerate(Z.reshape(pooled,5,3)[:,j,:]):
   if k%256==0:guard()
   post=[(F(float(z[c]))-theta[c])/scale[c] for c in range(3)];m1=min(post);delta[k,j]=float(m1-m0);postM[k,j]=float(m1)
   for c in range(3):changes[k,c]=float(post[c]-base[c]);active[c]+=int(post[c]==m1)
  for c in range(3):components.append(dict(outer=o,patient=ledger['baseline_sites'][site-1]['patient_id'],site_id=site,coordinate=f'Z{c+1}',theta=float(theta[c]),baseline_IQR=float(scale[c]),baseline_standardized=float(base[c]),baseline_limiting=int(base[c]==m0),post_limiting_fraction=float(active[c]/pooled),**G.empirical(changes[:,c]),interpretation='Coordinate change, not additive causal contribution'))
 return dict(outer=o,delta=delta,postM=postM,sites=siteids),components
