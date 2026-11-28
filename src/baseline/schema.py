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
import a1_diagnostics as D

SAMPLER=['lp__','accept_stat__','stepsize__','treedepth__','n_leapfrog__','divergent__','energy__']

def fields(kind,d,unconstrained=False,new=True):
 n=d['N']
 if kind=='baseline':
  f=[('alpha',[100]),('b',[100]),('mu_free',[2]),('sigma_free',[2]),('L_Omega',[3] if unconstrained else [3,3]),('rp',[]),('xLR',[n,2]),('z_free',[n-1]),('mu_d',[]),('h_free',[99]),('lambda_diag',[2]),('lambda_col1',[99]),('lambda_col2',[98]),('q_program',[n,100])]
  if not unconstrained:
   f += [('z',[n]),('h',[100]),('log_d',[100]),('d_scale',[100]),('Lambda',[100,2]),('tau',[]),('xi',[n,100]),('Z',[n,3]),('c_mean',[]),('c_sd',[]),('c',[]),('t',[]),('a',[100]),('x',[n,3]),('L_Sigma',[3,3]),('mu0',[3]),('u',[3,d['P']]),('v',[3,d['J']]),('rho',[3])]
 else:
  assert kind=='conditional'
  f=[('x',[n,3]),('q_program',[n,100])]
  if not unconstrained:f += [('xi',[n,100]),('beta',[3]),('z_unit',[3,n]),('Z',[n,3]),('beta_mean',[3]),('beta_chol',[3,3])]
 return sum((D.names_for(k,v) for k,v in f),[])

def digest(names):return hashlib.sha256(''.join(n+'\n' for n in names).encode()).hexdigest()

def columns(job):return SAMPLER+fields(job['kind'],job['data'])

def require(ok,msg):
 if not ok:raise RuntimeError(msg)

class StreamDecoder:
 def __init__(self,job,columns,onrow):
  self.job=job;self.columns=columns;self.onrow=onrow;self.buf=bytearray();self.header=None;self.end=False;self.total=0
 def feed(self,data):
  require(len(self.buf)+len(data)<=262144,'STREAM_BUFFER_LIMIT');self.buf.extend(data);b=self.buf
  if self.header is None:
   if len(b)<14:return
   require(b[:10]==b'A1STREAM1\n','STREAM_MAGIC');n=struct.unpack('<I',b[10:14])[0];require(0<n<=131072,'STREAM_HEADER_LIMIT')
   if len(b)<14+n:return
   self.header=json.loads(b[14:14+n]);del b[:14+n]
   require(self.header.get('format')=='A1_STREAM_LE_V1' and self.header.get('columns')==self.columns and len(set(self.columns))==len(self.columns),'STREAM_SCHEMA')
   for k in ['id','kind','data_sha256','seed','chain','warmup','saved']:require(self.header.get(k)==self.job[k],'STREAM_IDENTITY:'+k)
   if self.job.get('transition'):
    for k in ['transaction_id','transition','hybrid_seed','thin','post_warmup_transitions','first_saved_transition','save_phase']:require(self.header.get(k)==self.job[k],'STREAM_HYBRID_IDENTITY:'+k)
  while len(b)>=5:
   require(not self.end,'STREAM_AFTER_END');tag=b[0];n=struct.unpack('<I',b[1:5])[0]
   if tag==ord('E'):
    require(n==self.total==self.job['saved'],'STREAM_END_COUNT');del b[:5];self.end=True;require(not b,'STREAM_TRAILING');return
   require(tag==ord('R') and n==len(self.columns),'STREAM_ROW_FRAME');size=5+8*n
   if len(b)<size:return
   row=list(struct.unpack('<'+str(n)+'d',b[5:size]));del b[:size]
   require(self.total<self.job['saved'] and all(math.isfinite(x) for x in row),'STREAM_ROW_COUNT_FINITE')
   self.total+=1;self.onrow(row)
 def finish(self):require(self.header is not None and self.end and not self.buf and self.total==self.job['saved'],'CHAIN_INCOMPLETE')

def shard_bounds(blob,cap):
 require(12<=len(blob)<=cap,'SHARD_SIZE')
 hs=struct.unpack('<I',blob[8:12])[0];require(0<hs<=131072,'SHARD_HEADER_CAP')
