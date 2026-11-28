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

def require(x,msg):I.need(bool(x),msg)

def validate_sampler(row):
    require(0<=row['accept_stat__']<=1 and row['stepsize__']>0,'SAMPLER_NUMERIC_DOMAIN')
    for k in ['treedepth__','n_leapfrog__','divergent__']:require(row[k]==int(row[k]),'SAMPLER_INTEGER_FIELD')
    require(0<=row['treedepth__']<=12 and row['n_leapfrog__']>=0 and row['divergent__'] in [0.,1.],'SAMPLER_SUPPORT')

def target_names(kind,d):
    """Shape-only fixed family. No observed-constant filtering."""
    n=d['N'];names=[]
    def add(k,shape=()):
        if not shape:names.append(k)
        elif len(shape)==1:names.extend(f'{k}.{i+1}' for i in range(shape[0]))
        else:names.extend(f'{k}.{i+1}.{j+1}' for i in range(shape[0]) for j in range(shape[1]))
    if kind=='baseline':
        for k,shape in [('a',[100]),('canonical_b',[100]),('canonical_x',[n,3]),('Z',[n,3]),('M',[n]),('C',[n]),('eta_program',[n,100]),('canonical_rp',[]),('canonical_mu_free',[2]),('canonical_sigma_free',[2])]:add(k,shape)
        for i,j in [(1,0),(1,1),(2,0),(2,1),(2,2)]:names.append(f'canonical_L_Omega.{i+1}.{j+1}')
        for k,shape in [('alpha',[100]),('canonical_z',[n]),('canonical_c',[]),('canonical_c_mean',[]),('c_sd',[]),('tau',[]),('xi',[n,100]),('r',[n,100]),('eta_full',[n,101]),('recovery_t',[]),('rho',[3]),('canonical_u',[3,d['P']]),('canonical_v',[3,d['J']])]:add(k,shape)
        for k,shape in [('mu_d',[]),('h_free',[99]),('lambda_diag',[2]),('lambda_col1',[99]),('lambda_col2',[98]),('h',[100]),('log_d',[100]),('d_scale',[100]),('Lambda',[100,2])]:add(k,shape)
        names.remove('Lambda.1.2')
        for i in range(100):
            for j in range(i,100):names.append(f'Sigma_r.{i+1}.{j+1}')
    else:
        add('beta_mean',[3])
        for k,shape in [('beta',[3]),('z_unit',[3,n]),('xi',[n,100]),('x',[n,3]),('Z',[n,3]),('r',[n,100]),('eta_full',[n,101]),('M',[n]),('C',[n]),('Delta',[n])]:add(k,shape)
    require(len(names)==len(set(names)),'TARGET_NAME_DUPLICATION')
    return sorted(names)

class VectorMap(Mapping):
    def __init__(self,values,names,lookup):self.values=values;self.names=names;self.lookup=lookup
    def __getitem__(self,key):return float(self.values[self.lookup[key]])
    def __iter__(self):return iter(self.names)
    def __len__(self):return len(self.names)

def compact_diagnostics(full):
    """Lossless field factorization, retains every target and event diagnostic."""
    answer={k:v for k,v in full.items() if k!='metrics'}
    names=list(full['metrics']);keys=['rhat','bulk_ess','tail_ess','constant']
    answer['metric_table']=dict(targets=names,columns=keys,values=[[full['metrics'][n][k] for k in keys] for n in names])
    answer['event_gt_zero']={n:m['event_gt_zero'] for n,m in full['metrics'].items() if 'event_gt_zero' in m}
    answer['worst_20']=sorted([(m['rhat'],n) for n,m in full['metrics'].items() if m['rhat'] is not None],reverse=True)[:20]
    return answer
