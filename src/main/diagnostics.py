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
from a1_consumer import standardize, margins, weights
from a1_model import geometry, baseline_view, post_view
import a2_model as A2

def require(v,msg):
    if not v:raise ValueError(msg)

def names_for(name,shape):
    if not shape:return [name]
    if len(shape)==1:return [f'{name}.{i+1}' for i in range(shape[0])]
    return [f'{name}.{i+1}.{j+1}' for j in range(shape[1]) for i in range(shape[0])]

def schema(kind,d):
    n=d['N'];g=100
    if kind=='baseline':
        fields=[('alpha',[g]),('b',[g]),('mu_free',[2]),('sigma_free',[2]),('L_Omega',[3,3]),('rp',[]),('xLR',[n,2]),('z_free',[n-1]),('tau',[]),('xi',[n,g]),('z',[n]),('Z',[n,3]),('c_mean',[]),('c_sd',[]),('c',[]),('t',[]),('a',[g]),('x',[n,3]),('L_Sigma',[3,3]),('mu0',[3]),('u',[3,d['P']]),('v',[3,d['J']]),('rho',[3])]
    else:
        require(kind=='conditional','KIND');fields=[('beta',[3]),('z_unit',[3,n]),('xi',[n,g]),('x',[n,3]),('Z',[n,3])]
    return sum([names_for(k,v) for k,v in fields],[])

def put(out,name,a,sign=1.):
    a=np.asarray(a,float)
    if a.ndim==0:out[name]=float(a)*sign
    elif a.ndim==1:
        for i,x in enumerate(a):out[f'{name}.{i+1}']=float(x)*sign
    elif a.ndim==2:
        for i in range(a.shape[0]):
            for j in range(a.shape[1]):out[f'{name}.{i+1}.{j+1}']=float(a[i,j])*sign
    else:raise ValueError('TARGET_DIMENSION')

def baseline_targets(s,omega,d,ledger,cB):
    view=baseline_view(d,s,omega['c']);g=geometry(d,s)
    sign=1. if s['b'][8]>=0 else -1.;out={};Z=view['Z'];theta,scale=standardize(Z,weights(ledger));M=margins(Z,theta,scale)
    put(out,'a',view['a']);put(out,'canonical_b',s['b'],sign)
    x=view['x'].copy();x[:,2]*=sign;put(out,'canonical_x',x);put(out,'Z',Z)
    put(out,'M',[float(x) for x in M]);put(out,'C',[float(x-cB) for x in M])
    put(out,'eta_program',view['eta'][:,1:101])
    for key in ['rp','mu_free','sigma_free']:put(out,'canonical_'+key,s[key])
    for i,j in [(1,0),(1,1),(2,0),(2,1),(2,2)]:
        out[f'canonical_L_Omega.{i+1}.{j+1}']=s['L_Omega'][i][j]*(sign if i==2 and j<2 else 1.)
    # Every original 2262 target for N=19 is retained above.
    put(out,'alpha',s['alpha']);put(out,'canonical_z',g['z'],sign)
    put(out,'canonical_c',omega['c'],sign);put(out,'canonical_c_mean',g['c_mean'],sign);put(out,'c_sd',g['c_sd'])
    put(out,'tau',s['tau']);put(out,'xi',s['xi']);put(out,'r',view['r'])
    put(out,'eta_full',view['eta'][:,:101]) # OTHER=0 is explicitly structural.
    put(out,'recovery_t',omega['t']);put(out,'rho',omega['rho'])
    for key in ['u','v']:
        v=np.asarray(omega[key],float).copy();v[2]*=sign;put(out,'canonical_'+key,v)
    for key in ['mu_d','h_free','lambda_diag','lambda_col1','lambda_col2','h','log_d','d_scale','Lambda']:put(out,key,s[key])
    del out['Lambda.1.2'] # Prior-declared structural zero, never inferred from sampled constancy.
    cov=A2.covariance(s['d_scale'],s['Lambda'])
    for i in range(100):
        for j in range(i,100):out[f'Sigma_r.{i+1}.{j+1}']=float(cov[i,j])
    require(all(math.isfinite(v) for v in out.values()),'NONFINITE_TARGET')
    return out

def conditional_targets(s,omega,d0,d1,ledger,cB):
    view=post_view(d1,s);Z=view['Z'];out={}
    theta,scale=standardize(omega['Z0'],weights(ledger));m0=margins(omega['Z0'],theta,scale);M=margins(Z,theta,scale)
    for key in ['beta','z_unit','xi']:put(out,key,s[key])
    for key in ['x','Z','r']:put(out,key,view[key])
    put(out,'eta_full',view['eta'][:,:101])
    put(out,'M',[float(v) for v in M]);put(out,'C',[float(v-cB) for v in M])
    put(out,'Delta',[float(v-m0[d0['site'].index(d1['site'][i])]) for i,v in enumerate(M)])
    put(out,'beta_mean',A2.beta_stats(d1,view['x'])[3])
    return out

def split(v):
    a=np.asarray(v,float);require(a.ndim==2 and a.shape[0]==4 and a.shape[1]>=4 and a.shape[1]%2==0,'DIAG_LAYOUT')
    require(np.isfinite(a).all(),'DIAG_FINITE')
    return np.concatenate([a[:,:a.shape[1]//2],a[:,a.shape[1]//2:]],axis=0)

def ranks(a):
    flat=a.ravel();order=np.argsort(flat,kind='stable');rank=np.empty(len(flat));i=0
    while i<len(order):
        j=i+1
        while j<len(order) and flat[order[j]]==flat[order[i]]:j+=1
        rank[order[i:j]]=(i+1+j)/2;i=j
    normal=NormalDist()
    return np.array([normal.inv_cdf((float(r)-.375)/(len(flat)+.25)) for r in rank]).reshape(a.shape)

def raw_rhat(a):
    n=a.shape[1];W=np.var(a,axis=1,ddof=1).mean();B=n*np.var(a.mean(1),ddof=1)
    return None if W==0 else float(np.sqrt(((n-1)*W/n+B/n)/W))

def ess_rows(a):
    m,n=a.shape;W=np.var(a,axis=1,ddof=1).mean();vp=(n-1)/n*W+np.var(a.mean(1),ddof=1)
    if vp<=0:return None
    z=a-a.mean(1)[:,None];fft=np.fft.rfft(z,n=2*n,axis=1);ac=np.fft.irfft(fft*np.conjugate(fft),n=2*n,axis=1)[:,:n]/n
    rho=1-(W-ac.mean(0))/vp;rho[0]=1;pairs=[]
    for i in range(0,n-1,2):
        p=float(rho[i]+rho[i+1])
        if p<0:break
        pairs.append(p if not pairs else min(p,pairs[-1]))
    tau=max(1/math.log10(max(10,m*n)),-1+2*sum(pairs))
    return float(min(m*n*math.log10(m*n),m*n/tau))

def metric(v):
    a=split(v);r=ranks(a);fold=ranks(np.abs(a-np.median(a)));rr=raw_rhat(r);ff=raw_rhat(fold)
    q=np.quantile(a,[.05,.95]);tails=[ess_rows((a<=q[0]).astype(float)),ess_rows((a<=q[1]).astype(float))]
    return dict(rhat=None if rr is None or ff is None else max(rr,ff),bulk_ess=ess_rows(r),tail_ess=None if any(t is None for t in tails) else min(tails),constant=bool(np.all(a==a.flat[0])))

def diagnose(chains,expected_names,guard=lambda:None,expected_draws=512):
    require(expected_draws in (512,1024,4096,8192) and len(chains)==4 and all(len(ch)==expected_draws for ch in chains),'FIXED_DIAGNOSTIC_CHAIN_LAYOUT')
    require(all(set(r['targets'])==set(expected_names) for ch in chains for r in ch),'FROZEN_TARGET_FAMILY')
    results={};undefined=[];worst=[];bulk=[];tail=[]
    for i,name in enumerate(expected_names):
        if i%16==0:guard()
        values=np.asarray([[r['targets'][name] for r in ch] for ch in chains],float)
        m=metric(values)
        if name.startswith(('Z.','M.','C.','Delta.')):
            indicator=(values>0).astype(float);event_ess=ess_rows(split(indicator));prob=float(indicator.mean())
            m['event_gt_zero']=dict(probability=prob,indicator_ess=event_ess,mcse_approximation=math.sqrt(prob*(1-prob)/event_ess) if event_ess is not None and event_ess>0 else None,scope='Stationary-chain autocorrelation approximation only; no bias, coverage or complete-cut guarantee.')
        results[name]=m
        if m['rhat'] is None:undefined.append(name)
        else:worst.append((m['rhat'],name))
        if m['bulk_ess'] is not None:bulk.append(m['bulk_ess'])
        if m['tail_ess'] is not None:tail.append(m['tail_ess'])
    div=sum(int(r['divergent__']) for ch in chains for r in ch);depth=sum(int(r['treedepth__']>=12) for ch in chains for r in ch)
    energies=np.array([[r['energy__'] for r in ch] for ch in chains])
    bfmi=[float(np.mean(np.diff(e)**2)/np.var(e)) if np.var(e)>0 else None for e in energies]
    worst.sort(reverse=True);passed=bool(worst) and not undefined and div==depth==0 and worst[0][0]<=1.01
    return dict(status='DIAGNOSTICS_PASS' if passed else 'NUMERICAL_UNRESOLVED',gate_pass=passed,target_count=len(expected_names),rhat_max=worst[0][0] if worst else None,undefined=undefined,divergences=div,depth_hits=depth,bulk_ess_min=min(bulk) if bulk else None,tail_ess_min=min(tail) if tail else None,metrics=results,energy_bfmi=bfmi,mcse=dict(quantiles='UNKNOWN: CDF-band inversion not established',M_or_Delta_mean='NOT_REPORTED: moment existence not established',complete_cut='UNKNOWN'),science='UNESTABLISHED')

def distribution(v):
    a=np.asarray(v,float).ravel();require(len(a)>0 and np.isfinite(a).all(),'SUMMARY_DOMAIN');s=np.sort(a)
    return dict(numerical_draw_count=len(a),independent_sample_size=None,quantiles={str(p):float(s[math.ceil(p*len(s))-1]) for p in [.025,.25,.5,.75,.975]},empirical_probability_gt_zero=float(np.mean(a>0)),mc_error='UNKNOWN',interpretation='Finite model-conditional numerical approximation; not calibrated coverage or a confidence interval')
