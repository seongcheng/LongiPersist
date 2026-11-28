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
import a1_model as M
import a1_consumer as C

def need(x,msg):
 if not x:raise RuntimeError(msg)

def helmert(g=100):
 H=np.zeros((g,g-1))
 for k in range(1,g):
  H[:k,k-1]=1/math.sqrt(k*(k+1));H[k,k-1]=-k/math.sqrt(k*(k+1))
 return H

H=helmert()

def residual(init):
 h=math.sqrt(100/99)*H@np.asarray(init['h_free'])
 logd=float(init['mu_d'])+.5*h;ds=np.exp(logd)
 L=np.zeros((100,2));L[0,0],L[1,1]=init['lambda_diag']
 L[1:,0]=init['lambda_col1'];L[2:,1]=init['lambda_col2']
 need(np.isfinite(ds).all() and np.all(ds>0) and L[0,0]>0 and L[1,1]>0,'A2_RESIDUAL_DOMAIN')
 return dict(h=h,log_d=logd,d_scale=ds,Lambda=L,tau=math.exp(init['mu_d']))

def covariance(ds,L):
 ds=np.asarray(ds);L=np.asarray(L);return np.diag(ds*ds)+L@L.T

def residual_log_dense(r,ds,L):
 r=np.asarray(r);cov=covariance(ds,L);ch=np.linalg.cholesky(cov)
 e=np.linalg.solve(ch,r.T)
 return -.5*(r.shape[0]*(100*math.log(2*math.pi)+2*np.log(np.diag(ch)).sum())+(e*e).sum())

def residual_log_stable(r,ds,L):
 U=np.asarray(L)/np.asarray(ds)[:,None];A=np.eye(2)+U.T@U;rr=np.asarray(r)/np.asarray(ds)
 v=np.linalg.solve(A,U.T@rr.T);e=rr.T-U@v
 return -.5*(len(rr)*(100*math.log(2*math.pi)+2*np.log(ds).sum()+np.linalg.slogdet(A)[1])+(e*e).sum()+(v*v).sum())

def beta_stats(d,x):
 L=np.asarray(d['L_Sigma']);S=d['rho'][2]*(L@L.T);Si=np.linalg.inv(S);V=np.linalg.inv(4*np.eye(3)+len(x)*Si)
 offset=np.asarray(d['mu0'])[None,:]+np.asarray(d['u'])[:,np.asarray(d['patient'])-1].T+np.asarray(d['v'])[:,np.asarray(d['site'])-1].T
 e=np.asarray(x)-offset;mean=V@(Si@e.sum(0))
 return offset,S,V,mean

def fields(row,mapping):
 return {k:C.field(row,k,sh) for k,sh in mapping.items()}

BASE_NEW=dict(mu_d=[],h_free=[99],lambda_diag=[2],lambda_col1=[99],lambda_col2=[98])

def baseline_record(row,d):
 st,omega,projection=C.baseline_record(row,d);new=fields(row,BASE_NEW);pars=residual(new)
 for k,sh in dict(h=[100],log_d=[100],d_scale=[100],Lambda=[100,2],tau=[]).items():
  need(np.allclose(C.field(row,k,sh),pars[k],atol=1e-8,rtol=1e-10),'A2_RESIDUAL_REBUILD:'+k)
 q=np.asarray(C.field(row,'q_program',[d['N'],100]))
 need(np.allclose(q,np.asarray(st['alpha'])[None,:]+np.r_[st['z_free'],-math.fsum(st['z_free'])][:,None]*np.asarray(st['b'])[None,:]+st['tau']*np.asarray(st['xi']),atol=1e-8,rtol=1e-10),'A2_Q_REBUILD')
 st.update(new);st.update(pars);st['q_program']=q
 omega.update(d_scale=pars['d_scale'].tolist(),Lambda=pars['Lambda'].tolist())
 return st,omega,projection

def post_record(row,d):
 n=d['N'];st=fields(row,dict(beta=[3],z_unit=[3,n],xi=[n,100],x=[n,3],q_program=[n,100]))
 view=M.post_view(d,st)
 need(np.allclose(st['x'],view['x'],atol=1e-8,rtol=1e-10),'A2_POST_RECOVERY_X')
 need(np.allclose(st['q_program'],view['eta'][:,1:101],atol=1e-8,rtol=1e-10),'A2_POST_RECOVERY_Q')
 need(np.allclose(C.field(row,'Z',[n,3]),view['Z'],atol=1e-8,rtol=1e-10),'A2_POST_Z')
 offset,S,V,bm=beta_stats(d,st['x'])
 need(np.allclose(C.field(row,'beta_mean',[3]),bm,atol=1e-8,rtol=1e-10),'BETA_MEAN')
 need(np.allclose(C.field(row,'beta_chol',[3,3]),np.linalg.cholesky(V),atol=1e-8,rtol=1e-10),'BETA_CHOL')
 return st,view

def conditional_data(d,omega,random_recovery=True):
 out=M.conditional_data(d,omega)
 out.update(d_scale=omega['d_scale'],Lambda=omega['Lambda'],beta_recovery_rng=int(random_recovery),beta_recovery_normals=[.1,-.2,.3])
 return out

def baseline_log(d,st):
 # Independent old dense collapsed geometry/count reference; remove both obsolete priors.
 old=C.baseline_log(d,st)-C.normal_log(st['tau'])-math.log(2)-C.normal_log(st['xi'])
 pars=residual(st);z=np.r_[st['z_free'],-math.fsum(st['z_free'])]
 r=np.asarray(st['q_program'])-np.asarray(st['alpha'])[None,:]-z[:,None]*np.asarray(st['b'])[None,:]
 lp=old+C.normal_log(st['mu_d'],0,.75)+C.normal_log(st['h_free'])
 lp+=C.normal_log(st['lambda_diag'][0],0,.5)+C.normal_log(st['lambda_diag'][1],0,.25)+2*math.log(2)
 lp+=C.normal_log(st['lambda_col1'],0,.5)+C.normal_log(st['lambda_col2'],0,.25)
 return float(lp+residual_log_dense(r,pars['d_scale'],pars['Lambda']))

def post_log(d,st):
 x=np.asarray(st['x']);q=np.asarray(st['q_program']);offset,S,V,bm=beta_stats(d,x)
 cov=np.kron(np.eye(d['N']),S)+np.kron(np.ones((d['N'],d['N'])),.25*np.eye(3))
 ch=np.linalg.cholesky(cov);e=np.linalg.solve(ch,(x-offset).ravel())
 lp=-.5*(3*d['N']*math.log(2*math.pi)+2*np.log(np.diag(ch)).sum()+e@e)
 lp+=residual_log_dense(q-np.asarray(d['a'])[None,:]-x[:,2,None]*np.asarray(d['b'])[None,:],d['d_scale'],d['Lambda'])
 eta=np.column_stack([x[:,1],q,np.zeros(d['N'])]);lp+=C.count_log(d,x,eta)
 return float(lp)

def baseline_jacobian(st):
 L=np.asarray(st['L_Omega']);r=st['rp'];partial=L[2,1]/math.sqrt(1-L[2,0]**2)
 corr=math.log1p(-L[1,0]**2)+1.5*math.log1p(-L[2,0]**2)+math.log1p(-partial**2)
 return float(np.log(st['sigma_free']).sum()+np.log(st['lambda_diag']).sum()+math.log(r)+math.log1p(-r)+corr)

def initial_residual(chain=1,mu=0.):
 return dict(mu_d=float(mu),h_free=[.03*math.sin((g+1)*chain) for g in range(99)],
   lambda_diag=[.15+.01*chain,.075+.005*chain],
   lambda_col1=[.025*math.sin((g+2)*chain) for g in range(99)],
   lambda_col2=[.0125*math.cos((g+3)*chain) for g in range(98)])

def initial_post(d,chain):
 y=np.asarray(d['nR']);offset=np.asarray(d['mu0'])[None,:]+np.asarray(d['u'])[:,np.asarray(d['patient'])-1].T+np.asarray(d['v'])[:,np.asarray(d['site'])-1].T
 x=offset.copy()
 x[:,0]=np.log((np.asarray(d['NL'])+.5)/(np.asarray(d['TS'])-np.asarray(d['NL'])+.5))
 x[:,1]=np.log((y[:,0]+.5)/(y[:,-1]+.5))
 x[:,2]+=.01*(chain-2.5)
 q=np.log((y[:,1:101]+.5)/(y[:,-1,None]+.5))+.0001*(chain-2.5)
 return dict(x=x.tolist(),q_program=q.tolist())

def ppc(d,st,kind,level,rng,positive87):
 if kind=='baseline':
  z=np.r_[st['z_free'],-math.fsum(st['z_free'])];x=np.column_stack([st['xLR'],z]);shared=np.asarray(st['alpha'])[None,:]+z[:,None]*np.asarray(st['b'])[None,:]
  ds=np.asarray(st['d_scale']);L=np.asarray(st['Lambda'])
 else:
  x=np.asarray(st['x']);shared=np.asarray(d['a'])[None,:]+x[:,2,None]*np.asarray(d['b'])[None,:];ds=np.asarray(d['d_scale']);L=np.asarray(d['Lambda'])
 r=np.asarray(st['q_program'])-shared
 if level=='fresh_residual':r=rng.standard_normal((d['N'],100))*ds[None,:]+rng.standard_normal((d['N'],2))@L.T
 need(level in ['conditional','fresh_residual'],'PPC_LEVEL')
 eta=np.column_stack([x[:,1],shared+r,np.zeros(d['N'])]);pi,_=M.projection(d,x,eta)
 counts=np.array([rng.multinomial(d['TR'][n],pi[n]) for n in range(d['N'])])
 rep=M.ppc_statistics(d,counts,pi,positive87,shared,r);obs=M.ppc_statistics(d,d['nR'],pi,positive87)
 for dest,y in [(rep,counts),(obs,np.asarray(d['nR']))]:
  dest['zero_program_by_site']=(y[:,1:101]==0).sum(1).tolist()
  dest['zero_frozen87_by_site']=(y[:,np.asarray(positive87)+1]==0).sum(1).tolist()
 return rep,obs

def ppc_summary(records,observed,phase):
 need(len(records)==256 and all(sum(r['level']==l for r in records)==128 for l in ['conditional','fresh_residual']),'PPC_FIXED_COUNT')
 ranks=[2,5,10] if phase=='baseline' else [1,2,3]
 obs=np.asarray(observed['spectrum100_half']);rows={}
 for level in ['conditional','fresh_residual']:
  arr=np.asarray([r['replicate']['spectrum100_half'] for r in records if r['level']==level])
  band=np.quantile(arr,[.025,.975],axis=0,method='linear')
  rows[level]=[dict(rank=k,observed=float(obs[k-1]),low=float(band[0,k-1]),high=float(band[1,k-1]),inside=bool(band[0,k-1]<=obs[k-1]<=band[1,k-1]),replicate_ge_observed=int((arr[:,k-1]>=obs[k-1]).sum())) for k in ranks]
 passed=all(x['inside'] for x in rows['fresh_residual'])
 return dict(phase=phase,status='DEVELOPMENT_FIT_SUPPORTED' if passed else 'DATA_FIT_NOT_SUPPORTED',fit_pass=passed,criteria=rows,interval_method='Empirical linear quantiles .025/.975 of 128 fixed replicates, inclusive; development screen, not coverage or a calibrated p-value',scientific_precision='UNESTABLISHED')
