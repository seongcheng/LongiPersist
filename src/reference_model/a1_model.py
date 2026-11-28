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

LOG2PI=math.log(2*math.pi)

def require(ok,msg):
    if not ok:raise ValueError(msg)

def arr(x):return np.asarray(x,dtype=float)

def finite(x):require(np.isfinite(arr(x)).all(),'NONFINITE')

def validate_data(d,baseline=False):
    n=d['N'];g=d['G'];require(g==100 and n>=1,'DATA_SHAPE')
    require(len(d['patient'])==n and len(d['site'])==n,'SITE_SHAPE')
    require(all(type(v) is int and 1<=v<=d['P'] for v in d['patient']),'PATIENT_INDEX')
    require(all(type(v) is int and 1<=v<=d['J'] for v in d['site']),'SITE_INDEX')
    for key in ['NL','TS','TR']:require(len(d[key])==n,'COUNT_LENGTH')
    require(len(d['nR'])==n,'COUNT_ROWS')
    for i in range(n):
        row=d['nR'][i];require(len(row)==g+2,'COUNT_COLUMNS')
        require(all(type(v) is int and v>=0 for v in row),'COUNT_INTEGER')
        require(type(d['TS'][i]) is int and d['TS'][i]>0 and type(d['TR'][i]) is int and d['TR'][i]>0,'MEASUREMENT_UNAVAILABLE')
        require(type(d['NL'][i]) is int and 0<=d['NL'][i]<=d['TS'][i] and sum(row)==d['TR'][i],'COUNT_SUPPORT')
    require(len(d['w'])==g and np.all(arr(d['w'])>=0) and d['kappa']==10000,'FROZEN_PROJECTION')
    if baseline:
        require(n==d['J'] and d['site']==list(range(1,n+1)) and set(d['patient'])==set(range(1,d['P']+1)),'BASELINE_LAYOUT')
        require(d['b_sd']==.5,'FROZEN_B_PRIOR')
    return d

def role_status(ts,tr,nl,nr):
    require(type(ts) is int and type(tr) is int and ts>=0 and tr>=0,'EXPOSURE_DOMAIN')
    require(type(nl) is int and 0<=nl<=ts and all(type(k) is int and k>=0 for k in nr) and sum(nr)==tr,'COUNT_SUPPORT')
    if ts==0 or tr==0:return 'MEASUREMENT_UNAVAILABLE'
    return 'JOINT_MEASURED'

def correlation(L):
    L=arr(L);require(L.shape==(3,3) and np.all(np.diag(L)>0) and np.array_equal(np.triu(L,1),np.zeros((3,3))),'CHOLESKY_SHAPE')
    require(np.allclose(np.sum(L*L,axis=1),1,rtol=0,atol=1e-12),'CORRELATION_CHOLESKY')
    return L

def geometry(d,s):
    n=d['N'];b=arr(s['b']);alpha=arr(s['alpha']);mu=arr(s['mu_free'])
    sig=arr(s['sigma_free']);require(np.all(sig>0) and 0<s['rp']<1,'SCALE_DOMAIN')
    L=np.diag(np.r_[sig,1.])@correlation(s['L_Omega'])
    patient=np.asarray(d['patient']);K=(1-s['rp'])*np.eye(n)+s['rp']*(patient[:,None]==patient[None,:])
    z=np.r_[arr(s['z_free']),-np.sum(arr(s['z_free']))];require(z.shape==(n,),'Z_SHAPE')
    e=np.linalg.solve(L[:2,:2],(arr(s['xLR'])-mu).T).T
    v=e@L[2,:2];h2=L[2,2]**2;one=np.ones(n)
    H1=np.linalg.solve(K,one);Hvz=np.linalg.solve(K,v-z)
    A=float(b@b/2.25+one@H1/h2);B=float(b@(alpha-d['m'])/2.25+one@Hvz/h2);c=B/A
    q=float(np.sum((alpha-b*c-d['m'])**2)/2.25+(z+c-v)@np.linalg.solve(K,z+c-v)/h2)
    finite([A,B,c,q]);require(A>0 and h2>0,'LOCATION_PRECISION')
    return dict(L=L,K=K,eLR=e,v=v,z=z,h2=h2,A=A,B=B,c_mean=c,c_sd=1/math.sqrt(A),q=q)

def eta_baseline(d,s):
    z=np.r_[arr(s['z_free']),-np.sum(arr(s['z_free']))]
    return np.column_stack([arr(s['xLR'])[:,1],arr(s['alpha'])[None,:]+z[:,None]*arr(s['b'])[None,:]+s['tau']*arr(s['xi']),np.zeros(d['N'])])

def projection(d,x,eta):
    eta=arr(eta);x=arr(x);mx=eta.max(axis=1,keepdims=True)
    q=np.exp(eta-mx);q/=q.sum(axis=1,keepdims=True)
    rem=eta[:,1:];rm=rem.max(axis=1)
    Z=np.column_stack([x[:,0],eta[:,0]-rm-np.log(np.exp(rem-rm[:,None]).sum(axis=1)),np.log1p(d['kappa']*q[:,1:101])@arr(d['w'])])
    finite(q);finite(Z);return q,Z

def baseline_view(d,s,c):
    g=geometry(d,s);x=np.column_stack([arr(s['xLR']),g['z']+c])
    a=arr(s['alpha'])-arr(s['b'])*c
    eta=np.column_stack([x[:,1],a[None,:]+x[:,2,None]*arr(s['b'])[None,:]+s['tau']*arr(s['xi']),np.zeros(d['N'])])
    q,Z=projection(d,x,eta)
    return dict(a=a,b=arr(s['b']),x=x,eta=eta,pi=q,Z=Z,r=s['tau']*arr(s['xi']),c=float(c),L=g['L'])

def recover(d,s,normal_c,t,normal_u,normal_v,chain,index):
    """Supplied normals/t are actual frozen-stream values; no hidden RNG."""
    require(math.isfinite(normal_c) and 0<t<1,'RECOVERY_AUX_DOMAIN')
    require(type(chain) is int and 1<=chain<=4 and type(index) is int and 0<=index<512,'STATE_ID')
    g=geometry(d,s);c=g['c_mean']+g['c_sd']*normal_c;view=baseline_view(d,s,c)
    mu=np.r_[arr(s['mu_free']),0.];rp=s['rp'];u=np.empty((3,d['P']));v=np.empty((3,d['J']))
    nu=arr(normal_u);nv=arr(normal_v);require(nu.shape==(d['P'],3) and nv.shape==(d['J'],3),'RECOVERY_SHAPE')
    finite(nu);finite(nv);patient=np.asarray(d['patient'])
    for p in range(1,d['P']+1):
        ix=patient==p;nj=int(ix.sum());den=1+(nj-1)*rp
        mean=rp/den*np.sum(view['x'][ix]-mu,axis=0)
        u[:,p-1]=mean+math.sqrt(rp*(1-rp)/den)*(g['L']@nu[p-1])
    for n in range(d['N']):
        v[:,d['site'][n]-1]=t*(view['x'][n]-mu-u[:,d['patient'][n]-1])+math.sqrt((1-rp)*t*(1-t))*(g['L']@nv[d['site'][n]-1])
    return dict(a=view['a'].tolist(),b=view['b'].tolist(),mu0=mu.tolist(),L_Sigma=g['L'].tolist(),rho=[rp,(1-rp)*t,(1-rp)*(1-t)],u=u.tolist(),v=v.tolist(),tau=float(s['tau']),Z0=view['Z'].tolist(),x0=view['x'].tolist(),c=c,t=t,chain=chain,index=index,
                recovery_actual=dict(normal_c=normal_c,normal_u=nu.tolist(),normal_v=nv.tolist()),
                baseline_state_sha256=hashlib.sha256(json.dumps(s,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest())

def conditional_data(d,omega):
    out={k:d[k] for k in ['P','J','N','G','patient','site','TS','TR','NL','nR','w','kappa']}
    for k in ['a','b','mu0','L_Sigma','rho','u','v','tau']:out[k]=omega[k]
    validate_data(out)
    return out

def post_view(d,s):
    rho=arr(d['rho']);require(np.all(rho>0) and abs(rho.sum()-1)<1e-12 and d['tau']>0,'OMEGA_DOMAIN')
    L=arr(d['L_Sigma']);require(np.all(np.diag(L)>0) and np.array_equal(L,np.tril(L)),'OMEGA_CHOLESKY')
    unit=arr(s['z_unit']);x=np.empty((d['N'],3))
    for n in range(d['N']):
        x[n]=arr(d['mu0'])+arr(s['beta'])+arr(d['u'])[:,d['patient'][n]-1]+arr(d['v'])[:,d['site'][n]-1]+math.sqrt(rho[2])*(L@unit[:,n])
    eta=np.column_stack([x[:,1],arr(d['a'])[None,:]+x[:,2,None]*arr(d['b'])[None,:]+d['tau']*arr(s['xi']),np.zeros(d['N'])])
    pi,Z=projection(d,x,eta)
    return dict(x=x,eta=eta,pi=pi,Z=Z,r=d['tau']*arr(s['xi']))

def predictive_probabilities(d,state,kind,level,fresh_xi=None,c=None):
    require(level in ('conditional','fresh_residual'),'PPC_LEVEL')
    new=dict(state)
    if level=='fresh_residual':
        require(fresh_xi is not None and arr(fresh_xi).shape==(d['N'],d['G']),'FRESH_RESIDUAL_REQUIRED')
        finite(fresh_xi);new['xi']=arr(fresh_xi).tolist()
    if kind=='baseline':
        if c is None:c=geometry(d,new)['c_mean']
        return baseline_view(d,new,c)['pi']
    require(kind=='conditional','PPC_KIND');return post_view(d,new)['pi']

def ppc_statistics(d,counts,prediction,positive87,shared_program=None,residual=None):
    """No RNG. 87-gene no-pseudocount spectrum is explicitly undefined on zeros."""
    y=arr(counts);pi=arr(prediction);require(y.shape==pi.shape==(d['N'],102),'PPC_SHAPE')
    require(np.all(y>=0) and np.all(y==np.floor(y)) and np.all(y.sum(1)==arr(d['TR'])),'PPC_COUNTS')
    require(np.all(pi>0) and np.allclose(pi.sum(1),1,atol=1e-12,rtol=0),'PPC_PI')
    def spectrum(v):
        v=v-v.mean(0);ss=np.linalg.svd(v,compute_uv=False)**2
        return None if ss.sum()==0 else (np.cumsum(ss)/ss.sum()).tolist()
    positive87=np.asarray(positive87,dtype=int);require(positive87.shape==(87,) and len(set(positive87))==87 and np.all((positive87>=0)&(positive87<100)),'FROZEN_87_SET')
    alr=np.log((y[:,1:101]+.5)/(y[:,-1,None]+.5))
    y87=y[:,positive87+1];valid=bool(np.all(y87>0) and np.all(y[:,-1]>0))
    terms=np.zeros_like(y);mask=y>0
    terms[mask]=y[mask]*np.log(y[mask]/(arr(d['TR'])[:,None]*pi)[mask])
    empirical=np.log1p(d['kappa']*y[:,1:101]/arr(d['TR'])[:,None])@arr(d['w'])
    predicted=np.log1p(d['kappa']*pi[:,1:101])@arr(d['w'])
    components=None
    if shared_program is not None and residual is not None:
        shared=arr(shared_program);res=arr(residual);require(shared.shape==res.shape==(d['N'],100),'VARIANCE_PART_SHAPE')
        sh=shared-shared.mean(axis=0);rr=res-res.mean(axis=0)
        components=dict(shared_variance=float(np.mean(sh*sh)),residual_variance=float(np.mean(rr*rr)),cross_covariance=float(np.mean(sh*rr)),total_variance=float(np.mean((sh+rr)**2)),interpretation='Total=shared+residual+2*cross covariance; components are not forced to positive percentages.')
    return dict(deviance_by_site=(2*terms.sum(1)).tolist(),spectrum100_half=spectrum(alr),
        predicted_ZD=predicted.tolist(),empirical_minus_predicted_ZD=(empirical-predicted).tolist(),variance_components=components,
        spectrum87_no_pseudocount=spectrum(np.log(y87/y[:,-1,None])) if valid else None,
        spectrum87_status='DEFINED' if valid else 'UNDEFINED_ZERO_COUNT_REPLICATE_RETAINED',
        empirical_ZD=(np.log1p(d['kappa']*y[:,1:101]/arr(d['TR'])[:,None])@arr(d['w'])).tolist())

def baseline_initial(d,chain):
    validate_data(d,True);require(chain in [1,2,3,4],'CHAIN_ID')
    j=np.arange(d['N']);g=np.arange(100)
    xLR=np.column_stack([np.log((arr(d['NL'])+.5)/(arr(d['TS'])-arr(d['NL'])+.5)),np.log((arr(d['nR'])[:,0]+.5)/(arr(d['TR'])-arr(d['nR'])[:,0]+.5))])
    xLR += .01*(chain-2.5)
    z=.02*np.sin(j+chain);z-=z.mean()
    return dict(alpha=(d['m']+.01*np.cos(g+chain)).tolist(),b=(.05*np.sin(g+chain)).tolist(),mu_free=xLR.mean(0).tolist(),sigma_free=[.5,.5],L_Omega=np.eye(3).tolist(),rp=.25,xLR=xLR.tolist(),z_free=z[:-1].tolist(),tau=.5,xi=np.zeros((d['N'],100)).tolist())

def post_initial(d,chain):
    require(chain in [1,2,3,4],'CHAIN_ID')
    return dict(beta=[.01*(chain-2.5)]*3,z_unit=np.zeros((3,d['N'])).tolist(),xi=np.zeros((d['N'],100)).tolist())

def predictive_replicates(d,chains,kind,positive87,rng,guard=lambda:None):
    """Generate posterior predictive replicates using the supplied RNG."""
    require(len(chains)==4 and all(len(ch)==512 for ch in chains),'PPC_FIXED_LAYOUT')
    for level in ['conditional','fresh_residual']:
        for ci,ch in enumerate(chains):
            for k in range(32):
                guard();idx=15+16*k;s=ch[idx]
                fresh=rng.standard_normal((d['N'],100)) if level=='fresh_residual' else None
                pi=predictive_probabilities(d,s,kind,level,fresh_xi=fresh)
                counts=np.array([rng.multinomial(d['TR'][j],pi[j]) for j in range(d['N'])])
                current=dict(s)
                if fresh is not None:current['xi']=fresh.tolist()
                if kind=='baseline':
                    z=geometry(d,current)['z'];shared=arr(current['alpha'])[None,:]+z[:,None]*arr(current['b'])[None,:];res=current['tau']*arr(current['xi'])
                else:
                    vv=post_view(d,current);shared=arr(d['a'])[None,:]+vv['x'][:,2,None]*arr(d['b'])[None,:];res=vv['r']
                yield dict(level=level,chain=ci+1,index=idx,statistics=ppc_statistics(d,counts,pi,positive87,shared,res))
