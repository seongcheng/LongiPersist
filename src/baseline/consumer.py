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

MAGIC=b'A1F64V1\n'

def require(x,msg):
    if not x:raise ValueError(msg)

def scalar_projection(x,a,b,tau,xi,w,kappa):
    ans=[];allpi=[];et=[]
    for j,row in enumerate(x):
        program=[float(a[g])+float(b[g])*float(row[2])+float(tau)*float(xi[j][g]) for g in range(100)]
        eta=[float(row[1])]+program+[0.];mx=max(eta);den=math.fsum(math.exp(e-mx) for e in eta)
        prob=[math.exp(e-mx)/den for e in eta];rm=max(program+[0.])
        zr=float(row[1])-rm-math.log(math.fsum(math.exp(e-rm) for e in program+[0.]))
        zd=math.fsum(float(w[g])*math.log1p(kappa*prob[g+1]) for g in range(100))
        ans.append([float(row[0]),zr,zd]);allpi.append(prob);et.append(eta)
    require(all(math.isfinite(v) for z in ans for v in z),'INDEPENDENT_PROJECTION_NONFINITE')
    return dict(Z=ans,pi=allpi,eta=et)

def normal_log(x,mean=0.,sd=1.):
    v=np.asarray(x,float);return float(-.5*np.sum(((v-mean)/sd)**2)-v.size*math.log(sd)-.5*v.size*math.log(2*math.pi))

def count_log(d,x,eta):
    total=0.
    for j,e in enumerate(eta):
        nl=d['NL'][j];ts=d['TS'][j];xl=float(x[j][0])
        total+=math.lgamma(ts+1)-math.lgamma(nl+1)-math.lgamma(ts-nl+1)+nl*xl-ts*float(np.logaddexp(0.,xl))
        mx=max(e);lse=mx+math.log(math.fsum(math.exp(v-mx) for v in e))
        total+=math.lgamma(d['TR'][j]+1)-math.fsum(math.lgamma(v+1) for v in d['nR'][j])+math.fsum(k*(v-lse) for k,v in zip(d['nR'][j],e))
    return total

def baseline_log(d,s):
    """Independent dense covariance formula, absolute constrained density."""
    n=d['N'];g=100;alpha=np.array(s['alpha']);b=np.array(s['b']);mu=np.array(s['mu_free'])
    L=np.diag(s['sigma_free']+[1.])@np.array(s['L_Omega']);Sigma=L@L.T
    patients=np.asarray(d['patient']);K=(1-s['rp'])*np.eye(n)+s['rp']*(patients[:,None]==patients[None,:])
    V=Sigma[:2,:2];xc=np.array(s['xLR'])-mu
    coef=np.linalg.solve(V,Sigma[:2,2]);v=xc@coef;h2=L[2,2]**2
    z=np.r_[s['z_free'],-math.fsum(s['z_free'])];one=np.ones(n);H=np.linalg.inv(K)
    A=b@b/2.25+one@H@one/h2;B=b@(alpha-d['m'])/2.25+one@H@(v-z)/h2;cm=B/A
    residual=alpha-b*cm-d['m'];rd=z+cm-v
    q=residual@residual/2.25+rd@H@rd/h2
    lxr=-n*math.log(2*math.pi)-np.linalg.slogdet(K)[1]-.5*n*np.linalg.slogdet(V)[1]-.5*np.trace(np.linalg.solve(V,xc.T@H@xc))
    li=-.5*g*math.log(2*math.pi)-g*math.log(1.5)-.5*n*math.log(2*math.pi)-.5*n*math.log(h2)-.5*np.linalg.slogdet(K)[1]+math.log(n)+.5*math.log(2*math.pi)-.5*math.log(A)-.5*q
    r=s['rp'];lc=math.log(16/(3*math.pi**2))+3*math.log(s['L_Omega'][1][1])+2*math.log(s['L_Omega'][2][2])
    lb=(2-1)*math.log(r)+(4-1)*math.log1p(-r)+math.lgamma(6)-math.lgamma(2)-math.lgamma(4)
    prior=normal_log(b,0,.5)+normal_log(mu,d['m'],1.5)+normal_log(s['sigma_free'],0,.75)+2*math.log(2)+lc+lb+normal_log(s['tau'])+math.log(2)+normal_log(s['xi'])
    x=np.column_stack([s['xLR'],z+cm]);aa=alpha-b*cm
    eta=scalar_projection(x,aa,b,s['tau'],s['xi'],d['w'],d['kappa'])['eta']
    return float(lxr+li+prior+count_log(d,x,eta))

def post_log(d,s):
    L=np.array(d['L_Sigma']);u=np.array(d['u']);v=np.array(d['v']);zu=np.array(s['z_unit'])
    x=[(np.array(d['mu0'])+np.array(s['beta'])+u[:,d['patient'][j]-1]+v[:,d['site'][j]-1]+math.sqrt(d['rho'][2])*L@zu[:,j]).tolist() for j in range(d['N'])]
    eta=scalar_projection(x,d['a'],d['b'],d['tau'],s['xi'],d['w'],d['kappa'])['eta']
    return normal_log(s['beta'],0,.5)+normal_log(s['z_unit'])+normal_log(s['xi'])+count_log(d,x,eta)

def quantile(v,w,p):
    require(len(v)==len(w)>0 and sum(w)==1 and 0<p<=1 and all(x>0 for x in w),'QUANTILE_DOMAIN')
    total=F(0)
    for x,z in sorted(zip(map(F,v),w),key=lambda pair:pair[0]):
        total+=z
        if total>=p:return x
    raise ValueError('QUANTILE_EMPTY')

def weights(ledger):
    w=[F(x) for x in ledger['weights']]
    require(len(w)==len(ledger['baseline_sites']) and sum(w)==1 and all(x>0 for x in w),'WEIGHTS')
    for p in range(1,len(ledger['patients'])+1):
        require(sum(v for v,r in zip(w,ledger['baseline_sites']) if r['patient']==p)==F(1,len(ledger['patients'])),'PATIENT_WEIGHT')
    return w

def standardize(Z,w):
    theta=[];scale=[]
    for c in range(3):
        v=[r[c] for r in Z];lo=quantile(v,w,F(1,4));hi=quantile(v,w,F(3,4));sc=hi-lo
        require(sc>0 and float(sc)>32*max(math.ulp(float(lo)),math.ulp(float(hi))),'SCALE_UNDEFINED')
        theta.append(quantile(v,w,F(1,2)));scale.append(sc)
    return theta,scale

def margins(Z,theta,scale):return [min((F(float(z[c]))-theta[c])/scale[c] for c in range(3)) for z in Z]

def center(states,ledger):
    require(len(states)==512 and {(s['chain'],s['index']) for s in states}=={(c,i) for c in range(1,5) for i in range(128)},'CENTER_IDENTITY')
    w=weights(ledger);values=[]
    for state in states:values.append(sum(v*m for v,m in zip(w,margins(state['Z0'],*standardize(state['Z0'],w)))))
    exact=sum(values,F(0))/512;value=float(exact);delta=abs(exact-F(value))
    return dict(value=value,exact_num_hex=hex(exact.numerator),exact_den_hex=hex(exact.denominator),B=512,rounding_absolute_upper=math.nextafter(float(delta),math.inf) if delta else 0.,scope='A2 finite bank only; not a healthy null or population mean',scientific_precision='UNESTABLISHED')

def read_chunk_bytes(blob,expected):
    require(len(blob)<=8388608 and blob[:8]==MAGIC,'BINARY_MAGIC_OR_CAP')
    require(len(blob)>=12,'BINARY_TRUNCATED')
    hlen=struct.unpack('<I',blob[8:12])[0];require(0<hlen<=262144 and 12+hlen<=len(blob),'BINARY_HEADER_SIZE')
    h=json.loads(blob[12:12+hlen]);require(h['format']=='A1_F64LE_V1' and h['dtype']=='<f8','BINARY_FORMAT')
    require(h['columns']==expected['columns'] and len(h['columns'])==len(set(h['columns'])),'BINARY_COLUMNS')
    for k in ['kind','chain','part','start','rows','data_sha256']:require(h[k]==expected[k],'BINARY_IDENTITY:'+k)
    needlen=8*h['rows']*len(h['columns']);raw=blob[12+hlen:];require(len(raw)==needlen,'BINARY_PAYLOAD_SIZE')
    require(hashlib.sha256(raw).hexdigest()==h['payload_sha256'],'BINARY_HASH')
    a=np.frombuffer(raw,dtype='<f8').reshape(h['rows'],len(h['columns'])).copy();require(np.isfinite(a).all(),'BINARY_NONFINITE')
    return h,a

def read_chunk(path,expected):return read_chunk_bytes(Path(path).read_bytes(),expected)

def read_chain(chunks,expected_columns,kind,chain,data_sha256,rows=512):
    out=[];cursor=0
    for part,path in enumerate(chunks):
        blob=Path(path).read_bytes();require(blob[:8]==MAGIC,'BINARY_MAGIC');hlen=struct.unpack('<I',blob[8:12])[0];head=json.loads(blob[12:12+hlen])
        exp=dict(columns=expected_columns,kind=kind,chain=chain,part=part,start=cursor,rows=head['rows'],data_sha256=data_sha256)
        _,a=read_chunk_bytes(blob,exp);require(len(a)>0,'EMPTY_CHUNK');out.append(a);cursor+=len(a)
    require(cursor==rows,'SAVED_COUNT')
    return np.concatenate(out,axis=0)

def field(row,name,shape):
    if not shape:return row[name]
    if len(shape)==1:return [row[f'{name}.{i+1}'] for i in range(shape[0])]
    return [[row[f'{name}.{i+1}.{j+1}'] for j in range(shape[1])] for i in range(shape[0])]

def baseline_record(row,d):
    state={k:field(row,k,shape) for k,shape in dict(alpha=[100],b=[100],mu_free=[2],sigma_free=[2],L_Omega=[3,3],rp=[],xLR=[d['N'],2],z_free=[d['N']-1],tau=[],xi=[d['N'],100]).items()}
    a=field(row,'a',[100]);x=field(row,'x',[d['N'],3]);c=row['c']
    require(state['tau']>0 and 0<state['rp']<1 and 0<row['t']<1,'RECOVERED_DOMAIN')
    require(np.allclose(np.asarray(x)[:,:2],state['xLR'],atol=1e-8,rtol=1e-10),'XLR_REBUILD')
    require(np.allclose(field(row,'mu0',[3]),state['mu_free']+[0.],atol=1e-8,rtol=1e-10),'MU_REBUILD')
    require(np.allclose(field(row,'L_Sigma',[3,3]),np.diag(state['sigma_free']+[1.])@np.array(state['L_Omega']),atol=1e-8,rtol=1e-10),'L_REBUILD')
    require(np.allclose(field(row,'rho',[3]),[state['rp'],(1-state['rp'])*row['t'],(1-state['rp'])*(1-row['t'])],atol=1e-8,rtol=1e-10),'RHO_REBUILD')
    z=state['z_free']+[-math.fsum(state['z_free'])]
    require(np.allclose(a,np.array(state['alpha'])-np.array(state['b'])*c,atol=1e-8,rtol=1e-10),'A_REBUILD')
    require(np.allclose(np.array(x)[:,2],np.array(z)+c,atol=1e-8,rtol=1e-10),'X_REBUILD')
    projection=scalar_projection(x,a,state['b'],state['tau'],state['xi'],d['w'],d['kappa'])
    require(np.allclose(projection['Z'],field(row,'Z',[d['N'],3]),atol=1e-8,rtol=1e-10),'Z_REBUILD')
    omega={k:field(row,k,shape) for k,shape in dict(a=[100],b=[100],mu0=[3],L_Sigma=[3,3],rho=[3],u=[3,d['P']],v=[3,d['J']],tau=[]).items()}
    omega.update(Z0=projection['Z'],x0=x,c=c,t=row['t'])
    return state,omega,projection
