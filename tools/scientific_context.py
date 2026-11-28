"""Bind model functions to explicit scientific inputs."""
import hashlib,struct,json
from fractions import Fraction
from types import SimpleNamespace
import numpy as np
from public_support import *

def chunk(path):
    blob=Path(path).read_bytes()
    need(blob[:8]==b'A1F64V1\n' and len(blob)>=12, 'Invalid native draw header.')
    n=struct.unpack('<I',blob[8:12])[0];need(0<n<262144,'Invalid native header size.')
    h=json.loads(blob[12:12+n]);p=blob[12+n:]
    need(hashlib.sha256(p).hexdigest()==h['payload_sha256'],'Native payload hash mismatch.')
    need(len(p)==h['rows']*len(h['columns'])*8,'Truncated native draws.')
    a=np.frombuffer(p,dtype='<f8').reshape(h['rows'],len(h['columns']))
    need(np.isfinite(a).all(),'Nonfinite native draws.')
    return h,a

def context():
    lib=modules();plan=read(BASE/'PLAN.json');cohort=read(DATA/'cohort/COHORT.json')
    c=read(BASE/'CENTER.json')['center'];cb=Fraction(int(c['exact_num_hex'],16),int(c['exact_den_hex'],16))
    common=dict(C=lib.C,A2=lib.A2,M=lib.A2.M,S=lib.S,D=lib.D,PLAN=plan,LEDGER=cohort,COHORT=cohort,W=lib.C.weights(cohort),CB=cb,BASE=BASE)
    L=functions(T1/'consumer.py',['VectorMap','empirical','contrasts'],common);common['L']=L
    E=SimpleNamespace(read=read,ref=reference,encoded=encode,R=DATA/'simulation')
    common['E']=E;common['BANKREFS']={}
    Q=functions(DATA/'simulation/science.py',['baseline_at','generate','diagnose','score_arrays','mixed'],common)
    return SimpleNamespace(**common,Q=Q)
