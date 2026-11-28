"""Evaluate fixed inputs only; no sampling, subprocesses, or model output writes."""
from pathlib import Path
import sys,json,hashlib,importlib.util
import numpy as np

from public_support import ROOT, runtime
BASE=ROOT
assert np.__version__=='2.3.5', 'Use NumPy 2.3.5 for the recorded numerical regression checks.'
A1=BASE/'src/reference_model'
A2=BASE/'src/model'
sys.path[:0]=[str(A1),str(A2),str(BASE)]
sys.dont_write_bytecode=True
import a1_model as M
import a1_consumer as C
import a2_model as A

plan=json.loads((BASE/'config/A2_compile.json').read_text())
records=[]
def record(name,value):
    if isinstance(value,dict):
        for key,item in value.items():record(name+'/'+key,item)
        return
    if isinstance(value,tuple):
        for i,item in enumerate(value):record(name+'/'+str(i),item)
        return
    arr=np.asarray(value,dtype='<f8')
    assert np.isfinite(arr).all(),name
    records.append({'case':name,'shape':list(arr.shape),'sha256':hashlib.sha256(arr.tobytes()).hexdigest()})

M.validate_data(plan['baseline_data'],True)
for chain in range(1,5):
    st=M.baseline_initial(plan['baseline_data'],chain)
    record('A1/baseline_log/'+str(chain),C.baseline_log(plan['baseline_data'],st))
    residual=A.residual(A.initial_residual(chain))
    record('A2/residual/'+str(chain),residual)
    errors=np.sin(np.arange(1900).reshape(19,100)*.07)
    dense=A.residual_log_dense(errors,residual['d_scale'],residual['Lambda'])
    stable=A.residual_log_stable(errors,residual['d_scale'],residual['Lambda'])
    assert np.isclose(dense,stable,atol=1e-8,rtol=1e-10)
    record('A2/residual_dense/'+str(chain),dense)
    record('A2/residual_stable/'+str(chain),stable)
for outer in range(1,17):
    omega=json.loads((runtime.DATA_ROOT/f'main/omega_{outer}.json').read_text())['omega']
    data=A.conditional_data(plan['post_raw'],omega,random_recovery=False)
    for chain in range(1,5):
        state=A.initial_post(data,chain)
        record(f'A2/post_state/{outer}/{chain}',state)
        record(f'A2/post_log/{outer}/{chain}',A.post_log(data,state))
        record(f'A2/beta_stats/{outer}/{chain}',A.beta_stats(data,state['x']))
expected=json.loads((BASE/'config/model_checks_reference.json').read_text())['values']
assert records==expected, 'Numerical model regression differs from the recorded reference.'
print(json.dumps({'numpy':np.__version__,'sampling_started':False,'checks':len(records),'exact_match':True}))
