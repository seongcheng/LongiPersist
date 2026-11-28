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

def ess_gate(full,permitted=()):
 metrics=full['metrics'];bad=[];metric_count=0
 for index,(name,m) in enumerate(metrics.items()):
  if name in permitted:
   I.need(m.get('rhat') is None,'PLATFORM_MUST_REMAIN_UNDEFINED')
   continue
  mask=0
  for bit,k in [(1,'bulk_ess'),(2,'tail_ess')]:
   v=m.get(k)
   if not isinstance(v,(int,float)) or not math.isfinite(v) or v<400:mask|=bit;metric_count+=1
  if mask:bad.append([index,mask])
 return dict(pass_all=not bad,threshold=400.,failed_target_index_masks=bad,failure_target_count=len(bad),failure_metric_count=metric_count,
  index_reference='metric_table.targets order; original values in metric_table.values; mask1=bulk,mask2=tail,mask3=both',
  permitted_platforms=sorted(permitted),scope='All non-exempt targets, including upstream parameters; prospective gate, not scientific precision.')

def apply(full,eligibility=None):
 allowed=eligibility['permitted_platform_fields'] if eligibility is not None else []
 e=ess_gate(full,allowed);full['prospective_ess_gate']=e
 full['rhat_only_strict_gate_pass']=full['gate_pass']
 full['gate_pass']=bool(full['gate_pass'] and e['pass_all'])
 if not e['pass_all']:full['status']='NUMERICAL_UNRESOLVED_ESS' 
 if eligibility is not None:
  eligibility['rhat_only_strict_gate_pass']=eligibility['strict_gate_pass']
  eligibility['rhat_only_status']=eligibility['status']
  eligibility['strict_gate_pass']=full['gate_pass']
  if not e['pass_all']:eligibility['status']='EXPLORATORY_CONTINUATION_NOT_ELIGIBLE_ESS'
  eligibility['prospective_ess_gate']=e
  eligibility['exploratory_continuation_eligible']=bool(eligibility['exploratory_continuation_eligible'] and e['pass_all'])
 return e

def boundary_tests():
 out=[]
 for value,yes in [(400.,True),(399.999,False),(None,False),(float('nan'),False)]:
  f=dict(metrics={'Z.1.1':dict(rhat=1.,bulk_ess=value,tail_ess=400.)})
  I.need(ess_gate(f)['pass_all']==yes,'ESS_BOUNDARY');out.append(str(value))
 f=dict(metrics={'M.1':dict(rhat=None,bulk_ess=None,tail_ess=None),'Z.1.1':dict(rhat=1.,bulk_ess=400.,tail_ess=400.)})
 I.need(ess_gate(f,['M.1'])['pass_all'] and not ess_gate(f)['pass_all'],'ESS_PLATFORM')
 f['metrics']['Z.1.1']['tail_ess']=399.
 I.need(not ess_gate(f,['M.1'])['pass_all'],'ESS_UPSTREAM_REQUIRED')
 return dict(status='PASS',cases=out+['platform_retained','ordinary_NA_rejected','platform_upstream_ESS_required'])
