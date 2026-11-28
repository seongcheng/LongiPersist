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

def mean_mcse(a):
 a=np.asarray(a,float);n=len(a)
 return dict(n=n,estimate=None if n==0 else float(a.mean()),mcse=None if n<2 else float(a.std(ddof=1)/math.sqrt(n)))

def prop(a):
 a=np.asarray(a,float);n=len(a);out=mean_mcse(a)
 if n:
  p=float(a.mean());z=1.959963984540054;den=1+z*z/n;cen=(p+z*z/(2*n))/den;half=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
  out.update(mcse=math.sqrt(p*(1-p)/n),wilson95=[max(0,cen-half),min(1,cen+half)],boundary_plug_in_mcse_not_proof=p in (0.,1.))
 return out

def error_metrics(errors):
 a=np.asarray(errors,float);out=dict(bias=mean_mcse(a),absolute_error=mean_mcse(abs(a)),squared_error=mean_mcse(a*a));n=len(a);rm=None if not n else float(np.sqrt(np.mean(a*a)))
 out['rmse']=dict(n=n,estimate=rm,mcse=None if n<2 or not rm else float(np.std(a*a,ddof=1)/(2*math.sqrt(n)*rm)),mcse_method='delta method from dataset-level squared errors; undefined at zero RMSE')
 return out

def evaluate(inventory):
 result={}
 for case in ['C1','Z0']:
  records=[x for x in inventory if x['case']==case];assert len(records)==200
  counts={s:sum(x['status']==s for x in records) for s in ['S','F','G','U_time','U_eng','N','PENDING_RECOVERY']}
  assert sum(counts.values())==200
  values=[];truth=[];success_ids=[];truth_defined=0
  for rec in records:
   root=R/case/f"r{rec['replicate']:04d}"
   if (root/'TRUTH_CHECK.json').exists() and E.read(root/'TRUTH_CHECK.json').get('status')=='PASS':truth_defined+=1
   if rec['status']!='S':continue
   s=E.read(root/'SUMMARY.json');t=E.read(root/'TRUTH.json')
   assert len(s['patients'])==5 and s['mixture_draws']==262144 and all(d['pass_gate'] for d in s['diagnostics'])
   values.append([[p[k] for k in ['median','q025','q975','fraction_gt_zero','interval_width']] for p in s['patients']]);truth.append(t['delta']);success_ids.append(rec['replicate'])
  s=counts['S'];vv=np.asarray(values,float).reshape(s,5,5);tt=np.asarray(truth,float).reshape(s,5);er=vv[:,:,0]-tt;covered=(vv[:,:,1]<=tt)&(tt<=vv[:,:,2]);below=tt<vv[:,:,1];above=tt>vv[:,:,2];assert np.all(covered.astype(int)+below+above==1)
  patients=[]
  for j,label in enumerate(['P04','P05','P15','P16','P34']):
   p=vv[:,j,3];groups=[p<=.025,(p>.025)&(p<.975),p>=.975];assert np.all(sum(x.astype(int) for x in groups)==1)
   item=dict(artificial_mapping_label=label,errors=error_metrics(er[:,j]),conditional_on_success_coverage=prop(covered[:,j]),truth_below_lower_endpoint=prop(below[:,j]),truth_above_upper_endpoint=prop(above[:,j]),interval_width=mean_mcse(vv[:,j,4]),observed_positive_fraction=mean_mcse(p),probability_groups=[dict(group=g,n=int(m.sum()),mean_reported_fraction=mean_mcse(p[m]),fraction_true_positive=prop(tt[m,j]>0)) for g,m in zip(['[0,.025]','(.025,.975)','[.975,1]'],groups)])
   c=int(covered[:,j].sum());item['completed_and_covered']=dict(numerator=c,denominator=200,estimate=c/200,mcse=math.sqrt((c/200)*(1-c/200)/200),label='joint completion and coverage, not interval coverage')
   missing_known=truth_defined-s;item['coverage_bounds_for_generated_defined_truth']=None if not truth_defined else dict(denominator=truth_defined,lower=c/truth_defined,upper=(c+missing_known)/truth_defined,unknown_results=missing_known,label='identification bounds, not confidence interval; undefined truth G excluded')
   item['planned_R_bounds_assuming_remaining_truth_defined']=dict(lower=c/200,upper=(c+200-s-counts['G'])/200,label='Unresolved outputs may be uncovered/covered; G is reported separately and has no coverage outcome; not confidence interval')
   if case=='C1':item['true_sign_strata']={name:dict(n=int(mask.sum()),reported_positive_fraction=mean_mcse(p[mask]),strong_positive=prop((p[mask]>=.975)),strong_negative=prop((p[mask]<=.025))) for name,mask in [('positive',tt[:,j]>0),('zero',tt[:,j]==0),('negative',tt[:,j]<0)]}
   else:item['direction_accuracy']='NOT_DEFINED_FOR_ZERO_TRUTH'
   patients.append(item)
  # Shared reference requires dataset-clustered precision for five-patient averages.
  avg=dict(mean_bias=mean_mcse(er.mean(1)),mean_absolute_error=mean_mcse(abs(er).mean(1)),mean_squared_error=mean_mcse((er*er).mean(1)),coverage=mean_mcse(covered.mean(1)),truth_below_lower_endpoint=mean_mcse(below.mean(1)),truth_above_upper_endpoint=mean_mcse(above.mean(1)),width=mean_mcse(vv[:,:,4].mean(1)),positive_fraction=mean_mcse(vv[:,:,3].mean(1)),independent_units=s,not_independent_units_5S=True)
  result[case]=dict(planned_R=200,counts=counts,truth_defined_repeats=truth_defined,success_ids=success_ids,patients=patients,five_patient_within_dataset_averages=avg,lifecycle_proportions={k:dict(numerator=n,denominator=200,estimate=n/200,mcse=math.sqrt((n/200)*(1-n/200)/200),mcse_scope='plug-in dataset indicator; conditional interruption mechanisms and incomplete tasks limit interpretation') for k,n in counts.items()},numeric_failure_among_completed_fit_outcomes=None if s+counts['F']==0 else dict(estimate=counts['F']/(s+counts['F']),denominator=s+counts['F'],scope='conditional on reaching a terminal numeric fit outcome; not all planned repeats'),precision_scope='Success performance is conditional on strict completion. Observed lifecycle fractions under interruption are descriptive; missingness need not be random. U_time may be associated with mixing difficulty. All MCSE use actual independent-dataset denominators.',posterior_sign_scope='Finite-chain positive fraction is not a calibrated probability of being correct; no observed positives does not prove probability zero')
 return result
