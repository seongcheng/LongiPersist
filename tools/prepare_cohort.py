"""Construct model inputs from the complete derived count summaries."""
import argparse,csv,io,json,math,sys
from pathlib import Path
from collections import Counter
from fractions import Fraction
import numpy as np
from public_support import ROOT, DATA, SOURCE, need, output_directory, runtime, verified_bytes, reference
sys.path.insert(0,str(SOURCE/'input_core'))
sys.path.insert(0,str(SOURCE/'program'))
from program_data import PROGRAM
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--counts-root',type=Path,default=DATA/'counts')
parser.add_argument('--output',type=Path,required=True)
args=parser.parse_args()
OUT=output_directory(args.output);need(not any(OUT.iterdir()),'Choose an empty output directory.')
D=args.counts_root; CODE=ROOT/'config'; P=runtime.DATA_DIR
class Output:
 def write_json(self,name,value):
  (OUT/name).write_text(json.dumps(runtime.portable(value),ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)+'\n')
def main():
 s=Output();refs=[]
 def read(p,expected=None):
  b=verified_bytes(p);refs.append(reference(p));return b
 def obj(p,expected=None):return json.loads(read(p,expected))
 def table(p):return list(csv.DictReader(io.StringIO(read(p).decode()),delimiter='\t'))
 measurement=obj(D/'MEASUREMENT_RESULT.json')
 oldmanifest=obj(D/'INPUT_MANIFEST.json')
 ids=obj(D/'prepared/CANONICAL_FEATURES.json')['feature_ids'];need(len(ids)==56334 and len(set(ids))==56334,'FEATURES')
 program=PROGRAM
 genes=[program['receptor']]+[g['id'] for g in program['downstream']];need(len(genes)==101 and len(set(genes))==101 and program['ligand'] not in genes,'GENE_PARTITION')
 idx={x:i for i,x in enumerate(ids)};need(all(g in idx for g in genes+[program['ligand']]),'GENE_MAP')
 weights=[float.fromhex(x['weight_ieee_hex']) for x in program['downstream']]
 prior=obj(CODE/'development_config.json');need(weights==prior['weights'] and program['kappa']==10000,'PROGRAM_IDENTITY')
 roles=table(P/'annotations/02_release_label_qualification.tsv')
 send=[r for r in roles if r['classification']=='CANDIDATE_SOURCE_NATIVE_SENDER'];recv=[r for r in roles if r['classification']=='CANDIDATE_SOURCE_NATIVE_RECEIVER']
 need(len(send)==11 and len(recv)==3 and all('Mac' in r['minor'] and 'Mono' not in r['minor'] for r in send) and all('cancer' in r['minor'] for r in recv),'ROLE_SCOPE')
 reg=P/'metadata'
 rows=table(reg/'GSE222556_tableS1_augmented_registry.tsv');cohort=sorted([r for r in rows if r['treatment']=='Chemotherapy'],key=lambda r:r['sample_id']);pre=[r for r in cohort if r['treatment_phase']=='Pre'];post=[r for r in cohort if r['treatment_phase']=='Post']
 # Match source metadata spelling explicitly; no title-derived treatment inference.
 need(len(cohort)==30 and len(pre)==19 and len(post)==11,'COHORT_COUNTS')
 patients=sorted({r['patient_id'] for r in pre});need(len(patients)==16,'PATIENTS');patient_idx={p:i+1 for i,p in enumerate(patients)}
 pairs=[r for r in table(reg/'GSE222556_longitudinal_pair_inventory.tsv') if r['match_level']=='sample_type' and r['treatment']=='Chemotherapy'];need(len(pairs)==10,'PAIR_COUNT');by_pre={r['pre_sample_id']:r for r in pairs}
 need(len(by_pre)==10,'DUPLICATE_BASELINE_PAIR')
 lookup={r['sample_id']:r for r in cohort}
 for p in pairs:
  a=lookup[p['pre_sample_id']];b=lookup[p['post_sample_id']]
  need(a['patient_id']==b['patient_id']==p['patient_id'] and a['sample_site_normalized']==p['pre_exact_site'] and b['sample_site_normalized']==p['post_exact_site'],'PAIR_REGISTRY_BINDING')
 role_path=P/'annotations/02_release_label_qualification.tsv'
 read(role_path)
 countsites=Counter(r['patient_id'] for r in pre);sample_results={Path(r['path']).parent.name:r for r in measurement['sample_results']}
 oldsamples={r['sample_id']:r for r in oldmanifest['samples']};counts={};observations=[]
 for r in cohort:
  sid=r['sample_id'];q=obj(D/'samples'/sid/'RESULT.json',sample_results[sid]);cats=q['categories'];need([x['category'] for x in cats]==oldmanifest['category_names'],'CATEGORY_ORDER')
  b=read(D/'samples'/sid/'FEATURE_SUMMARIES.npz',q['feature_reference'])
  with np.load(io.BytesIO(b),allow_pickle=False) as f:a=f['integer_sum']
  need(a.shape==(7,56334) and np.issubdtype(a.dtype,np.integer) and bool(np.all(a>=0)),'INTEGER_SUM')
  need(all(int(a[k].sum())==cats[k]['total_published_counts'] for k in range(7)),'SUM_RECONCILIATION')
  TS=int(a[0].sum());TR=int(a[1].sum());NL=int(a[0,idx[program['ligand']]])
  nr=[int(a[1,idx[g]]) for g in genes];nr.append(TR-sum(nr));need(nr[-1]>=0,'REMAINDER')
  counts[sid]=dict(TS=TS,TR=TR,NL=NL,nR=nr)
  observations.append(dict(sample=sid,patient=r['patient_id'],phase=r['treatment_phase'],site=r['sample_site_normalized'],sender_cells=cats[0]['n_columns'],receiver_cells=cats[1]['n_columns'],categories=[dict(category=x['category'],n_columns=x['n_columns'],counts=x['total_published_counts']) for x in cats],matrix_reference=q['matrix_reference'],batch=oldsamples[sid]['library_or_sequencing_batch'],source_scope='SOURCE_LABEL_CONDITIONAL; H/Q NOT CERTIFIED'))
 layout=[];postrows=[];post_site=[];weights_exact=[]
 for j,r in enumerate(pre,1):
  sid=r['sample_id'];pair=by_pre.get(sid);nu=Fraction(1,countsites[r['patient_id']]);w=nu/16;weights_exact.append(str(w));c=counts[sid];need(c['TS']>0 and c['TR']>0,'BASELINE_SUPPORT')
  state='MISSING_POST' if pair is None else ('JOINT_OBSERVATION_AVAILABLE' if counts[pair['post_sample_id']]['TS']>0 and counts[pair['post_sample_id']]['TR']>0 else 'ROLE_MEASUREMENT_UNAVAILABLE')
  match=None if pair is None else ('SAME_ORGAN' if pair['pre_exact_site']==pair['post_exact_site'] else 'SAME_CATEGORY_DIFFERENT_ORGAN')
  row=dict(site=j,patient=patient_idx[r['patient_id']],patient_id=r['patient_id'],baseline_sample=sid,baseline_organ=r['sample_site_normalized'],nu0=str(nu),cohort_weight=str(w),post_sample=None if pair is None else pair['post_sample_id'],site_match=match,status=state,scientific_HQ='NOT_ESTABLISHED')
  layout.append(row)
  if state=='JOINT_OBSERVATION_AVAILABLE':postrows.append(pair['post_sample_id']);post_site.append(j)
 need(all(layout[j-1]['site_match']=='SAME_ORGAN' for j in post_site),'POST_SAME_ORGAN')
 need(len(postrows)==5 and [layout[j-1]['patient_id'] for j in post_site]==['P04','P05','P15','P16','P34'],'POST_SUPPORT')
 need(sum(map(Fraction,weights_exact))==1 and sum(Fraction(layout[j-1]['cohort_weight']) for j in post_site)==Fraction(23,96),'BASELINE_MASS')
 def data(samples,sites):
  d=dict(P=16,J=19,N=len(samples),G=100,patient=[layout[j-1]['patient'] for j in sites],site=sites,w=weights,m=-math.log(10000),b_sd=.5,kappa=10000)
  for k in ['TS','TR','NL','nR']:d[k]=[counts[x][k] for x in samples]
  from core import validate_counts
  validate_counts(d);need(max(d['TS']+d['TR'])<2**31,'STAN_INTEGER_RANGE');return d
 baseline=data([r['sample_id'] for r in pre],list(range(1,20)));postdata=data(postrows,post_site)
 s.write_json('REAL_INPUT_BASELINE.json',baseline);s.write_json('post.json',postdata)
 ledger=dict(patients=patients,baseline_sites=layout,all_30_samples=observations,unmatched_post=[r['sample_id'] for r in post if r['sample_id'] not in {p['post_sample_id'] for p in pairs}],counts=counts,weights=weights_exact,role_definition=dict(sender=send,receiver=recv),baseline_scope='All 16 source-labelled baseline patients; weights use published positive joint source support as exploratory proxy, NOT formal E/H/Q certification',weight_source='Within-patient equal baseline-site weights; equal patient weights; no post-dependent reweighting',post_likelihood='Existing complete joint L/R/D likelihood on five positive-exposure matched post rows only; available sender-only counts at other post rows retained in ledger but not used in this likelihood. No zero fill, imputation, or whole-cohort point effect.',missing_mass={'MISSING_POST':'43/96','ROLE_MEASUREMENT_UNAVAILABLE':'30/96','JOINT_OBSERVATION_AVAILABLE':'23/96'},pair_definition='Frozen source sample_type match; all five fitted pairs SAME_ORGAN, not proof of same lesion')
 s.write_json('COHORT.json',ledger)
 s.write_json('INPUT_MANIFEST.json',dict(refs=refs,program=program,python=sys.version.split()[0],numpy=np.__version__,baseline_dimension=[16,19,19],post_dimension=[16,19,5]))
 print('Cohort inputs prepared: 16 patients, 19 baseline units, 5 fitted pairs.')

if __name__=="__main__":main()
