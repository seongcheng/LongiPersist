"""Export clinical mappings, direct counts, diagnostics, PPC and comparison tables."""
import argparse,collections,csv,io,json,math
from pathlib import Path
from fractions import Fraction as F
from public_support import *
x=load('clinical_calculations',SOURCE/'clinical/build_evidence.py')
xlsx=x.xlsx;std=x.std;mscore=x.mscore

def clinical_counts():
    L=read(DATA/"cohort/COHORT.json");P=read(BASE/"PLAN.json")
    sites=L["baseline_sites"];weights=list(map(F,L["weights"]));assert len(sites)==19 and sum(weights)==1
    sm={r["sample"]:r for r in L["all_30_samples"]}; fitted=[s for s in sites if s["status"]=="JOINT_OBSERVATION_AVAILABLE"];assert len(fitted)==5
    clinical=[];source_rows=read(runtime.DATA_DIR/"resources/clinical/table_s1_cells.json")["rows"]
    keys=dict(age="C",stage="D",treatment="G",TP53="I",BRCA="J",HRD="K",pre_CA125="L",post_CA125="M",source_CA125_change="N",source_CA125_response="O")
    for patient in L["patients"]:
        rr=[(n,r) for n,r in source_rows[1:] if r.get("B","").strip()==patient]
        assert rr and all(r["G"]=="Chemotherapy" for n,r in rr)
        rec=dict(patient=patient,source_sheet="Table S1 / sheet1",source_excel_rows=";".join(str(n) for n,r in rr))
        for k,col in keys.items():
            vals={r.get(col,"").strip() for n,r in rr};assert len(vals)==1,(patient,k,vals)
            rec[k]=next(iter(vals))
        obs=[s for s in sites if s["patient_id"]==patient]
        status="FITTED_PAIR" if any(s["status"]=="JOINT_OBSERVATION_AVAILABLE" for s in obs) else "ROLE_UNAVAILABLE" if any(s["status"]=="ROLE_MEASUREMENT_UNAVAILABLE" for s in obs) else "BASELINE_ONLY"
        rec.update(analysis_group=status,patient_weight="1/16",baseline_sites=len(obs),baseline_samples=";".join(s["baseline_sample"] for s in obs),
                   matched_post_samples=";".join(s["post_sample"] for s in obs if s["post_sample"]),same_lesion="NOT_ESTABLISHED",clinical_endpoint="SOURCE_CA125_RESPONSE_NOT_LOCAL_CLEARANCE")
        if rec["pre_CA125"] not in ("NA","") and rec["post_CA125"] not in ("NA",""):
            change=float(rec["post_CA125"])/float(rec["pre_CA125"])-1
            assert math.isclose(change,float(rec["source_CA125_change"]),rel_tol=1e-12,abs_tol=1e-12)
            rec["derived_CA125_change"]=change
        else:rec["derived_CA125_change"]=""
        clinical.append(rec)
    groups={}
    for g in ["FITTED_PAIR","ROLE_UNAVAILABLE","BASELINE_ONLY"]:
        rr=[r for r in clinical if r["analysis_group"]==g]
        groups[g]=dict(n=len(rr),patients=[r["patient"] for r in rr],HRD=dict(collections.Counter(r["HRD"] for r in rr)),CA125=dict(collections.Counter(r["source_CA125_response"] for r in rr)))
    assert [groups[g]["n"] for g in groups]==[5,5,6]
    def rawz(sample):
        co=L["counts"][sample]; lp=co["NL"]/co["TS"];rp=co["nR"][0]/co["TR"];assert 0<lp<1 and 0<rp<1
        return [math.log(lp/(1-lp)),math.log(rp/(1-rp)),math.fsum(w*math.log1p(P["baseline_data"]["kappa"]*n/co["TR"]) for w,n in zip(P["baseline_data"]["w"],co["nR"][1:101]))]
    z0=[rawz(s["baseline_sample"]) for s in sites];th,sc=std(z0,weights);comparison=[];by_patient={}
    for s in fitted:
        zp=rawz(s["post_sample"]);m0=mscore(z0[s["site"]-1],th,sc);m1=mscore(zp,th,sc)
        rec=dict(record_type="DIRECT_COUNTS",patient=s["patient_id"],site_id=s["site"],outer_set="",outer_states=0,numerical_draws=0,
                 pre_M=float(m0),post_M=float(m1),delta=float(m1-m0),reference="OBSERVED_19_SITE_WEIGHTED_MEDIAN_IQR",uncertainty="NOT_ESTIMATED")
        for c in range(3):rec[f"raw_Z{c+1}_change"]=zp[c]-z0[s["site"]-1][c]
        comparison.append(rec);by_patient[s["patient_id"]]=dict(direct=rec,outer=[],leave_one_out=[])

    return clinical,comparison,groups

def csvout(out,name,rows):
    need(bool(rows),'Empty table: '+name)
    fields=list(dict.fromkeys(k for r in rows for k in r));f=io.StringIO(newline='');w=csv.DictWriter(f,fields,lineterminator='\n');w.writeheader();w.writerows(rows)
    (out/name).write_text(f.getvalue())

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    out=output_directory(args.output);need(not any(out.iterdir()),'Choose an empty output directory.')
    clinical,direct,groups=clinical_counts();csvout(out,'clinical_cohort.csv',clinical);csvout(out,'direct_counts.csv',direct)
    src=runtime.DATA_DIR/'figures/source_data'
    with (src/'patient_summary16.csv').open() as f:patients=list(csv.DictReader(f))
    lookup={r['patient']:r['delta'] for r in direct};x=[lookup[r['patient']] for r in patients];y=[float(r['median']) for r in patients]
    xm=sum(x)/5;ym=sum(y)/5
    pearson=sum((a-xm)*(b-ym) for a,b in zip(x,y))/math.sqrt(sum((a-xm)**2 for a in x)*sum((b-ym)**2 for b in y))
    need(sorted(range(5),key=lambda i:x[i])==sorted(range(5),key=lambda i:y[i]),'Frozen rank agreement changed.')
    csvout(out,'comparison_checks.csv',[dict(n=5,pearson_r=pearson,spearman_rho=1.0)])
    metrics=[];diag_groups=[]
    for outer in range(17):
        d=read(BASE/'BASELINE_DIAGNOSTICS.json') if outer==0 else read(MAIN/f'diagnostics_{outer}.json')['diagnostics']
        mt=d['metric_table']
        for i,(target,v) in enumerate(zip(mt['targets'],mt['values'])):
            metrics.append(dict(phase='baseline' if outer==0 else 'conditional16',outer=outer,source_target_index=i,target=target,**dict(zip(mt['columns'],v)),status='UNDEFINED' if target in d['undefined'] else 'DEFINED'))
        diag_groups.append(dict(outer=outer,target_count=d['target_count'],rhat_max=d['rhat_max'],undefined=';'.join(d['undefined']),gate_pass=d['gate_pass']))
    csvout(out,'diagnostic_targets.csv',metrics);csvout(out,'diagnostic_groups.csv',diag_groups)
    # Keep exact archived source values for the remaining presentation tables.
    for file in sorted(src.glob('*.csv')):
        if not (out/file.name).exists():(out/file.name).write_bytes(verified_bytes(file))
    (out/'TABLE_SCOPE.json').write_bytes(encode(dict(recomputed=['clinical mapping','direct counts','correlations'],flattened=['all recorded diagnostic metrics'],copied_exact='Remaining archived scientific figure tables; no quantile refitting.')))
    print(json.dumps(dict(clinical_rows=len(clinical),direct_rows=len(direct),diagnostic_rows=len(metrics),pearson=pearson)))
if __name__=='__main__':main()
