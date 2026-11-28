"""Summarize GEO sparse count matrices with the published cell-label rules."""
import argparse,csv,gzip,hashlib,io,json,math,re,sys
from pathlib import Path
import numpy as np
from public_support import runtime, need, output_directory, verified_bytes, sha256
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--geo-root',type=Path,default=runtime.DATA_DIR/'resources/geo')
parser.add_argument('--sample',action='append',help='Limit construction to named public samples; omitted means all 67.')
parser.add_argument('--output',type=Path,required=True)
args=parser.parse_args()
W=output_directory(args.output);need(not any(W.iterdir()),'Choose an empty output directory.')
DATA=args.geo_root; SELECTED=args.sample
RULE=runtime.DATA_DIR/'annotations/02_release_label_qualification.tsv'
ROSTER=runtime.DATA_DIR/'annotations/census/sample_identity_projection.tsv'
ANNOT=DATA/'GSE222556_10x_cell_annotation.txt'
def identity(p):
 p=Path(p);return dict(path=str(p),bytes=p.stat().st_size,sha256=sha256(p))
def read(p):
 p=Path(p);b=verified_bytes(p);return b,identity(p)
def table(b):return list(csv.DictReader(io.StringIO(b.decode()),delimiter='\t'))
def mkdir(p):p.mkdir(parents=True,exist_ok=True)
def portable(v):
 if isinstance(v,dict):return {k:portable(x) for k,x in v.items()}
 if isinstance(v,list):return [portable(x) for x in v]
 if isinstance(v,str):return runtime.portable(v.replace(str(W),'${OUTPUT_ROOT}').replace(str(DATA),'${GEO_ROOT}'))
 return v
def put(p,v):
 p=Path(p);mkdir(p.parent);p.write_text(json.dumps(portable(v),ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)+'\n');return identity(p)
def put_npz(p,**arrays):
 p=Path(p);mkdir(p.parent)
 with p.open('wb') as f:np.savez_compressed(f,**arrays)
 return identity(p)
def pinned_npz(ref):
 b=Path(ref['path']).read_bytes();need(hashlib.sha256(b).hexdigest()==ref['sha256'],'INPUT_HASH')
 with np.load(io.BytesIO(b),allow_pickle=False) as z:return {k:z[k] for k in z.files}
LABELS = ['S_LABEL_CANDIDATE', 'R_LABEL_CANDIDATE', 'OTHER_LABEL_CANDIDATE',
          'SOURCE_UNANNOTATED', 'HIERARCHY_UNRESOLVED', 'ANNOTATION_UNAVAILABLE', 'ALL_PUBLISHED']
CLASSES = ['CANDIDATE_SOURCE_NATIVE_SENDER', 'CANDIDATE_SOURCE_NATIVE_RECEIVER',
           'SOURCE_DECLARED_NON_TARGET_CANDIDATE', 'SOURCE_UNANNOTATED',
           'HIERARCHY_AMBIGUITY_REQUIRES_SOURCE_RULE']
F = 56334
BLOCK = 8 * 1024 * 1024
def require(ok, message):
    if not ok:
        raise ValueError(message)

class HashReader:
    def __init__(self, f):
        self.f = f; self.h = hashlib.sha256()
    def read(self, n=-1):
        b = self.f.read(n); self.h.update(b); return b

def chunks(stream, nfeature, ncell, block=BLOCK):
    require(stream.readline().strip() == b'%%MatrixMarket matrix coordinate integer general', 'MATRIX_HEADER')
    line = stream.readline()
    while line.startswith(b'%'):
        line = stream.readline()
    dims = line.split()
    require(len(dims) == 3 and all(t.isdigit() for t in dims), 'MATRIX_DIMENSIONS')
    nr, nc, nz = map(int, dims)
    require((nr,nc) == (nfeature,ncell), 'MATRIX_DIMENSION_MISMATCH')
    last = np.full(ncell, -1, dtype=np.int64); seen = 0
    while True:
        b = b''.join(stream.readlines(block))
        if not b:
            break
        require(re.fullmatch(rb'[0-9\s]+', b) is not None, 'NON_INTEGER_BODY')
        a = np.fromstring(b, dtype=np.int64, sep=' ')
        require(a.size % 3 == 0, 'MATRIX_TRIPLE_COUNT')
        a = a.reshape(-1,3)
        if not len(a):
            continue
        r = a[:,0]-1; c = a[:,1]-1; v = a[:,2]
        require(bool(np.all((r>=0)&(r<nr)&(c>=0)&(c<nc)&(v>=0))), 'MATRIX_COORDINATE_OR_VALUE')
        require(int(v.max()) < 2**53 and len(v)*int(v.max()) < 2**53, 'CHUNK_INTEGER_RANGE')
        order = np.argsort(c, kind='stable'); sc=c[order]; sr=r[order]
        first = np.r_[True, sc[1:] != sc[:-1]]
        require(bool(np.all(sr[1:][~first[1:]] > sr[:-1][~first[1:]])), 'DUPLICATE_OR_UNSUPPORTED_FEATURE_ORDER')
        require(bool(np.all(sr[first] > last[sc[first]])), 'CROSS_CHUNK_COORDINATE_ORDER')
        end = np.r_[sc[1:] != sc[:-1], True]
        last[sc[end]] = sr[end]
        seen += len(v)
        yield r,c,v
    require(seen == nz, 'MATRIX_NNZ_COUNT')

def distribution(a):
    if not len(a):
        return dict(value=None, reason='EMPTY_GROUP')
    require(bool(np.isfinite(a).all()), 'NONFINITE_DISTRIBUTION')
    a=np.sort(a)
    q={str(p):float(a[max(0,math.ceil(p*len(a)/100)-1)]) for p in [0,25,50,75,90,95,99,100]}
    return dict(n=len(a), minimum=float(a[0]), maximum=float(a[-1]), mean=float(np.mean(a)),
                population_sd=float(np.std(a)), nearest_rank_percentiles=q)

def correlation(x,y):
    if len(x)<2:
        return dict(value=None, reason='FEWER_THAN_TWO_POSITIVE_CELLS')
    x=x-x.mean(); y=y-y.mean()
    den=float(np.sqrt(np.dot(x,x)*np.dot(y,y)))
    if den==0:
        return dict(value=None, reason='CONSTANT_VARIABLE')
    return dict(value=float(np.dot(x,y)/den), reason='NONE')

def bounded(a, upper, label, clipping):
    finite=np.isfinite(a)
    require(bool(np.all((a[finite]>=-1e-10)&(a[finite]<=upper+1e-10))), 'DIAGNOSTIC_RANGE:'+label)
    clipping[label]=int(np.sum(finite&((a<0)|(a>upper))))
    a[finite]=np.clip(a[finite],0,upper)
    return a

def finish(depth, detected, sumsq, genes, sum_p, overlap, dot, groups):
    n=len(depth); pos=depth>0; clipping={}
    hhi=np.full(n,np.nan); hhi[pos]=sumsq[pos]/depth[pos].astype(float)**2
    bounded(hhi,1,'hhi',clipping)
    pools=np.zeros_like(genes,dtype=float)
    totals=genes.sum(axis=1)
    np.divide(genes,totals[:,None],out=pools,where=totals[:,None]>0)
    pool_hhi=(pools*pools).sum(axis=1)
    tv=np.full((2,n),np.nan); l2=tv.copy()
    for j in range(2):
        ph=pool_hhi[groups] if j==0 else np.full(n,pool_hhi[6])
        tv[j,pos]=1-overlap[j,pos]
        l2[j,pos]=hhi[pos]-2*dot[j,pos]+ph[pos]
        bounded(tv[j],1,'tv_'+str(j),clipping); bounded(l2[j],2,'l2_'+str(j),clipping)
    summaries=[]; unavailable=bool(np.all(groups==5))
    for k,name in enumerate(LABELS):
        if unavailable and k<5:
            summaries.append(dict(category=name, n_columns=None, reason='COUNT_UNKNOWN')); continue
        sel=np.ones(n,dtype=bool) if k==6 else groups==k
        positive=sel&pos; nn=int(sel.sum()); np_=int(positive.sum()); total=int(depth[sel].sum())
        require(total==int(totals[k]), 'GROUP_INTEGER_CONSERVATION')
        pair=None
        if np_>1:
            pair=2*np_/(np_-1)*(float(hhi[positive].mean())-float(np.sum((sum_p[k]/np_)**2)))
            temp=np.array([pair]); bounded(temp,2,'pair_'+str(k),clipping); pair=float(temp[0])
        conc=float(np.sum((depth[sel].astype(float)/total)**2)) if total else None
        mass=np.sort(pools[k])[::-1]
        j=1 if k==6 else 0
        summaries.append(dict(category=name,n_columns=nn,n_positive_depth=np_,n_zero_depth=nn-np_,
            total_published_counts=total,reason='NONE' if nn else 'EMPTY_GROUP',depth=distribution(depth[sel]),
            depth_weight_hhi=conc,depth_weight_inverse_hhi=1/conc if conc else None,
            observed_nonzero_features=int(np.count_nonzero(genes[k])),gene_hhi=float(pool_hhi[k]) if total else None,
            top_feature_mass={str(m):float(mass[:m].sum()) if total else None for m in [1,10,100]},
            detected_features=distribution(detected[positive]),composition_hhi=distribution(hhi[positive]),
            tv_to_pool=distribution(tv[j,positive]),squared_l2_to_pool=distribution(l2[j,positive]),
            mean_pair_squared_l2=pair,pair_reason='NONE' if np_>1 else 'FEWER_THAN_TWO_POSITIVE_CELLS',
            log_depth_correlation={label:correlation(np.log1p(depth[positive]),arr[positive]) for label,arr in
                [('detected_features',detected),('composition_hhi',hhi),('tv_to_pool',tv[j])]}))
    return summaries,dict(depth=depth,detected=detected,composition_hhi=hhi,tv=tv,squared_l2=l2,group=groups),clipping

def one(sample):
    z=pinned_npz(sample['prepared']); groups=z['group']; fmap=z['feature_map']; n=len(groups)
    depth=np.zeros(n,dtype=np.int64); detected=depth.copy(); sumsq=np.zeros(n)
    genes=np.zeros((7,F),dtype=np.int64)
    def first(r,c,v):
        rows=fmap[r]; g=groups[c].astype(np.int64)
        depth[:] += np.bincount(c,weights=v,minlength=n).astype(np.int64)
        detected[:] += np.bincount(c[v>0],minlength=n)
        sumsq[:] += np.bincount(c,weights=v.astype(float)**2,minlength=n)
        genes[:6] += np.bincount(g*F+rows,weights=v,minlength=6*F).reshape(6,F).astype(np.int64)
    a=scan(sample['matrix_identity'],n,first)
    genes[6]=genes[:6].sum(axis=0)
    require(int(depth.sum())==a['total']==int(genes[6].sum()), 'FIRST_CONSERVATION')
    totals=genes.sum(axis=1); pools=np.zeros((7,F))
    np.divide(genes,totals[:,None],out=pools,where=totals[:,None]>0)
    overlap=np.zeros((2,n)); dot=overlap.copy(); sum_p=np.zeros((7,F))
    def second(r,c,v):
        active=v>0; c=c[active]; rows=fmap[r[active]]; v=v[active]
        g=groups[c].astype(np.int64); norm=v/depth[c]
        sum_p[:6] += np.bincount(g*F+rows,weights=norm,minlength=6*F).reshape(6,F)
        for j,p in enumerate([pools[g,rows],pools[6,rows]]):
            overlap[j] += np.bincount(c,weights=np.minimum(norm,p),minlength=n)
            dot[j] += np.bincount(c,weights=norm*p,minlength=n)
    b=scan(sample['matrix_identity'],n,second)
    require(a==b,'TWO_PASS_SOURCE_IDENTITY')
    sum_p[6]=sum_p[:6].sum(axis=0)
    summaries,cell,clipping=finish(depth,detected,sumsq,genes,sum_p,overlap,dot,groups)
    out=W/'samples'/sample['sample_id']; mkdir(out)
    cr=put_npz(out/'CELL_METRICS.npz',**cell)
    gr=put_npz(out/'FEATURE_SUMMARIES.npz',integer_sum=genes,sum_cell_composition=sum_p)
    return put(out/'RESULT.json',dict(status='DESCRIPTIVE_ONLY_NOT_QC_OR_SCIENTIFIC_ADOPTION',
        sample={k:sample[k] for k in ['sample_id','patient_id','sample_accession','library_identity','library_or_sequencing_batch','annotation_available']},
        matrix_reference=dict(sample['matrix_identity'],sha256=a['sha256']),scan=a,
        categories=summaries,float_clipping=clipping,cell_reference=cr,feature_reference=gr))
def scan(ref,ncell,callback,nfeature=F):
    path=Path(ref['path']);require(identity(path)==ref,'MATRIX_INPUT_CHANGED')
    total=0;nnz=0
    with path.open('rb') as f:
        hr=HashReader(f)
        with gzip.GzipFile(fileobj=hr,mode='rb') as gz:
            for r,c,v in chunks(gz,nfeature,ncell):
                total+=int(v.sum());nnz+=len(v)
                require(total<2**53,'SAMPLE_INTEGER_RANGE');callback(r,c,v)
        require(hr.read()==b'', 'COMPRESSED_TRAILING_BYTES')
    require(hr.h.hexdigest()==ref['sha256'] and identity(path)==ref,'MATRIX_CONTENT_CHANGED')
    return dict(sha256=hr.h.hexdigest(),total=total,stored_coordinates=nnz)

def prepare():
    mkdir(W / 'prepared')
    rb, rr = read(RULE)
    rules = table(rb)
    require(len(rules) == 157, 'ROLE_ROWS')
    lookup = {(r['major'], r['minor']): CLASSES.index(r['classification']) for r in rules}
    require(len(lookup) == 157, 'ROLE_UNIQUENESS')
    require([list(lookup.values()).count(k) for k in range(5)] == [11,3,84,8,51], 'ROLE_CLASS_COUNTS')
    ab, ar = read(ANNOT)
    by_sample = {}
    for row in table(ab):
        group = lookup[(row['Major cell type'], row['Minor cell state'])]
        sample = by_sample.setdefault(row['Sample'], {})
        require(row['Barcode'] not in sample, 'DUP_ANNOT_BARCODE')
        sample[row['Barcode']] = group
    require(sum(map(len, by_sample.values())) == 628543 and len(by_sample) == 66, 'ANNOT_COUNTS')
    ro, ror = read(ROSTER); roster = table(ro)
    require(len(roster) == 67 and len({r['sample_id'] for r in roster}) == 67, 'ROSTER')
    canonical = None; samples = []; metadata_refs = [rr, ar, ror]
    selected=[r for r in roster if not SELECTED or r['sample_id'] in SELECTED]
    require(not SELECTED or {r['sample_id'] for r in selected}==set(SELECTED),'SAMPLE_SELECTION')
    for row in sorted(selected, key=lambda r: r['sample_accession']):
        sid = row['sample_id']; gsm = row['sample_accession']
        prefix = DATA / 'GSE222556_RAW' / (gsm + '_' + sid)
        fb, fr = read(str(prefix) + '_features.tsv.gz')
        features = [line.split('\t') for line in gzip.decompress(fb).decode().splitlines()]
        ids = [r[0] for r in features]
        require(len(ids) == F and len(set(ids)) == F, 'FEATURE_IDS:' + sid)
        require(all(len(r) in (2,3) and (len(r) == 2 or r[2] == 'Gene Expression') for r in features), 'FEATURE_SCHEMA')
        if canonical is None:
            canonical = ids
            canonical_map = {s:i for i,s in enumerate(ids)}
            feature_ref = put(W / 'prepared/CANONICAL_FEATURES.json', {'feature_ids':ids})
        require(set(ids) == set(canonical), 'FEATURE_SET:' + sid)
        fmap = np.array([canonical_map[s] for s in ids], dtype=np.int64)
        bb, br = read(str(prefix) + '_barcodes.tsv.gz')
        bars = gzip.decompress(bb).decode().splitlines()
        require(len(bars) > 0 and len(bars) == len(set(bars)), 'BARCODE_UNIQUE:' + sid)
        ann = by_sample.get(sid)
        if ann is None:
            require(sid == 'P06_P2-1', 'UNEXPECTED_NO_ANNOTATION')
            groups = np.full(len(bars), 5, dtype=np.uint8)
        else:
            require(set(bars) == set(ann), 'BARCODE_SET:' + sid)
            groups = np.array([ann[b] for b in bars], dtype=np.uint8)
        prep = put_npz(W / ('prepared/' + sid + '.npz'), group=groups, feature_map=fmap)
        samples.append(dict(sample_id=sid, patient_id=row['patient_id'], sample_accession=gsm,
            library_or_sequencing_batch=row['library_or_sequencing_batch'],
            library_identity='GSM_FILE_UNIT_NOT_INDEPENDENT_LIBRARY_CERTIFICATION',
            annotation_available=ann is not None, n_columns=len(bars), prepared=prep,
            feature_reference=fr, barcode_reference=br,
            matrix_identity=identity(str(prefix) + '_matrix.mtx.gz')))
        metadata_refs.extend([fr, br])
    if not SELECTED:require(set(by_sample) <= {s['sample_id'] for s in samples}, 'UNUSED_ANNOTATION')
    result=dict(samples=samples,feature_reference=feature_ref,metadata_refs=metadata_refs,category_names=LABELS,python=sys.version.split()[0],numpy=np.__version__)
    put(W/'INPUT_MANIFEST.json',result)
    return result

if __name__=='__main__':
 manifest=prepare();results=[]
 for sample in manifest['samples']:
  results.append(one(sample));print('Summarized '+sample['sample_id'],flush=True)
 put(W/'MEASUREMENT_RESULT.json',dict(status='DESCRIPTIVE_ONLY_NOT_QC_OR_SCIENTIFIC_ADOPTION',sample_results=results,n_samples=len(results)))
