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
import pathlib, gzip

def need(x,msg):
    if not x: raise RuntimeError(msg)

def sha(p):
    h=hashlib.sha256()
    with pathlib.Path(p).open("rb") as f:
        for b in iter(lambda:f.read(1048576),b""):h.update(b)
    return h.hexdigest()

def roles_and_annotations():
    co=json.loads(COHORT.read_text())
    roles={(r["major"],r["minor"]):k for name,k in [("sender",1),("receiver",2)] for r in co["role_definition"][name]}
    ann={s:{} for s in P["samples"]}
    with (BASE/"GSE222556_10x_cell_annotation.txt").open() as f:
        for r in csv.DictReader(f,delimiter="\t"):
            s=r["Sample"]
            if s in ann:
                need(r["Barcode"] not in ann[s],"DUPLICATE_ANNOTATION")
                ann[s][r["Barcode"]]=roles.get((r["Major cell type"],r["Minor cell state"]),0)
    return co,ann

def unique_input(pattern):
    rows=list(RAW.glob(pattern));need(len(rows)==1,"INPUT_GLOB:"+pattern);return rows[0]

def send_sparse(pipe,header,ptr,j,v):
    pipe.write((json.dumps(header)+"\n").encode());pipe.write(ptr.tobytes());pipe.write(j.tobytes());pipe.write(v.tobytes());pipe.flush()

def producer(pipe,events,stop_event):
    import numpy as np
    co,ann=roles_and_annotations();source={x["sample"]:x for x in co["all_30_samples"]}
    features=None; audit=[];cellrows=[]
    for sample in P["samples"]:
        mp=unique_input("*_"+sample+"_matrix.mtx.gz");bp=unique_input("*_"+sample+"_barcodes.tsv.gz");fp=unique_input("*_"+sample+"_features.tsv.gz")
        with gzip.open(bp,"rt") as f:bar=[x.strip() for x in f]
        with gzip.open(fp,"rt") as f:genes=[x.split("\t")[0] for x in f]
        if features is None:features=genes
        need(features==genes and len(set(bar))==len(bar),"GENES_OR_BARCODES")
        role=np.array([ann[sample].get(x,0) for x in bar],dtype=np.int8)
        chosen=np.where(role>0)[0];nc=len(chosen);nr=len(genes)
        colmap=np.full(len(bar)+1,-1,np.int32);colmap[chosen+1]=np.arange(nc,dtype=np.int32)
        sizes={"P04_M1-1":7197301,"P04_M2-1":5318820,"P05_M1-1":6954201,"P05_M2-1":4012234,"P15_M1-1":6134187,"P15_M2-1":6548945,"P16_M1-1":5434895,"P16_M2-1":2202491,"P34_M1-1":15842740,"P34_M2-1":2303270}
        nzsel=sizes[sample];j=np.empty(nzsel,dtype="<i4");v=np.empty(nzsel,dtype="<f8");rowcount=np.zeros(nr,dtype="<i4");offset=0;sums=np.zeros(3,np.int64);last=-1;observed=0
        with gzip.open(mp,"rb") as f:
            need(f.readline().startswith(b"%%MatrixMarket matrix coordinate integer general"),"MATRIX_TYPE")
            line=f.readline()
            while line.startswith(b"%"):line=f.readline()
            nrow,ncol,nnz=map(int,line.split());need((nrow,ncol)==(nr,len(bar)),"DIMENSIONS")
            while True:
                need(not stop_event.is_set(),"PRODUCER_CANCELLED")
                b=f.read(8*1024*1024)
                if not b:break
                b+=f.readline();a=np.fromstring(b.decode("ascii"),sep=" ",dtype=np.int64).reshape(-1,3);observed+=len(a)
                need(np.all(a[:,0]>=1) and np.all(a[:,0]<=nr) and np.all(a[:,1]>=1) and np.all(a[:,1]<=ncol) and np.all(a[:,2]>0),"COORDINATES")
                key=(a[:,0]-1)*ncol+a[:,1];need(int(key[0])>last and np.all(key[1:]>key[:-1]),"ROW_ORDER");last=int(key[-1])
                sel=colmap[a[:,1]]>=0;aa=a[sel];n=len(aa);need(offset+n<=nzsel,"NNZ_OVERFLOW")
                j[offset:offset+n]=colmap[aa[:,1]];v[offset:offset+n]=aa[:,2]
                rowcount+=np.bincount(aa[:,0]-1,minlength=nr).astype(np.int32)
                for k in [1,2]:sums[k]+=aa[role[aa[:,1]-1]==k,2].sum()
                offset+=n
        need(observed==nnz and offset==nzsel,"NNZ_COUNT")
        expected=source[sample];need([(role==k).sum() for k in [1,2]]==[expected["sender_cells"],expected["receiver_cells"]],"ROLE_COUNTS")
        ex={x["category"]:x["counts"] for x in expected["categories"]}
        need(int(sums[1])==ex["S_LABEL_CANDIDATE"] and int(sums[2])==ex["R_LABEL_CANDIDATE"],"UMI_TOTALS")
        need(sha(mp)==expected["matrix_reference"]["sha256"],"MATRIX_HASH")
        ptr=np.concatenate([np.array([0],dtype="<i4"),np.cumsum(rowcount,dtype=np.int32)]).astype("<i4")
        header={"sample":sample,"patient":sample[:3],"group":"Pre" if "_M1" in sample else "Post","nr":nr,"nc":nc,"nnz":nzsel,"feature_sha256":hashlib.sha256(("\n".join(genes)+"\n").encode()).hexdigest(),"barcodes":[bar[x] for x in chosen],"roles":["Macrophage" if role[x]==1 else "Malignant" for x in chosen]}
        send_sparse(pipe,header,ptr,j,v)
        audit.append({"sample":sample,"selected_cells":nc,"nnz":nzsel,"sender_umi":int(sums[1]),"receiver_umi":int(sums[2]),"matrix_sha256":expected["matrix_reference"]["sha256"]})
        for x in chosen:cellrows.append([bar[x],sample,sample[:3],header["group"],"Macrophage" if role[x]==1 else "Malignant"])
        del j,v,ptr,rowcount
    pipe.close();events.put(("input_done",{"audit":audit,"cellrows":cellrows}))

def csv_bytes(rows):
    out=io.StringIO();wr=csv.writer(out,lineterminator="\n");wr.writerows(rows);return out.getvalue().encode()
