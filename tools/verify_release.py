"""Verify the code and data releases against separate SHA-256 manifests."""
import argparse,json,sys,zipfile
from pathlib import Path
from public_support import ROOT,runtime,sha256

def check(root,name):
    errors=[];manifest=root/name
    if not manifest.is_file():return [dict(path=name,error='Manifest missing; restore the corresponding release.')],0
    rows=json.loads(manifest.read_text())['files'];expected={name}
    for row in rows:
        rel=Path(row['path']);expected.add(rel.as_posix())
        if rel.is_absolute() or '..' in rel.parts:errors.append(dict(path=str(rel),error='Unsafe manifest path'));continue
        p=root/rel
        if p.is_symlink() or not p.is_file():errors.append(dict(path=str(rel),error='Missing file or symbolic link'));continue
        if p.stat().st_size!=row['bytes'] or sha256(p)!=row['sha256']:errors.append(dict(path=str(rel),error='Size or checksum mismatch'))
        if p.suffix=='.zip':
            try:
                with zipfile.ZipFile(p) as z:
                    if z.testzip():errors.append(dict(path=str(rel),error='Archive CRC mismatch'))
            except zipfile.BadZipFile:errors.append(dict(path=str(rel),error='Invalid archive'))
    for p in root.rglob('*'):
        rel=p.relative_to(root)
        if any(x in {'local_outputs','__pycache__','.git','.venv','.venv-figures'} for x in rel.parts):continue
        if p.is_file() and rel.as_posix() not in expected:errors.append(dict(path=rel.as_posix(),error='File absent from manifest'))
    return errors,len(rows)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--code-only',action='store_true');args=p.parse_args()
    result={};bad=False
    for label,root,name in [('code',ROOT,'PUBLIC_MANIFEST.json')]+([] if args.code_only else [('data',runtime.DATA_DIR,'DATA_MANIFEST.json')]):
        errors,n=check(root,name);result[label]=dict(files=n,errors=errors);bad|=bool(errors)
    print(json.dumps(result,indent=2));return int(bad)
if __name__=='__main__':sys.exit(main())
