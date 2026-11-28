"""Diagnose a freshly fitted conditional simulation and form its fixed-state mixture."""
import argparse,json
from pathlib import Path
from public_support import *
from scientific_context import context,chunk
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',type=Path,required=True);p.add_argument('--draws',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--outer',type=int,choices=range(1,17));args=p.parse_args()
out=output_directory(args.output);need(not any(out.iterdir()),'Choose an empty output directory.')
ctx=context();q=ctx.Q;q.TARGETS=read(MAIN/'diagnostics_1.json')['diagnostics']['metric_table']['targets']
def decode(path,job,part):
    h,a=chunk(path);need(h['chain']==job['chain'] and h['part']==part and h['rows']==512 and h['columns']==ctx.S.columns(job) and h['data_sha256']==job['data_sha256'],'Simulation draw identity mismatch.');return h,a
q.decode=decode
q.raw_path=lambda root,o,c,part: args.draws/f'post_o{o}_c{c}'/f'post_o{o}_c{c}_p{part}.bin'
for o in ([args.outer] if args.outer else range(1,17)):
    file=args.input/f'omega_{o}.json';need(file.is_file(),'Missing simulation input: '+file.name);jd=read(file)
    def emit(kind,**kw):
        need(kind=='compact','Unknown diagnostic output.');(out/f'Z_o{o}_c{kw["chain"]}.bin').write_bytes(kw['blob'])
    dg=q.diagnose(args.draws,o,jd,emit);(out/f'DIAGNOSTICS_{o}.json').write_bytes(encode(dg));(out/file.name).write_bytes(encode(jd))
    need(dg['diagnostics']['gate_pass'],'Scientific diagnostic failure; failed metrics were saved. No mixture formed.')
if args.outer is None:(out/'SUMMARY.json').write_bytes(encode(q.mixed(out)))
