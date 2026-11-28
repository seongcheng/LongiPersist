"""Regenerate one conditional-repeat input using the original generator functions.

The 400 saved inputs and truth records remain available in the source-data ZIP.
This optional entry regenerates a case and its 16 four-chain job files. It does
not sample, retry a failed state, or read truth while fitting.
"""
import argparse
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import struct
from types import SimpleNamespace
import numpy as np
from public_support import ROOT, DATA, BASE, MAIN, SCHEME, T1, SIX, encode, functions, modules, need, output_directory, read, sha256


def reference(path):
    from public_support import runtime
    return runtime.reference(path)

def portable(value):
    from public_support import runtime
    return runtime.portable(value)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case', choices=['C1', 'Z0'], required=True)
    parser.add_argument('--replicate', type=int, choices=range(1, 201), required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    need(np.__version__ == '2.3.5', 'Use the recorded NumPy 2.3.5 to regenerate the frozen simulation inputs.')
    out = output_directory(args.output)
    need(not any(out.iterdir()), 'Choose an empty output directory.')
    lib = modules()
    ledger = read(DATA / 'cohort/COHORT.json')
    selections = read(SCHEME / 'PROTOCOL.json')['selected']
    excluded = {(s['chain'], s['index']) for s in selections}
    eligible = [(chain, index) for chain in range(1, 5) for index in range(8192) if (chain, index) not in excluded]
    need(len(eligible) == 32752, 'Frozen eligible baseline bank.')
    environment = {'np': np, 'math': math, 'Path': Path, 'F': Fraction, 'json': json, 'struct': struct, 'hashlib': hashlib,
                   'E': SimpleNamespace(read=read, ref=reference), 'BASE': BASE, 'PRIOR': T1, 'SIX': SIX,
                   'PLAN': read(BASE / 'PLAN.json'), 'LEDGER': ledger, 'W': lib.C.weights(ledger),
                   'ELIGIBLE': eligible, 'A2': lib.A2, 'C': lib.C, 'S': lib.S, 'M': lib.A2.M}
    # Verify generator draws against the distributed integrity manifest.
    from public_support import runtime
    manifest = json.loads((runtime.DATA_DIR / 'DATA_MANIFEST.json').read_text())
    environment['BANKREFS'] = {str(runtime.DATA_DIR / r['path']): r for r in manifest['files'] if r['path'].startswith(str(BASE.relative_to(runtime.DATA_DIR)) + '/baseline_c') and r['path'].endswith('.bin')}
    need(len(environment['BANKREFS']) == 256, 'Full baseline bank is required.')
    projected = functions(SCHEME / 'common.py', ['pure_projection', 'independent_projection', 'independent_reference'], environment)
    environment.update(vars(projected))
    science = DATA / 'simulation/science.py'
    generator = functions(science, ['source', 'baseline_at', 'seeds', 'StateGenerationBlocked', 'generate'], environment)

    def emit(name, value):
        need(Path(name).name == name and name.endswith('.json'), 'Generator output filename.')
        (out / name).write_bytes(encode(portable(value)))

    result = generator.generate(args.case, args.replicate, emit)
    (out / 'SEEDS.json').write_bytes(encode(generator.seeds(args.case, args.replicate)))
    (out / 'PREPARATION.json').write_bytes(encode(portable({'case': args.case, 'replicate': args.replicate, 'sampling_performed': False, 'result': result})))
    print(json.dumps({'case': args.case, 'replicate': args.replicate, 'job_files': 16, 'sampling_performed': False}))


if __name__ == '__main__':
    main()
