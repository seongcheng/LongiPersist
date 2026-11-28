"""Recompute fixed-state score summaries from the distributed full native draws.

Uses the original exact-fraction contrast and inverse empirical-CDF functions.
Existing diagnostic results are reported separately; diagnostics and sampling
are not rerun. A subset is labelled as a subset, never as the full 16-state result.
"""
import argparse
from fractions import Fraction
import json
import math
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from public_support import ROOT, DATA, MAIN, analysis_inputs, encode, functions, modules, need, output_directory, read
from run_native import validate


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--analysis', choices=['main', 'COPY', 'T0', 'T1-short', 'T1-long'], default='main')
    parser.add_argument('--outer', type=int, choices=range(1, 17), help='Only recompute this state; otherwise require all 16.')
    parser.add_argument('--draws-root', type=Path, help='Optional new draws: one subdirectory per job ID, as in the run guide.')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    out = output_directory(args.output)
    need(not any(out.iterdir()), 'Choose an empty output directory.')
    lib = modules()
    original = functions(MAIN / 'aggregate.py', ['empirical', 'contrasts', 'validate_groups', 'mixture'],
                         {'np': np, 'math': math, 'F': Fraction, 'I': SimpleNamespace(need=need), 'C': lib.C})
    ledger = read(DATA / 'cohort/COHORT.json')
    selected = [(p, o) for p, o in analysis_inputs(args.analysis) if args.outer is None or o == args.outer]
    groups, components, diagnostic_results = [], [], []
    for path, outer in selected:
        doc = read(path)
        need([j['chain'] for j in doc['jobs']] == [1, 2, 3, 4], 'Require all four chains.')
        need(all(j['data'] == doc['jobs'][0]['data'] for j in doc['jobs']), 'Same conditional data within a state.')
        n = doc['jobs'][0]['saved']
        need(n in (1024, 4096) and all(j['saved'] == n for j in doc['jobs']), 'Uniform published iteration profile.')
        z = np.empty((4, n, 5, 3))
        for c, job in enumerate(doc['jobs']):
            columns = validate(job, lib.S, lib.A2)
            chain_root = args.draws_root / job['id'] if args.draws_root else path.parent
            paths = [chain_root / (job['id'] + f'_p{k}.bin') for k in range(n // 512)]
            missing = [p.name for p in paths if not p.is_file()]
            need(not missing, f'{args.analysis}, state {outer}: archived chain is incomplete: {missing}')
            # The original reader verifies schema, row count, input and payload hashes.
            a = lib.C.read_chain(paths, columns, job['kind'], job['chain'], job['data_sha256'], rows=n)
            # read_chain returns the full native numeric array.
            ix = [columns.index(f'Z.{i}.{k}') for i in range(1, 6) for k in range(1, 4)]
            z[c] = a[:, ix].reshape(n, 5, 3)
        group, cc = original.contrasts(outer, doc['omega'], z, doc['jobs'][0]['data']['site'], ledger)
        groups.append(group)
        components.extend(cc)
        names = [f'diagnostics_{outer}.json', f'DIAGNOSTICS_{outer}.json', 'DIAGNOSTICS.json']
        existing = {p.name:p for p in path.parent.iterdir()}
        dp = next((existing[name] for name in names if name in existing), None) if args.draws_root is None else None
        d = read(dp) if dp else {}
        diag = d.get('diagnostics', d)
        diagnostic_results.append({'outer': outer, 'archived_gate_pass': diag.get('gate_pass'), 'recomputed': False})
        print(f'Summarized state {outer}', flush=True)
    ids = [o for _, o in selected]
    sites = original.validate_groups(groups, ids)
    pooled = original.mixture(groups, ids)
    result = {'analysis': args.analysis, 'outer_states': ids, 'complete_16_state_mixture': ids == list(range(1, 17)),
              'patients': [{'site_id': site, **original.empirical(pooled[:, j])} for j, site in enumerate(sites)],
              'diagnostics': diagnostic_results, 'draw_source': 'new_draws' if args.draws_root else 'archived_draws', 'diagnostics_recomputed': False, 'sampling_performed': False,
              'scientific_precision': 'UNESTABLISHED', 'scope': 'Finite fixed-state empirical summaries; no complete cut accuracy guarantee.'}
    (out / 'score_summary.json').write_bytes(encode(result))
    (out / 'components.json').write_bytes(encode(components))
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
