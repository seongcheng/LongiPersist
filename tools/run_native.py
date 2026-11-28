"""Run one frozen sampling job using public configuration and a rebuilt producer.

Outputs go to a separate directory. Original model definitions, seeds, initial
states, warmup, iteration counts and diagnostic failure conditions are retained.
This command checks the native stream; it does not replace four-chain R-hat/ESS
assessment or certify that a complete analysis has passed scientific diagnostics.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import signal
import struct
import subprocess
import sys
from public_support import ROOT, BASE, AUX, THREADS, analysis_inputs, encode, load, modules, need, output_directory, read, sha256

CHOICES = ['baseline', 'auxiliary', 'main', 'COPY', 'T0', 'T1-short', 'T1-long']


def data_digest_matches(job):
    # The two archived serializers differ only in whitespace/newline policy.
    data = job['data']
    candidates = [json.dumps(data, sort_keys=True, separators=(',', ':'), allow_nan=False).encode(),
                  (json.dumps(data, sort_keys=True, indent=2, ensure_ascii=False, allow_nan=False) + '\n').encode()]
    candidates += [candidates[0] + b'\n']
    return job['data_sha256'] in {hashlib.sha256(blob).hexdigest() for blob in candidates}


def validate(job, schema, model):
    need(job['kind'] in {'baseline', 'conditional'}, 'Invalid job kind.')
    need(all(type(job[key]) is int for key in ['seed', 'chain', 'warmup', 'saved', 'thin']), 'Sampler integer field.')
    need(0 <= job['seed'] <= 2**32 - 1 and 1 <= job['chain'] <= 4, 'Seed/chain domain.')
    need(job['saved'] > 0 and job['warmup'] >= 0 and job['thin'] in {1, 4}, 'Iteration domain.')
    need(not job['save_warmup'] and job['max_depth'] == 12, 'Retain the published sampler options.')
    need(data_digest_matches(job), 'Scientific input hash mismatch for ' + job['id'])
    model.M.validate_data(job['data'], baseline=job['kind'] == 'baseline')
    columns = schema.columns(job)
    need(len(columns) == len(set(columns)), 'Duplicate native columns.')
    return columns


def run(executable, jobfile, job, schema, model, out):
    columns = validate(job, schema, model)
    need(executable.is_file() and os.access(executable, os.X_OK), 'Build the native producer first.')
    need(jobfile.name == 'PLAN.json' or jobfile.name in {f'omega_{i}.json' for i in range(1, 17)}, 'Native job filename is PLAN.json or omega_1..16.json.')
    cap = 1048576 if jobfile.name == 'PLAN.json' else 524288
    need(jobfile.stat().st_size <= cap, 'Native input file exceeds its size limit.')
    # One invocation per fresh output directory; never overwrite an old result.
    need(not any(out.iterdir()), 'Choose an empty output directory.')
    pending, parts = [], []
    rows = 0
    counters = {'divergences': 0, 'depth_hits': 0}
    chunk_rows = 128 if job['kind'] == 'baseline' else 512

    def flush():
        if not pending:
            return
        raw = b''.join(struct.pack('<' + 'd' * len(columns), *row) for row in pending)
        index = len(parts)
        header = dict(format='A1_F64LE_V1', dtype='<f8', transaction_id=job['id'], columns=columns,
                      kind=job['kind'], chain=job['chain'], part=index, start=rows - len(pending),
                      rows=len(pending), data_sha256=job['data_sha256'], payload_sha256=hashlib.sha256(raw).hexdigest())
        hb = encode(header)
        name = job['id'] + f'_p{index}.bin'
        (out / name).write_bytes(b'A1F64V1\n' + struct.pack('<I', len(hb)) + hb + raw)
        parts.append({'path': name, 'rows': len(pending), 'sha256': sha256(out / name)})
        pending.clear()

    def onrow(row):
        nonlocal rows
        need(all(math.isfinite(x) for x in row), 'Nonfinite sample.')
        need(0 <= row[1] <= 1 and row[2] > 0, 'Sampler numeric domain.')
        need(row[3] == int(row[3]) and 0 <= row[3] <= 12 and row[4] == int(row[4]) and row[4] >= 0 and row[5] in (0, 1), 'Sampler integer domain.')
        counters['divergences'] += int(row[5])
        counters['depth_hits'] += int(row[3] >= 12)
        if job['warmup'] == 1500:
            need(not counters['divergences'] and not counters['depth_hits'], 'Scientific stop: divergence or maximum tree depth.')
        rows += 1
        pending.append(row)
        if len(pending) == chunk_rows:
            flush()

    decoder = schema.StreamDecoder(job, columns, onrow)
    doc = {'job_id': job['id'], 'kind': job['kind'], 'seed': job['seed'], 'chain': job['chain'],
           'warmup': job['warmup'], 'saved': job['saved'], 'thin': job['thin'],
           'job_file_sha256': sha256(jobfile), 'producer_sha256': sha256(executable),
           'four_chain_diagnostics_recomputed': False}
    (out / 'INPUT_JOB.json').write_bytes(encode(job))
    proc = None
    try:
        with (out / 'sampler.stderr').open('xb') as err:
            proc = subprocess.Popen([str(executable), str(jobfile), job['id']], stdin=subprocess.DEVNULL,
                                    stdout=subprocess.PIPE, stderr=err, cwd=out, start_new_session=True,
                                    env=dict(os.environ, **THREADS))
            while True:
                block = proc.stdout.read(65536)
                if not block:
                    break
                decoder.feed(block)
            need(proc.wait() == 0, 'Native program failed; see sampler.stderr.')
            decoder.finish()
            flush()
        doc.update(status='STREAM_COMPLETE', rows=rows, columns=len(columns), parts=parts, **counters)
        (out / 'RUN_RESULT.json').write_bytes(encode(doc))
        print(json.dumps(doc, indent=2))
    except BaseException as error:
        if proc is not None and proc.poll() is None:
            os.killpg(proc.pid, signal.SIGTERM)
            try:
                proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                os.killpg(proc.pid, signal.SIGKILL)
                proc.wait()
        doc.update(status='INCOMPLETE_OR_FAILED', rows=rows, error=type(error).__name__, parts=parts, **counters)
        (out / 'RUN_RESULT.json').write_bytes(encode(doc))
        raise
    finally:
        if proc is not None and proc.stdout:
            proc.stdout.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--analysis', choices=CHOICES, default='main')
    parser.add_argument('--outer', type=int, choices=range(1, 17), default=1)
    parser.add_argument('--chain', type=int, choices=range(1, 5), default=1)
    parser.add_argument('--jobfile', type=Path, help='Alternative public PLAN.json or omega_N.json.')
    parser.add_argument('--job', help='Explicit job identifier, including interface_conditional for a small fixture.')
    parser.add_argument('--producer', type=Path)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--check', action='store_true', help='Validate selected configuration without sampling.')
    args = parser.parse_args()
    paths = analysis_inputs(args.analysis)
    jobfile = (args.jobfile or next(path for path, outer in paths if outer in (None, args.outer))).resolve()
    document = read(jobfile)
    jobid = args.job or (f'baseline_c{args.chain}' if args.analysis in {'baseline', 'auxiliary'} else f'post_o{args.outer}_c{args.chain}')
    selected = [j for j in document['jobs'] if j['id'] == jobid]
    need(len(selected) == 1, 'Unknown or duplicate job identifier: ' + jobid)
    job = selected[0]
    lib = modules()
    schema = load('public_auxiliary_schema', AUX / 'schema.py') if args.analysis == 'auxiliary' else lib.S
    columns = validate(job, schema, lib.A2)
    target = 'auxiliary' if args.analysis == 'auxiliary' else 'pilot' if args.analysis in {'COPY', 'T0', 'T1-short'} else 'main'
    executable = (args.producer or ROOT / ('local_outputs/native/producer_' + target)).resolve()
    if args.check:
        print(json.dumps({'job': jobid, 'seed': job['seed'], 'warmup': job['warmup'], 'saved': job['saved'],
                          'columns': len(columns), 'producer_available': executable.is_file(), 'sampling_performed': False}, indent=2))
        return
    need(args.output is not None, 'Supply --output with a fresh result directory.')
    run(executable, jobfile, job, schema, lib.A2, output_directory(args.output))


if __name__ == '__main__':
    main()
