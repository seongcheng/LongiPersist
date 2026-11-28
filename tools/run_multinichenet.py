"""Run the original MultiNicheNet calculations with public inputs and local outputs.

Use a library restored from the included renv.lock. Startup checks the binary
interface; accept runs the original small fixtures; real reads the ten bundled
GEO samples. Results are written to a new output directory.
"""
import argparse
import csv
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import queue
import shutil
import signal
import subprocess
import tempfile
import threading
import numpy as np
from public_support import ROOT, DATA, THREADS, encode, functions, need, output_directory, read, runtime, sha256

RECOVERY = DATA / 'multinichenet_input'
WINDOW = DATA / 'multinichenet_validation'
MAPPING = DATA / 'gene_mapping/gene_mapping.tsv'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mode', choices=['startup', 'accept', 'real'], default='startup')
    parser.add_argument('--rscript', default=shutil.which('Rscript'))
    parser.add_argument('--rlib', type=Path, help='R library restored from the included renv.lock.')
    parser.add_argument('--geo-root', type=Path, default=runtime.DATA_DIR / 'resources/geo')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    need(args.rscript is not None, 'Rscript is required.')
    out = output_directory(args.output)
    need(not any(out.iterdir()), 'Choose an empty output directory.')
    config = read(ROOT / 'config/MNN_run.json')
    producer = functions(RECOVERY / 'controller.py', ['need', 'sha', 'roles_and_annotations', 'unique_input', 'send_sparse', 'producer', 'csv_bytes'],
                         {'pathlib': __import__('pathlib'), 'json': runtime.json, 'csv': csv, 'gzip': gzip, 'hashlib': hashlib, 'io': io,
                          'BASE': args.geo_root, 'RAW': args.geo_root / 'GSE222556_RAW', 'P': config,
                          'COHORT': DATA / 'cohort/COHORT.json'})
    validation = functions(WINDOW / 'worker_v2.py', ['validate_native'], {'need': need, 'A': config})
    # Verify the two published prior objects before a numerical R run.
    if args.mode != 'startup':
        assets = runtime.DATA_DIR / 'resources/nichenet'
        for name, expected in {'lr_network_human_allInfo_30112033.rds': '83b9b1be94b3271c33e3d1eaa1a8dac2c4b99b159ebcf775d1ee74d8d078b8e9',
                               'ligand_target_matrix_nsga2r_final.rds': '699fce17ff65e2511277359696306bb130aa833bd7f30dd9290ad9efd9dc9c5d'}.items():
            need(sha256(assets / name) == expected, 'Prior resource hash: ' + name)
    messages = queue.Queue()
    stopped = threading.Event()
    writer = None
    process = None
    try:
        with tempfile.TemporaryDirectory(prefix='longipersist_mnn_') as temporary, (out / 'frames.bin').open('w+b') as stream, (out / 'R.stdout').open('xb') as stdout, (out / 'R.stderr').open('xb') as stderr:
            env = dict(os.environ, **THREADS, LP_RUN_ROOT=str(out), LP_GENE_MAPPING=str(MAPPING), LP_OUTPUT_FD=str(stream.fileno()),
                       TMPDIR=temporary, LONGIPERSIST_ROOT=str(ROOT), LONGIPERSIST_DATA_DIR=str(runtime.DATA_DIR),
                       R_DEFAULT_PACKAGES='utils,stats,grDevices,graphics,methods')
            if args.rlib:
                env['R_LIBS_USER'] = str(args.rlib.expanduser().resolve())
            input_file = Path(temporary) / 'input.bin'
            with input_file.open('wb') as incoming:
                if args.mode == 'real':
                    producer.producer(incoming, messages, stopped)
                elif args.mode == 'accept':
                    producer.send_sparse(incoming, {'nr': 3, 'nc': 4, 'nnz': 5}, np.array([0, 2, 3, 5], dtype='<i4'),
                                         np.array([0, 3, 1, 0, 2], dtype='<i4'), np.array([2, 7, 3, 5, 11], dtype='<f8'))
                else:
                    incoming.write(b'LP_STARTUP_REQUEST_v1\n' + bytes(range(256)) * 2)
            env.update(LP_INPUT_PATH=str(input_file), LP_OUTPUT_PATH=str(out / 'frames.bin'))
            process = subprocess.Popen([args.rscript, '--vanilla', str(ROOT / 'tools/multinichenet_public.R'), args.mode],
                                       stdin=subprocess.DEVNULL, stdout=stdout, stderr=stderr,
                                       env=env, cwd=out, start_new_session=True)
            code = process.wait()
            messages_done = []
            while not messages.empty():
                messages_done.append(messages.get_nowait())
            failures = [v for key, v in messages_done if key == 'producer_error']
            need(not failures, 'Input producer: ' + '; '.join(failures))
            need(code == 0, 'R calculation failed; see R.stderr.')
            stream.seek(0)
            frames, payloads, axis = {}, {}, []
            while True:
                header = stream.readline(65537)
                if not header:
                    break
                fields = header.decode().rstrip('\n').split('\t')
                need(len(fields) == 3 and fields[0] == 'LPFILE', 'Output frame header.')
                name, size = fields[1], int(fields[2])
                allowed = {'STARTUP_BINARY.bin'} if args.mode == 'startup' else set(config['native_frames'])
                need(name in allowed and name not in frames and Path(name).name == name and 0 <= size <= 67108864, 'Output frame identity or size.')
                raw = stream.read(size)
                need(len(raw) == size and stream.read(1) == b'\n', 'Truncated output frame.')
                value = gzip.compress(raw, mtime=0) if name.endswith('.csv.gz') else raw
                if args.mode != 'startup':
                    need(len(value) <= config['native_frames'][name]['cap_bytes'], 'Encoded frame size: ' + name)
                (out / name).write_bytes(value)
                frames[name] = {'bytes': len(value), 'sha256': hashlib.sha256(value).hexdigest()}
                if name.endswith('.json'):
                    payloads[name] = json.loads(raw)
                if name == 'axis_results.csv':
                    axis = list(csv.DictReader(io.StringIO(raw.decode())))
            if args.mode == 'startup':
                need(set(frames) == {'STARTUP_BINARY.bin'} and (out / 'STARTUP_BINARY.bin').read_bytes() == (bytes(range(256)) * 2)[::-1], 'Startup binary round trip.')
            else:
                validation.validate_native(frames, payloads, axis, args.mode)
            if args.mode == 'real':
                inputs = [v for key, v in messages_done if key == 'input_done']
                need(len(inputs) == 1 and len(inputs[0]['audit']) == 10, 'Incomplete input audit.')
                (out / 'INPUT_AUDIT.json').write_bytes(encode(inputs[0]['audit']))
                (out / 'cell_selection.csv.gz').write_bytes(gzip.compress(producer.csv_bytes([['barcode', 'sample', 'patient', 'group', 'celltype']] + inputs[0]['cellrows']), mtime=0))
        (out / 'frames.bin').unlink()
        result = {'status': 'PASS', 'mode': args.mode, 'frames': frames, 'scientific_precision': 'UNESTABLISHED'}
        (out / 'RUN_RESULT.json').write_bytes(encode(result))
        print(json.dumps({'status': 'PASS', 'mode': args.mode, 'frames': len(frames)}))
    except BaseException as error:
        stopped.set()
        if process is not None and process.poll() is None:
            os.killpg(process.pid, signal.SIGTERM)
            try:
                process.wait(timeout=5)
            except subprocess.TimeoutExpired:
                os.killpg(process.pid, signal.SIGKILL)
                process.wait()
        (out / 'RUN_RESULT.json').write_bytes(encode({'status': 'FAILED', 'mode': args.mode, 'error': type(error).__name__}))
        raise


if __name__ == '__main__':
    main()
