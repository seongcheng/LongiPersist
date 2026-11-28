"""Shared file and scientific-module helpers for the public entry points."""
from pathlib import Path
from types import SimpleNamespace
import hashlib
import importlib.util
import json
import os
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT))
import longipersist_runtime as runtime

DATA = runtime.DATA_ROOT
SOURCE = runtime.SOURCE_ROOT
BASE = DATA / 'baseline'
MAIN = DATA / 'main'
AUX = DATA / 'auxiliary'
DELTA = DATA / 'baseline_kernel'
PILOT = DATA / 'pilot'
SCHEME = DATA / 'sensitivity'
T1 = DATA / 't1_long'
SIX = DATA / 't1_long_state6'
A1 = DATA / 'reference_model'
A2DIR = DATA / 'model'
THREADS = {key: '1' for key in ['OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS', 'STAN_NUM_THREADS', 'NUMEXPR_NUM_THREADS']}
os.environ.update(THREADS)


def need(value, message):
    if not value:
        raise ValueError(message)


def sha256(path):
    result = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            result.update(chunk)
    return result.hexdigest()


def read(path):
    return json.loads(verified_bytes(path))


def encode(value):
    return (json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(',', ':'), allow_nan=False) + '\n').encode()


def output_directory(path):
    """Allow fresh work outside the distributed inputs or below local_outputs."""
    path = Path(path).expanduser().resolve()
    if path == ROOT or ROOT in path.parents:
        local = ROOT / 'local_outputs'
        need(path == local or local in path.parents, 'Use local_outputs/ or a directory outside the distribution.')
    need(path != runtime.DATA_DIR and runtime.DATA_DIR not in path.parents, 'Outputs cannot overwrite the data release.')
    path.mkdir(parents=True, exist_ok=True)
    return path


def load(name, path):
    path = Path(path)
    if path.suffix == ".py" and path.is_relative_to(DATA): path = SOURCE / path.relative_to(DATA)
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def functions(path, names, namespace):
    """Import ordinary scientific source and bind explicit calculation inputs."""
    path = Path(path)
    if path.is_relative_to(DATA): path = SOURCE / path.relative_to(DATA)
    module = load('scientific_' + path.parent.name + '_' + path.stem, path)
    missing = set(names) - set(vars(module))
    need(not missing, 'Missing scientific definitions: ' + ', '.join(sorted(missing)))
    vars(module).update(namespace)
    return module


def modules():
    for directory in [SOURCE / 'model', SOURCE / 'reference_model']:
        if str(directory) not in sys.path:
            sys.path.append(str(directory))
    model = load('a2_model', SOURCE / 'model/a2_model.py')
    consumer = load('public_chain_consumer', SOURCE / 'baseline/consumer.py')
    schema = load('public_chain_schema', SOURCE / 'baseline/schema.py')
    diagnostics = load('public_diagnostics', SOURCE / 'main/diagnostics.py')
    return SimpleNamespace(A2=model, C=consumer, S=schema, D=diagnostics)


def analysis_inputs(name):
    if name == 'baseline':
        return [(BASE / 'PLAN.json', None)]
    if name == 'auxiliary':
        return [(AUX / 'PLAN.json', None)]
    if name == 'main':
        return [(MAIN / f'omega_{i}.json', i) for i in range(1, 17)]
    if name in {'COPY', 'T0', 'T1-short'}:
        case = 'T1' if name == 'T1-short' else name
        return [(SCHEME / case / f'omega_{i}.json', i) for i in range(1, 17)]
    if name == 'T1-long':
        return [((SIX if i == 6 else T1) / f'omega_{i}.json', i) for i in range(1, 17)]
    raise ValueError('Unknown analysis: ' + name)

_manifest_cache = None
def reference(path):
    return runtime.reference(path)
def verified_bytes(path):
    global _manifest_cache
    p=Path(path).resolve()
    b=p.read_bytes()
    if p.is_relative_to(runtime.DATA_DIR):
        if _manifest_cache is None:
            manifest=runtime.DATA_DIR/'DATA_MANIFEST.json'
            need(manifest.is_file(), 'Restore the data release with DATA_MANIFEST.json.')
            _manifest_cache={r['path']:r for r in json.loads(manifest.read_text())['files']}
        key=p.relative_to(runtime.DATA_DIR).as_posix()
        need(key in _manifest_cache, 'Input is not in the data manifest: '+key)
        r=_manifest_cache[key]
        need(len(b)==r['bytes'] and hashlib.sha256(b).hexdigest()==r['sha256'], 'Input checksum mismatch: '+key)
    return b
