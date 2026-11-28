"""Project paths and portable file references; model hashes are never rewritten."""
from pathlib import Path
import hashlib
import json
import os
import sys

ROOT = Path(__file__).resolve().parent
DATA_DIR = Path(os.environ.get('LONGIPERSIST_DATA_DIR', ROOT.parent / 'LongiPersist_data')).expanduser().resolve()
DATA_ROOT = DATA_DIR / 'analysis'
PROJECT_ROOT = DATA_DIR
SOURCE_ROOT = ROOT / 'src'

def text(value):
    substitutions = {'${DATA_ROOT}': str(DATA_ROOT), '${PROJECT_ROOT}': str(DATA_DIR),
                     '${PACKAGE_ROOT}': str(ROOT), '${SOURCE_ROOT}': str(SOURCE_ROOT),
                     '${PYTHON}': sys.executable}
    for key, val in substitutions.items(): value = value.replace(key, val)
    return value

def portable(value):
    if isinstance(value, dict): return {k: portable(v) for k, v in value.items()}
    if isinstance(value, list): return [portable(v) for v in value]
    if isinstance(value, Path): value = str(value)
    if isinstance(value, str):
        for directory, token in [(DATA_DIR, '${PROJECT_ROOT}'), (ROOT, '${PACKAGE_ROOT}')]:
            value = value.replace(str(directory), token)
    return value

def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1048576), b''): h.update(block)
    return h.hexdigest()

def reference(path):
    p = Path(path).resolve()
    for root, label in [(DATA_DIR, 'data'), (ROOT, 'code')]:
        if p.is_relative_to(root):
            return {'root': label, 'path': p.relative_to(root).as_posix(), 'bytes': p.stat().st_size, 'sha256': sha256(p)}
    return {'name': p.name, 'bytes': p.stat().st_size, 'sha256': sha256(p)}
