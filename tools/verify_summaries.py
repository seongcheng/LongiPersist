"""Recompute the 400-dataset descriptive metrics from archived summaries.

The archive adapter supplies read-only scientific inputs. No fitting,
simulation, chain generation, or diagnostic recomputation is performed.
"""
from pathlib import Path
import argparse
import json
import math
import types
import zipfile
import numpy as np
from public_support import runtime, functions

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = runtime.DATA_DIR / 'simulation/B_SOURCE_DATA_REPRODUCIBILITY.zip'
EVALUATOR = ROOT / 'src/simulation/evaluate.py'


class ArchivePath:
    def __init__(self, archive, name):
        self.archive, self.name = archive, name

    def __truediv__(self, name):
        return ArchivePath(self.archive, self.name + '/' + str(name))

    def exists(self):
        return self.name in self.archive.namelist()


def read(path):
    return json.loads(path.archive.read(path.name))


def compare(actual, expected, where=''):
    if type(actual) is not type(expected):
        return [where + ': type mismatch']
    if isinstance(actual, dict):
        if set(actual) != set(expected):
            return [where + ': keys differ']
        return [item for key in actual for item in compare(actual[key], expected[key], where + '/' + key)]
    if isinstance(actual, list):
        if len(actual) != len(expected):
            return [where + ': length mismatch']
        return [item for i, (a, b) in enumerate(zip(actual, expected)) for item in compare(a, b, where + '/' + str(i))]
    if isinstance(actual, float):
        return [] if actual.hex() == expected.hex() else [where + ': numeric mismatch']
    return [] if actual == expected else [where + ': mismatch']


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='Optional output JSON; defaults to printing the verification status only.')
    args = parser.parse_args()
    with zipfile.ZipFile(ARCHIVE) as archive:
        namespace = {'np': np, 'math': math, 'R': ArchivePath(archive, 'replicates'),
                     'E': types.SimpleNamespace(read=read)}
        evaluator = functions(EVALUATOR, ['mean_mcse', 'prop', 'error_metrics', 'evaluate'], namespace)
        frozen = json.loads(archive.read('frozen/OUTCOME.json'))
        calculated = evaluator.evaluate(frozen['inventory'])
        differences = compare(calculated, frozen['performance'])
    report = {'datasets': 400, 'numpy': np.__version__, 'exact_match': not differences,
              'differences': differences, 'sampling_performed': False}
    if args.output:
        from public_support import output_directory, need
        output_directory(args.output.parent)
        need(not args.output.exists(), 'Output file already exists.')
        args.output.write_text(json.dumps({'verification': report, 'performance': calculated}, indent=2) + '\n')
    print(json.dumps(report, indent=2))
    if differences:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
