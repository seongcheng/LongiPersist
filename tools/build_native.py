"""Build the published native programs from the retained C++ and Stan headers.

Supported build platform: macOS, C++17, CmdStan 2.39.0 with built Stan Math
libraries. Each target is compiled from source. Numerical compiler options
include -ffp-contract=off.
"""
import argparse
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
from public_support import ROOT, SOURCE, THREADS, need, output_directory, sha256
MAIN=SOURCE/"main"; AUX=SOURCE/"auxiliary"; DELTA=SOURCE/"baseline_kernel"; PILOT=SOURCE/"pilot"


def commands(cmdstan, output, target, cxx):
    need(platform.system() == 'Darwin', 'These retained sources use macOS CommonCrypto. Build on macOS.')
    need((cmdstan / 'stan/src/stan/model/model_header.hpp').is_file(), 'Invalid CmdStan source directory.')
    version = (cmdstan / 'makefile').read_text()
    need('2.39.0' in version, 'Use CmdStan 2.39.0, the version of the retained generated headers.')
    math = cmdstan / 'stan/lib/stan_math'
    includes = ['src', 'stan/src', 'stan/lib/rapidjson_1.1.0', 'lib/CLI11-1.9.1', 'stan/lib/stan_math',
                'stan/lib/stan_math/lib/tbb_2020.3/include', 'stan/lib/stan_math/lib/eigen_3.4.0',
                'stan/lib/stan_math/lib/boost_1.87.0', 'stan/lib/stan_math/lib/sundials_6.1.1/include',
                'stan/lib/stan_math/lib/sundials_6.1.1/src/sundials']
    for relative in includes:
        need((cmdstan / relative).is_dir(), 'Missing CmdStan dependency: ' + relative)
    sdk = subprocess.check_output(['xcrun', '--show-sdk-path'], text=True).strip()
    flags = [cxx, '-std=c++17', '-O2', '-ffp-contract=off', '-D_REENTRANT', '-DBOOST_DISABLE_ASSERTS',
             '-Wno-deprecated-declarations', '-Wno-sign-compare', '-Wno-ignored-attributes', '-isysroot', sdk]
    for relative in includes:
        flags += ['-I', str(cmdstan / relative)]
    # The published main program reused the delta099 baseline object. Preserve
    # this exact source pairing; the auxiliary-joint and pilot remain distinct.
    if target == 'main':
        parts = [(1, DELTA / 'translation_unit.cpp'), (2, MAIN / 'translation_unit.cpp')]
    elif target == 'pilot':
        parts = [(1, PILOT / 'pilot_native.cpp'), (2, PILOT / 'pilot_native.cpp')]
    else:
        parts = [(0, AUX / 'translation_unit.cpp'), (1, AUX / 'translation_unit.cpp'), (2, AUX / 'translation_unit.cpp')]
    jobs, objects = [], []
    for part, source in parts:
        obj = output / f'{target}_part{part}.o'
        objects.append(str(obj))
        jobs.append(flags + [f'-DA1_PART={part}', '-c', str(source), '-o', str(obj)])
    tbb = math / 'lib/tbb'
    libs = [math / ('lib/sundials_6.1.1/lib/libsundials_' + n + '.a') for n in ['nvecserial', 'cvodes', 'idas', 'kinsol']]
    libs += [tbb / ('lib' + n + '.dylib') for n in ['tbb', 'tbbmalloc', 'tbbmalloc_proxy']]
    for lib in libs:
        need(lib.is_file(), 'Build the CmdStan dependencies first; missing ' + lib.name)
    executable = output / ('producer_' + target)
    jobs.append(flags + objects + ['-L' + str(tbb), '-Wl,-rpath,' + str(tbb)] + list(map(str, libs)) + ['-o', str(executable)])
    return jobs, executable, parts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cmdstan', type=Path, default=os.environ.get('LONGIPERSIST_CMDSTAN') or os.environ.get('CMDSTAN'))
    parser.add_argument('--target', choices=['main', 'pilot', 'auxiliary'], default='main')
    parser.add_argument('--output', type=Path, default=ROOT / 'local_outputs/native')
    parser.add_argument('--cxx', default=os.environ.get('CXX') or shutil.which('clang++'))
    parser.add_argument('--check', action='store_true', help='Check dependencies and print the recipe without compiling.')
    args = parser.parse_args()
    need(args.cmdstan is not None, 'Supply --cmdstan or LONGIPERSIST_CMDSTAN.')
    need(args.cxx is not None, 'Install a C++17 compiler.')
    cmdstan = args.cmdstan.expanduser().resolve()
    out = output_directory(args.output)
    jobs, exe, parts = commands(cmdstan, out, args.target, args.cxx)
    if args.check:
        print(json.dumps({'target': args.target, 'commands': jobs, 'compilation_performed': False}, indent=2))
        return
    need(not exe.exists(), 'Output executable already exists; choose a fresh output directory.')
    log = out / (args.target + '_build.log')
    with log.open('x') as handle:
        for index, argv in enumerate(jobs, 1):
            print(f'{args.target}: build command {index}/{len(jobs)}', flush=True)
            subprocess.run(argv, cwd=out, stdout=handle, stderr=subprocess.STDOUT, check=True, env=dict(os.environ, **THREADS))
    result = {'target': args.target, 'executable': exe.name, 'sha256': sha256(exe), 'cmdstan': '2.39.0',
              'source_files': [{'part': part, 'path': str(source.relative_to(ROOT)), 'sha256': sha256(source)} for part, source in parts]}
    (out / (args.target + '_build.json')).write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
