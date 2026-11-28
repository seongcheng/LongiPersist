"""Check public sampling inputs and archived full-chain availability, without fitting."""
import json
from pathlib import Path
import struct
from public_support import AUX, BASE, MAIN, DATA, analysis_inputs, modules, load, need, read
from run_native import validate


def main():
    lib = modules()
    report = {'sampling_performed': False, 'analyses': []}
    for analysis in ['auxiliary', 'baseline', 'main', 'COPY', 'T0', 'T1-short', 'T1-long']:
        available, absent, jobs_seen, numeric_rows = 0, [], 0, 0
        schema = load('public_auxiliary_schema', AUX / 'schema.py') if analysis == 'auxiliary' else lib.S
        for path, outer in analysis_inputs(analysis):
            need(path.is_file(), 'Missing public job configuration: ' + str(path))
            document = read(path)
            jobs = [j for j in document['jobs'] if not j['id'].startswith('interface_')]
            need(len(jobs) == 4, 'Four jobs per scientific input.')
            for job in jobs:
                columns = validate(job, schema, lib.A2)
                jobs_seen += 1
                rows = 128 if job['kind'] == 'baseline' else 512
                for part in range(job['saved'] // rows):
                    file = path.parent / (job['id'] + f'_p{part}.bin')
                    if not file.is_file():
                        absent.append(file.name)
                        continue
                    with file.open('rb') as stream:
                        prefix = stream.read(12)
                        need(prefix[:8] == b'A1F64V1\n', 'Native binary magic.')
                        size = struct.unpack('<I', prefix[8:])[0]
                        need(0 < size <= 131072, 'Native header size.')
                        header = json.loads(stream.read(size))
                    for key, expected in {'columns': columns, 'rows': rows, 'start': part * rows, 'part': part,
                                          'chain': job['chain'], 'kind': job['kind'], 'data_sha256': job['data_sha256']}.items():
                        need(header[key] == expected, file.name + ': ' + key)
                    need(file.stat().st_size == 12 + size + rows * len(columns) * 8, 'Native payload length.')
                    available += 1
                    numeric_rows += rows
        # The short T1 experiment stopped on the sixth state; missing later
        # results are retained as a recorded scientific stop, not manufactured.
        if analysis == 'T1-short':
            expected = {f'post_o{o}_c{c}_p{part}.bin' for o in range(7, 17) for c in range(1, 5) for part in range(2)}
            need(set(absent) == expected, 'Unexpected missing short-T1 draws.')
            diagnostic = read(DATA / 'sensitivity/T1/DIAGNOSTICS_6.json')
            need(diagnostic['diagnostics']['gate_pass'] is False, 'Retain the recorded short-T1 diagnostic failure.')
        else:
            need(not absent, analysis + ': missing archived draws: ' + str(absent[:4]))
        report['analyses'].append({'analysis': analysis, 'jobs': jobs_seen, 'available_parts': available,
                                   'native_rows': numeric_rows, 'recorded_absent_parts': len(absent),
                                   'archived_complete': not absent})
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
