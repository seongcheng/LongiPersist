"""Scientific calculations and input validation for LongiPersist."""
import math, json, struct, hashlib, io, csv, copy, time
from pathlib import Path
from fractions import Fraction as F
from collections.abc import Mapping
from types import SimpleNamespace
import numpy as np
def need(value, message):
    if not value: raise ValueError(message)
I = SimpleNamespace(need=need)

def validate_native(frames, payloads, axis, mode):
    need(set(frames) == set(A['native_frames']), 'NATIVE_FRAME_COMPLETENESS')
    s = payloads['COMPARISON_SUMMARY.json']
    need(s['status'] == 'ENGINEERING_COMPLETE' and s['mode'] == mode and s['patients'] == 5 and s['samples'] == 10, 'SUMMARY_SCOPE')
    need(s['scientific_precision'] == 'UNESTABLISHED' and s['not_a_treatment_causal_effect'] is True and s['native_score_is_group_level'] is True, 'SCIENCE_STATUS')
    need(payloads['stage_loading.json']['design_rank'] == 6 and payloads['stage_de.json']['contrast_symmetry'] is True, 'PAIRED_GATES')
    need(len(axis) == 2 and {r['contrast'] for r in axis} == {'Post-Pre', 'Pre-Post'}, 'FIXED_AXIS_OUTPUT')
    if mode == 'accept':
        need(len(s['fixture_checks']) >= 7 and s['unique_candidates'] > 1, 'FIXTURE_INCOMPLETE')
        need(len(s['normalization_compatibility']) == 5, 'NORMALIZATION_ACCEPTANCE_INCOMPLETE')
    return s
