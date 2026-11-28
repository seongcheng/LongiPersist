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

def names_for(name,shape):
    if not shape:return [name]
    if len(shape)==1:return [f'{name}.{i+1}' for i in range(shape[0])]
    return [f'{name}.{i+1}.{j+1}' for j in range(shape[1]) for i in range(shape[0])]
