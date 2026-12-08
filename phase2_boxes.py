"""Bind the compiled implementation of the unchanged pilot box search."""
import ctypes
from pathlib import Path
import subprocess

import numpy as np

from search import MAX_PERIOD, MIN_PERIOD, PHASE_BINS, WIDTHS


def box_fitter():
    source = Path(__file__).with_suffix(".c")
    binary = source.with_name("_phase2_boxes.so")
    if not binary.exists() or binary.stat().st_mtime < source.stat().st_mtime:
        temp = binary.with_suffix(".part")
        subprocess.run(["cc", "-O3", "-march=native", "-ffp-contract=off", "-shared", "-fPIC",
                        str(source), "-o", str(temp), "-lm"], check=True)
        temp.replace(binary)
    kernel = ctypes.CDLL(str(binary)).phase2_best_box
    vector = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS")
    widths_type = np.ctypeslib.ndpointer(dtype=np.int64, ndim=1, flags="C_CONTIGUOUS")
    kernel.argtypes = [vector, vector, ctypes.c_int, vector, ctypes.c_int, ctypes.c_int,
                       widths_type, ctypes.c_int, ctypes.c_double, vector]
    kernel.restype = None
    widths = np.array(WIDTHS, dtype=np.int64)

    def best_box(time, flux):
        span = np.ptp(time)
        max_period = min(MAX_PERIOD, span/2.5)
        if max_period <= MIN_PERIOD:
            raise ValueError("observation span is too short")
        step = 1/(2*PHASE_BINS*span)
        frequencies = np.append(np.arange(1/max_period, 1/MIN_PERIOD, step), 1/MIN_PERIOD)
        result = np.zeros(4)
        kernel(time, flux, len(time), frequencies, len(frequencies), PHASE_BINS,
               widths, len(widths), flux.sum(), result)
        return tuple(float(x) for x in result) if result[0] else (0., None, None, None)

    return best_box
