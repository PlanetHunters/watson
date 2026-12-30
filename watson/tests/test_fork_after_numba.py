import os
import subprocess
import sys

# The parent runs a parallel wotan kernel and then forks a worker that runs it again, as the pixel plots of the vetting do.
SCRIPT = """
import multiprocessing
import numpy as np
import watson
import wotan

def flatten(size):
    time = np.arange(size) * 0.0014
    flux = 1 + np.random.default_rng(0).normal(0, 1e-3, size)
    return len(wotan.flatten(time, flux, method="biweight", window_length=0.5))

flatten(20000)
with multiprocessing.get_context("fork").Pool(1) as pool:
    print(pool.map_async(flatten, [20000]).get(timeout=120))
"""


def test_forked_workers_can_detrend_after_the_parent():
    env = {key: value for key, value in os.environ.items() if key != "NUMBA_THREADING_LAYER"}
    result = subprocess.run([sys.executable, "-c", SCRIPT], capture_output=True, text=True, timeout=600, env=env)
    assert result.returncode == 0, result.stderr[-3000:]
    assert result.stdout.strip().endswith("[20000]")
