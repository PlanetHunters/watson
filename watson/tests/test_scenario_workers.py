import os

import numpy as np
import pytest

from watson.watson import TriceratopsThreadValidator, Watson


def _workers(*args, **kwargs):
    return Watson._Watson__scenario_workers(*args, **kwargs)


def test_one_scenario_for_every_two_cpus_and_no_more_than_four():
    assert _workers(5, 8, available_memory_gb=100) == 4
    assert _workers(5, 16, available_memory_gb=100) == 4
    assert _workers(5, 4, available_memory_gb=100) == 2
    assert _workers(2, 8, available_memory_gb=100) == 2


def test_one_cpu_or_none_means_one_after_the_other():
    assert _workers(5, 1, available_memory_gb=100) == 1
    assert _workers(5, None, available_memory_gb=100) == 1


def test_the_free_memory_limits_the_scenarios_at_the_same_time():
    assert _workers(5, 8, available_memory_gb=5) == 2
    assert _workers(5, 8, available_memory_gb=1) == 1


def test_scenarios_in_parallel_keep_the_order_and_draw_different_random_numbers(monkeypatch):
    monkeypatch.setattr(Watson, "_Watson__scenario_workers", staticmethod(lambda scenarios, cpus, **kw: 4))
    monkeypatch.setattr(TriceratopsThreadValidator, "validate",
                        staticmethod(lambda scenario_input: (scenario_input, os.getpid(), np.random.rand())))
    np.random.seed(7)  # the parent state every forked process would inherit
    results = Watson._Watson__validate_scenarios([0, 1, 2, 3, 4, 5], 8)
    assert [result[0] for result in results] == [0, 1, 2, 3, 4, 5]
    assert len({result[1] for result in results}) > 1  # more than one process did the work
    assert len({result[2] for result in results}) == 6  # and nobody repeated the random numbers of another


def test_one_worker_validates_in_line(monkeypatch):
    monkeypatch.setattr(Watson, "_Watson__scenario_workers", staticmethod(lambda scenarios, cpus, **kw: 1))
    monkeypatch.setattr(TriceratopsThreadValidator, "validate",
                        staticmethod(lambda scenario_input: (scenario_input, os.getpid())))
    results = Watson._Watson__validate_scenarios([0, 1, 2], 8)
    assert results == [(0, os.getpid()), (1, os.getpid()), (2, os.getpid())]


def test_every_scenario_worker_has_one_blas_thread(monkeypatch):
    threadpoolctl = pytest.importorskip("threadpoolctl")
    monkeypatch.setattr(Watson, "_Watson__scenario_workers", staticmethod(lambda scenarios, cpus, **kw: 3))
    monkeypatch.setattr(TriceratopsThreadValidator, "validate", staticmethod(
        lambda scenario_input: [library["num_threads"] for library in threadpoolctl.threadpool_info()
                                if library["user_api"] == "blas"]))
    results = Watson._Watson__validate_scenarios([0, 1, 2, 3], 8)
    assert results and all(threads and set(threads) == {1} for threads in results)


def test_every_pool_of_watson_has_the_initializer():
    """A new Pool added without it is found here, whatever machine runs the test."""
    import ast
    import pathlib
    root = pathlib.Path(__file__).resolve().parents[1]
    missing = []
    for path in root.rglob("*.py"):
        # tpfplotterSub is a git submodule (TPFPlotter, third party: the CI checks it out, a plain clone does not) and has
        # Python 2 code in it; it is not ours to guard.
        if "tests" in path.parts or "tpfplotterSub" in path.parts:
            continue
        try:
            tree = ast.parse(path.read_text())
        except SyntaxError:
            continue  # not Python 3: it cannot create a Pool that runs
        for node in ast.walk(tree):
            if isinstance(node, ast.Call) and getattr(node.func, "attr", getattr(node.func, "id", None)) == "Pool":
                if not any(keyword.arg == "initializer" for keyword in node.keywords):
                    missing.append(f"{path.relative_to(root)}:{node.lineno}")
    assert not missing, f"Pool without an initializer: {missing}"
