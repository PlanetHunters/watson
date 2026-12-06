import logging
import os
import sys


def _setup_logging():
    log_dir = os.environ.get("PYTEST_LOG_DIR", os.path.dirname(__file__))
    # One file per xdist worker: they all opened the same one for writing and truncated each other's log.
    worker = os.environ.get("PYTEST_XDIST_WORKER")
    log_file = os.path.join(log_dir, f"pytest_output-{worker}.log" if worker else "pytest_output.log")

    fmt = logging.Formatter(
        "%(asctime)s [%(levelname)-8s] %(name)s %(filename)s:%(lineno)d %(message)s",
        datefmt="%H:%M:%S",
    )

    fh = logging.FileHandler(log_file, mode="w")
    fh.setLevel(logging.DEBUG)
    fh.setFormatter(fmt)

    sh = logging.StreamHandler(sys.stderr)
    sh.setLevel(logging.DEBUG)
    sh.setFormatter(fmt)

    root = logging.getLogger()
    root.setLevel(logging.DEBUG)
    root.addHandler(fh)
    root.addHandler(sh)


_setup_logging()


try:
    import pkg_resources  # noqa: F401
except ImportError:
    import warnings
    warnings.warn(
        "pkg_resources is not available. Make sure 'setuptools<71' is installed "
        "in the test environment (tox.ini / CI).",
        RuntimeWarning,
    )
    raise
