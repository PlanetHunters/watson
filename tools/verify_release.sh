#!/bin/bash
# Checks a PUBLISHED dearwatson as a user gets it: installed from PyPI in a clean container, away from any checkout.
# Usage: tools/verify_release.sh VERSION      (needs Docker; takes the version that release.sh just published)
# What it does not cover: a real vetting, which needs MAST and TRILEGAL (run `tox -e py311-local` for that).
set -e
VERSION="${1:?usage: $0 VERSION}"
docker run --rm -e VERSION="${VERSION}" python:3.11-slim bash -c '
  set -e
  apt-get update -qq && apt-get install -y -qq gcc poppler-utils > /dev/null
  python -m venv /venv
  /venv/bin/python -m pip install -q --no-cache-dir "dearwatson==${VERSION}"
  cd /tmp
  MPLBACKEND=Agg CUDA_VISIBLE_DEVICES=-1 TF_CPP_MIN_LOG_LEVEL=3 /venv/bin/python -W ignore - <<PY
import importlib, importlib.resources as resources, watson
assert watson.__version__ == "${VERSION}", watson.__version__
root = resources.files("watson")
assert (root / "resources/images/watson.png").is_file()
for module in ("watson.watson", "watson.landscape_report", "watson.report"):
    importlib.import_module(module)
print("dearwatson", watson.__version__, "ok")
PY
  /venv/bin/python -m pip check || echo "pip check reported conflicts (above)"
'
echo "release ${VERSION} verified"
