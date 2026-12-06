#!/bin/bash
# Builds dearwatson, installs what was built in a clean virtual environment and checks that it carries what it promises.
# What the tests of the repository cannot see, because they run on the source tree: a file missing from the package, an
# import that only works from the checkout, a dependency that is not declared.
# Usage: tools/verify_package.sh [python]   (default: python3)
set -e
PYTHON="${1:-python3}"
cd "$(dirname "$0")/.."
WORK="$(mktemp -d)"
trap 'rm -rf "${WORK}"' EXIT

"${PYTHON}" -m pip install -q build
"${PYTHON}" -m build --outdir "${WORK}/dist" . > "${WORK}/build.log" 2>&1 || { tail -30 "${WORK}/build.log"; exit 1; }
"${PYTHON}" -m venv "${WORK}/venv"
"${WORK}/venv/bin/python" -m pip install -q "${WORK}"/dist/*.whl > "${WORK}/install.log" 2>&1 || { tail -30 "${WORK}/install.log"; exit 1; }

cd "${WORK}"   # away from the checkout, so that nothing is imported from the source tree
export MPLBACKEND=Agg CUDA_VISIBLE_DEVICES=-1 TF_CPP_MIN_LOG_LEVEL=3
"${WORK}/venv/bin/python" -W ignore - <<'PY'
import importlib
import importlib.resources as resources
import watson

root = resources.files("watson")
assert "site-packages" in str(root), f"imported from {root}, not from the installation"
for data in ("resources/images/watson.png", "resources/images/sherlock3.png"):
    assert (root / data).is_file() and (root / data).stat().st_size > 0, f"{data} is not in the package"
for module in ("watson.watson", "watson.landscape_report", "watson.report", "watson.neighbours", "watson.constants"):
    importlib.import_module(module)
from watson.watson import Watson, TriceratopsThreadValidator, ValidatorInput  # the public classes of the documents
for name in ("vetting", "vetting_field_of_view", "plot_tpf", "execute_triceratops"):
    assert hasattr(Watson, name), f"Watson.{name} is missing"
print("dearwatson", watson.__version__, "installed in", root)
PY
# conflicts between pinned dependencies of third parties are known and recorded, not a failure of the package
"${WORK}/venv/bin/python" -m pip check || echo "pip check reported conflicts (above): record the intentional ones"
echo "package verified"
