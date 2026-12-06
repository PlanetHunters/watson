#!/bin/bash

set -e

run_tests=false
run_integration=false
git_tag=""
for arg in "$@"; do
  if [[ "${arg}" == "--tests" ]]; then
    run_tests=true
  elif [[ "${arg}" == "--integration" ]]; then
    run_integration=true
  elif [[ -z "${git_tag}" ]]; then
    git_tag="${arg}"
  else
    echo "Unknown argument: ${arg}" >&2
    exit 1
  fi
done
if [[ -z "${git_tag}" ]]; then
  echo "Usage: $0 VERSION [--tests] [--integration]" >&2
  exit 1
fi
if [[ "${run_integration}" == true && "${run_tests}" != true ]]; then
  echo "--integration requires --tests." >&2
  exit 1
fi

CONDA_EXE="${CONDA_EXE:-$(command -v conda || true)}"
if [[ -z "${CONDA_EXE}" ]]; then
  echo "Could not find conda. Set CONDA_EXE before running this script." >&2
  exit 1
fi
CONDA_PYTHON="$(dirname "${CONDA_EXE}")/python"
CONDA_BASE="$(${CONDA_EXE} info --base 2>/dev/null || \
  "${CONDA_PYTHON}" -c 'import json, subprocess, sys; print(json.loads(subprocess.check_output([sys.argv[1], "info", "--json"]))["root_prefix"])' "${CONDA_EXE}")"
export CONDA_EXE
export PATH="${CONDA_BASE}/condabin:${CONDA_BASE}/bin:${PATH}"

if [[ -n "$(git diff --cached --name-only)" || -n "$(git diff --name-only)" ]]; then
  echo "Working tree has tracked changes; clean or commit them before releasing." >&2
  git status --short >&2
  exit 1
fi
git fetch --tags origin
UPSTREAM="$(git rev-parse --abbrev-ref --symbolic-full-name '@{upstream}' 2>/dev/null || true)"
if [[ -n "${UPSTREAM}" ]] && ! git merge-base --is-ancestor "${UPSTREAM}" HEAD; then
  echo "Local branch is behind or diverged from ${UPSTREAM}; refusing to release." >&2
  exit 1
fi

rm -f tests.log
rm -rf dist* .tox .pytest_cache build watson-reqs *egg-info
"${CONDA_EXE}" env remove -n watson-reqs -y 2>/dev/null || true
if [[ "${run_tests}" == true ]]; then
  "${CONDA_BASE}/bin/python" -m pip install -q tox-conda
  # py311-gha: the offline tests of the pull request gate, in parallel, and the timings alone (tox.ini, docs/TESTING.md)
  if "${CONDA_BASE}/bin/python" -m tox -r -e py311-gha > tests.log; then
    tests_results=$(grep "congratulations" tests.log || true)
    if [[ -z "${tests_results}" ]]; then
      echo "Tests failed; release aborted." >&2
      exit 1
    fi
  else
    echo "Tests failed; release aborted." >&2
    exit 1
  fi
  if [[ "${run_integration}" == true ]]; then
    if ! command -v pdfinfo >/dev/null 2>&1; then
      echo "Integration tests require pdfinfo (install poppler-utils)." >&2
      exit 1
    fi
    # py311-local: the tests of MAST and TRILEGAL (network) and the slow ones. A service that cannot be reached skips its
    # tests with the reason in the report (-ra): read the skips before you publish, a skip is not a pass.
    if ! "${CONDA_BASE}/bin/python" -m tox -e py311-local > integration-tests.log; then
      echo "Integration tests failed; release aborted." >&2
      exit 1
    fi
  fi
else
  echo "Skipping tests (use --tests to run them)."
fi

"${CONDA_EXE}" create --override-channels -c conda-forge -n watson-reqs python=3.11 -y
RELEASE_PYTHON="${CONDA_BASE}/envs/watson-reqs/bin/python"
"${RELEASE_PYTHON}" -m pip install -U pip setuptools numpy==2.1.1
if [[ "${run_tests}" == true && -f tools/verify_package.sh ]]; then
  # the built package, installed in a clean virtual environment, must carry its data and import its modules
  if ! bash tools/verify_package.sh "${RELEASE_PYTHON}"; then
    echo "The built package failed its check; release aborted." >&2
    exit 1
  fi
fi
sed -i '6s/.*/version = "'${git_tag}'"/' setup.py
sed -i '1s/.*/__version__ = "'${git_tag}'"/' watson/__init__.py
"${RELEASE_PYTHON}" -m pip install .
"${RELEASE_PYTHON}" -m pip list --format=freeze > requirements.txt
git add setup.py watson/__init__.py requirements.txt
git commit -m "Preparing release ${git_tag}"
git tag "${git_tag}" -m "New release"
git push
git push --tags
set +e
rm -rf watson-reqs dist* .tox .pytest_cache build *egg-info
"${CONDA_EXE}" env remove -n watson-reqs -y 2>/dev/null || true
