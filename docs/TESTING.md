# Testing WATSON

How the tests are organised, when each kind runs in the life of a change and of a release, and what a new test has to declare.
The commands are in the "Build & Test" section of `AGENTS.md`; this page is the reasoning. It is the same strategy as SHERLOCK's
(`docs/TESTING.md` there), with what is true of this repository.

## The two axes

Every test has a **type**, which says what it checks and decides *when* it runs, and it may have **conditions**, which say what it
needs and decide *where* it can run. They are independent: an `e2e` test can be offline, a `unit` test is never slow.

| Type (marker) | What it checks | Offline | Budget per test | Example here |
|---|---|---|---|---|
| `unit` (the default) | One function or class with its inputs made by the test. | yes | < 1 s | the Bayesian update of the FPP (`TestsBayesianFpp`), the classification of service errors |
| `integration` | Several modules together on small stored data, through their Python interfaces. | yes | < 60 s | the landscape report from stored transits, the field-of-view figure from a synthetic cube, the TRICERATOPS scenarios in processes |
| `e2e` | A whole vetting, from `Watson.vetting(...)` to the report, run to the end. | when the data is stored | minutes (58 to 445 s measured, 1 cpu, shared machine) | `test_vetting_by_files`, `test_vetting_by_params` |
| `smoke` | That what the documents promise exists: the arguments of the documented calls, the package imports, the installed package carries its data. | yes | seconds | `test_docs_smoke.py`, `tools/verify_package.sh` |
| `regression` | A result that was validated once and must not change without a decision (golden numbers). | no (the weights come from Dropbox the first time) | 76 s measured | the WATSON-NET prediction of TIC 25155310 (`test_iatson`) |
| `perf` | Time and scaling of what dominates a run. Runs alone, after the parallel tests: a timing taken next to other workers is noise. | yes | seconds | the figure of the pixels against a subplot per pixel (`test_fov_pixels.py`) |

| Condition (marker) | Meaning |
|---|---|
| `network` | Needs MAST, TRILEGAL or the weights of WATSON-NET (Dropbox). **Skipped, not failed, when the service cannot be reached**, with the reason in the report. |
| `slow` | More than about a minute. Keeps a test out of the fast gates, never out of the release. |

A test with no type marker is a `unit` (`conftest.py` adds it). A test that takes longer than a unit, or builds a pipeline, has to say
`integration` or `e2e`, so that the cost of each stage can be read from the markers. The old `integration` marker of this repository
meant "needs the network"; that is `network` now, and `integration` keeps the meaning of the table.

## The life of a change

| Stage | Runs | Where | Blocks |
|---|---|---|---|
| **While developing** | the tests of what you touch, `pytest path -x` | your machine | nothing |
| **Pull request** | `py311-gha`: everything offline and not slow, in parallel (one file per worker), then the timings alone; and the `package` job: the wheel built and installed in a clean environment | GitHub Actions | the merge |
| **Merge to `main`** | the same, on the merge result | GitHub Actions | the status of `main` |
| **Every night** | `py311-nightly`: the `network` tests, with retries, and the slow ones | GitHub Actions, scheduled | nothing, it reports |
| **Release** (`release.sh VERSION --tests --integration`) | `py311-gha`, then `py311-local` (the network and the slow tests), then `tools/verify_package.sh` on the built package | the machine of the release | the release |
| **After the release** | `tools/verify_release.sh VERSION`: the published version installed from PyPI in a clean container | any machine with Docker | the announcement |

Two rules make the stages worth something:

1. **The gate reports everything that fails, it does not stop at the first.** `-x` is for the loop of one developer.
2. **A skip is not a pass.** The release report lists what was skipped and why (`-ra` is on). A release made with the network tests
   skipped because a service was down says so, and the owner decides.

A third one is a fact of this repository: **until this document, the pull request CI ran no test.** `tox.ini` required `tox-conda`,
the runner has no conda, tox said `ERROR: Cannot locate the conda executable` and the job was green after 20 seconds. Check the
number of tests that a CI run executed, not its colour. `release.sh` still installs `tox-conda` before it runs tox, so the release
builds its environments with conda; the CI builds plain virtualenvs.

## Tests that need the network

MAST (the light curves, the TPFs and the DVR, through `lcbuilder` and `lightkurve`), TRILEGAL (`stev.oapd.inaf.it`, the stellar
population that TRICERATOPS asks for) and the weights of WATSON-NET (`run_iatson` downloads a zip from Dropbox into `~/.watson` the
first time) are shared services. What is done about it:

1. **The pull request gate cannot reach the network.** `py311-gha` deselects `network` and `slow`, and runs with
   `--disable-socket --allow-unix-socket`: a test with no `network` marker that touches a socket fails at once with
   `SocketBlockedError`, instead of hanging in the runner.
2. **Network tests run at night and in the release, and only inform.**
3. **A service error is a skip.** A `network` test that fails with an error of the network or of the service (connection refused,
   timeout, 429, 5xx, `RemoteServiceError`) is reported as skipped with the error (`watson/tests/service_errors.py`, applied in
   `conftest.py`); an assertion or any other error of the code still fails. If MAST or TRILEGAL cannot be reached at all, the test is
   skipped before it starts. **One case is not covered**: `Watson.vetting_field_of_view` catches its own errors and logs them, so a
   dead service shows up as an assertion on an empty directory (`test_fov_plots`), not as an exception that can be classified.
4. **The night retries** (`--reruns 2 --reruns-delay 60`), waits `WATSON_TEST_NETWORK_DELAY` seconds (2; the night sets 5) before each
   test and keeps `~/.lightkurve-cache` between runs.

## What the tests may and may not do

- Work in a temporary directory (`tmp_path`). The vetting tests of `test_watson.py` write `vetting_0/` and `fov/` inside the
  fixtures directory of the repository and delete it afterwards (see the open items).
- Be deterministic: seeded random numbers, no wall-clock thresholds. **Never assert a number of seconds**: it is a statement about the
  machine that runs the test. Compare with the alternative measured in the same process at the same moment (a ratio, as
  `test_fov_pixels.py` does), or check a property that does not depend on the clock: the number of BLAS threads of a worker, the number
  of axes of a figure.
- Ask of the code only what its interface promises. A test that asserts a file that the report used to write goes stale when the report
  changes and nobody notices until a release.
- Not sleep. Waiting between requests to a service is the job of the `network` marker.
- Keep the rule of the pools: every `Pool` of the package starts its workers with `_one_blas_thread_per_worker`, and
  `test_scenario_workers.py` walks the code and fails for a `Pool` without an initializer.

## Where things live

- `watson/tests/`: every test. `test_docs_smoke.py` is the smoke test of the documents; `test_fov_pixels.py` and
  `test_scenario_workers.py` hold the relative `perf` checks and the guard of the pools; `service_errors.py` classifies the errors.
- `conftest.py` (root) defines the rules above, `pytest.ini` the markers, `tox.ini` the stages, `.github/workflows` the CI and the night.
  `watson/tests/conftest.py` sets up the logging (one log file per worker).
- `tools/verify_package.sh` builds the package, installs it in a clean environment and checks it (CI job `package` and a step of
  `release.sh --tests`); `tools/verify_release.sh VERSION` does the same for the published version, from PyPI.

## Open items

- The six `network` tests are all `slow` (58 to 445 s, measured). Three of the four vetting tests were failing for months with the
  network up: they expected `..._summary.pdf`, exactly 33 files and one PNG per single transit, and the landscape report (2.1.0)
  writes none of them. They check the report and the files that it reads now. They only ran in a release by hand, which is why
  nobody saw it: a test that only runs by hand goes stale.
- The vetting tests write into the repository (`watson/tests/TIC25155310_[1,_2]/vetting_0`). They should work in `tmp_path` over a copy
  of the fixtures.
- Make the entrypoint tests offline (they take 1 to 7 minutes and need MAST and TRILEGAL): stored TPFs and a stored TRILEGAL population, so that `test_vetting_by_files` can enter the pull
  request gate and the network ones are a second, nightly check.
- `watson/__init__.py` replaces `requests.Session.request` so that every request in the process runs with `verify=False`. That is
  not a test matter, but a test should pin what it is meant to do.
