# Contributing to PeptiLine

PeptiLine is maintained at Oregon State University and developed in the open. Bug reports,
feature requests, documentation fixes and code contributions are all welcome, from inside the
group and outside it.

By participating you agree to abide by the [Code of Conduct](CODE_OF_CONDUCT.md).

## Ways to contribute

- **Report a bug.** Open an issue describing what you did, what you expected and what happened.
  For analysis bugs, include the input file shape (columns and a few de-identified rows), the
  module you were in, and the exact error text or screenshot.
- **Request a feature.** Open an issue explaining the analysis you are trying to do. Describing
  the scientific question is more useful than specifying a solution.
- **Improve documentation.** Corrections and clarifications are as valuable as code.
- **Contribute code.** See below.

## Reporting a security issue

Do not open a public issue for a security vulnerability. Use GitHub's private vulnerability
reporting on this repository, or contact the maintainer directly.

## Development setup

```bash
git clone https://github.com/Kuhfeldrf/peptiline
cd peptiline
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python manage.py migrate
python manage.py runserver
```

The project targets Python 3.10, matching the container image. Background tasks (large
transformations and exports) require a running Celery worker and a Redis broker. A Docker-based
setup is provided for a production-style deployment.

## Running the tests

```bash
pip install pytest
python -m pytest -q
```

GitHub Actions (`.github/workflows/tests.yml`) runs the same suite, plus `manage.py check`, on every
push to `main` and every pull request. A pull request should be green before it is reviewed.

Tests live in `tests/` and use `tests/conftest.py` for fixtures. Add a test with any change that
fixes a bug or adds behaviour. A bug fix without a test that fails before it is applied is likely
to regress.

## Pull request process

1. Fork the repository and create a branch from `main`. Use a short descriptive branch name.
2. Keep each pull request to one logical change. Several unrelated fixes in one branch are harder
   to review and harder to revert.
3. Run the test suite before opening the pull request.
4. In the description, state what the change does and why, and link any issue it closes.
5. A maintainer will review it. Expect a first response within **five working days**. If you have
   not heard anything after ten working days, comment on the pull request to bump it.
6. Reviews are about the code, not the contributor. Expect questions and requested changes on
   most pull requests; that is the normal path to merge, not a rejection.
7. Changes that alter analysis output require a note in the pull request explaining the effect on
   previously generated results, so that published figures can be traced to a version.

## Style

- Follow the conventions already in the file you are editing rather than reformatting it.
- Keep functions that compute statistics free of presentation logic, so they can be tested
  directly.
- Avoid adding dependencies for small amounts of functionality. If a new dependency is needed,
  say in the pull request why.

## Scientific correctness

PeptiLine produces figures and statistics that end up in publications. Changes to statistical
tests, normalisation, homology search or annotation logic need more than a passing test suite:
state in the pull request what the change does to results, and where possible include a
before-and-after on a small example dataset.

## Licence

Contributions are accepted under the [MIT Licence](LICENSE), the licence this project is
distributed under. By submitting a pull request you confirm that you have the right to contribute
the code under that licence.
