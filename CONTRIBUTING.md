# Contributing to StereoMolGraph

Contributions to the code, tests, documentation, and examples are welcome. Use
[GitHub Issues](https://github.com/maxim-papusha/StereoMolGraph/issues) to report
bugs, ask questions, or discuss larger changes before implementing them.

## Branches and pull requests

- **`dev` is the branch for general development.** Create feature and bug-fix
  branches from the current `dev`, and open pull requests against `dev`.
- **`main` represents the latest PyPI release.** Maintainers bring reviewed
  development changes into `main` when preparing a release. Routine development
  pull requests should target `dev`.

Start from the intended base branch so that a pull request contains only the
changes needed for its purpose. If a fix already exists on another branch,
check whether it is present in `dev` and port only the relevant commits.

### Pull request dependencies

In the PR description, list the PRs that must merge first on a separate line.
For example, the following declaration waits for both #60 and #61. Omit the
line or use `<!-- dependencies: -->` for an independent PR.

```markdown
<!-- dependencies: 60, 61 -->
```

**Pull request dependencies** maintains one GitHub Actions comment on each
open PR and one repository-wide graph in a comment on
[issue #90](https://github.com/maxim-papusha/StereoMolGraph/issues/90).
Each PR comment lists direct prerequisites and dependents. The tracker
highlights PRs with no open prerequisites, including independent drafts.
Arrows run from prerequisites to dependents. Expand the table for full
titles and outstanding prerequisites in merge order.

The workflow never edits PR or issue descriptions.
Edit the declaration in the PR description to change the merge order.

PR events signal a refresh on the default branch. The workflow also runs
daily and on demand, so PRs with merge conflicts or older base branches
can catch up if GitHub skips the event. It updates the same comment when
the graph changes and recreates it if deleted.
The **PR dependencies** commit status stays pending while a prerequisite
is open or in draft. A missing PR, cycle, invalid declaration or prerequisite
closed without merging fails the status. The bot comment explains the error.
Temporary lookup failures are retried twice. If they persist, the refresh
stops before publishing results. The previous comments and statuses remain.

The status is advisory unless a branch rule requires it. Review the declaration
itself, since PR authors can edit it. Check the target branch, CI and review
before merging. The workflow never changes branches or merges PRs.

## Set up a development environment

The package requires Python 3.10 or later. CI currently tests Python 3.10–3.13
on Linux, macOS, and Windows. Python 3.12 is a suitable choice for both code and
documentation work. The commands below use `uv`, as the CI workflows do, and
run from the repository root. Install `uv` first if it is not already available,
for example with `python -m pip install uv`.

Fork the repository on GitHub if needed, then create a branch from upstream
`dev`. Replace `YOUR-USERNAME` with your GitHub username and choose a descriptive
branch name:

```bash
git clone https://github.com/YOUR-USERNAME/StereoMolGraph.git
cd StereoMolGraph
git remote add upstream https://github.com/maxim-papusha/StereoMolGraph.git
git fetch upstream
git switch -c my-change upstream/dev
uv sync --python 3.12 --extra dev
```

If you work directly in the main repository, fetch `origin` and create your
branch from `origin/dev` instead. `uv sync` creates a local virtual environment
and installs the project in editable mode with the development dependencies.
Run tools with `uv run --extra dev` to use that environment.

The runtime dependencies and optional `dev` and `docs` extras are declared in
[pyproject.toml](pyproject.toml). The generated `uv.lock` is currently ignored by
the repository; do not add it as part of an unrelated change.

## Codebase structure

The package uses a `src/` layout. The main entry points are:

| Path | Purpose |
| --- | --- |
| `src/stereomolgraph/graphs/` | `MolGraph`, `StereoMolGraph`, `CondensedReactionGraph`, and `StereoCondensedReactionGraph`. These classes are also exported from `stereomolgraph`. |
| `src/stereomolgraph/stereodescriptors.py` | Atom and bond stereodescriptors, parity, allowed permutations, equality, and hashing. |
| `src/stereomolgraph/algorithms/` | Isomorphism, circular hashing and fingerprints, symmetry calculations, and bond-order assignment. |
| `src/stereomolgraph/rdmol2graph.py`, `src/stereomolgraph/graph2rdmol.py` | Conversion between RDKit molecules and graph objects. |
| `src/stereomolgraph/coords.py`, `src/stereomolgraph/xyz2graph.py` | Geometry handling and construction of graphs from coordinates. |
| `src/stereomolgraph/io/json.py` | Read and write molecular and reaction graphs as JSON. |
| `src/stereomolgraph/experimental/` | Experimental stereoisomer generation and the deprecated JSON handler. |
| `tests/unit/`, `tests/unit/data/` | Unit and regression tests, with molecular and reaction geometry fixtures. |
| `tests/hypothesis/` | Property-based tests using Hypothesis. |
| `examples/`, `docs/tutorial/` | Example and tutorial notebooks. |
| `docs/`, `docs/reference/`, `docs/references.bib` | Sphinx documentation, API reference pages, and the publication bibliography. |
| `.github/workflows/` | Test and PyPI release workflows. |

## Implement and test a change

Follow the conventions of the surrounding code, including type annotations
and docstrings for public interfaces. Keep changes focused, and add a small
regression test for a bug fix. Place tests alongside the related tests in
`tests/unit/`; use `tests/hypothesis/` when property-based testing is useful.

StereoMolGraph describes connectivity and relative stereochemistry. Bond
orders, charges, and electronic states are not part of its core graph identity.
When changing scientific behavior, explain the expected result and test the
relevant invariants. Depending on the change, useful cases include:

- Equality under atom relabeling and insertion-order changes, and consistent
  hashing of equal frozen graphs.
- Equivalent stereodescriptor permutations, parity changes, distinguishable
  stereoisomers, and unspecified stereochemistry.
- Descriptor immutability and graph freezing: graphs must be frozen before
  they can be hashed.
- RDKit or JSON round trips, including stereochemistry and placeholder atoms
  where supported. Follow the existing explicit-hydrogen conventions for
  RDKit conversion.
- Reaction atom mapping, formed and broken bonds, and changes in stereochemistry.

Run the same test selection as CI:

```bash
uv run --extra dev pytest -m "not example"
```

For focused checks, run the relevant file or directory, for example:

```bash
uv run --extra dev pytest tests/unit/test_stereodescriptors.py
uv run --extra dev pytest tests/hypothesis
```

Notebook tests are separate from the CI selection:

```bash
uv run --extra dev pytest -m example
```

The notebook list is maintained in [tests/test_examples.py](tests/test_examples.py).
It does not cover every example or tutorial. Execute any notebook you change
and check its outputs; notebook execution also requires a usable Jupyter Python
kernel in the development environment.

Ruff is included in the `dev` extra. Check the Python files you changed using
the repository's configuration. Replace `FILE` with one or more file paths:

```bash
uv run --extra dev ruff check FILE
uv run --extra dev ruff format --check FILE
```

Use `ruff format` without `--check` to apply formatting to those files. Keep
unrelated formatting changes out of the pull request.

## Documentation and examples

Update the relevant docstrings, API pages, or examples when public behavior
changes. Add a brief entry under `[unreleased]` in
[CHANGELOG.md](CHANGELOG.md) for user-visible changes. Publication references
belong in [docs/references.bib](docs/references.bib); keep corresponding README
citations consistent when updating them.

The documentation uses Sphinx with reStructuredText, MyST, and notebook
support. Use Python 3.11 or later for the declared Sphinx dependency. Install
the `docs` extra, which also supplies the documentation-specific RDKit version
constraint, and build from the repository root:

```bash
uv sync --extra dev --extra docs
uv run --extra dev --extra docs python -m sphinx -b html docs docs/_build/html
```

Open `docs/_build/html/index.html` to inspect the result. The Sphinx
configuration disables notebook execution, so a successful documentation
build does not validate notebook outputs. It also creates `docs/examples`
and `docs/changelog.md` as symbolic links to the repository sources. Edit the
source notebooks and root changelog, and leave generated links and build
output out of commits. On Windows, building the docs requires permission to
create symbolic links.

## Before opening a pull request

1. Confirm that the base is `dev` and the diff contains only the intended change.
2. Describe the problem, the resulting behavior, and any relevant issue or
   scientific reference.
3. Include appropriate regression tests and documentation updates. Report the
   checks you ran and any failures or checks you could not run.
4. Inspect the diff for generated files, notebook output noise, and unrelated
   formatting changes.
5. Push your branch and open the pull request against
   [StereoMolGraph's `dev` branch](https://github.com/maxim-papusha/StereoMolGraph/tree/dev).

For bug reports, provide a minimal reproducer, expected and actual behavior,
and the StereoMolGraph version or commit, Python version, operating system,
and relevant dependency versions, especially RDKit.

## Releases and licensing

Maintainers manage releases from `main`. The
[PyPI workflow](.github/workflows/release_pypi.yaml) is triggered by pushing a
tag matching `v*`; merging into `main` alone does not publish a release. Version
metadata is maintained in `pyproject.toml`. Leave version bumps and release
tags to the release process unless they are part of the agreed change.

StereoMolGraph is distributed under the [MIT license](LICENSE). Contributions
should be compatible with that license.
