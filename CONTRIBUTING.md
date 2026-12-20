# Contributing

Thank you for helping. Contributions in English or Arabic are welcome.

## Reporting a problem or asking for help

Open an issue on GitHub. For a wrong or surprising result, please attach (or link) the file, the options
you used (or the command line), the value you got and the value you expected, and the version
(`afm-surface-analyzer --help` prints it). If the file cannot be shared, a crop or an export as an ASCII
matrix usually reproduces the problem.

## Proposing a change

1. Fork the repository and create a branch.
2. Install in editable mode with the test extras: `pip install -e ".[test]"`.
3. Make the change. Keep the units convention (lateral µm, heights nm) and add or update a test in `tests/`
   whose expected value is known independently (analytic surface, another program, or a published value).
4. Run `pytest`. All tests must pass. The Gwyddion cross-check runs only where Gwyddion is installed.
5. If you change `src/afm_surface_analyzer/core.py`, regenerate the notebook with
   `python notebook/build_notebook.py` and commit both.
6. Open a pull request describing what changed and how it was checked. Add a line to `CHANGELOG.md`.

## New file formats

Readers live in `core.py` (`read_afm` dispatches on extension and magic bytes). A new reader must return an
`AFMData` with heights in nm and pixel steps in µm, record what it inferred in `notes`, and come with a small
sample file (or a round-trip test) whose dimensions and units are known.

## Code of conduct

Everyone taking part is expected to follow the [Code of Conduct](CODE_OF_CONDUCT.md).
