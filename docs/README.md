# Building the documentation

From the **repository root** (see main [README.md](../README.md) for installation):

```bash
pip install -e ".[dev]"   # includes sphinx, sphinx-rtd-theme
sphinx-build -b html docs docs/_build
# open docs/_build/index.html
```

The API docs for `progenitors.sed` import those modules; their dependencies are part of the standard install.

Or from inside `docs/`:

```bash
make html
# open _build/html/index.html
```

To use the Read the Docs theme, set in `docs/conf.py`:

```python
html_theme = "sphinx_rtd_theme"
```

and install `sphinx-rtd-theme`.
