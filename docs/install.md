# Install

ROTIFER needs Python 3.11 or newer. The commands below are written for a Unix
shell such as bash or zsh.

## Choose a setup

Install the library with pip. Use [conda](https://docs.conda.io/) (or mamba)
when you also need the external programs that ROTIFER runs.

```{include} ../README.md
:start-after: "<!-- install-start -->"
:end-before: "<!-- install-end -->"
```

## Check the installation

```bash
python -c "import rotifer; print(rotifer.__file__)"
```

This prints where ROTIFER is installed. With the full toolset, the path is
inside your copy of the repository. The
{doc}`documentation overview <overview>` is a good place to go next.
