# Tests

Run them from the repository root:

```console
pip install -e '.[all,test]'
python -m pytest
```

Where tests go, how to write them, the markers and what CI checks:
[docs/contributing/testing.md](../docs/contributing/testing.md). Only tests,
their `_helper` modules and their `data/` belong in this directory;
`test_layout.py` fails the suite otherwise.
