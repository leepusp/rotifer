# Compatibility and deprecation

For contributors who change existing code, and for users who want to know what they can rely on. MUST, SHOULD and MAY are used as defined in the {doc}`policy`.

## What counts as public API

The following are public, and changing them is a compatibility matter:

- Functions and classes importable from `rotifer.*` whose names do not start with an underscore.
- Command line tools in `bin/` and the `rotifer` command, and their options.
- Output file formats and their column names.
- Persistent formats that users keep, such as saved sessions.

Anything with a leading underscore, and anything not importable from a documented module path, is internal and MAY change in any release.

`lib/rotifer/devel/` was never public API. Code there could change or disappear at any time, and the transition away from it is described in {doc}`personal-codebases`. Personal-module functions that are removed and still had users get one release of deprecated alias, as described below.

The rules on this page are decided in {doc}`/adr/0001-compatibility-and-deprecation`.

## Deprecation cycle

Removing or incompatibly changing public API takes three steps.

1. Keep the old behaviour working and emit a `FutureWarning` that names the replacement, the release that removes the old name and its tracking issue.
2. Add a `deprecated` changelog fragment that names the replacement and the removal release (see [Changelog](https://leepusp.github.io/rotifer/contributing/changelog.html)).
3. Remove it in that release, with a `removed` fragment, and close the tracking issue.

Always use `FutureWarning`, which Python shows by default. A `DeprecationWarning` is hidden when the call comes from the user's own modules and pipelines rather than from a script or notebook cell. Set `stacklevel=2` so the warning points at the caller and not at the library.

A renamed function keeps its old name as an alias:

```python
import warnings


def merge_hits(hits):
    """Merge overlapping hits."""
    ...


def mergeHits(*args, **kwargs):
    """Deprecated alias of :func:`merge_hits`."""
    warnings.warn(
        "mergeHits is deprecated and will be removed in ROTIFER 0.4.0; "
        "use merge_hits instead (https://github.com/leepusp/rotifer/issues/NNN).",
        FutureWarning,
        stacklevel=2,
    )
    return merge_hits(*args, **kwargs)
```

The same applies to a module that moves: leave a small module at the old path that imports from the new one and warns when imported. A deprecated command line tool or option keeps working and prints the same message on standard error.

## How long a deprecation lasts

A deprecation is counted from the first published release that contains its warning, not from when the code merged, and warnings name a release, never a date.

- Before 1.0, a deprecated item spends one release deprecated and is removed in the next release. If it is deprecated in 0.3.0, it is still present, with its warning, in 0.3.0 and gone in 0.4.0.
- From 1.0 on, an item is removed no earlier than the first monthly release dated at least six months after the release that introduced its warning.
- PATCH releases never deprecate or remove anything.

The maintainers MAY keep a deprecated item longer only when its removal would break a published pipeline that has no replacement yet, or is blocked by work outside the deprecation. The reason MUST be recorded in the Deprecated section of the release that keeps it, together with the release that will remove it.

Do not remove a deprecated name in the same pull request that deprecates it. The release manager checks before each release that everything due in it is removed (see [Releasing](https://leepusp.github.io/rotifer/contributing/releasing.html)).

## Versioning

Versions have the form MAJOR.MINOR.PATCH. Each monthly release is a MINOR release, MAJOR releases mark roadmap milestones such as 1.0.0 and 2.0.0, and PATCH releases fix bugs and nothing else.

ROTIFER does not follow strict [semantic versioning](https://semver.org): from 1.0, a deprecated item can be removed in a MINOR release once its six months have passed. What users rely on is the warning, which always names the release that removes the item.

A bug fix that changes the numbers a function returns can still break someone's analysis. State it in the pull request and in the release notes, even though it ships in a PATCH release.
