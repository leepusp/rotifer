# ADR 0008: Operations defined once, and one `rotifer` command

Status: Proposed

Date: 2026-12-27

Deciders: (filled in on approval)

Issue: #35 (related: #94)

PR: (filled in when opened)

## Context

ROTIFER has no single place that says what it can do. On
`release/0.2.0`:

- `bin/` holds 108 entries: 14 commands ported to `rotifer.cli`, scripts
  in several languages, and placeholders for removed tools. The existing
  `rotifer` command lists them by running each file with `--version`,
  which takes 1.6 s.
- Every ported command describes its options twice, once in the library
  function and once in `argparse` calls, and nothing checks that the two
  agree.
- 35 files still use the older framework, `rotifer.core.cli`, which #94
  removes.
- The app (#158), the pipeline engine (#96) and AI tools will each need
  the same list of operations, options and types. Written by hand, that
  is four more copies.

An *operation* here is one thing ROTIFER does for a user: read a HMMER
report, find gene neighborhoods, align sequences. The project principle
is that each operation is defined once and is then a Python function, a
command, an app action, a pipeline step and an AI tool. ADR 0011
(Decision 14) already says one registry feeds the notebook accessor, the
command line, the app and AI tools. This ADR says what goes in that
registry and how the command line is made from it. ADR 0009 builds
pipelines from the same definition.

**Speed today.** Medians of 15 to 20 runs on a 4-core container, Python
3.13:

| What | Time |
| --- | --- |
| Python starting and doing nothing | 14 ms |
| Test launcher in Python, building help from a saved list of 150 operations | 30–32 ms |
| The same, plus looking for installed plugins | 63 ms |
| Test launcher in Rust, reading the same list (no option parsing) | 1.5 ms |
| `import rotifer` | 87–96 ms |
| `hmmer2table -h` | 91 ms |
| `import pandas`, started from Python / from the Rust launcher | 408 / 391 ms |

So the ROTIFER package itself costs more than Python does, and any
command that works on tables waits about 0.4 s for pandas, whatever
starts it.

## Decision

### The definition

1. **An operation is a typed Python function plus a small label.** The
   label is a decorator that attaches the description and returns the
   function unchanged, so calling it from Python stays an ordinary call:

   ```python
   @operation("features.neighbors", version=1)
   def neighbors(
       features: Features, *, before: int = 3, after: int = 3
   ) -> Neighborhoods:
       """Find the genes around each query."""
   ```

   Names, types, defaults and the help text come from the signature and
   the docstring. They are never written a second time.
2. **What the definition holds.**

   | Field | Source | Meaning |
   | --- | --- | --- |
   | `name` | decorator | `group.verb`, lower case, words joined by hyphens. Public and permanent: it does not follow the module path, so code can move without breaking commands or saved pipelines |
   | `version` | decorator | A whole number, raised when the same input and options can give a different result |
   | parameters, result | signature | See point 3 |
   | summary, option help | docstring | Shown by every surface |
   | `effect` | decorator | `"pure"` (default: the result depends only on the inputs), `"reads"` (also reads a database or the network) or `"changes"` (installs, deletes or overwrites something) |
   | `tools`, `reference_data`, `splittable` | decorator | Used by the engine; defined in ADR 0009 |

3. **Allowed types are few**: `int`, `float`, `str`, `bool`, `Literal`,
   lists of these, a file, and the table kinds of ADR 0011. A table kind
   is an alias such as `Features = Annotated[DataFrame, Kind("features")]`:
   for Python and type checkers it is a plain DataFrame, and the registry
   can still tell `features` from `hits`. Table and file parameters come
   first; options are keyword-only. An operation takes and returns data. It does not
   print, ask questions or read global settings.
4. **A version changes with results.** Raising `version` and adding a
   `results` changelog fragment (ADR 0001, point 8) go together. A test
   keeps the fingerprint of each operation's output on saved example data
   and fails when the output changes and the version does not. Changing a
   default value also raises the version. A new option whose default
   keeps the old behaviour does not.

### The list

5. **The definitions are saved as a data file.** A build step imports the
   modules on an explicit list, reads their labels and writes
   `rotifer/_data/operations.json`. CI regenerates the file and fails if
   it differs. Every surface reads this file, so showing help, completing
   a command or listing AI tools imports neither pandas nor the analysis
   code. The file format carries its own version number.
6. **Surfaces are thin and generated.** Each one turns the file into its
   own form and calls the function:

   | Surface | `features.neighbors` becomes |
   | --- | --- |
   | Python | `neighbors(table, before=5)` |
   | Notebook accessor (ADR 0011) | `table.rotifer.neighbors(before=5)` |
   | Command | `rotifer features neighbors table.tsv --before 5` |
   | Pipeline step (ADR 0009) | operation `features.neighbors`, version 1 |
   | App action (ADR 0013) | a form with the same options |
   | AI tool (ADR 0015) | a tool of the same name with a JSON Schema for its options |

   The app and AI surfaces are settled in their own ADRs; this one only
   promises them the file.

### The command

7. **Grammar: `rotifer <group> <verb>`.** Groups name what the user has:
   `features`, `hits`, `sequences`, `alignment`, `domains`, `table`.
   Management groups are `tools`, `data`, `config` and `session`.
   Management commands use the same definition, normally with effect
   `"changes"`. `rotifer version` and `rotifer run` (ADR 0009) are the
   only commands without a group.
8. **Options follow from types.** The first table or file is the
   positional argument, and standard input when it is missing or `-`. Any
   other table is a named option. `before: int = 3` becomes `--before 3`,
   a `bool` becomes `--name` and `--no-name`, a `Literal` becomes a fixed
   set of choices, and a list becomes a repeatable option. There are no
   hand-written exceptions; if a command reads badly, the function's
   signature is fixed.
9. **Behaviour is the same everywhere.** Results go to standard output,
   messages to standard error. Exit codes: 0 for success, 1 for a
   failure, 2 for wrong usage. `--output` names a file and
   `--output-format` is `tsv` (default), `parquet` or `json`;
   `--input-format` works the same way. Operations with effect
   `"changes"` also get `--dry-run` and `--yes`, and ask before acting only when a person is at the
   terminal; without a terminal and without `--yes` they stop with an
   error.
10. **The front end is Python first.** It uses `argparse` from the
    standard library and reads the saved list. `rotifer <group> <verb>
    -h` must answer within 100 ms on the benchmark machine (#114), and a
    test fails if that path imports pandas or numpy. `import rotifer`
    becomes light as part of #150. A Rust front end replaces it when the
    Python one misses that target, or when a running ROTIFER service
    (ADR 0013) lets commands skip loading pandas. It would read the same
    file, so no command changes.

### Plugins and old names

11. **Plugins are Python packages that ship the same file.** A plugin
    declares an entry point in the group `rotifer.operations`; the entry
    point's name is its prefix. Its operations are called
    `<prefix>.<group>.<verb>` and run as `rotifer <prefix> <group>
    <verb>`. ROTIFER finds and lists them without importing them, and
    imports a plugin only to run it. A plugin cannot use a built-in group
    as its prefix or replace a built-in operation. Installing a plugin
    means trusting its code, so `rotifer version` lists the installed
    plugins with their versions.
12. **The ported commands move, and the old names warn.** They keep
    working with their options and byte-for-byte output for the period
    set by ADR 0001, and print the new command on standard error.

    | Old | New |
    | --- | --- |
    | `hmmer2table`, `blast2table`, `hhsuite2table` | `rotifer hits from-hmmer`, `from-blast`, `from-hhsuite` |
    | `phobius2table` | `rotifer domains from-phobius` |
    | `domain2architecture`, `architecture2table` | `rotifer domains to-architecture`, `from-architecture` |
    | `dom_count`, `dom_per_prot`, `distinct_dom_per_prot` | `rotifer domains count`, `count-per-protein`, `count-distinct` |
    | `acc2pfam`, `acc2profiledb` | `rotifer domains annotate --database pfam`, `--database profiledb` |
    | `aln_order_by_tree` | `rotifer alignment order-by-tree` |
    | `dat2fa` | `rotifer sequences from-dali` |
    | `tdesc` | `rotifer table describe` |
    | `rrsw` | `rotifer data mirror` |

    Renaming an operation later keeps the old name as an alias in the
    list, because saved pipelines contain names.

## Alternatives considered

- **Keep one hand-written module per command** (today's `rotifer.cli`).
  Simple and working, but every new surface adds another copy.
- **Describe operations in YAML or JSON by hand**, as the
  Common Workflow Language does for command-line programs. Right for
  foreign programs; for our own functions it is a second description that
  drifts from the code.
- **A class per operation** (the *Command* pattern of Gamma et al.).
  The pattern turns a request into an object so that it can be stored,
  queued or logged. The saved description already does that, and a class
  would make plain Python calls clumsier.
- **Typer or Cyclopts.** They also build commands from
  signatures, but only commands: the app, pipelines and AI tools would
  still need our list, and it would be one more dependency to isolate.
- **Find operations by importing everything at start.** No file to keep
  in step, but every `-h` would load pandas and all plugins. QIIME 2, the
  closest existing design, shows the risk: a user measured its help for
  one plugin going from 1.1 s to 49.9 s between two releases, and a
  developer put it down to the growing number of plugins and
  dependencies.
- **A Rust front end now**, as #35 asks. It answers help about 30 ms
  sooner, or 60 ms with plugins, and both are already below the 100 ms
  target. It does not make any operation start sooner. It needs a second
  Rust program in the package, which maturin's own guide advises against:
  it suggests a Python entry point instead. This departs from the "Rust
  first" principle and from #35's "Done when", so it needs Vinicius
  Castelli's explicit yes.
- **Do nothing.** The app, engine and AI layer would each start by
  copying the list.

## What the literature says, and where it does not fit

- **One core, many surfaces.** Cockburn's *ports and adapters* pattern
  asks that an application be "equally driven by users, programs,
  automated test or batch scripts" (points 1 and 6). QIIME 2 applies the
  same idea in bioinformatics: plugins register actions with semantic
  types, and the command line, Python and graphical interfaces all use
  them. We do not copy its wrapped file format, because ADR 0011 keeps
  tables plain.
- **A static description.** napari moved to a manifest that says what a
  plugin offers without importing it, for speed and reliability (points 5
  and 11). The cost is a file that can go stale, hence the CI check.
- **Command-line conventions.** Seemann's ten recommendations and the
  Command Line Interface Guidelines agree on standard error for messages,
  meaningful exit codes, help and version switches, and validated
  parameters (point 9). The guidelines prefer options to positional
  arguments; we keep one positional so that commands chain in pipes, as
  they do today. They also ask for a first response within 100 ms, which
  is our target in point 10.
- **AI tools.** The Model Context Protocol describes a tool by a name, a
  description and a JSON Schema for its options, all of which the list
  provides, and its naming rules allow our dotted names. It has no notion
  of a table with a million rows, so tables will have to be passed by
  reference (left to ADR 0015).

## Consequences

- Adding an operation means writing one function with types and a
  docstring. Its command, completion and reference page follow.
- Signatures become public in more places. A careless parameter name is
  now also an option and a tool field, so reviews must look at them.
- Contributors must regenerate the list when they change a signature; CI
  tells them when they forget.
- Functions that print, or that take arbitrary Python objects, cannot be
  operations until they are split.
- Depends on ADR 0011 for table kinds and on #150 for a light import.
  ADR 0011 is scheduled a week later than this one, so either the two are
  approved together or point 3 stays conditional on it.
- New dependencies: none.
- Changelog: `added` for `rotifer`'s new commands, `deprecated` for the
  old names. The current `rotifer` command changes meaning, from a list
  of files to the new front end, which is a `breaking` fragment.
- #94 can remove `rotifer.core.cli` once the 35 files that use it are
  ported or retired. Which `bin/` scripts are ported is not decided here.

## Validation

- For each ported command, the new and the old name give identical tables
  on the recorded examples in `test/data/golden`.
- The saved list matches the code (CI), and every command's `-h` works.
- Start-up time is measured by the benchmark harness (#114) with the
  target of point 10.
- A throwaway test confirmed that one signature is enough to build the
  description, the `argparse` options and an unchanged Python function.

## References

- A. Cockburn, *Hexagonal architecture (ports and adapters)*, 2005.
  [Copy of the text](https://gist.github.com/timabell/4f6b6d222b7742f4784b3b306a0cfd43)
- E. Gamma, R. Helm, R. Johnson, J. Vlissides, *Design Patterns*, 1994
  (*Command*).
- E. Bolyen et al., [Reproducible, interactive, scalable and extensible
  microbiome data science using QIIME
  2](https://pmc.ncbi.nlm.nih.gov/articles/PMC7015180), *Nature
  Biotechnology*, 2019; [user report on start-up
  time](https://forum.qiime2.org/t/q2cli-very-slow-to-display-plugin-information-after-upgrading-to-2023-9/29139)
- T. Seemann, [Ten recommendations for creating usable bioinformatics
  command line software](https://pmc.ncbi.nlm.nih.gov/articles/PMC4076505),
  *GigaScience*, 2013
- [Command Line Interface Guidelines](https://clig.dev/)
- [napari plugin manifest, design notes](https://hackmd.io/@napari-wg-plugin/HkNM6FluK)
- [Python packaging guide: creating and discovering
  plugins](https://packaging.python.org/guides/creating-and-discovering-plugins/)
- [Model Context Protocol, tools](https://modelcontextprotocol.io/specification/2026-07-28/server/tools)
- [maturin guide, "Both binary and
  library?"](https://github.com/PyO3/maturin/blob/main/guide/src/bindings.md)
- M. R. Crusoe et al., [Methods included: standardizing computational
  reuse and portability with the Common Workflow
  Language](https://arxiv.org/abs/2105.07028), *CACM*, 2022
- ADRs 0001 (compatibility), 0007 (Rust), 0009 (pipeline engine) and 0011
  (data models)
