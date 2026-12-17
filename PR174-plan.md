# PR #174: plan for the requested changes

## Executive summary

**What I'll do**
1. **Undeprecate** `riu.filter_nonoverlapping_regions` and `riu.architecture`, and drop `PRESETS`. Callers keep `**riu.config[...]`, now running on the fast engine.
2. **One architecture builder.** `riu.architecture` gains `refine=` (a second filter pass) and `coordinates=`. Both `add_arch_to_df` (`rdae` and `devel.beta.hmmer`) call it.
3. **Speed:** a NumPy string join; `rdae`'s per-protein Python loop becomes one vectorised pass.
4. **Proof:** old-vs-new tests for every `riu` call pattern in the code and for the final architecture strings, plus both `add_arch_to_df` run end to end with pyhmmer.
5. **Robson's interval libraries:** opened as a `riu` to-do issue.

**Choices**
- The common rule is **`rdae`'s two-pass rule**: E-value at 0.4 overlap, then score at `overlap_filter`. It is the maintained version (coordinates, per-source columns) used by `malu` and `trsantos`.
- Coordinates stay 1-based inclusive. I won't carry over `rdae`'s off-by-one length.

**Trade-offs**
- `devel.beta.hmmer.add_arch_to_df` changes architecture in **~22% of proteins**. That is the cost of having one rule; **this is the one thing to confirm.**
- `rdae.add_arch_to_df` changes in **~1.6%**: inclusive lengths, and ties now broken the same way every run.
- `select_regions` stays public because `domain2architecture` needs it, but the docs no longer tell callers to switch to it.

**Speed** (measured here on generated hmmscan-like tables)
- `rdae.add_arch_to_df` filtering: **4.5 s → ~0.3 s** projected on 124k rows. Its second pass alone goes 3.3 s → 0.03 s.
- `riu.architecture`: already 3× faster in the PR. Its string join is **6× faster** on 1.25M rows (1.12 s → 0.18 s).

---

## 1. What the reviewer asked, and the answer to each

| # | Request | Action |
|---|---|---|
| 1 | Drop `select_regions(**PRESETS)`. It isn't needed, and it isn't tested everywhere the `riu` filter is used | Remove the `FutureWarning`s, `_REMOVAL`, `PRESETS`, the deprecated changelog fragment and the docs sections. `riu.config` is the only set of presets. Add a test for every call pattern in the code (§3) |
| 2 | Test the filter together with `riu.architecture()`; check the final architecture is the same | Old-vs-new test of `riu.architecture` output on seeded tables, with every preset and overlap mode |
| 3 | Look for speed-ups in `riu.architecture()` | NumPy join (§4). Add its timings to the PR's performance table |
| 4 | Compare with `rdae`'s architecture code in `add_arch_to_df()`, keep one version, update `devel.beta.hmmer` | `riu.architecture(..., refine=, coordinates=)` becomes the only builder. Both `add_arch_to_df` call it (§2) |
| 5 | Robson's interval libraries: add them to the to-do list | Open an issue ("riu: evaluate interval libraries") and add a "Future work" line to `docs/interval/index.md`. **I need the library names from you.** |

## 2. One architecture builder

**Today there are two that disagree:**

| | `rdae.add_arch_to_df` (`devel/alpha/epsoares.py:547`) | `devel.beta.hmmer.add_arch_to_df` (`devel/beta/hmmer.py:277`) |
|---|---|---|
| Pass 1 | `riu.filter_nonoverlapping_regions(**config['hmmer'])`: E-value, 0.4 overlap | `riu.architecture(**config['hmmer'], maximum_overlap=overlap_filter)`: E-value, 0.1 overlap |
| Pass 2 | `_filter_overlaps_by_sequence`: score, `overlap_filter`, a Python loop per protein | none |
| Extras | coordinates column, per-source columns, empty-result warning | none |
| Speed (124k rows) | 4.5 s | 0.18 s |

They produce different architectures for 22–25% of proteins on generated data.

**After the change:**
```python
riu.architecture(h, **riu.config['hmmer'],
                 refine={'criteria': {'score': False}, 'maximum_overlap': overlap_filter},
                 coordinates='pfam_coord')   # optional: HTH[1-120]+TPR[240-300]
```
- `refine=None` (the default) gives exactly today's output, so existing callers are unaffected.
- `rdae._filter_overlaps_by_sequence`, `filter_models_overlaps` and `_arch_with_coordinates` become thin wrappers or are removed, after checking that nothing else uses them. Only `add_arch_to_df` calls them today.
- `devel.beta.hmmer.add_arch_to_df` gains `rdae`'s options (`add_coordinates`, `build_arch_by_source`, `run_hmmscan`) so both functions have the same signature.

**Why the 1.6% difference against `rdae` today:** `rdae`'s second pass measures lengths as `end - start`, which is wrong by one for inclusive HMMER envelope coordinates, and it ranks with an unstable sort, so ties can come out differently from run to run. I'll list a sample of the changed proteins in the PR. If exact reproduction is preferred, a private compatibility flag can do it, but I recommend against carrying the off-by-one into the library.

**Out of scope:** the other `add_arch_to_df` functions (`gian_func`, `rodolfo`, `devel.beta.blast`) look up architectures in a database rather than computing them.

## 3. "Tested across all the code": every `riu` call site

Each call pattern below is run on seeded hmmscan-like tables and compared with the pre-PR implementation, kept in the test file as a reference copy:

| Call site | Pattern |
|---|---|
| `epsoares.py:600, 612, 2045`, `trsantos.py:530` | `filter_nonoverlapping_regions(h, **config['hmmer'])` |
| `gian_func.py:471`, `blast.py:536`, `rodolfo.py:536` | HH-suite columns, `config['hhsuite']`-style |
| `gian_func.py:1464` | `**{**config['archtsv'], 'maximum_overlap': 0.4}` |
| `gian_func.py:3948` | custom `reference/start/end`, `criteria={'region_length': False}` |
| `hmmer.py:290` | `architecture(h, **{**config['hmmer'], 'maximum_overlap': x})` |
| `draw.py`, `sequence/complete.py` | `complement(...)` (already covered in `test_complement.py`) |

**Expected result:** identical output, except the two documented changes (the input index is kept; ties go to the smallest start).

## 4. Speed work

| Target | Change | Measured / projected |
|---|---|---|
| `riu.architecture` join | Replace the per-group `lambda` join with factorize, stable sort, `np.split` and `'+'.join` | 1.12 s → 0.18 s on 1.25M rows (measured, same output) |
| Coordinates string | Build the labels in one list comprehension, then use the same split/join | replaces a `groupby().apply` |
| `rdae` second pass | Use `select_regions(criteria={'score': False}, overlap=overlap_filter, nested=False)` instead of the per-protein loop | 3.3 s → 0.03 s on 124k rows (measured) |
| `rdae.add_arch_to_df` overall | Both of the above | 4.5 s → ~0.3 s on 124k rows (projected; to be measured) |
| Selection loop | No change: one whole-table pass per kept region of the busiest protein, already 8× faster | |

No new dependencies (no numba or Cython).

## 5. No crashes, no errors

- Full suite: `PYTHONPATH=lib pytest test -q --ignore=test/clickhouse`, plus doctests in `lib/rotifer/interval`.
- **Install pyhmmer** and run both `add_arch_to_df` functions end to end on a synthetic HMM, the same approach as #161's `test_search_hmmer.py`. Neither was run for the current PR.
- Edge cases for `riu.architecture` and both `add_arch_to_df`: an empty table, no hits after the E-value or score filters, NaN or text coordinates, single-domain proteins, a protein with 1,000 domains, `inplace=True/False`, `build_arch_by_source`.
- Check (and fix if confirmed): `rdae.add_arch_to_df(run_hmmscan=False, inplace=True)` renames the caller's columns in place. Its docstring also says `add_coordinates` defaults to False, while the signature says True.
- The old-vs-new comparison script is rerun on the generated tables, and the counts are reported in the PR.

## 6. PR housekeeping

- PR description: remove the Deprecated section and the `PRESETS` text. Add the `riu.architecture` and `add_arch_to_df` timings and the 22% / 1.6% result changes. Fix "targets `master`": the base is `release/0.2.0`.
- Changelog fragments: delete `174.deprecated.md`; update `added`, `changed` and `results`.
- Conflicts: #161 also edits `devel/beta/hmmer.py` and `epsoares.py`, but different functions (`pyhmmer_to_df`, `extract_envelope`), so the risk is low.
- Commits, in order: undeprecate → call-site tests → architecture old-vs-new test → join speed-up → `refine`/`coordinates` → both `add_arch_to_df` → docs/changelog.
- Pushing: my work branch is `ccr-ca4660ff-6tnolo`. **Updating the PR needs your OK to push to `refactor/interval`.**

## Open questions for you
1. Is `rdae`'s rule the right common rule, so that `devel.beta.hmmer.add_arch_to_df` changes in ~22% of proteins?
2. Which interval libraries did Robson suggest?
3. May I push to `refactor/interval` when it's done?
