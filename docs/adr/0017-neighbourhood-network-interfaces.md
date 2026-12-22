# ADR 0017: Neighbourhood network and comparison interfaces

Status: Proposed

Date: 2026-12-22

Deciders: (filled in on approval)

Issue: #198

PR: #201

## Context

ROTIFER has three pieces of code that compare gene neighbourhoods or
turn them into networks:

- `rotifer.devel.alpha.net_functions` builds networks of protein domains,
  finds communities in them and shows them in a viewer. Library code
  should not live in `rotifer.devel` (#150). Several functions also gave
  wrong numbers: `get_relations` derived the type of an edge from the
  order of the rows, and communities were random draws that changed in
  every run.
- `NeighborhoodDF.jaccard` groups neighbourhoods that share protein
  clusters. Its time grows with the square of the number of blocks
  (421 s for 4,000, measured in #166), its communities are random, and
  its result has columns named `vizi`, `vc`, `nei_c` and `ncc`.
- `rotifer.cluster` was meant to do the same comparison, but its only
  class, `cluster_neighbor`, raises `NameError` in every call to
  `build_matrix()`.

Correcting these problems changes how functions are called, what they
return or which numbers they give, so it needs a decision before the
pull requests that do it, #132 and #166, can merge.

## Decision

1. **Two public locations.** The analysis functions live in the new
   package `rotifer.graph`, in `rotifer.graph.network`. The Dash viewer
   lives in `rotifer.view.network`. Analysis code never imports Dash.
2. **The old import path warns.** `rotifer.devel.alpha.net_functions`
   re-exports the functions from their new place and raises a
   `FutureWarning`. Its removal is tracked in #153. The warnings of #132
   were written before ADR 0001 (#194). Once that ADR is accepted, and
   before v0.2.0 is cut, they change to its form: they name 0.3.0, and
   those for the `resolution_parameter` and `community_to_color`
   arguments become a `FutureWarning`.
3. **Calls that gave wrong results fail instead of guessing.**
   `get_relations` requires `gene_pos` and `feature_pos`, the columns
   that hold the position of each gene in its block and of each domain in
   its protein. `clique_jaccard_community` raises `ValueError` when
   `min_jaccard_index` is 0 or less.
4. **Results are reproducible.** The community functions of
   `rotifer.graph.network`, and `jaccard`, take a `seed`, 0 by default,
   and the same seed gives the same result in every run.
   Communities are numbered by size, 0 being the largest.
5. **One way to compare groups.** `rotifer.graph.network.overlap_edges`
   scores how much groups overlap, and `NeighborhoodDF.jaccard` is built
   on it. Its signature is
   `jaccard(column='c80e3', *, min_members=3, min_jaccard=0.3, seed=0)`,
   and it returns `block_id`, `members`, `n_members`, `community` and
   `component`.
6. **The old `jaccard` calls work for one release.** v0.0.1 has this
   method, so in v0.2.0 it still accepts `min_c80e3`, by name or as the
   first argument. A call that gives neither `column` nor `min_members`
   returns the old columns next to the new ones. Both raise a
   `FutureWarning`. They are removed in v0.3.0, tracked in #203.
7. **`rotifer.cluster` is removed.** It never produced a result.
8. **Exceptions to ADR 0001.** That ADR, still proposed, gives every
   public item one release of warning and has no rule for a shorter
   period. This ADR asks for these exceptions:
   - `rotifer.cluster`, which is in v0.0.1, because it never worked;
   - the old calls of `get_relations`, `subgraph_stats` and
     `clique_jaccard_community`. They were never in a published release,
     but functions of `rotifer.devel` that have users also get a warning
     under ADR 0001. The old import path does warn; the old calls do not.

   The new community labels and numbers are changed results, which
   ADR 0001 lets a release change at once.

## What breaks and how to migrate

| Before | After |
| --- | --- |
| `from rotifer.devel.alpha import net_functions` | `from rotifer.graph import network`; for `network_dash` and `convert_to_cytoscape`, `from rotifer.view import network`. The old path works, with a warning |
| `get_relations(df)` | `get_relations(df, gene_pos=..., feature_pos=...)` with the names of the two position columns |
| `table = subgraph_stats(..., return_df=True)` | `result, table = subgraph_stats(..., return_df=True)` |
| Column `Total` in that table | `Not theme`, which is what it held. `Unannotated` is new |
| Community labels `Leiden_<i>` in the `Leidein_2` partition | `LeidenCPM_<i>` |
| `resolution_parameter=` | `cpm_resolution=`. The old name works, with a warning |
| `community_to_color=` | Leave it out: it has no effect. It still works, with a warning |
| `ndf.jaccard(min_c80e3=3)` or `ndf.jaccard(3)` | `ndf.jaccard(min_members=3)`. The old call works until v0.3.0, with a warning |
| Columns `vizi`, `vc`, `nei_c`, `ncc` of `jaccard` | `members`, `n_members`, `community`, `component`. `members` is a sorted tuple, not the text of a set. The old columns are kept until v0.3.0, with a warning |
| `rotifer.cluster` | `NeighborhoodDF.jaccard` or `overlap_edges` |

These functions need the `graph` extra (`pip install 'rotifer[graph]'`),
and the viewer needs `view`.

A call to `get_relations` without the new required arguments, or code
that reads the old `Total` column, stops with an error.

**Results that change without an error.** Other calls still run and can
give different results, so saved networks, communities and p-values
should be computed again:

- `get_relations` counts each relation once per block, which changes
  `edge_count` and the edges that `min_connections` keeps. Its YAML output
  leaves out same-domain relations unless `self_relation=True`.
- `network_annotation` gives `edge_total` as a number of blocks and joins
  mirrored relations into one edge; `split_types=True` keeps one edge per
  type.
- Communities differ from earlier runs, which were random. Code that
  filters by an old community label finds nothing or another community.
- `clique_jaccard_community` lists each pair of cliques once, never pairs
  a clique with itself, and leaves out cliques that overlap no other.
- `subgraph_stats` leaves unannotated nodes out of Fisher's test, with a
  warning, so p-values change when the annotation is incomplete.
- `jaccard` returns blocks in the order of the table, not sorted by
  `block_id`, and groups identical blocks that have no other partner
  instead of leaving them out.

## Alternatives considered

- **Do nothing.** The wrong edge types and random communities would stay,
  and library code would keep depending on `rotifer.devel`.
- **Keep the old network calls for one release too.** `get_relations`
  would keep returning wrong edge types, and `subgraph_stats` would keep
  printing its result and returning only the table.
- **Change `jaccard` at once.** Simpler code, but it breaks scripts
  written for v0.0.1 without notice.
- **Put the functions in `rotifer.genome`.** The network functions work on
  any table of domains or groups, and their dependencies are not needed to
  read genomes.
- **Repair `rotifer.cluster`.** It would be a second implementation of the
  comparison in point 5.

## Consequences

- Easier: one documented place for networks, the same result in every run,
  and comparisons of 20,000 blocks in seconds.
- Harder: scripts that call `get_relations` or `subgraph_stats` need the
  edits in the table now, and those that call `jaccard` before v0.3.0.
- ADR 0011 (#187) plans to replace `NeighborhoodDF` with plain tables and
  functions at 1.0.0. `overlap_edges` already works that way; `jaccard`
  moves with the other methods.
- The changelog fragments of #132 and #166 announce each change.

## Validation

- `get_relations`, `subgraph_stats` and the community functions are tested
  on small tables whose correct result is known.
- `overlap_edges` equals a brute-force computation on sets for every
  metric.
- In a one-off comparison reported in #166, the connected components of
  `jaccard` equal those of the old code on random tables of 1,000 to 4,000
  blocks, apart from the identical blocks described above. There is no
  test for this, because the old code is removed.
- Tests check that the old `jaccard` calls warn and return the new values
  under the old names.
- A test runs the clique communities in separate processes and requires
  the same output.
