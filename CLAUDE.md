# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Commands

```bash
# Install dependencies
mix deps.get

# Compile
mix compile

# Run all tests
mix test

# Run a single test file
mix test test/bio_forge_test.exs

# Run a single test by line number
mix test test/bio_forge_test.exs:42

# Interactive shell with the project loaded
iex -S mix

# Generate docs
mix docs
```

### Mix Tasks (CLI entry points)

```bash
# Batch-fold sequences from a FASTA file via ESMAtlas API → writes .pdb files
mix jobs.esm_fold --fasta-file path/to/seqs.fasta --output-dir path/to/output/

# Extract a representative sequence per protein family using pairwise alignment
# Reads family CSVs (columns: EntryA, SequenceA); appends results to ./data/family_rep.txt
mix protein.family_representative --family-seq-dir path/to/families/

# Compute mean pLDDT for .pdb files; prints average and writes /tmp/scores2.tsv
mix protein.plddt --pdb-path path/to/structure.pdb   # single file
mix protein.plddt --pdb-path path/to/pdb_dir/        # directory of .pdb files
```

## Architecture

BioForge is a bioinformatics toolkit structured around three layers: **IO**, **API clients**, and **algorithms**, exposed as both a library and Mix tasks.

### Library modules (`lib/bio_forge/`)

- **`BioForge.IO.Fasta`** — FASTA file I/O. Records are plain maps `%{id, description, sequence}`. Sequences are uppercased on parse; lines are wrapped at 60 chars on write. Provides `read/1`, `read!/1`, `write/2`, `write!/2`, `stream/1` (lazy, for large files), `parse/1`, `encode/1`.

- **`BioForge.Api.EsmAtlas`** — HTTP client for Meta's ESMAtlas folding API (`api.esmatlas.com`). Accepts sequences up to 400 residues and returns raw PDB strings. Has built-in retry logic (default: 3 retries, 2s delay) and a `fold_many/2` batch mode that sleeps between requests (default: 1s). SSL verification can be disabled per-call via `verify_ssl: false` for known API cert issues.

- **`BioForge.SequenceSimilarity.NeedlmanWunsch`** — Pure-Elixir Needleman-Wunsch global sequence aligner. Builds a DP matrix (`%{{i,j} => {score, direction}}`), traces back, and returns `%{aligned_a, aligned_b, score, identity, matches, mismatches, gaps}`. Scores are configurable (match/mismatch/gap penalties).

- **`BioForge.Structure.PLDDT`** — Parses pLDDT confidence scores from PDB B-factor columns (cols 61–66). Accepts either a file path or a raw PDB string. Filters to CA atoms (one score per residue). Returns per-residue maps or a single mean float when `aggregate: true`.

### Mix tasks (`lib/mix/tasks/`)

Mix tasks are the primary user-facing interface. They wire the library modules together for batch workflows:

- `jobs/esm_fold.ex` — Reads FASTA → filters sequences ≤400 residues → folds via `EsmAtlas` → writes `.pdb` files, sanitizing `|` in IDs to `_` for filenames.
- `protein/family_representative.ex` — Reads family CSVs using `Explorer.DataFrame`, samples up to 100 sequences per family, computes all pairwise Needleman-Wunsch identities via `Task.async_stream`, and picks the entry with the highest average identity. Appends tab-separated results to `./data/family_rep.txt` and skips already-processed families.
- `protein/plddt.ex` — Wraps `PLDDT.from_pdb/2` for batch scoring, outputs a `file_id`/`plddt` DataFrame as TSV.

### Key dependencies

| Dep | Purpose |
|-----|---------|
| `explorer` | DataFrames for tabular data (protein family CSVs, results) |
| `req` | HTTP client used by `EsmAtlas` |
| `bio_ex` | Elixir bioinformatics primitives (available but not yet widely used internally) |
| `progress_bar` | CLI progress display in Mix tasks |

### Data

The `data/` directory at the project root is used as a working directory by the tasks (e.g., `family_rep.txt` output). It is not managed by the library itself.
