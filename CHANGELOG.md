# Changelog

All notable changes to this project are listed here. Format: [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [0.0.1] - 2026-12-11

### Fixed

- Strict mode (`--overlap-threshold 0`) could export overlapping genes. Start/stop codon integration, or input exon/CDS rows outside the mRNA row, put features outside the transcript interval that selection used. Transcript bounds now grow to cover all exon and CDS features, also when codon integration is off. These transcripts get the flag `transcript_bounds_extended_to_features`.
- Overlap math now uses 1-based inclusive coordinates. One shared base is a 1-bp overlap, and reciprocal-overlap ratios use `end - start + 1`.
- IntervalTree queries dropped the last base of each interval. Intervals are now stored as `[start, end + 1)`.
- Non-strict mode (threshold > 0) reported each conflict pair twice. Each pair is now reported once, in a fixed order (chromosome, start, end, ID).
- A second conflict assessment kept the old results and stale `post_selection_overlap` flags. It now replaces them.
- Without IntervalTree, non-strict conflict detection was skipped. A sweep-line fallback now gives the same results.
- The README overlap check gave wrong counts (for example 0 for an output with 3 overlapping gene pairs), because `bedtools intersect -a - -b -` reads stdin twice. The new command counts pairs correctly and stops with an error when a step fails.

### Changed

- Non-strict mode now picks the representative with the same ranking as strict mode (hash group size, protein length, CDS length, transcript span, ID). Before, it took the first largest hash group in file order.
- `example_data/` is now small synthetic data (6 chromosomes, 16 genes, 17 transcripts) with a genome file (`genome.fa`), so the README example runs without other files.
- README: overlap rules for strict and reciprocal modes, the new flag, and the validator and test commands.

### Added

- Regression tests: `gene_curation_pipeline/tests/test_spatial_overlap_regression.py` and `gene_curation_pipeline/tests/test_end_to_end_overlap.py`. Each selector test runs with and without IntervalTree.
- `gene_curation_pipeline/tests/output_validator.py`: checks an output folder without using pipeline code (standard library only).
- `.gitignore`.

## [0.0.0] - 2026-12-11

- First tagged release. Package version set to 0.0.0. `CLAUDE.md` removed.

[0.0.1]: https://github.com/xavierzheng/braker_cleaner/compare/v0.0.0...v0.0.1
[0.0.0]: https://github.com/xavierzheng/braker_cleaner/releases/tag/v0.0.0
