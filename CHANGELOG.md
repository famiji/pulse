# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [1.1.1] - 2027-01-03

### Added

- Iterative greedy set-cover contig assignment (`unclaimed_bp * breadth^2 * weighted_id`)
  in `internal/plasmid/plasmid.go` with alignment-length-weighted identity and
  shared short-repeat (`< 3 kb`) contig preservation, plus unit tests
  (`TestDetectCompletenessBeatsPartialCointegrate`,
  `TestDetectSharedShortRepeatContigPreserved`).
- `--maxlen` flag (default `2,500,000` bp, `0` = unlimited) to guard against
  misannotated whole chromosomes in uncleaned plasmid databases.

### Fixed

- Multi-volume BLAST database detection (`hasBlastIndex` in
  `internal/database/database.go` now recognizes `.nal`/`.pal`/`.00.nin`/`.00.pin`
  for databases > 4 GB such as PLSDB 2026).

## [1.1.0] - 2027-01-02

### Added

- Pure-Go in-memory Mash `.msh` reader and zero-copy k-mer screener
  (`internal/mash/inmem.go`) supporting both Mash v2.1 (`referenceListOld`) and
  Mash v2.2/2.3 multi-segment (`referenceList`) `.msh` files with exact
  MurmurHash3_x64_128 hashing and winner-takes-all (`-w`) deduplication. Loads
  the `.msh` index once across an entire `--fofn` batch with zero external
  `mash` subprocess overhead.
- Post-filter greedy contig culling (`Options.CullOverlapping`) in
  `internal/plasmid/plasmid.go` with unit test coverage
  (`TestDetectPostFilterCullingABRicate59`).

### Changed

- Skip temp FASTA parsing/rewriting when the input is already an uncompressed
  plain FASTA file.
- Lazily load `nuccore.csv` / `taxonomy.csv` / `biosample.csv` metadata only
  when at least one plasmid is detected.

### Fixed

- Fixed false-negative plasmid culling (equivalent to ABRicate #59): removed
  BLAST `-culling_limit 1` before `--mincov` / `--minbreadth` evaluation and
  replaced it with post-filter greedy contig culling in Go, recovering true
  plasmids previously culled by partial higher-scoring megaplasmid hits while
  eliminating redundant reference duplicates.

## [1.0.1] - 2026-12-29

### Changed

- Enabled `mash screen -w` (winner-takes-all) and `-i` prefiltering by default.

## [1.0.0] - 2026-12-14

### Added

- Initial standalone release of `pulse` for breadth-based bacterial plasmid
  detection against PLSDB.
