# Pulse

Identify which plasmids are present in a bacterial or archaeal [genome assembly](https://en.wikipedia.org/wiki/Genome_assembly).

Pulse BLASTs input contigs against a plasmid database (default [PLSDB](https://ccb-microbe.cs.uni-saarland.de/plsdb2025/)) and reports which plasmids are present, using a strict "breadth" metric so short homologous fragments are not mistaken for real plasmids.

## Features

- **Strict breadth metric** — a contig only counts towards a plasmid if its own self-coverage of that plasmid is `>= --mincov`; the plasmid is only reported if its overall coverage breadth is `>= --minbreadth`. Shared conserved modules (conjugation/replication) are excluded.
- **Fast, two-stage search** — Mash k-mer pre-filter narrows the database to candidate plasmids, then `megablast` aligns precisely against only those. This is far faster than a full PLSDB `blastn` of every contig.
- **Rich output** — per-plasmid host **species**, origin **country** and **ecosystem** are resolved from the PLSDB metadata (nuccore + taxonomy + biosample), alongside length, breadth, identity and topology.
- **Built-in database download** — `pulse --getdb` fetches the PLSDB sequences and metadata for you, from [Figshare](https://figshare.com/) by default or from the [ScienceDB](https://www.scidb.cn/) mirror with `--china`.
- **Plasmid-free control** — genome-only samples (no plasmids) report nothing, so results are interpretable as true plasmid carriage.

## Install

Requires [NCBI BLAST+](https://www.ncbi.nlm.nih.gov/books/NBK569861/) (`blastn`, `makeblastdb`, `blastdbcmd`) and [Mash](https://github.com/marbl/Mash) on your `PATH`. Pulse uses these system tools, it does not bundle them.

```bash
# Build
make pulse            # or: go build -o bin/pulse ./cmd/pulse

# (Optional) install to /usr/local/bin
make install
```

## Get the database

```bash
# From Figshare (default)
pulse --getdb

# From the ScienceDB mirror (faster in mainland China)
pulse --getdb --china

# Behind a proxy
pulse --getdb --proxy http://127.0.0.1:7890

# More parallel fragments for the large 2 GB file
pulse --getdb --segs 5
```

`--getdb` downloads and prepares everything Pulse needs:
`sequences.fasta` (decompressed from `sequences.fasta.bz2` and indexed with
`makeblastdb -parse_seqids`), `sequences.msh` (the Mash sketch), and the
`nuccore.csv` / `taxonomy.csv` / `biosample.csv` metadata.

> **Note on the ScienceDB URL:** the `--china` option reads from the ScienceDB
> mirror base compiled into `internal/plsdb/plsdb.go` (`scienceDBBase`). If you
> maintain a mirror, point that constant at your dataset URL. The Figshare
> source always works out of the box.

## Usage

```bash
pulse -q assembly.fa                     # TSV on stdout
pulse -q assembly.fa > plasmids.tab
pulse --csv -q assembly.fa.gz            # compressed input, CSV output
pulse --jobs 8 --fofn files.txt          # parallel, list of files
```

### Options

```
-check                        Check dependencies are installed
-china                        With --getdb: download from the ScienceDB mirror
-csv                          Output CSV instead of TSV
-datadir string               Databases folder (default "db")
-db string                    Plasmid database (default "plsdb")
-fofn string                  Run on files listed in this file
-force                        With --getdb: redownload files that already exist
-getdb                        Download the plasmid database + metadata, then exit
-jobs int                     Run this many files in parallel (default 1)
-mash-minid float             Min mash identity 0..1 for a candidate (default 0.9)
-mash-sketch string           Path to mash sketch (.msh)
-method string                'mash' (prefilter+megablast) or 'blastn' (default "mash")
-minbreadth float             Min plasmid breadth % to report it (default 70)
-mincov float                 Min contig self-coverage % to count it (default 80)
-minid float                  Minimum DNA %identity (default 80)
-noheader                     Suppress column header row
-proxy string                 HTTP/HTTPS proxy URL for downloads
-quiet                        Quiet mode, no stderr output
-segs int                     Concurrent Range fragments per large download
-threads int                  BLAST+ threads per file (default 1)
-version                      Print version and exit
```

## Output columns

```
#FILE   PLASMID  ACCESSION  HOST  LENGTH  %BREADTH  %IDENTITY  CONTIGS  CONTIG_NAMES  TOPOLOGY  SPECIES  COUNTRY  ECOSYSTEM  DESCRIPTION
```

- `PLASMID` — concise plasmid name (from metadata, else the accession)
- `ACCESSION` — plasmid accession
- `HOST` — host species
- `LENGTH` — plasmid length (bp)
- `%BREADTH` — fraction of the plasmid covered by qualifying contigs
- `%IDENTITY` — best identity among all hits
- `CONTIGS` — number of qualifying contigs
- `CONTIG_NAMES` — names of those contigs, comma-separated, sorted
- `TOPOLOGY` — circular / linear (from metadata)
- `SPECIES` / `COUNTRY` / `ECOSYSTEM` — structured sample metadata (taxonomy + biosample)

## How the breadth metric works

1. Group BLAST hits by plasmid.
2. Within each plasmid, group hits by contig. Compute each contig's self-coverage
   of the plasmid (union of overlapping hit intervals). Discard contigs below
   `--mincov`.
3. Compute breadth = union of the remaining contigs' plasmid-side intervals /
   plasmid length. Only report plasmids at `>= --minbreadth`.

This excludes both short shared fragments (low contig self-coverage) and
near-zero whole-plasmid matches (low breadth), giving high precision.

## License

TBD. The multi-file scientific dataset (PLSDB) is licensed under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) by its authors.
