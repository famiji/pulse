// Pulse: identify which plasmids are present in an assembly.
//
// Pulse BLASTs input contigs against a plasmid database (e.g. PLSDB) and
// reports which plasmids are present, using a strict "breadth" metric:
//
//   - A contig only counts towards a plasmid if its own self-coverage of that
//     plasmid is >= --mincov (default 80%). Contigs that merely share a short
//     homologous fragment are excluded.
//   - The breadth of a plasmid is the fraction of the plasmid sequence covered
//     by the union (interval-merged) of all qualifying contig hits, so
//     overlapping regions are never double counted.
//
// Results are sorted by breadth descending.
package main

import (
	"errors"
	"flag"
	"fmt"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"sync"

	"github.com/fmj/pulse/internal/blast"
	"github.com/fmj/pulse/internal/database"
	"github.com/fmj/pulse/internal/fasta"
	"github.com/fmj/pulse/internal/mash"
	"github.com/fmj/pulse/internal/plasmid"
	"github.com/fmj/pulse/internal/plsdb"
	"github.com/fmj/pulse/internal/seqio"
)

// Version of Pulse.
const Version = "1.1.1"

func main() {
	var (
		quiet      bool
		check      bool
		noheader   bool
		csv        bool
		version    bool
		threads    int
		jobs       int
		minid      float64
		mincov     float64
		minbreadth float64
		maxlen     int
		datadir    string
		db         string
		fofn       string
		method     string
		mashSketch string
		mashMin    float64
		mashWinner bool
		getdb      bool
		proxy      string
		segs       int
		getdbForce bool
		china      bool
	)

	flag.BoolVar(&quiet, "quiet", false, "Quiet mode, no stderr output")
	flag.BoolVar(&check, "check", false, "Check dependencies are installed")
	flag.BoolVar(&noheader, "noheader", false, "Suppress column header row")
	flag.BoolVar(&csv, "csv", false, "Output CSV instead of TSV")
	flag.BoolVar(&version, "version", false, "Print version and exit")
	flag.IntVar(&threads, "threads", 1, "Use this many BLAST+ threads per file")
	flag.IntVar(&jobs, "jobs", 1, "Run this many files in parallel (increasing --jobs usually speeds up more than --threads)")
	flag.Float64Var(&minid, "minid", 80, "Minimum DNA %identity")
	flag.Float64Var(&mincov, "mincov", 80, "Minimum contig self-coverage (%) to count it")
	flag.Float64Var(&minbreadth, "minbreadth", 70, "Minimum plasmid breadth (%) to report it")
	flag.IntVar(&maxlen, "maxlen", 2500000, "Maximum reference plasmid length in bp (0 = unlimited; filters misannotated chromosomes in PLSDB)")
	flag.StringVar(&datadir, "datadir", defaultDataDir(), "Databases folder")
	flag.StringVar(&db, "db", "plsdb", "Plasmid database to use (e.g. plsdb)")
	flag.StringVar(&fofn, "fofn", "", "Run on files listed in this file")
	flag.StringVar(&method, "method", "mash", "Search method: 'mash' (prefilter+megablast) or 'blastn' (direct)")
	flag.StringVar(&mashSketch, "mash-sketch", "", "Path to mash sketch (.msh). Defaults to <datadir>/<db>/sequences.msh")
	flag.Float64Var(&mashMin, "mash-minid", 0.9, "Minimum mash identity (0..1) for a plasmid to be a candidate")
	flag.BoolVar(&mashWinner, "mash-winner", true, "Use mash screen -w (winner-takes-all) to collapse redundant plasmid candidates")
	flag.BoolVar(&getdb, "getdb", false, "Download the plasmid database + metadata for the selected --db, then exit")
	flag.StringVar(&proxy, "proxy", "", "HTTP/HTTPS proxy URL to use for downloads (default: HTTP_PROXY/HTTPS_PROXY env)")
	flag.IntVar(&segs, "segs", 0, "Concurrent Range fragments per large download (default: auto)")
	flag.BoolVar(&getdbForce, "force", false, "With --getdb: redownload files that already exist")
	flag.BoolVar(&china, "china", false, "With --getdb: download from the ScienceDB mirror instead of Figshare")
	flag.Usage = printUsage
	flag.Parse()

	if version {
		fmt.Printf("pulse %s\n", Version)
		os.Exit(0)
	}

	// Validate options
	if threads < 1 {
		fmt.Fprintln(os.Stderr, "ERROR: Invalid --threads option, must be 1 or higher")
		os.Exit(1)
	}
	if jobs < 1 {
		fmt.Fprintln(os.Stderr, "ERROR: Invalid --jobs option, must be 1 or higher")
		os.Exit(1)
	}
	if minid <= 0 || minid > 100 {
		fmt.Fprintln(os.Stderr, "ERROR: --minid must be between 1 and 100")
		os.Exit(1)
	}
	if mincov < 0 || mincov > 100 {
		fmt.Fprintln(os.Stderr, "ERROR: --mincov must be between 0 and 100")
		os.Exit(1)
	}
	if minbreadth < 0 || minbreadth > 100 {
		fmt.Fprintln(os.Stderr, "ERROR: --minbreadth must be between 0 and 100")
		os.Exit(1)
	}

	// Handle --getdb: download the plasmid database and metadata, then exit.
	// This must run before the database-presence check below.
	if getdb {
		if _, err := exec.LookPath("makeblastdb"); err != nil {
			fmt.Fprintln(os.Stderr, "ERROR: makeblastdb not found in PATH. Install NCBI BLAST+ and ensure it is on the PATH.")
			os.Exit(1)
		}

		dbDir := filepath.Join(datadir, db)
		if china {
			msg(quiet, fmt.Sprintf("Downloading %s database to %s (from ScienceDB mirror)", db, dbDir))
		} else {
			msg(quiet, fmt.Sprintf("Downloading %s database to %s (from Figshare)", db, dbDir))
		}
		opts := plsdb.Options{
			Dir:   dbDir,
			Proxy: proxy,
			Segs:  segs,
			Force: getdbForce,
			Quiet: quiet,
			China: china,
		}
		if err := plsdb.Download(opts); err != nil {
			if errors.Is(err, plsdb.ErrPartial) {
				msg(quiet, "Some files already existed; use --force to replace them.")
				os.Exit(0)
			}
			fmt.Fprintln(os.Stderr, "ERROR:", err)
			os.Exit(1)
		}
		msg(quiet, "Done. You can now run pulse on your assemblies.")
		os.Exit(0)
	}

	// Handle --check
	if check {
		msg(quiet, "Checking that BLAST+ tools are installed:")
		requireExe(quiet, "blastn", "makeblastdb", "blastdbcmd")
		requireExe(quiet, "gzip", "unzip")
		msg(quiet, "OK.")
		os.Exit(0)
	}

	requireExe(quiet, "gzip", "unzip")

	// Propagate quiet mode to the subprocess wrappers so mash and BLAST+
	// chatter is suppressed alongside the high-level messages.
	mash.Quiet = quiet
	blast.Quiet = quiet

	// Collect input files
	args := flag.Args()
	if fofn != "" {
		data, err := os.ReadFile(fofn)
		if err != nil {
			fmt.Fprintf(os.Stderr, "ERROR: Could not open --fofn '%s'\n", fofn)
			os.Exit(1)
		}
		var files []string
		for _, line := range strings.Split(string(data), "\n") {
			line = strings.TrimSpace(line)
			if line != "" {
				files = append(files, line)
			}
		}
		if len(files) == 0 {
			fmt.Fprintf(os.Stderr, "ERROR: No files found in --fofn '%s'\n", fofn)
			os.Exit(1)
		}
		msg(quiet, "Using files from --fofn and ignoring any provided on the command line.")
		args = files
	}

	if len(args) == 0 {
		printUsage()
		os.Exit(1)
	}

	// Check database exists
	datadirAbs, _ := filepath.Abs(datadir)
	dbPath := filepath.Join(datadirAbs, db, "sequences")
	dbInfo, err := database.GetDBInfo(dbPath)
	if err != nil {
		fmt.Fprintf(os.Stderr, "ERROR: BLAST database not found: %s\n", dbPath)
		os.Exit(1)
	}
	msg(quiet, fmt.Sprintf("Using %s database %s: %d sequences - %s",
		dbInfo.DBType, db, dbInfo.Sequences, dbInfo.Date))

	// Search method selection.
	useMash := false
	switch method {
	case "mash":
		useMash = true
	case "blastn", "megablast":
		// direct search; megablast is the default BLAST task anyway
	default:
		fmt.Fprintf(os.Stderr, "ERROR: --method must be 'mash' or 'blastn', got '%s'\n", method)
		os.Exit(1)
	}

	// Resolve the database sketch path (for the mash prefilter).
	if useMash && mashSketch == "" {
		mashSketch = filepath.Join(datadirAbs, db, "sequences.msh")
	}
	// Load the Mash sketch once in memory for fast pure-Go screening across all
	// input genomes (falls back to external mash binary if unsupported format).
	var screener *mash.Screener
	if useMash {
		mash.WinnerTakesAll = mashWinner
		if _, err := os.Stat(mashSketch); err != nil {
			fmt.Fprintf(os.Stderr, "ERROR: mash sketch not found: %s\n", mashSketch)
			fmt.Fprintf(os.Stderr, "Build it from your plasmid FASTA, e.g.:\n  mash sketch -i -k 21 -s 1000 <plasmids>.fasta -o %s\n", mashSketch)
			os.Exit(1)
		}
		if sc, serr := mash.LoadScreener(mashSketch, uint64(max(0, maxlen))); serr == nil {
			screener = sc
			msg(quiet, fmt.Sprintf("Loaded in-memory mash index %s (%d sketches, %d hashes, k=%d, seed=%d, min identity %.2f)",
				mashSketch, sc.NumSketches(), sc.NumHashes(), sc.KmerSize, sc.HashSeed, mashMin))
		} else {
			msg(quiet, fmt.Sprintf("Prefiltering with external mash sketch %s (min identity %.2f; in-memory loader: %v)", mashSketch, mashMin, serr))
		}
	}

	// Lazily load optional PLSDB-style metadata (nuccore.csv, taxonomy.csv,
	// biosample.csv) only when at least one plasmid is actually detected.
	metaDir := filepath.Dir(dbPath)
	var (
		metaOnce sync.Once
		metaMap  map[string]plasmid.Meta
	)
	getMeta := func() map[string]plasmid.Meta {
		metaOnce.Do(func() {
			metaMap = plasmid.LoadAllMetadata(metaDir)
			if len(metaMap) > 0 {
				msg(quiet, fmt.Sprintf("Loaded metadata for %d plasmids from %s", len(metaMap), metaDir))
			} else {
				msg(quiet, "No nuccore.csv metadata found next to the BLAST database; using sequence titles only.")
			}
		})
		return metaMap
	}

	// Output separator and header
	sep := "\t"
	if csv {
		sep = ","
	}
	if !noheader {
		fmt.Println(strings.Join([]string{"#FILE", "PLASMID", "ACCESSION", "HOST", "LENGTH", "%BREADTH", "%IDENTITY", "CONTIGS", "CONTIG_NAMES", "TOPOLOGY", "SPECIES", "COUNTRY", "ECOSYSTEM", "DESCRIPTION"}, sep))
	}

	// Process files, up to --jobs in parallel, keeping output in input order.
	type fileResult struct {
		lines []string
		err   error
	}
	results := make([]fileResult, len(args))

	// Cap jobs at the number of files to avoid spawning idle workers.
	njobs := min(jobs, len(args))

	var wg sync.WaitGroup
	indexCh := make(chan int)
	for range njobs {
		wg.Go(func() {
			for idx := range indexCh {
				file := args[idx]
				msg(quiet, "Processing:", file)

				if _, err := os.Stat(file); os.IsNotExist(err) {
					results[idx].err = fmt.Errorf("'%s' does not exist, or is unreadable", file)
					continue
				}

				// If the input is already an uncompressed plain FASTA file, pass it
				// directly to mash/blastn without parsing and rewriting a temp copy.
				queryPath := file
				var tmpPath string
				if !isPlainFASTA(file) {
					records, err := seqio.AnyToFASTA(file)
					if err != nil {
						results[idx].err = fmt.Errorf("Failed to convert '%s': %v", file, err)
						continue
					}
					tmpFile, err := os.CreateTemp("", "pulse-*.fasta")
					if err != nil {
						results[idx].err = err
						continue
					}
					tmpPath = tmpFile.Name()
					w := fasta.NewWriter(tmpFile)
					if err := w.WriteAll(records); err != nil {
						tmpFile.Close()
						os.Remove(tmpPath)
						results[idx].err = err
						continue
					}
					tmpFile.Close()
					queryPath = tmpPath
				}
				cleanupTmp := func() {
					if tmpPath != "" {
						os.Remove(tmpPath)
					}
				}

				// Run BLAST. In mash mode, prefilter the database to a small
				// set of candidate plasmids first, then BLAST only those.
				opts := blast.Options{
					DBPath:    dbPath,
					DBType:    dbInfo.DBType,
					MinID:     minid,
					Threads:   threads,
					EValue:    "1E-20",
					CullLimit: 0, // Do not cull before --mincov/--minbreadth (ABRicate #59)
					MaxTarget: 10000,
				}
				if useMash {
					var (
						cands []mash.Candidate
						err   error
					)
					if screener != nil {
						cands, err = screener.ScreenFASTA(queryPath, mashMin, mashWinner)
					} else {
						cands, err = mash.Screen(mashSketch, queryPath, threads, mashMin)
					}
					if err != nil {
						cleanupTmp()
						results[idx].err = fmt.Errorf("mash prefilter failed on '%s': %v", file, err)
						continue
					}
					if len(cands) == 0 {
						cleanupTmp()
						msg(quiet, fmt.Sprintf("No candidates found for %s", file))
						results[idx] = fileResult{lines: nil}
						continue
					}
					seqidFile, err := os.CreateTemp("", "pulse-seqid-*.txt")
					if err != nil {
						cleanupTmp()
						results[idx].err = err
						continue
					}
					if err := mash.WriteSeqIDList(seqidFile.Name(), cands); err != nil {
						seqidFile.Close()
						cleanupTmp()
						results[idx].err = err
						continue
					}
					seqidFile.Close()
					opts.SeqIDList = seqidFile.Name()
				}

				hits, err := blast.Run(queryPath, opts)
				cleanupTmp()
				if useMash {
					os.Remove(opts.SeqIDList)
				}
				if err != nil {
					results[idx].err = fmt.Errorf("BLAST failed on '%s': %v", file, err)
					continue
				}

				lines := formatResults(hits, file, sep, mincov, minbreadth, maxlen, getMeta)
				msg(quiet, fmt.Sprintf("Found %d plasmids in %s", len(lines), file))
				results[idx] = fileResult{lines: lines}

				msg(quiet, "Done.")
			}
		})
	}

	// Feed work and wait for all workers.
	for i := range args {
		indexCh <- i
	}
	close(indexCh)
	wg.Wait()

	// Print results in input order and report any errors.
	exitCode := 0
	for i := range results {
		if results[i].err != nil {
			fmt.Fprintf(os.Stderr, "ERROR: %v\n", results[i].err)
			exitCode = 1
			continue
		}
		for _, line := range results[i].lines {
			fmt.Println(line)
		}
	}
	if exitCode != 0 {
		os.Exit(exitCode)
	}
}

// formatResults aggregates BLAST hits into plasmid detection rows.
func formatResults(hits []blast.Hit, file, sep string, mincov, minbreadth float64, maxlen int, getMeta func() map[string]plasmid.Meta) []string {
	phits := make([]plasmid.Hit, 0, len(hits))
	for _, h := range hits {
		phits = append(phits, plasmid.Hit{
			QSeqID: h.QSeqID,
			QLen:   h.QLen,
			QStart: h.QStart,
			QEnd:   h.QEnd,
			SSeqID: h.SSeqID,
			SLen:   h.SLen,
			SStart: h.SStart,
			SEnd:   h.SEnd,
			PIdent: h.PIdent,
		})
	}

	res, err := plasmid.Detect(phits, plasmid.Options{
		MinCov:          mincov,
		MinBreadth:      minbreadth,
		CullOverlapping: true,
		MaxLen:          maxlen,
	})
	if err != nil {
		fmt.Fprintf(os.Stderr, "ERROR: plasmid detection: %v\n", err)
		return nil
	}
	if len(res) == 0 {
		return nil
	}

	meta := getMeta()
	lines := make([]string, 0, len(res))
	for _, r := range res {
		acc := plasmid.NormalizeAccession(r.Accession)
		name := acc
		host := ""
		species := ""
		country := ""
		ecosystem := ""
		topology := ""
		desc := ""
		if m, ok := meta[acc]; ok {
			desc = m.Description
			name = plasmidName(m)
			topology = m.Topology
			species = m.Species
			country = m.Country
			ecosystem = m.Ecosystem
			// Prefer the structural species from taxonomy; fall back to parsing
			// the description, so HOST stays meaningful even without taxonomy.csv.
			if species != "" {
				host = species
			} else {
				host = plasmid.HostFromDescription(m.Description)
			}
		}
		if desc == "" {
			desc = acc
		}
		fields := []string{
			file,
			name,
			acc,
			host,
			fmt.Sprintf("%d", r.SLen),
			fmt.Sprintf("%.2f", r.Breadth),
			fmt.Sprintf("%.2f", r.BestID),
			fmt.Sprintf("%d", r.Contigs),
			strings.Join(r.ContigNames, ","),
			topology,
			species,
			country,
			ecosystem,
			desc,
		}
		lines = append(lines, strings.Join(fields, sep))
	}
	return lines
}

// plasmidName extracts a concise plasmid name from a nuccore description such
// as "Escherichia coli strain UTME-10 plasmid pUTME-10-5-pCol, complete sequence".
// Returns the "p<...>" plasmid name when present, else the accession.
func plasmidName(m plasmid.Meta) string {
	lower := strings.ToLower(m.Description)
	idx := strings.Index(lower, " plasmid ")
	if idx >= 0 {
		rest := m.Description[idx+len(" plasmid "):]
		// take up to the first comma
		if c := strings.IndexAny(rest, ",;"); c >= 0 {
			rest = rest[:c]
		}
		rest = strings.TrimSpace(rest)
		if rest != "" {
			return rest
		}
	}
	// Some descriptions use "pX, complete sequence" without "plasmid" keyword.
	for _, f := range strings.Fields(m.Description) {
		if strings.HasPrefix(strings.ToLower(f), "p") && len(f) > 1 && !strings.ContainsAny(f, ",.") {
			return f
		}
	}
	return m.Accession
}

func defaultDataDir() string {
	exe, err := os.Executable()
	if err == nil {
		dir := filepath.Join(filepath.Dir(exe), "..", "db")
		if _, err := os.Stat(dir); err == nil {
			return dir
		}
	}
	return "db"
}

func isPlainFASTA(path string) bool {
	f, err := os.Open(path)
	if err != nil {
		return false
	}
	defer f.Close()
	var buf [64]byte
	n, err := f.Read(buf[:])
	if n == 0 {
		return false
	}
	for _, b := range buf[:n] {
		if b == ' ' || b == '\t' || b == '\r' || b == '\n' {
			continue
		}
		return b == '>'
	}
	return false
}

func msg(quiet bool, args ...string) {
	if !quiet {
		fmt.Fprintln(os.Stderr, strings.Join(args, " "))
	}
}

func requireExe(quiet bool, names ...string) {
	for _, name := range names {
		_, err := exec.LookPath(name)
		if err != nil {
			fmt.Fprintf(os.Stderr, "ERROR: Could not find '%s'. Please install it and ensure it is in the PATH.\n", name)
			os.Exit(1)
		}
	}
}

func printUsage() {
	fmt.Fprintf(os.Stderr, "PULSE\n  Identify which plasmids are present in assembled contigs\n")
	fmt.Fprintf(os.Stderr, "USAGE\n")
	fmt.Fprintf(os.Stderr, "  %% pulse [options] <contigs.{fasta,gbk,embl}[.gz] ...> > plasmids.tab\n")
	fmt.Fprintf(os.Stderr, "  %% pulse [options] --fofn fileOfFilenames.txt > plasmids.tab\n")
	fmt.Fprintf(os.Stderr, "  %% pulse --getdb                          # download the plasmid database + metadata (Figshare)\n")
	fmt.Fprintf(os.Stderr, "  %% pulse --getdb --china                 # download from the ScienceDB mirror\n")
	fmt.Fprintf(os.Stderr, "\nTIP\n  For many input files, increasing --jobs (run files in parallel) usually\n  speeds things up more than increasing --threads.\n")
	fmt.Fprintf(os.Stderr, "OPTIONS\n")
	flag.CommandLine.SetOutput(os.Stderr)
	flag.PrintDefaults()
}
