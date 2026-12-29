// Package mash provides a prefilter step for plasmid detection.
//
// Searching a large plasmid database (tens of thousands of sequences) with
// BLAST is slow. Mash reduces the candidate set quickly using k-mer sketches:
//
//  1. Also build a mash sketch of the plasmid database (offline, once).
//  2. At query time, mash screen the input contigs against the sketch to get
//     the few plasmids that are plausibly present, ranked by identity.
//  3. Only those candidate plasmids are then searched precisely with BLAST
//     (via a BLAST -seqidlist), so BLAST scans a handful of sequences instead
//     of the whole database.
package mash

import (
	"bufio"
	"cmp"
	"fmt"
	"os"
	"os/exec"
	"regexp"
	"slices"
	"strconv"
	"strings"
)

// accessionRe matches NCBI-style accessions, including two-part forms like
// NZ_CP157204.1. It requires a version suffix and an alphanumeric core.
var accessionRe = regexp.MustCompile(`\b[A-Z]{1,4}_[A-Z0-9]+\.[0-9]+\b|\b[A-Z]{1,4}[0-9]+\.[0-9]+\b`)

// Bin locates the mash executable in PATH.
func Bin() (string, error) {
	p, err := exec.LookPath("mash")
	if err != nil {
		return "", fmt.Errorf("mash not found in PATH. Install Mash (brew install mash) or pass --method blastn to skip the prefilter")
	}
	return p, nil
}

// Quiet suppresses mash progress output on stderr. Set it from the CLI
// (--quiet) so mash's chatter does not clutter the terminal.
var Quiet bool

// WinnerTakesAll passes `-w` to `mash screen` so redundant plasmids sharing
// the same backbone are collapsed before BLAST. Enabled by default.
var WinnerTakesAll = true

// buildScreenArgs builds the argument vector for `mash screen`.
func buildScreenArgs(sketch, query string, threads int, minIdentity float64, winnerTakesAll bool) []string {
	args := []string{"screen"}
	if winnerTakesAll {
		args = append(args, "-w")
	}
	if minIdentity > 0 {
		args = append(args, "-i", strconv.FormatFloat(minIdentity, 'f', -1, 64))
	}
	args = append(args, "-p", strconv.Itoa(threads), sketch, query)
	return args
}

// Candidate is one plasmid that survived the prefilter.
type Candidate struct {
	Accession string
	Identity  float64 // mash identity, 0..1
}

// Screen runs `mash screen` of the query FASTA against a database sketch and
// returns the candidate accession+identity pairs whose mash identity is at
// least minIdentity, ordered by identity descending (deduplicated).
//
// sketch is the path to the database sketch (.msh); query is a FASTA file.
func Screen(sketch, query string, threads int, minIdentity float64) ([]Candidate, error) {
	mash, err := Bin()
	if err != nil {
		return nil, err
	}
	if threads < 1 {
		threads = 1
	}
	if minIdentity <= 0 {
		minIdentity = 0
	}

	args := buildScreenArgs(sketch, query, threads, minIdentity, WinnerTakesAll)
	cmd := exec.Command(mash, args...)
	if !Quiet {
		cmd.Stderr = os.Stderr
	}
	out, err := cmd.Output()
	if err != nil {
		return nil, fmt.Errorf("mash screen failed: %w", err)
	}

	// mash screen output: identity, shared/total, mult, pvalue, queryID, comment
	cands := make(map[string]float64) // accession -> best identity
	sc := bufio.NewScanner(strings.NewReader(string(out)))
	for sc.Scan() {
		line := sc.Text()
		fields := strings.Split(line, "\t")
		if len(fields) < 5 {
			continue
		}
		ident, err := strconv.ParseFloat(fields[0], 64)
		if err != nil {
			continue
		}
		if ident < minIdentity {
			continue
		}
		// fields[4] is the queryID (the accession from the FASTA header).
		acc := extractAccession(fields[4])
		if acc == "" {
			continue
		}
		if prev, ok := cands[acc]; !ok || ident > prev {
			cands[acc] = ident
		}
	}

	// Collect and sort by identity descending.
	sorted := make([]Candidate, 0, len(cands))
	for acc, ident := range cands {
		sorted = append(sorted, Candidate{Accession: acc, Identity: ident})
	}
	slices.SortFunc(sorted, func(a, b Candidate) int {
		return cmp.Compare(b.Identity, a.Identity) // identity descending
	})
	return sorted, nil
}

// WriteSeqIDList writes candidate accessions to a file (one per line) that
// can be passed to BLAST's -seqidlist.
func WriteSeqIDList(path string, cands []Candidate) error {
	f, err := os.Create(path)
	if err != nil {
		return err
	}
	defer f.Close()
	w := bufio.NewWriter(f)
	for _, c := range cands {
		if _, err := w.WriteString(c.Accession + "\n"); err != nil {
			return err
		}
	}
	return w.Flush()
}

// extractAccession pulls the first NCBI accession out of a mash comment like
// "[3 seqs] NC_006625.1 Klebsiella ...". It returns "" if none is found.
func extractAccession(comment string) string {
	m := accessionRe.FindString(comment)
	return m
}
