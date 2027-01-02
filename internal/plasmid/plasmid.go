// Package plasmid provides plasmid detection from assembled contigs.
//
// The detection is based on BLAST hits of input contigs against a plasmid
// database (e.g. PLSDB). For each plasmid (subject) the hits are aggregated
// with a strict "breadth" metric:
//
//   - A contig only counts towards a plasmid if its own query coverage of
//     that plasmid is >= the minimum coverage threshold (--mincov). Contigs
//     that merely share a short homologous fragment are excluded.
//   - The breadth of a plasmid is the fraction of the plasmid sequence that
//     is covered by the union (interval-merged) of all qualifying contig
//     hits, avoiding double counting of overlapping regions.
package plasmid

import (
	"cmp"
	"fmt"
	"regexp"
	"slices"
	"strings"
)

// NormalizeAccession extracts a bare accession from a BLAST subject ID or
// title. It handles:
//
//	ref|NC_006625.1|              -> NC_006625.1
//	gi|123|ref|NC_006625.1|       -> NC_006625.1
//	NC_006625.1 Klebsiella ...    -> NC_006625.1
//	NC_006625.1                   -> NC_006625.1
func NormalizeAccession(s string) string {
	s = strings.TrimSpace(s)
	// NCBI pipe-format: ref|ACC|, gi|123|ref|ACC|
	if strings.Contains(s, "|") {
		parts := strings.Split(s, "|")
		for _, p := range parts {
			if isAccession(p) {
				return p
			}
		}
	}
	// Take the first whitespace-delimited token.
	if i := strings.IndexAny(s, " \t"); i > 0 {
		s = s[:i]
	}
	// Strip any leading version suffix is NOT desired; accessions keep version.
	return s
}

// accessionRe matches NCBI-style accessions such as NC_006625.1, NZ_CP157204.1,
// CP012907.1, JX000001.1. It requires a version suffix to avoid matching
// arbitrary short tokens.
var accessionRe = regexp.MustCompile(`^[A-Z]{1,4}_?\d+\.\d+$`)

func isAccession(s string) bool {
	return accessionRe.MatchString(s)
}

// Hit is a single BLAST hit of an input contig against a plasmid.
type Hit struct {
	QSeqID string // contig ID
	QLen   int    // contig length
	QStart int    // hit start on the contig (1-based)
	QEnd   int    // hit end on the contig (inclusive)
	SSeqID string // plasmid accession
	SLen   int    // plasmid length
	SStart int    // hit start on the plasmid (1-based)
	SEnd   int    // hit end on the plasmid (inclusive)
	PIdent float64
}

// ContigCoverage returns the fraction of the contig that aligns to the
// plasmid as a percentage. Overlapping hit intervals on the same contig are
// merged first so that the coverage reflects the union, not the sum.
func ContigCoverage(contigLen int, hits []Hit) float64 {
	if contigLen <= 0 {
		return 0
	}
	total := mergedLength(hits, func(h Hit) (int, int) { return h.QStart, h.QEnd })
	return 100.0 * float64(total) / float64(contigLen)
}

// mergedLength returns the total length of the union of intervals [start, end]
// (1-based, inclusive) extracted by ext.
func mergedLength(hits []Hit, ext func(Hit) (int, int)) int {
	type interval struct{ lo, hi int }
	ivs := make([]interval, 0, len(hits))
	for _, h := range hits {
		lo, hi := ext(h)
		if lo > hi {
			lo, hi = hi, lo
		}
		ivs = append(ivs, interval{lo, hi})
	}
	if len(ivs) == 0 {
		return 0
	}
	slices.SortFunc(ivs, func(a, b interval) int { return cmp.Compare(a.lo, b.lo) })

	total := 0
	cur := ivs[0]
	for _, iv := range ivs[1:] {
		if iv.lo <= cur.hi+1 {
			if iv.hi > cur.hi {
				cur.hi = iv.hi
			}
			continue
		}
		total += cur.hi - cur.lo + 1
		cur = iv
	}
	total += cur.hi - cur.lo + 1
	return total
}

// PlasmidResult is the aggregated result for one plasmid.
type PlasmidResult struct {
	Accession   string   // plasmid accession (subject ID)
	SLen        int      // plasmid length
	Breadth     float64  // % of the plasmid covered by qualifying contigs
	BestID      float64  // best %identity among all hits
	Contigs     int      // number of qualifying contigs
	ContigNames []string // names of the qualifying contigs, sorted
	Topology    string   // circular / linear (filled from metadata when available)
	Name        string   // human readable plasmid name
	Host        string   // host organism (from metadata when available)
}

// Options controls plasmid aggregation.
type Options struct {
	MinCov float64 // minimum contig self-coverage (%) to count a contig
	// MinBreadth is the minimum plasmid breadth (%) to report a plasmid.
	// Plasmids that only match short homologous fragments (low overall
	// coverage) are excluded, avoiding false positives from shared
	// conserved regions. 0 means the plasmid is always reported if any
	// qualifying contig exists.
	MinBreadth float64
	// CullOverlapping enables post-filter greedy contig culling: after
	// MinCov and MinBreadth filtering, plasmids are ranked by covered bases
	// descending and each qualifying contig is claimed by at most one
	// plasmid. This replaces BLAST's -culling_limit 1 without suffering from
	// partial higher-scoring hits culling full-length plasmids (ABRicate #59).
	CullOverlapping bool
}

// Detect groups hits by plasmid and computes breadth-based results.
func Detect(hits []Hit, opts Options) ([]PlasmidResult, error) {
	if opts.MinCov <= 0 {
		opts.MinCov = 80
	}
	if opts.MinCov > 100 {
		return nil, fmt.Errorf("mincov must be <= 100, got %v", opts.MinCov)
	}
	if opts.MinBreadth < 0 || opts.MinBreadth > 100 {
		return nil, fmt.Errorf("minbreadth must be between 0 and 100, got %v", opts.MinBreadth)
	}

	// Group hits by plasmid, normalizing the subject ID so that variants of
	// the same accession (e.g. "NC_006625.1" vs a full title) merge together.
	byPlasmid := make(map[string][]Hit)
	for _, h := range hits {
		if h.SLen <= 0 {
			continue
		}
		acc := NormalizeAccession(h.SSeqID)
		if acc == "" {
			acc = h.SSeqID
		}
		byPlasmid[acc] = append(byPlasmid[acc], h)
	}

	type candidate struct {
		res        PlasmidResult
		coveredBP  int
		byContig   map[string][]Hit
	}
	var cands []candidate
	for acc, phits := range byPlasmid {
		// Group hits by contig.
		byContig := make(map[string][]Hit)
		contigLen := make(map[string]int)
		for _, h := range phits {
			byContig[h.QSeqID] = append(byContig[h.QSeqID], h)
			contigLen[h.QSeqID] = h.QLen
		}

		// Keep only contigs whose self-coverage of this plasmid passes the threshold.
		var qualifying []Hit
		qualByContig := make(map[string][]Hit)
		qualContigs := 0
		bestID := 0.0
		var contigNames []string
		for cid, chits := range byContig {
			cov := ContigCoverage(contigLen[cid], chits)
			if cov < opts.MinCov {
				continue
			}
			qualContigs++
			contigNames = append(contigNames, cid)
			qualByContig[cid] = chits
			qualifying = append(qualifying, chits...)
			for _, h := range chits {
				if h.PIdent > bestID {
					bestID = h.PIdent
				}
			}
		}
		slices.Sort(contigNames)

		if len(qualifying) == 0 {
			continue
		}

		// Compute breadth as the union of plasmid-side hit intervals.
		slen := phits[0].SLen
		covBP := mergedLength(qualifying, func(h Hit) (int, int) { return h.SStart, h.SEnd })
		breadth := 100.0 * float64(covBP) / float64(slen)

		// Skip plasmids whose overall coverage is below the breadth floor.
		// Evaluating --mincov and --minbreadth before culling prevents a partial
		// higher-scoring hit (e.g. a megaplasmid sharing a fragment) from culling
		// a true full-length plasmid (ABRicate #59).
		if opts.MinBreadth > 0 && breadth < opts.MinBreadth {
			continue
		}

		cands = append(cands, candidate{
			res: PlasmidResult{
				Accession:   acc,
				SLen:        slen,
				Breadth:     breadth,
				BestID:      bestID,
				Contigs:     qualContigs,
				ContigNames: contigNames,
			},
			coveredBP: covBP,
			byContig:  qualByContig,
		})
	}

	var results []PlasmidResult
	if opts.CullOverlapping {
		// Post-filter greedy contig culling: rank passing plasmids by total covered
		// plasmid bases descending (then breadth, then identity) and assign each
		// qualifying contig to its best-explaining plasmid so redundant reference
		// plasmids sharing the same contigs are not double-reported.
		slices.SortFunc(cands, func(a, b candidate) int {
			if a.coveredBP != b.coveredBP {
				return -cmp.Compare(a.coveredBP, b.coveredBP)
			}
			if a.res.Breadth != b.res.Breadth {
				return -cmp.Compare(a.res.Breadth, b.res.Breadth)
			}
			if a.res.BestID != b.res.BestID {
				return -cmp.Compare(a.res.BestID, b.res.BestID)
			}
			return cmp.Compare(a.res.Accession, b.res.Accession)
		})

		claimed := make(map[string]bool)
		for _, c := range cands {
			var unclaimedHits []Hit
			var unclaimedNames []string
			bestID := 0.0
			for _, cid := range c.res.ContigNames {
				if claimed[cid] {
					continue
				}
				unclaimedNames = append(unclaimedNames, cid)
				for _, h := range c.byContig[cid] {
					unclaimedHits = append(unclaimedHits, h)
					if h.PIdent > bestID {
						bestID = h.PIdent
					}
				}
			}
			if len(unclaimedNames) == 0 {
				continue
			}
			covBP := mergedLength(unclaimedHits, func(h Hit) (int, int) { return h.SStart, h.SEnd })
			breadth := 100.0 * float64(covBP) / float64(c.res.SLen)
			if opts.MinBreadth > 0 && breadth < opts.MinBreadth {
				continue
			}
			for _, cid := range unclaimedNames {
				claimed[cid] = true
			}
			r := c.res
			r.Breadth = breadth
			r.BestID = bestID
			r.Contigs = len(unclaimedNames)
			r.ContigNames = unclaimedNames
			results = append(results, r)
		}
	} else {
		results = make([]PlasmidResult, 0, len(cands))
		for _, c := range cands {
			results = append(results, c.res)
		}
	}

	slices.SortFunc(results, func(i, j PlasmidResult) int {
		if i.Breadth != j.Breadth {
			return -cmp.Compare(i.Breadth, j.Breadth) // breadth descending
		}
		return cmp.Compare(i.Accession, j.Accession)
	})
	return results, nil
}
