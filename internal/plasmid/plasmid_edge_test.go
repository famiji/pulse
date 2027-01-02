package plasmid

import (
	"math"
	"testing"
)

// helper hits for a plasmid "pA" covering the full plasmid with one full contig.
func fullHit(plasmid string, slen int, ident float64) Hit {
	return Hit{QSeqID: "c1", QLen: slen, QStart: 1, QEnd: slen, SSeqID: plasmid, SLen: slen, SStart: 1, SEnd: slen, PIdent: ident}
}

func TestDetectSortsByBreadthDesc(t *testing.T) {
	// pBig is fully covered, pSmall only partially -> pBig must come first.
	hits := []Hit{
		fullHit("pBig", 1000, 99),
		fullHit("pBig", 1000, 98), // duplicate full hit, same plasmid
		{QSeqID: "c2", QLen: 500, QStart: 1, QEnd: 500, SSeqID: "pSmall", SLen: 1000, SStart: 1, SEnd: 500, PIdent: 98}, // covers half of pSmall -> breadth 50%
	}
	res, err := Detect(hits, Options{MinCov: 80})
	if err != nil {
		t.Fatal(err)
	}
	if len(res) != 2 {
		t.Fatalf("expected 2 plasmids, got %d", len(res))
	}
	if res[0].Accession != "pBig" {
		t.Errorf("expected pBig first, got %s", res[0].Accession)
	}
	if res[1].Accession != "pSmall" {
		t.Errorf("expected pSmall second, got %s", res[1].Accession)
	}
}

func TestDetectSortsTiesByAccession(t *testing.T) {
	// Two fully-covered plasmids with equal breadth -> tie broken by accession.
	hits := []Hit{fullHit("pZ", 1000, 99), fullHit("pA", 1000, 99)}
	res, err := Detect(hits, Options{MinCov: 80})
	if err != nil {
		t.Fatal(err)
	}
	if len(res) != 2 {
		t.Fatalf("expected 2 plasmids, got %d", len(res))
	}
	if res[0].Accession != "pA" {
		t.Errorf("tie should break by accession, got %s first", res[0].Accession)
	}
}

func TestDetectMinCovBoundaryInclusive(t *testing.T) {
	// A contig whose self-coverage is exactly MinCov (80%) must be kept,
	// because the filter drops only cov < mincov.
	hits := []Hit{
		{QSeqID: "c1", QLen: 1000, QStart: 1, QEnd: 800, SSeqID: "p1", SLen: 1000, SStart: 1, SEnd: 800, PIdent: 90},
	}
	res, err := Detect(hits, Options{MinCov: 80})
	if err != nil {
		t.Fatal(err)
	}
	if len(res) != 1 {
		t.Fatalf("expected 1 plasmid at the exact threshold, got %d", len(res))
	}
	if math.Abs(res[0].Breadth-80.0) > 1e-9 {
		t.Errorf("expected breadth 80%%, got %.2f%%", res[0].Breadth)
	}
}

func TestDetectReversedIntervals(t *testing.T) {
	// BLAST can report hit coordinates start>end for reverse-strand matches.
	// Interval merging must still compute the union correctly.
	hits := []Hit{
		{QSeqID: "c1", QLen: 1000, QStart: 1, QEnd: 1000, SSeqID: "p1", SLen: 1000, SStart: 900, SEnd: 100, PIdent: 90}, // reversed 100..900
	}
	res, err := Detect(hits, Options{MinCov: 80})
	if err != nil {
		t.Fatal(err)
	}
	if len(res) != 1 {
		t.Fatalf("expected 1 plasmid, got %d", len(res))
	}
	// Union 100..900 = 801 bases of a 1000-base plasmid -> 80.1%.
	if math.Abs(res[0].Breadth-80.1) > 1e-9 {
		t.Errorf("expected breadth 80.1%%, got %.3f%%", res[0].Breadth)
	}
}

func TestDetectMixedPlasmidsSeparated(t *testing.T) {
	// Hits against three different plasmids must be grouped independently and
	// short partial contigs excluded from all of them.
	hits := []Hit{
		fullHit("pA", 1000, 99),
		fullHit("pB", 2000, 98),
		{QSeqID: "c9", QLen: 1000, QStart: 1, QEnd: 50, SSeqID: "pC", SLen: 1000, SStart: 1, SEnd: 50, PIdent: 90}, // partial -> excluded
	}
	res, err := Detect(hits, Options{MinCov: 80})
	if err != nil {
		t.Fatal(err)
	}
	if len(res) != 2 {
		t.Fatalf("expected 2 plasmids (pA, pB), got %d", len(res))
	}
	got := map[string]float64{}
	for _, r := range res {
		got[r.Accession] = r.Breadth
	}
	if _, ok := got["pC"]; ok {
		t.Error("partial-contig plasmid pC should have been excluded")
	}
	if _, ok := got["pA"]; !ok {
		t.Error("missing pA")
	}
	if _, ok := got["pB"]; !ok {
		t.Error("missing pB")
	}
}

func TestDetectSkipsZeroLengthSubject(t *testing.T) {
	hits := []Hit{
		{QSeqID: "c1", QLen: 500, QStart: 1, QEnd: 500, SSeqID: "p1", SLen: 0, SStart: 1, SEnd: 500, PIdent: 90},
	}
	res, err := Detect(hits, Options{MinCov: 80})
	if err != nil {
		t.Fatal(err)
	}
	if len(res) != 0 {
		t.Errorf("expected 0 results when subject length is 0, got %d", len(res))
	}
}

func TestDetectInvalidMinCov(t *testing.T) {
	if _, err := Detect(nil, Options{MinCov: 101}); err == nil {
		t.Error("expected error for mincov > 100")
	}
}

func TestDetectMinBreadthFiltersPartialPlasmids(t *testing.T) {
	// pLow is only 20% covered by a single qualifying contig.
	// With MinBreadth 60 it must be excluded; pFull (100%) stays.
	hits := []Hit{
		{QSeqID: "c1", QLen: 200, QStart: 1, QEnd: 200, SSeqID: "pLow", SLen: 1000, SStart: 1, SEnd: 200, PIdent: 95},
		fullHit("pFull", 1000, 99),
	}
	res, err := Detect(hits, Options{MinCov: 80, MinBreadth: 60})
	if err != nil {
		t.Fatal(err)
	}
	if len(res) != 1 {
		t.Fatalf("expected only pFull after minbreadth, got %d: %+v", len(res), res)
	}
	if res[0].Accession != "pFull" {
		t.Errorf("expected pFull, got %s", res[0].Accession)
	}
}

func TestDetectMinBreadthZeroKeepsAll(t *testing.T) {
	// MinBreadth 0 disables the filter: a partially covered plasmid is reported.
	hits := []Hit{
		{QSeqID: "c1", QLen: 200, QStart: 1, QEnd: 200, SSeqID: "pLow", SLen: 1000, SStart: 1, SEnd: 200, PIdent: 95},
	}
	res, err := Detect(hits, Options{MinCov: 80, MinBreadth: 0})
	if err != nil {
		t.Fatal(err)
	}
	if len(res) != 1 {
		t.Fatalf("expected pLow with minbreadth 0, got %d", len(res))
	}
}

func TestDetectInvalidMinBreadth(t *testing.T) {
	if _, err := Detect(nil, Options{MinBreadth: 101}); err == nil {
		t.Error("expected error for minbreadth > 100")
	}
}

func TestDetectPostFilterCullingABRicate59(t *testing.T) {
	// Scenario (ABRicate #59): contig c1 (10 kb) matches a 150 kb megaplasmid
	// at 100% identity (only 6.7% megaplasmid breadth -> fails MinBreadth 70)
	// AND matches a 10 kb true plasmid pSmall at 99.5% identity (100% breadth),
	// plus a redundant 10 kb near-duplicate pSmallDup on the same contig.
	// Post-filter culling must recover pSmall and cull pSmallDup.
	hits := []Hit{
		{QSeqID: "c1", QLen: 10000, QStart: 1, QEnd: 10000, SSeqID: "pMega", SLen: 150000, SStart: 1, SEnd: 10000, PIdent: 100.0},
		{QSeqID: "c1", QLen: 10000, QStart: 1, QEnd: 10000, SSeqID: "pSmall", SLen: 10000, SStart: 1, SEnd: 10000, PIdent: 99.5},
		{QSeqID: "c1", QLen: 10000, QStart: 1, QEnd: 10000, SSeqID: "pSmallDup", SLen: 10000, SStart: 1, SEnd: 10000, PIdent: 98.0},
	}
	res, err := Detect(hits, Options{MinCov: 80, MinBreadth: 70, CullOverlapping: true})
	if err != nil {
		t.Fatal(err)
	}
	if len(res) != 1 {
		t.Fatalf("expected 1 plasmid (pSmall), got %d: %+v", len(res), res)
	}
	if res[0].Accession != "pSmall" {
		t.Errorf("expected pSmall, got %s", res[0].Accession)
	}
}
