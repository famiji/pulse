package plasmid

import (
	"math"
	"testing"
)

func TestContigCoverageMergesOverlaps(t *testing.T) {
	hits := []Hit{
		{QSeqID: "c1", QStart: 1, QEnd: 100, QLen: 200},
		{QSeqID: "c1", QStart: 50, QEnd: 150, QLen: 200},
	}
	// Union is 1..150 = 150 bases, contig is 200 => 75%
	cov := ContigCoverage(200, hits)
	if math.Abs(cov-75.0) > 1e-9 {
		t.Errorf("expected 75%%, got %.2f%%", cov)
	}
}

func TestContigCoverageFull(t *testing.T) {
	hits := []Hit{
		{QSeqID: "c1", QStart: 1, QEnd: 300, QLen: 300},
	}
	cov := ContigCoverage(300, hits)
	if math.Abs(cov-100.0) > 1e-9 {
		t.Errorf("expected 100%%, got %.2f%%", cov)
	}
}

func TestDetectFiltersPartialContigs(t *testing.T) {
	// Two contigs against one plasmid.
	// c1 covers 90% of itself (passes mincov 80).
	// c2 covers only 30% of itself (fails mincov 80) and should be excluded.
	hits := []Hit{
		// c1: full coverage of the plasmid 1..1000
		{QSeqID: "c1", QLen: 1000, QStart: 1, QEnd: 1000, SSeqID: "p1", SLen: 1000, SStart: 1, SEnd: 1000, PIdent: 99},
		// c2: short partial match, only 300/1000 of itself
		{QSeqID: "c2", QLen: 1000, QStart: 1, QEnd: 300, SSeqID: "p1", SLen: 1000, SStart: 1, SEnd: 300, PIdent: 95},
	}
	results, err := Detect(hits, Options{MinCov: 80})
	if err != nil {
		t.Fatal(err)
	}
	if len(results) != 1 {
		t.Fatalf("expected 1 plasmid, got %d", len(results))
	}
	if results[0].Accession != "p1" {
		t.Errorf("expected p1, got %s", results[0].Accession)
	}
	if math.Abs(results[0].Breadth-100.0) > 1e-9 {
		t.Errorf("expected breadth 100%%, got %.2f%%", results[0].Breadth)
	}
	if results[0].Contigs != 1 {
		t.Errorf("expected 1 qualifying contig, got %d", results[0].Contigs)
	}
	if len(results[0].ContigNames) != 1 || results[0].ContigNames[0] != "c1" {
		t.Errorf("expected contig names [c1], got %v", results[0].ContigNames)
	}
}

func TestDetectBreadthIsUnionNotSum(t *testing.T) {
	// Two contigs covering overlapping halves of a plasmid.
	// Overlap region must not be double counted.
	hits := []Hit{
		{QSeqID: "c1", QLen: 600, QStart: 1, QEnd: 600, SSeqID: "p1", SLen: 1000, SStart: 1, SEnd: 600, PIdent: 98},
		{QSeqID: "c2", QLen: 600, QStart: 1, QEnd: 600, SSeqID: "p1", SLen: 1000, SStart: 400, SEnd: 1000, PIdent: 97},
	}
	// c1 self-cov 600/600 = 100%; c2 self-cov 100%; both pass.
	// Union on plasmid: 1..1000 = 1000 => breadth 100%
	results, err := Detect(hits, Options{MinCov: 80})
	if err != nil {
		t.Fatal(err)
	}
	if len(results) != 1 {
		t.Fatalf("expected 1 plasmid, got %d", len(results))
	}
	if math.Abs(results[0].Breadth-100.0) > 1e-9 {
		t.Errorf("expected breadth 100%%, got %.2f%% (overlap must not double count)", results[0].Breadth)
	}
}

func TestDetectEmpty(t *testing.T) {
	results, err := Detect(nil, Options{MinCov: 80})
	if err != nil {
		t.Fatal(err)
	}
	if len(results) != 0 {
		t.Errorf("expected 0 results, got %d", len(results))
	}
}

func TestDetectNoQualifyingContigs(t *testing.T) {
	// Only partial contigs, none passes mincov -> no result.
	hits := []Hit{
		{QSeqID: "c1", QLen: 1000, QStart: 1, QEnd: 100, SSeqID: "p1", SLen: 1000, SStart: 1, SEnd: 100, PIdent: 90},
	}
	results, err := Detect(hits, Options{MinCov: 80})
	if err != nil {
		t.Fatal(err)
	}
	if len(results) != 0 {
		t.Errorf("expected 0 results, got %d", len(results))
	}
}

func TestNormalizeAccession(t *testing.T) {
	cases := map[string]string{
		"ref|NC_006625.1|":                                "NC_006625.1",
		"gi|123|ref|NC_006625.1|":                         "NC_006625.1",
		"NC_006625.1 Klebsiella pneumoniae plasmid pK":    "NC_006625.1",
		"NC_006625.1":                                     "NC_006625.1",
		"NZ_CP157204.1 Lactiplantibacillus plantarum ...": "NZ_CP157204.1",
	}
	for in, want := range cases {
		if got := NormalizeAccession(in); got != want {
			t.Errorf("NormalizeAccession(%q) = %q, want %q", in, got, want)
		}
	}
}

func TestDetectGroupsSameAccessionTitles(t *testing.T) {
	// Two hits with different subject title forms for the same plasmid must
	// merge into a single result.
	hits := []Hit{
		{QSeqID: "c1", QLen: 500, QStart: 1, QEnd: 500, SSeqID: "NC_006625.1", SLen: 500, SStart: 1, SEnd: 500, PIdent: 99},
		{QSeqID: "c2", QLen: 500, QStart: 1, QEnd: 500, SSeqID: "ref|NC_006625.1| full title", SLen: 500, SStart: 1, SEnd: 500, PIdent: 98},
	}
	results, err := Detect(hits, Options{MinCov: 80})
	if err != nil {
		t.Fatal(err)
	}
	if len(results) != 1 {
		t.Fatalf("expected 1 merged plasmid, got %d", len(results))
	}
	if results[0].Contigs != 2 {
		t.Errorf("expected 2 qualifying contigs, got %d", results[0].Contigs)
	}
}
