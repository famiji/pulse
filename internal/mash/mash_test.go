package mash

import (
	"cmp"
	"slices"
	"testing"
)

func TestExtractAccession(t *testing.T) {
	cases := map[string]string{
		"[3 seqs] NC_006625.1 Klebsiella pneumoniae plasmid pK2044, complete sequence [...]": "NC_006625.1",
		"[1 seqs] NZ_CP157204.1 Lactiplantibacillus plantarum plasmid X":                     "NZ_CP157204.1",
		"[2 seqs] CP012907.1 foo, CP012908.1 bar":                                            "CP012907.1",
		"no accession here": "",
	}
	for in, want := range cases {
		if got := extractAccession(in); got != want {
			t.Errorf("extractAccession(%q) = %q, want %q", in, got, want)
		}
	}
}

func TestSortByIdentityDesc(t *testing.T) {
	got := []Candidate{
		{Accession: "b", Identity: 0.3},
		{Accession: "a", Identity: 0.9},
		{Accession: "c", Identity: 0.5},
	}
	slices.SortFunc(got, func(a, b Candidate) int {
		return cmp.Compare(b.Identity, a.Identity) // identity descending
	})
	want := []string{"a", "c", "b"}
	for i, w := range want {
		if got[i].Accession != w {
			t.Errorf("position %d = %s, want %s", i, got[i].Accession, w)
		}
	}
}

func TestBuildScreenArgs(t *testing.T) {
	got := buildScreenArgs("db.msh", "q.fna", 2, 0.9, true)
	want := []string{"screen", "-w", "-i", "0.9", "-p", "2", "db.msh", "q.fna"}
	if !slices.Equal(got, want) {
		t.Fatalf("winner=true: got %v, want %v", got, want)
	}
	gotNoW := buildScreenArgs("db.msh", "q.fna", 1, 0, false)
	wantNoW := []string{"screen", "-p", "1", "db.msh", "q.fna"}
	if !slices.Equal(gotNoW, wantNoW) {
		t.Fatalf("winner=false: got %v, want %v", gotNoW, wantNoW)
	}
}
