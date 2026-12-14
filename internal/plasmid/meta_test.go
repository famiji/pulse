package plasmid

import (
	"os"
	"path/filepath"
	"testing"
)

func TestHostFromDescription(t *testing.T) {
	cases := map[string]string{
		"Escherichia coli strain UTME-10 plasmid pUTME-10-5-pCol, complete sequence":           "Escherichia coli",
		"Escherichia coli str. UTME-10 plasmid pX, complete sequence":                          "Escherichia coli",
		"Klebsiella pneumoniae subsp. pneumoniae NTUH-K2044 plasmid pK2044, complete sequence": "Klebsiella pneumoniae",
		"Salmonella enterica subsp. enterica serovar Typhi plasmid pYD1, complete sequence":    "Salmonella enterica",
		"Neisseria gonorrhoeae plasmid pJD1, complete sequence":                                "Neisseria gonorrhoeae",
		"":                   "",
		"Plasmid pX unknown": "Plasmid pX",
		"Unnamed plasmid":    "Unnamed plasmid",
	}
	for desc, want := range cases {
		if got := HostFromDescription(desc); got != want {
			t.Errorf("HostFromDescription(%q) = %q, want %q", desc, got, want)
		}
	}
}

func TestLoadMetaParsesFields(t *testing.T) {
	// A minimal nuccore.csv-style file with one plasmid row.
	dir := t.TempDir()
	path := filepath.Join(dir, "nuccore.csv")
	content := "NUCCORE_ACC,NUCCORE_Description,NUCCORE_Topology,NUCCORE_Length\n" +
		"NC_006625.1,Klebsiella pneumoniae subsp. pneumoniae NTUH-K2044 plasmid pK2044,circular,224152\n"
	if err := os.WriteFile(path, []byte(content), 0o644); err != nil {
		t.Fatal(err)
	}

	meta := LoadMeta(path)
	m, ok := meta["NC_006625.1"]
	if !ok {
		t.Fatalf("expected NC_006625.1 in metadata, got keys=%v", keys(meta))
	}
	if m.Topology != "circular" {
		t.Errorf("topology = %q, want circular", m.Topology)
	}
	if m.Length != 224152 {
		t.Errorf("length = %d, want 224152", m.Length)
	}
	if m.Description == "" {
		t.Error("description should not be empty")
	}
}

func TestLoadMetaMissingFile(t *testing.T) {
	meta := LoadMeta(filepath.Join(t.TempDir(), "does-not-exist.csv"))
	if len(meta) != 0 {
		t.Errorf("expected empty metadata for missing file, got %d entries", len(meta))
	}
}

func TestLoadMetaHandlesLengthWithCommas(t *testing.T) {
	dir := t.TempDir()
	path := filepath.Join(dir, "nuccore.csv")
	// The length field is quoted so the commas stay inside a single CSV field.
	content := "NUCCORE_ACC,NUCCORE_Description,NUCCORE_Topology,NUCCORE_Length\n" +
		`NC_000001.1,Some plasmid pX,circular,"1,234,567"` + "\n"
	if err := os.WriteFile(path, []byte(content), 0o644); err != nil {
		t.Fatal(err)
	}
	m := LoadMeta(path)["NC_000001.1"]
	// Only digits are extracted, so the quoted "1,234,567" -> 1234567.
	if m.Length != 1234567 {
		t.Errorf("length = %d, want 1234567", m.Length)
	}
}

func keys(m map[string]Meta) []string {
	out := make([]string, 0, len(m))
	for k := range m {
		out = append(out, k)
	}
	return out
}
