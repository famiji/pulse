package plsdb

import (
	"io"
	"net/http"
	"net/http/httptest"
	"os"
	"path/filepath"
	"testing"
)

// The BLAST database is built from "sequences.fasta" and cmd/pulse looks for
// "sequences.msh", so the download names must match those, not the mirror names.
func TestFilesDestinationNames(t *testing.T) {
	for _, files := range []map[string]DistFile{figshareFiles(), chineseFiles()} {
		fasta := files["sequences.fasta.bz2"]
		if fasta.Transform == nil || fasta.Name != "sequences.fasta" {
			t.Errorf("sequences.fasta.bz2: Name=%q Transform set=%v, want sequences.fasta",
				fasta.Name, fasta.Transform != nil)
		}
		if name := files["plsdb_sketch.msh"].Name; name != "sequences.msh" {
			t.Errorf("plsdb_sketch.msh: Name=%q, want sequences.msh", name)
		}
	}
}

// A transform must write its output to the destination name, not to the
// downloaded (compressed) name.
func TestDownloadOneTransformWritesDest(t *testing.T) {
	payload := []byte(">p1\nACGTACGT\n")
	srv := httptest.NewServer(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		if r.Header.Get("Range") != "" {
			t.Errorf("unexpected range request: %s", r.Header.Get("Range"))
		}
		_, _ = w.Write(payload)
	}))
	defer srv.Close()

	dir := t.TempDir()
	df := DistFile{
		URL:  srv.URL,
		Name: "sequences.fasta",
		Size: int64(len(payload)),
		Transform: func(src, dest string) error {
			in, err := os.Open(src)
			if err != nil {
				return err
			}
			defer in.Close()
			out, err := os.Create(dest)
			if err != nil {
				return err
			}
			defer out.Close()
			_, err = io.Copy(out, in)
			return err
		},
	}
	if err := downloadOne(srv.Client(), filepath.Join(dir, df.Name), df, 1, true); err != nil {
		t.Fatalf("downloadOne: %v", err)
	}
	got, err := os.ReadFile(filepath.Join(dir, "sequences.fasta"))
	if err != nil || string(got) != string(payload) {
		t.Fatalf("sequences.fasta: %q, %v", got, err)
	}
	if _, err := os.Stat(filepath.Join(dir, "sequences.fasta.bz2")); !os.IsNotExist(err) {
		t.Errorf("sequences.fasta.bz2 should not exist (err=%v)", err)
	}
}
