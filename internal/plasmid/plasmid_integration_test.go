package plasmid

import (
	"fmt"
	"os"
	"os/exec"
	"path/filepath"
	"runtime"
	"strings"
	"testing"

	"github.com/fmj/pulse/internal/blast"
)

// hasTool reports whether exeName is available on PATH.
func hasTool(exeName string) bool {
	_, err := exec.LookPath(exeName)
	return err == nil
}

// lcgDNA generates a deterministic pseudo-random DNA sequence so the test is
// reproducible but the sequence is not trivially repetitive.
func lcgDNA(n int, seed uint32) string {
	var b strings.Builder
	b.Grow(n)
	bases := "ACGT"
	r := seed
	for i := 0; i < n; i++ {
		r = r*1664525 + 1013904223
		b.WriteByte(bases[(r>>16)%4])
	}
	return b.String()
}

// skipUnlessBlast skips the test when the required BLAST+ tools are absent.
func skipUnlessBlast(t *testing.T) {
	t.Helper()
	if runtime.GOOS == "js" && runtime.GOARCH == "wasm" {
		t.Skip("cannot exec blastn on js/wasm")
	}
	need := []string{"blastn", "makeblastdb", "blastdbcmd"}
	for _, exe := range need {
		if !hasTool(exe) {
			t.Skipf("BLAST+ tool %q not found in PATH; skipping integration test", exe)
		}
	}
}

// buildBlastDB builds a nucleotide database from dbFile.fna into dbPrefix.
func buildBlastDB(t *testing.T, dbFile, dbPrefix string) {
	t.Helper()
	cmd := exec.Command("makeblastdb", "-in", dbFile, "-dbtype", "nucl", "-out", dbPrefix, "-logfile", os.DevNull)
	if out, err := cmd.CombinedOutput(); err != nil {
		t.Fatalf("makeblastdb failed: %v: %s", err, out)
	}
}

// TestPlasmidDetectionEndToEnd runs the full pipeline against real blastn:
// build a small plasmid database, BLAST the input contigs, and assert that
// only the expected plasmid is detected with the expected breadth.
func TestPlasmidDetectionEndToEnd(t *testing.T) {
	skipUnlessBlast(t)
	dir := t.TempDir()

	// Two plasmids: pTarget (the "real" one we expect to find) and pDecoy
	// (unrelated, must NOT be reported).
	const pLen = 4000
	pTarget := lcgDNA(pLen, 12345)
	pDecoy := lcgDNA(pLen, 99999)

	dbFile := filepath.Join(dir, "plasmids.fna")
	dbPrefix := filepath.Join(dir, "plasmids")
	dbFasta := fmt.Sprintf(">pTarget %s\n%s\n>pDecoy %s\n%s\n",
		"target plasmid", pTarget,
		"decoy plasmid", pDecoy)
	if err := os.WriteFile(dbFile, []byte(dbFasta), 0o644); err != nil {
		t.Fatal(err)
	}
	buildBlastDB(t, dbFile, dbPrefix)

	// Two contigs each fully matching different halves of pTarget:
	//   c1 = pTarget[0:1000]   adds coverage 1..1000
	//   c2 = pTarget[1500:2500] adds coverage 1500..2500
	// Union coverage of pTarget = 2000/4000 = 50% breadth.
	// c3 is a random fragment unrelated to either plasmid -> no false positives.
	inputFile := filepath.Join(dir, "contigs.fna")
	input := fmt.Sprintf(">c1\n%s\n>c2\n%s\n>c3\n%s\n",
		pTarget[0:1000], pTarget[1500:2500], lcgDNA(800, 424242))
	if err := os.WriteFile(inputFile, []byte(input), 0o644); err != nil {
		t.Fatal(err)
	}

	hits, err := blast.Run(inputFile, blast.Options{
		DBPath:    dbPrefix,
		DBType:    "nucl",
		MinID:     80,
		Threads:   1,
		EValue:    "1E-20",
		CullLimit: 1,
		MaxTarget: 10000,
	})
	if err != nil {
		t.Fatalf("blast.Run failed: %v", err)
	}

	phits := make([]Hit, 0, len(hits))
	for _, h := range hits {
		phits = append(phits, Hit{
			QSeqID: h.QSeqID, QLen: h.QLen, QStart: h.QStart, QEnd: h.QEnd,
			SSeqID: h.SSeqID, SLen: h.SLen, SStart: h.SStart, SEnd: h.SEnd,
			PIdent: h.PIdent,
		})
	}

	res, err := Detect(phits, Options{MinCov: 80})
	if err != nil {
		t.Fatal(err)
	}
	if len(res) != 1 {
		t.Fatalf("expected exactly 1 plasmid (pTarget), got %d: %+v", len(res), res)
	}
	if res[0].Accession != "pTarget" {
		t.Errorf("expected pTarget, got %s", res[0].Accession)
	}
	// Breadth should be ~50% (2000/4000). Allow a little tolerance for how
	// blastn reports boundaries on the short matching contigs.
	if res[0].Breadth < 48 || res[0].Breadth > 52 {
		t.Errorf("expected breadth ~50%%, got %.2f%%", res[0].Breadth)
	}
	if res[0].BestID < 98 {
		t.Errorf("expected near-100 identity, got %.2f%%", res[0].BestID)
	}
}