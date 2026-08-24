// Package blast provides BLAST+ integration for sequence alignment.
package blast

import (
	"bufio"
	"fmt"
	"os"
	"os/exec"
	"strconv"
	"strings"
)

// Hit represents a single BLAST hit with all fields used by Fuse.
type Hit struct {
	QSeqID  string
	QStart  int
	QEnd    int
	QLen    int
	SSeqID  string
	SStart  int
	SEnd    int
	SLen    int
	SStrand string
	EValue  float64
	Length  int
	PIdent  float64
	Gaps    int
	GapOpen int
	STitle  string
}

// BlastFields are the output fields requested from BLAST.
var BlastFields = []string{
	"qseqid", "qstart", "qend", "qlen",
	"sseqid", "sstart", "send", "slen", "sstrand",
	"evalue", "length", "pident", "gaps", "gapopen",
	"stitle",
}

// Options configures the BLAST search.
type Options struct {
	DBPath    string
	DBType    string // "nucl" or "prot"
	Task      string // blastn/dc-megablast/megablast for nucl; blastx-fast for prot
	MinID     float64
	Threads   int
	EValue    string
	CullLimit int
	MaxTarget int
	// SeqIDList restricts the search to a subset of database sequences,
	// given as a file of accessions/IDs (one per line). Used by the mash
	// prefilter to run against only the candidate plasmids.
	SeqIDList string
}

// Quiet suppresses BLAST+ tool chatter (warnings, MBEDTLS messages) on stderr.
// Set it from the CLI (--quiet) so subprocess warnings do not clutter the terminal.
var Quiet bool

// nuclTask returns the effective blastn task, defaulting to megablast.
func (o Options) nuclTask() string {
	if o.Task == "" {
		return "megablast"
	}
	return o.Task
}

// Run executes BLAST on the input FASTA file (via stdin) and returns parsed hits.
func Run(inputFile string, opts Options) ([]Hit, error) {
	format := "6 " + strings.Join(BlastFields, " ")

	var blastCmd string
	var blastArgs []string

	if opts.DBType == "nucl" {
		blastCmd = "blastn"
		blastArgs = []string{
			"-task", opts.nuclTask(),
			"-dust", "no",
			"-perc_identity", fmt.Sprintf("%.0f", opts.MinID),
			"-db", opts.DBPath,
			"-outfmt", format,
			"-num_threads", strconv.Itoa(opts.Threads),
			"-evalue", opts.EValue,
			"-culling_limit", strconv.Itoa(opts.CullLimit),
			"-max_target_seqs", strconv.Itoa(opts.MaxTarget),
			"-query", inputFile,
		}
		if opts.SeqIDList != "" {
			blastArgs = append(blastArgs, "-seqidlist", opts.SeqIDList)
		}
	} else {
		blastCmd = "blastx"
		blastArgs = []string{
			"-task", "blastx-fast",
			"-seg", "no",
			"-db", opts.DBPath,
			"-outfmt", format,
			"-num_threads", strconv.Itoa(opts.Threads),
			"-evalue", opts.EValue,
			"-culling_limit", strconv.Itoa(opts.CullLimit),
			"-max_target_seqs", strconv.Itoa(opts.MaxTarget),
			"-query", inputFile,
		}
	}

	binPath, err := BinaryPath(blastCmd)
	if err != nil {
		return nil, err
	}
	cmd := exec.Command(binPath, blastArgs...)
	stdout, err := cmd.StdoutPipe()
	if err != nil {
		return nil, fmt.Errorf("failed to create stdout pipe: %w", err)
	}
	if !Quiet {
		cmd.Stderr = os.Stderr
	}

	if err := cmd.Start(); err != nil {
		return nil, fmt.Errorf("failed to start %s: %w", blastCmd, err)
	}

	var hits []Hit
	scanner := bufio.NewScanner(stdout)
	scanner.Buffer(make([]byte, 0, 64*1024), 10*1024*1024)
	for scanner.Scan() {
		line := scanner.Text()
		fields := strings.Split(line, "\t")
		if len(fields) != len(BlastFields) {
			continue
		}

		hit := Hit{}
		hit.QSeqID = fields[0]
		hit.QStart, _ = strconv.Atoi(fields[1])
		hit.QEnd, _ = strconv.Atoi(fields[2])
		hit.QLen, _ = strconv.Atoi(fields[3])
		hit.SSeqID = fields[4]
		hit.SStart, _ = strconv.Atoi(fields[5])
		hit.SEnd, _ = strconv.Atoi(fields[6])
		hit.SLen, _ = strconv.Atoi(fields[7])
		hit.SStrand = fields[8]
		hit.EValue, _ = strconv.ParseFloat(fields[9], 64)
		hit.Length, _ = strconv.Atoi(fields[10])
		hit.PIdent, _ = strconv.ParseFloat(fields[11], 64)
		hit.Gaps, _ = strconv.Atoi(fields[12])
		hit.GapOpen, _ = strconv.Atoi(fields[13])
		hit.STitle = fields[14]

		// Normalize strand: if minus, swap sstart/send
		if hit.SStrand == "minus" {
			hit.SStart, hit.SEnd = hit.SEnd, hit.SStart
		}

		hits = append(hits, hit)
	}

	if err := scanner.Err(); err != nil {
		cmd.Wait()
		return nil, fmt.Errorf("error reading BLAST output: %w", err)
	}

	if err := cmd.Wait(); err != nil {
		return nil, fmt.Errorf("BLAST failed: %w", err)
	}

	return hits, nil
}

// RunWithStdin executes BLAST with input piped via stdin.
func RunWithStdin(fastaData string, opts Options) ([]Hit, error) {
	format := "6 " + strings.Join(BlastFields, " ")

	var blastCmd string
	var blastArgs []string

	if opts.DBType == "nucl" {
		blastCmd = "blastn"
		blastArgs = []string{
			"-task", opts.nuclTask(),
			"-dust", "no",
			"-perc_identity", fmt.Sprintf("%.0f", opts.MinID),
			"-db", opts.DBPath,
			"-outfmt", format,
			"-num_threads", strconv.Itoa(opts.Threads),
			"-evalue", opts.EValue,
			"-culling_limit", strconv.Itoa(opts.CullLimit),
			"-max_target_seqs", strconv.Itoa(opts.MaxTarget),
		}
		if opts.SeqIDList != "" {
			blastArgs = append(blastArgs, "-seqidlist", opts.SeqIDList)
		}
	} else {
		blastCmd = "blastx"
		blastArgs = []string{
			"-task", "blastx-fast",
			"-seg", "no",
			"-db", opts.DBPath,
			"-outfmt", format,
			"-num_threads", strconv.Itoa(opts.Threads),
			"-evalue", opts.EValue,
			"-culling_limit", strconv.Itoa(opts.CullLimit),
			"-max_target_seqs", strconv.Itoa(opts.MaxTarget),
		}
	}

	binPath, err := BinaryPath(blastCmd)
	if err != nil {
		return nil, err
	}
	cmd := exec.Command(binPath, blastArgs...)
	cmd.Stdin = strings.NewReader(fastaData)
	stdout, err := cmd.StdoutPipe()
	if err != nil {
		return nil, fmt.Errorf("failed to create stdout pipe: %w", err)
	}
	if !Quiet {
		cmd.Stderr = os.Stderr
	}

	if err := cmd.Start(); err != nil {
		return nil, fmt.Errorf("failed to start %s: %w", blastCmd, err)
	}

	var hits []Hit
	scanner := bufio.NewScanner(stdout)
	scanner.Buffer(make([]byte, 0, 64*1024), 10*1024*1024)
	for scanner.Scan() {
		line := scanner.Text()
		fields := strings.Split(line, "\t")
		if len(fields) != len(BlastFields) {
			continue
		}

		hit := Hit{}
		hit.QSeqID = fields[0]
		hit.QStart, _ = strconv.Atoi(fields[1])
		hit.QEnd, _ = strconv.Atoi(fields[2])
		hit.QLen, _ = strconv.Atoi(fields[3])
		hit.SSeqID = fields[4]
		hit.SStart, _ = strconv.Atoi(fields[5])
		hit.SEnd, _ = strconv.Atoi(fields[6])
		hit.SLen, _ = strconv.Atoi(fields[7])
		hit.SStrand = fields[8]
		hit.EValue, _ = strconv.ParseFloat(fields[9], 64)
		hit.Length, _ = strconv.Atoi(fields[10])
		hit.PIdent, _ = strconv.ParseFloat(fields[11], 64)
		hit.Gaps, _ = strconv.Atoi(fields[12])
		hit.GapOpen, _ = strconv.Atoi(fields[13])
		hit.STitle = fields[14]

		if hit.SStrand == "minus" {
			hit.SStart, hit.SEnd = hit.SEnd, hit.SStart
		}

		hits = append(hits, hit)
	}

	if err := scanner.Err(); err != nil {
		cmd.Wait()
		return nil, fmt.Errorf("error reading BLAST output: %w", err)
	}

	if err := cmd.Wait(); err != nil {
		return nil, fmt.Errorf("BLAST failed: %w", err)
	}

	return hits, nil
}

// ConvertSeqIDList converts a text sequence ID list to the binary format
// expected by BLAST's -seqidlist, using blastdb_aliastool. If the tool is
// unavailable or conversion fails, it returns the original path unchanged
// so the caller falls back to the text file.
func ConvertSeqIDList(textFile string) string {
	bin, err := BinaryPath("blastdb_aliastool")
	if err != nil {
		return textFile
	}
	binFile := textFile + ".bin"
	cmd := exec.Command(bin, "-seqid_file_in", textFile, "-seqid_file_out", binFile)
	if err := cmd.Run(); err != nil {
		return textFile
	}
	return binFile
}
