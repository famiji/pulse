// Package plsdb downloads and prepares the PLSDB plasmid database for Pulse.
//
// PLSDB hosts its release as static files on Figshare, which are reliable and
// support HTTP Range requests. Pulse fetches exactly what it needs:
//
//   - sequences.fasta.bz2: all plasmid nucleotide sequences (needs decompression
//     then makeblastdb -parse_seqids to build the BLAST database)
//   - plsdb_sketch.msh:   official Mash sketch used by the --method mash prefilter
//   - nuccore.csv:        per-plasmid metadata (names, topology, ...)
//   - taxonomy.csv:       taxonomy lineage used to enrich host species
//   - biosample.csv:      sample origin / ecological metadata
//
// Downloading is split into concurrent Range fragments for the large files and
// honours a proxy (either a passed --proxy URL or the standard HTTP_PROXY/
// HTTPS_PROXY environment variables) so that users behind a proxy (common for
// mainland-China networks) can reach Figshare quickly and reliably.
package plsdb

import (
	"compress/bzip2"
	"context"
	"fmt"
	"io"
	"net/http"
	"net/url"
	"os"
	"os/exec"
	"path/filepath"
	"sync"
	"time"
)

// DistFile describes one file to fetch from a PLSDB mirror.
type DistFile struct {
	URL      string // source download URL
	Name     string // destination file name (inside the database dir)
	Size     int64  // expected size in bytes; 0 means unknown
	Required bool   // a hard failure to fetch this aborts the run
	// Transform runs after the raw file is fully downloaded (before it is
	// renamed into place). It receives the temp path and dest path.
	Transform func(src, dest string) error
}

// scienceDBBase is the root URL of the PLSDB mirror hosted on ScienceDB.
//
// TODO(user): fill with the real ScienceDB download base once the dataset
// link is available (e.g. "https://www.scidb.cn/s/xxxxxxxx" or the direct
// file base used by the mirror). Files are appended as
// scienceDBBase + "/" + fileName.
const scienceDBBase = "https://www.scidb.cn/PUT_YOUR_DATASET_BASE_HERE"

// figshareFiles returns the official PLSDB Figshare release file set.
func figshareFiles() map[string]DistFile {
	return map[string]DistFile{
		"nuccore.csv": {
			URL: "https://ndownloader.figshare.com/files/49859742", Size: 16972243, Required: true,
		},
		"taxonomy.csv": {
			URL: "https://ndownloader.figshare.com/files/49859727", Size: 2365027, Required: true,
		},
		"biosample.csv": {
			URL: "https://ndownloader.figshare.com/files/49859712", Size: 11700408, Required: true,
		},
		"plsdb_sketch.msh": {
			URL: "https://ndownloader.figshare.com/files/49859763", Size: 593540312, Required: true,
		},
		"sequences.fasta.bz2": {
			URL: "https://ndownloader.figshare.com/files/49859772", Size: 2055633972, Required: true,
			Transform: decompressTransform,
		},
	}
}

// chineseFiles returns the PLSDB file set served from the ScienceDB mirror.
// Sizes are identical to the Figshare release.
func chineseFiles() map[string]DistFile {
	fs := figshareFiles()
	for name, df := range fs {
		df.URL = scienceDBBase + "/" + name
		fs[name] = df
	}
	return fs
}

// decompressTransform decompresses the bz2 FASTA into the final BLAST source.
func decompressTransform(src, dest string) error {
	return decompressBzip2(src, dest)
}

// Files returns the PLSDB file set for the chosen mirror, keyed by the
// destination file name.
func Files(china bool) map[string]DistFile {
	if china {
		return chineseFiles()
	}
	return figshareFiles()
}

// Options configures a download run.
type Options struct {
	Dir   string // destination database directory (created if needed)
	Proxy string // optional explicit proxy URL; empty uses environment defaults
	Segs  int    // number of concurrent Range fragments per large file (<=0 -> auto)
	Force bool   // redownload files that already exist
	Quiet bool   // suppress progress reporting
	China bool   // download from the ScienceDB mirror instead of Figshare
}

// ErrPartial is returned when some files were skipped because they already
// exist but force is false. It is wrapped by Download alongside its own error.
var ErrPartial = fmt.Errorf("one or more files already present; use --force to redownload")

// Download fetches every file in Files() into opts.Dir, builds the BLAST
// database with -parse_seqids and returns the list of files it wrote.
func Download(opts Options) error {
	if err := os.MkdirAll(opts.Dir, 0o755); err != nil {
		return err
	}

	client, err := buildClient(opts)
	if err != nil {
		return err
	}

	segs := opts.Segs
	if segs <= 0 {
		segs = 3
	}

	files := Files(opts.China)
	var wg sync.WaitGroup
	var mu sync.Mutex
	var firstErr error
	skipped := 0

	downloadFile := func(df DistFile) {
		defer wg.Done()
		dest := filepath.Join(opts.Dir, df.Name)
		err := downloadOne(client, dest, df, segs, opts.Quiet)
		mu.Lock()
		defer mu.Unlock()
		if err == errExists && !opts.Force {
			skipped++
			return
		}
		if err != nil && firstErr == nil {
			firstErr = err
		}
	}

	for name, df := range files {
		df.Name = name // the map key is the destination file name
		wg.Add(1)
		go downloadFile(df)
	}
	wg.Wait()

	if firstErr != nil {
		return firstErr
	}

	// Build the BLAST database from the decompressed FASTA.
	fastaPath := filepath.Join(opts.Dir, "sequences.fasta")
	if _, err := os.Stat(fastaPath); err == nil {
		if err := buildBlastDB(fastaPath, opts.Quiet); err != nil {
			return err
		}
	}

	if skipped > 0 {
		return ErrPartial
	}
	return nil
}

// buildClient returns an HTTP client honouring the explicit proxy URL if any,
// otherwise the standard HTTP(S)_PROXY environment variables.
func buildClient(opts Options) (*http.Client, error) {
	transport := &http.Transport{
		MaxIdleConns:          64,
		MaxIdleConnsPerHost:   64,
		MaxConnsPerHost:       0,
		IdleConnTimeout:       90 * time.Second,
		ResponseHeaderTimeout: 60 * time.Second,
	}
	if opts.Proxy != "" {
		pu, err := url.Parse(opts.Proxy)
		if err != nil {
			return nil, fmt.Errorf("invalid --proxy: %w", err)
		}
		transport.Proxy = http.ProxyURL(pu)
	} else {
		transport.Proxy = http.ProxyFromEnvironment
	}
	return &http.Client{Transport: transport, Timeout: 0}, nil
}

// errExists is returned when the destination already exists and force is off.
var errExists = fmt.Errorf("file already exists")

// downloadOne downloads a single file, using Range fragment concurrency for
// large files, and validates the final size against df.Size. It writes to a
// temp file next to dest and renames into place on success.
func downloadOne(client *http.Client, dest string, df DistFile, segs int, quiet bool) error {
	if _, err := os.Stat(dest); err == nil {
		if !quiet {
			fmt.Fprintf(os.Stderr, "Skipping %s (exists)\n", dest)
		}
		return errExists
	}

	tmp := dest + ".dl"
	defer os.Remove(tmp)

	// A Transform decompresses bz2 into the final path; download the raw first.
	work := tmp
	if df.Transform != nil {
		work = tmp + ".raw"
		defer os.Remove(work)
	}

	if df.Size > 8<<20 && segs > 1 {
		if err := downloadRanged(client, work, df, segs, quiet); err != nil {
			return err
		}
	} else {
		if err := downloadLinear(client, work, df, quiet); err != nil {
			return err
		}
	}

	// Verify the expected size when known.
	if df.Size > 0 {
		info, err := os.Stat(work)
		if err != nil {
			return err
		}
		if info.Size() != df.Size {
			return fmt.Errorf("%s: size mismatch: got %d, want %d", df.Name, info.Size(), df.Size)
		}
	}

	if df.Transform != nil {
		if err := df.Transform(work, dest); err != nil {
			return err
		}
	} else {
		if err := os.Rename(work, dest); err != nil {
			return err
		}
	}

	if !quiet {
		fmt.Fprintf(os.Stderr, "Downloaded %s\n", df.Name)
	}
	return nil
}

// downloadLinear fetches a whole file over a single connection with progress.
func downloadLinear(client *http.Client, dest string, df DistFile, quiet bool) error {
	out, err := os.Create(dest)
	if err != nil {
		return err
	}
	defer out.Close()

	resp, err := client.Get(df.URL)
	if err != nil {
		return err
	}
	defer resp.Body.Close()
	if resp.StatusCode != http.StatusOK {
		return fmt.Errorf("%s: HTTP %d", df.Name, resp.StatusCode)
	}

	buf := make([]byte, 256*1024)
	var written int64
	for {
		n, rerr := resp.Body.Read(buf)
		if n > 0 {
			if _, werr := out.Write(buf[:n]); werr != nil {
				return werr
			}
			written += int64(n)
			if !quiet {
				printProgress(df.Name, written, df.Size)
			}
		}
		if rerr == io.EOF {
			break
		}
		if rerr != nil {
			return rerr
		}
	}
	if !quiet {
		fmt.Fprintln(os.Stderr)
	}
	return out.Sync()
}

// downloadRanged fetches a file using seg concurrent HTTP Range fragments.
func downloadRanged(client *http.Client, dest string, df DistFile, segs int, quiet bool) error {
	size := df.Size
	if size <= 0 {
		return fmt.Errorf("%s: cannot fragment download of unknown size", df.Name)
	}

	// Probe that the server actually honours Range requests.
	if !supportsRange(client, df.URL) {
		return downloadLinear(client, dest, df, quiet)
	}

	parts := make([]string, segs)
	var wg sync.WaitGroup
	var mu sync.Mutex
	var firstErr error

	chunk := (size + int64(segs) - 1) / int64(segs)
	for i := 0; i < segs; i++ {
		start := int64(i) * chunk
		end := start + chunk - 1
		if end > size-1 {
			end = size - 1
		}
		partPath := fmt.Sprintf("%s.part%d", dest, i)
		parts[i] = partPath

		wg.Add(1)
		go func(s, e int64, part string) {
			defer wg.Done()
			var werr error
			defer func() {
				if werr != nil {
					mu.Lock()
					if firstErr == nil {
						firstErr = werr
					}
					mu.Unlock()
				}
			}()
			if werr = fetchRange(client, part, df, s, e); werr != nil {
				return
			}
			// Verify the fragment written as many bytes as requested.
			info, serr := os.Stat(part)
			if serr != nil {
				werr = serr
				return
			}
			want := e - s + 1
			if info.Size() != want {
				werr = fmt.Errorf("%s: fragment %d-%d size %d != %d", df.Name, s, e, info.Size(), want)
			}
		}(start, end, partPath)
	}
	wg.Wait()
	if firstErr != nil {
		return firstErr
	}

	// Concatenate the fragments into dest.
	out, err := os.Create(dest)
	if err != nil {
		return err
	}
	for _, p := range parts {
		f, ferr := os.Open(p)
		if ferr != nil {
			out.Close()
			return ferr
		}
		if _, cerr := io.Copy(out, f); cerr != nil {
			f.Close()
			out.Close()
			return cerr
		}
		f.Close()
		os.Remove(p)
	}
	if !quiet {
		fmt.Fprintf(os.Stderr, "Downloaded %s (%d bytes)\n", df.Name, size)
	}
	return out.Close()
}

// supportsRange reports whether the server responds with 206 to a Range probe.
func supportsRange(client *http.Client, url string) bool {
	req, _ := http.NewRequestWithContext(context.Background(), http.MethodGet, url, nil)
	req.Header.Set("Range", "bytes=0-0")
	resp, err := client.Do(req)
	if err != nil {
		return false
	}
	defer resp.Body.Close()
	io.Copy(io.Discard, resp.Body)
	return resp.StatusCode == http.StatusPartialContent
}

// fetchRange downloads the byte range [start,end] to part.
func fetchRange(client *http.Client, part string, df DistFile, start, end int64) error {
	req, err := http.NewRequestWithContext(context.Background(), http.MethodGet, df.URL, nil)
	if err != nil {
		return err
	}
	req.Header.Set("Range", fmt.Sprintf("bytes=%d-%d", start, end))
	resp, err := client.Do(req)
	if err != nil {
		return err
	}
	defer resp.Body.Close()
	if resp.StatusCode != http.StatusPartialContent && resp.StatusCode != http.StatusOK {
		return fmt.Errorf("%s: range HTTP %d", df.Name, resp.StatusCode)
	}

	out, err := os.Create(part)
	if err != nil {
		return err
	}
	defer out.Close()
	_, err = io.Copy(out, resp.Body)
	return err
}

// decompressBzip2 decompresses a plain bzip2 stream (no tar) into dest.
func decompressBzip2(src, dest string) error {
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

	br := bzip2.NewReader(in)
	if _, err := io.Copy(out, br); err != nil {
		return err
	}
	return out.Sync()
}

// buildBlastDB runs makeblastdb -parse_seqids so sequence-ID filtering via
// -seqidlist works against the PLSDB BLAST database.
func buildBlastDB(fastaPath string, quiet bool) error {
	dir := filepath.Dir(fastaPath)
	base := filepath.Join(dir, "sequences")

	mkdb, err := exec.LookPath("makeblastdb")
	if err != nil {
		return fmt.Errorf("makeblastdb not found in PATH: %w", err)
	}

	args := []string{"-in", fastaPath, "-dbtype", "nucl", "-parse_seqids", "-out", base}
	if quiet {
		args = append(args, "-logfile", os.DevNull)
	}
	cmd := exec.Command(mkdb, args...)
	raw, rerr := cmd.CombinedOutput()
	if rerr != nil {
		os.Stderr.Write(raw)
		return fmt.Errorf("makeblastdb failed: %w", rerr)
	}
	if !quiet {
		os.Stderr.Write(raw)
	}
	return nil
}

// printProgress renders a simple inline progress bar for a linear download.
func printProgress(name string, done, total int64) {
	pct := float64(done) / float64(total) * 100
	fmt.Fprintf(os.Stderr, "\r%s: %6.2f%% (%d/%d bytes)", name, pct, done, total)
}