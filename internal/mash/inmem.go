package mash

import (
	"bufio"
	"cmp"
	"encoding/binary"
	"fmt"
	"math"
	"math/bits"
	"os"
	"slices"
	"strings"
)

const defaultMashSeed uint32 = 42

// Screener holds a Mash .msh plasmid database in memory as an inverted index
// from 64-bit MinHash values to plasmid sketch indices, allowing a batch of
// genomes to be screened without reloading the .msh file per genome.
type Screener struct {
	KmerSize     int
	HashSeed     uint32
	NonCanonical bool

	accessions []string
	lengths    []uint64
	totals     []uint32

	// Inverted index: hash -> slice of sketch indices stored in a single flat
	// CSR array to minimize GC pointer scanning and memory overhead.
	hashToRange map[uint64]uint64 // packed (offset << 24) | count
	postings    []uint32
}

// LoadScreener parses a Mash v2.x Cap'n Proto .msh file (supporting both
// single-segment and multi-segment files, and both referenceListOld and
// referenceList) and builds an in-memory inverted index. When maxLen > 0,
// reference sketches with sequence length > maxLen are skipped.
func LoadScreener(mshPath string, maxLen uint64) (*Screener, error) {
	data, err := os.ReadFile(mshPath)
	if err != nil {
		return nil, err
	}
	r, err := newCapnpReader(data)
	if err != nil {
		return nil, fmt.Errorf("parse msh %s: %w", mshPath, err)
	}

	rseg, rwidx, rdata, rptrs, ok := r.readStruct(0, 0)
	if !ok {
		return nil, fmt.Errorf("empty Cap'n Proto root struct in %s", mshPath)
	}

	var dw0, dw1, dw2 uint64
	if rdata >= 1 {
		dw0 = r.word(rseg, rwidx)
	}
	if rdata >= 2 {
		dw1 = r.word(rseg, rwidx+1)
	}
	if rdata >= 3 {
		dw2 = r.word(rseg, rwidx+2)
	}

	kmerSize := int(uint32(dw0))
	if kmerSize <= 0 || kmerSize > 32 {
		return nil, fmt.Errorf("unsupported k-mer size %d in %s", kmerSize, mshPath)
	}
	flags := uint32(dw1 >> 32)
	nonCanonical := (flags & 2) != 0
	hashSeed := uint32(dw2>>32) ^ defaultMashSeed

	ptrBase := rwidx + rdata

	// Mash v2.1 writes sketches in Pointer 0 (referenceListOld);
	// Mash v2.2/2.3 writes sketches in Pointer 3 (referenceList) or Pointer 0.
	// Check Pointer 3 first, then Pointer 0.
	var (
		lsSeg  int
		lsWidx int
		lsPtr  uint64
		found  bool
	)
	for _, refPtrIdx := range []int{3, 0} {
		if rptrs <= refPtrIdx {
			continue
		}
		rlSeg, rlWidx, rlData, rlPtrs, ok := r.readStruct(rseg, ptrBase+refPtrIdx)
		if !ok || rlPtrs < 1 {
			continue
		}
		s, w, p, ok := r.resolvePtr(rlSeg, rlWidx+rlData)
		if !ok || (p&3) != 1 || ((p>>32)&7) != 7 {
			continue
		}
		tag := r.word(s, w)
		cnt := int((tag >> 2) & 0x3FFFFFFF)
		if cnt > 0 {
			lsSeg, lsWidx, lsPtr, found = s, w, p, true
			break
		}
	}
	if !found {
		return nil, fmt.Errorf("no sketches found in %s", mshPath)
	}
	_ = lsPtr

	tag := r.word(lsSeg, lsWidx)
	elemCount := int((tag >> 2) & 0x3FFFFFFF)
	elemData := int((tag >> 32) & 0xFFFF)
	elemPtrs := int((tag >> 48) & 0xFFFF)
	stride := elemData + elemPtrs

	sc := &Screener{
		KmerSize:     kmerSize,
		HashSeed:     hashSeed,
		NonCanonical: nonCanonical,
		accessions:   make([]string, 0, elemCount),
		lengths:      make([]uint64, 0, elemCount),
		totals:       make([]uint32, 0, elemCount),
	}

	// Pass 1: count occurrences per hash to size the flat CSR postings array.
	counts := make(map[uint64]uint32, elemCount*24)
	type rawEntry struct {
		acc    string
		length uint64
		hashes []uint64
	}
	entries := make([]rawEntry, 0, elemCount)
	totalPostings := 0

	for idx := 0; idx < elemCount; idx++ {
		ew := lsWidx + 1 + idx*stride
		var seqLen uint64
		if elemData >= 2 {
			seqLen = r.word(lsSeg, ew+1)
		} else if elemData >= 1 {
			seqLen = r.word(lsSeg, ew) & 0xFFFFFFFF
		}
		ep := ew + elemData

		// Mash v2.1 ReferenceOld (elemPtrs >= 6): ptr 2=name, 3=comment, 4=hashes32, 5=hashes64
		// Mash v2.2+ Reference (elemPtrs == 4 or 5): ptr 0=name, 1=comment, 2=hashes32, 3=hashes64
		var name, comment string
		var hashes []uint64
		if elemPtrs >= 6 {
			name = r.readText(lsSeg, ep+2)
			comment = r.readText(lsSeg, ep+3)
			hashes = r.readU64List(lsSeg, ep+5)
			if len(hashes) == 0 {
				if h32 := r.readU32List(lsSeg, ep+4); len(h32) > 0 {
					hashes = make([]uint64, len(h32))
					for i, v := range h32 {
						hashes[i] = uint64(v)
					}
				}
			}
		} else {
			if elemPtrs >= 1 {
				name = r.readText(lsSeg, ep+0)
			}
			if elemPtrs >= 2 {
				comment = r.readText(lsSeg, ep+1)
			}
			if elemPtrs >= 4 {
				hashes = r.readU64List(lsSeg, ep+3)
			}
			if len(hashes) == 0 && elemPtrs >= 3 {
				if h32 := r.readU32List(lsSeg, ep+2); len(h32) > 0 {
					hashes = make([]uint64, len(h32))
					for i, v := range h32 {
						hashes[i] = uint64(v)
					}
				}
			}
		}
		acc := extractAccession(name)
		if acc == "" {
			acc = extractAccession(comment)
		}
		if acc == "" {
			acc = strings.TrimSpace(name)
		}
		if len(hashes) == 0 || acc == "" {
			continue
		}
		if maxLen > 0 && seqLen > maxLen {
			continue
		}
		entries = append(entries, rawEntry{acc: acc, length: seqLen, hashes: hashes})
		for _, h := range hashes {
			counts[h]++
		}
		totalPostings += len(hashes)
	}

	if len(entries) == 0 {
		return nil, fmt.Errorf("parsed 0 valid plasmid sketches from %s", mshPath)
	}

	sc.accessions = make([]string, len(entries))
	sc.lengths = make([]uint64, len(entries))
	sc.totals = make([]uint32, len(entries))
	sc.hashToRange = make(map[uint64]uint64, len(counts))
	sc.postings = make([]uint32, totalPostings)

	// Assign CSR offsets.
	cursor := make(map[uint64]uint32, len(counts))
	var off uint64
	for h, cnt := range counts {
		sc.hashToRange[h] = (off << 24) | uint64(cnt)
		cursor[h] = uint32(off)
		off += uint64(cnt)
	}

	for i, e := range entries {
		sc.accessions[i] = e.acc
		sc.lengths[i] = e.length
		sc.totals[i] = uint32(len(e.hashes))
		sid := uint32(i)
		for _, h := range e.hashes {
			pos := cursor[h]
			sc.postings[pos] = sid
			cursor[h] = pos + 1
		}
	}

	return sc, nil
}

// NumSketches returns the number of plasmid sketches loaded in memory.
func (s *Screener) NumSketches() int { return len(s.accessions) }

// NumHashes returns the number of distinct MinHash values indexed.
func (s *Screener) NumHashes() int { return len(s.hashToRange) }

// ScreenFASTA screens a plain FASTA file against the in-memory plasmid index
// using Mash containment identity and optional winner-takes-all deduplication.
// Safe for concurrent calls across multiple goroutines.
func (s *Screener) ScreenFASTA(fastaPath string, minIdentity float64, winner bool) ([]Candidate, error) {
	f, err := os.Open(fastaPath)
	if err != nil {
		return nil, err
	}
	defer f.Close()

	k := s.KmerSize
	seed := s.HashSeed
	nonCanon := s.NonCanonical

	// seenHashes records each distinct indexed hash observed in the query genome.
	seenHashes := make(map[uint64]struct{}, 4096)
	shared := make([]uint32, len(s.accessions))
	var touched []uint32

	// Precompute ASCII -> uppercase DNA and complement lookup tables.
	var upperLUT, compLUT [256]byte
	upperLUT['A'], upperLUT['a'] = 'A', 'A'
	upperLUT['C'], upperLUT['c'] = 'C', 'C'
	upperLUT['G'], upperLUT['g'] = 'G', 'G'
	upperLUT['T'], upperLUT['t'] = 'T', 'T'
	compLUT['A'] = 'T'
	compLUT['C'] = 'G'
	compLUT['G'] = 'C'
	compLUT['T'] = 'A'

	seqBuf := make([]byte, 0, 256*1024)
	rcBuf := make([]byte, 0, 256*1024)

	flushContig := func() {
		n := len(seqBuf)
		if n < k {
			seqBuf = seqBuf[:0]
			return
		}
		// Build full reverse-complement once per contig so every k-mer comparison
		// is a zero-copy slice compare without shifting buffers per base.
		if !nonCanon {
			if cap(rcBuf) < n {
				rcBuf = make([]byte, n)
			} else {
				rcBuf = rcBuf[:n]
			}
			for i := 0; i < n; i++ {
				rcBuf[n-1-i] = compLUT[seqBuf[i]]
			}
		}

		validRun := 0
		for i := 0; i < n; i++ {
			if seqBuf[i] == 0 {
				validRun = 0
				continue
			}
			validRun++
			if validRun < k {
				continue
			}
			start := i - k + 1
			fwd := seqBuf[start : i+1]
			target := fwd
			if !nonCanon {
				rcStart := n - 1 - i
				rc := rcBuf[rcStart : rcStart+k]
				for j := 0; j < k; j++ {
					if rc[j] != fwd[j] {
						if rc[j] < fwd[j] {
							target = rc
						}
						break
					}
				}
			}
			h := murmurHash3X64_128Low(target, seed)
			rng, ok := s.hashToRange[h]
			if !ok {
				continue
			}
			if _, dup := seenHashes[h]; dup {
				continue
			}
			seenHashes[h] = struct{}{}
			pStart := rng >> 24
			pCnt := rng & 0xFFFFFF
			for _, sid := range s.postings[pStart : pStart+pCnt] {
				if shared[sid] == 0 {
					touched = append(touched, sid)
				}
				shared[sid]++
			}
		}
		seqBuf = seqBuf[:0]
	}

	br := bufio.NewReaderSize(f, 256*1024)
	for {
		line, err := br.ReadSlice('\n')
		if len(line) > 0 {
			if line[0] == '>' {
				flushContig()
			} else {
				for _, b := range line {
					if b == '\n' || b == '\r' || b == ' ' || b == '\t' {
						continue
					}
					seqBuf = append(seqBuf, upperLUT[b])
				}
			}
		}
		if err != nil {
			if err == bufio.ErrBufferFull {
				continue
			}
			break
		}
	}
	flushContig()

	if len(touched) == 0 {
		return nil, nil
	}

	counts := shared
	if winner {
		// Precompute initial identity ratios for tie-breaking (higher score,
		// then larger plasmid length, then lower sketch index).
		scores := make(map[uint32]float64, len(touched))
		for _, sid := range touched {
			scores[sid] = float64(shared[sid]) / float64(s.totals[sid])
		}
		winShared := make([]uint32, len(s.accessions))
		for h := range seenHashes {
			rng := s.hashToRange[h]
			start := rng >> 24
			cnt := rng & 0xFFFFFF
			ps := s.postings[start : start+cnt]
			best := ps[0]
			bestScore := scores[best]
			bestLen := s.lengths[best]
			for _, sid := range ps[1:] {
				sc := scores[sid]
				if sc > bestScore || (sc == bestScore && (s.lengths[sid] > bestLen || (s.lengths[sid] == bestLen && sid < best))) {
					best = sid
					bestScore = sc
					bestLen = s.lengths[sid]
				}
			}
			winShared[best]++
		}
		counts = winShared
	}

	invK := 1.0 / float64(k)
	bestByAcc := make(map[string]float64)
	for _, sid := range touched {
		sh := counts[sid]
		if sh == 0 {
			continue
		}
		ident := math.Pow(float64(sh)/float64(s.totals[sid]), invK)
		if ident < minIdentity {
			continue
		}
		acc := s.accessions[sid]
		if prev, ok := bestByAcc[acc]; !ok || ident > prev {
			bestByAcc[acc] = ident
		}
	}

	sorted := make([]Candidate, 0, len(bestByAcc))
	for acc, ident := range bestByAcc {
		sorted = append(sorted, Candidate{Accession: acc, Identity: ident})
	}
	slices.SortFunc(sorted, func(a, b Candidate) int {
		if a.Identity != b.Identity {
			return cmp.Compare(b.Identity, a.Identity)
		}
		return cmp.Compare(a.Accession, b.Accession)
	})
	return sorted, nil
}

// murmurHash3X64_128Low computes the lower 64-bit word of MurmurHash3_x64_128,
// matching Mash's exact 64-bit k-mer hash.
func murmurHash3X64_128Low(data []byte, seed uint32) uint64 {
	const (
		c1 uint64 = 0x87c37b91114253d5
		c2 uint64 = 0x4cf5ad432745937f
	)
	h1 := uint64(seed)
	h2 := uint64(seed)
	n := len(data)
	nblocks := n / 16

	for i := 0; i < nblocks; i++ {
		off := i * 16
		k1 := binary.LittleEndian.Uint64(data[off : off+8])
		k2 := binary.LittleEndian.Uint64(data[off+8 : off+16])

		k1 *= c1
		k1 = bits.RotateLeft64(k1, 31)
		k1 *= c2
		h1 ^= k1
		h1 = bits.RotateLeft64(h1, 27)
		h1 += h2
		h1 = h1*5 + 0x52dce729

		k2 *= c2
		k2 = bits.RotateLeft64(k2, 33)
		k2 *= c1
		h2 ^= k2
		h2 = bits.RotateLeft64(h2, 31)
		h2 += h1
		h2 = h2*5 + 0x38495ab5
	}

	tail := data[nblocks*16:]
	var k1, k2 uint64
	switch len(tail) {
	case 15:
		k2 ^= uint64(tail[14]) << 48
		fallthrough
	case 14:
		k2 ^= uint64(tail[13]) << 40
		fallthrough
	case 13:
		k2 ^= uint64(tail[12]) << 32
		fallthrough
	case 12:
		k2 ^= uint64(tail[11]) << 24
		fallthrough
	case 11:
		k2 ^= uint64(tail[10]) << 16
		fallthrough
	case 10:
		k2 ^= uint64(tail[9]) << 8
		fallthrough
	case 9:
		k2 ^= uint64(tail[8])
		k2 *= c2
		k2 = bits.RotateLeft64(k2, 33)
		k2 *= c1
		h2 ^= k2
		fallthrough
	case 8:
		k1 ^= uint64(tail[7]) << 56
		fallthrough
	case 7:
		k1 ^= uint64(tail[6]) << 48
		fallthrough
	case 6:
		k1 ^= uint64(tail[5]) << 40
		fallthrough
	case 5:
		k1 ^= uint64(tail[4]) << 32
		fallthrough
	case 4:
		k1 ^= uint64(tail[3]) << 24
		fallthrough
	case 3:
		k1 ^= uint64(tail[2]) << 16
		fallthrough
	case 2:
		k1 ^= uint64(tail[1]) << 8
		fallthrough
	case 1:
		k1 ^= uint64(tail[0])
		k1 *= c1
		k1 = bits.RotateLeft64(k1, 31)
		k1 *= c2
		h1 ^= k1
	}

	h1 ^= uint64(n)
	h2 ^= uint64(n)
	h1 += h2
	h2 += h1

	h1 = fmix64(h1)
	h2 = fmix64(h2)
	h1 += h2
	return h1
}

func fmix64(k uint64) uint64 {
	k ^= k >> 33
	k *= 0xff51afd7ed558ccd
	k ^= k >> 33
	k *= 0xc4ceb9fe1a85ec53
	k ^= k >> 33
	return k
}

// --- Minimal Cap'n Proto reader (multi-segment + far/double-far pointers) ---

type capnpReader struct {
	segments [][]byte
}

func newCapnpReader(data []byte) (*capnpReader, error) {
	if len(data) < 8 {
		return nil, fmt.Errorf("truncated capnp header")
	}
	segCount := int(binary.LittleEndian.Uint32(data[0:4])) + 1
	if segCount <= 0 || segCount > 100000 {
		return nil, fmt.Errorf("invalid segment count %d", segCount)
	}
	headerWords := (segCount + 2) / 2 // 4 + 4*segCount rounded up to 8-byte words
	offset := headerWords * 8
	if offset > len(data) {
		return nil, fmt.Errorf("truncated segment table")
	}
	segs := make([][]byte, segCount)
	for i := 0; i < segCount; i++ {
		words := int(binary.LittleEndian.Uint32(data[4+i*4 : 8+i*4]))
		sz := words * 8
		if offset+sz > len(data) {
			return nil, fmt.Errorf("truncated segment %d", i)
		}
		segs[i] = data[offset : offset+sz]
		offset += sz
	}
	return &capnpReader{segments: segs}, nil
}

func (r *capnpReader) word(seg, widx int) uint64 {
	if seg < 0 || seg >= len(r.segments) {
		return 0
	}
	b := r.segments[seg]
	off := widx * 8
	if off < 0 || off+8 > len(b) {
		return 0
	}
	return binary.LittleEndian.Uint64(b[off : off+8])
}

func (r *capnpReader) resolvePtr(seg, widx int) (tSeg int, tWidx int, ptr uint64, ok bool) {
	p := r.word(seg, widx)
	if p == 0 {
		return 0, 0, 0, false
	}
	kind := p & 3
	if kind == 2 { // Far pointer
		doubleFar := ((p >> 2) & 1) != 0
		padOff := int((p >> 3) & 0x1FFFFFFF)
		targetSeg := int(p >> 32)
		if !doubleFar {
			padWord := r.word(targetSeg, padOff)
			if padWord == 0 {
				return 0, 0, 0, false
			}
			rel := int(int32(uint32(padWord)) >> 2)
			return targetSeg, padOff + 1 + rel, padWord, true
		}
		// Double-far pointer: landing pad holds [farPtr, tagPtr]
		far2 := r.word(targetSeg, padOff)
		tagWord := r.word(targetSeg, padOff+1)
		finalOff := int((far2 >> 3) & 0x1FFFFFFF)
		finalSeg := int(far2 >> 32)
		return finalSeg, finalOff, tagWord, true
	}
	rel := int(int32(uint32(p)) >> 2)
	return seg, widx + 1 + rel, p, true
}

func (r *capnpReader) readStruct(seg, widx int) (tSeg, tWidx, dataWords, ptrWords int, ok bool) {
	s, w, p, ok := r.resolvePtr(seg, widx)
	if !ok || (p&3) != 0 {
		return 0, 0, 0, 0, false
	}
	return s, w, int((p >> 32) & 0xFFFF), int((p >> 48) & 0xFFFF), true
}

func (r *capnpReader) readText(seg, widx int) string {
	s, w, p, ok := r.resolvePtr(seg, widx)
	if !ok || (p&3) != 1 || ((p>>32)&7) != 2 {
		return ""
	}
	n := int(p >> 35)
	if n <= 1 || s < 0 || s >= len(r.segments) {
		return ""
	}
	off := w * 8
	end := off + n - 1 // exclude trailing NUL
	if off < 0 || end > len(r.segments[s]) {
		return ""
	}
	return string(r.segments[s][off:end])
}

func (r *capnpReader) readU64List(seg, widx int) []uint64 {
	s, w, p, ok := r.resolvePtr(seg, widx)
	if !ok || (p&3) != 1 || ((p>>32)&7) != 5 {
		return nil
	}
	n := int(p >> 35)
	if n <= 0 || s < 0 || s >= len(r.segments) {
		return nil
	}
	b := r.segments[s]
	off := w * 8
	if off < 0 || off+n*8 > len(b) {
		return nil
	}
	out := make([]uint64, n)
	for i := 0; i < n; i++ {
		out[i] = binary.LittleEndian.Uint64(b[off+i*8 : off+(i+1)*8])
	}
	return out
}

func (r *capnpReader) readU32List(seg, widx int) []uint32 {
	s, w, p, ok := r.resolvePtr(seg, widx)
	if !ok || (p&3) != 1 || ((p>>32)&7) != 4 {
		return nil
	}
	n := int(p >> 35)
	if n <= 0 || s < 0 || s >= len(r.segments) {
		return nil
	}
	b := r.segments[s]
	off := w * 8
	if off < 0 || off+n*4 > len(b) {
		return nil
	}
	out := make([]uint32, n)
	for i := 0; i < n; i++ {
		out[i] = binary.LittleEndian.Uint32(b[off+i*4 : off+(i+1)*4])
	}
	return out
}
