package plasmid

import (
	"bufio"
	"encoding/csv"
	"errors"
	"io"
	"os"
	"path/filepath"
	"regexp"
	"strings"
)

// Meta holds per-plasmid metadata loaded from a PLSDB-style nuccore.csv.
type Meta struct {
	Accession   string
	Description string
	Topology    string // circular / linear
	Length      int
	// Linked metadata (populated by LoadAllMetadata across taxonomy.csv and
	// biosample.csv). Left empty when the auxiliary files are not present.
	TaxonomyUID  string
	BioSampleUID string
	Species      string // structural host species (e.g. "Escherichia coli")
	Country      string // sample origin country (biosample LOCATION_name)
	Ecosystem    string // sample ecological context (biosample ECOSYSTEM_tags)
}

var hostRe = regexp.MustCompile(`(?i)^(.+?)\s+(?:strain|str\.|subsp\.)?\s*(?:plasmid\s+)?`)

// HostFromDescription extracts a short host organism from a plasmid
// description such as "Escherichia coli strain UTME-10 plasmid pX, complete sequence".
// It returns the genus+species portion when detectable, else "".
func HostFromDescription(desc string) string {
	// Normalize common prefixes
	lower := strings.ToLower(desc)
	if idx := strings.Index(lower, " strain "); idx > 0 {
		return desc[:idx]
	}
	if idx := strings.Index(lower, " str. "); idx > 0 {
		return desc[:idx]
	}
	if idx := strings.Index(lower, " subsp. "); idx > 0 {
		return desc[:idx]
	}
	// Take first two words as genus+species when they look like a binomial.
	fields := strings.Fields(desc)
	if len(fields) >= 2 {
		return fields[0] + " " + fields[1]
	}
	return ""
}

// LoadMeta reads a PLSDB nuccore.csv and returns metadata keyed by accession.
// The file is optional; on error an empty map is returned.
func LoadMeta(path string) map[string]Meta {
	meta := make(map[string]Meta)
	f, err := os.Open(path)
	if err != nil {
		return meta
	}
	defer f.Close()

	r := csv.NewReader(bufio.NewReader(f))
	r.ReuseRecord = true
	header, err := r.Read()
	if err != nil {
		return meta
	}
	idx := make(map[string]int)
	for i, h := range header {
		idx[h] = i
	}
	accIdx, ok1 := idx["NUCCORE_ACC"]
	descIdx, ok2 := idx["NUCCORE_Description"]
	topoIdx, ok3 := idx["NUCCORE_Topology"]
	lenIdx, ok4 := idx["NUCCORE_Length"]
	taxIdx, okTax := idx["TAXONOMY_UID"]
	bioIdx, okBio := idx["BIOSAMPLE_UID"]
	if !ok1 {
		return meta
	}
	for {
		rec, err := r.Read()
		if errors.Is(err, io.EOF) {
			break
		}
		if err != nil {
			continue
		}
		acc := rec[accIdx]
		if acc == "" {
			continue
		}
		m := Meta{Accession: acc}
		if ok2 && descIdx < len(rec) {
			m.Description = rec[descIdx]
		}
		if ok3 && topoIdx < len(rec) {
			m.Topology = strings.TrimSpace(rec[topoIdx])
		}
		if ok4 && lenIdx < len(rec) {
			n := 0
			for _, c := range rec[lenIdx] {
				if c >= '0' && c <= '9' {
					n = n*10 + int(c-'0')
				}
			}
			m.Length = n
		}
		if okTax && taxIdx < len(rec) {
			m.TaxonomyUID = strings.TrimSpace(rec[taxIdx])
		}
		if okBio && bioIdx < len(rec) {
			m.BioSampleUID = strings.TrimSpace(rec[bioIdx])
		}
		meta[acc] = m
	}
	return meta
}

// LoadAllMetadata loads nuccore.csv plus the linked taxonomy.csv and
// biosample.csv from the same directory (when present), enriching each
// plasmid with structural host species, sample origin country and
// ecological context. When the auxiliary files are absent it behaves like
// LoadMeta alone.
func LoadAllMetadata(dbDir string) map[string]Meta {
	meta := LoadMeta(filepath.Join(dbDir, "nuccore.csv"))
	if len(meta) == 0 {
		return meta
	}

	speciesByTax := loadTaxonomy(filepath.Join(dbDir, "taxonomy.csv"))
	country := make(map[string]string)   // bioSampleUID -> country
	ecosystem := make(map[string]string) // bioSampleUID -> ecosystem
	bsTaxUID := make(map[string]string)  // bioSampleUID -> taxonomyUID
	if rows := loadBiosample(filepath.Join(dbDir, "biosample.csv")); len(rows) > 0 {
		for uid, b := range rows {
			country[uid] = b.Country
			ecosystem[uid] = b.Ecosystem
			bsTaxUID[uid] = b.TaxonomyUID
		}
	}

	for acc, m := range meta {
		// Resolve the taxonomy UID used to look up the structural species.
		// Prefer the biosample lineage, then the nuccore column directly.
		var taxUID string
		if m.BioSampleUID != "" {
			taxUID = bsTaxUID[normUID(m.BioSampleUID)]
		}
		if taxUID == "" {
			taxUID = m.TaxonomyUID
		}
		if sp, ok := speciesByTax[normUID(taxUID)]; ok && sp != "" {
			m.Species = prettySpecies(sp)
		}
		if m.BioSampleUID != "" {
			bs := normUID(m.BioSampleUID)
			m.Country = country[bs]
			m.Ecosystem = ecosystem[bs]
		}
		meta[acc] = m
	}
	return meta
}

// prettySpecies converts a NCBI species like "Escherichia_coli" into the
// human-readable "Escherichia coli".
func prettySpecies(s string) string {
	return strings.ReplaceAll(s, "_", " ")
}

// normUID normalises a numeric UID for cross-file matching. NCBI-style CSV
// dumps write the same taxonomy/sample id inconsistently (562 vs 562.0), so
// it is compared after stripping any trailing ".0".
func normUID(s string) string {
	s = strings.TrimSpace(s)
	if strings.HasSuffix(s, ".0") {
		s = s[:len(s)-2]
	}
	return s
}

type biosampleRow struct {
	TaxonomyUID string
	Country     string
	Ecosystem   string
}

func loadBiosample(path string) map[string]biosampleRow {
	out := make(map[string]biosampleRow)
	f, err := os.Open(path)
	if err != nil {
		return out
	}
	defer f.Close()
	r := csv.NewReader(bufio.NewReader(f))
	r.ReuseRecord = true
	header, err := r.Read()
	if err != nil {
		return out
	}
	idx := make(map[string]int)
	for i, h := range header {
		idx[h] = i
	}
	uidIdx := idx["BIOSAMPLE_UID"]
	taxIdx := idx["BIOSAMPLE_taxonomy"]
	locIdx := idx["LOCATION_name"]
	eciIdx := idx["ECOSYSTEM_tags"]
	for {
		rec, err := r.Read()
		if errors.Is(err, io.EOF) {
			break
		}
		if err != nil {
			continue
		}
		if uidIdx >= len(rec) {
			continue
		}
		uid := normUID(rec[uidIdx])
		if uid == "" {
			continue
		}
		row := biosampleRow{}
		if taxIdx < len(rec) {
			row.TaxonomyUID = normUID(rec[taxIdx])
		}
		if locIdx < len(rec) {
			row.Country = strings.TrimSpace(rec[locIdx])
		}
		if eciIdx < len(rec) {
			row.Ecosystem = strings.TrimSpace(rec[eciIdx])
		}
		out[uid] = row
	}
	return out
}

func loadTaxonomy(path string) map[string]string {
	out := make(map[string]string)
	f, err := os.Open(path)
	if err != nil {
		return out
	}
	defer f.Close()
	r := csv.NewReader(bufio.NewReader(f))
	r.ReuseRecord = true
	header, err := r.Read()
	if err != nil {
		return out
	}
	idx := make(map[string]int)
	for i, h := range header {
		idx[h] = i
	}
	uidIdx := idx["TAXONOMY_UID"]
	spIdx := idx["TAXONOMY_species"]
	for {
		rec, err := r.Read()
		if errors.Is(err, io.EOF) {
			break
		}
		if err != nil {
			continue
		}
		if uidIdx >= len(rec) || spIdx >= len(rec) {
			continue
		}
		uid := normUID(rec[uidIdx])
		if uid == "" {
			continue
		}
		out[uid] = strings.TrimSpace(rec[spIdx])
	}
	return out
}
