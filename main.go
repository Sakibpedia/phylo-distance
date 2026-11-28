package main

import (
	"bufio"
	"encoding/json"
	"fmt"
	"math"
	"os"
	"sort"
	"strconv"
	"strings"
)

var (
	_ = bufio.NewScanner
	_ = json.Marshal
	_ = math.Max
	_ = sort.Strings
	_ = strconv.Itoa
)

type Fasta struct {
	ID  string `json:"id"`
	Seq string `json:"sequence"`
}

func readFasta(path string) ([]Fasta, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	var out []Fasta
	var current *Fasta
	scanner := bufio.NewScanner(f)
	for scanner.Scan() {
		line := strings.TrimSpace(scanner.Text())
		if strings.HasPrefix(line, ">") {
			out = append(out, Fasta{ID: strings.TrimSpace(line[1:])})
			current = &out[len(out)-1]
			continue
		}
		if current != nil && line != "" {
			current.Seq += strings.ToUpper(line)
		}
	}
	return out, scanner.Err()
}

func firstSeq(path string) (Fasta, error) {
	items, err := readFasta(path)
	if err != nil {
		return Fasta{}, err
	}
	if len(items) == 0 {
		return Fasta{}, fmt.Errorf("no sequences in %s", path)
	}
	return items[0], nil
}

func emit(v any) {
	b, _ := json.MarshalIndent(v, "", "  ")
	fmt.Println(string(b))
}

func die(err error) {
	if err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(1)
	}
}

func usage(tool string) {
	fmt.Printf("usage: %s <input.fasta>\n", tool)
	os.Exit(2)
}

func pDistance(a, b string) float64 {
	if len(a) != len(b) || len(a) == 0 {
		return -1
	}
	diff := 0
	for i := range a {
		if a[i] != b[i] {
			diff++
		}
	}
	return float64(diff) / float64(len(a))
}

func jukesCantor(p float64) float64 {
	if p < 0 || p >= 0.75 {
		return -1
	}
	return -0.75 * math.Log(1-4*p/3)
}

func distanceMatrix(records []Fasta) [][]float64 {
	out := make([][]float64, len(records))
	for i := range out {
		out[i] = make([]float64, len(records))
		for j := range out[i] {
			out[i][j] = pDistance(records[i].Seq, records[j].Seq)
		}
	}
	return out
}

func main() {
	if len(os.Args) < 3 {
		fmt.Println("usage: phylo-distance <a.fasta> <b.fasta> [correct]")
		os.Exit(2)
	}
	a, err := firstSeq(os.Args[1]); die(err)
	b, err := firstSeq(os.Args[2]); die(err)
	p := pDistance(a.Seq, b.Seq)
	if len(os.Args) > 3 && os.Args[3] == "correct" {
		emit(map[string]any{"p_distance": p, "jukes_cantor": jukesCantor(p)})
	} else {
		emit(map[string]any{"p_distance": p})
	}
}
