package main

import "testing"

func TestDistances(t *testing.T) {
	if pDistance("ACGT", "ACGA") != 0.25 {
		t.Fatal("p-distance wrong")
	}
	if jukesCantor(0.1) <= 0 || jukesCantor(0.8) >= 0 {
		t.Fatal("Jukes-Cantor wrong")
	}
}
