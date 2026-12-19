package main

import (
	"math"
	"reflect"
	"testing"
)

func TestExact(t *testing.T) {
	r, err := fit([]interval{{1, 1}, {1, 1}, {2, 2}}, 1e-10, 100)
	if err != nil || !r.Converged || r.MedianBin != 0 || math.Abs(r.Support[0].Mass-2./3) > 1e-10 {
		t.Fatal(r, err)
	}
}
func TestClosedBoundary(t *testing.T) {
	got := support([]interval{{0, 1}, {1, 3}, {1, 1}, {0, 8}, {5, 6}})
	if !reflect.DeepEqual(got, []interval{{1, 1}, {5, 6}}) {
		t.Fatal(got)
	}
}
func TestDisjointTails(t *testing.T) {
	r, err := fit([]interval{{math.Inf(-1), 0}, {3, math.Inf(1)}}, 1e-9, 1)
	if err != nil || !r.Converged || r.Support[0].Lower != nil || r.Support[1].Upper != nil {
		t.Fatal(r, err)
	}
}
func TestAmbiguousObservation(t *testing.T) {
	obs := []interval{{0, 0}, {1, 1}, {1, 1}, {0, 1}, {0, 1}}
	r, err := fit(obs, 1e-10, 100)
	if err != nil || !r.Converged || math.Abs(r.Support[0].Mass-1./3) > 1e-8 {
		t.Fatal(r, err)
	}
	short, _ := fit(obs, 1e-10, 1)
	if short.Converged || short.MeanLogLikelihood+short.DualGap < r.MeanLogLikelihood {
		t.Fatal(short)
	}
}
func TestRejectMalformed(t *testing.T) {
	for _, r := range [][][]*float64{nil, {{nil, nil}}, {{number(2), number(1)}}, {{number(1)}}} {
		if _, err := bounds(r); err == nil {
			t.Fatal(r)
		}
	}
}
func TestTangentBound(t *testing.T) {
	rows := []span{{0, 1}, {1, 3}, {1, 2}, {0, 3}}
	base, g, err := objective([]float64{.1, .4, .5}, rows)
	if err != nil {
		t.Fatal(err)
	}
	limit := base + math.Max(g[0], math.Max(g[1], g[2])) - 1
	for i := 1; i < 19; i++ {
		for j := 1; i+j < 20; j++ {
			f, _, _ := objective([]float64{float64(i) / 20, float64(j) / 20, float64(20-i-j) / 20}, rows)
			if f > limit+1e-12 {
				t.Fatal(f, limit)
			}
		}
	}
}
