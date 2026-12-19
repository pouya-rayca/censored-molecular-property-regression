// Command science estimates the nonparametric response distribution compatible
// with exact values, interval observations and one-sided detection limits.
package main

import (
	"encoding/json"
	"flag"
	"fmt"
	"math"
	"os"
	"sort"
)

type interval struct{ lo, hi float64 }
type endpoint struct {
	value float64
	lower bool
}

type Bin struct {
	Lower      *float64 `json:"lower"`
	Upper      *float64 `json:"upper"`
	Mass       float64  `json:"mass"`
	Cumulative float64  `json:"cumulative_mass"`
}

type Distribution struct {
	Support           []Bin   `json:"support"`
	Iterations        int     `json:"iterations"`
	Converged         bool    `json:"converged"`
	MeanLogLikelihood float64 `json:"mean_log_likelihood"`
	DualGap           float64 `json:"mean_log_likelihood_gap_bound"`
	MedianBin         int     `json:"median_bin"`
}

func bounds(raw [][]*float64) ([]interval, error) {
	if len(raw) == 0 {
		return nil, fmt.Errorf("empty bounds")
	}
	out := make([]interval, len(raw))
	for i, r := range raw {
		if len(r) != 2 || (r[0] == nil && r[1] == nil) {
			return nil, fmt.Errorf("invalid limits on row %d", i)
		}
		x := interval{math.Inf(-1), math.Inf(1)}
		if r[0] != nil {
			x.lo = *r[0]
		}
		if r[1] != nil {
			x.hi = *r[1]
		}
		if x.lo > x.hi {
			return nil, fmt.Errorf("reversed limits on row %d", i)
		}
		out[i] = x
	}
	return out, nil
}

// The left endpoint of a maximal intersection is the last start before
// an end. Process starts before ends at a tie to keep exact point masses.
func support(observations []interval) []interval {
	events := make([]endpoint, 0, 2*len(observations))
	for _, r := range observations {
		events = append(events, endpoint{r.lo, true}, endpoint{r.hi, false})
	}
	sort.Slice(events, func(i, j int) bool {
		a, b := events[i], events[j]
		if a.value == b.value {
			return a.lower && !b.lower
		}
		return a.value < b.value
	})
	var result []interval
	for i := 1; i < len(events); i++ {
		a, b := events[i-1], events[i]
		if a.lower && !b.lower {
			result = append(result, interval{a.value, b.value})
		}
	}
	return result
}

// Store the contiguous support segment compatible with each observation.
type span struct{ start, stop int }

func layout(obs, atoms []interval) []span {
	rows := make([]span, len(obs))
	for i, x := range obs {
		first := sort.Search(len(atoms), func(j int) bool { return atoms[j].lo >= x.lo })
		stop := sort.Search(len(atoms), func(j int) bool { return atoms[j].hi > x.hi })
		rows[i] = span{first, stop}
	}
	return rows
}

// Sum gradients with a difference array. Prefix sums alone can lose a tiny
// right-tail probability by subtracting two numbers indistinguishable from 1.
func objective(mass []float64, rows []span) (float64, []float64, error) {
	diff := make([]float64, len(mass)+1)
	likelihood := 0.
	for _, r := range rows {
		probability := 0.
		for _, p := range mass[r.start:r.stop] {
			probability += p
		}
		if probability <= 0 || math.IsInf(1/probability, 0) {
			return 0, nil, fmt.Errorf("degenerate likelihood at support segment %v", r)
		}
		likelihood += math.Log(probability)
		diff[r.start] += 1 / probability
		diff[r.stop] -= 1 / probability
	}
	n := float64(len(rows))
	gradient := make([]float64, len(mass))
	g := 0.
	for j := range mass {
		g += diff[j]
		gradient[j] = g / n
	}
	return likelihood / n, gradient, nil
}

func number(x float64) *float64 {
	if math.IsInf(x, 0) {
		return nil
	}
	return &x
}

func fit(obs []interval, tolerance float64, budget int) (Distribution, error) {
	if len(obs) == 0 || !(tolerance > 0) || math.IsInf(tolerance, 0) || budget < 1 {
		return Distribution{}, fmt.Errorf("provide data and positive finite solver settings")
	}
	atoms := support(obs)
	spans := layout(obs, atoms)
	p := make([]float64, len(atoms))
	for j := range p {
		p[j] = 1 / float64(len(atoms))
	}
	var result Distribution
	for step := 0; step <= budget; step++ {
		obj, grad, err := objective(p, spans)
		if err != nil {
			return Distribution{}, err
		}
		if step > 0 && obj+1e-12 < result.MeanLogLikelihood {
			return Distribution{}, fmt.Errorf("numerical loss of EM monotonicity at iteration %d", step)
		}
		// Concavity bounds the remaining improvement by maximizing the tangent
		// over the probability simplex. The current tangent expectation is one.
		gap := 0.
		for _, v := range grad {
			gap = math.Max(gap, v-1)
		}
		result.DualGap = gap
		result.MeanLogLikelihood = obj
		result.Iterations = step
		result.Converged = gap <= tolerance
		if result.Converged || step == budget {
			break
		}
		norm := 0.
		for j, g := range grad {
			if g < 0 || math.IsNaN(g) || math.IsInf(g, 0) {
				return Distribution{}, fmt.Errorf("unstable score at atom %d", j)
			}
			p[j] *= g
			norm += p[j]
		}
		for j := range p {
			p[j] /= norm
		}
	}
	cum := 0.
	result.MedianBin = -1
	for j, atom := range atoms {
		cum += p[j]
		if result.MedianBin < 0 && cum >= .5 {
			result.MedianBin = j
		}
		result.Support = append(result.Support, Bin{number(atom.lo), number(atom.hi), p[j], cum})
	}
	return result, nil
}

func run() error {
	tol := flag.Float64("tolerance", 1e-8, "maximum mean log likelihood regret")
	budget := flag.Int("iterations", 10000, "maximum number of EM updates")
	flag.Parse()
	var data struct {
		Bounds [][]*float64 `json:"bounds"`
	}
	if err := json.NewDecoder(os.Stdin).Decode(&data); err != nil {
		return err
	}
	obs, err := bounds(data.Bounds)
	if err != nil {
		return err
	}
	result, err := fit(obs, *tol, *budget)
	if err != nil {
		return err
	}
	out := json.NewEncoder(os.Stdout)
	out.SetIndent("", "  ")
	return out.Encode(result)
}
func main() {
	if err := run(); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(1)
	}
}
