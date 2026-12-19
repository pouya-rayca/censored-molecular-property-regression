# Estimating the response distribution from assay limits

Use the [Go estimator](../science/main.go) to inspect the marginal distribution before committing to a Gaussian descriptor model. It uses only the observation intervals. This provides a baseline for how much information the reported thresholds actually contain.

```sh
go run ./science -tolerance 1e-8 -iterations 10000 < examples/input.json
go test ./science
```

Input bounds are closed. Identical endpoints encode an exact response. A JSON null on either side opens that tail. Rows with both sides absent do not identify any response range and are rejected.

## Building the support

```mermaid
flowchart LR
    A[Observation intervals] --> B[Order starts before tied ends]
    B --> C[Find maximal intersections]
    C --> D[Map each observation to support bins]
    D --> E[Redistribute probability mass]
    E --> F{Gap within tolerance?}
    F -->|No| E
    F -->|Yes| G[Report masses and median bin]
```

The endpoint sweep keeps the last start immediately before an end. A shared point belongs to both intervals, so observations [0,1] and [1,3] can both place mass at 1. By contrast, observations below 0 or above 3 create separate unbounded support bins. Replacing those bins with finite midpoints would imply an unsupported distributional assumption.

## Likelihood and convergence

Let A indicate which support bins each observation contains and let p be their probability masses. Each observed interval contributes the logarithm of its contained probability. Equal-weight expectation maximization updates all masses simultaneously.

$$
\ell(p)=n^{-1}\sum_i\log (Ap)_i,
\qquad p_j^{new}=p_j n^{-1}\sum_i\frac{A_{ij}}{(Ap)_i}.
$$

The mean log likelihood is concave. Its tangent gives an upper bound on the improvement available anywhere in the simplex. The current mass-weighted average gradient is one, so the maximum gradient minus one bounds the remaining mean log likelihood gain. The implementation uses this bound as its stopping criterion and checks monotonicity on every update.

If the iteration limit is reached, read the reported convergence flag and gap together. The returned masses remain a feasible estimate. The likelihood gap does not bound uncertainty in an individual mass or quantile.

## Interpreting the output

Each bin has lower and upper endpoints, mass and cumulative mass through its upper endpoint. The zero-based median bin is the first with cumulative mass at least one half. Within a non-singleton bin, the data do not determine the position of individual responses. The solution may also have nonunique weights. The estimator returns one representation obtained from uniform initialization.

The [tests](../science/main_test.go) check exact empirical frequencies, shared endpoints, disjoint unbounded tails, a partially ambiguous dataset and the tangent bound against a finite grid. The estimator assumes independent measurements and an ignorable censoring process. Selective reporting and repeated measurements of the same compound can invalidate that interpretation.
