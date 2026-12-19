# Molecular property regression when an assay reports a limit

A spreadsheet contains the entry **above 1.5**. One analyst enters 1.5 in the response column. Another leaves the column blank. Both have discarded useful information. The instrument established a lower bound, and the model can use that bound directly.

This repository keeps the original observation type from input through estimation. It contains three related analyses. A molecular regression estimates the relationship between calculated descriptors and a latent response. A distribution estimator asks how much the bounds reveal without molecular features. A grouped model examines how a common batch shift changes slope uncertainty.

[Input contract](#from-a-report-to-two-endpoints) · [Install and run](#run-the-study) · [Sensitivity analysis](RESEARCH.md) · [Batch effects](assaylab/README.md) · [Distribution estimator](docs/advanced-computation.md)

## From a report to two endpoints

The [worked dataset](examples/input.json) contains twelve structures, nine exact observations, one finite interval and two one-sided limits. These are synthetic responses. Each entry in `bounds` corresponds to a SMILES string at the same index.

| Observation | JSON pair | Contribution to the model |
|---|---|---|
| Exactly 1.2 | `[1.2, 1.2]` | Density at 1.2 |
| At most 0.8 | `[null, 0.8]` | Probability below 0.8 |
| Between 0.9 and 1.3 | `[0.9, 1.3]` | Probability inside that range |
| At least 1.5 | `[1.5, null]` | Probability above 1.5 |

A null endpoint opens one tail. Two null endpoints leave no response information and are rejected. The loader also rejects reversed intervals, nonfinite supplied endpoints, invalid molecules and duplicate canonical structures.

```mermaid
flowchart TD
    A["Source report"] --> B{"Observed value?"}
    B -->|Exact| C["Repeat value"]
    B -->|Limited| D{"Finite endpoints"}
    D -->|One| E["Use null"]
    D -->|Two| F["Keep both"]
    D -->|None| G["Check source"]
    C --> H["Match structure"]
    E --> H
    F --> H
```

An upstream transformation can reverse an inequality. For example, if a positive quantity is at most 0.01, its negative base-ten logarithm is at least 2. Transform the endpoints and check their order before fitting. Preserve the source qualifier, original units and conversion formula beside the model input. The estimator has no way to detect a scientifically reversed but numerically valid interval.

## Run the study

From the repository root, use Python 3.11 or 3.12. The commands below install the local package with its service and test dependencies. Only the optional service needs a running process.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -e '.[test,service]'
censored-qsar examples/input.json > molecular-fit.json
python -m censoredqsar.experiment > slope-study.json
python -m pytest -q
```

The first analysis calculates molecular weight, estimated logP and topological polar surface area with RDKit. It fits an intercept, three slopes and one residual scale. Its [reference report](examples/report.json) also contains a compound bootstrap. The [second analysis](examples/experiment.json) uses one simulated descriptor with a known slope. Keeping those analyses separate matters because the molecular example has no known true coefficient.

## Work through a single likelihood contribution

Suppose a candidate model gives a compound a mean of 1.2 and a residual standard deviation of 0.3. The lower limit of 1.5 is one standard deviation above the mean. Under the assumed Gaussian error law, the probability of observing a reading that high is about 0.1587. This probability is the likelihood contribution of the reported event.

If the instrument had instead reported an interval from 0.9 to 1.5, the same model would assign about 0.6827 probability to it. An exact reading at 1.5 requires evaluating the density. A continuous model assigns zero probability to an interval of zero width, so the code handles exact observations separately.

```sh
python - <<'PY'
import numpy as np
from censoredqsar.model import log_probability

mu = np.array([1.2, 1.2, 1.2])
lo = np.array([1.5, 0.9, 1.5])
hi = np.array([np.inf, 1.5, 1.5])
print(np.exp(log_probability(mu, 0.3, lo, hi)))
PY
```

Interpret the first two entries as probabilities and the third as a density per response unit. Ranking encodings by raw likelihood after converting open intervals into point observations would compare different observation rules.

### Numerical details that change the answer

For an interval with standardized endpoints $a$ and $b$, the required log probability is $\log(\Phi(b)-\Phi(a))$. In the positive tail both cumulative probabilities can round to one. The [likelihood implementation](censoredqsar/model.py) reflects the interval into the opposite tail and uses log cumulative probabilities with `expm1` to reduce cancellation.

```mermaid
flowchart TD
    A["Standardized limits"] --> B{"Equal?"}
    B -->|Yes| C["Log density"]
    B -->|No| D{"Positive lower bound?"}
    D -->|Yes| E["Reflect endpoints"]
    D -->|No| F["Log probability difference"]
    E --> F
    C --> G["Sum contributions"]
    F --> G
```

The fitting routine centers and scales the descriptor columns. It penalizes the standardized slopes, leaves the intercept unpenalized and optimizes log residual scale between −6 and 6. The reported coefficients are converted back to the original descriptor units. The scalar `log_likelihood` excludes the penalty, even though the optimizer includes it in the objective.

## How much does one assay limit move the fitted curve?

The [sensitivity analysis](RESEARCH.md) changes the two one-sided reports to exact boundary values and then collapses the finite interval to its midpoint. Every fit uses the same structures and penalty. The row numbers below are zero-based.

| Encoding | Fitted logP coefficient | Residual SD | Fitted mean at row 6 |
|---|---:|---:|---:|
| Original reports | 1.292 | 0.246 | 1.836 |
| Both tails clipped | 1.060 | 0.256 | 1.665 |
| Finite interval also collapsed | 1.044 | 0.257 | 1.663 |

The fitted mean for row 6 can exceed 1.5 even when that row is encoded as an exact 1.5. The shared regression trades off every row. The 1.836 in the original fit is a conditional mean given the descriptors. The actual measurement for that compound remains unknown.

### A controlled check with a planted slope

The [simulation](censoredqsar/experiment.py) generates 40 datasets of 120 observations each. The true slope is 0.8 and the noise standard deviation is 0.5. Values outside ±1.2 are reported as limits. Both estimators see identical underlying draws and use a penalty of 0.2.

The interval likelihood recovers a mean slope of **0.808** with root mean squared error 0.050. Clipping yields **0.646** with root mean squared error 0.156. The design illustrates attenuation under a specific linear Gaussian model. Different censoring patterns, descriptor dependence or response distributions can change both magnitude and direction.

### Reading the coefficient uncertainty

For the twelve-compound fit the logP coefficient is about 1.292. The median across the 40 successful bootstrap refits is 1.227. The 2.5th and 97.5th percentiles are about 0.640 and 1.562. The bootstrap repeats the descriptor scaling as well as the optimization. Its percentiles summarize sensitivity to resampling the observed compounds under the same penalty and observation rules.

The molecular-weight coefficient has a much wider range relative to its fitted magnitude, with percentiles near −0.025 and 0.092. A slope describes a change holding the other descriptors fixed. In a small collection of related structures, some combinations of descriptor changes may barely occur. Inspect the joint descriptor distribution before attaching chemical significance to an individual slope.

If close analogues entered the study together, resampling individual compounds may also miss a shared source of variation. A useful sensitivity analysis would resample whole chemical series and report how many fits lose the required exact observations. The built-in compound bootstrap does not implement that grouped design.

## Estimating the response distribution from assay limits

Before interpreting fitted coefficients, ask where the measurements can place probability mass at all. The [Go estimator](science/main.go) ignores the descriptors and constructs bins from intersections of the observed intervals. Run with Go 1.22 or later.

```sh
go run ./science -tolerance 1e-8 -iterations 10000 < examples/input.json
go test ./science
```

For the closed intervals [0, 1] and [1, 3], the common endpoint 1 can explain both reports. The [recorded example](science/result.json) also has an unbounded upper bin beginning at 1.5 with mass about 0.0833. Nothing in that bin specifies how far into the tail those readings lie.

Check `converged` and the bound on remaining mean log-likelihood improvement. A tiny optimization gap can coexist with poorly localized probability mass. The [derivation](docs/advanced-computation.md) explains the endpoint sweep, redistribution updates and stopping criterion. The [tests](science/main_test.go) provide small cases for checking the implementation.

## How much uncertainty is shared by measurements from the same batch?

The [grouped estimator](assaylab/) in the [batch study](assaylab/README.md) accepts one pre-scaled covariate per reading and an explicit batch identifier. Its input differs from the molecular command. Start with the [five-batch fixture](assaylab/fixture.json). A shared latent offset enters every reading from the same batch.

![Under strong sorting, 48 of 80 independent fits and 73 of 80 grouped fits covered the true slope.](figures/batch-intervals.svg)

```mermaid
graph TD
    U["Shared batch offset"] --> A["Reading 1"]
    U --> B["Reading 2"]
    U --> C["Reading 3"]
    A --> D["Multiply conditional likelihoods"]
    B --> D
    C --> D
    D --> E["Integrate one common offset"]
    E --> F["Batch likelihood"]
```

Integrating each row separately would give it a fresh offset and erase the common dependence. The [quadrature routine](assaylab/likelihood.py) integrates the product. The [estimator](assaylab/estimate.py) checks numerical refinement and curvature before reporting uncertainty.

```sh
python -m assaylab fit assaylab/fixture.json --nodes 48
OPENBLAS_NUM_THREADS=1 python -m assaylab study --seed 473 --repeats 80 > batches.json
python -m pytest -q assaylab/tests
```

In the [replicated study](assaylab/results.json), 24 batches contain eight readings apiece. When descriptors vary freely within batches, both models cover the true slope in 75 of 80 trials. Under strong sorting, coverage falls to 48 of 80 assuming independence and 73 of 80 with batch effects. The number of rows stays at 192. What changes is the available information for separating the descriptor effect from a batch shift.

## What to look for

- **Too few exact observations.** The molecular fitter requires two distinct exact values to initialize its scale. Substituting limits to pass this check changes the data. Inspect the distribution estimate or reconsider the design.
- **Scale at a boundary.** Check response units, extreme qualifiers and the number of exact points. A converged optimizer can still return a poorly identified scale.
- **Discarded bootstrap draws.** The [audit](censoredqsar/audit.py) resamples compounds with their limits and reports percentiles for successful fits only. All 40 draws succeeded in the small reference example. High rejection rates in a new dataset can make the surviving draws unrepresentative.

## Read the implementation

The [methods](docs/methods.md), [experiment design](docs/experiment.md) and [tests](tests) cover the numerical assumptions. The independent [Rust diagnostic](native/check.rs) measures distance to reported intervals. Wide intervals readily give zero distance. The [verification guide](docs/verification.md) explains which quantities the Java comparator checks.

For local batch submission and replay, see [operations](docs/operations.md) and the [storage model](docs/architecture.md).

## Scope and provenance

The examples establish no predictive validity for a real assay. Reporting mechanisms, assay calibration and batch assignments need study-specific review. Code and documentation were developed with AI assistance. The local service, Go batch client and Java comparison utilities share an implementation with related projects.
