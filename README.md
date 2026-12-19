# Molecular property regression when an assay reports a limit

[![Tracked source bytes by language, including tests](docs/source-bytes.svg)](#implementation-map)

A value reported as above 1.5 says the latent response cleared a threshold. Recording exactly 1.5 creates an artificial pile-up. The fitted slope can flatten even when every underlying measurement follows a linear relationship.

Fit molecular descriptor models to exact, bounded and censored measurements by maximum likelihood. The package runs as a Python command or as a local experiment service. The included study uses synthetic examples.

```mermaid
flowchart LR
    A["Molecular descriptors"]
    B["Observation intervals"]
    C["Stable normal log mass"]
    D["Penalized likelihood"]
    E["Compound bootstrap"]
    A --> B --> C --> D --> E
```

## Additional analysis

**[Estimating the response distribution from assay limits](docs/advanced-computation.md)**

Use the [Go estimator](science/main.go) to inspect the marginal distribution before committing to a Gaussian descriptor model. It uses only the observation intervals. This provides a baseline for how much information the reported thresholds actually contain.

```sh
go run ./science < examples/input.json
```

[Go implementation](science/main.go) · [Test cases](science/main_test.go) · [Example result](science/result.json)

## Implementation map

The chart counts bytes in tracked source and test files by extension. It excludes data, documentation, lockfiles and workflow configuration. Rebuild it from the repository root with `python scripts/source_bytes.py` after staging new files. GitHub Linguist uses its own classification rules.

| Language | Module | Responsibility |
| --- | --- | --- |
| Python | [Model](censoredqsar/model.py) · [FastAPI](censoredqsar/service.py) | Research computation and experiment API |
| Go | [Batch client](cmd/batch/batch.go) | Concurrent submissions with ordered receipts |
| Rust | [Independent calculation](native/check.rs) | Recompute selected measurements from tabular observations |
| Java | [Comparison utility](native/Compare.java) | Validate keys and numerical tolerances |
| SQL | [SQLite schema](censoredqsar/schema.sql) | Transactional storage and windowed comparisons |
| Shell | [Verification script](scripts/check.sh) | Build and run the cross-language checks |

## Run the study

Use Python 3.11 or 3.12 from the repository root.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -e '.[test,service]'
censored-qsar examples/input.json
python -m censoredqsar.experiment
python -m pytest -q
```

The first command after installation reads [this input](examples/input.json) and writes a JSON report to standard output. The second runs the [controlled study](censoredqsar/experiment.py). Compare your output with the [reference report](examples/report.json) and [recorded experiment](examples/experiment.json). Minor floating-point differences can occur across numerical libraries.

## What to look for

The planted slope was 0.8. The interval model recovered 0.808 on average across 40 replicates. Clipping recovered 0.646.

An exact observation takes a separate density branch. In the upper tail, use the reflected normal distribution before subtracting cumulative probabilities. Inspect the fitted scale bound and discarded bootstrap count before interpreting any coefficient interval.

## Read the implementation

| Question | Start here |
| --- | --- |
| Which assumptions drive the result? | [Derivation, worked example and failure modes](docs/methods.md) |
| What does the estimator actually compute? | [Core implementation](censoredqsar/model.py) and [audit](censoredqsar/audit.py) |
| Which checks are independent? | [Verification protocol](docs/verification.md) and [Rust computation](native/check.rs) |
| How are runs stored and compared? | [Architecture and transaction model](docs/architecture.md) |
| How do I replay a batch? | [Operator guide](docs/operations.md) |
| How do I challenge the assumptions? | [Tests](tests) and [experiment design](docs/experiment.md) |

## Scope and provenance

The bounded residual scale assumes a response range appropriate to log-scale properties. Descriptor effects are associational. The example contains too few structures to estimate predictive accuracy. The example uses synthetic data. Its results are a check on the implementation and carry no empirical performance claim.

This research prototype includes AI-assisted code and documentation. The model, audit, experiment and Rust calculation are specific to this project. The local run service, Go client and Java comparison utility follow a shared implementation across the portfolio so each repository can run independently.
