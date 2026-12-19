# Censored Qsar

Fit molecular descriptor models to exact, bounded and censored measurements by maximum likelihood.

## Research question

How should a model treat a measurement reported only as above or below a detection limit? Model the response as Gaussian around a linear function of molecular weight, calculated logP and topological polar surface area. Optimize the density for exact measurements and the integrated probability for intervals. Use survival probabilities in the upper tail to avoid subtracting two values close to one.

## Run an experiment

Use Python 3.11 or 3.12. The example runs locally without API keys or a network connection after installation.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -e '.[test]'
censored-qsar examples/input.json
python -m pytest -q
```

[Input fixture](examples/input.json) · [Example output](examples/report.json) · [Implementation](censoredqsar/model.py)

## Data and interpretation

Each SMILES has a matching pair of limits in the response scale. Equal limits mean an exact value. JSON null opens one side. The positive ridge penalty acts on standardized slopes. Coefficients in the report are converted back to raw descriptor units. At least two distinct exact values are required as scale anchors.

## Scope

The bounded residual scale assumes a response range appropriate to log-scale properties. Descriptor effects are associational. The example contains too few structures to estimate predictive accuracy. The example uses synthetic data. Its results are a check on the implementation and carry no empirical performance claim.

## Validation study

Measure coefficient stability with a compound bootstrap. Resample compounds with their censoring limits and refit the standardized model each time. Percentiles summarize successful fits only. Report discarded draws so a poorly identified experiment is visible.

See the [analysis](censoredqsar/audit.py) and [regression cases](tests/test_audit.py). The command includes these results under `audit`.

## Reproduce the experiment

**Quantify slope attenuation from replacing censored values with limits**

Simulate a single standardized descriptor with a known slope and Gaussian error. Censor both tails at ±1.2 and compare the interval likelihood with a regression on clipped values over 40 repeated datasets. The simulation tests recovery under the assumed model only.

```sh
python -m censoredqsar.experiment
```

[Experiment code](censoredqsar/experiment.py) · [Recorded results](examples/experiment.json) · [Checks](tests/test_experiment.py)
