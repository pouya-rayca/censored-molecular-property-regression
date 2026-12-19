# Experimental protocol

**Quantify slope attenuation from replacing censored values with limits**

Simulate a single standardized descriptor with a known slope and Gaussian error. Censor both tails at ±1.2 and compare the interval likelihood with a regression on clipped values over 40 repeated datasets. The simulation tests recovery under the assumed model only.

## Reproduction

```sh
python -m censoredqsar.experiment > reproduced.json
python -m pytest -q tests/test_experiment.py tests/test_audit.py
```

Run these commands from the repository root. The study constructs its own cases in [experiment.py](../censoredqsar/experiment.py). Editing the CLI example changes a separate run. Keep both inputs when reporting a discrepancy.

## Recorded observation

The planted slope was 0.8. The interval model recovered 0.808 on average across 40 replicates. Clipping recovered 0.646.

[Inspect the recorded values](../examples/experiment.json). The numbers describe one scripted experiment. Signal strength, sampling scheme and input distribution constrain any extrapolation.

## A falsification exercise

Replace one finite upper limit with null to represent right censoring. Verify that the interval distance is zero for predictions above the lower bound. Inspect the likelihood as well, since the probability still changes there.

Keep the original file unchanged and write the altered data to `alternative.json`. Run the following comparison before inspecting any aggregate metric.

```sh
censored-qsar examples/input.json > baseline.json
censored-qsar alternative.json > alternative-report.json
diff -u baseline.json alternative-report.json
```

A nonzero diff exit status is expected when the output changes. Check which fields moved, whether the change propagated to the audit and whether it is consistent with the mechanism above.

## What to record in a replication

Include the exact Git revision, input, Python version, dependencies, random seed where applicable and both reports. Describe any excluded cases, changed denominators or unavailable metrics. Record a null result as carefully as a positive one.

An exact observation takes a separate density branch. In the upper tail, use the reflected normal distribution before subtracting cumulative probabilities. Inspect the fitted scale bound and discarded bootstrap count before interpreting any coefficient interval.
