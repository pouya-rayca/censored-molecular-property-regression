# Molecular property regression when an assay reports a limit

How should a model treat a measurement reported only as above or below a detection limit? Model the response as Gaussian around a linear function of molecular weight, calculated logP and topological polar surface area. Optimize the density for exact measurements and the integrated probability for intervals. Use survival probabilities in the upper tail to avoid subtracting two values close to one.

## Mathematical model

$$
\log L_i=\log\left[\Phi((u_i-\mu_i)/\sigma)-\Phi((l_i-\mu_i)/\sigma)\right]
$$

For a fitted mean of 1.5 and a lower limit of 1.5, the event has probability one half at every positive residual scale. Its log contribution is −log(2). An exact observation at 1.5 contributes a density that depends on the scale. The two records therefore convey different information about uncertainty.

## Input contract

Each SMILES has a matching pair of limits in the response scale. Equal limits mean an exact value. JSON null opens one side. The positive ridge penalty acts on standardized slopes. Coefficients in the report are converted back to raw descriptor units. At least two distinct exact values are required as scale anchors.

Read the [complete JSON fixture](../examples/input.json) alongside the [input handling code](../censoredqsar/model.py). Keep the fixture order when comparing the saved output. If a data transformation changes units, document the conversion before fitting or replaying the model.

## Why this validation design

Resample compounds with their censoring limits and refit the standardized model each time. Percentiles summarize successful fits only. Report discarded draws so a poorly identified experiment is visible.

An exact observation takes a separate density branch. In the upper tail, use the reflected normal distribution before subtracting cumulative probabilities. Inspect the fitted scale bound and discarded bootstrap count before interpreting any coefficient interval.

## Cost and failure modes

Fitting requires repeated likelihood evaluations. For three descriptors, numerical optimization and bootstrap repetitions dominate. Repeated measurements from the same compound would require a grouped sampling scheme and an explicit observation model.

The bounded residual scale assumes a response range appropriate to log-scale properties. Descriptor effects are associational. The example contains too few structures to estimate predictive accuracy. The example uses synthetic data. Its results are a check on the implementation and carry no empirical performance claim.

[Study protocol](experiment.md) · [Cross-language verification](verification.md)
