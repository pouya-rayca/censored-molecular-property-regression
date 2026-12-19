# How much does one assay limit move the fitted curve?

[Project overview](README.md) · [Baseline report](examples/report.json) · [Method notes](docs/methods.md) · [Model tests](tests/test_model.py)

## Three fits to the same twelve structures

The [input](examples/input.json) contains nine exact outcomes, two one-sided limits and one finite interval. The first fit respects each observation type. The second replaces both open tails by their nearest boundary. The last also replaces the interval [0.9, 1.3] by its midpoint.

| Encoding | Residual scale | logP coefficient | Mean for row 6 |
|---|---:|---:|---:|
| Original bounds | 0.2457 | 1.2918 | 1.8355 |
| Both tails clipped | 0.2560 | 1.0602 | 1.6647 |
| All bounds collapsed | 0.2572 | 1.0439 | 1.6629 |

Row indices start at zero. Row 6 reports a lower bound of 1.5. Its fitted mean can exceed that boundary even when we encode 1.5 as an exact observation, because the regression shares coefficients across molecules. The table shows how the *whole fit* responds. It cannot attribute the coefficient change to either tail in isolation.

## Reproduce the comparison

After [installing the project](README.md#run-the-study), run this block from the repository root. It works on copies of the synthetic fixture and leaves the original files unchanged.

```sh
python - <<'PYTHON'
import json
from copy import deepcopy
from pathlib import Path
from censoredqsar.model import analyze

data = json.loads(Path("examples/input.json").read_text())
for mode in ("as reported", "at limits", "midpoint too"):
    d = deepcopy(data)
    if mode != "as reported":
        d["bounds"][1] = [0.8, 0.8]
        d["bounds"][6] = [1.5, 1.5]
    if mode == "midpoint too":
        d["bounds"][2] = [1.1, 1.1]
    result = analyze(d)
    print(mode, result["sigma"], result["coefficients"]["log_p"], result["fitted"][6])
PYTHON
```

## What constitutes a fair comparison?

The likelihood of an exact value uses a density. A censored observation contributes a probability integrated over its admissible range. Comparing raw log likelihoods after changing the observation type would mix these scales. Use the same held-out observations and scoring convention when comparing candidate models.

The [simulation](examples/experiment.json) asks a different question with a known generating slope of 0.8. Mean estimates were 0.646 with clipping and 0.808 with interval likelihood. The twelve-structure example has no such ground truth.

Check `scale_at_bound` before reading the coefficients. Then inspect failed bootstrap fits in the [audit](examples/report.json). If wide or one-sided intervals dominate, use the [marginal distribution analysis](docs/advanced-computation.md) to see which response regions the bounds can distinguish at all.

## Trace the calculation

[Model](censoredqsar/model.py) · [Audit](censoredqsar/audit.py) · [Audit tests](tests/test_audit.py) · [Controlled experiment](censoredqsar/experiment.py)

## Related experiment

[Batch effects in censored measurements](assaylab/README.md)

The [replicate study](assaylab/results.json) simulates censored observations with a shared batch offset. Under strong sorting by batch, nominal 95% slope intervals covered the truth in 73 of 80 grouped fits and 48 of 80 independent fits.
