# How much independent evidence do 192 measurements provide?

Suppose a laboratory processes eight measurements in each of 24 batches. A calibration shift moves the whole batch together. If the measured compounds have similar descriptor values within a batch, the fitted slope can reflect a handful of calibration shifts. Respecting assay limits alone leaves that dependence unaddressed.

This controlled study changes how a **synthetic descriptor** is distributed across batches. Both estimators use the same reported limits. The grouped estimator also fits a shared offset distribution. In the strongly sorted design, nominal 95% slope intervals contained the planted slope **48 times in 80** under independence and **73 times in 80** with batch effects.

## Reproduce the comparison

Run from the repository root with the project's test dependencies installed.

```sh
python -m assaylab fit assaylab/fixture.json --nodes 48
OPENBLAS_NUM_THREADS=1 python -m assaylab study --seed 473 --repeats 80 > study.json
python -m pytest -q assaylab/tests
```

[Five-batch example](fixture.json) · [Monte Carlo output](results.json) · [Simulation](study.py) · [Quadrature](likelihood.py) · [Estimator](estimate.py)

The example has 15 observations and deliberately mixes all report types. Each row supplies a batch identifier, one pre-scaled covariate and two limits in response units. Equal limits give an exact reading. For instance, these are three valid rows from the fixture.

```json
[
  {"batch":"A","x":-1.0,"bounds":[null,-1.0]},
  {"batch":"C","x":0.0,"bounds":[0.15,0.35]},
  {"batch":"E","x":1.0,"bounds":[1.3,null]}
]
```

These three rows alone cannot identify the model. The complete fixture gives a grouped slope of 0.812, residual standard deviation of 0.222 and batch standard deviation of 0.593. Use it to inspect the report format. Five batches provide little support for asymptotic confidence intervals.

The [original descriptor regression](../censoredqsar/model.py) accepts unique molecular structures and estimates effects of several calculated descriptors. This extension accepts one numeric covariate per reading so that repeated covariate values can share a batch and the experiment can isolate one slope. To analyze an existing table, join descriptors to readings before constructing the row array and preserve batch identities.

## Follow one observation through the likelihood

```mermaid
flowchart TD
    X[Descriptor value] --> M[Linear mean]
    B[Shared batch offset] --> M
    M --> Y[Latent reading with independent residual]
    Y --> E[Exact density or interval probability]
    E --> P[Multiply within each batch]
    P --> I[Integrate over the batch offset]
    I --> L[Sum batch log likelihoods]
    L --> F[Estimate slope and two variance components]
    F --> D[Check quadrature, scores and curvature]
```

For reading i in batch g, the model is

$$
Y_{gi} = \alpha + \beta x_{gi} + \tau z_g + \sigma \epsilon_{gi},
\qquad z_g, \epsilon_{gi} \sim \mathcal N(0,1).
$$

All latent draws are independent. The same draw of the batch term contributes to all readings within a batch. Their conditional-on-design correlation is $\tau^2/(\tau^2+\sigma^2)$. The independent baseline sets $\tau=0$ and estimates its own residual scale.

For an interval, the conditional likelihood contribution is the difference of two normal CDFs evaluated at standardized limits. Missing bounds extend to infinity. Exact readings use the normal density. The implementation reflects positive tails, subtracts CDFs in log space and uses the midpoint density times the width for extremely narrow intervals. The midpoint approximation requires the standardized width multiplied by one plus the absolute standardized lower limit to be below $10^{-5}$.

The order of operations matters. For conditional contributions $p_{gi}$ the marginal objective is

$$
\ell = \sum_g \log \int \phi(z)\prod_i p_{gi}(z)\,dz.
$$

Integrating each row separately would remove the dependence by implicitly giving it a fresh batch effect.

### How the integral and derivatives are checked

1. Locate the conditional mode of the latent standard normal variable in each batch using Newton steps constrained by the score's sign. Local curvature supplies the integration scale.
2. Shift and scale a Gauss–Hermite rule around each mode. Correct for the transformed normal density and Jacobian, then normalize log weights. The same weights yield empirical Bayes offset means and conditional standard deviations given the fitted parameters.
3. Average the complete-data score at fixed latent values over these weights. L-BFGS-B optimizes intercept, slope and log standard deviations. The latter are bounded between −5 and 4, so rescale predictors and responses before fitting if necessary.
4. Double the quadrature order at the solution. A log-likelihood change above 0.00001 or maximum absolute refined score above 0.001 suppresses the interval. Nonpositive or poorly conditioned observed information and scale bounds also suppress it. Check the warnings even when the optimizer converges.

[Independent numerical tests](tests/test_marginal.py) compare the exact-data likelihood with a multivariate Gaussian whose covariance has one rank-one contribution per batch, verify posterior moments analytically, and integrate mixed readings directly with adaptive scalar quadrature. Further checks compare the scores with finite differences and the independent likelihood with the original implementation. [Inference tests](tests/test_inference.py) cover row order, response rescaling, missing replication and insufficient quadrature resolution.

## Stress experiment

Each seed generates 24 independent batches of eight readings. The intercept is 0.15 and the slope is 0.8. The batch standard deviation is 0.7 and the residual standard deviation is 0.45. Report only a lower limit above 1.3 or an upper limit below −1.0. Other readings remain exact.

For each sorting fraction $s$, draw the descriptor as $x_{gi}=\sqrt{s}\,c_g+\sqrt{1-s}\,v_{gi}$ with independent standard normal variables. Both regimes share the same random draws for a given seed. Increasing $s$ preserves the marginal descriptor distribution and makes within-batch contrasts rarer. The batch offset remains independent of the descriptor.

| Sorting fraction | Model | Slope RMSE | Empirical slope SD | Mean reported SE | 95% coverage |
|---:|---|---:|---:|---:|---:|
| 0 | Independent | 0.078 | 0.078 | 0.072 | 75/80 |
| 0 | Grouped | 0.049 | 0.050 | 0.047 | 75/80 |
| 0.95 | Independent | 0.189 | 0.189 | 0.076 | 48/80 |
| 0.95 | Grouped | 0.129 | 0.128 | 0.122 | 73/80 |

All 320 fits returned intervals at 48 nodes. Censoring affected 32.1% and 31.0% of rows on average. The mean share of descriptor variation within batches fell from 87.5% to 5.3%. The independent model's reported standard error barely moved while the observed spread more than doubled. Even the grouped model lost precision when most slope information came from differences between batches.

### Boundaries of the conclusion

- The intervals use local curvature and a normal critical value. With 80 trials, one hit changes coverage by 1.25 percentage points. The experiment cannot certify nominal coverage.
- Shared residual variation comes only from batches. Additional correlation from duplicate compounds across batches, time trends, operator effects or plate positions requires a richer design.
- Strong sorting is different from dependence between batch effects and descriptors. Such dependence can bias both fits. A small `within_x_fraction` calls for close inspection of allocation, even with a well-conditioned Hessian.
- Conditional offset uncertainty omits uncertainty in fitted population parameters. The estimates describe these synthetic readings and carry no validation for a real assay.
