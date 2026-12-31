# Revising the placental scar likelihood and litter size parameterization

## Motivation and model revision

In the original arctic fox IPM (Nater et al. 2021), pregnancy rate and litter size were estimated using two sets of placental scar observations: presence/absence of scars (`P2`), and the number of scars in females with at least one scar (`P1`). However, the latter were modelled using a Poisson likelihood, which assigns positive probability to zero counts even though these are excluded from P1. We correct this inconsistency by using a zero-truncated Poisson (ZTP) likelihood for P1, while retaining the separate Bernoulli likelihood for P2.

Let $Y$ be a Poisson random variable with rate $\lambda_\rho$. For a positive scar count $k$, the revised observation model is

$$
\Pr(P1=k\mid Y>0,\lambda_\rho)
=\frac{\exp(-\lambda_\rho)\lambda_\rho^k}
{k!\,[1-\exp(-\lambda_\rho)]},\qquad k=1,2,\ldots
$$

The expected count conditional on a positive count is

$$
\rho=E(Y\mid Y>0)=\frac{\lambda_\rho}{1-\exp(-\lambda_\rho)}.
$$

This follows from $E(Y\,\mathbf{1}_{Y>0})=E(Y)=\lambda_\rho$ and $\Pr(Y>0)=1-\exp(-\lambda_\rho)$. Here, $\rho_{a,t}$ remains the expected litter size (number of fetuses, as inferred from placental scars) in a breeding female of age class $a$ in year $t$, conditional on a positive litter size. The term $\lambda_{\rho,a,t}$ is the underlying, untruncated Poisson rate; it is not the expected litter size among breeding females. This interpretation assumes that positive scars indicate reproduction, as in the original model.

### Choice of predictor scale

Two alternatives were considered: (A) model effects on $\log(\lambda_\rho)$ and derive $\rho$ analytically; (B) model effects on $\log(\rho-1)$ and derive $\lambda_\rho$ numerically. We adopted B because the predictor is then linked directly to the demographic parameter of interest, and the transformation enforces $\rho>1$ for any finite real predictor (mathematically).

In the original IPM, $\log(\rho_{a,t})$ was a linear function of age, the environment, a temporal trend, and annual random variation. In the revised IPM,

$$
\begin{aligned}
\eta_{a,t} &= \log(\bar\rho-1)+\alpha_1 a+\beta_Y(t-12)
 +\beta_{SI}SI_t+\beta_{RC}RC_t+\epsilon_t,\\
\rho_{a,t}&=1+\exp(\eta_{a,t}),\\
\epsilon_t&\sim\mathcal{N}(0,\sigma_\rho^2).
\end{aligned}
$$

Here, $a$ and $t$ are the model's age-class and year indices, $SI$ and $RC$ are the prepared sea-ice and reindeer-carcass covariates, and $\bar\rho$ (`mean.rho`) denotes the intercept on the natural scale (at zero covariate effects and reference time, before adding the age effect). Its uniform prior changes from $(0,\mathrm{maxPups})$ to $(1,\mathrm{maxPups})$; this bounds the intercept, not all fitted litter sizes. The other prior specifications are retained, but imply different priors for effects on the natural scale.

The relevant NIMBLE code is

```r
P1[x] ~ T(dpois(lambda.rho[P1_age[x], P1_year[x]]), 1, )
```

and, for each age and year,

```r
rho[a, t] <- 1 + rho.excess[a, t]
lambda.rho[a, t] <- calculateLambdaRho(rho.excess[a, t])
```

where `rho.excess` is $\exp(\eta_{a,t})=\rho_{a,t}-1$. In the population process model, we retain the existing aggregate offspring-production equation,

```r
L[a, t] ~ dpois(B[a, t] * rho[a, t] * 0.5)
```

with the same expected production of female offspring per breeding female. This revision corrects the **observation** likelihood and its connection to the demographic mean; it does not replace the aggregate Poisson population-process approximation with an explicit sum of individual truncated litter counts.

## Numerical inversion: why a NIMBLE function is used

The conditional mean is straightforward to obtain from the underlying rate, but the reverse transformation is not an elementary algebraic expression. In fact it can be expressed using the principal branch of the Lambert W function, $\lambda_\rho=\rho+W_0(-\rho\exp(-\rho))$ (NIST DLMF §4.13). Rather than introduce an additional special-function implementation, we use a short numerical inverse based on series reversion and Newton's method.

As $\rho$ changes during MCMC, the inverse must be recalculated within the model, not simply calculated once during data preparation. We therefore implement it as a deterministic, compilable NIMBLE function (`R/nimbleFunction_calculateLambdaRho.R`, see NIMBLE User Manual §13.1). It takes one scalar argument $\delta=\rho-1$ and returns one scalar $\lambda_\rho$. Neither is an additional stochastic parameter.

### 1. Small conditional litter sizes: series expansion

When $\lambda_\rho$ approaches zero, the denominator $1-\exp(-\lambda_\rho)$ suffers from numerical cancellation. For $\rho$ close to one, the root equation and its derivative used below can suffer from cancellation too. To avoid this, we use $\delta$ directly (rather than subtracting one from a rounded value of $\rho$).

The standard expansion of the exponential ratio, obtained from the Bernoulli-number generating function (NIST DLMF §24.2), gives

$$
\delta=\frac{\lambda_\rho}{2}
+\frac{\lambda_\rho^2}{12}
-\frac{\lambda_\rho^4}{720}
+\frac{\lambda_\rho^6}{30240}+\cdots.
$$

To invert it, write $\lambda_\rho=c_1\delta+c_2\delta^2+\cdots$ and insert this expression in the equation above. Matching terms of equal powers of $\delta$ gives, for example, $c_1/2=1$ and $c_2/2+c_1^2/12=0$. Continuing to fifth order yields

$$
\lambda_\rho=2\delta-\frac23\delta^2+\frac49\delta^3
-\frac{44}{135}\delta^4+\frac{104}{405}\delta^5+O(\delta^6).
$$

Thus the seemingly unusual numbers in the first part of the function are **mathematically determined coefficients**, not fitted parameters or arbitrary tuning constants. In the code, we evaluate the polynomial in nested (Horner) form, which avoids calculating each power separately:

```r
if(rho.excess < 0.01){
  return(rho.excess*(2 + rho.excess*(-2/3 + rho.excess*(4/9 + rho.excess*(-44/135 + rho.excess*104/405)))))
}
```

The choice to use this approximation only for $\delta<0.01$ (i.e. $\rho<1.01$) is numerical, not biological. It keeps the polynomial in a range where it is highly accurate. The first omitted term is $-40\delta^6/189$; relative to the leading term $2\delta$, its magnitude at the cutoff is approximately $1.06\times10^{-11}$. The cutoff is not a universal recommended constant; it was selected conservatively and checked numerically for this implementation.

### 2. Remaining litter sizes: Newton iteration

For $\delta\geq0.01$, rearrange the conditional mean equation to

$$
f(\lambda)=\lambda-\rho[1-\exp(-\lambda)]=0,
\qquad f'(\lambda)=1-\rho\exp(-\lambda).
$$

Newton's method (NIST DLMF §3.8) updates the candidate root by

$$
\lambda_{k+1}=\lambda_k-\frac{f(\lambda_k)}{f'(\lambda_k)}.
$$

There is a spurious zero root of the rearranged equation for every $\rho>1$. We want the unique positive root, corresponding to the ZTP mean. We initialize the iteration at $\lambda_0=\min(2\delta,\rho)$. Both arguments are upper bounds on that positive root: $\lambda<\rho$ follows immediately from the mean equation, and $\lambda\leq2\delta$ follows from $\delta=(\lambda/2)\coth(\lambda/2)+\lambda/2-1\geq\lambda/2$. Starting at the smaller upper bound gives a good starting point both near one and at large litter sizes. Since $f$ is convex on the positive real line and its slope is positive at the positive root, Newton iteration from this upper bound approaches the desired root from above in exact arithmetic.

The remainder of the implementation is

```r
rho <- 1 + rho.excess
lambda <- 2*rho.excess
if(lambda > rho){lambda <- rho}
for(i in 1:20){
  exp.lambda <- exp(-lambda)
  step <- (lambda - rho*(1 - exp.lambda))/(1 - rho*exp.lambda)
  lambda <- lambda - step
  if(abs(step) < 1e-12*lambda){
    return(lambda)
  }
}
return(lambda)
```

The multiplier 2 in the starting value follows from the leading term of the small-$\delta$ series and the upper-bound property; it is not arbitrary. The stopping tolerance $10^{-12}$ is a chosen *relative step size*, not a strict bound on root error. It provides ample precision for the likelihood while allowing early termination. The maximum of 20 iterations is a conservative computational safeguard, not an established universal constant. In an independent double-precision check over 10,000 log-spaced positive values of $\delta$ from $10^{-14}$ to $10^5$, the Newton branch needed at most five iterations. The function returns the final iterate if the cap is reached; it does not currently emit a non-convergence flag. The tested accuracy should not be interpreted as a guarantee for arbitrary extreme predictors, where floating-point overflow/underflow or evaluation of the truncated likelihood could still cause problems.

## Validation and consequences for inference

A standalone benchmark using simulated litter-size and offspring data compared the original formulation with A and B at matching conditional litter sizes (`benchmark_rho_parameterization.R`). Over 200 log-spaced values of $\delta$ between $10^{-12}$ and $10^3$, the maximum relative reconstruction error for $\delta$ was $5.91\times10^{-12}$ in both R and compiled C++, with no detected difference between the two implementations.

| Formulation | Compilation (s) | Calculation (ms/evaluation) | Log-likelihood |
|---|---:|---:|---:|
| Original | 8.13 | 25.20 | -770.5244 |
| A | 8.55 | 30.94 | -764.4264 |
| B | 11.35 | 33.86 | -764.4264 |

A and B have identical likelihoods at equivalent natural-scale parameter values (excluding priors on differently parameterized predictors). Numerical inversion added 9.4% to the calculation time relative to A; B was 34.4% slower than the original reproductive test model. These timings are for repeated compiled-model evaluations, not full-IPM MCMC efficiency. Fitting the full revised IPM for 1997–2024 with the restored immigration Poisson layer took approximately 15 minutes, comparable to the matching pre-ZTP baseline.

Posterior estimates were highly similar (`modelComparison.csv`, baseline vs. option B). All 1,424 paired marginal credible intervals overlapped; median absolute differences between paired posterior medians were 0.062 pups for age/year-specific $\rho$, 0.002 for pregnancy rate, and one female fox for total population size. In particular, the immigration parameters remained similar (medians of `avgImm`: 20.84 vs. 20.14; `sigma.Imm`: 35.80 vs. 37.03; `sigma.mO`: 0.237 vs. 0.218). This is a descriptive robustness comparison, not a formal equivalence or predictive-fit test.

The slightly larger estimated $\sigma_\rho$ (0.104 vs. 0.128) should be interpreted in light of the changed link. For the revised predictor, $d\log(\rho)/d\eta=(\rho-1)/\rho$; around $\rho=5$, the local multiplier is 0.8, so 0.128 on the new scale corresponds approximately to 0.102 on the old scale. The same qualification applies to age and covariate effects. Absolute predictor-scale variance components are also not directly comparable across these formulations.

The initializer, independent vital-rate models, posterior processing, age/covariate prediction and model comparison were adapted to the revised formulation. The vital-rate variance decomposition retains its predictor-scale calculation. LTREs, sensitivity/elasticity analyses and post-hoc parameter correlations retain their formulations because they use the natural-scale demographic quantity $\rho$. Immigration-model revisions are a separate task (repository issue [#15](https://github.com/COATnor/S_arcticfox_IPM/issues/15)).

## References and technical provenance

- Nater et al. (2021). *Contributions from terrestrial and marine resources stabilize predator populations in a rapidly changing climate*. Ecosphere 12(6): e03546. [doi:10.1002/ecs2.3546](https://doi.org/10.1002/ecs2.3546). Original IPM.
- NIST Digital Library of Mathematical Functions (DLMF), [§24.2, Bernoulli numbers and generating functions](https://dlmf.nist.gov/24.2), [§3.8(ii), Newton's rule](https://dlmf.nist.gov/3.8.ii), and [§4.13, Lambert W-function](https://dlmf.nist.gov/4.13). Standard mathematical identities and method, consulted when documenting the implementation.
- NIMBLE User Manual, [Chapter 13, user-defined distributions and functions for models](https://r-nimble.org/manual/cha-user-defined.html), especially §13.1.

The inverse-series coefficients were derived for this transformation using standard Taylor-series algebra; the hybrid algorithm, cutoff, tolerance and iteration cap are implementation choices, not taken from an ecological publication. The numerical and model-comparison results above are from our own tests. This note was drafted with AI assistance on 31 December 2026 for later incorporation into a model-revision vignette.
