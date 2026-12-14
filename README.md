`HDMVMed` is an R package for causal mediation analysis with a high-dimensional set of
candidate mediators and a set of (possibly grouped/correlated) outcomes, following
Sun, Xiao and Wu (2026+). It estimates the direct effects (DEs), total indirect effects (TIDEs)
and mediator-wise partial indirect effects (PIDEs) of an exposure.

# Method

`hdmvmed()` implements the high-dimensional multivariate mediation estimator of Sun, Xiao, and Wu (2026+):

1. a multivariate sparse group lasso (MSGLasso) pilot fit of the outcomes on the
   mediators, with the exposure and confounders unpenalized, and the penalties chosen by
   EBIC (computed from least-squares refits, as in Chen and Chen, 2008);
2. debiasing of the pilot with the nodewise lasso (exposure and confounders unpenalized
   in the nodewise regressions; regularization parameter set at the theory rate);
3. an adaptive MSGLasso, with weights from the debiased pilot and its penalty chosen by
   EBIC, whose support is the selected set of mediators for each outcome.

A second debiasing step, from the pilot updated with the debiased coefficients of every
mediator selected for at least one outcome, reduces the finite-sample remainder bias, and
the standard errors account for it. Each TIDE sums the product of first-stage effects and debiased
coefficients over the mediators selected for at least one outcome (or, optionally, over
the outcome's own selected set). Inference uses Wald intervals (with the Sobel-type
variance for the TIDE) and joint-significance (MaxP) tests for the PIDEs; the total
effect is estimated by least squares. Cross-validated tuning and a bootstrap are
available as options. `hdmvm_sens()` performs a sensitivity analysis for unmeasured
mediator-outcome confounding.

By default, each mediator forms one group across all outcomes. Setting `outcome_groups = seq_len(q)` 
penalizes each mediator-outcome coefficient separately.

# Install

```{r}
devtools::install_github("ESunRoc/HDMVMed")
```

The package contains its own fast MSGLasso solver (`msglasso()`, `cv_msglasso()`), 
for which a C++ compiler is required.

For the simulation code and OMEI application results discussed in the paper, see
[https://github.com/ESunRoc/HDMVMediation](https://github.com/ESunRoc/HDMVMediation).

# References

Chen, J. and Chen, Z. (2008). Extended Bayesian information criteria for model selection
with large model spaces. *Biometrika*, 95, 759–771.

Li, Y., Nan, B., and Zhu, J. (2015). Multivariate sparse group lasso for the multivariate
multiple linear regression with an arbitrary group structure. *Biometrics*, 71, 354–363.

Sun, E., Xiao, J., and Wu, T. T. Causal mediation analysis for grouped outcomes and
high-dimensional mediators: identification, inference, and application. *Under Review*.

van de Geer, S., Bühlmann, P., Ritov, Y., and Dezeure, R. (2014). On asymptotically optimal
confidence regions and tests for high-dimensional models. *The Annals of Statistics*, 42,
1166–1202.
