# Preliminary Blocks for the Complete PH Model

The preliminary estimations provide starting values and calibrations for the
complete preferred-habitat model.

## 1. Macro block under EH

Run script:

```r
source("Scripts/model/runs/prelim_macro_EH.R")
```

Main output:

```text
Results/model/prelim_macro_EH.Rda
Results/figures/model/prelim_macro_EH_fit.pdf
```

Purpose:

- estimate/calibrate the macro transition for \(m_t=(L_t,S_t,C_t,\pi_t)'\);
- initialize the legacy affine GDP-growth law
  \(\Delta y_t=\mu_{y,0}+\mu_{y,1}'m_t\);
- initialize macro shock standard deviations;
- initialize short-rate and inflation mean parameters.

Important convention:

`constrain_dy_variance = TRUE` is an optional preliminary-stage normalization
that rescales `mu_y1` so the model-implied unconditional variance of GDP growth,
including measurement error, equals the sample variance of observed `dy`. The
benchmark preliminary run leaves this switch off.

### GDP growth regression

`complete_model_estimation.R` runs the preliminary OLS regression for a
fresh start. When restarting from an estimate, it uses the saved equation
unless `RW_GDP_GROWTH_MODE=ols` is set.
It projects the observed short rate on the first two principal components of
the nominal yield panel. Each component is multiplied by its short-rate
regression coefficient to obtain the \(L\) and \(S\) proxies.
The regression uses lagged growth, \(L\), \(S\), and inflation. Its intercept,
slopes, and residual standard deviation initialize the GDP growth state and
its innovation. The data and coefficients use quarterly decimals. The one-year
growth survey measures the mean of the next four quarterly growth rates.

Select the `gdp_growth` estimation block to re-estimate these parameters in
the complete model. The default macro block keeps the OLS values fixed.
`RW_GDP_GROWTH_MODE=saved` uses the GDP equation in the starting model, which
also allows a saved affine-growth specification to be replayed.

### Inflation trend

The complete estimation uses \(\pi_t=\bar\pi+\lambda L_t+z_t\), with
\(z_{t+1}=\rho_z z_t+\sigma_z\varepsilon^z_{t+1}\). The preliminary fit uses
the same level proxy as the GDP growth regression. It fits the transition
for realized inflation and the expected average of the next 40 quarterly
inflation rates measured by the ten-year SPF, with separate error variances.
Both series enter in quarterly decimals.

By default, \(\lambda\) and \(\rho_z\) are fixed at the preliminary estimates.
The first run with a trend initializes \(\phi_L\) and \(\sigma_L\) from
the level proxy when both macro dynamics and macro shocks are selected.
In other runs, the calibration conditions on the starting model's
\(\phi_L\). The complete-model macro block estimates these two level
parameters and the gap innovation standard deviation \(\sigma_z\).

Use `RW_COMPLETE_BLOCKS=macro,inflation_trend` to estimate \(\lambda\) and
\(\rho_z\) alongside the other macro parameters. `RW_INFLATION_TREND_MODE=saved`
uses the inflation equation in the starting specification.

## 2. Government debt schedule block

Run script:

```r
source("Scripts/model/runs/prelim_gov_issuance_with_TIPS.R")
```

Main output:

```text
Results/model/prelim_gov_issuance_with_TIPS.Rda
Results/figures/model/prelim_gov_issuance_with_TIPS_fit.pdf
Results/figures/model/prelim_gov_issuance_with_TIPS_lambdas.pdf
```

Purpose:

- estimate the shape of the nominal government debt-level profile at selected
  maturity knots, with linear interpolation and unit-sum shape normalization;
- estimate one curvature parameter \(\kappa_M\) for the nominal maturity tilt,
  starting from the nested linear case \(\kappa_M=1\);
- initialize the government supply factors
  \((d_{G,t},\ell^M_{G,t},\ell^\pi_{G,t})'\);
- provide starting values for the complete-model `Lambda_G` objects.

### Loading restrictions

In the baseline `debt_only` mode:

- the nominal and TIPS debt-level loadings are nonnegative and sum jointly to
  one. Their respective masses are (1-\omega_G^\pi) and
  \(\omega_G^\pi\), where the benchmark TIPS share \(\omega_G^\pi\) is
  calibrated to the sample average;
- a total-debt-factor innovation therefore scales nominal debt and TIPS in
  their benchmark shares and respective average maturity profiles;
- the nominal maturity tilt is
  \[
  q_h(\kappa_M)=\operatorname{sgn}(h-\bar h)
  |h-\bar h|^{\kappa_M},\qquad
  \tau_h=\frac{q_h-\bar q}{\sum_j(q_j-\bar q)_+};
  \]
  it is therefore monotone, zero-sum, and has unit positive mass;
- \(\kappa_M\) is estimated on \([0.25,4]\) through a logistic
  transformation;
- the maturity factor loads only on nominal debt:
  \(\lambda^{\$,M}_{G,h}=\tau_h\) and
  \(\lambda^{\pi,M}_{G,h}=0\);
- the zero-mean indexation factor replaces nominal debt with TIPS maturity by
  maturity. Both legs use the average observed TIPS maturity profile, so total
  debt at every maturity is unchanged.

With \(K\) nominal maturity knots, the government-loading block therefore has
\(K\) free transformed parameters: \(K-1\) relative knot heights and one
curvature parameter.

### Relationship with the complete model

The preliminary estimates are starting values, not fixed calibrations. In
`complete_model_estimation.R`, selecting `government_loadings` (or its
`government` bundle) re-estimates both the knot-height parameters and
\(\kappa_M\).

When `start_from_best_model = TRUE`, the saved complete-model loadings are
preserved by default. Set
`refresh_prelim_issuance_when_starting_from_best = TRUE` only when a newly
estimated preliminary profile should deliberately replace them; follow that
refresh with a government or joint estimation run. Old saved specifications
without \(\kappa_M\) migrate to the nested linear value \(\kappa_M=1\).
Saved specifications predating the scale/indexation decomposition use their
former average ILB level to recover \(\omega_G^\pi\); the indexation tilt is then
recentered to have zero unconditional mean.

### Issuance convention

This preliminary block uses a simplified aging identity for issuance. In the
complete model, issuance should be measured using the price-adjusted iota
equations implemented in `compute_iota_specs()`.

### Total debt transition

The complete estimation calibrates this transition before solving for prices.
It averages the observed nominal and TIPS schedules to obtain the reference
portfolio, projects quarterly GSW log discount factors on the yield proxies
and CPI inflation, and anchors the one-quarter nominal bond to the short rate.
The curvature state uses the sign and innovation scale of the third principal
component. The transition uses realized real GDP growth and the model's CPI
convention for nominal GDP growth and TIPS indexation.

The preliminary regression subtracts the mechanical accumulation terms from
observed debt and estimates residual persistence around the sample mean. The
existing government persistence bounds apply to persistence including the
reference portfolio's carry. The residual standard deviation is calculated
at the resulting persistence. The complete likelihood holds the residual
standard deviation fixed and estimates total debt persistence in the
`debt_persistence` block. Debt
inherits contemporaneous macro shocks through the accumulation term and has
an independent residual innovation. The required surplus is calculated with
equilibrium prices after solving the complete model.

`RW_DEBT_TRANSITION_MODE=saved` uses the debt equation in the starting
specification, including the older reduced-form equation in legacy fits.
Set `RW_DEBT_TRANSITION_MODE=preliminary` to rebuild the reference transition
when starting from a legacy fit. The default run estimates the benchmark
blocks jointly. `RW_COMPLETE_BLOCKS` selects a subset of those blocks.
