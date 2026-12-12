# Package index

## Estimate weights

Fit the exposure (or censoring) models and compute inverse probability
weights.

- [`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
  : Estimate Inverse Probability Weights (Point Treatment)
- [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) :
  Estimate Inverse Probability Weights (Time Varying)
- [`ipwprobtm()`](https://tranhung93.github.io/ipw/reference/ipwprobtm.md)
  : Time-Varying Inverse Probability Weights From User-Supplied
  Probabilities

## Check the weights

Plots and summaries of the weights.
[`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md) is
experimental (new in ipw 1.4.0): its interface and output may change.

- [`ipwplot()`](https://tranhung93.github.io/ipw/reference/ipwplot.md) :
  Plot Inverse Probability Weights
- [`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md) :
  Diagnostic Plots for Inverse Probability Weights

## Standard errors

Experimental (new in ipw 1.4.0): the interface and output may change.

- [`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md) :
  Standard Errors that Account for Estimated Weights (M-estimation)

## Data preparation

- [`tstartfun()`](https://tranhung93.github.io/ipw/reference/tstartfun.md)
  : Compute Starting Time For Counting Process Notation

## Example data

- [`haartdat`](https://tranhung93.github.io/ipw/reference/haartdat.md) :
  HAART and Survival in HIV Patients
- [`basdat`](https://tranhung93.github.io/ipw/reference/basdat.md) :
  HIV: TB and Survival (Baseline Data)
- [`timedat`](https://tranhung93.github.io/ipw/reference/timedat.md) :
  HIV: TB and Survival (Longitudinal Measurements)
- [`healthdat`](https://tranhung93.github.io/ipw/reference/healthdat.md)
  : IQ, Income and Health
