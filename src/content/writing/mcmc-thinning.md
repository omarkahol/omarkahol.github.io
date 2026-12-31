---
title: "MCMC thinning"
description: "An analysis of the counter-benefits that arise from thinning or sub-sampling for MCMC"
pubDate: "2024-02-22"
category: "Statistics & UQ"
tags: ['MCMC', 'Bayesian', 'Statistics']
readingTime: "6 min read"
---

When running Markov Chain Monte Carlo (MCMC), **thinning** (or subsampling) consists of discarding $s - 1$ consecutive states and saving only 1 out of every $s$ samples. Practitioners typically thin chains for two reasons:

1. **Memory and storage:** Reducing the number of retained samples lowers downstream storage and post-processing costs.
2. **Autocorrelation:** Even with a well-tuned proposal, consecutive MCMC samples are correlated. Thinning reduces serial correlation between retained draws.

Since these retained samples are used to compute posterior expectations and statistics, a natural question arises: **does thinning actually improve estimator accuracy, or does it hurt it?** Below, we answer this directly by deriving the variance of the sample mean as a function of the thinning ratio.

---

## Variance of the Sample Mean Under Autocorrelation

Assume we have $n$ samples $\{q_i\}_{i=1}^n$ drawn from a Markov chain that has converged to its stationary distribution $p(q)$. We estimate the posterior mean $\mu = E(q)$ using the sample average:

$$
\begin{aligned}
\mu &= E(q) = \int_\mathcal{Q} q \, p(q) \, \dd q, \\
\muh &= \dfrac{1}{n} \summ{i}{1}{n} q_i.
\end{aligned}
$$

By linearity of expectation, $\muh$ remains an unbiased estimator even when the samples are correlated:

$$E(\muh) = \dfrac{1}{n}\summ{i}{1}{n} E(q_i) = \mu.$$

Defining the centered residuals $\qt_i = q_i - \mu$, the variance of the sample mean is:

$$\var(\muh) = E\left( (\muh - \mu)^2\right) = E\left( \dfrac{1}{n^2} \summ{i}{1}{n} \qt_i \summ{j}{1}{n} \qt_j\right).$$

Expanding the double product separates diagonal variance terms from cross-covariance terms:

$$\var(\muh) = \dfrac{1}{n^2} \left( \summ{i}{1}{n} E(\qt_i^2) + 2 \summ{i}{1}{n-1}\summ{j}{i+1}{n} E(\qt_i\qt_j) \right) = \dfrac{\sigma^2}{n} + \dfrac{2}{n^2} \summ{i}{1}{n-1}\summ{j}{i+1}{n} \cov(\qt_i,\qt_j).$$

---

## Effect of Exponential Autocorrelation and Thinning

Now assume an exponential decay in covariance between samples separated by lag $k = |i - j|$:

$$\cov(\qt_i,\qt_j) = \sigma^2 \exp\left( -\dfrac{|i-j|}{L}\right),$$

where $\sigma^2$ is the stationary variance and $L$ is the correlation length scale. Substituting this covariance model into the variance expression above (and noting that the summand depends only on $k = |i-j|$) yields:

$$\var(\muh) = \dfrac{\sigma^2}{n} \left( 1 + 2\frac{n-1}{n} \summ{k}{1}{n} \exp\left( -\dfrac{k}{L}\right) \right).$$

Now introduce the thinning factor $s \in \{1, \dots, n-1\}$, keeping 1 out of every $s$ samples ($s = 1$ means no thinning). Defining $\tilde{n} = \frac{n/s - 1}{n/s}$, the variance of the thinned estimator becomes:

$$\var(\muh) = \dfrac{\sigma^2}{n/s} \left( 1 + 2 \tilde{n}\summ{k}{1}{n/s} \exp\left( -\dfrac{k s}{L}\right) \right).$$

Evaluating the geometric sum:

$$\summ{k}{1}{n/s} \exp\left( -\dfrac{k s}{L}\right) = \dfrac{e^{-n/L}\left( e^{n/L}-1\right)}{e^{s/L}-1}.$$

To isolate the effect of thinning, we normalize the thinned variance by $L\frac{\sigma^2}{n}$ (which has units of variance and does not depend on $s$):

$$\dfrac{\var(\muh)}{L \frac{\sigma^2}{n}} = \frac{s}{L} \left( 1 - 2 \tilde{n} \dfrac{1-e^{-n/L}}{1-e^{s/L}} \right).$$

Writing this in terms of the dimensionless ratio $x = s/L$ and $c = \tilde{n}\left(1 - e^{-n/L}\right) \in [0, 1]$ gives:

$$f(x) = x \left(1 - 2\dfrac{c}{1-e^x} \right).$$

Here, $c \to 0$ corresponds to the fully correlated limit ($n \to 0$ or $L \to \infty$), while $c \to 1$ corresponds to the uncorrelated limit ($n \to \infty$ or $L \to 0$).

---

## Key Takeaway

For all $c \in [0, 1]$, $f(x)$ is **strictly monotonically increasing** with $x = s/L$. Thinning never improves the statistical quality of the mean estimator: discarding samples always throws away information and increases variance.

![Increase in estimator variance as a function of the thinning ratio s/L](/images/posts/mcmc_thinning/corr1.png)

However, the curve is nearly flat up to $s/L \approx 1$. In practice, **light thinning up to one correlation length ($s \le L$) incurs almost zero loss in accuracy while substantially reducing memory and storage overhead**.
