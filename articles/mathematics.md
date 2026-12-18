# Mathematics and special cases

This vignette describes the general mathematical foundation for
Probability of Success (PoS) calculations in {pos} and derives the
special-case closed-form expressions it relies upon. Throughout, we will
use the convention that \mathcal{N}(\mu,\\ \sigma) denotes a normal
distribution with mean \mu and standard deviation \sigma.

## General theory

### PoS from a Wald approximation

We are interested in some parameter \theta: this is an effect measure,
comparing something between two groups. An example in the wild could be
the mean difference between arms in a clinical study. It need not be
only a mean difference: depending on the application, it may be a rate
ratio, rate difference, odds ratio, hazard ratio, transformations of
those, or some other measure entirely. Suppose we currently believe that
\theta \sim \operatorname{\mathcal{N}}(\delta,\\ \sigma\_\text{eff}),
where both \delta and \sigma\_\text{eff} are constants reflecting our
best guess (mean) of the effect and our uncertainty in the guess
(standard deviation), respectively. (Consider this a design prior, if
you are of a Bayesian persuasion). Assume also that we have an
asymptotically unbiased estimator \hat{\theta} for \theta, whose
asymptotic distribution given \theta is

\hat{\theta}\\\|\\\theta \sim \mathcal{N}\left(\theta,\\
\sigma\_{\hat{\theta}\\\|\\\theta}\\(\theta)\right),

where the variance \operatorname{Var}\hat{\theta}\\\|\\\theta =
\sigma\_{\hat{\theta}\\\|\\\theta}^2\\(\theta) depends on \theta.

What can then be said about the distribution of the estimator
\hat{\theta} for future studies? (Or, in Bayesian language, its
prior-predictive distribution?) From the laws of total expectation and
variance, we have

\mathbb{E}\\\hat{\theta} =
\mathbb{E}\\\[\mathbb{E}\\(\hat{\theta}\\\|\\\theta)\] =
\mathbb{E}\\\theta = \delta

and

\operatorname{Var}\hat{\theta}
=\mathbb{E}\\\operatorname{Var}(\hat{\theta}\\\|\\\theta) +
\operatorname{Var}\mathbb{E}\\ (\hat{\theta}\\\|\\\theta) =
\mathbb{E}\\\sigma\_{\hat{\theta}\\\|\\\theta}^2\\(\theta) +
\sigma\_\text{eff}^2.

To make this more tractable, let us assume that
\mathbb{E}\\\sigma\_{\hat{\theta}\\\|\\\theta}^2\\(\theta) \approx
\sigma\_{\hat{\theta}\\\|\\\theta}^2\\(\mathbb{E}\\\theta) =
\sigma\_{\hat{\theta}\\\|\\\theta}^2\\(\delta), that is, loosely, that
the mean sampling variance is well-approximated by its value at the mean
effect. Asymptotically, we then have the predictive distribution

\hat{\theta} \sim \mathcal{N}\left(\delta,\\
\sqrt{\sigma\_{\hat{\theta}\\\|\\\theta}^2\\(\delta) +
\sigma\_\text{eff}^2}\right).

By a Jensen-inequality-type argument, the first approximate equality for
\mathbb{E}\\\sigma\_{\hat{\theta}\\\|\\\theta}^2(\theta) becomes an
equality if the variance is an affine function of \theta, that is
\sigma\_{\hat{\theta}\\\|\\\theta}^2\\(\theta) = \beta + \gamma \theta
for some sane \beta,\gamma \in \mathbb{R}. Hence for the normal mean
difference, which is implemented in {pos} as
[`normal_diff()`](https://novonordisk-opensource.github.io/pos/reference/normal_diff.md),
the approximation is exact.

From now on, we will also assume that the asymptotic normal
distributions mentioned above are valid in finite samples. Formally,
this is the Wald approximation. Note that in {pos}, we typically use
effect measures that are transformed to make this approximation as good
as possible, for example the log odds ratio rather than the odds ratio.
The former lives on the Wald scale; the latter lives on the
back-transformed display scale.

Having derived this distribution, we would now like to calculate the
probability of realizing (that is observing) a successful \hat{\theta}
in a future study. What we mean by success is passing a success
threshold c in a particular direction. Taking the sense \hat\theta \< c
as success, we have

\begin{aligned} \mathbb{P}\\(\hat{\theta} \< c) &=
\mathbb{P}\\\left(\underbrace{\frac{\hat{\theta} - \delta
}{\sqrt{\sigma\_\text{eff}^2 +
\sigma\_{\hat{\theta}\\\|\\\theta}^2\\(\delta)}}}\_{\sim\\\mathcal{N}(0,\\
1)} \< \frac{c - \delta}{\sqrt{\sigma\_\text{eff}^2 +
\sigma\_{\hat{\theta}\\\|\\\theta}^2\\(\delta)}}\right) \\ &=
\Phi\left(\frac{c - \delta}{\sqrt{\sigma\_\text{eff}^2 +
\sigma\_{\hat{\theta}\\ \|\\\theta}^2\\(\delta)}}\right), \end{aligned}

where in the first line, we standardized \hat\theta to give us something
\sim\\\mathcal{N}(0,\\ 1). There is a very similar result for the
opposite sense of \hat\theta \> c, with a sign flip in the argument of
the standard-normal CDF \Phi(\cdot), because the two success senses are
complementary events. This gives the PoS expression

\text{PoS} = \Phi\\\left(\frac{c - \delta}{\sqrt{\sigma\_\text{eff}^2 +
\sigma\_{\hat{\theta}\\\|\\\theta}^2\\(\delta)}}\right), which is the
expression used in the {pos} functions, whose documentation uses the
shorthand \text{SE} = \sigma\_{\hat{\theta}\\\|\\\theta}\\(\delta) for
the standard error (SE) evaluated at the mean true effect. The
documentation also uses \sigma\_\text{pred} =
\sqrt{\sigma\_\text{eff}^2 + \text{SE}^2} for the predictive standard
deviation (SD) of \hat\theta, so that \text{PoS} = \Phi\left((c -
\delta)/\sigma\_\text{pred}\right). Such an expression for the PoS was
popularized in O’Hagan et al. (2005).

In {pos}, following Roychoudhury et al. (2018), the success threshold is
set by the strictest of the criteria implied by the relevance criterion
and the critical value of the significance test. For the success sense
we derived above, with a relevance criterion \delta\_\text{rel}, a
one-sided significance level \alpha, and a null value of \delta_0, this
gives

c = \min\left(\delta_0 - z\_{1-\alpha}\\\sigma\_{\hat{\theta}\\
\|\\\theta}\\(\delta),\\ \delta\_\text{rel}\right),

where \Phi\left(z\_{1-\alpha}\right) = 1 - \alpha. The expression for
the opposite success sense is very similar: exchange \min
\leftrightarrow \max, and switch the sign of the second term in the
first argument.

In stating the above significance criterion, that is the first argument
to the \min(\cdot,\\ \cdot), we have glossed over one subtlety that it
is worth discussing in more detail. In practice, we will have an
estimator not just for the effect, but also for its standard error. More
formally, to perform a significance test on a realized study, we
consider the Wald test statistic

\hat z\_\text{study} = \frac{\hat\theta -
\delta_0}{\sigma\_{\hat\theta\\\|\\\theta}(\hat\theta)},

where we evaluate the standard error at the estimator \hat\theta, rather
than at the true value \theta, which we do not know given only the
realized study. If we assume relative consistency of the estimated
standard error, that is

\frac{\sigma\_{\hat\theta\\\|\\\theta}(\hat\theta)}{\sigma\_{\hat\theta\\\|\\\theta}(\theta)}
\stackrel{\text{p}}\to 1,

then Slutsky’s theorem gives us that \hat z\_\text{study}
\stackrel{\text{d}}{\to} \mathcal{N}(0,\\ 1) when the true effect equals
the null value \delta_0. Hence the actual significance criterion in the
same sense as in the success threshold example above is

\hat\theta \< \delta_0 - z\_{1-\alpha}\\\sigma\_{\hat{\theta}\\
\|\\\theta}\\(\hat\theta).

Under the relative consistency assumption, replacing
\sigma\_{\hat{\theta}\\ \|\\\theta}\\(\hat\theta) by
\sigma\_{\hat{\theta}\\ \|\\\theta}\\(\theta) changes the significance
criterion by something negligible in probability on the scale of the
standard error. Finally, we make an additional approximation by
replacing \theta with \delta, in the same spirit as the Jensen-like
approximation of
\mathbb{E}\\\sigma\_{\hat{\theta}\\\|\\\theta}^2\\(\theta) \approx
\sigma\_{\hat{\theta}\\\|\\\theta}^2\\(\delta) from earlier in this
section. This recovers the significance criterion used in the package.

### Deriving the standard error of the effect estimator

To actually use the expressions above for anything, we need to find some
way of evaluating the variance
\sigma\_{\hat{\theta}\\\|\\\theta}^2\\(\theta) of the estimator. In
general, there may be no nice closed-form expressions for this variance,
but if we impose certain conditions on the estimator, and additionally
allow using the asymptotic variance as an approximation for the actual
finite variance, such forms do exist.

Let us make the assumption that our estimator \hat{\theta} is
asymptotically efficient, by which we mean that it asymptotically
achieves the Cramér–Rao bound. This efficiency requirement is not
particularly restrictive: maximum-likelihood estimators satisfy this,
for example. This means that we can extract its asymptotic variance from
the inverse of the Fisher information.

For some simple cases there are ‘quicker’ ways of deriving the standard
error, and we will mention them in passing. However, the Fisher
information route gives a nice single-concept approach that works for a
large class of things in the same way and gives a principled method for
adding new distributions to the package in the future.

More specifically, let X(\eta) be the random variable representing a
single within-group iid observation from the appropriate distribution.
It is parameterized by a within-group parameter \eta and has likelihood
(density) L\_{X(\eta)}(x). The log-likelihood is \ell\_{X(\eta)}(x) =
\ln\\ L\_{X(\eta)}(x), and the Fisher information for \eta is

I(\eta) = -\mathbb{E}\left(\frac{\partial^2}{\partial\eta^2}\\
\ell\_{X(\eta)}(x)\right) = -\int\_{x \\\in\\
\operatorname{Range}{X(\eta)}} L\_{X(\eta)}(x)\\
\frac{\partial^2}{\partial\eta^2}\\ \ell\_{X(\eta)}(x)\\ \text{d}x\\.

Notice that for discrete X(\eta), the measure in the integral is also
discrete (the counting measure, loosely a sum of Dirac measures), such
that the integral collapses to the sum \sum\_{x \\\in\\
\operatorname{Range}{X(\eta)}}. In practice, we can take shortcuts since
we often know the expectation of various terms in the second derivative
of the log-likelihood, and so will rarely need to evaluate the
integral/sum directly.

With n_1 observations and \eta = \eta_1 in group 1 and similarly in
group 2, and assuming that the two groups are independent, the total
Fisher information for \eta_i within each group is just n_i\\ I(\eta_i).
The joint Fisher information for (\eta_1,\\ \eta_2) is then

I(\eta_1, \eta_2) = {\def\arraystretch{1.5}\begin{bmatrix} n_1\\
I(\eta_1) & 0 \\ 0 & n_2\\ I(\eta_2) \\ \end{bmatrix}}

Now suppose we make a parameter transformation (\eta_1,\\ \eta_2) \to
(\theta,\\ \eta_2), with \theta = \theta(\eta_1,\\ \eta_2). This is our
\theta from above: we have gone from two within-group parameters to one
effect measure parameter and one reference within-group parameter.
Notice that the reference group is group 2: this is the choice used
throughout {pos}. The inverse Jacobian for the back-transformation
(\eta_1,\\ \eta_2) \leftarrow (\theta,\\ \eta_2), is

J^{-1} = {\def\arraystretch{1.5}\begin{bmatrix}
\frac{\partial\theta}{\partial\eta_1} &
\frac{\partial\theta}{\partial\eta_2} \\
\frac{\partial\eta_2}{\partial\eta_1} &
\frac{\partial\eta_2}{\partial\eta_2} \\ \end{bmatrix}} =
{\def\arraystretch{1.5}\begin{bmatrix}
\frac{\partial\theta}{\partial\eta_1} &
\frac{\partial\theta}{\partial\eta_2} \\ 0 & 1 \\ \end{bmatrix}}, and
the joint Fisher information for the new parameters is the
transformation under the Jacobian, namely I\_\text{new}(\theta,\\
\eta_2) = J^\text{T}\\ I(\eta_1,\\ \eta_2)\\ J. The desired asymptotic
variance for \hat{\theta} is then the first diagonal element of the
inverse Fisher information, which is explicitly

\sigma\_{\hat{\theta}\\ \|\\ \theta}^2(\theta) =
\[I\_\text{new}^{-1}(\theta,\\ \eta_2)\]\_{1,1} =
\frac{1}{\det{I\_\text{new}(\theta,\\ \eta_2)}}\\
\[I\_\text{new}(\theta,\\ \eta_2)\]\_{2,2}.

Note that explicit dependence on the reference-group parameter is
omitted in this standard-error notation for clarity.

In the above you might feel that we have defined the Jacobian
‘backwards’, in the sense that we consider the inverse Jacobian to be
the natural object. This is somewhat related to derivatives transforming
‘the other way round’ to vectors, and indeed the Fisher information
transforms like a second derivative does, which is intuitive from its
definition as an expectation from above.

That said, defining it like this is also just a matter of convenience
for later calculation and notation. If you prefer thinking in the
opposite sense, feel free to do it the other way round and put J
\leftrightarrow J^{-1} from now on.

This can then be plugged back in to our earlier expression for the PoS
in [PoS from a Wald approximation](#pos_from_wald_approximation).

To conclude, we now have a general closed-form recipe for calculating
PoS under the Wald assumption. PoS is calculated using a standard normal
CDF, where part of the predictive variance, namely the variance of the
estimator, is derived from the inverse Fisher information.

## Special cases

Let’s now run through this general process for the distributions and
effect measures implemented in {pos}.

### The binomial odds ratio (`binom_or()`)

For a single iid Bernoulli observation with probability p, we have X(p)
\in \\0,\\ 1\\ and a likelihood L\_{X(p)}(x) = p^x\\ (1-p)^{1-x}. Hence

\ell\_{X(p)}(x) = x \ln\\ p + (1-x) \ln(1-p)\qquad \text{and} \qquad
\frac{\partial^2}{\partial{p^2}} \ell\_{X(p)}(x) = -\frac{x}{p^2} -
\frac{1-x}{(1-p)^2}.

We have \mathbb{E}\\{x} = p, and thus the Fisher information for a
single observation is I(p) = \frac{1}{p (1-p)}. Hence the joint Fisher
information for the within-group parameters (p_1,\\ p_2) is

I(p_1,\\ p_2) = {\def\arraystretch{1.5}\begin{bmatrix} \frac{n_1}{p_1
(1-p_1)} & 0 \\ 0 & \frac{n_2}{p_2 (1-p_2)} \\ \end{bmatrix}}.

Notice that this expression is not surprising at all: for a Bernoulli
random variable X(p) \in \\0,\\ 1\\, we have \operatorname{Var} X(p) = p
(1- p), and so for n iid X_i(p) \overset{\text{d}}{=} X(p), the variance
of the estimator \hat{P} = \frac{1}{n}\sum_i X_i(p) is just
\operatorname{Var} \hat{P} = n \cdot \frac{1}{n^2}\operatorname{Var}X(p)
= \frac{p (1 - p)}{n}.

The effect measure of interest here is the log odds ratio, namely

\text{LOR}(p_1,\\ p_2) =
\ln\left\[\left.\frac{p_1}{1-p_1}\right/\frac{p_2}{1-p_2}\right\].

The relevant Jacobians for the back-transformation (p_1\\ p_2)
\leftarrow (\text{LOR},\\ p_2) are

J^{-1} = {\def\arraystretch{1.5}\begin{bmatrix} \frac{1}{p_1 (1-p_1)} &
-\frac{1}{p_2 (1-p_2)} \\ 0 & 1 \\ \end{bmatrix}} \qquad \text{and
hence} \qquad J = {\def\arraystretch{1.5}\begin{bmatrix} p_1 (1-p_1) &
\frac{p_1 (1-p_1)}{p_2 (1-p_2)} \\ 0 & 1 \\ \end{bmatrix}}.

Grinding out the matrix algebra, the joint Fisher information for the
new parameters (\text{LOR}, p_2) is

I\_\text{new}(\text{LOR},\\ p_2) =
{\def\arraystretch{1.5}\begin{bmatrix} n_1\\ p_1\\ (1-p_1) & \frac{n_1\\
p_1\\ (1-p_1)}{p_2 (1-p_2)} \\ \frac{n_1\\ p_1\\ (1-p_1)}{p_2 (1-p_2)} &
\frac{n_1\\ p_1\\ (1-p_1)}{p_2^2 (1-p_2)^2} + \frac{n_2}{p_2 (1-p_2)} \\
\end{bmatrix}}

with

\det{I\_\text{new}(\text{LOR},\\ p_2)} = \frac{n_1\\ n_2\\ p_1
(1-p_1)}{p_2 (1-p_2)},

and finally, substituting gives us the expression from the package,
namely

\sigma\_{\widehat{\text{LOR}}\\ \|\\ \text{LOR}(p_1,\\ p_2)}^2 =
\frac{1}{n_1\\ p_1 (1-p_1)} + \frac{1}{n_2\\ p_2 (1-p_2)}.

### The binomial risk ratio (`binom_rr()`)

We can reuse the joint Fisher information I(p_1,\\ p_2) from the
exposition for the [binomial odds ratio](#binomial_odds_ratio). This
time, our effect measure of interest is the log risk ratio, namely

\text{LRR}(p_1,\\ p_2) = \ln\left(\frac{p_1}{p_2}\right).

The relevant Jacobians for the back-transformation (p_1,\\ p_2)
\leftarrow (\text{LRR},\\ p_2) are

J^{-1} = {\def\arraystretch{1.5}\begin{bmatrix} \frac{1}{p_1} &
-\frac{1}{p_2} \\ 0 & 1 \\ \end{bmatrix}} \qquad \text{and hence} \qquad
J = {\def\arraystretch{1.5}\begin{bmatrix} p_1 & \frac{p_1}{p_2} \\ 0 &
1 \\ \end{bmatrix}}.

Grinding out the matrix algebra, the joint Fisher information for the
new parameters (\text{LRR},\\ p_2) is

I\_\text{new}(\text{LRR},\\ p_2) =
{\def\arraystretch{1.5}\begin{bmatrix} \frac{n_1\\ p_1}{1 - p_1} &
\frac{n_1\\ p_1}{p_2 (1-p_1)} \\ \frac{n_1\\ p_1}{p_2 (1-p_1)} &
\frac{n_1\\ p_1}{p_2^2 (1-p_1)} + \frac{n_2}{p_2 (1-p_2)} \\
\end{bmatrix}}

with

\det{I\_\text{new}(\text{LRR},\\ p_2)} = \frac{n_1\\ n_2\\ p_1}{p_2
(1-p_1)(1-p_2)},

and finally, substituting gives us the expression from the package,
namely

\sigma\_{\widehat{\text{LRR}}\\ \|\\ \text{LRR}(p_1, p_2)}^2 = \frac{1 -
p_1}{n_1\\ p_1} + \frac{1 - p_2}{n_2\\ p_2}.

### The binomial risk difference (`binom_rd()`)

Again, let us reuse the joint Fisher information from the [binomial odds
ratio](#binomial_odds_ratio) exposition. This time the effect measure is
simply the untransformed risk difference:

\text{RD} = p_1 - p_2.

Thus the Jacobians for the back-transformation (p_1,\\ p_2) \leftarrow
(\text{RD},\\ p_2) have the simple form

J^{-1} = {\def\arraystretch{1.5}\begin{bmatrix} 1 & -1 \\ 0 & 1 \\
\end{bmatrix}} \qquad \text{and hence} \qquad J =
{\def\arraystretch{1.5}\begin{bmatrix} 1 & 1 \\ 0 & 1 \\ \end{bmatrix}}.

The joint Fisher information for the new parameters (\text{RD},\\ p_2)
is then

I\_\text{new}(\text{RD},\\ p_2) = {\def\arraystretch{1.5}\begin{bmatrix}
\frac{n_1}{p_1 (1 - p_1)} & \frac{n_1}{p_1 (1 - p_1)} \\ \frac{n_1}{p_1
(1 - p_1)} & \frac{n_1}{p_1 (1 - p_1)} + \frac{n_2}{p_2 (1 - p_2)} \\
\end{bmatrix}}

with

\det{I\_\text{new}(\text{RD},\\ p_2)} = \frac{n_1\\ n_2}{p_1(1 -
p_1)p_2(1 - p_2)},

and substitution gives the expression from the package:

\sigma\_{\widehat{\text{RD}}\\ \|\\ \text{RD}(p_1,\\ p_2)}^2 = \frac{p_1
(1 - p_1)}{n_1} + \frac{p_2 (1 - p_2)}{n_2}

### The negative-binomial rate ratio (`negbin_rr()`)

We will omit the dispersion parameter from the Fisher information and
focus only on the mean. This is fine, because the joint Fisher
information for the mean and dispersion parameter turns out to be
diagonal, and hence efficient estimators for those are asymptotically
uncorrelated.

For a single iid negative-binomial observation with mean \mu and
dispersion parameter \phi, we have X(\mu) \in \mathbb{N}\_0 with

L\_{X(\mu)}(x) = \frac{\Gamma\left(x +
\frac{1}{\phi}\right)}{x!\\\Gamma\left(\frac{1}{\phi}\right)}(1 +
\phi\mu)^{-\frac{1}{\phi}}\left(1 + \frac{1}{\phi\mu}\right)^{-x}

and so

\ell\_{X(\mu)}(x) = -\frac{1}{\phi}\ln(1 + \phi\mu) - x\ln\left(1 +
\frac{1}{\phi\mu}\right) + \text{terms without \$\mu\$}.

Taking derivatives gives us

\frac{\partial^2}{\partial \mu^2}\ell\_{X(\mu)}(x) = \frac{\phi\mu^2 -
(1+2\phi\mu)x}{(\mu + \phi\mu^2)^2}.

Since \mathbb{E}\\ x = \mu, the Fisher information for a single
observation is I(\mu) = \frac{1}{\mu + \phi \mu^2}. The joint Fisher
information for (\mu_1,\\ \mu_2), assuming a common dispersion
parameter, is then

I(\mu_1,\\ \mu_2) = {\def\arraystretch{1.5}\begin{bmatrix}
\frac{n_1}{\mu_1 + \phi\mu_1^2} & 0 \\ 0 & \frac{n_2}{\mu_2 +
\phi\mu_2^2} \\ \end{bmatrix}}.

Notice that these expressions are what we would intuitively expect,
because this parameterization of the negative-binomial likelihood is
exactly such that \operatorname{Var}X(\mu) = \mu + \phi \mu^2.

The effect measure we want here is the log rate ratio, that is

\text{LRR}(\mu_1,\\ \mu_2) = \ln\left(\frac{\mu_1}{\mu_2}\right).

This has the same functional form as the [binomial risk
ratio](#binomial_risk_ratio), and hence the relevant Jacobians will also
have the same functional form. Using those, we will end up with a joint
Fisher information for the new parameters (\text{LRR},\\ \mu_2) of

I\_\text{new}(\text{LRR},\\ \mu_2) =
{\def\arraystretch{1.5}\begin{bmatrix} \frac{n_1\\\mu_1^2}{\mu_1 + \phi
\mu_1^2} & \frac{n_1\\\mu_1^2}{\mu_2 (\mu_1 + \phi \mu_1^2)} \\
\frac{n_1\\\mu_1^2}{\mu_2 (\mu_1 + \phi \mu_1^2)} &
\frac{n_1\\\mu_1^2}{\mu_2^2 (\mu_1 + \phi \mu_1^2)} + \frac{n_2}{\mu_2 +
\phi \mu_2^2} \\ \end{bmatrix}}

with

\det{I\_\text{new}(\text{LRR},\\ \mu_2)} = \frac{n_1\\ n_2\\
\mu_1^2}{(\mu_1 + \phi \mu_1^2)(\mu_2 + \phi \mu_2^2)}.

Finally, substitution gives the expression from the package:

\sigma\_{\widehat{\text{LRR}}\\ \|\\ \text{LRR}(\mu_1,\\ \mu_2)}^2 =
\frac{\frac{1}{\mu_1} + \phi}{n_1} + \frac{\frac{1}{\mu_2} + \phi}{n_2}.

### The negative-binomial rate difference (`negbin_rd()`)

We already derived the joint Fisher information for (\mu_1,\\ \mu_2) in
the section on the [negative-binomial rate
ratio](#negative_binomial_rate_ratio). The effect measure we want this
time is the rate difference, namely

\text{RD} = \mu_1 - \mu_2.

This has the same function form as the [binomial risk
difference](#binomial_risk_difference), and hence the Jacobians will
also have the same functional form as for that. Using those, we find
that the joint Fisher information for (\text{RD},\\ \mu_2) is

I\_\text{new}(\text{RD},\\ \mu_2) =
{\def\arraystretch{1.5}\begin{bmatrix} \frac{n_1}{\mu_1 + \phi \mu_1^2}
& \frac{n_1}{\mu_1 + \phi \mu_1^2} \\ \frac{n_1}{\mu_1 + \phi \mu_1^2} &
\frac{n_1}{\mu_1 + \phi \mu_1^2} + \frac{n_2}{\mu_2 + \phi \mu_2^2} \\
\end{bmatrix}}

with

\det{I\_\text{new}(\text{RD},\\ \mu_2)} = \frac{n_1\\ n_2}{(\mu_1 + \phi
\mu_1^2)(\mu_2 + \phi \mu_2^2)}.

This gives a variance after substitution of

\sigma\_{\widehat{\text{RD}}\\ \|\\ \text{RD}(\mu_1,\\ \mu_2)}^2 =
\frac{\mu_1 + \phi \mu_1^2}{n_1} + \frac{\mu_2 + \phi \mu_2^2}{n_2},

as in the package implementation.

### The Poisson rate ratio (`poisson_rr()`)

In our parameterization, the Poisson distribution is the limit of the
negative-binomial distribution as the dispersion parameter goes to zero.
Hence we can just steal from the section on the [negative-binomial rate
ratio](#negative_binomial_rate_ratio) and send the dispersion parameter
\phi \to 0, which simply gives the familiar

\sigma\_{\widehat{\text{LRR}}\\ \|\\ \text{LRR}(\mu_1,\\ \mu_2)}^2 =
\frac{1}{n_1\\ \mu_1} + \frac{1}{n_2\\ \mu_2}.

### The Poisson rate difference (`poisson_rd()`)

We can again use the negative-binomial results in the limit of zero
dispersion, as was done for the case of the [Poisson rate
ratio](#poisson_rate_ratio). So borrowing from the section on the
[negative-binomial rate difference](#negative_binomial_rate_difference),
we obtain the simple and familiar

\sigma\_{\widehat{\text{RD}}\\ \|\\ \text{RD}(\mu_1,\\ \mu_2)}^2 =
\frac{\mu_1}{n_1} + \frac{\mu_2}{n_2}.

### The normal mean difference (`normal_diff()`)

In a similar fashion to the [negative binomial rate
ratio](#negative_binomial_rate_ratio), since the joint Fisher
information for the mean and variance is diagonal, we may focus just on
the mean.

For a single iid normal observation with mean \mu and residual standard
deviation \sigma, we have X(\mu) \in \mathbb{R} with

L\_{X(\mu)}(x) = \frac{1}{\sqrt{2 \pi \sigma^2}}\exp\left(-\frac{(x -
\mu)^2}{2 \sigma^2}\right)

and so

\ell\_{X(\mu)}(x) = -\frac{(x - \mu)^2}{2 \sigma^2} + \text{terms
without \$\mu\$}.

Taking two derivatives gives us

\frac{\partial^2}{\partial \mu^2}\ell\_{X(\mu)}(x) =
-\frac{1}{\sigma^2},

and since this is a constant, the Fisher information for a single
observation is trivially I(\mu) = \frac{1}{\sigma^2}. Note that this is
completely as expected, since by definition \operatorname{Var}{X(\mu)} =
\sigma^2. The joint Fisher information for (\mu_1,\\ \mu_2), assuming a
common residual variance, is then

I(\mu_1,\\ \mu_2) = {\def\arraystretch{1.5}\begin{bmatrix}
\frac{n_1}{\sigma^2} & 0 \\ 0 & \frac{n_2}{\sigma^2} \\ \end{bmatrix}}.

The effect measure is simply the untransformed mean difference:

\text{MD} = \mu_1 - \mu_2.

This has the same function form as the [binomial risk
difference](#binomial_risk_difference), and hence the Jacobians will
also have the same functional form as for that. Using those, we find
that the joint Fisher information for (\text{MD},\\ \mu_2) is

I\_\text{new}(\text{MD},\\ \mu_2) =
{\def\arraystretch{1.5}\begin{bmatrix} \frac{n_1}{\sigma^2} &
\frac{n_1}{\sigma^2} \\ \frac{n_1}{\sigma^2} & \frac{n_1}{\sigma^2} +
\frac{n_2}{\sigma^2} \\ \end{bmatrix}}

with

\det{I\_\text{new}(\text{MD},\\ \mu_2)} = \frac{n_1\\ n_2}{\sigma^4}.

Substituting, we get the familiar expression

\sigma\_{\widehat{\text{MD}}\\ \|\\ \text{MD}(\mu_1,\\ \mu_2)}^2 =
\left(\frac{1}{n_1} + \frac{1}{n_2}\right)\sigma^2.

### The survival hazard ratio (`surv_hr()`)

A full treatment from the Cox partial likelihood or similar is not
particularly enlightening, so the argument presented here will be more
heuristic. In that spirit, we will assume independent waiting times and
not be particularly rigorous in justifying approximations.

A constant within-group hazard \lambda gives an exponential waiting time
T. Since changing the hazard by a multiplicative factor just scales the
entire distribution in inverse proportion along the time axis by the
same factor, the relative variability
\sqrt{\operatorname{Var}T}\\/\\\mathbb{E}\\T must be constant. From the
exponential distribution having equal mean and standard deviation of
1/\lambda, the constant is unity.

Observing many events m, the maximum-likelihood estimator for the hazard
is \hat\lambda = 1/\overline{T}, and hence the associated estimator for
the log hazard is \ln\hat\lambda = -\ln \overline T. Applying the delta
method, we get the approximation \operatorname{Var}\ln\hat\lambda
\approx \operatorname{Var}\overline T\\ /\\ \mathbb{E}^2\\ \overline T =
\frac{1}{m}\\ \operatorname{Var} T\\ /\\ \mathbb{E}^2\\ T = \frac{1}{m}.
Hence, asymptotically, the information about the log hazard is one unit
per event, and the expected information in group 1 is the expected
number of events in that group, d_1, and similarly for group 2, d_2.
Since the log hazard ratio is the difference of the log hazards in each
group, we can just take the reciprocals of the within-group informations
and add to recover the package’s expression of

\sigma\_{\widehat{\text{LHR}}\\ \|\\ \text{LHR}}^2 = \frac{1}{d_1} +
\frac{1}{d_2}.

## Two- versus one-sample statistics

In all of the above treatment, we have been considering two-sample
effect measure statistics, where the idea is to compare some
within-group measure using observations of n_1 participants in group 1
and of n_2 participants in group 2. The exception is the [survival
hazard ratio](#survival_hazard_ratio), where it is instead d_1 expected
events in group 1 and d_2 expected events in group 2. But what if we
want to use a one-sample statistic instead, for example when comparing a
single newly observed group against a known reference-group parameter?

Luckily for us, this can be viewed as a comparison against a second
group with perfect information, which corresponds to the limit n_2 \to
\infty (or d_2 \to \infty in the survival case). A one-sample test is
then simply achieved by passing `n2 = Inf` (or `events2 = Inf`) to the
same functions as for the two-sample case, with no additional
mathematics or code needed.

## References

O’Hagan, Anthony, John W. Stevens, and Michael J. Campbell. 2005.
“Assurance in Clinical Trial Design.” *Pharmaceutical Statistics* 4 (3):
187–201. <https://doi.org/10.1002/pst.175>.

Roychoudhury, Satrajit, Nicolas Scheuer, and Beat Neuenschwander. 2018.
“Beyond p-Values: A Phase II Dual-Criterion Design with Statistical
Significance and Clinical Relevance.” *Clinical Trials* 15 (5): 452–61.
<https://doi.org/10.1177/1740774518770661>.
