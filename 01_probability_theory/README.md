# 1 · Probability theory

[Run probability.cpp](examples/probability.cpp) with `./build/probability`. Keep the [measurement table](../README.md#the-running-experiment) nearby.

## From measurements to a joint Gaussian

Let $q$ collect all seven positions. Each relative measurement contributes a row $a_i^\top$ with $-1$ at the source and $+1$ at the destination. Independent sensor errors give a product of likelihoods conditional on $q$. Include the prior as row zero. With unit variances,

$$
p(q\mid b)\propto\prod_i \exp[-(a_i^\top q-b_i)^2/2].
$$

For other independent standard deviations, divide each row and its reading by $\sigma_i$ first. This is whitening. Taking the negative logarithm gives the MAP objective

$$
\tfrac12\|Aq-b\|^2=\tfrac12q^\top Hq-\eta^\top q+\mathrm{const},
\qquad H=A^\top A,\quad \eta=A^\top b.
$$

Completing the square gives $\mathcal N(\mu,\Sigma)$ with $H\mu=\eta$ and $\Sigma=H^{-1}$. The code forms the inverse to inspect every covariance. For the mean alone, solve the system directly.

![Covariance and information patterns](figures/probability.svg)

## Correlation and conditional independence

For fixed readings, the joint density of two blocks factors as $p(u,v)=p(u\mid v)p(v)$. Integrating over $v$ gives the marginal $\mathcal N(\mu_u,\Sigma_{uu})$. Observing $v=t$ instead gives

$$
K=\Sigma_{uv}\Sigma_{vv}^{-1},\qquad
u\mid v=t\sim\mathcal N(\mu_u+K(t-\mu_v),\Sigma_{uu}-K\Sigma_{vu}).
$$

Take $u=x_2$ and $v=x_1$. The variance falls from $8/3$ to $1$ square metres. Fixing $x_1$ one metre above its mean moves the mean of $x_2$ from $2.06667$ to $3.06667$.

The code also evaluates $\Sigma_{02}-\Sigma_{01}\Sigma_{12}/\Sigma_{11}=0$. Thus $x_0$ and $x_2$ become independent given $x_1$ in this Gaussian. In general a zero precision entry describes conditioning on **all** other variables. Here the single separator suffices.

**Reading.** Koller and Friedman, *Probabilistic Graphical Models*, Chapter 2 and Part I. Barfoot, *State Estimation for Robotics*, second edition, Part I. Continue to [linear solvers](../02_numerical_linear_algebra/).
