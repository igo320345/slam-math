# 1 · Probability theory

A robot records odometry along a path and measures bearings to landmarks on either side. How does observing a landmark from several poses change what we know about the trajectory?

![Trajectory and world-frame bearings](figures/probability.png)

**Figure 1.** Blue segments show odometry. Orange lines connect each pose to the landmarks it observes. Squares mark landmark positions. The green marker below $`p_1`$ represents the absolute pose observation $`z_1`$. Each landmark is observed from three consecutive poses.

We extend the graph in the *SLAM Handbook*, Chapter 1, Figures 1.1–1.3, using the models in Eqs. (1.2), (1.13) and (1.16). The [shared C++ model](../common/problem.hpp) supplies the geometry, readings and noise levels. We first isolate the horizontal component of $`z_1`$ to introduce Gaussian inference, then combine all the factors.

## 1.1 · Joint, marginal and conditional PDFs

We consider continuous random variables that admit a probability density function (PDF). For a variable $`x`$, its density $`p(x)`$ satisfies

```math
p(x)\geq 0,\qquad \int p(x)\,dx=1.
```

Integrals run over the full domain unless indicated otherwise. A joint PDF $`p(x,y)`$ describes two variables together. We obtain either **marginal PDF** by integrating out the other variable.

```math
p(x)=\int p(x,y)\,dy,\qquad
p(y)=\int p(x,y)\,dx.
```

To obtain the **conditional PDF** of $`x`$ at a particular $`y`$ with $`p(y)>0`$, hold $`y`$ fixed and normalize the resulting slice over $`x`$.

```math
p(x\mid y)=\frac{p(x,y)}{p(y)}.
```

Rearranging gives two factorizations of the same joint PDF.

```math
p(x,y)=p(y\mid x)p(x)=p(x\mid y)p(y).
```

For three variables the chain rule gives $`p(x,y,z)=p(z\mid x,y)p(y\mid x)p(x)`$. If $`z`$ and $`x`$ are conditionally independent given $`y`$, then $`p(z\mid x,y)=p(z\mid y)`$. In SLAM, we assume each sensor reading depends only on the variables it observes. Given the state, independent sensor errors let us multiply the individual likelihoods.

### Bayes' rule

Take $`x`$ as the unknown state and $`y`$ as an observation. Equating the two factorizations gives

```math
p(x\mid y)=\frac{p(y\mid x)p(x)}
{\int p(y\mid x')p(x')\,dx'}.
```

The **prior** $`p(x)`$ describes the state before seeing the reading. The sensor PDF $`p(y\mid x)`$ describes readings for a given state. Once we fix the reading, the same expression viewed as a function of $`x`$ is the **likelihood**. Its integral over $`x`$ need not be one. The denominator $`p(y)`$ normalizes the product to give the **posterior** $`p(x\mid y)`$.

## 1.2 · Gaussian PDFs

For a scalar $`x\sim\mathcal N(\mu,\sigma^2)`$,

```math
p(x)=\frac{1}{\sqrt{2\pi\sigma^2}}
\exp\left(-\frac{(x-\mu)^2}{2\sigma^2}\right).
```

For $`x\in\mathbb R^N`$ with $`x\sim\mathcal N(\mu,\Sigma)`$ and $`\Sigma`$ positive definite,

```math
p(x)=\frac{1}{\sqrt{(2\pi)^N\det\Sigma}}
\exp\left(-\frac12(x-\mu)^\top\Sigma^{-1}(x-\mu)\right).
```

### The first absolute measurement

Write $`s=p_{1x}`$ and $`y=z_{1x}`$. A Gaussian prior on $`s`$ and an independent additive Gaussian sensor error give

```math
p(s,y)=\mathcal N(s;\mu_s,\sigma_s^2)\,\mathcal N(y;s,\sigma_v^2).
```

![Prior, absolute measurement likelihood and posterior](figures/bayes.png)

**Figure 2.** Fix the observation and multiply the prior by the likelihood. [bayes.cpp](examples/bayes.cpp) integrates this product over $`s`$ to normalize the posterior.

## 1.3 · Joint Gaussian factorization and inference

Partition the joint Gaussian into two blocks as in Barfoot §2.2.2.

```math
\begin{bmatrix}x\\y\end{bmatrix}\sim
\mathcal N\left(
\begin{bmatrix}\mu_x\\\mu_y\end{bmatrix},
\begin{bmatrix}\Sigma_{xx}&\Sigma_{xy}\\
\Sigma_{yx}&\Sigma_{yy}\end{bmatrix}
\right),\qquad \Sigma_{yx}=\Sigma_{xy}^\top.
```

We want to separate the exponent of $`p(x,y)`$ into one term involving $`x`$ given $`y`$ and another involving only $`y`$. Define

```math
K=\Sigma_{xy}\Sigma_{yy}^{-1},\qquad
S=\Sigma_{xx}-\Sigma_{xy}\Sigma_{yy}^{-1}\Sigma_{yx}.
```

$`S`$ is the Schur complement of $`\Sigma_{yy}`$. The block factorization

```math
\Sigma=
\begin{bmatrix}I&K\\0&I\end{bmatrix}
\begin{bmatrix}S&0\\0&\Sigma_{yy}\end{bmatrix}
\begin{bmatrix}I&0\\K^\top&I\end{bmatrix}
```

gives $`\det\Sigma=\det S\det\Sigma_{yy}`$. Let $`d_x=x-\mu_x`$ and $`d_y=y-\mu_y`$. Inverting the three factors in reverse order separates the quadratic form.

```math
\begin{bmatrix}d_x\\d_y\end{bmatrix}^{\!\top}
\Sigma^{-1}
\begin{bmatrix}d_x\\d_y\end{bmatrix}
=(d_x-Kd_y)^\top S^{-1}(d_x-Kd_y)
+d_y^\top\Sigma_{yy}^{-1}d_y.
```

The determinant and exponent now split into two normalized Gaussian PDFs. Using the gain $`K`$ and Schur complement $`S`$ defined above gives

```math
\begin{aligned}
p(x,y)&=p(x\mid y)p(y),\\
p(x\mid y)&=\mathcal N\left(\mu_x+K(y-\mu_y),S\right),\\
p(y)&=\mathcal N(\mu_y,\Sigma_{yy}).
\end{aligned}
```

Integrating over $`x`$ removes the normalized conditional and leaves $`p(y)`$. Exchanging the blocks gives $`p(x)=\mathcal N(\mu_x,\Sigma_{xx})`$. If $`\Sigma_{xy}=0`$, the conditional equals the marginal and the joint Gaussian factors as $`p(x)p(y)`$.

### Condition on the absolute measurement

With $`y=s+v`$ and independent zero-mean noise $`v`$, the measurement shares the uncertainty in $`s`$. Only its own variance includes the extra sensor noise.

```math
\begin{bmatrix}s\\y\end{bmatrix}\sim
\mathcal N\left(\begin{bmatrix}\mu_s\\\mu_s\end{bmatrix},
\begin{bmatrix}\sigma_s^2&\sigma_s^2\\\sigma_s^2&\sigma_s^2+\sigma_v^2\end{bmatrix}\right).
```

![Joint density of horizontal position and its measurement](figures/gaussian.png)

**Figure 3.** Integrating over $`y`$ gives the dashed marginal on the right. Normalizing the horizontal slice at the observed $`y`$ gives the solid posterior. [gaussian.cpp](examples/gaussian.cpp) computes that conditional directly.

## 1.4 · Information form and marginal PDFs

Expand the Gaussian exponent and collect the terms independent of $`x`$ into the normalization constant.

```math
p(x)\propto\exp\left(-\tfrac12 x^\top \Lambda x+\eta^\top x\right),
\qquad \Lambda=\Sigma^{-1},\quad \eta=\Sigma^{-1}\mu.
```

$`\Lambda`$ is the information matrix and $`\eta`$ the information vector. For a joint PDF, partition them as follows.

```math
\Sigma^{-1}=
\begin{bmatrix}\Lambda_{xx}&\Lambda_{xy}\\\Lambda_{yx}&\Lambda_{yy}\end{bmatrix},
\qquad
\Sigma^{-1}\mu=\begin{bmatrix}\eta_x\\\eta_y\end{bmatrix}.
```

To obtain $`p(x)`$, collect the terms involving $`y`$ and complete the square with $`c=\Lambda_{yy}^{-1}(\eta_y-\Lambda_{yx}x)`$.

```math
-\tfrac12 y^\top \Lambda_{yy}y+y^\top(\eta_y-\Lambda_{yx}x)
=-\tfrac12(y-c)^\top \Lambda_{yy}(y-c)+\tfrac12 c^\top \Lambda_{yy}c.
```

Integrating the centered exponential over $`y`$ contributes a constant. The remaining term depends on $`x`$ through $`c`$. Expanding it yields the information parameters of the marginal.

```math
\begin{aligned}
\Sigma_{xx}^{-1}&=\Lambda_{xx}-\Lambda_{xy}\Lambda_{yy}^{-1}\Lambda_{yx},\\
\Sigma_{xx}^{-1}\mu_x&=\eta_x-\Lambda_{xy}\Lambda_{yy}^{-1}\eta_y.
\end{aligned}
```

For $`p(y)`$ exchange $`x`$ and $`y`$. Conditioning instead fixes $`y`$ directly in the exponent, giving information matrix $`\Lambda_{xx}`$ and vector $`\eta_x-\Lambda_{xy}y`$.

| Operation | Resulting covariance | Resulting information matrix |
|---|---|---|
| Marginalize $`y`$ | Keep $`\Sigma_{xx}`$ | Take the Schur complement of $`\Lambda_{yy}`$ |
| Condition on $`y`$ | Take the Schur complement of $`\Sigma_{yy}`$ | Keep $`\Lambda_{xx}`$ |

The distinction matters in SLAM. Fixing a landmark at a known position gives a conditional pose density. Integrating out an uncertain landmark gives a marginal pose density.

## 1.5 · The handbook's landmark SLAM model

The full state in Eq. (1.2) contains poses and landmarks. We stack the landmarks first, followed by poses in trajectory order.

```math
x=(\ell_1,\ldots,\ell_M,p_1,\ldots,p_T),\qquad
p_t=(p_{tx},p_{ty},\theta_t),\quad \ell_j=(\ell_{jx},\ell_{jy}).
```

We treat each pose and each landmark as one variable block. A pose contains position and heading, while a landmark contains position only. The handbook's introductory model treats poses as vectors in a local coordinate chart.

### Odometry is a measurement

With Eq. (1.16), the robot measures its change in pose. Use the same coordinate axes for both poses. The likelihood of the observed increment is

```math
o_t=p_{t+1}-p_t+\epsilon_t,\qquad
p(o_t\mid p_{t+1},p_t)=\mathcal N(o_t;p_{t+1}-p_t,\Sigma_S).
```

Once $`o_t`$ is observed, this factor couples two unknown poses. Its prediction is a coordinate difference. No commanded input or additional transition density is needed.

### World-frame bearing

For $`\Delta=\ell_j-(p_{tx},p_{ty})^\top`$, the handbook's Eq. (1.13) gives

```math
h(p_t,\ell_j)=\mathrm{atan2}(\Delta_y,\Delta_x),\qquad
p(z_k\mid p_t,\ell_j)=\mathcal N(z_k;h(p_t,\ell_j),\Sigma_R).
```

The angle is relative to the world $`x`$ axis, so heading does not appear. We use the local Gaussian angle model of Eq. (1.14) and wrap prediction errors to the nearest branch. The Gaussian approximation is local. Wrapping keeps a small error small even when the predicted and observed bearings lie on opposite sides of the angle cut. A ray specifies direction but leaves distance undetermined. Observations from different positions help determine the distance.

### Factorize the posterior

Write $`z`$ for all measurements, including odometry $`o_t`$. Let $`\mathcal B`$ contain one triple $`(k,t,j)`$ for each bearing $`z_k`$ from pose $`p_t`$ to landmark $`\ell_j`$. For $`T`$ poses and $`M`$ landmarks, independent priors and conditionally independent observation errors give

```math
\begin{aligned}
p(x\mid z)\propto{}&
p(p_1)\,p(z_1\mid p_1)
\prod_{j=1}^{M}p(\ell_j)\\
&\times\prod_{t=1}^{T-1}p(o_t\mid p_{t+1},p_t)
\prod_{(k,t,j)\in\mathcal B}p(z_k\mid p_t,\ell_j).
\end{aligned}
```

Only the first pose has an explicit pose prior. The odometry measurements constrain the later poses relative to it. The absolute observation $`z_1`$ provides a separate measurement of the first pose. The observations $`z_2,z_3,z_4`$ all depend on the same landmark $`\ell_1`$.

## 1.6 · From MAP to nonlinear least squares

The **maximum a posteriori** estimate maximizes the posterior density. With a normalized prior and positive evidence, Bayes’ rule gives the MAP formulation in the *SLAM Handbook*, §1.2, Eqs. (1.6)–(1.8).

```math
\begin{aligned}
x_{\mathrm{MAP}}
&=\arg\max_x p(x\mid z)\\
&=\arg\max_x \frac{p(z\mid x)p(x)}{p(z)}\\
&=\arg\max_x p(z\mid x)p(x).
\end{aligned}
```

The evidence $`p(z)`$ is constant with respect to $`x`$. In §1.5 the later poses have an implicit flat prior, so we use the factor product directly. The first pose prior and odometry anchor the trajectory. Write the unnormalized posterior $`\phi(x)`$ as a product of factors. Each $`x_i`$ collects just the variables used by factor $`\phi_i`$.

```math
\phi(x)=\prod_i\phi_i(x_i),\qquad
x_{\mathrm{MAP}}=\arg\max_x\prod_i\phi_i(x_i).
```

In the generic factor notation, $`z_i`$ is the observed value or prior mean, $`h_i(x_i)`$ is its prediction, and $`\Sigma_i`$ is its covariance. The factor index $`i`$ ranges over all factors. The figure labels $`z_k`$ count sensor observations only.

| Factor | Variables | Observed value or prior mean | Prediction | Covariance |
|---|---|---|---|---|
| First pose prior | $`p_1`$ | $`\mu_P`$ | $`p_1`$ | $`\Sigma_P`$ |
| Landmark prior | $`\ell_j`$ | $`\mu_{\ell_j}`$ | $`\ell_j`$ | $`\Sigma_{\ell_j}`$ |
| Absolute pose | $`p_1`$ | $`z_1`$ | $`p_1`$ | $`\Sigma_1`$ |
| Odometry | $`p_t,p_{t+1}`$ | $`o_t`$ | $`p_{t+1}-p_t`$ | $`\Sigma_S`$ |
| Bearing | $`p_t,\ell_j`$ | $`z_k`$ | $`h(p_t,\ell_j)`$ | $`\Sigma_R`$ |

For Gaussian noise with fixed covariance, Eq. (1.17) gives

```math
\phi_i(x_i)\propto
\exp\left(-\tfrac12\|z_i-h_i(x_i)\|_{\Sigma_i}^2\right),
\qquad \|e\|_{\Sigma_i}^2=e^\top\Sigma_i^{-1}e.
```

Taking the negative logarithm turns the product into a sum. The normalizing constants and the common factor $`1/2`$ do not affect the minimizer.

```math
\begin{aligned}
x_{\mathrm{MAP}}
&=\arg\min_x\sum_i -\log\phi_i(x_i)\\
&=\arg\min_x\sum_i\|z_i-h_i(x_i)\|_{\Sigma_i}^2.
\end{aligned}
```

This is the nonlinear least-squares problem in Eq. (1.18). Each row of the table contributes one term per factor. For a bearing, take the wrapped difference between the observed and predicted angles. The $`\mathrm{atan2}`$ bearing prediction makes the objective nonlinear.

## 1.7 · Which variables are coupled?

The bearing $`z_2`$ depends on $`p_1`$ and $`\ell_1`$. Its likelihood couples these two variables directly. The bearing $`z_3`$ couples $`p_2`$ to the same landmark. Information about one pose can therefore affect the other through the landmark.

The nonlinear posterior has no single exact Gaussian precision. [matrices.cpp](examples/matrices.cpp) previews the local Gaussian derived in [Chapter 2](../02_numerical_linear_algebra/). Each cell represents a whole block. A colored block contains at least one nonzero entry.

![Local covariance and information, grouped by pose and landmark](figures/matrices.png)

**Figure 4.** Compare the $`p_1,p_3`$ block across the panels. The information block is empty because no factor connects those poses directly. Their covariance block is filled because uncertainty propagates along the trajectory. In this Gaussian, a zero information block means conditional independence given the remaining variables.

## Experiments and reading

After [building](../README.md#run-the-experiments), run each program from the repository root. Start with the numerical steps in the linked source files. The plotting code lives in separate headers.

| Section | C++ example | What to check |
|---|---|---|
| 1.1–1.2 | [`./build/bayes`](examples/bayes.cpp) | Divide each joint density by the evidence to obtain the posterior. |
| 1.3–1.4 | [`./build/gaussian`](examples/gaussian.cpp) | Compare conditioning in covariance form with marginalization in information form. |
| 1.5–1.6 | [`./build/probability`](examples/probability.cpp) | Evaluate the prediction errors and the negative log posterior up to a constant. |
| 1.7 | [`./build/matrices`](examples/matrices.cpp) | Compare local information with covariance and recover the displacement variance. |

[Set up Manim](../README.md#render-the-figures) and regenerate all plots with `cmake --build build --target figures`.

- *SLAM Handbook*, Chapter 1, §§1.1–1.3, especially Eqs. (1.2), (1.5), (1.10), (1.13) and (1.16).
- Barfoot, *State Estimation for Robotics*, second edition draft, §§2.1–2.2.5. See Eqs. (2.51)–(2.52) for the conditional PDF and (2.59)–(2.62) for marginals.
- Thrun, Burgard and Fox, *Probabilistic Robotics*, §§5.4 and 6.6 for odometry and feature observations.
- Dellaert and Kaess, *Factor Graphs for Robot Perception*, §§2.1–2.2 for landmark SLAM.

[Full bibliography](../docs/references.md) · [Next chapter — numerical linear algebra](../02_numerical_linear_algebra/)
