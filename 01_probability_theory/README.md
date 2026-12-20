# 1 · Probability theory

A robot moves along a line through five poses and observes two stationary landmarks. Its first odometry measurement says it moved **1 m**. The first landmark was **2 m** ahead and is now **0.8 m** ahead. How far did the robot move, and how uncertain is that displacement?

![Five poses, four odometry measurements and four observations of two landmarks](figures/probability.svg)

**Figure 1.** Blue edges show odometry and dashed orange edges show landmark observations. Labels give signed displacements in metres. We start with the left triangle and return to the whole trajectory in §1.7.

The notation follows Barfoot, *State Estimation for Robotics*, second edition, §§2.1–2.2.5. We use $x,y$ for the two blocks of a joint PDF. In the SLAM model, $x$ is the trajectory, $l$ the landmarks, $z$ the observations and $u$ the controls.

## 1.1 · Joint, marginal and conditional PDFs

A continuous random variable $x$ has a probability density function (PDF) $p(x)$ satisfying

$$
p(x)\geq 0,\qquad \int p(x)\,dx=1.
$$

Integrals run over the full domain unless indicated otherwise. A joint PDF $p(x,y)$ describes two variables together. We obtain either **marginal PDF** by integrating out the other variable.

$$
p(x)=\int p(x,y)\,dy,\qquad
p(y)=\int p(x,y)\,dx.
$$

To obtain the **conditional PDF** of $x$ at a particular $y$ with $p(y)>0$, hold $y$ fixed and normalize the resulting slice over $x$.

$$
p(x\mid y)=\frac{p(x,y)}{p(y)}.
$$

Rearranging gives two factorizations of the same joint PDF.

$$
p(x,y)=p(y\mid x)p(x)=p(x\mid y)p(y).
$$

For three variables the chain rule gives $p(x,y,z)=p(z\mid x,y)p(y\mid x)p(x)$. If $z$ and $x$ are conditionally independent given $y$, then $p(z\mid x,y)=p(z\mid y)$. This simplification will let us write a motion density that depends on only the preceding pose and the current control.

### Bayes' rule

Take $x$ as the unknown state and $y$ as an observation. Equating the two factorizations gives

$$
p(x\mid y)=\frac{p(y\mid x)p(x)}
{\int p(y\mid x')p(x')\,dx'}.
$$

The **prior** $p(x)$ describes the state before seeing the reading. The sensor PDF $p(y\mid x)$ describes readings for a given state. Once we fix the reading, the same expression viewed as a function of $x$ is the **likelihood**. Its integral over $x$ need not be one. The denominator $p(y)$ normalizes the product to give the **posterior** $p(x\mid y)$.

## 1.2 · Gaussian PDFs

For a scalar $x\sim\mathcal N(\mu,\sigma^2)$,

$$
p(x)=\frac{1}{\sqrt{2\pi\sigma^2}}
\exp\left(-\frac{(x-\mu)^2}{2\sigma^2}\right).
$$

For $x\in\mathbb R^N$ with $x\sim\mathcal N(\mu,\Sigma)$ and $\Sigma$ positive definite,

$$
p(x)=\frac{1}{\sqrt{(2\pi)^N\det\Sigma}}
\exp\left(-\frac12(x-\mu)^\top\Sigma^{-1}(x-\mu)\right).
$$

### The first displacement

Let $d=x_1-x_0$. Odometry gives the prior $p(d\mid u_1)=\mathcal N(1,1)$. The two observations of $l_1$ are

$$
z_{01}=l_1-x_0+v_{01}=2,\qquad
z_{11}=l_1-x_1+v_{11}=0.8.
$$

Subtracting them cancels the unknown landmark position. Because the observation errors are independent and each has variance 1, their difference has variance 2.

$$
\Delta z=z_{01}-z_{11}=d+v_{01}-v_{11}=1.2,\qquad
p(\Delta z\mid d)=\mathcal N(d,2).
$$

The observation difference plays the role of $y$ in Bayes' rule, and $d$ plays the role of the unknown state. With $u_1$ given, the joint density at the observed difference is

$$
p(d,\Delta z=1.2\mid u_1)=
\frac{1}{\sqrt{2\pi}}\exp\left(-\frac{(d-1)^2}{2}\right)
\frac{1}{\sqrt{4\pi}}\exp\left(-\frac{(1.2-d)^2}{4}\right).
$$

![Prior from odometry, likelihood of the observation difference and posterior displacement density](figures/bayes.svg)

**Figure 2.** The posterior peaks between 1 and 1.2 m. Odometry has half the variance of the observation difference, so its estimate receives twice the weight.

[bayes.cpp](examples/bayes.cpp) integrates this product over $d$ by midpoint quadrature. Dividing by the resulting evidence $p(\Delta z=1.2\mid u_1)\approx0.228799\,\mathrm{m}^{-1}$ gives the solid curve.

## 1.3 · Joint Gaussian factorization and inference

Partition the joint Gaussian into two blocks as in Barfoot §2.2.2.

$$
\begin{bmatrix}x\\y\end{bmatrix}\sim
\mathcal N\left(
\begin{bmatrix}\mu_x\\\mu_y\end{bmatrix},
\begin{bmatrix}\Sigma_{xx}&\Sigma_{xy}\\
\Sigma_{yx}&\Sigma_{yy}\end{bmatrix}
\right),\qquad \Sigma_{yx}=\Sigma_{xy}^\top.
$$

We want to separate the exponent of $p(x,y)$ into one term involving $x$ given $y$ and another involving only $y$. Define

$$
K=\Sigma_{xy}\Sigma_{yy}^{-1},\qquad
S=\Sigma_{xx}-\Sigma_{xy}\Sigma_{yy}^{-1}\Sigma_{yx}.
$$

$S$ is the Schur complement of $\Sigma_{yy}$. The block factorization

$$
\Sigma=
\begin{bmatrix}I&K\\0&I\end{bmatrix}
\begin{bmatrix}S&0\\0&\Sigma_{yy}\end{bmatrix}
\begin{bmatrix}I&0\\K^\top&I\end{bmatrix}
$$

gives $\det\Sigma=\det S\det\Sigma_{yy}$. Let $d_x=x-\mu_x$ and $d_y=y-\mu_y$. Inverting the three factors in reverse order separates the quadratic form.

$$
\begin{bmatrix}d_x\\d_y\end{bmatrix}^{\!\top}
\Sigma^{-1}
\begin{bmatrix}d_x\\d_y\end{bmatrix}
=(d_x-Kd_y)^\top S^{-1}(d_x-Kd_y)
+d_y^\top\Sigma_{yy}^{-1}d_y.
$$

The determinant and exponent now split into two normalized Gaussian PDFs. Following Barfoot's notation, the argument on the left identifies the variable of each Gaussian.

$$
\begin{aligned}
p(x,y)&=p(x\mid y)p(y),\\
p(x\mid y)&=\mathcal N\left(\mu_x+\Sigma_{xy}\Sigma_{yy}^{-1}(y-\mu_y),
\ \Sigma_{xx}-\Sigma_{xy}\Sigma_{yy}^{-1}\Sigma_{yx}\right),\\
p(y)&=\mathcal N(\mu_y,\Sigma_{yy}).
\end{aligned}
$$

Integrating over $x$ removes the normalized conditional and leaves $p(y)$. Exchanging the blocks gives $p(x)=\mathcal N(\mu_x,\Sigma_{xx})$. If $\Sigma_{xy}=0$, the conditional equals the marginal and the joint Gaussian factors as $p(x)p(y)$.

### Condition on the first observation difference

For the joint vector $(d,\Delta z)$ the prior variance of $d$ contributes 1 to both diagonal entries and the cross term. The observation errors add 2 to the second diagonal entry. With $u_1=1$ given,

$$
\begin{bmatrix}d\\\Delta z\end{bmatrix}\sim
\mathcal N\left(
\begin{bmatrix}1\\1\end{bmatrix},
\begin{bmatrix}1&1\\1&3\end{bmatrix}
\right).
$$

![Joint density of displacement and observation difference with marginal and conditional PDFs](figures/gaussian.svg)

**Figure 3.** In (a), the dashed line fixes $\Delta z=1.2$. In (b), integrating over all observation differences gives the dashed prior. Normalizing the horizontal slice gives the solid posterior from Figure 2.

[gaussian.cpp](examples/gaussian.cpp) evaluates $K=1/3$ and $S=1-1/3$. The reading exceeds the odometry prediction by 0.2 m, so the posterior shifts by one third of that discrepancy.

$$
p(d\mid u_1,\Delta z=1.2)=
\mathcal N\left(1+\frac13(1.2-1),\ 1-\frac13\right)
=\mathcal N\left(\frac{16}{15},\frac23\right).
$$

## 1.4 · Information form and marginal PDFs

Expand the Gaussian exponent and collect the terms independent of $x$ into the normalization constant.

$$
p(x)\propto\exp\left(-\tfrac12 x^\top A x+b^\top x\right),
\qquad A=\Sigma^{-1},\quad b=\Sigma^{-1}\mu.
$$

$A$ is the information matrix and $b$ the information vector. For a joint PDF, use the blocks from Barfoot §2.2.5, Eq. (2.60).

$$
\Sigma^{-1}=
\begin{bmatrix}A_{xx}&A_{xy}\\A_{yx}&A_{yy}\end{bmatrix},
\qquad
\Sigma^{-1}\mu=\begin{bmatrix}b_x\\b_y\end{bmatrix}.
$$

To obtain $p(x)$, collect the terms involving $y$ and complete the square with $c=A_{yy}^{-1}(b_y-A_{yx}x)$.

$$
-\tfrac12 y^\top A_{yy}y+y^\top(b_y-A_{yx}x)
=-\tfrac12(y-c)^\top A_{yy}(y-c)+\tfrac12 c^\top A_{yy}c.
$$

Integrating the centered exponential over $y$ contributes a constant. The remaining term depends on $x$ through $c$. Expanding it yields the information parameters of the marginal.

$$
\begin{aligned}
\Sigma_{xx}^{-1}&=A_{xx}-A_{xy}A_{yy}^{-1}A_{yx},\\
\Sigma_{xx}^{-1}\mu_x&=b_x-A_{xy}A_{yy}^{-1}b_y.
\end{aligned}
$$

For $p(y)$ exchange $x$ and $y$. Conditioning instead fixes $y$ directly in the exponent, giving information matrix $A_{xx}$ and vector $b_x-A_{xy}y$.

| Operation | Covariance form | Information form |
|---|---|---|
| Marginalize $y$ | Keep $\Sigma_{xx}$ | Take the Schur complement of $A_{yy}$ |
| Condition on $y$ | Take the Schur complement of $\Sigma_{yy}$ | Keep $A_{xx}$ |

For the same pair $(d,\Delta z)$,

$$
A=\begin{bmatrix}1.5&-0.5\\-0.5&0.5\end{bmatrix},
\qquad b=A\begin{bmatrix}1\\1\end{bmatrix}=\begin{bmatrix}1\\0\end{bmatrix}.
$$

Conditioning on $\Delta z=1.2$ gives precision $1.5$ and information $1-(-0.5)(1.2)=1.6$. Their ratio gives $1.6/1.5=1.067$ m to three decimals, the same result as §1.3.

Eliminating $d$ instead gives marginal precision $0.5-0.5^2/1.5=1/3$ and information $0-(-0.5)/1.5=1/3$. Thus $p(\Delta z\mid u_1)=\mathcal N(1,3)$. Evaluating this PDF at 1.2 recovers the evidence from §1.2.

## 1.5 · Landmark SLAM as probabilistic inference

We now estimate a complete path and a static map together. Each observation has a known landmark identity. Use the following notation throughout the model.

| Symbol | Meaning |
|---|---|
| $x=(x_0,\ldots,x_T)$ | Trajectory, with pose $x_t$ at time $t$ |
| $l=(l_1,\ldots,l_M)$ | Landmark positions in the world frame |
| $u=(u_1,\ldots,u_T)$ | Known controls or odometry increments |
| $z=\{z_{tj}:(t,j)\in\mathcal O\}$ | Observations, where $\mathcal O$ lists observed time and landmark pairs |

The target is the **full SLAM posterior** $p(x,l\mid z,u)$. The pose at time zero has prior $p(x_0)$. Allow an independent map prior $p(l)$. Controls are treated as given.

### Motion model

For Euclidean coordinates, predict the next pose with $f$ and model the discrepancy as independent Gaussian process noise.

$$
x_t=f(x_{t-1},u_t)+w_t,\qquad w_t\sim\mathcal N(0,Q_t),
$$

$$
p(x_t\mid x_{t-1},u_t)=\mathcal N(x_t;f(x_{t-1},u_t),Q_t).
$$

The Markov assumption means that once the previous pose and current control are known, earlier poses do not enter this transition. On a line, $f(x_{t-1},u_t)=x_{t-1}+u_t$.

### Sensor model

Predict the reading with $h$ and add independent observation noise.

$$
z_{tj}=h(x_t,l_j)+v_{tj},\qquad v_{tj}\sim\mathcal N(0,R_{tj}),
$$

$$
p(z_{tj}\mid x_t,l_j)=\mathcal N(z_{tj};h(x_t,l_j),R_{tj}).
$$

A signed displacement sensor on a line uses $h(x_t,l_j)=l_j-x_t$. A planar range sensor uses $h(x_t,l_j)=\|l_j-\operatorname{position}(x_t)\|_2$. The latter is nonlinear.

### Factorize the posterior

The chain rule and motion model give a trajectory prior conditioned on controls. Observations are conditionally independent given the trajectory and map. Applying Bayes' rule gives

$$
\begin{aligned}
p(x,l\mid z,u)
&=\frac{p(z\mid x,l,u)\,p(x,l\mid u)}{p(z\mid u)}\\
&\propto p(x_0)p(l)
\prod_{t=1}^T p(x_t\mid x_{t-1},u_t)
\prod_{(t,j)\in\mathcal O} p(z_{tj}\mid x_t,l_j).
\end{aligned}
$$

Two observations of the same landmark share the unknown $l_j$. Once we integrate it out, the two poses become coupled. This is how seeing a landmark again can correct the trajectory.

## 1.6 · From MAP to nonlinear least squares

The maximum a posteriori estimate maximizes the posterior density. The logarithm is increasing, and negating it turns maximization into minimization.

$$
(\hat x,\hat l)=\arg\max_{x,l}p(x,l\mid z,u)
=\arg\min_{x,l}[-\log p(x,l\mid z,u)].
$$

For a Gaussian residual $r$ of dimension $d$ and fixed covariance $C$,

$$
-\log\mathcal N(r;0,C)=
\tfrac12 r^\top C^{-1}r+\tfrac12\log\det C+\tfrac d2\log(2\pi).
$$

The last two terms are constant in the state for fixed $C$. If the covariance depends on the state, the log determinant generally remains in the objective.

Assume $x_0\sim\mathcal N(\mu_0,\Sigma_0)$ and a flat map prior. Write $\|r\|_W^2=r^\top Wr$. The product becomes a sum of three kinds of costs.

$$
\begin{aligned}
J(x,l)={}&\tfrac12\|x_0-\mu_0\|_{\Sigma_0^{-1}}^2\\
&+\tfrac12\sum_{t=1}^T\|x_t-f(x_{t-1},u_t)\|_{Q_t^{-1}}^2\\
&+\tfrac12\sum_{(t,j)\in\mathcal O}\|h(x_t,l_j)-z_{tj}\|_{R_{tj}^{-1}}^2.
\end{aligned}
$$

A Gaussian map prior would add another quadratic. A flat prior on unbounded coordinates is improper, so the remaining factors must constrain the unknowns sufficiently for a proper posterior.

The MAP problem is therefore $(\hat x,\hat l)=\arg\min_{x,l}J(x,l)$. If $f$ or $h$ is nonlinear in the unknowns, this is generally a nonlinear least-squares problem.

## 1.7 · From the first displacement to the full trajectory

### Marginalize the first landmark

In §1.2 we eliminated $l_1$ by subtracting two observations. How does that shortcut relate to the full posterior in §1.5?

With a flat landmark prior we can also integrate out the unknown offset $r=l_1-x_0$. The predicted readings are $r$ and $r-d$. Using $\mathcal N(a;m,s^2)$ for the Gaussian PDF evaluated at $a$,

$$
\int \mathcal N(2;r,1)\,\mathcal N(0.8;r-d,1)\,dr
=\mathcal N(1.2;d,2).
$$

This is the dotted likelihood in Figure 2. [probability.cpp](examples/probability.cpp) checks the identity by numerical integration at five displacements. In this example, subtracting the readings and marginalizing the landmark give the same information about motion.

### Extend the model to five poses and two landmarks

The [running example](../common/problem.hpp) repeats this pattern at the other end of the trajectory. The initial prior anchors the trajectory, four motion PDFs connect consecutive poses, and four sensor PDFs connect the poses to landmarks.

| Data | PDF | Values in metres |
|---|---|---|
| Initial pose | $p(x_0)=\mathcal N(0,1)$ | Anchor at 0 |
| Odometry | $p(x_t\mid x_{t-1},u_t)=\mathcal N(x_{t-1}+u_t,1)$ | $u=(1,1,1,1)$ |
| First landmark | $p(z_{t1}\mid x_t,l_1)=\mathcal N(l_1-x_t,1)$ | $z_{01}=2,\ z_{11}=0.8$ |
| Second landmark | $p(z_{t2}\mid x_t,l_2)=\mathcal N(l_2-x_t,1)$ | $z_{32}=2,\ z_{42}=1.3$ |

The second pair suggests $x_4-x_3=2-1.3=0.7$ m. This time the observations pull the displacement **below** the odometry reading. Applying the same formula gives a posterior centered at $(1+0.7/2)/(1+1/2)=0.9$ m.

### What do the two matrices tell us?

Take the joint posterior over $(x_0,x_1,x_2,x_3,x_4,l_1,l_2)$ given all controls and observations. Each Gaussian factor adds to its information matrix $A$. Consider just the first observation. Its contribution to the negative log density, up to a constant, is

$$
\frac{(l_1-x_0-z_{01})^2}{2R}
=\frac{x_0^2-2x_0l_1+l_1^2}{2R}
+\frac{z_{01}(x_0-l_1)}{R}+\mathrm{const}.
$$

The quadratic terms add the following block to the rows and columns for $x_0$ and $l_1$.

$$
\Delta A=\frac1R\begin{bmatrix}1&-1\\-1&1\end{bmatrix}.
$$

This explains the four updates in [add_relative_factor](examples/matrices.cpp). The reading $z_{01}$ enters the linear term, so changing the reading changes $b$. With this linear sensor and fixed noise variance, the contribution to $A$ stays the same.

![Joint covariance and information matrices for the five poses and two landmarks](figures/matrices.svg)

**Figure 4.** Both panels use the same variable order. The lines separate poses from landmarks. Blue indicates positive entries, orange negative entries and white zeros. Shading scales independently in each panel. Values are rounded for display.

1. **Read the first row of $A$.** The prior, the first motion and the first landmark observation each contribute 1 at $(x_0,x_0)$. That gives 3 on the diagonal. The two entries of $-1$ identify the variables directly coupled to $x_0$.
2. **Compare the entry for $x_0$ and $x_2$.** No factor involves both poses, so $A_{x_0x_2}=0$. In this joint Gaussian they are independent conditional on the remaining variables. Yet $\Sigma_{x_0x_2}=1$ because uncertainty in the starting position also affects later poses.
3. **Recover the first displacement variance.** In the covariance panel, read the first two diagonal entries and their cross term. Using the unrounded values gives

$$
\operatorname{Var}(x_1-x_0\mid z,u)
=\Sigma_{x_1x_1}+\Sigma_{x_0x_0}-2\Sigma_{x_0x_1}
=\frac53+1-2(1)=\frac23\ \mathrm{m}^2.
$$

This is the variance of the solid curve in Figure 3(b). Shared uncertainty in the starting position cancels when taking the difference.

### Check the negative log density

The function `check_negative_log` in [matrices.cpp](examples/matrices.cpp) checks §1.6 at a fixed candidate $x=(0,1,2,3,4)$ and $l=(2,5)$. Only the second observation of each landmark disagrees with that candidate. The predicted readings are 1 m in both cases, so the residuals are $1-0.8=0.2$ and $1-1.3=-0.3$. Taking the negative log of the nine factors and dropping constants gives $\tfrac12(0.2^2+0.3^2)=0.065$.

## Experiments and reading

After [building](../README.md#run-the-experiments), run each program from the repository root. Start with the numerical steps in the linked source files. The plotting code lives in separate headers.

| Section | C++ example | What to check |
|---|---|---|
| 1.1–1.2 | [`./build/bayes`](examples/bayes.cpp) | Divide each joint density by the evidence to obtain the posterior. |
| 1.3–1.4 | [`./build/gaussian`](examples/gaussian.cpp) | Compare conditioning in covariance form with marginalization in information form. |
| 1.7 | [`./build/probability`](examples/probability.cpp) | Compare integrating out the landmark with subtracting the observations. |
| 1.7 | [`./build/matrices`](examples/matrices.cpp) | Trace one observation into four matrix entries and recover the displacement variance. |

Regenerate all plots with `cmake --build build --target figures`.

- Barfoot, *State Estimation for Robotics*, second edition draft, §§2.1–2.2.5. See Eqs. (2.51)–(2.52) for the conditional PDF and (2.59)–(2.62) for marginals.
- Thrun, Burgard and Fox, *Probabilistic Robotics*, Chapters 5–6 for motion and sensor models.
- Dellaert and Kaess, *Factor Graphs for Robot Perception*, Chapter 2 for landmark SLAM.

[Full bibliography](../docs/references.md) · [Next chapter — numerical linear algebra](../02_numerical_linear_algebra/)
