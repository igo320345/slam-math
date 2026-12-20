# 2 · Numerical linear algebra

[Chapter 1](../01_probability_theory/) expressed MAP estimation as nonlinear least squares. We now compute a correction to the current estimate and use the resulting factorization to read conditional and marginal densities.

![Initial geometry of the trajectory and landmarks](../01_probability_theory/figures/probability.png)

## 2.1 · Linearize the nonlinear least-squares objective

Use the Chapter 1 ordering $`x=(p_1,\ldots,p_T,\ell_1,\ldots,\ell_M)`$ with $`n=3T+2M`$ coordinates.

Each pose has two position coordinates and one heading, and each landmark has two position coordinates. We follow the handbook's §1.3. Write $`h_i(x_i)`$ for the prediction on the variables involved in factor $`i`$, and $`m_i`$ for its observation or prior mean. For fixed covariances,

```math
x_{\mathrm{MAP}}=\arg\min_x\frac12\sum_i
\|m_i-h_i(x_i)\|_{\Sigma_i}^2,\qquad
\|e\|_{\Sigma_i}^2=e^\top\Sigma_i^{-1}e.
```

### From predictions to corrections

Write $`x=x^0+\delta`$. To first order,

```math
h_i(x_i^0+\delta_i)\approx h_i(x_i^0)+H_i\delta_i,
\qquad H_i=\left.\frac{\partial h_i}{\partial x_i}\right|_{x_i^0}.
```

With $`\Sigma_i=L_iL_i^\top`$, whiten by solving $`L_iA_i=H_i`$ and $`L_ib_i=m_i-h_i(x_i^0)`$. For bearings wrap the angular difference before whitening. Insert each block into the corresponding columns of $`A`$ and stack the innovations in $`b`$.

```math
\delta^\star=\arg\min_\delta\tfrac12\|A\delta-b\|^2,\qquad x^+=x^0+\delta^\star.
```

Each prior and the absolute pose sensor have an identity Jacobian on the corresponding variable. Odometry predicts $`p_{t+1}-p_t`$, so its active blocks are $`[-I_3,I_3]`$. Even when an odometry prediction matches its measurement, the factor constrains the relative corrections to the two poses.

### Differentiate the bearing model

For $`\Delta=(\ell_x-p_x,\ell_y-p_y)^\top`$ and $`\rho^2=\Delta_x^2+\Delta_y^2>0`$,

```math
h=\operatorname{atan2}(\Delta_y,\Delta_x),\qquad
g=\frac{\partial h}{\partial\Delta}
=\frac1{\rho^2}[-\Delta_y,\Delta_x].
```

The active pose block is $`[-g,0]`$ and the landmark block is $`g`$. The last pose derivative is zero because Eq. (1.13) measures the angle in the world frame. Motion along the ray has zero first-order effect since $`g\Delta=0`$.

For $`z_2`$, only $`p_1`$ and $`\ell_1`$ appear. Let $`B_p`$ and $`B_\ell`$ be their whitened derivatives. The block row is

```math
A_{z_2}=\begin{bmatrix}B_p&0&\cdots&0&B_\ell&0&\cdots&0\end{bmatrix}.
```

![Factor rows and the corresponding normal equations by variable block](figures/dense.png)

**Figure 1.** Each row on the left represents one factor. Each row on the right represents one variable. A blue square denotes a nonzero matrix block and green marks the right-hand side. The rows labeled $`\pi_p`$ and $`\pi_{\ell_j}`$ represent priors. Follow $`z_2`$ across to $`p_1`$ and $`\ell_1`$.

## 2.2 · Form the normal equations

Differentiate the linearized cost with respect to $`\delta`$.

```math
A^\top(A\delta^\star-b)=0
\quad\Longleftrightarrow\quad
\underbrace{A^\top A}_{\Lambda}\delta^\star
=\underbrace{A^\top b}_{\eta}.
```

These are the **normal equations**. The word “normal” refers to orthogonality. At the solution, the remaining error is perpendicular to every column of $`A`$.

Each factor contributes to the normal equations through its block row.

```math
\Lambda=\sum_i A_i^\top A_i,\qquad \eta=\sum_i A_i^\top b_i.
```

Trace the $`z_2`$ row in Figure 1. Its two active blocks contribute to the two diagonal blocks and the cross blocks between $`p_1`$ and $`\ell_1`$.

```math
\Delta\Lambda_{\{p_1,\ell_1\}}=
\begin{bmatrix}
B_p^\top B_p & B_p^\top B_\ell\\
B_\ell^\top B_p & B_\ell^\top B_\ell
\end{bmatrix}.
```

Why call $`\Lambda`$ the information matrix? Expand the density implied by the linearized factors.

```math
p_{\mathrm{lin}}(\delta\mid z,o)\propto
\exp\left(-\tfrac12\|A\delta-b\|^2\right)
\propto\exp\left(-\tfrac12\delta^\top\Lambda\delta+\eta^\top\delta\right).
```

This is the information form from §1.4. For full column rank, the Gaussian has mean $`\delta^\star`$ and covariance $`\Lambda^{-1}`$. In nonlinear SLAM this is a local Gaussian approximation. Unlike the Gaussian calculation using $`z_1`$ alone in §1.3, the bearing factors require a new linearization when the geometry changes.

Cholesky starts from Figure 1(b). QR works directly on Figure 1(a).

## 2.3 · Cholesky factorization of the information matrix

Because pose and landmark priors together with the odometry constrain every coordinate, $`A`$ has full column rank. For every nonzero $`v`$, $`v^\top\Lambda v=\|Av\|^2>0`$. Thus $`\Lambda`$ is symmetric positive definite and has a unique upper triangular Cholesky factor $`R`$ with positive diagonal.

```math
\boxed{\Lambda=R^\top R}.
```

### One step of symmetric Gaussian elimination

Partition the first variable from the rest. Matching blocks in $`R^\top R`$ gives

```math
\begin{bmatrix}\alpha&v^\top\\v&C\end{bmatrix}
=
\begin{bmatrix}\sqrt\alpha&0\\v/\sqrt\alpha&R_2^\top\end{bmatrix}
\begin{bmatrix}\sqrt\alpha&v^\top/\sqrt\alpha\\0&R_2\end{bmatrix},
\qquad
R_2^\top R_2=C-\frac{vv^\top}{\alpha}.
```

Ordinary Gaussian elimination subtracts $`v_i/\alpha`$ times the first equation from each later equation. It leaves exactly this same trailing matrix. Cholesky divides the pivot between two transposed factors and repeats the update on the smaller symmetric matrix. The update is the **Schur complement** of $`\alpha`$.

In LU terminology, retaining the elimination multipliers gives $`\Lambda=MU`$ with unit lower triangular $`M`$. Symmetry gives $`U=DM^\top`$ for the diagonal matrix of pivots $`D`$. Taking the square root of each positive pivot gives $`R=D^{1/2}M^\top`$, hence $`R^\top R=MDM^\top`$.

![Information matrix and triangular square root by pose and landmark](figures/elimination.png)

**Figure 2.** The symmetric information matrix on the left becomes the upper triangular factor on the right. Read the last block row of $`R\delta=d`$ first. It determines the final landmark correction, which can then be substituted into earlier rows.

### Two triangular solves

Substitute $`R^\top R`$ into the normal equations and introduce $`d=R\delta^\star`$.

```math
R^\top d=\eta
\quad\text{(forward substitution)},\qquad
R\delta^\star=d
\quad\text{(back substitution)}.
```

Forward substitution computes $`d`$ from the first block row down. [Back substitution](examples/triangular.hpp) starts from the last landmark and works upward. Each diagonal block of $`R`$ is itself upper triangular.

## 2.4 · QR factorization of the linearized measurements

Can we get the same $`R`$ without forming $`\Lambda`$? An orthogonal matrix $`Q`$ preserves Euclidean lengths. Choose it to make $`Q^\top A`$ triangular above a block of zeros. Apply the same transformation to $`b`$.

```math
Q^\top[A\mid b]=
\begin{bmatrix}R&d\\0&e\end{bmatrix},\qquad Q^\top Q=I.
```

The upper rows match the variable blocks. The remaining rows contain the part of the measurement error that no correction can remove.

```math
\|A\delta-b\|^2
=\|Q^\top(A\delta-b)\|^2
=\|R\delta-d\|^2+\|e\|^2.
```

No correction changes $`e`$. The first term vanishes when $`R\delta^\star=d`$. Thus QR needs only the back substitution.

### How Householder reflections construct QR

At column $`k`$, take the part $`a`$ from the diagonal down. We want an orthogonal transformation that maps $`a`$ to a vector with only its first component nonzero. Reflect across a hyperplane perpendicular to $`v`$.

```math
\alpha=-\operatorname{copysign}(\|a\|,a_0),\qquad
v=\frac{a-\alpha e_1}{\|a-\alpha e_1\|},\qquad
H=I-2vv^\top.
```

Here $`e_1`$ is the first coordinate vector of the active rows. The sign of $`\alpha`$ avoids cancellation when constructing $`v`$. Since $`Ha=\alpha e_1`$ and $`H^\top H=I`$, this clears the column tail while preserving the cost. In [qr.cpp](examples/qr.cpp), `householder_step` applies $`B\leftarrow B-2v(v^\top B)`$ to the active rows of the augmented matrix. No dense reflection matrix is needed.

![The augmented least-squares system before and after Householder reflections](figures/qr.png)

**Figure 3.** On the left, rows correspond to factors. After the reflections, the rows on the right correspond to the variables eliminated in order. The tail has no active variable blocks. Its right-hand side is the residual $`e`$.

Repeating the reflections gives $`Q^\top=H_n\cdots H_1`$ before sign adjustment. Ordinary row subtraction on the overdetermined measurement system would generally change the relative weight of its residuals. Householder reflections preserve their squared norm.

### Other ways to compute the same QR

**Modified Gram–Schmidt** constructs an orthonormal basis one column at a time. Normalize the current column, project each remaining column onto it, and subtract that projection immediately. The projection coefficients and normalization factors form $`R`$. Householder instead produces $`R`$ by reflecting the active rows.

**Givens rotations** eliminate one entry at a time. For $`r=\operatorname{hypot}(a,b)>0`$,

```math
\begin{bmatrix}a/r&b/r\\-b/r&a/r\end{bmatrix}
\begin{bmatrix}a\\b\end{bmatrix}
=\begin{bmatrix}r\\0\end{bmatrix}.
```

A rotation touches only two rows. [Chapter 6](../06_nonlinear_and_incremental_optimization/) uses this locality to append a measurement to an existing factorization.

## 2.5 · The square-root information matrix

The agreement between Figures 2 and 3 holds for every full-column-rank linearized system with the same column order. Multiply the transformed matrices back together.

```math
\begin{aligned}
\Lambda=A^\top A
&=(Q^\top A)^\top(Q^\top A)=R^\top R,\\
\eta=A^\top b
&=(Q^\top A)^\top(Q^\top b)=R^\top d.
\end{aligned}
```

With positive diagonal the triangular factor is unique. QR and Cholesky have produced the same **square-root information matrix** $`R`$ and the same right-hand side $`d`$. Here “square root” means $`R^\top R=\Lambda`$. The triangular factor need not satisfy $`R^2=\Lambda`$.

The following expressions describe the same Gaussian in three forms.

```math
\begin{aligned}
p_{\mathrm{lin}}(\delta\mid z,o)
&\propto\exp(-\tfrac12\|A\delta-b\|^2)\\
&\propto\exp(-\tfrac12\delta^\top\Lambda\delta+\eta^\top\delta)\\
&\propto\exp(-\tfrac12\|R\delta-d\|^2).
\end{aligned}
```

### Read a conditional PDF from a block row

Partition $`R`$ in the order $`(p_1,\ldots,p_T,\ell_1,\ldots,\ell_M)`$. In block row $`i`$, hold the later corrections fixed. Define $`c_i=d_i-\sum_{j>i}R_{ij}\delta_j`$. The part involving $`\delta_i`$ is proportional to $`\exp(-\|R_{ii}\delta_i-c_i\|^2/2)`$. Thus

```math
p_{\mathrm{lin}}(\delta_i\mid\delta_{i+1:n},z,o)=
\mathcal N\left(R_{ii}^{-1}c_i,\ (R_{ii}^\top R_{ii})^{-1}\right).
```

The filled blocks to the right of $`R_{ii}`$ identify the variables in this conditional. Back substitution evaluates these conditional means in reverse order. Add the resulting correction to $`x^0`$ and recompute the nonlinear residuals. The linear model predicts the improvement only locally.

## 2.6 · Schur complement, factorization and marginalization

What if the quantity of interest is the trajectory alone? We must account for the uncertainty of all landmarks. Partition the correction as $`\delta=(\delta p,\delta\ell)`$, with $`3T`$ pose and $`2M`$ landmark coordinates.

```math
\begin{bmatrix}\Lambda_{pp}&\Lambda_{p\ell}\\\Lambda_{\ell p}&\Lambda_{\ell\ell}\end{bmatrix}
\begin{bmatrix}\delta p\\\delta\ell\end{bmatrix}
=\begin{bmatrix}\eta_p\\\eta_\ell\end{bmatrix}.
```

### Eliminate the landmark block

The second equation gives $`\delta\ell=h-K\delta p`$, with $`h=\Lambda_{\ell\ell}^{-1}\eta_\ell`$ and $`K=\Lambda_{\ell\ell}^{-1}\Lambda_{\ell p}`$. Substituting into the first gives the reduced system

```math
S\delta p=g,\qquad
S=\Lambda_{pp}-\Lambda_{p\ell}K,\qquad
g=\eta_p-\Lambda_{p\ell}h.
```

$`S`$ is the Schur complement of $`\Lambda_{\ell\ell}`$. This is the block version of the scalar update in §2.3. The matrix factorization behind the substitution is

```math
\Lambda=
\begin{bmatrix}I&K^\top\\0&I\end{bmatrix}
\begin{bmatrix}S&0\\0&\Lambda_{\ell\ell}\end{bmatrix}
\begin{bmatrix}I&0\\K&I\end{bmatrix}.
```

### Factor the joint PDF

Use this factorization in the exponent and complete the square in $`\delta\ell`$. Suppressing the fixed measurements,

```math
\begin{aligned}
-\log p_{\mathrm{lin}}(\delta p,\delta\ell)
={}&\tfrac12\|\delta\ell-(h-K\delta p)\|_{\Lambda_{\ell\ell}^{-1}}^2\\
&+\tfrac12\delta p^\top S\delta p-g^\top\delta p+\mathrm{const}.
\end{aligned}
```

The two terms identify the factors in the chain rule from §1.1.

```math
\begin{aligned}
p_{\mathrm{lin}}(\delta p,\delta\ell)
&=p_{\mathrm{lin}}(\delta\ell\mid\delta p)\,p_{\mathrm{lin}}(\delta p),\\
p_{\mathrm{lin}}(\delta\ell\mid\delta p)
&=\mathcal N(h-K\delta p,\Lambda_{\ell\ell}^{-1}),\\
p_{\mathrm{lin}}(\delta p)
&=\mathcal N(S^{-1}g,S^{-1}).
\end{aligned}
```

Integrating the conditional over $`\delta\ell`$ gives one. Minimizing the quadratic over $`\delta\ell`$ sets the first term to zero. Both operations leave the same pose objective up to a constant because $`\Lambda_{\ell\ell}`$ is fixed. For a general nonlinear posterior, eliminating a block from one linearization yields a marginal of that local Gaussian only.

![Pose block compared with the marginal pose information matrix and vector](figures/schur.png)

**Figure 4.** Cutting out the pose block gives the conditional precision $`\Lambda_{pp}`$. The vector in panel (a) corresponds to fixing $`\delta\ell=0`$. The right panel integrates over all landmark corrections. Notice that both the matrix and the vector change.

Orange marks the blocks changed by marginalization. For instance, integrating out $`\ell_1`$ turns its three bearing observations and prior into a joint constraint on $`p_1,p_2,p_3`$.

### The same elimination in square-root form

Reorder the columns so the landmark blocks come first. QR produces

```math
Q^\top[A_\ell\ A_p\mid b]=
\begin{bmatrix}
R_{\ell\ell}&R_{\ell p}&d_\ell\\
0&R_p&d_p\\
0&0&e
\end{bmatrix}.
```

Only the leading landmark block rows contain landmark coordinates. They encode the conditional PDF. The remaining triangular block encodes the pose marginal. [schur.cpp](examples/schur.cpp) checks $`R_p^\top R_p=S`$ and $`R_p^\top d_p=g`$, then verifies that $`S^{-1}`$ equals the pose block of the full covariance. The saved conditional gives the landmark corrections after the pose solve.

## Run the computation

After [building](../README.md#run-the-experiments), follow the same correction through the four programs. With [Manim installed](../README.md#render-the-figures), use `cmake --build build --target figures` to regenerate the diagrams.

| Run | What to trace |
|---|---|
| [`./build/dense`](examples/dense.cpp) | From the candidate state through [linearization](../common/problem.hpp) to $`A,b,\Lambda,\eta`$. |
| [`./build/elimination`](examples/elimination.cpp) | From the first symmetric elimination step to $`R,d`$ and the state update. |
| [`./build/qr`](examples/qr.cpp) | From Householder reflections, Gram–Schmidt and Givens rotations to the same $`R,d`$. |
| [`./build/schur`](examples/schur.cpp) | From the joint Gaussian to a conditional landmark PDF and a marginal pose PDF. |

## Reading

- Dellaert and Kaess, *Factor Graphs for Robot Perception*, §§2.2–2.4, pp. 19–23. Equations (2.5)–(2.13) give the linearization and whitening steps. Equations (2.14)–(2.22) connect the two direct methods.
- *SLAM Handbook*, Chapter 1, §1.3, pp. 29–32. Follow the transition from the nonlinear objective to the increment system and its triangular factor.
- Trefethen and Bau, *Numerical Linear Algebra*, Part II, Lectures 6–11, and Part IV, Lectures 20–23. See especially Lecture 10 on Householder triangularization and Lecture 23 on Cholesky.
- Barfoot, *State Estimation for Robotics*, second edition draft, §2.2.5. Compare the information-form marginals with the Schur update in §2.6.

[Full bibliography](../docs/references.md) · [Next chapter — sparse linear algebra](../03_sparse_linear_algebra/)
