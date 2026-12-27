# 2 · Numerical linear algebra

[Chapter 1](../01_probability_theory/) expressed MAP estimation as nonlinear least squares. We now compute a correction to the current estimate and use the resulting factorization to read conditional and marginal densities.

![Initial geometry of the trajectory and landmarks](../01_probability_theory/figures/probability.png)

## 2.1 · Linearize the nonlinear least-squares objective

Start with the MAP objective from §1.6, in the order $`x=(\ell_1,\ldots,\ell_M,p_1,\ldots,p_T)`$ with $`n=3T+2M`$ coordinates.

```math
x_{\mathrm{MAP}}=\arg\min_x\sum_i\|z_i-h_i(x_i)\|_{\Sigma_i}^2.
```

### From predictions to corrections

Choose a linearization point $`x^0`$. For factor $`i`$, let $`\delta_i=x_i-x_i^0`$ be the update to its local variables. The measurement Jacobian at the linearization point is

```math
H_i=\left.\frac{\partial h_i(x_i)}{\partial x_i}\right|_{x_i=x_i^0}.
```

The first-order approximation is

```math
h_i(x_i)=h_i(x_i^0+\delta_i)\approx h_i(x_i^0)+H_i\delta_i.
```

At the current estimate the prediction error is $`z_i-h_i(x_i^0)`$. The predicted value changes by $`H_i\delta_i`$, so we subtract that change from the prediction error.

```math
\delta^\star=\arg\min_\delta\sum_i
\|z_i-h_i(x_i^0)-H_i\delta_i\|_{\Sigma_i}^2.
```

### Whiten and assemble the system

Choose a whitening matrix $`\Sigma_i^{-1/2}`$ satisfying $`(\Sigma_i^{-1/2})^\top\Sigma_i^{-1/2}=\Sigma_i^{-1}`$. This turns a squared Mahalanobis norm into $`\|\Sigma_i^{-1/2}e\|_2^2`$. Apply it to both the Jacobian and the prediction error.

```math
A_i=\Sigma_i^{-1/2}H_i,\qquad
b_i=\Sigma_i^{-1/2}\bigl(z_i-h_i(x_i^0)\bigr).
```

For $`\Sigma_i=L_iL_i^\top`$, solve $`L_iA_i=H_i`$ and $`L_ib_i=z_i-h_i(x_i^0)`$. The example uses diagonal covariances, so [the C++ implementation](../common/problem.hpp) divides each row by its standard deviation. For bearings, wrap the angle difference before whitening.

Insert the columns of $`A_i`$ into the positions of $`x_i`$ in the full state. Denote this full block row by $`\bar A_i`$, so $`\bar A_i\delta=A_i\delta_i`$. Stack these rows to form the whitened Jacobian $`A`$. Stack the whitened prediction errors $`b_i`$ to form the right-hand side $`b`$.

```math
\begin{aligned}
\delta^\star
&=\arg\min_\delta\sum_i\|A_i\delta_i-b_i\|_2^2\\
&=\arg\min_\delta\|A\delta-b\|_2^2.
\end{aligned}
```

The correction $`\delta^\star`$ maximizes the local Gaussian density derived in §2.2. Chapters 2–4 compute this same correction at a fixed $`x^0`$. The updated state $`x^+=x^0+\delta^\star`$ is one step toward solving the nonlinear problem. Finding $`x_{\mathrm{MAP}}`$ generally requires relinearization, and the iterations may converge to a local minimum.

### Read a block row of the Jacobian

An odometry factor connects consecutive poses. Even when its prediction error is zero, it still constrains their relative corrections. A bearing connects a pose and a landmark. For $`z_2`$, let $`B_p`$ and $`B_\ell`$ denote the blocks of $`A_i`$ for $`p_1`$ and $`\ell_1`$. The assembled row is

```math
\bar A_{z_2}=\begin{bmatrix}B_\ell&0&\cdots&0&B_p&0&\cdots&0\end{bmatrix}.
```

![Whitened Jacobian and prediction errors alongside the normal equations](figures/dense.png)

**Figure 1.** The whitened Jacobian $`A`$ has one block row per factor. The information matrix $`\Lambda`$ has one block row per variable. A blue square denotes a nonzero matrix block and green marks the right-hand side. The rows labeled $`\pi_p`$ and $`\pi_{\ell_j}`$ represent priors. Follow $`z_2`$ across to $`p_1`$ and $`\ell_1`$.

## 2.2 · Form the normal equations

At the least-squares solution, the residual $`A\delta^\star-b`$ is orthogonal to every column of $`A`$. This gives the **normal equations**.

```math
A^\top(A\delta^\star-b)=0
\quad\Longleftrightarrow\quad
\underbrace{A^\top A}_{\Lambda}\delta^\star
=\underbrace{A^\top b}_{\eta}.
```

Each factor contributes to the normal equations through its block row.

```math
\Lambda=\sum_i \bar A_i^\top\bar A_i,\qquad \eta=\sum_i\bar A_i^\top b_i.
```

Trace the $`z_2`$ row in Figure 1. Its two active blocks contribute to the two diagonal blocks and the cross blocks between $`p_1`$ and $`\ell_1`$.

```math
\Delta\Lambda_{\{\ell_1,p_1\}}=
\begin{bmatrix}
B_\ell^\top B_\ell & B_\ell^\top B_p\\
B_p^\top B_\ell & B_p^\top B_p
\end{bmatrix}.
```

Why call $`\Lambda`$ the information matrix? Expand the local Gaussian density written in terms of the whitened Jacobian $`A`$ and right-hand side $`b`$.

```math
p_{\mathrm{lin}}(\delta\mid z)\propto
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

### One Cholesky step forms a Schur complement

Separate the first coordinate from the remaining variables. Write the first row of $`R`$ as $`[r\;\;w^\top]`$. Multiplying out $`R^\top R`$ gives

```math
\begin{aligned}
\Lambda
&=\begin{bmatrix}\alpha&v^\top\\v&C\end{bmatrix}\\
&=\begin{bmatrix}r&0\\w&R_2^\top\end{bmatrix}
  \begin{bmatrix}r&w^\top\\0&R_2\end{bmatrix}
=\begin{bmatrix}r^2&rw^\top\\rw&ww^\top+R_2^\top R_2\end{bmatrix}.
\end{aligned}
```

The first row fixes $`r=\sqrt{\alpha}`$ and $`w=v/r`$. Its contribution to the lower-right block is $`ww^\top`$. Subtract that contribution from $`C`$ to obtain the matrix for the next Cholesky step,

```math
\boxed{S=C-ww^\top=C-\frac{vv^\top}{\alpha}=R_2^\top R_2}.
```

This $`S`$ is the **Schur complement** of the pivot $`\alpha`$. Gaussian elimination produces the same matrix by subtracting $`v_i/\alpha`$ times the first equation from each later equation. Cholesky stores the first row of $`R`$ and repeats the factorization on $`S`$. In [elimination.cpp](examples/elimination.cpp), the inner loop performs this subtraction one entry at a time.

In LU terminology, retaining the elimination multipliers gives $`\Lambda=MU`$ with unit lower triangular $`M`$. Symmetry gives $`U=DM^\top`$ for the diagonal matrix of pivots $`D`$. Taking the square root of each positive pivot gives $`R=D^{1/2}M^\top`$, hence $`R^\top R=MDM^\top`$.

![Information matrix and triangular square root by pose and landmark](figures/elimination.png)

**Figure 2.** The symmetric information matrix on the left becomes the upper triangular factor on the right. Read the last block row of $`R\delta=y`$ first. It determines the final pose correction, which can then be substituted into earlier rows.

### Two triangular solves

Substitute $`R^\top R`$ into the normal equations and introduce $`y=R\delta^\star`$.

```math
R^\top y=A^\top b=\eta
\quad\text{(forward substitution)},\qquad
R\delta^\star=y
\quad\text{(back substitution)}.
```

Forward substitution computes $`y`$ from the first block row down. [Back substitution](examples/triangular.hpp) starts from the last pose and works upward. Each diagonal block of $`R`$ is itself upper triangular.

## 2.4 · QR factorization of the whitened Jacobian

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
\alpha=-\mathrm{copysign}(\|a\|,a_1),\qquad
v=\frac{a-\alpha e_1}{\|a-\alpha e_1\|},\qquad
H=I-2vv^\top.
```

Here $`a_1`$ is the first entry of $`a`$ and $`e_1`$ is the first coordinate vector of the active rows. The sign of $`\alpha`$ avoids cancellation when constructing $`v`$. Since $`Ha=\alpha e_1`$ and $`H^\top H=I`$, this clears the column tail while preserving the cost. In [qr.cpp](examples/qr.cpp), `householder_step` applies $`B\leftarrow B-2v(v^\top B)`$ to the active rows of the augmented matrix. No dense reflection matrix is needed.

![The augmented least-squares system before and after Householder reflections](figures/qr.png)

**Figure 3.** On the left, each block row of $`A`$ corresponds to one factor. After the reflections, the rows on the right correspond to the variables eliminated in order. The tail has no active variable blocks. Its right-hand side is the residual $`e`$.

Repeating the reflections gives $`Q^\top=H_n\cdots H_1`$ before sign adjustment. Ordinary row subtraction on the overdetermined measurement system would generally change the relative weight of its residuals. Householder reflections preserve their squared norm.

### Other ways to compute the same QR

**Modified Gram–Schmidt** constructs an orthonormal basis one column at a time. Normalize the current column, project each remaining column onto it, and subtract that projection immediately. The projection coefficients and normalization factors form $`R`$. Householder instead produces $`R`$ by reflecting the active rows.

**Givens rotations** eliminate one entry at a time. For $`r=\mathrm{hypot}(a,b)>0`$,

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

With a positive diagonal, the **square-root information matrix** $`R`$ is unique. Since $`R^\top y=R^\top d=\eta`$ and $`R`$ is invertible, the Cholesky and QR right-hand sides agree, $`y=d`$. Here “square root” means $`R^\top R=\Lambda`$. The triangular factor need not satisfy $`R^2=\Lambda`$.

The following expressions describe the same Gaussian in three forms.

```math
\begin{aligned}
p_{\mathrm{lin}}(\delta\mid z)
&\propto\exp(-\tfrac12\|A\delta-b\|^2)\\
&\propto\exp(-\tfrac12\delta^\top\Lambda\delta+\eta^\top\delta)\\
&\propto\exp(-\tfrac12\|R\delta-d\|^2).
\end{aligned}
```

### Read a conditional PDF from a block row

Partition $`R`$ in the order $`(\ell_1,\ldots,\ell_M,p_1,\ldots,p_T)`$. Here $`j`$ indexes one of the $`N=T+M`$ variable blocks. Write $`\delta^{(j)}`$ for that variable's correction. Given the later corrections, define

```math
c_j=d_j-\sum_{k>j}R_{jk}\delta^{(k)}.
```

Integrating out the earlier variables removes their normalized conditional densities. With the later corrections fixed, the conditional density for block $`j`$ follows from the quadratic $`\|R_{jj}\delta^{(j)}-c_j\|_2^2`$.

```math
p_{\mathrm{lin}}(\delta^{(j)}\mid\delta^{(j+1)},\ldots,\delta^{(N)},z)=
\mathcal N\left(R_{jj}^{-1}c_j,\ (R_{jj}^\top R_{jj})^{-1}\right).
```

The filled blocks to the right of $`R_{jj}`$ identify the variables in this conditional. Back substitution evaluates these conditional means in reverse order. Add the resulting correction to $`x^0`$ and recompute the nonlinear residuals. The linear model predicts the improvement only locally.

## 2.6 · Marginalizing the previous poses

Suppose we only need the robot's current pose $`p_T`$ and the map. We can integrate out $`p_1,\ldots,p_{T-1}`$ while keeping the information from their observations. What happens to the structure of the system?

![Joint information matrix and the marginal information matrix for the current pose and all landmarks](figures/schur.png)

**Figure 4.** On the left, orange marks the occupied blocks of $`\Lambda`$ that involve a previous pose. Imagine deleting those rows and columns. Only the blue blocks would remain. On the right, orange marks the additional blocks created by marginalization. Every landmark is now coupled to every other landmark and to the current pose.

### Where do the new blocks come from?

Follow the column for $`p_3`$ on the left. From that pose the robot observed both $`\ell_1`$ and $`\ell_2`$. No measurement involves both landmarks, so their cross block is zero. But both observations depend on the same uncertain pose. Once we integrate out that pose, the two landmark corrections become directly coupled.

Odometry links successive poses, so this effect can extend to landmarks observed at different times. In our example even $`\ell_1`$ and $`\ell_5`$ become coupled. These newly occupied positions are **fill-in**.

### The Schur complement keeps the information from past observations

At the fixed linearization point, group the corrections into the variables we retain and the pose history,

```math
r=(\delta\ell_1,\ldots,\delta\ell_M,\delta p_T),
\qquad h=(\delta p_1,\ldots,\delta p_{T-1}).
```

The subscripts below select the corresponding rows and columns of the original system. The plots keep the landmark-first order.

```math
\begin{bmatrix}
\Lambda_{rr}&\Lambda_{rh}\\
\Lambda_{hr}&\Lambda_{hh}
\end{bmatrix}
\begin{bmatrix}r\\h\end{bmatrix}
=\begin{bmatrix}\eta_r\\\eta_h\end{bmatrix}.
```

For a proposed $`r`$, the second block row gives

```math
h=a-Kr,\qquad
a=\Lambda_{hh}^{-1}\eta_h,\qquad
K=\Lambda_{hh}^{-1}\Lambda_{hr}.
```

Substitute into the first block row. The remaining system has $`2M+3`$ unknowns.

```math
Sr=g,\qquad
S=\Lambda_{rr}-\Lambda_{rh}K,\qquad
g=\eta_r-\Lambda_{rh}a.
```

The first term $`\Lambda_{rr}`$ contains the blue blocks from Figure 4(a). The second term explains how information passes through the pose history. For the first two landmarks,

```math
S_{\ell_1\ell_2}
=\underbrace{\Lambda_{\ell_1\ell_2}}_{0}
-\Lambda_{\ell_1 h}\Lambda_{hh}^{-1}\Lambda_{h\ell_2}.
```

The product is nonzero here. Simply deleting the history rows and columns would miss this contribution.

### The same operation on the Gaussian density

Completing the square in $`h`$ gives the factorization from Chapter 1. We suppress the fixed measurements in the notation.

```math
\begin{aligned}
p_{\mathrm{lin}}(r,h)&=p_{\mathrm{lin}}(h\mid r)\,p_{\mathrm{lin}}(r),\\
p_{\mathrm{lin}}(h\mid r)&=\mathcal N(a-Kr,\Lambda_{hh}^{-1}),\\
p_{\mathrm{lin}}(r)&=\mathcal N(S^{-1}g,S^{-1}).
\end{aligned}
```

Integrating over $`h`$ removes the normalized conditional. Solving $`Sr=g`$ gives the same current pose and map corrections as the full Gaussian solve. If we save the conditional, we can also recover the previous pose corrections by back substitution.

### What happens to the square root?

![Joint and marginal square root information matrices in landmark-first order](figures/reduction.png)

**Figure 5.** The left panel shows $`R^\top R=\Lambda`$. The right panel shows the triangular factor $`R_r^\top R_r=S`$. Every block on or above its diagonal is occupied. Both figures report the percentage of occupied variable blocks over the entire grid, including the lower triangle.

The previous pose columns lie between the landmarks and $`p_T`$. To compute $`R_r`$ directly from the Jacobian, [reduction.cpp](examples/reduction.cpp) applies Householder reflections to those columns first. The bottom equations then involve only $`r`$. A second QR factorization of those equations gives $`R_r`$.

The smaller matrix has fewer occupied blocks overall, but a much larger fraction of its grid is filled. As the map grows, a fully coupled map needs a block for every landmark pair. [Chapter 3](../03_sparse_linear_algebra/) asks why keeping the whole trajectory can help us avoid that cost.

## Run the computation

After [building](../README.md#run-the-experiments), follow the same correction through the five programs. With [Manim installed](../README.md#render-the-figures), use `cmake --build build --target figures` to regenerate the diagrams.

| Run | What to trace |
|---|---|
| [`./build/dense`](examples/dense.cpp) | From the candidate state through [linearization](../common/problem.hpp) to $`A,b,\Lambda,\eta`$. |
| [`./build/elimination`](examples/elimination.cpp) | From the first symmetric elimination step to $`R,y`$ and the state update. |
| [`./build/qr`](examples/qr.cpp) | From Householder reflections, Gram–Schmidt and Givens rotations to the same $`R,d`$. |
| [`./build/schur`](examples/schur.cpp) | Marginalize the previous poses and check the covariance of the current pose and map. |
| [`./build/reduction`](examples/reduction.cpp) | Compute the marginal square root by QR and verify the retained corrections. |

## Reading

- Dellaert and Kaess, *Factor Graphs for Robot Perception*, §§2.2–2.4, pp. 19–23. Equations (2.5)–(2.13) give the linearization and whitening steps. Equations (2.14)–(2.22) connect the two direct methods.
- *SLAM Handbook*, Chapter 1, §1.3, pp. 29–32. Follow the transition from the nonlinear objective to the increment system and its triangular factor.
- Trefethen and Bau, *Numerical Linear Algebra*, Part II, Lectures 6–11, and Part IV, Lectures 20–23. See especially Lecture 10 on Householder triangularization and Lecture 23 on Cholesky.
- Barfoot, *State Estimation for Robotics*, second edition draft, §2.2.5. Compare the information-form marginals with the Schur update.

[Full bibliography](../docs/references.md) · [Next chapter — sparse linear algebra](../03_sparse_linear_algebra/)
