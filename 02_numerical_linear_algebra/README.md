# 2 · Numerical linear algebra

[Source](examples/dense.cpp) · Run `./build/dense`

## One pivot, two factorizations

Differentiating $\|Aq-b\|^2/2$ gives $Hq=\eta$. Split off a scalar pivot $h$.

$$
\begin{bmatrix}h&v^\top\\v&C\end{bmatrix}
\begin{bmatrix}q_0\\y\end{bmatrix}
=\begin{bmatrix}g\\d\end{bmatrix}.
$$

Substitute $q_0=(g-v^\top y)/h$. The remaining system is

$$
(C-vv^\top/h)y=d-vg/h.
$$

The matrix on the left is the Schur complement. Gaussian elimination performs this substitution row by row. The same update subtracts the outer product of the first Cholesky column $(\sqrt h,v/\sqrt h)$ from the trailing block using its trailing entries. Here $h=3$, $g=-3$ and $v$ has two entries equal to $-1$. The diagonal at $x_1$ falls from $3$ to $8/3$.

The loop stores both the triangular elimination result $U$ and the Cholesky factor $L$. Back substitution computes $q_i=(g_i-\sum_{j>i}U_{ij}q_j)/U_{ii}$ in reverse order using the transformed right-hand side. Positive pivots follow from full column rank. General Gaussian elimination may require row pivoting.

![Jacobian and two triangular factors](figures/dense.svg)

## Orthogonal transformations

Apply each transformation to the full augmented matrix $[A\ b]$. Orthogonality preserves the residual norm. A Householder reflector clears a column tail $x$ in one step. Normalize $v=x+\operatorname{copysign}(\|x\|,x_0)e_1$ and apply $I-2vv^\top$. The sign avoids cancellation.

A Givens rotation clears one entry at a time. For $r=\operatorname{hypot}(a,b)>0$,

$$
\frac1r\begin{bmatrix}a&b\\-b&a\end{bmatrix}
\begin{bmatrix}a\\b\end{bmatrix}=\begin{bmatrix}r\\0\end{bmatrix}.
$$

Both paths yield $Q^\top[A\ b]=[R\ d; 0\ e]$ in block notation. Solve $Rq=d$. The two remaining right-hand-side entries contribute $\|e\|^2$ to the minimum squared residual. Row signs can differ. The executable verifies $R^\top R=LL^\top=H$ and compares estimates against Eigen QR.

Forming $H$ squares the spectral condition number. With singular values $1$ and $10^{-8}$, its condition number reaches $10^{16}$. QR avoids forming that product.

**Reading.** Trefethen and Bau, *Numerical Linear Algebra*. Dellaert and Kaess, *Square Root SAM*. Barfoot, *State Estimation for Robotics*, Part I. Continue to [sparse elimination](../03_sparse_linear_algebra/).
