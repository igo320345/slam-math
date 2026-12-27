# 6 · Nonlinear and incremental optimization

Three experiments isolate three kinds of work that an incremental smoother can reuse. Each starts from its own initial data.

## 1. Append a row to a square-root system

[Source](examples/incremental.cpp) · Run `./build/incremental`

A loop observation measures the horizontal displacement $`p_{11x}-p_{1x}`$. Its whitened Jacobian $`a^\top`$ has opposite signs in the two horizontal position columns. Let $`b`$ denote the whitened prediction error.

Stack the whitened row under the current triangular system.

```math
\begin{bmatrix} R&d\\a^\top&b\end{bmatrix}
\longrightarrow
\begin{bmatrix}R'&d'\\0&\epsilon\end{bmatrix}.
```

Apply a Givens rotation between the new row and pivot row $`k`$ whenever the incoming coefficient is nonzero. Discarding $`\epsilon`$ drops a constant from the cost, preserving the minimizer. Keep its square if tracking total residual energy.

The code checks both solutions against batch QR.

![Square-root information before and after loop closure](figures/incremental.png)

Orange marks nonzero blocks that changed in the square-root information matrix. Both panels use the same variable order.

## 2. Reuse landmark conditionals

[Source](examples/local.cpp) · Run `./build/local`

Use the same loop measurement at the same fixed linearization point. Eliminate the landmarks first. The loop factor touches only poses, so $`p(\delta\ell\mid\delta p)`$ stays valid. Restrict $`a`$ to its pose blocks and update the marginal information matrix and vector.

```math
S'=S+aa^\top,\qquad g'=g+ab.
```

![Pose information before and after loop closure](figures/local.png)

Orange marks the changed blocks. The new off-diagonal block directly links $`p_1`$ and $`p_{11}`$. Refactor the pose system and evaluate the cached landmark conditionals at the updated pose corrections.

In a general Bayes tree update, the cliques containing the new factor's variables and their ancestors are removed and re-eliminated. Unaffected subtrees can be reattached using their separators. This example fixes the reusable leaves in advance and recomputes the whole pose block.

## 3. Close a loop in the plane

[Source](examples/poses.cpp) · Run `./build/poses`

Four local motions nearly trace a square. A fifth measurement says that the last pose coincides with the first. Fix the first pose at the origin. Each other pose $`T=(R,t)`$ belongs to the group $`SE(2)`$, with composition $`(R,t)(S,u)=(RS,t+Ru)`$.

![Odometry and optimized square](figures/poses.png)

For measured translation $`u`$ and angle $`\alpha`$, use a local translation error and a wrapped angle error.

```math
r_{ij}=\begin{bmatrix}
R_i^\top(t_j-t_i)-u\\
\mathrm{wrap}(\theta_j-\theta_i-\alpha)
\end{bmatrix}.
```

The example uses equal numerical weights for metres and radians. Real measurements need covariance whitening. The angle wrap is discontinuous at the branch cut.

### From the Lie algebra to a pose

A tangent vector $`(\rho,\omega)`$ represents an infinitesimal motion. Right multiplication $`T\leftarrow T\,\mathrm{Exp}(\rho,\omega)`$ applies a body-frame increment. With $`J_2`$ a positive quarter turn,

```math
\mathrm{Exp}(\rho,\omega)=
\left(R(\omega),
\left[\frac{\sin\omega}{\omega}I+
\frac{1-\cos\omega}{\omega}J_2\right]\rho\right).
```

The coefficients approach 1 and 0. The code uses series near zero. It evaluates Jacobian columns by central differences in these coordinates.

### Solve and relinearize

Here the error is prediction minus observation. With unit weights the Jacobian of this error is $`J=A`$ and the whitened prediction error is $`b=-r`$ at the linearization point. Here $`r`$ stacks the errors and $`J`$ differentiates them with respect to the free poses. Gauss–Newton sets $`\lambda=0`$ in

```math
(A^\top A+\lambda I)\delta^\star=A^\top b=-J^\top r.
```

Levenberg–Marquardt increases damping after rejecting a step that fails to decrease the cost and reduces damping after accepting a step.

For selective or fluid relinearization, store a base pose and accumulated tangent offset $`\delta^{(i)}`$ per variable. Solve using $`r+J\delta`$ at the cached bases. When an offset norm exceeds the chosen threshold, absorb it into that base, reset the offset and refresh incident factors. The threshold mixes angular and translation units for this toy experiment. The solve remains dense and the cached approximation can differ from full relinearization.

**Reading.** Solà et al., *A micro Lie theory for state estimation in robotics*, Sections II–III and Appendix C. Grisetti et al., *A Tutorial on Graph-Based SLAM*, §§II and IV. Kaess et al., *iSAM*, §§III–IV, and *iSAM2*, §§3.2–3.4 and 4. Dellaert and Kaess, *Factor Graphs for Robot Perception*, §§2.5.2–2.5.3, 5.4 and 6.3.
