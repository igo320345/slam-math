# 6 · Nonlinear and incremental optimization

Three experiments isolate three kinds of work that an incremental smoother can reuse. Each starts from its own initial data.

## 1. Append a row to a square-root system

[Source](examples/incremental.cpp) · Run `./build/incremental`

Append $x_4-x_0=4.2$ to the original nine readings. Stack the whitened row under the current triangular system.

$$
\begin{bmatrix} R&d\\a^\top&b\end{bmatrix}
\longrightarrow
\begin{bmatrix}R'&d'\\0&\epsilon\end{bmatrix}.
$$

Apply a Givens rotation between the new row and pivot row $k$ whenever the incoming coefficient is nonzero. Discarding $\epsilon$ drops a constant from the cost, preserving the minimizer. Keep its square if tracking total residual energy. The last update uses seven rotations and moves $x_4$ from 3.96667 to 4.14615 m. The code checks both solutions against batch QR.

![Triangular patterns before and after the loop and after reordering](figures/incremental.svg)

The third panel recomputes a factor using a fresh minimum-degree order. The first two panels come from row updates in the original order.

## 2. Reuse landmark conditionals

[Source](examples/local.cpp) · Run `./build/local`

Start again with the original measurements. Eliminate landmarks first as in Chapter 4. A new measurement $x_3-x_0=3.4$ multiplies only the pose density. The conditional $p(\ell\mid x)$ remains valid, even though its mean evaluated at the new pose estimate changes.

$$
S'=S+aa^\top,\qquad h'=h+3.4a,\qquad a=e_3-e_0.
$$

![Old pose block and updated block in two orders](figures/local.svg)

Pose 4 now has the smallest degree. Reorder and refactor the five-pose block, then evaluate the two cached conditionals. The new first landmark estimate is 1.96364 m. Compare against the batch solve with all seven unknowns.

In a general Bayes tree update, the cliques containing the new factor's variables and their ancestors are removed and re-eliminated. Unaffected subtrees can be reattached using their separators. This example fixes the reusable leaves in advance and recomputes the whole pose block.

## 3. Close a loop in the plane

[Source](examples/poses.cpp) · Run `./build/poses`

Four local motions nearly trace a square. A fifth measurement says that the last pose coincides with the first. Fix the first pose at the origin. Each other pose $T=(R,t)$ belongs to the group $SE(2)$, with composition $(R,t)(S,u)=(RS,t+Ru)$.

![Odometry and optimized square](figures/poses.svg)

For measured translation $u$ and angle $\alpha$, use a local translation error and a wrapped angle error.

$$
r_{ij}=\begin{bmatrix}
R_i^\top(t_j-t_i)-u\\
\mathrm{wrap}(\theta_j-\theta_i-\alpha)
\end{bmatrix}.
$$

The example uses equal numerical weights for metres and radians. Real measurements need covariance whitening. The angle wrap is discontinuous at the branch cut.

### From the Lie algebra to a pose

A tangent vector $(\rho,\omega)$ represents an infinitesimal motion. Right multiplication $T\leftarrow T\operatorname{Exp}(\rho,\omega)$ applies a body-frame increment. With $J_2$ a positive quarter turn,

$$
\operatorname{Exp}(\rho,\omega)=
\left(R(\omega),
\left[\frac{\sin\omega}{\omega}I+
\frac{1-\cos\omega}{\omega}J_2\right]\rho\right).
$$

The coefficients approach 1 and 0. The code uses series near zero. It evaluates Jacobian columns by central differences with step $10^{-6}$ in these coordinates.

### Solve and relinearize

Stack five three-component errors into $r$ and differentiate with respect to twelve free coordinates. Gauss–Newton sets $\lambda=0$ in

$$
(J^\top J+\lambda I)d=-J^\top r.
$$

The damped Levenberg–Marquardt variant rejects a trial if its cost fails to decrease, multiplies damping by 10 on rejection and by 0.3 on acceptance. Both batch methods reduce $\|r\|^2/2$ from about 0.04699 to 0.006471.

For selective or fluid relinearization, store a base pose and accumulated tangent offset $\delta_i$ per variable. Solve using $r+J\delta$ at the cached bases. When an offset norm exceeds 0.01, absorb it into that base, reset the offset and refresh incident factors. Watch the printed refresh count fall from five to two. The threshold mixes angular and translation units for this toy experiment. The solve remains dense and the cached approximation can differ from full relinearization.

**Reading.** Solà et al., *A micro Lie theory for state estimation in robotics*, Sections II–III and Appendix C. Grisetti et al., *A Tutorial on Graph-Based SLAM*. Kaess et al., *iSAM* and *iSAM2*. Dellaert and Kaess, *Factor Graphs for Robot Perception*, Chapters 5–6.
