# The overlap with a random ordinary subset sum

We average the overlap over the difference of two independent ordinary binary words. Every power in the block participates. This gives decay on the scale $1/h$, including when no individual conjugate contributes a positive fraction of the log measure.

## A formula for every mask

Use the [selected graphs](the-perron-root-on-the-states-of-returning-words.md#a-much-smaller-graph-at-the-selected-prime) under failure of uniform growth, with multiplier $y$, Perron root $e^{-h}$ and stationary probability $\pi$. Extend $f=\sqrt\pi$ by zero and write $C(a)=\sum_x f(x)f(x+a)$. We use the [vectors](transport-of-the-perron-law-through-an-inverse-decay-time.md#coordinates-for-the-two-directions-of-time)

~~~math
         d_i=(A^{-i}c,-A^i b),\qquad H\sim h,\qquad \gamma=e^{-H}.
~~~

Fix $R>0$ and $0\le m\le R/h$. Let $\xi_i$ be independent centered digits in $`\{-1,0,1\}`$ for $0\le i<m$. This includes ordinary fair bit differences on an arbitrary subset of the positions, using zero elsewhere. Put

~~~math
    a=\sum_{i\lt m}\xi_i y^i,\qquad
    t=\sum_{i\lt m}\xi_i d_i,\qquad
    \Sigma=\sum_{i\lt m}\mathbb E(\xi_i^2)d_i d_i^* .
~~~

**Theorem.** Uniformly over these choices,

~~~math
 \boxed{\begin{aligned}
     \mathbb E\left|C(a)-e^{-\|t\|^2/4}\right|&=o(1),
     \\ \mathbb E C(a)&=\det(I+\Sigma/2)^{-1/2}+o(1).
 \end{aligned}}                                                       \tag{1}
~~~

The same assertions apply to a fixed number of independent words added together, adding their covariance matrices. The first line is a statement about typical individual words. Its proof needs joint normal approximation in directions with as many as $O(1/h)$ coefficients.

## One common sequence of innovations

Here we use a stationary path of the Perron chain, independent of the word. Denote its digit at time $l$ by $j_l$, its embedding coordinates by $X_l=(Z_l,W_l)$, the signed bias by $u_l$, and let

~~~math
               \eta_l=j_l-u_l,\qquad \omega_l=u_l+b^*Z_l.
~~~

Then $\eta_l$ are bounded martingale differences with conditional variance $1/2+O_{L^2}(h)$ and $`\|\omega_l\|_2=o(h)`$ by [the transition estimates](the-transition-law-on-a-finite-graph-of-carries.md#a-stationary-process-on-a-finite-set) and the [identification of the bias](transport-of-the-perron-law-through-an-inverse-decay-time.md#the-approximation-at-one-edge). The [joint contraction (6)](long-translations-with-any-number-of-expanding-roots.md#a-contraction-for-the-two-components-together) gives

~~~math
       X_{l+1}=K X_l+d_0(\eta_l+\omega_l),\qquad
       K=\begin{pmatrix}A^*&0\\bb^*&A\end{pmatrix},
            \qquad I-KK^*=\gamma^2 d_0d_0^* .
~~~

The eigenvalues of $K$ lie inside the open disk. Consider

~~~math
    \mathcal X_l=\sum_{r\ge1}K^{r-1}d_0\eta_{l-r},\qquad
    F_l=X_l-\mathcal X_l=(F_l^+,F_l^-).
~~~

This series converges in mean square for each graph. We claim

~~~math
           \sup_{0\le i\lt m}\|d_i^* F_l\|_2=o_R(h).                     \tag{2}
~~~

For the first component the [forward projection estimate (3)](two-independent-gaussian-projections-at-the-inverse-decay-time.md#one-direction-of-time) gives $`\|b^*(A^*)^s F_l^+\|_2=o_R(h)`$ for $|s|\le m+1$. This includes $`(A^{-i}c)^*F_l^+`$ and $`b^* F_l^+`$. The second component satisfies

~~~math
   F_{l+1}^-=A F_l^- -b\delta_l,\qquad
                    \delta_l=\omega_l-b^*F_l^+,\qquad
                    \|\delta_l\|_2=o(h).
~~~

The series for $`b^*F_l^-`$ uses the past $\delta_{l-r}$ with coefficients $`-b^*A^{r-1}b`$ for $r\ge1$. The [determinant identity](transport-of-the-perron-law-through-an-inverse-decay-time.md#the-approximation-at-one-edge) says $`b^*(I-zA)^{-1}b=1-\gamma B(z)`$ with $B$ a finite Blaschke product. The time shift on stationary square-integrable variables is unitary and so is its filter $B$ by the unit circle identity. Thus $`\|b^*F_l^-\|_2\le(1+\gamma)\|\delta_l\|_2=o(h)`$, with no cost for the decay time of the slowest direction.

Since $`A^{-1}=A^*+cb^*`$, we also have

~~~math
        F_{l-1}^-=A^* F_l^-+c(b^*F_l^-+\delta_{l-1}).
~~~

Iterate backwards $i$ steps and apply $`b^*`$. The sum of absolute coefficients of the errors is bounded by $`i\|b\|\|c\|=O_R(1)`$. This gives $`\|b^*(A^*)^i F_l^-\|_2=o_R(h)`$ and proves (2). Both components have now been compared with a process built from the **same forward innovations**.

## A projection with many coefficients

For any deterministic vector $v=\sum_{i<m} m_i d_i$ with $\sum |m_i|\le R'/h$ and $`\|v\|\le R'`$ for a fixed $R'$, (2) gives $`v^* F_l=o_{L^2}(1)`$. The coefficients of the martingale sum $`v^*\mathcal X_l`$ have maximum at most $`\|v\|\|d_0\|=O_{R'}(\sqrt h)`$ and squared sum exactly $`\gamma^{-2}\|v\|^2`$ by telescoping the identity for $`I-KK^*`$. Hence under $\pi$,

~~~math
             v^* X_l\quad\text{has asymptotically the law}\quad
                        \mathcal N(0,\|v\|^2/2).                      \tag{3}
~~~

Here convergence is in bounded Lipschitz distance, uniformly over these choices. For completeness replace the innovations in a finite truncation from latest to earliest by independent normals of variance $1/2$ in the characteristic function. Conditional centering cancels the linear terms. The quadratic errors sum to $O_{R'}(h)$ for fixed Fourier parameter by the conditional variance estimate. The cubic remainders sum to $O_{R'}(\sqrt h)$ by the coefficient maximum and bounded absolute third moments. Pass to the infinite sum in mean square. Along any subsequence with convergent $`\|v\|`$ this gives weak convergence to the corresponding Gaussian, including variance zero. Subsequence selection gives uniformity.

## The overlap for a random word

For the random $t$ in (1) we have $`\mathbb E\|t\|^2=\mathop{\mathrm{tr}}\Sigma=O_R(1)`$ since $`\|d_i\|\ll_R\sqrt h`$. Draw $x$ independently from $\pi$. By [the random walk formula (1)](transport-along-a-random-difference-of-two-ordinary-words.md#statement) the log mass ratio for $x\mapsto x+a$ is

~~~math
             -2t^*X(x)-\|t\|^2+o_{\Pr}(1)
~~~

in joint probability, outside a set of probability tending to zero. For $B>1$ apply the bounded Lipschitz function $g_B(u)=\min(e^{u/2},B)$, with value zero at $-\infty$. The mean absolute difference of the two clipped expressions tends to zero in the joint law. It follows that the mean absolute difference of their conditional means given the word tends to zero.

Use (3) on words with $`\|t\|\le R'`$ and discard the others at a cost $O_R(B/(R')^2)$ for fixed $B$, increasing $R'$ also to cover the absolute coefficient bound. The replacing Gaussian log ratio has mean $`-\|t\|^2`$ and variance $`2\|t\|^2`$. Its exponential has mean one. The true mass ratio has conditional mean at most one for every word since translation permutes the field. Thus removing the clipping on the two square roots costs at most $2/B$ in mean. Send $R'$ and then $B$ to infinity. The conditional expectations of the two unclipped square roots are $C(a)$ and $`\exp(-\|t\|^2/4)`$, respectively. This proves the first line of (1). The same argument applies to a fixed sum of words by the composition assertion in the random walk formula.

## Replacing the digits in the coordinate sum

To compute $`\mathbb E\exp(-\|t\|^2/4)`$, replace the independent digits one at a time by centered normals with matching variances. For the function $`x\mapsto \exp(-\|x\|^2/4)`$ the third derivative in any unit direction is bounded by an absolute constant in every dimension. This follows by decomposing $x$ along and perpendicular to that direction. Since the terms through order two match, the total error is at most

~~~math
              C\sum_{i\lt m}\|d_i\|^3=O_R(\sqrt h).
~~~

The replacing vector is normal of covariance $\Sigma$. Diagonalizing and integrating in each direction gives $\det(I+\Sigma/2)^{-1/2}$ including zero eigenvalues, proving (1).

For a full block, a determinant identity now gives [positive bounds on the Abel average and its variance](an-abel-variance-bounded-below-for-ordinary-subset-sums.md).
