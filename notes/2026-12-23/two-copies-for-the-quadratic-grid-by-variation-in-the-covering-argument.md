# Two copies for the quadratic grid by variation in the covering argument

## The assertion for the binary sums

In the [common grid theorem (1)–(3)](a-common-grid-in-the-differences-at-the-quadratic-width.md#all-the-small-fractions-on-one-step) one can also use

~~~math
                            J=2\qquad(H\le0.17).                       \tag{1}
~~~

In detail, keep the two input tests at the $d^3$-bit prime, the lifted degree $r\le d$ and log measure $H$, and put $m=d^2$. Let $`A_m`$ be the binary sums on the first $m$ powers of $x$ starting at one, and $`D_m=A_m-A_m`$. For every $1\le R\le2^{\lfloor d^2/2\rfloor}$ there is a set $W$ containing zero with

~~~math
 \begin{aligned}
       \ln |W|&\ge mH-r\ln R-O(r\ln(2d)),
       \\ \sum_{w\in W}\sum_{i\lt r} a_{w,i} x^i w&\in D_m+D_m
                  \qquad\left(\sum_{w,i}|a_{w,i}|\le R\right).
 \end{aligned}
~~~

The coefficients are integers and $i$ starts at zero. The proper grid and matching upper estimate follow as there. The new point is to represent all these combinations using just the digits $-2,-1,0,1,2$, including when $H\to0$ arbitrarily slowly.

Use the [short multiplier construction](a-common-grid-in-the-differences-at-the-quadratic-width.md#a-short-multiplier-between-two-relation-lattices) with $\lambda=0.175$. Its estimates for $J=3$ apply since $\lambda-H\ge0.005$ in (5) there, taking a larger absolute constant if necessary. In particular for the matrix $V$ of the $m$ power columns modulo the resulting multiple $Q$, the dual of its integer relation lattice in the real kernel has every rank-$`s`$ sublattice of determinant at least $e^{-\lambda s}$. We will show that for this lattice the covering radius in the ambient sup norm is at most

~~~math
                       \sqrt{2\pi}\, e^\lambda<2.987.                 \tag{2}
~~~

It follows that every integral point of $V[-0.01,0.01]^m$ has a representation by the five indicated digits. Start with any integral preimage and subtract a lattice point within the bound (2) of its difference from a real preimage in the small cube. Every resulting coordinate has modulus strictly less than three. The grid argument now goes through with $\epsilon=0.01$ in [the step construction (9)](a-common-grid-in-the-differences-at-the-quadratic-width.md#constructing-all-steps-and-all-their-combinations).

## A variation estimate in the covering proof

We prove (2) using [Letwin, Reis and Rothvoss, Sections 6–7](https://hexagonmath.org/pdf/2612.01564v1#page=20), abbreviated LRR. In their proof of Theorem 4.1 we retain the full factor in (7.9) and use an additional estimate on the loss in (7.6). We describe the inputs from that proof to specify exactly which inequalities are changed.

Take a full lattice $L$ in a Euclidean space $E$ with every rank-$`s`$ sublattice of $L^\vee$ of determinant at least one. Use any finite list of convex bodies $`D_i`$ and nonnegative Lipschitz functions $`g_i`$, positive in the interiors and zero off the bodies, normalized by $`\int g_i^2=1`$. Write $D$ for the Minkowski average. We claim that $L+TD=E$ whenever for **every** orthogonal projection $P$ in $E$ of rank $h>0$,

~~~math
       \sqrt h\,\mathop{\mathrm{Avg}}_i
                 \int_E\|P\nabla(g_i^2)\|_2
            < hT c_h,\qquad
        c_h=\frac{(h!V_h)^{1/h}}{h+1},\qquad
        V_h=\mathop{\mathrm{vol}}_h(\sqrt h\, B_2^h).                   \tag{3}
~~~

Here $`B_2^h`$ is the Euclidean unit ball. There is no restriction on $T>0$ other than these inequalities.

Indeed if covering fails, the minimization and vanishing criterion in LRR Section 6 give a sequence of minimizing tests of positive dimension. Pass to a subsequence with this dimension fixed at $h$. The assumption $T>2$ in the original proof enters the final contradiction. Up to that comparison the construction only needs $T>0$. For the loss $1-\rho$ in Section 7.3, the independent-character count and Taylor argument in Sections 7.4–7.6 give a rank-$`h`$ projection $P$ for which the lower limit of the loss divided by the erosion parameter is at least $`hT c_h`$, before the last simplification in LRR (7.9). We bound the corresponding upper limit by the left side of (3).

### Greedy increments

Fix one body and omit its index. On the frequency grid use $w=a^2$, the weights of the minimizing array, and the convex combination $l$ of greedy marginal vectors in LRR (7.1). Thus

~~~math
                           l a^2=g^2
~~~

pointwise on this grid. Each greedy vector comes from the same monotone submodular rank function, taking increments in order of decreasing $a$, with ties broken arbitrarily. Give the same letters primes for a grid translation. The rank function is translation invariant, so the translated marginals are obtained from the same rank using the ordering by $a'$. Arrays are extended by zero. We claim

~~~math
                  \sum l'(a^2-(a')^2)_+
                       \le \sum(g^2-(g')^2)_+ .                     \tag{4}
~~~

Indeed for each $t>0$ let $`S_t=\{a>a',\ a\ge t\}`$. Then $`l(S_t)\ge l'(S_t)`$, where parentheses denote summation on the set. To see this, take any two of the greedy orders on the union of supports, giving zero-weight entries the last places. If $`u\in S_t`$ precedes $`v\notin S_t`$ in the primed order, then $a(u)>a(v)$. This is immediate for $`a(v)<t`$, and otherwise follows from $a(u)>a'(u)\ge a'(v)\ge a(v)$. Thus in sorting from the primed to the unprimed order by adjacent inversions, swaps across this cut can only move an element of $`S_t`$ earlier. Each such swap increases or preserves its increment by submodularity. Internal swaps preserve the total. The zero-weight points of the primed array that are in $`S_t`$ contribute nonnegative increments in this comparison, so setting those increments to zero at the start is allowed. Pass to the two convex combinations of orders.

Integrating against $`2t\,dt`$ gives

~~~math
                    \sum_{\{a>a'\}} a^2(l-l')\ge0.
~~~

On the same set $g^2-(g')^2=l'(a^2-(a')^2)+a^2(l-l')$. Summing proves (4).

### From translated weights to the loss

Pass to the Lipschitz limit $a$ of the interpolated square roots as in LRR Section 7.2. Put $l=g^2/a^2$ in the interior, zero outside. For each fixed shift $u$, approximate it by grid shifts in (4) and multiply the sums by grid cell volume. The amplitudes converge uniformly, the translated marginals converge almost everywhere by the quotient formula off the boundary, and all are bounded on a common compact set. Thus

~~~math
           \int l(x+u)(a(x)^2-a(x+u)^2)_+\,dx
                 \le\int(g(x)^2-g(x+u)^2)_+\,dx .
~~~

Take $u$ to zero along a unit direction $e$, divide by its length, and use differentiability almost everywhere and dominated convergence. Doing this in both orientations and adding gives

~~~math
                 \int l|\partial_e(a^2)|\le\int|\partial_e(g^2)|.
~~~

Average over the unit sphere of the range of $P$. By rotation invariance, the same positive constant times the length of the projected gradient occurs on each side, giving

~~~math
                    \int l\|P\nabla(a^2)\|_2
                        \le\int\|P\nabla(g^2)\|_2 .                  \tag{5}
~~~

The upper estimate in LRR Section 7.3 before Cauchy–Schwarz is exactly the average of the left side of (5) times $\sqrt h$, plus a term tending to zero with the auxiliary thickening. Indeed the derivative term there is $`2g\sqrt l\,\|P\nabla a\|_2=l\|P\nabla(a^2)\|_2`$. The finite energy of each Lipschitz function suffices for the term from thickening. Let that thickness parameter decrease to zero. This proves the desired upper estimate and contradicts (3), proving the claim.

## Applying the estimate to the cube

First take the dual determinant bound one. Let $E$ be a linear subspace of $\mathbb R^N$, and write $B=[-1,1]^N$. Use the probability density

~~~math
                 f(x)=\prod_{i=1}^N \cos^2(\pi x_i/2)
                       \quad(x\in B)
~~~

with zero extension. For any rank-$`h`$ projection $P$ onto a subspace of $E$,

~~~math
        \int_{\mathbb R^N}\|P\nabla f\|_2
            \le \pi\,\mathbb E\|Z_h\|_2, \qquad Z_h\sim N(0,I_h).      \tag{6}
~~~

In fact if $X$ has density $f$, then $\nabla\ln f(X)$ has independent entries distributed as $-\pi Y$, where $Y$ has density $2/(\pi(1+y^2)^2)$ by change of variables and variance one. This is a mixture of centered Gaussians. Explicitly take a parameter $s>0$ of density $(2/\sqrt\pi)s^{1/2}e^{-s}$ and a conditional density $\sqrt{s/\pi}\exp(-sy^2)$. Integration gives the indicated density. Conditional on the independent parameters and after removing the factor $\pi$, the projection is a centered Gaussian with random covariance $C$ averaging to the identity in the projected space. Its mean norm is $`\mathbb E_{Z_h}\sqrt{Z_h^{\mathsf T} C Z_h}`$. Concavity in $C$ proves (6).

For all $h\ge1$,

~~~math
                \frac{\pi\,\mathbb E\|Z_h\|_2}{\sqrt h\,c_h}
                     \le\sqrt{2\pi}.                                \tag{7}
~~~

For $h=1,2$ the respective quotients are $\sqrt{2\pi}$ and $3\pi/4$ by the one-dimensional absolute Gaussian mean and the two-dimensional radial integral. For $h\ge3$ use $`\mathbb E\|Z_h\|\le\sqrt h`$ and $`c_h\ge\sqrt{\pi/2}`$. For $h=3,4$ the latter follows from $`c_3=(24\pi\sqrt3)^{1/3}/4`$ and $`c_4=(192\pi^2)^{1/4}/5`$. For $h\ge5$ use $`c_h\ge\sqrt{2\pi/\mathrm e}\,h/(h+1)`$, from the radial integral estimate following LRR (7.9).

To apply (3) use the fiber argument of [LRR Corollary 4.2](https://hexagonmath.org/pdf/2612.01564v1#page=12). Sample $u\in E^\perp$ from the marginal of $f$. For each sample take the body $`D_u=\{v\in E:u+v\in B\}`$ and $`g_u`$ the square root of the conditional density there. Almost surely this body has interior and the amplitude is positive inside and Lipschitz with zero extension. By Fubini, the mean over $u$ of the integral in (3) equals the left side of (6). Use finite samples approximating these means simultaneously for all projections, with empirical mean of $u$ tending to zero. For precision, take countable dense subsets of the compact sets of projections at each rank and include $`\int\|\nabla_E(g_u^2)\|_2`$ in the law of large numbers. Its finite expectation and the triangle inequality give uniform convergence by finite nets.

For any fixed $T>\sqrt{2\pi}$, (6)–(7) therefore give (3) for large samples. Their Minkowski average is in the fiber over the empirical mean by convexity. Pass to the limit and then let $T$ decrease to $\sqrt{2\pi}$, using compactness and discreteness for each target point. Thus $L+\sqrt{2\pi}(B\cap E)=E$. If the dual determinant bound in rank $s$ is $e^{-\lambda s}$, apply the result to $e^{-\lambda}L$ and rescale. This is (2), completing the asserted two-copy result.
