# Signed pairs with distances in a progression

## Growth on a list of multiples

Let $\alpha$ be a nontorsion algebraic unit of log Mahler measure $H>0$, with $H\to0$. Take $m$ disjoint pairs of nonnegative positions $`a_i,a_i+g_i`$ with positive distances $`g_i`$ and signs $`\sigma_i\in\{-1,1\}`$. Use the [signed matching experiment](the-exceptional-distances-of-a-signed-matching.md#a-lower-bound-uniform-over-disjoint-pairs), with the bits uniform subject to $h$ independent affine binary equations. Set

~~~math
       Y=\sum_{i=1}^m b_i\alpha^{a_i}(1+\sigma_i\alpha^{g_i}),
       \qquad R=-\ln\max_y\Pr(Y=y).
~~~

Suppose that $N>4h$ selected pairs have distances from $q,2q,\ldots,Mq$, with $q,M$ arbitrary positive integers. Suppose each distance in the selected list occurs at most $C(N-4h)/M$ times, counting both signs. For every fixed $C\ge1$ there is a constant $c(C)>0$ such that, for sufficiently small $H$,

~~~math
                      \boxed{R\ge c(C)(N-4h)H.}                     \tag{1}
~~~

In particular the step and the length of the progression may both grow. The conclusion also holds for Shannon entropy and log support. At [retained near-minima](pairwise-independent-bits-in-ordinary-subset-sums.md#when-the-entire-leading-term-survives) on $n$ positions, all binary equalities transfer to the prime. Signed pairs with opposite bits cost only a translation of the output. Hence (1) gives a positive fraction of the original log count whenever $N-4h\gg n$ and the multiplicity condition holds.

We first give a test that does not require any progression or multiplicity condition.

## A common projection test

Use the complexification of the [projection for contracting conjugates](the-exceptional-distances-of-a-signed-matching.md#the-cost-of-observing-one-direction). In the coefficient space $`\ell^2(\mathbb N_0)`$ let $\Pi$ project onto the span of the evaluation vectors of those conjugates, and $T$ be the compression of the forward shift to that span. Put

~~~math
       A=e^{2H}-1,\qquad u=\frac{\Pi e_0}{\sqrt{1-e^{-2H}}},
       \qquad A_i=I+\sigma_iT^{g_i},\qquad v_l=u^*T^l u .
~~~

In particular $`\|u\|=1`$, the $`v_l`$ are real, $`\|T\|\le1`$, and the spectrum of $T$ lies strictly inside the disk. Indeed the adjoint acts on the evaluation vectors by the conjugated roots. The orthogonal complement is forward invariant, so taking powers commutes with compression. The identities in the cited proof give, also for complex $w$ by splitting real and imaginary parts,

~~~math
           \sum_{l\ge1}|u^*T^lw|^2\le A^{-1}\|w\|^2 .               \tag{2}
~~~

There is one set $J$ of at least $m-4h$ indices such that for every nonempty $`I_0\subseteq J`$ and every nonzero vector $w$ in the projection space,

~~~math
       \boxed{\displaystyle
          R\ge(1-o(1))H\,
                 \frac{(\sum_{i\in I_0}|u^*A_iw|)^2}
                      {\sum_{i\in I_0}\|A_iw\|^2}.}                \tag{3}
~~~

The error is uniform in the list and in $w$. Equivalently, the best quotient on the right is
$`\max_{|\xi_i|=1} b^*L^{-1}b`$ with $`L=\sum_{i\in I_0}A_i^*A_i`$ and $`b=\sum_{i\in I_0}\xi_i A_i^*u`$, by duality and Cauchy–Schwarz. The operators $`A_i`$ are invertible by the spectral condition.

For use without checks, let $`c_i`$ be the integral power-basis column of $`\alpha^{a_i}(1+\sigma_i\alpha^{g_i})`$. Inequality (3) also holds with $J$ the entire list and $R$ replaced by either negative log integral

~~~math
 \begin{aligned}
 Z_t&=-\ln\int_{\mathbb T^d}
                  \exp\left(-t\sum_i\|c_i^{\mathsf T}y\|_{\mathbb R/\mathbb Z}^2\right)dy,
 \\ F_t&=-\ln\int_{\mathbb T^d}
                  \exp\left(-t\sum_i(1-\cos(2\pi c_i^{\mathsf T}y))\right)dy,
 \end{aligned}
~~~

where $d=\deg\alpha$ and $t>0$ is fixed. In particular all consequences below with no deletions apply to these costs. Indeed $`F_t\ge Z_{8t}`$. For the original assertion use the [selection and Fourier bound preceding (6)](the-exceptional-distances-of-a-signed-matching.md#from-the-projection-to-the-largest-atom), which gives $`R\ge Z_{1/2}`$ on the selected $J$. Dropping any further columns can only decrease the cost.

To prove (3) for $`Z_t`$, order $`I_0`$ by decreasing $`a_i`$. Write $`\lambda_i`$ for the minimum squared coefficient norm in a real expression of $`c_i`$ in its predecessors, taking infinity at rank increases. The [truncated Gaussian comparison (1)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) gives

~~~math
    Z_t\ge \sum_{i\in I_0}\Phi_t(\tfrac12\ln(1+\lambda_i)),\qquad
    \Phi_t(\tfrac12\ln(1+z))\ge
                   (1-o(1))\frac{z}{2(1+z/\sqrt H)} .
~~~

The last estimate follows by monotonicity and the asymptotic at zero, first replacing $z$ by $\min(z,\sqrt H)$.

In any such expression divide by the initial power $`\alpha^{a_i}`$. The polynomial difference vanishes at each contracting conjugate, so evaluated at $T$ it annihilates **every** $w$. This follows directly from the eigenbasis of the adjoint. Apply $`u^*`$ and put

~~~math
       p_i=|u^*A_iw|,\qquad
       B_i=\sum_{j\in I_0,\ a_j>a_i}
                   |u^*T^{a_j-a_i}A_jw|^2 .
~~~

For $`p_i>0`$ we have $`\lambda_i\ge p_i^2/B_i`$ with infinity for zero denominator. By (2) and distinctness of the starts, $`\sum_i B_i\le A^{-1}\sum_i\|A_iw\|^2`$. Cauchy–Schwarz therefore gives

~~~math
 Z_t\ge\frac{1-o(1)}{2}
       \frac{(\sum_i p_i)^2}{\sum_i B_i+H^{-1/2}\sum_i p_i^2}.
~~~

The all-zero numerator gives a trivial estimate. Using $`p_i^2\le\|A_iw\|^2`$ and $A\sim2H$ proves (3).

## A test for all multiples at once

On the unit circle put $`d\mu(z)=|u(z)|^2\,d\theta/(2\pi)`$ where $z=e^{i\theta}$ and $u(z)$ is the Hardy series with coefficient vector $u$. This is a probability measure, and $`v_l=\int z^l\,d\mu`$ by compression. In particular

~~~math
     \int |1+\sigma z^g|^2\,d\mu(z)=2(1+\sigma v_g).                \tag{4}
~~~

Suppose for a unit complex number $\zeta$ and $\beta>0$ that

~~~math
          \mu\{z:|z^q-\zeta|\le1/(4M)\}\ge\beta .                  \tag{5}
~~~

On any sublist $`I_0\subseteq J`$ take distances $`g_i=qk_i`$ satisfying, for some $`0<\gamma\le1`$,

~~~math
     \gamma M\le k_i\le M,\qquad 1+\sigma_i\zeta^{k_i}=0,
      \qquad 1+\sigma_i v_{g_i}\le (\beta\gamma)^2/512 .
~~~

Then

~~~math
            R\ge (1-o(1))H|I_0|\,(\beta\gamma/4)^2 .               \tag{6}
~~~

There is no multiplicity restriction here. Use the common vector
$w=M^{-1}(I-\bar\zeta T^q)^{-1}u$. On this list

~~~math
             A_iw=\frac1M\sum_{l=0}^{k_i-1}(\bar\zeta T^q)^l u,
             \qquad \|A_iw\|\le1 .
~~~

Testing against $u$ gives the integral of the corresponding geometric sum divided by $M$. On the arc in (5) each term has real part at least $3/4$ by telescoping. Off the arc the absolute contribution to the integral is at most
$`4\sqrt{2(1+\sigma_i v_{g_i})}`$ by the geometric sum formula, (4) and Cauchy–Schwarz. This proves (6) by (3).

In particular if $`1-v_{lq}=o(1)`$ uniformly for $1\le l\le M$, then (5) holds with $\zeta=1$ and $\beta=1-o(1)$. Indeed for $`|1-z^q|>1/(4M)`$,

~~~math
                     \frac1M\sum_{l=1}^M|1-z^{lq}|^2\gg1 .
~~~

For $`|1-z^q|\ge4/M`$ use the geometric sum to bound the modulus of the mean of the powers by $1/2$. In the remaining range use $`|1-e^{il\theta'}|\gg l|\theta'|`$ on the first $\lfloor M/4\rfloor$ terms, with $\theta'\in[-\pi,\pi]$ the argument of $z^q$. This works since $`|\theta'|\le(\pi/2)|1-z^q|`$. For $`M<4`$ use the first term. Integrate and use (4).

## Finding the arc from the original list

Suppose (1) fails along a sequence with $R=o((N-4h)H)$. Retain exactly $`N_0=N-4h`$ of the selected indices inside $J$. Applying (3) with $w=u$ and using $`\|A_i u\|^2\le 2(1+\sigma_i v_{g_i})`$ gives

~~~math
                     \sum_{i=1}^{N_0}(1+\sigma_i v_{g_i})=o(N_0)
~~~

after relabeling. Discard $`o(N_0)`$ indices so the individual terms are uniformly $o(1)$. We may assume $M\to\infty$, since at bounded $M$ one signed type occurs $`\gg N_0`$ times and (3) with $`w=A_i^{-1}u`$ on that type suffices.

Fix one sign retaining at least $`N_0/3`$ indices. By (4), except on a set of $\mu$ measure $o(1)$, at least $`N_0/4`$ indices of that sign have $`|1+\sigma_i z^{qk_i}|\le\varepsilon`$, where $\varepsilon=o(1)$ can tend to zero sufficiently slowly. This follows by Markov's inequality applied to the sum of squared distances. By the multiplicity bound this gives at least $\delta M$ distinct indices $k\in[1,M]$ with the angle of $z^{qk}$ in turns within $\varepsilon$ of a single point, where $\delta=1/(4C)$.

Write $z^q=e^{2\pi i t}$. Two of these $k$ differ by an integer $1\le l\le 2/\delta$, so $`a=\|lt\|_{\mathbb R/\mathbb Z}\le 2\varepsilon`$. In fact $`Ma=O_\delta(\varepsilon)`$. If $a>0$, split the indices by residue modulo $l$. Along a class, unwrapped phases have step of magnitude $a$ and total variation at most $Ma/l$. Counting visits to the intervals of length $2\varepsilon$ spaced one unit apart gives

~~~math
           \delta M\le l(Ma/l+2)(1+2\varepsilon/a).
~~~

Expanding and using $a\le2\varepsilon$ proves the claim, which is immediate if $a=0$.

Thus a union of arcs of radii $`O_\delta(\varepsilon/M)`$ about roots of unity of orders at most $2/\delta$ has mass $1-o(1)$ under $z\mapsto z^q$. One such arc has mass at least a fixed $\beta=\beta(C)>0$. Write $\zeta$ for its center. For every surviving index of the chosen sign we must have $`1+\sigma_i\zeta^{k_i}=0`$ for all sufficiently late inputs. Otherwise this quantity has magnitude bounded away from zero by the finite set of possible roots. On the smaller arc of positive mass, replacing $\zeta$ by $z^q$ changes the power by at most $`O_\delta(\varepsilon)`$, contrary to (4) and the uniform smallness of the individual terms.

Discarding $`k_i<M/(12C)`$ costs at most $`N_0/12`$ indices. Apply (6) with $\gamma=1/(12C)$ to the rest. This contradicts the assumed failure and proves (1). The argument needs no distribution hypothesis on the surviving distances once the arc is known. It does not address all possible distance lists of a matching.
