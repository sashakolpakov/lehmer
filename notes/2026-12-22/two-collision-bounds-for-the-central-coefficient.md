# Two collision bounds for the central coefficient

At an odd prime $p$ put $`n=\lceil\log_2 p\rceil`$ and take $x$ of order at least $n$. Write $`N_j`$ for the number of ordered pairs of disjoint $j$-sets of positions in $[0,n)$ whose sums of powers of $x$ agree modulo $p$. Use the [central coefficient](one-central-coefficient-for-the-real-parts-of-the-roots.md#a-single-integer)

~~~math
  Q(z)=\sum_{0\le 2j\le n}N_j z^{n-2j},\qquad
  D(X)=(1-X)^{2n}Q\left(2\frac{1+X}{1-X}\right),\qquad
  E=(-1)^n[X^{2n}]D(X)^2 .
~~~

For $0\lt\beta\le1$ let $`C_\beta`$ be the probability that two independent random subsets have the same sum, with each position selected independently with probability $(1-\sqrt{1-\beta})/2$. Write $`B_\beta`$ for the probability that both the sums and the cardinalities agree. Thus $`C_1`$ is the ordinary fair collision probability. Put $`a=-\ln C_1`$, $t=a/n$ and $L=\ln(1/t)$.

## The bounds

Uniformly at every input,

~~~math
  \boxed{\displaystyle
       \frac{E}{64^n}\ll
       \min\left\{\frac{B_1}{n^{1/4}},\frac{B_{1/2}^2}{\sqrt n}\right\},
       \qquad B_1=\frac{Q(2)}{4^n},\qquad B_{1/2}=\frac{Q(6)}{8^n}.}      \tag{1}
~~~

For sufficiently small $t$ the second bound gives

~~~math
  \boxed{\displaystyle
          E\ll \frac{64^n}{\sqrt n}\exp\left(-2a+O(a/L)\right).}         \tag{2}
~~~

In particular the saving in the exponent is at least $(2-o(1))b\ln 2$ as $t\to0$, where $b$ is the largest number of positions with distinct subset sums. Indeed $`C_1\le2^{-b}`$ by fixing the second subset and the first subset outside those positions.

The more precise estimate uses the degree $d$ of the [early recurrence in (3)](../2026-12-21/the-collision-bound-with-a-single-logarithm.md#keeping-the-projected-relations), so $d\ll a/L$. For each fixed $\epsilon>0$ and sufficiently small $t$ in terms of $\epsilon$, uniformly in $0\lt\beta\le1$,

~~~math
   \boxed{\displaystyle
    0\le\ln(C_\beta/C_1)
          \le \frac d2\ln(1/\beta)+\epsilon d+n e^{-c_\epsilon\beta/\sqrt t}.}        \tag{3}
~~~

Here $`c_\epsilon>0`$ depends only on $\epsilon$. Thus the error in the exponent in (2) can be taken to be $d\ln 2+\epsilon d+n e^{-c/\sqrt t}$ after adjusting the parameters.

There is also a pointwise bound on the entire closed right half-plane. For $\Re z\ge0$ put

~~~math
        \beta(z)=\max\left\{
             1-\frac{|z-2|}{|z+2|},\,\frac{\Re z+2}{|z+2|^2}
                         \right\}.
~~~

Then for sufficiently small $t$ in terms of $\epsilon$,

~~~math
  \boxed{\displaystyle
     \frac{|Q(z)|}{|z+2|^n}\le B_{\beta(z)}
      \le \exp\left(-a+\frac d2\ln(1/\beta(z))
                             +\epsilon d+n e^{-c_\epsilon\beta(z)/\sqrt t}\right).}     \tag{4}
~~~

On the imaginary axis the parameter is $2/(u^2+4)$ at $z=iu$. On the right half-disk $`|z|\le6`$ it is at least $1/32$. These estimates still allow $a/n$ to approach zero.

## Two averages on the unit circle

For uniform $k$ modulo $p$ and an independent uniform angle $y$ set $`\theta_i=y+2\pi kx^i/p`$. By orthogonality,

~~~math
     Q(z)=\mathbb E\prod_i(z+2\cos\theta_i),\qquad
     B_\beta=\mathbb E\prod_i(1-\beta\sin^2(\theta_i/2)).
~~~

For $`C_\beta`$ the latter formula holds with $y=0$, which proves its monotonic decrease in $\beta$. The identities for $`B_1,B_{1/2}`$ follow at once. The angle vector can be doubled without changing its law, since $p$ is odd.

First prove the comparison with $`B_{\beta(z)}`$. The triangle inequality, writing $z+2\cos\theta$ as a convex combination of $z+2$ and $z-2$, gives the first choice of parameter. For the second use

~~~math
   |z+2|^2-|z+2\cos\theta|^2
     =4\Re z(1-\cos\theta)+4\sin^2\theta
     \ge 2(\Re z+2)\sin^2\theta .
~~~

Taking square roots and using $\sqrt{1-s}\le1-s/2$ gives a product bound with $\sin^2\theta$ in place of $\sin^2(\theta/2)$. Doubling gives the claim. Applying (3) will prove (4).

On the unit circle set $X=(iu-2)/(iu+2)$, $v=4/(u^2+4)$, $`r_i=\sin^2\theta_i`$. Then

~~~math
   \frac{|D(X)|}{8^n}\le\mathbb E\prod_i \sqrt{v(1-vr_i)} .
~~~

Upon squaring and applying Cauchy–Schwarz the bound becomes the average of the product of $`v-v^2/2+(v^2/2)\cos(2\theta_i)`$. In each factor the constant coefficient and both Fourier coefficients are at most $2v-v^2$ times their counterparts in $`(1+\cos(2\theta_i))/2`$. Only nonnegative contributions survive the averaging. Consequently

~~~math
                  |D(X)|^2/64^n\le (2v-v^2)^n B_1 .
~~~

For the second estimate keep the square outside the average. Differentiating in $r$ gives

~~~math
    M(v)=\max_{0\le r\le1}\frac{v(1-vr)}{(1-r/2)^2}
       =\begin{cases}
          4v(1-v),&0\le v\le2/3,
          \\ v^3/(2v-1),&2/3\le v\le1 .
        \end{cases}
~~~

Thus $`|D(X)|^2/64^n\le M(v)^n B_{1/2}^2`$. Here $1-M(v)=(2v-1)^2$ on the first interval and $1-M(v)=(1-v)(v^2+v-1)/(2v-1)\ge(1-v)/9$ on the second.

Under uniform circle measure $`v=|1-X|^2/4`$ has density $1/(\pi\sqrt{v(1-v)})$. Against this density $(2v-v^2)^n\le e^{-n(1-v)^2}$ has integral $O(n^{-1/4})$. The integral of $M(v)^n$ is $O(n^{-1/2})$ by the bounds just obtained, using a Gaussian at $1/2$ and integrating $e^{-n(1-v)/9}$ at the right endpoint. Parseval gives (1) since $X^{2n}D(1/X)=(-1)^nD(X)$.

## Comparing two selection probabilities

We prove (3). In the [early recurrence construction](../2026-12-21/the-collision-bound-with-a-single-logarithm.md#keeping-the-projected-relations) write $P$ for the early monic polynomial of degree $d$ and unit constant term. Write $\delta=\sqrt t$. The lattice $`T_j`$ of its fitting shifts in width $j$ satisfies the [two hypotheses of the Gaussian comparison](../2026-12-20/retaining-all-congruences-in-the-gaussian-approximation-to-binary-collisions.md#an-upper-bound-from-an-early-recurrence) at some $d\lt m\ll n\delta$, with parameter $\delta$.

Let $\Lambda$ be the integer relations on the $n$ positions, $\Pi$ the orthogonal projection off the span of $`T_n`$, and $\Gamma=\Pi\Lambda$. The remainder columns $`v_i`$ of $T^i$ modulo $P$ in the power basis form a matrix $V$ with row space the image of $\Pi$ and $`\det(VV^{\mathsf T})=(\det T_n)^2`$. Put

~~~math
      u_i=(VV^{\mathsf T})^{-1/2}v_i,\qquad
      l_i=\|u_i\|^2=\|\Pi e_i\|^2,\qquad
      \mathcal G=\frac{\sum_{\gamma\in\Gamma}e^{-\|\gamma\|^2}}
                           {\pi^{d/2}\det T_n}.
~~~

We use $`\sum_i u_i u_i^{\mathsf T}=I_d`$, $`\max_i l_i\le2\delta`$ and $`C_1\ge\mathcal G\exp(-O(d\delta))`$ from the same comparison. The goal is to bound $`C_\beta`$ by $\beta^{-d/2}\mathcal G$ up to a small error in the exponent.

Let $Z$ be the difference of the two random indicator vectors. Its coordinates have law $`\Pr(Z_i=\pm1)=\beta/4`$ for each sign and $`\Pr(Z_i=0)=1-\beta/2`$. Because $`T_n`$ is saturated and contained in $\Lambda$, the desired event is exactly $\Pi Z\in\Gamma$. At a fixed $\gamma\in\Gamma$ tilt by $\exp(2\langle\gamma,Z\rangle)$ and apply Fourier inversion to $VZ=V\gamma$. The tilt on this event is $`\exp(2\|\gamma\|^2)`$. At one coordinate the tilted transform has modulus bounded by

~~~math
 \begin{aligned}
  |1-\beta+\beta\cosh^2(\gamma_i+\mathrm{i} s)|
     &\le 1-\beta+\beta(\cos^2 s+\sinh^2\gamma_i)
     \\ &\le e^{\gamma_i^2}(1-\beta+\beta e^{-w_i s^2}),
 \end{aligned}                                                       \tag{5}
~~~

where $`s=\pi\|v_i^{\mathsf T}y\|`$ uses distance to the nearest integer and $y\in\mathbb T^d$. Here $`c_0\le w_i\le1`$, $`1-w_i\le10\gamma_i^2`$ by [inequality (7)](../2026-12-20/retaining-all-congruences-in-the-gaussian-approximation-to-binary-collisions.md#the-probability-at-a-prescribed-displacement).

We can dominate the last mixture by positive Gaussian weights of **the same mean**. Take $Y$ with values $h,2$ and mean $\beta$, where $h=\nu\beta$ for a sufficiently small absolute $\nu>0$. Then

~~~math
             1-\beta+\beta e^{-s}\le\mathbb E e^{-sY}
                         \qquad(0\le s\le\pi^2/4).                    \tag{6}
~~~

Indeed at $\nu=0$ the difference is $\beta(1-e^{-s})^2/2$. Dividing the difference by $\beta s^2$ extends it continuously to $s=0$ and $\beta=0$. To see this, use the formula

~~~math
       \mathbb E e^{-sY}=e^{-\nu\beta s}
          +\frac{(1-\nu)\beta}{2-\nu\beta}
                                (e^{-2s}-e^{-\nu\beta s}).
~~~

The difference is analytic near the compact parameter box $0\le\nu\le1/2$, $0\le\beta\le1$, $0\le s\le\pi^2/4$. It vanishes at $\beta=0$ and its constant and linear terms in $s$ are zero for every $\beta$. Compactness gives (6) for small positive $\nu$.

Take independent copies $`Y_i`$ and let $`A_i=w_iY_i`$. By (5) and (6),

~~~math
  \Pr(\Pi Z=\gamma)\le e^{-\|\gamma\|^2}\mathbb E_Y I(A),\qquad
  I(A)=\int_{\mathbb T^d}
          \exp\left(-\pi^2\sum_i A_i\|v_i^{\mathsf T}y\|^2\right)dy .
~~~

## The weighted integral and its determinant

All weights lie in $`[c_0h,2]`$. Assume $\beta/\delta$ is larger than a sufficiently large absolute constant. For $q$ with $\beta q$ sufficiently large and $qm/n\le1/4$, the [initial block and extension argument](../2026-12-20/retaining-all-congruences-in-the-gaussian-approximation-to-binary-collisions.md#extending-the-initial-gaussian-integral) gives

~~~math
       I(A)\le
      \frac{\exp(O(dqm/n+m e^{-c\beta q}+n e^{-c\beta/\delta}))}
           {\pi^{d/2}\det T_n\sqrt{\det(\sum_i A_i u_i u_i^{\mathsf T})}} .
                                                                         \tag{7}
~~~

For clarity, average over all consecutive $m$-blocks, giving weights $`c_0h q`$ within the block and $`(1-2qm/n)A_i`$ outside. Their mean at each position is at most $`A_i`$, so Hölder gives the upper bound by the geometric mean of the new integrals. With $`G_j`$ the weighted Gram matrix on $j$ sites, the initial integral is at most $`\exp(O(m e^{-c\beta q}))/(\pi^{d/2}\sqrt{\det G_m})`$ by (8) of the linked proof. At each extension let $v$ be the new column and $a'\le2$ its weight. The half log determinant increase $r$ satisfies

~~~math
     e^{2r}-1=a'v^{\mathsf T}G_j^{-1}v\ll a'\delta/\beta ,
~~~

by comparing with the adjacent $m$ sites, whose weights are at least $`c_0h/2`$ and whose unweighted inverse Gram form at $v$ is at most $`e^{2\delta}-1`$. The old parameter $`\pi^2a'/(e^{2r}-1)`$ is therefore at least a constant times $\beta/\delta$. By the [truncation error (3)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs) the cost at this step is at least $r$ minus $`O(e^{-c\beta/\delta})`$ in the exponent. Telescoping proves (7) since $`G_n`$ dominates $`(1-2qm/n)\sum_i A_i v_i v_i^{\mathsf T}`$ for large $\beta q$.

Write $`B=\sum_i Y_i u_i u_i^{\mathsf T}`$. By Cauchy–Binet the determinant in (7) divided by $\det B$ is the expectation of $`\prod_{i\in J}w_i`$ under the law on $d$-sets $J$ proportional to the squared minors of the columns $`\sqrt{Y_i}u_i`$. The inclusion probability of $i$ is $`Y_i u_i^{\mathsf T}B^{-1}u_i\le 2l_i/h`$, by differentiation. Jensen and $`-\ln w_i\ll\gamma_i^2`$ now give

~~~math
       \det\left(\sum_i A_i u_i u_i^{\mathsf T}\right)
                         \ge \det B\,\exp(-O(\delta\|\gamma\|^2/\beta)).
~~~

It remains to estimate the negative moment of the random determinant. We claim

~~~math
                    \mathbb E(\det B)^{-1/2}
                        \le \beta^{-d/2}\exp(O(d\delta/\beta)).               \tag{8}
~~~

Replace the variables one at a time by their mean. With all other coordinates fixed let $`B^{(i)}`$ be the matrix with $`Y_i`$ replaced by $\beta$. The matrix determinant lemma gives

~~~math
      \frac{\det B}{\det B^{(i)}}=1+(Y_i-\beta)r_i,\qquad
      r_i=u_i^{\mathsf T}(B^{(i)})^{-1}u_i\le l_i/h .
~~~

Indeed $`B^{(i)}`$ dominates $`hI_d`$. The perturbation has absolute value at most $`4\delta/h\le 1/2`$ under the size assumption on $\beta/\delta$. Its mean vanishes and its variance is at most $`2\beta r_i^2\ll l_i^2/\beta`$ since $`0\le Y_i\le2`$ has mean $\beta$. Taylor expansion of the inverse square root gives

~~~math
    \mathbb E_{Y_i}(\det B)^{-1/2}
                \le (\det B^{(i)})^{-1/2}\exp(O(l_i^2/\beta)).
~~~

This holds with any previous coordinates already replaced. At the end the matrix is $`\beta I_d`$ and $`\sum_i l_i^2\le2d\delta`$, proving (8).

Summing over $\Gamma$ costs only another factor $\exp(O(d\delta/\beta))$ compared with the theta sum in $\mathcal G$. Indeed replacing $`e^{-\|\gamma\|^2}`$ by $`e^{-(1-O(\delta/\beta))\|\gamma\|^2}`$ increases its sum by at most $(1-O(\delta/\beta))^{-d/2}$ by Poisson summation. Thus

~~~math
   C_\beta\le\beta^{-d/2}\mathcal G
           \exp\left(O(d\delta/\beta+dqm/n+m e^{-c\beta q}
                                      +n e^{-c\beta/\delta})\right).
~~~

Take $q=\lfloor\eta/\delta\rfloor$ with $\eta>0$ sufficiently small depending on $\epsilon$. Since $m\ll n\delta$, comparison with $`C_1`$ gives (3) whenever $`\beta/\delta\ge K_\epsilon`$ for a sufficiently large constant $`K_\epsilon`$, after reducing $`c_\epsilon>0`$. For smaller $\beta/\delta$ the trivial bound $`\ln(C_\beta/C_1)\le nt\le n e^{-c_\epsilon K_\epsilon}`$ suffices for all sufficiently small $t$. Together with (1) this proves (2), because $d\ll a/L$ and $n e^{-c/\sqrt t}\ll a/L$.
