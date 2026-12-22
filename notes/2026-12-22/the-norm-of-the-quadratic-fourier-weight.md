# The norm of the quadratic Fourier weight

At a fixed odd prime $p$ take a nonnegative rational weight $m(a)$ on
$`\mathbb F_p^\times`$, with support size $U\ge 2$. Set
$\zeta=\exp(2\pi i/p)$ and

~~~math
 \lambda_a=2-\zeta^a-\zeta^{-a}=4\sin^2(\pi a/p),
 \qquad R_t=\sum_{a\ne0}\frac{m(a)}{\lambda_{ta}},\qquad
 Z=\sum_{a\ne0}\sqrt{m(a)} .
~~~

The [quadratic weight (6)](the-quadratic-fourier-weight-and-the-abel-limit-on-the-prime-cycle.md#the-abel-average-before-the-limit)
is $`R=R_1`$ when $m$ is the difference law off zero. Changing $1$ to $t$
dilates the numerator in the sine. This gives exactly the Galois
conjugates with multiplicity under the $p-1$ embeddings of
$\mathbb Q(\zeta)$. Write $`\Pr_t`$ and $`\mathbb E_t`$ for the uniform law
on $`\mathbb F_p^\times`$.

## The logarithm of the norm

Suppose $U\to\infty$ and $\ln U=o(\ln p)$. Put

~~~math
 L=\ln(2U),\qquad
 E=\sqrt{L\ln(2L)}+\frac{L^2}{\ln p}=o(L).
~~~

Then, uniformly in the weights,

~~~math
 \boxed{\displaystyle
  \frac{\ln N_{\mathbb Q(\zeta)/\mathbb Q}(R)}{p-1}
    =2\ln Z+O(E),\qquad
  \mathbb E_t|\ln R_t-2\ln Z|\ll E .}                                \tag{1}
~~~

More precisely, for $u\ge0$,

~~~math
 \begin{aligned}
 \Pr_t(R_t\ge Z^2 e^u)&\ll e^{-u/2},
 \\ \Pr_t(R_t\le Z^2 e^{-u})&\ll e^{CE-u/2}.
 \end{aligned}                                                       \tag{2}
~~~

In particular all but a proportion $O(e^{-E})$ of the embeddings have
$`\ln R_t=2\ln Z+O(E)`$. This uses no exceptional set of primes.

There is also a two-sided estimate throughout the upper tail. For $r>0$
put $`Z_r=\sum_{a:m(a)\ge r/p^2}\sqrt{m(a)}`$. With an absolute $c>0$,

~~~math
 \begin{aligned}
 \Pr_t(R_t\ge r)&\ll\min(1,Z_r/\sqrt r),
 \\ \Pr_t(R_t\ge c r)&\gg e^{-CE}\min(1,Z_r/\sqrt r).
 \end{aligned}                                                       \tag{3}
~~~

This keeps the truncation at the scale of a single residue. For instance,
if $m(a)=1/U$ on an arbitrary set of $U$ nonzero residues, the expression
on the right is $\min(1,\sqrt{U/r})$ before the exponential loss, for
$`0<r\le p^2/U`$.

## How many rational ratios can occur in a small set?

We prove the estimate needed for the lower tail. Let
$`A\subseteq\mathbb F_p^\times`$ have size $1\le N\le U$. For $a,b\in A$ write

~~~math
 H(a,b)=\min\{\max(|i|,|j|):(i,j)\in\mathbb Z^2\setminus\{(0,0)\},
                                \quad ib=ja\bmod p\}.
~~~

Then

~~~math
                  \sum_{a,b\in A}\frac1{H(a,b)}
                        \le N\exp(CE).                              \tag{4}
~~~

For a positive integer $M\le 2U$, count solutions of $ib=ja$ with
$1\le i,j\le M$. For every integer $k\ge2$ with $`(2U)^k<p`$,
multiplicative character orthogonality and Hölder bound this count by

~~~math
 \begin{aligned}
 \mathbb E_\chi\left|\sum_{a\in A}\chi(a)\right|^2
               \left|\sum_{i\le M}\chi(i)\right|^2
 &\le
 \left(\mathbb E_\chi\left|\sum_{a\in A}\chi(a)\right|^{2k/(k-1)}
              \right)^{1-1/k}
 \left(\mathbb E_\chi\left|\sum_{i\le M}\chi(i)\right|^{2k}
              \right)^{1/k}
 \\ &\le N^{1+1/k}\,M(1+k\ln M)^k .
 \end{aligned}                                                       \tag{5}
~~~

Here $\chi$ runs over all multiplicative characters including the
principal one. For the first factor use the second moment $N$ and the
trivial bound $N$ for the absolute value. In the moment of order $2k$, the two products are below $p$, so a congruence is an equality of
integers. If $`d_j(v)`$ counts ordered factorizations into $j$ positive
factors then the moment is at most

~~~math
 \sum_{v\le M^k}d_k(v)^2
   \le\sum_{v\le M^k}d_{k^2}(v)
   \le M^k(1+k\ln M)^{k^2-1}.
~~~

Indeed, for each prime a pair of distributions of its exponent into $k$
parts can be realized as the row and column sums of a nonnegative
integer $k$ by $k$ matrix. Filling rows successively gives such a matrix
and distinct margins give distinct matrices. The last bound follows by
summing over all but the last factor.

The same upper bound in (5) holds with a minus sign in the congruence
by taking absolute values in the character average. For $H(a,b)\le M$
neither coordinate can vanish. Thus (5) up to a factor two bounds the
number of such pairs. Sum over dyadic $M$ up to the first power of two
at least $N$, paying $2/M$ on each layer. The pairs with $H>N$ cost
at most $N$ directly. This gives an upper bound of

~~~math
              N+C L N^{1+1/k}(1+kL)^k .
~~~

Take $k=\lfloor\min(\sqrt{L/\ln(2L)},(\ln p)/(2L))\rfloor$, eventually
at least two. Then $L/k\ll E$ and $k\ln(1+kL)\ll E$, proving (4).

## Hitting an interval by dilation

For integers $1\le K\le p-1$ define
$`X_t=\#\{a\in A:ta\bmod p\in[1,K]\}`$. We have

~~~math
        \mathbb E_t X_t=\frac{NK}{p-1}=\rho,\qquad
        \mathop{\mathrm{Var}}_t X_t\le \rho\exp(CE).                    \tag{6}
~~~

To check the second moment, fix $a,b\in A$. The number of $t$ for which
both hits occur is at most

~~~math
                        \frac{K^2}{p}+O\left(\frac K{H(a,b)}\right).
                                                                         \tag{7}
~~~

Indeed it is the number of points of the lattice $ib=ja\bmod p$ in
$(0,K]^2$. Its covolume is $p$. If $`K<H=H(a,b)`$ the count is zero.
Otherwise a vector attaining $H$ has Euclidean length $l$ between $H$
and $\sqrt2 H$ and is primitive in this lattice by minimality. Also
$H\le\lfloor\sqrt p\rfloor$ by applying the pigeonhole principle to
$ib-ja$ on $`\{0,\ldots,\lfloor\sqrt p\rfloor\}^2`$.

Complete the vector to a lattice basis. The lines of lattice points in
its direction have spacing $p/l$ and the points on each line have
spacing $l$. There are $O(1+Kl/p)$ lines meeting the square. On each the
count differs from the section length divided by $l$ by at most one.
The section length as a function of the perpendicular coordinate has
total variation $O(K)$ since it first increases and then decreases,
allowing jumps at the ends. Its integral is $K^2$. Summing sections at
spacing $p/l$ thus gives $(l/p)K^2+O(K)$ by bounding the quadrature error
on each subinterval by its oscillation. The total count differs from
$K^2/p$ by $O(1+Kl/p+K/l)=O(K/H)$, as claimed.

Sum (7) over pairs and divide by $p-1$. The main term
$N^2K^2/(p(p-1))$ is at most $\rho^2$. Estimate (4) bounds the rest and
proves (6). Consequently

~~~math
 \Pr_t(X_t>0)\ge\frac{\rho}{\rho+\exp(CE)},\qquad
 \Pr_t(X_t=0)\le\frac{\exp(CE)}{\rho}.                               \tag{8}
~~~

The first bound follows by Cauchy and the second also follows by
Chebyshev. In particular the interval may be much longer than the
intervals in (5). Only the heights of short ratios required a restriction
on products modulo $p$.

## From the hits to the norm

For a fixed $a$, use $`\lambda_{ta}\ge16\|ta\|_p^2/p^2`$, where
$`\|\cdot\|_p`$ is the least absolute residue. This gives

~~~math
 \Pr_t\left(\frac{m(a)}{\lambda_{ta}}\ge v\right)
       \ll\sqrt{m(a)/v},\qquad
 \mathbb E_t\min\left(r,\frac{m(a)}{\lambda_{ta}}\right)
       \ll\sqrt{r m(a)} .
~~~

The second bound integrates the first. The total contribution from
$`m(a)<r/p^2`$ is always below $r/2$, since

~~~math
                   \sum_{a\ne0}\lambda_{ta}^{-1}
                      \le \frac{p^2}{8}\sum_{j\ge1}j^{-2}
                      <\frac{p^2}{2}.
~~~

Thus on $`R_t\ge r`$ the remaining terms, even truncated individually at
$r$, sum to at least $r/2$. This proves the upper bound in (3), hence
also the upper tail in (2).

For the reverse estimate suppose $`Z_r>0`$. Among the weights at least
$r/p^2$, let $`M_*`$ be the largest. Discard weights below $`M_*/U^4`$,
losing at most $`\sqrt{M_*}/U\le Z_r/U`$. Divide the rest into $O(L)$
dyadic ranges. There is a nonempty set $A$ of size $N$, with smallest
weight $`m_0`$, such that

~~~math
           m_0\ge r/p^2,\qquad N\sqrt{m_0}\gg Z_r/L .
~~~

Use $`K=\min(p-1,\lfloor p\sqrt{m_0/r}\rfloor)`$. A hit gives
$`R_t\ge m_0p^2/(4\pi^2K^2)\ge r/(4\pi^2)`$. If $K=p-1$ all dilations
hit. Otherwise $`\rho\gg Z_r/(L\sqrt r)`$. The first inequality in (8)
proves the lower bound in (3) with $c=1/(4\pi^2)$.

To obtain the lower tail in (2) take $r=8\pi^2 Z^2 e^{-u}$. Since

~~~math
               Z-Z_r\le U\sqrt r/p=o(Z),
~~~

the same argument and the second inequality in (8) give
$`\Pr_t(R_t\le Z^2 e^{-u})\ll e^{CE-u/2}`$. Integrate the two tails in
(2), using the trivial bound one up to $u=2CE$, to prove (1).

## What the conjugates retain

For a symmetric weight $m(a)=m(-a)$ the labelled table $`(R_t)_{t\ne0}`$
determines the entire weight. Indeed

~~~math
             R_{1/a}=2\lambda_1^{-1}m(a)
                         +\sum_{b\ne0,\pm a}m(b)/\lambda_{b/a}.
~~~

The leading coefficient strictly exceeds the sum of the other
coefficients. To see this, the [Fourier identity used in (6)](the-quadratic-fourier-weight-and-the-abel-limit-on-the-prime-cycle.md#the-abel-average-before-the-limit)
at zero gives $`\sum_{b\ne0}\lambda_b^{-1}=(p^2-1)/12`$, whereas
$`4\lambda_1^{-1}\ge p^2/\pi^2>(p^2-1)/12`$. Applying this comparison at
a largest absolute discrepancy proves uniqueness. Consequently
$`\sigma_t(R)=R`$ holds precisely when $m(ta)=m(a)$ for all $a$. The
stabilizer therefore has order at most $U$, by its free action on each
nonzero residue, so $[\mathbb Q(R):\mathbb Q]\ge(p-1)/U$.

The trace and the comparison at a small numerator dilation $j\ge1$ with
$p\nmid j$ take the forms

~~~math
 \sum_{t\ne0}R_t=\frac{p^2-1}{12}\sum_{a\ne0}m(a),\qquad
                       j^2 R_{jt}\ge R_t .
~~~

The inequality follows from $`|\sin(jv)|\le j|\sin v|`$. The trace only
uses the total weight. Formula (1) recovers the sum of its square
roots to logarithmic error $O(E)$.

## Ordinary binary sums

Let $p$ have $n$ bits and $x$ have order at least $n$. Write
$`Y=\sum_{i<n}\{0,x^i\}`$, $`S=\ln|Y|`$, $s=S/n$ and $T=\ln(1/s)$. Take
$s\to0$. For the difference of two independent fair binary words,
divided by $2n$ as in the quadratic weight, $P=m(0)$ and $`B_2=-\ln P`$.
We omit zero as above when summing square roots. We have

~~~math
              \ln U=S+O(S(\ln T)/T),\qquad
              B_2+2\ln(1-P)\le 2\ln Z\le\ln U .                    \tag{9}
~~~

Indeed $`U+1=|Y-Y|=|Y+Y|`$ by complementing bits. Use the
[ordinary sumset estimate (1) and (3)](../2026-12-21/ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#the-threshold-for-counting-the-whole-support)
for two copies. The remaining inequalities follow from $m(a)\le P$
by Cauchy and $Z^2\le U(1-P)$. Thus (1) applies at every prime in this
regime, with error
$O(\sqrt{S\ln(2S)}+S^2/n)=o(S)$ since $`|Y|\ge n+1`$.

There is a second choice that measures the ordinary **support** directly.
Give each distinct value in $Y$ equal mass, again allowing the common
scaling by $1/(2n)$, and write $\widetilde R$ for the resulting weight.
Then $P=e^{-S}$ for this choice. Formula (9) and the norm estimate give

~~~math
 \boxed{\displaystyle
 \frac{1}{p-1}\ln N_{\mathbb Q(\zeta)/\mathbb Q}(\widetilde R)
    = S+O\left(S\frac{\ln T}{T}+\sqrt{S\ln(2S)}+\frac{S^2}{n}\right).} \tag{10}
~~~

In fact every conjugate of $\widetilde R$ is $\gg e^S$. Order the
$`|Y|`$ dilated points on the circle and use just the pairs of circular
neighbors in one direction. Their fractional spacings $`g_i`$ sum to
one, so their contribution is at least
$`\sum_i g_i^{-2}/(4\pi^2|Y|^2)\ge |Y|/(4\pi^2)`$ by Jensen.

For the fair binary law $\mu$ on the readings there is a related
pointwise estimate in terms of the Rényi entropy of order $2/3$,

~~~math
          \ln R_t\ge 3\ln\sum_{y\in Y}\mu(y)^{2/3}
                          -2\ln(1+S)-O(1) \qquad(t\ne0).            \tag{11}
~~~

Indeed $\max\mu\le1/2$ by conditioning on all but one bit. Thus
$`R_t\ge(1-P)/4\ge1/8`$. Masses below $`|Y|^{-3}`$ contribute at most one
to the sum of the two-thirds powers. Group the remaining masses by
dyadic interval, using $O(1+S)$ intervals. All singleton classes
together contribute $O(1)$ by geometric summation. In a class $A$
of size at least two with least mass $w$, the preceding circular
spacing argument gives a contribution to $`R_t`$ of at least
$`w^2|A|^3/(4\pi^2)\gg(\sum_{y\in A}\mu(y)^{2/3})^3`$. These contributions
use disjoint pairs. Summing and applying Hölder proves (11).

The fair word law can have unequal masses on its support. Its norm in
(1) retains the actual square-root sum in (9). These results give no
fixed positive lower bound on $S/n$ and do not replace a typical
conjugate by a prescribed one in (2).
