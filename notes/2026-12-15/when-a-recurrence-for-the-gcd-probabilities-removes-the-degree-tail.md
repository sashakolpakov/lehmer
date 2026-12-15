# When a recurrence for the gcd probabilities removes the degree tail

Let $G_n$ be the rational probability in the [integer gcd experiment](the-exponential-rate-of-a-large-gcd-of-random-digit-words.md), extended by zeros below $n=8$. Two estimates there will be used. The radius of $F(z)=\sum_n G_nz^n$ is $`\exp H_*`$, where $`H_*`$ is the infimum of the positive logarithmic Mahler measures of algebraic units. Also, for every fixed $0<\beta<1$, one has $G_n\le\exp(-n^\beta)$ for all sufficiently large $n$.

**Finite certificate.** Suppose one derives a nonzero linear differential equation for $F$ with polynomial coefficients in $\mathbb Q[z]$. Then the infimum is positive and its exponential is a positive real root of the leading coefficient. If $r$ is the least real root of that coefficient strictly above one, then every admissible polynomial $P$, in every degree $d$, satisfies

~~~math
          \frac{\Delta_{d^2}(P)}{\Delta_{d^2-1}(P)}\ge r^2>1 .
~~~

Thus a certified equation would leave just a real polynomial root-isolation problem. A proved polynomial-coefficient linear recurrence for $G_n$ holding past a specified finite index would give such an equation by summing it and annihilating the polynomial contribution from the initial terms. Wilf–Zeilberger certificates give one way to prove recurrences when a suitable summand and its boundary terms are available. Finding an equation or a suitable majorant for this particular count remains open. [Method of Wilf and Zeilberger](https://arxiv.org/abs/math/9207218) · [Gram determinant lower bound](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## Why a singularity of the equation at one is allowed

More generally, let $a_n\ge0$ satisfy $a_n=O_\beta(\exp(-n^\beta))$ for every $0<\beta<1$. Suppose its generating function satisfies a nonzero linear differential equation with polynomial coefficients. We prove its radius is strictly greater than one. In particular, the same method applies if such a sequence eventually majorizes $G_n$.

Form the binomial moments $b_k=\sum_{n\ge k}\binom nk a_n$. For every $\delta>0$ there are constants $C,A$ with

~~~math
                      b_k\le C A^k(k!)^\delta .
~~~

Indeed choose $\beta$ with $1/\beta-1\le\delta$. Bound $\binom nk$ by $n^k/k!$, and take the supremum of $x^k\exp(-x^\beta/2)$ over $x\ge0$. For $k\ge1$ it is $(2k/(e\beta))^{k/\beta}$. The remaining sum of $\exp(-n^\beta/2)$ converges.

All derivatives exist from the left at one. Differentiating the equation and taking radial limits gives a formal differential equation in $t=z-1$ for $\sum_k b_k t^k$. Equating coefficients yields a recurrence $\sum_{j=0}^s Q_j(k)b_{k+j}=0$ for all large $k$, with polynomial coefficients, at least one nonzero. Indeed each monomial $t^a(d/dt)^b$ acts on index $k$ by a shift and a falling factorial polynomial. Within a given shift, the nonzero terms of highest derivative order have a unique highest degree.

Let $j_0$ be the largest index at which $Q_j$ has maximum degree. For all large $k$ the ratios $|Q_j(k)/Q_{j_0}(k)|$ are bounded by $C$ for $j<j_0$ and by $C/k$ for $j>j_0$, taking a common integer $C\ge1$. Choose $K>1$ so that $C\sum_{j<j_0}K^{j-j_0}<1/2$ and put $v_i=b_i/K^i$. If this sequence is unbounded it takes positive running records at arbitrarily large $i=k+j_0$. At a record all the earlier terms in the recurrence account for at most $v_i/2$. If $w=s-j_0=0$ this is impossible. Otherwise, with $C'=2C\sum_{j>j_0}K^{j-j_0}$, some position in the next $w$ indices has value at least $kv_i/C'$. Take the largest value up to that position. This is a new record when $k>C'$.

Iteration from a sufficiently late record gives, after $h$ steps, a record at index at most $i+wh$ of size at least $v_i h!/(C')^h$. This contradicts the moment bound with $0<\delta<1/w$, by Stirling's formula. Thus $b_k=O(K^k)$. For $0<t<1/K$ positivity permits summing the binomial expansion in either order, giving

~~~math
                 \sum_n a_n(1+t)^n=\sum_{k\ge0} b_kt^k<\infty .
~~~

For the actual $F$, the radius is finite since the golden ratio is a nontorsion unit. A finite positive radius for a series with nonnegative coefficients is a singularity at the positive radius by Pringsheim's theorem. At any ordinary point every solution of a linear differential equation with analytic coefficients extends locally. Hence the positive radius is among the finitely many real roots claimed. The root-isolation bound only uses the equation. The constants hidden in the decay estimate need never be computed. [Pringsheim's theorem, Flajolet and Sedgewick, Theorem IV.6](https://ac.cs.princeton.edu/home/AC.pdf)

## What finite data can distinguish

Keep the actual $G_n$ through any prescribed index. Beyond it, either of the positive dyadic tails

~~~math
              a_n=2^{-n},\qquad
              a_n'=2^{-\lceil n/\log_2(2+\log_2 n)\rceil}
~~~

obeys the same denominator divisibility as $G_n$ and even its quantitative upper bound from the gcd experiment. Indeed $\ln\ln n=o((\ln\ln n/\ln\ln\ln n)^3)$. Their radii are respectively two and one by the root test. In particular an arbitrarily long exact prefix, even supplemented by the proved tail bound and all the derivative bounds at one, is compatible with both answers. A recurrence certified from the experiment would contribute information about every later coefficient.
