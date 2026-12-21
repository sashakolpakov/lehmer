# Choosing a small integer base for a scalar norm

Let $\alpha$ be a nontorsion algebraic unit with minimal polynomial $P$ of degree $d$ and conjugates $\alpha_1,\ldots,\alpha_d$. Assume no quotient of two distinct conjugates is a root of unity. Put

~~~math
 H=\ln M(P),\qquad e=\#\{i:|\alpha_i|>1\},\qquad
 R_r(a)=\left|\prod_{i=1}^d(\alpha_i^r-a)\right|.
~~~

Allowing the right side in the [scalar congruences](../2026-12-14/one-odd-cyclic-modulus-preserving-every-binary-equality.md#why-the-scalar-modulus-retains-the-norm) to vary gives a quantitative estimate at **every sufficiently large integer exponent** $r$. We use only elementary bounds for the exceptional rational primes.

## Scalar modulus at every exponent

Fix $C\ge 100d(1+(d-1)H)$ and set $A=Cr/\ln r$. For every sufficiently large $r$ depending on $P,C$, at least half of the even integers $a$ in $[A,2A]$ admit an odd divisor $q>1$ of $R_r(a)$ and a unit $x\bmod q$ with

~~~math
 P(x)\equiv0\pmod q,\qquad x^r\equiv a\pmod q,\qquad
 0\le\ln R_r(a)-\ln q\ll_P(\ln r)^{1-1/d}.                         \tag{1}
~~~

Consequently

~~~math
 \ln q=rH+(d-e)\ln a+O_P\big((\ln r)^{1-1/d}\big).                 \tag{2}
~~~

Indeed, the expanding factors of the norm contribute $rH+o(1)$ to its logarithm, and each remaining factor contributes $\ln a+O(1/a)$. In particular the estimate retains the full coefficient of $\ln a$.

If the number of distinct prime factors of $r$ is bounded, one may take **$`q=R_r(a)`$** for a positive fraction of the even candidates by choosing $C$ sufficiently large in terms of $P$ and that bound. This includes primes, twice primes and powers of two. We give a more general sufficient condition below.

## Discarding prime powers

The integers

~~~math
 \Delta_j=\prod_{i\lt k}(\alpha_i^j-\alpha_k^j)^2,\qquad j\ge1,
~~~

are nonzero by hypothesis. Bounding each difference by twice the product of the two factors $\max(1,|\alpha_i|)^j$ and $\max(1,|\alpha_k|)^j$ gives

~~~math
 \ln|\Delta_j|\le d(d-1)\ln 2+2(d-1)jH.
~~~

Write $\omega(b)$ for the number of distinct prime divisors of a nonzero integer $b$. Counting the primes up to $\sqrt r$ trivially and charging at least $(\ln r)/2$ for every larger prime gives

~~~math
 \omega(\Delta_r)\le (4(d-1)H+o_P(1))\,r/\ln r.                    \tag{3}
~~~

For each odd rational prime $p$ fix a place of the splitting field over $p$ and normalize its valuation $v$ by $v(p)=1$. Write $z_i$ for the reductions of the conjugates in the residue field. They are all nonzero. Let $\mathcal E_r$ consist of the odd primes for which $z_i^r=z_k^r\in\mathbb F_p$ for two distinct indices. Every such prime divides $\Delta_r$.

For any even candidate $a$, the norm $R_r(a)$ is odd. Discard its entire $p$-part whenever two or more of the numbers $\alpha_i^r-a$ have positive valuation. This can occur only at primes in $\mathcal E_r$. At every retained prime divisor, the unique conjugate with positive valuation of $\alpha_i^r-a$ is fixed by the local Galois group, hence belongs to $\mathbb Z_p$. Its difference $\alpha_i^r-a$ has valuation $v_p(R_r(a))$ since all other terms have valuation zero. Reducing that conjugate supplies a scalar root at the full retained prime power. The Chinese remainder theorem gives both congruences for the product $q$ of the retained prime powers. The root is a unit since $P(0)=\pm1$.

## Averaging the loss without a valuation cutoff

Let $I$ be the progression of even integers in $[A,2A]$, of length $N\sim A/2$. For each $p\in\mathcal E_r$ and index $i$ remove from $I$ one point $`a_*`$ maximizing $`v(\alpha_i^r-a_*)`$ on the original progression. By (3) the number of removed points is at most $d\omega(\Delta_r)<N/4$ for large $r$.

For each other point $a$ the ultrametric inequality gives

~~~math
 v(\alpha_i^r-a)\le v_p(a-a_*).
~~~

If $`a_*`$ has $j$ predecessors, summing the right side over the original progression with this one point omitted gives

~~~math
 v_p\big(j!\,(N-1-j)!\big)\le\frac{N-1}{p-1},
~~~

since the step is two and $p$ is odd. Thus, writing $I'$ for all the survivors and $q(a)$ for the retained modulus,

~~~math
 \sum_{a\in I'}\ln\frac{R_r(a)}{q(a)}
 \le dN\sum_{p\in\mathcal E_r}\frac{\ln p}{p-1}.                    \tag{4}
~~~

At least $N/2$ points have loss at most four times the right side divided by $N$. It remains to bound the weighted prime sum. The resulting lower bound for $\ln q$ tends to infinity since $H>0$.

## Counting the exceptional primes

Each $p\in\mathcal E_r$ has a witness $s$ satisfying

~~~math
 s\mid r,\qquad p\mid\Delta_s,\qquad s\mid p^f-1
 \text{ for some }1\le f\le d,\qquad s\le d p^{d-1}.                \tag{5}
~~~

If both colliding residues are rational over $\mathbb F_p$, take the order of their ratio, allowing $s=1$. Otherwise take a nonrational one $z$ of degree $f\le d$. Its Frobenius conjugate $z^p$ is a different residue of another root of $P$, and the two have the same $`r`$th power because $z^r$ is rational. The order $s$ of $z^{p-1}$ divides $(p^f-1)/(p-1)$, proving (5).

Put $\theta=1/d$ and

~~~math
 U(r)=\sum_{s\mid r}(2d)^{\omega(s)}s^{-\theta},\qquad
 \delta=\min\{\theta,(1-\theta)/3\}>0.
~~~

For $Y\ge2$ we claim

~~~math
 \#\{p\in\mathcal E_r:p\le Y\}\ll_P U(r)Y^{1-\delta}.               \tag{6}
~~~

The witnesses $s\le Y^{1/3}$ account for at most $\sum_{s\le Y^{1/3}}\omega(\Delta_s)\ll_P Y^{2/3}$ primes. For each larger witness the congruences $p^f\equiv1\bmod s$ allow at most $d(2d)^{\omega(s)}$ classes. Indeed the unit group modulo an odd prime power is cyclic and modulo a power of two is cyclic or a product of a cyclic group with a group of order two. Each $f$ thus allows at most $2f$ classes per prime power. Applying the Chinese remainder theorem and summing over $f$ gives the stated bound, including the case $s=1$.

In the range $Y^{1/3}<s\le dY^{d-1}$, the count per class is at most

~~~math
 \frac Ys+1
 \le s^{-\theta}\big(Y^{1-(1-\theta)/3}+d^\theta Y^{(d-1)\theta}\big).
~~~

Summing over $s\mid r$ proves (6). The divisor weight satisfies

~~~math
 \ln U(r)\le\sum_{p\mid r}\frac{2d}{p^\theta-1}
 \ll_d(\ln(2r))^{1-\theta},                                        \tag{7}
~~~

by the Euler product, since the $`j`$th distinct prime divisor is at least $j+1$ and $\omega(r)\le\log_2 r$.

Choose $Y_0=\max(2,U(r)^{2/\delta})$. On every dyadic interval $(Y,2Y]$ above $Y_0$, (6) bounds the contribution to the sum in (4) by $O_P(Y^{-\delta/2}\ln(2Y))$. The total of these bounds is $O_P(1)$. Below $Y_0$, use

~~~math
 \sum_{p\le Y_0}\frac{\ln p}{p-1}
 \le\frac4{Y_0}\sum_{p\le Y_0}\left\lfloor\frac{Y_0}{p}\right\rfloor\ln p
 \le\frac4{Y_0}\ln(\lfloor Y_0\rfloor !)\le4\ln Y_0 .
~~~

Together with (7) this gives (1) via (4).

## Retaining the entire norm

Fix any $B\ge1$ and restrict to exponents with $U(r)\le B$. This includes all $r$ with a fixed bound on $\omega(r)$ by the first inequality in (7), taking $B$ sufficiently large. By (6) and dyadic summation, choose a fixed $Z=Z(P,B)$ so that

~~~math
 d\sum_{\substack{p\in\mathcal E_r\\p>Z}}\frac1p<\frac14
~~~

uniformly on this family. Put $D=2\prod_{2<p\le Z}p$, the product running over primes. Restrict to multiples of $D$ in $[A,2A]$. Their number is $N_D\sim A/D$, and none of the primes up to $Z$ divides their norm since all conjugates are units.

Each $p\in\mathcal E_r$ above $Z$ excludes at most $d(N_D/p+1)$ candidates by avoiding all rational residues $z_i^r$ modulo $p$. In total this costs at most

~~~math
 N_D/4+d\omega(\Delta_r)\lt N_D/2
~~~

for all sufficiently large $r$ once $C$ is large enough in terms of $P,B$, by (3). Every remaining candidate retains the entire norm. This is a positive fraction of the original even progression.

The condition $U(r)\le B$ can cover a set of exponents of lower density arbitrarily close to one. Indeed

~~~math
 \frac1X\sum_{1\le r\le X}U(r)
 \le\sum_{s\ge1}\frac{(2d)^{\omega(s)}}{s^{1+\theta}}
 =\prod_p\left(1+\frac{2d}{p^{1+\theta}-1}\right)<\infty.
~~~

Markov's inequality now suffices. The dependence of $C$ on the chosen bound $B$ stays fixed as $r$ varies.
