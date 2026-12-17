# Lifting several sparse-window collisions beyond the square-root range

Three simultaneous lags can be tested through $`p^{3/5-\epsilon}`$ for almost every choice of the lag triple. With $`s`$ lags the exponent is $`s/(s+2)-\epsilon`$. The test for a specified tuple uses the sizes of independent integer relations among its lags. The signed sums in the collisions may all be chosen after seeing the prime, multiplier and tuple.

Let $`p`$ be prime, $`n=\lceil\log_2 p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Let $`Y_n(x)`$ count the distinct subset sums of $`1,x,\ldots,x^{n-1}`$. A packet is a polynomial of degree at most $`L`$ with coefficients in $`\{-1,0,1\}`$, nonzero constant coefficient, and at most $`w`$ nonzero coefficients. A positive lag $`m_i`$ is realized if two packets satisfy

~~~math
             x^{m_i}=B_i(x)/C_i(x),\qquad B_i(x)C_i(x)\ne0.
~~~

For $`\mathbf m=(m_1,\ldots,m_s)`$, let $`\lambda_j(\mathbf m)`$ be the least $`T`$ for which the following lattice contains $`j`$ linearly independent vectors with all coordinates at most $`T`$ in absolute value:

~~~math
 \Lambda_{\mathbf m}=\{(a_1,\ldots,a_s,d)\in\mathbb Z^{s+1}:
                              d=\textstyle\sum_i a_i m_i\}.
~~~

**Theorem.** Fix integers $`w,s\ge2`$, a constant $`C>0`$, and $`0<\tau<1/(s+2)`$. There is a set of primes of relative natural density one on which the following holds at all sufficiently large primes, simultaneously for every eligible $`x`$, every $`1\le L\le C\ln p`$, and every positive integer tuple $`\mathbf m`$. Let $`\theta>1`$ be the real root of $`T^3-T-1`$, and let $`A(w)`$ be the constant in the [characteristic-zero spacing theorem](the-common-spacing-of-collisions-between-short-signed-sums.md). If all $`s`$ lags are realized and

~~~math
 \lambda_s(\mathbf m)\le p^\tau,\qquad
 \max_i m_i\ge A(w)L,\qquad
 \frac{\max_i m_i}{\gcd(m_1,\ldots,m_s)}>
                  \frac{\ln w}{2\ln\theta},
~~~

then $`Y_n(x)\ge2^{2n/5}`$.

## One sieve for all short combinations

Work on a dyad $`X<p<2X`$ with $`X`$ a power of two. On a density-one set of primes, every eligible mark with $`Y_n(x)<2^{2n/5}`$ comes from a reciprocal nontorsion algebraic unit $`\alpha`$ of degree $`d_\alpha\le n`$ and bounded log Mahler measure $`H`$. Its minimal polynomial belongs to a common list of size $`X^{o(1)}`$ for the dyad. At a prime of $`\mathbb Q(\alpha)`$ above $`p`$, its reduction is $`x`$. The catalogue theorem applies at the larger cutoff $`2^{s_{\rm nr}n}`$, with $`s_{\rm nr}\ge0.40361289>2/5`$. [Reciprocal source, dyadic catalogue and cutoff](../2026-12-16/long-dilations-of-differences-of-symmetric-binary-blocks.md#source-and-size-of-a-difference-set)

Put $`T=\lceil(2X)^\tau\rceil`$. Take every integer vector $`(a,d)`$ with maximum norm at most $`T`$, and all $`2s`$ packets of degree at most $`C\ln(2X)`$. Write $`v_+=\max(v,0)`$ and $`v_-=\max(-v,0)`$. The polynomial testing the relation between a $`d`$th power and the indicated packet ratios is

~~~math
 G(Z)=Z^{d_+}\prod_i C_i(Z)^{(a_i)_+} B_i(Z)^{(a_i)_-}
       -Z^{d_-}\prod_i B_i(Z)^{(a_i)_+} C_i(Z)^{(a_i)_-}.
~~~

Its degree is at most $`T(1+sC\ln(2X))`$ and its coefficient one-norm is at most $`2w^{sT}`$. For each catalogue polynomial choose a root $`\alpha`$. If $`G(\alpha)\ne0`$, exclude the prime divisors in the dyad of its absolute norm. Multiplying bounds over the conjugates gives

~~~math
 \ln |N(G(\alpha))|\le d_\alpha\ln(2w^{sT})+
                              HT(1+sC\ln(2X))\ll_{C,s,w}T\ln X.
~~~

Each packet has $`O_w((1+C\ln(2X))^{w-1})`$ choices, since its constant coefficient is nonzero. There are $`O_s(T^{s+1})`$ test vectors. Including the catalogue and all packet choices, the sum of $`\ln p`$ over the exclusions is at most $`T^{s+2}X^{o(1)}=o(X)`$. This removes a set of relative prime density zero. At a remaining marked source every tested identity with nonzero packet evaluations modulo its prime lifts. Nonzero reduction also makes the native numerator and denominator nonzero.

Choose $`s`$ independent lattice vectors with coordinate bounds $`p^\tau`$. The projection $`(a,d)\mapsto a`$ is injective on their span. For each of these $`s`$ independent rows $`a`$, the lifted identity and $`d=\sum_i a_i m_i`$ give

~~~math
    \prod_i\beta_i^{a_i}=1,\qquad
    \beta_i=\frac{B_i(\alpha)}{C_i(\alpha)\alpha^{m_i}}.
~~~

The adjugate of the square row matrix shows each $`\beta_i`$ is a root of unity. It reduces to one at the marked prime. A root of unity of order prime to $`p`$ that reduces to one must be one, by the geometric sum for that order. Any nontrivial $`p`$-power component would put a primitive $`p`$th root of unity in $`\mathbb Q(\alpha)`$, whose degree is at most $`n<p-1`$ for large $`p`$. Thus all individual lag identities hold at $`\alpha`$.

For the longest lag $`m`$, the projective height of its packet pair gives $`m h(\alpha)\le Lh(\alpha)+\ln w`$, where $`h(\alpha)=H/d_\alpha`$. Both evaluations are integral, and the two absolute values at each archimedean embedding are at most $`w\max(1,|\alpha|)^L`$ at that conjugate. Thus $`Lh(\alpha)\le\ln w/(A(w)-1)`$. The characteristic-zero theorem for these exact identities at the same reciprocal unit gives $`\max m_i/\gcd(m_1,\ldots,m_s)\le\ln w/(2\ln\theta)`$, proving the assertion.

## Lags formed by successive integer multiples

Fix $`0<\eta<1/2`$. There is a density-one set of primes on which a specified chain can reach beyond the preceding range. Start at $`1\le m_1\le p^\eta`$ and use $`m_i=q_i m_{i-1}`$ with integers $`1\le q_i\le p^\eta`$. If all its lags are realized, $`m_s\ge A(w)L`$ and

~~~math
                     \prod_{i=2}^s q_i>\frac{\ln w}{2\ln\theta},
~~~

then $`Y_n(x)\ge2^{2n/5}`$. The same prime set works for all finite chain lengths. Already for two lags the larger one can be as large as $`\lfloor p^\eta\rfloor^2`$.

Indeed, on the dyad it suffices to test $`Z^t=U_1(Z)`$ and $`U_2(Z)=U_1(Z)^t`$ for all packet ratios $`U_i=B_i/C_i`$ and $`1\le t\le(2X)^\eta`$. The second equality clears to $`B_2 C_1^t-C_2 B_1^t=0`$. Both tests have log norm $`O_{C,w}((t+1)\ln X)`$ at each catalogue root when nonzero. Enumerating all four packets takes $`X^{o(1)}`$ choices. Summing over $`t`$ costs $`X^{2\eta+o(1)}=o(X)`$. Thus every starting identity and every successive powering identity holds at the same native source of a slow mark. Induction gives $`\alpha^{m_i}=U_i(\alpha)`$ for all $`i`$. The gcd of the lags is $`m_1`$, so the characteristic-zero spacing bound gives the result.

## How many tuples have sufficiently short relations

For every sufficiently large integer $`M`$, all but $`O_s(M^s/(\ln M)^s)`$ tuples in $`[1,M]^s`$ satisfy

~~~math
             \lambda_s(\mathbf m)\ll_s M^{1/s}(\ln M)^{s-1}.
~~~

Set $`V=M^{1/s}/\ln M`$. A nonzero lattice vector with maximum norm at most $`V`$ requires $`a\ne0`$ and $`|a\cdot\mathbf m|\le V`$. If $`\|a\|_\infty=h`$, fixing all but one lag at a coordinate with $`|a_i|=h`$ leaves at most $`1+2V/h`$ choices there. There are $`O_s(h^{s-1})`$ such vectors $`a`$. Summing for $`1\le h\le V`$ costs $`O_s(M^{s-1}V^s)`$ tuples. Off this set $`\lambda_1>V`$. The basis $`(e_i,m_i)`$ gives lattice covolume $`\sqrt{1+\sum_i m_i^2}`$. In its $`s`$-dimensional real span the unit maximum-norm ball contains the Euclidean unit ball. Minkowski's second theorem therefore gives $`\prod_j\lambda_j\ll_s M`$, yielding the last-minimum bound.

Fix $`0<\mu<s/(s+2)`$ and take $`M=\lfloor p^\mu\rfloor`$. Choose $`\mu/s<\tau<1/(s+2)`$. The displayed bound is below $`p^\tau`$ for large $`p`$. Only $`O_{C,w,s}((\ln p)^s)`$ tuples have $`\max m_i<A(w)C\ln p`$. Only $`O_{w,s}(M)`$ can satisfy the gcd bound, since dividing by their gcd leaves each entry in one fixed finite set. Consequently outside a proportion $`O_{C,w,s,\mu}((\ln M)^{-s})`$ of the lag tuples, simultaneous realization forces the stated exponential growth at every eligible multiplier of each retained prime. Establishing the uniform exponent for unrestricted multipliers still requires forcing such collisions or another source of growth.
