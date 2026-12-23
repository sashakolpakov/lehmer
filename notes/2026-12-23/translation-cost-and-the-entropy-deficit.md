# Translation cost and the entropy deficit

## Bounds for one or more independent copies

Let $\alpha$ be a nontorsion algebraic unit and $H=\ln M(\alpha)$. Take $k\ge1$ independent binary words with fair independent bits. Add all their readings to obtain

~~~math
   Y_{k,n}=\sum_{i=0}^{n-1}\sum_{\ell=1}^k
                     B_{i,\ell}\alpha^i,\qquad
   I_{k,n}=-\ln\Pr(Y_{k,n}=y)\big|_{y=Y_{k,n}} .
~~~

Use nats and put

~~~math
  h_k=\lim_n\mathbb E I_{k,n}/n,\qquad
  \delta_k=H-h_k,\qquad
  v_k=\lim_n\mathop{\mathrm{Var}}(I_{k,n})/n .
~~~

The normalization is per position. For an independent extra fair bit $B$ define

~~~math
  J_k^+=\lim_n\frac1n\sum_{i=0}^{n-1}
                  \mathsf I(B; Y_{k,n}+B\alpha^i),\qquad
  U_k=\lim_n\frac1n\sum_{i=0}^{n-1}
                  \mathsf I(B_{i,1};Y_{k,n}).
~~~

These are respectively the cost of adding a bit and the entropy lost on deleting one bit deep inside a long word. In particular $`J_k^+`$ is the limiting Jensen–Shannon divergence between a centered reading law and its translate by one. There is no assumption on the number of conjugates on the unit circle.

**Theorem.** For every pair of integers $r\ge1$ and $j\ge0$,

~~~math
   0\le\delta_k\le
       \frac jr J_k^+
       +\frac{2}{r(\exp(\pi^2(kr+j)e^{-2rH})-1)}.                    \tag{1}
~~~

Moreover $`J_k^+\le U_k`$ and

~~~math
  \boxed{\displaystyle
    \binom{k}{2}\frac{U_k^2}{4(\ln2)^2}\le v_k\le k U_k .}            \tag{2}
~~~

For $k\ge2$ this gives an explicit dimension-independent lower bound on the variance whenever $`\delta_k>0`$. Take any $r\ge1$ and

~~~math
   j=\max\left(1,\left\lceil
     \pi^{-2}e^{2rH}\ln(1+4/(r\delta_k))-kr
                           \right\rceil\right).
~~~

Then (1) gives $`J_k^+\ge r\delta_k/(2j)`$, so

~~~math
               v_k\ge\binom{k}{2}
                  \left(\frac{r\delta_k}{4j\ln2}\right)^2 .           \tag{3}
~~~

For example, $r=1$ and $H\le\ln2$ give $`J_k^+\gg\delta_k/\ln(2/\delta_k)`$ with an absolute constant. For small $H$ one can take $r$ nearest to $1/(2H)$, maximizing $`r e^{-2rH}`$ up to rounding. The bound is uniform in degree and applies also with any positive power in place of $\alpha$ using its own log measure. It requires a lower bound on the entropy deficit. For the original one-copy variance the lower bound in (2) is zero. We identify below a limitation on replacing duplicate bits by a short relation with distinct generators.

## A finite estimate at two equal generators

Consider a sum $Y$ of independent fair bits with generators in any abelian group. Suppose two bits have the same generator $a$. Write $`X_1,X_2`$ for the corresponding signs $`2B_i-1`$, $I$ for the random information of $Y$ and $u$ for the information supplied by $Y$ about either of these bits. Then

~~~math
       \boxed{\displaystyle
          \frac{u}{\ln2}\le 2\mathbb E[I X_1 X_2]\le8u .}            \tag{4}
~~~

Let $\nu$ be the law of the remaining sum translated by $a$ and put

~~~math
      (K\nu)(y)=\tfrac12(\nu(y-a)+\nu(y+a)),\qquad
      \mu=\tfrac12(\nu+K\nu).
~~~

The opposite signs give law $\nu$ and the equal signs law $K\nu$, so $\mu$ is the full law. Therefore

~~~math
      c=2\mathbb E[I X_1X_2]
                =\sum_y(\nu(y)-K\nu(y))\ln\mu(y).
~~~

Omit zero-mass terms. Put $`d_y=\nu(y-a)-\nu(y+a)`$. We will show

~~~math
          \sum_y\frac{d_y^2}{16\mu(y)}
                       \le c\le\sum_y\frac{d_y^2}{4\mu(y)}.           \tag{5}
~~~

Use $`\ln b=\int_0^\infty((1+t)^{-1}-(b+t)^{-1})\,dt`$ for $b>0$. At a given $y$ write $z=\nu(y)+t$, $l=\nu(y-a)+t$, $r'=\nu(y+a)+t$ and $m=(l+r')/2$. The integrand after cancelling the constant terms in the sum for $c$ is

~~~math
 \begin{aligned}
   \sum_y\frac{m-z}{(z+m)/2}
     &=4\sum_y\left(\frac12\left(\frac{z}{z+l}
                          +\frac{z}{z+r'}\right)-\frac{z}{z+m}\right)
     \\ &=\sum_y\frac{z\,d_y^2}{(z+l)(z+r')(z+m)} .
 \end{aligned}
~~~

The first equality uses the pairing $z/(z+l)+l/(l+z)=1$ across each edge. Even on an infinite group, subtracting $1/2$ from each fraction before summing gives finite support. The second equality is the exact Jensen gap. Now $z+m=2(\mu(y)+t)$. For the lower bound use $z\ge t$ and $`(z+l)(z+r')\le(z+m)^2`$. For the upper bound use $\max(z+l,z+r')\ge z+m$ and $\min(z+l,z+r')\ge z$. Integration of $`t/(8(\mu(y)+t)^3)`$ and $`1/(4(\mu(y)+t)^2)`$ gives (5).

The two conditional laws when one sign is disclosed have values $(\nu(y)+\nu(y\pm a))/2$. Their average is $\mu(y)$ and the absolute posterior bias of the sign at $y$ is $`|d_y|/(4\mu(y))`$. The function

~~~math
   \phi(b)=\tfrac12((1+b)\ln(1+b)+(1-b)\ln(1-b))
~~~

satisfies $`b^2/2\le\phi(b)\le(\ln2)b^2`$ on $[-1,1]$. Indeed its power series has nonnegative even coefficients starting with $1/2$ at degree two and summing to $\ln2$. Averaging $\phi$ of the posterior bias proves (4) by (5).

## Limits and the variance

The usual [native word proof](../2026-12-18/a-square-root-window-for-the-first-bit-at-reducing-primes.md#a-central-limit-theorem-for-the-native-word) works with the digits $0,\ldots,k$. In detail, the digit differences have absolute value at most $k$, so joining two consecutive blocks of total length $n$ has at most $`(2kn+1)^{\deg\alpha}`$ compatible pairs of totals at each sum. Indeed normalize the difference of the second blocks by shifting their positions to start at zero. At each embedding its magnitude is at most $kn$, using that block at nonexpanding embeddings and the first block divided by the shift power at expanding ones. The algebraic norm separates distinct values by at least one in the maximum embedding norm. Ball packing gives the count. Hence the conditional information of the pair given the sum has $`L^2`$ norm $`O_{\alpha,k}(\ln(2n))`$ by the tail bound from its finite support. Subadditivity gives the entropy limit. If $`\sigma_n`$ is the standard deviation of $`I_{k,n}`$, the triangle inequality gives

~~~math
      |\sigma_{a+b}-\sqrt{\sigma_a^2+\sigma_b^2}|
                   \ll_{\alpha,k}\ln(2(a+b)).
~~~

Thus $`2^{-j/2}\sigma_{2^j a}`$ has a limit for each $a$, by summing the errors at successive doubles. The squares of these limits are additive in $a$, hence equal $`a v_k`$, and $`\sigma_a=\sqrt{a v_k}+O_{\alpha,k}(\ln(2a))`$. Also $`h_k\le H`$ by the embedding count, since the radii in each embedding are at most $`kn\max(1,|\sigma\alpha|^n)`$.

Each average defining $`J_k^+,U_k`$ tends to the infimum of the corresponding information at position zero over all finite centered windows. This follows by shifting each site to zero and observing that extra independent summands decrease the information. For any fixed radius all but a bounded number of sites have at least this margin on both sides. The inequality $`J_k^+\le U_k`$ also follows by adding independent noise.

For the lower bound in (2), apply (4) to every pair of copies at each site. All those two-sign products are orthonormal, including pairs that share one bit. Projection and averaging give

~~~math
  \frac{\mathop{\mathrm{Var}}(I_{k,n})}{n}\ge
       \frac{\binom{k}{2}}{4(\ln2)^2}
        \left(\frac1n\sum_i\mathsf I(B_{i,1};Y_{k,n})\right)^2.
~~~

For the upper bound apply [the parity variance bound (6)](a-single-frequency-lower-bound-on-the-variance-of-representation-counts.md#splitting-the-variance-among-sites) to all $kn$ bits. Taking limits proves (2).

In fact for $k\ge2$,

~~~math
              v_k=0\quad\Longleftrightarrow\quad
                  U_k=0\quad\Longleftrightarrow\quad h_k=H .          \tag{6}
~~~

By (1) and (2) it remains to check that $`h_k=H`$ implies $`v_k=0`$. The embedding count bounds the log support by $`nH+O_{\alpha,k}(\ln(2n))`$. By subadditivity the mean information is at least $nH$. Summing the probabilities of atoms below any given threshold now shows the centered information has expected positive part $`O_{\alpha,k}(\ln(2n))`$, by integrating the tail bound $`\min(1,\exp(O_{\alpha,k}(\ln(2n))-t))`$ at height $t$. Its $`L^1`$ norm is twice this. Its fourth moment is $`O_k(n^2)`$ by the [exponential moment bounds for a fair binary sum](../2026-12-17/shannon-scale-exponential-tails-for-a-fair-binary-sum.md) at both signs of $1/(2\sqrt n)$, since there are $kn$ bits. Interpolation gives variance $o(n)$.

## Adding a fraction of a word

Fix the integer $r$. Choose $q=re$ with $`e=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]`$ and set $`\beta=\alpha^q`$. Such a $q$ is obtained by iterating $`q\mapsto r[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]`$ from $q=r$, since each iterate divides the next and they are bounded by $r\deg\alpha$. Counting embeddings with multiplicity gives $\ln M(\beta)=rH$.

Take lengths $n$ divisible by $q$. In each word group the sites by the $r$ sets of $e$ consecutive residue classes modulo $q$ starting at $0,e,\ldots,(r-1)e$. There are $kr$ groups across the copies. Add $j$ further independent groups of the same form, choosing any of the residue sets with repetitions allowed. Let $Y'$ be the augmented sum and $m=kr+j$.

Adding one bit to the sum increases the entropy by its mutual information with the new reading. Adding independent noise before that bit can only decrease this increment. Thus each added group increases entropy by at most $`n J_k^+/r+o(n)`$, since each residue set has $n/r$ sites and the single-bit information for addition to $`Y_{k,n}`$ converges uniformly away from the ends as the margin increases. We obtain

~~~math
           \limsup_{q\mid n,\ n\to\infty}
                  \frac{\mathsf H(Y')}{n}
                   \le h_k+\frac jr J_k^+.                           \tag{7}
~~~

For the reverse bound use the [reflected Gaussian proof of (3)](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression) with $m$ Hölder factors. Write $`D(s)=\sum_{z\in\mathbb Z}\exp(-z^2/(2s^2))`$ and set $`\sigma^2=m/2`$. Fourier inversion expresses the collision probability of $Y'$ as the integral of the product of the $m$ groups of squared absolute cosines on the character torus of $\mathbb Z[\alpha]$. Apply Hölder to the groups. Within each one the $e$ progressions give independent Haar characters on $\mathbb Z[\beta]$, since their initial powers are linearly independent over $\mathbb Q(\beta)$. On each progression the absolute cosines are raised to power $2m$. The cited Gaussian calculation bounds the integral there by

~~~math
            \left(\frac{D(\sigma e^{-rH})}{D(\sigma)}\right)^{n/q}.
~~~

Indeed the argument on one progression uses the power $2m$ only to set $`\sigma^2=m/2`$, and its reflection uses the measure of $\beta$ regardless of the number of groups. Multiplying over $e$ progressions and taking the geometric mean over the groups replaces $n/q$ by $n/r$, also for repeated groups. Negative log collision probability is a lower bound on Shannon entropy. By Poisson summation, for $`A=\pi^2 m e^{-2rH}`$,

~~~math
       \frac{\mathsf H(Y')}{n}\ge\frac1r
                   \ln\frac{D(\sigma)}{D(\sigma e^{-rH})}
             \ge H-\frac1r\ln\left(1+2\sum_{l\ge1} e^{-Al^2}\right)
             \ge H-\frac{2}{r(e^A-1)} .
~~~

Together with (7) this proves (1). The same calculation with one group deleted, when $kr\ge2$, gives the complementary estimate

~~~math
      U_k\le\frac{2}{\exp(\pi^2(kr-1)e^{-2rH})-1}-r\delta_k .         \tag{8}
~~~

Indeed the information supplied about all the deleted bits is at least the sum of their individual informations by independence and conditional entropy subadditivity. Its exact value is the entropy decrease on deletion. Each group contains $n/r$ bits, giving (8) in the limit.

## Why a fixed contrast on a short relation is different

For a block of distinct powers $`a_i=\alpha^{j_i}`$ in $O=\mathbb Z[\alpha]$, fix any real mean-zero function $f$ of its bits, even under simultaneous complementation. Let $M$ be the law of the block sum $X$ and $`Q(y)=\mathbb E[f\,\mathbf 1_{\{X=y\}}]`$. Suppose $\mathbb E[f I]$ has one fixed weak sign for **every** independent finitely supported $O$-valued background $Z$, where $I$ is the random information of $X+Z$. Then $Q=0$ and the pairing always vanishes. This applies even if the powers have a signed relation. For symmetric backgrounds such as the sums of the remaining bits, the odd part of any test already pairs to zero by simultaneous complementation.

Here is a proof. Identify $O$ with the integer lattice in its power basis. Use hats for the Fourier transforms on its character torus. The sign hypothesis implies that

~~~math
              \Re(\widehat Q\overline{\widehat M})                    \tag{9}
~~~

has one weak sign everywhere. In fact take $Z$ on a large lattice cube with probabilities proportional to $1+\varepsilon\Re\chi(z)$, where $`|\varepsilon|\lt1/2`$ and $`\chi^2`$ is nontrivial. Writing $\rho$ for its law, the pairing is $`-\sum_y(Q*\rho)(y)\ln(M*\rho)(y)`$. Drop the normalizing constant inside the logarithm since $Q$ has mass zero. Boundary terms vanish in the growing cube limit because the unnormalized convolution with $M$ is bounded above and bounded away from zero on its support. In the interior, the unnormalized convolutions with $Q,M$ are $\varepsilon\Re(\chi(y)\overline{\widehat Q(\chi)})$ and $1+\varepsilon\Re(\chi(y)\overline{\widehat M(\chi)})$ respectively, using the positive character convention. Expand the logarithm. The averages of $\chi$ and $`\chi^2`$ vanish in the limit, so the pairing is $`-\varepsilon^2/2`$ times (9) up to $`O(|\varepsilon|^3)+o(1)`$. Let the cube grow and then let $\varepsilon$ tend to zero. Continuity gives the claim on the full torus.

Both transforms become real after the same local phase rotation, by the reflection symmetry about half the total of the generators. The transform of $M$ is $`\prod_i(1+\chi(a_i))/2^{|D|}`$ for the block index set $D$. Each $`a_i`$ is a primitive lattice vector by invertibility of multiplication by $\alpha$. No two are parallel, since parallel primitive vectors agree up to sign and the unit is nontorsion. Across $`\chi(a_i)=-1`$ away from other zeros, the rotated transform of $M$ changes sign. Thus (9) forces $\widehat Q$ to vanish there, hence on that whole subtorus translate by continuity.

In the Laurent polynomial ring this means $`1+T^{a_i}`$ divides $Q$, viewing its masses as coefficients. Indeed use a lattice basis with first vector $`a_i`$ and specialize the first variable to $-1$. These factors are pairwise nonassociate primes by the same basis argument. Their product divides $Q$. If $Q$ is nonzero the quotient must be constant, since its product with $M$ is supported inside the support of $M$ up to scalar normalization. To see this, the maximal exponent in any generic linear direction adds under multiplication by uniqueness of the extreme terms. Thus the quotient can have no exponent with positive value in any generic direction. But $Q$ has mass zero, ruling out a nonzero constant quotient.

This obstruction uses a fixed signed test and all independent backgrounds. It leaves open estimates exploiting the particular background from the same progression or a test chosen after observing its law.
