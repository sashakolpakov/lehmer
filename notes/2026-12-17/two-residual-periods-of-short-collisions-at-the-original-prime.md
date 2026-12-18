# Two residual periods of short collisions at the original prime

Let $`p`$ be a prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`Y_n(x)`$ for the number of ordinary subset sums of $`1,x,\ldots,x^{n-1}`$. At each of two and three choose a nonempty collection of differences of binary words with equal sums at $`x`$, each nonzero with Euclidean coefficient norm at most $`\exp(12)`$. The collections can differ. Remove initial powers of $`T`$ and take the monic gcd of each collection over its respective field, denoted by $`D_2,D_3`$. For an integer $`e\ge1`$ set

~~~math
 b_2(e)=\deg\frac{D_2}{\gcd(D_2,T^e-1)},\qquad
 b_3(e)=\deg\frac{D_3}{\gcd(D_3,T^{2e}-1)} .
~~~

These degrees retain multiplicities. They can both be read from the signed collision rows at the given prime. Put $`a=248\ln2`$, $`b=122\ln3`$, $`c=7\ln14`$ and $`h_0=3/160`$.

**Theorem.** If for one integer $`e\ge1`$ we have

~~~math
       a\,b_2(e)+b\,b_3(e)+910 e h_0\le(a+b-c)\,1326 ,
       \tag{1}
~~~

then $`Y_n(x)>\exp(n/55)`$. The number $`1326`$ may be replaced by the larger lower bound $`D`$ read from the original word below. In particular one period $`e\le D`$ with both outside degrees at most $`22D/25`$ suffices. The two gcds can be distinct, and no degree of an unknown polynomial occurs in the test.

There is also a criterion in which the period can depend on the degree. For each integer $`1326\le d<n/316`$ with $`d\le\min(\deg D_2,\deg D_3)`$, it suffices to have some $`e\le d`$ with both outside degrees at most $`22d/25`$. This requires only twelve percent overlap with each period in a possible degree-$`d`$ divisor. [Earlier one-prime test from short rows](../2026-12-16/four-odd-coefficients-and-binary-growth-at-the-original-prime.md) · [Two-prime test for the degree-ten measure benchmark](using-modular-products-at-two-primes-to-exclude-a-first-drop.md)

## Divisibility at thirteen multiples of the same period

Assume $`\ln Y_n(x)\le n/55`$. The common-factor theorem supplies a nontorsion algebraic unit $`\alpha`$ reducing to $`x`$, of degree $`d<n/316`$ and log measure $`H=\ln M(\alpha)<h_0`$. Its minimal polynomial $`P`$ divides all the chosen rows over the integers. The same marked unit has $`d\ge1326`$: the relative-norm degree estimate at stride one would otherwise give $`H>0.018255`$, while the native full-word bound gives $`H<0.018254`$. [Common factor and norm cutoff](../2026-12-15/a-short-relation-test-for-exponential-subset-growth-at-every-prime.md#a-common-integer-factor-for-short-modular-relations) · [Degree bounds for the marked unit](ordinary-subset-growth-from-the-rate-on-one-arithmetic-progression.md#dissociation-at-large-strides)

Write $`R_m=|\mathrm{Res}(P,T^m-1)|`$, and put $`r=\deg\gcd(P\bmod2,T^e-1)`$, $`s=\deg\gcd(P\bmod3,T^{2e}-1)`$. These resultants are positive integers. Since $`P\bmod\ell`$ divides $`D_\ell`$ at both primes, comparison of each irreducible factor's excess multiplicity outside the designated period gives $`r\ge d-b_2(e)`$ and $`s\ge d-b_3(e)`$.

For every $`j\ge1`$ we have the simultaneous divisibility

~~~math
 2^{(2+v_2(j))r}\,3^{(1+v_3(j))s}\ \mid\ R_{2ej}.
 \tag{2}
~~~

Indeed, if the reduction of an integral polynomial $`F`$ has a degree-$`t`$ common divisor with $`P`$ modulo $`\ell`$, multiplication by $`F`$ on $`\mathbb Z[T]/(P)`$ has nullity at least $`t`$ modulo $`\ell`$. Smith normal form gives at least $`t`$ factors of $`\ell`$ in its nonzero determinant. For $`q=2`$ put $`Z=T^e`$ and for $`q=3`$ put $`Z=T^{2e}`$. In each case $`T^{2ej}-1`$ contains all the distinct polynomial factors $`Z-1,\Phi_q(Z),\ldots,\Phi_{q^u}(Z)`$, where $`u=1+v_2(j)`$ at two and $`u=v_3(j)`$ at three. Each reduces modulo $`q`$ to a positive power of $`Z-1`$, so each contributes at least $`r`$ or $`s`$ to the corresponding valuation. This proves (2), including for inseparable period polynomials. The finite modular forms of the candidate at the two primes encode the full two valuations in (2). [Cyclic resultant modular forms](../2026-12-16/the-exact-modular-level-of-the-prime-parts-of-cyclic-resultants.md)

Use $`V_K(Z)=\prod_{j=1}^{K-1}(1-Z^j)^{K-j}`$. On the circle its absolute value is the Vandermonde determinant in absolute value at $`1,Z,\ldots,Z^{K-1}`$, hence at most $`K^{K/2}`$ by Hadamard. Its degree is $`K(K^2-1)/6`$, so by the maximum principle and reversal,

~~~math
 \sum_{j=1}^{K-1}(K-j)\ln R_{2ej}
 \le \frac{Kd}2\ln K+\frac{eK(K^2-1)}3 H .
 \tag{3}
~~~

This is the usual averaged cyclic-resultant estimate with the separate valuations retained at each multiple. [Vandermonde bound](../../research/lehmer-mahler-measure/ramification-weighted-residue-orders.md#the-finite-inequality) · [Silverman, Sections 1–2](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.820.pdf)

At $`K=14`$ summing the weights in (2) gives $`248`$ and $`122`$: the unsigned weights sum to $`91`$, the multiples of $`2,4,8`$ contribute $`42,18,6`$, and those of $`3,9`$ contribute $`26,5`$. Therefore $`910eH\ge ar+bs-cd`$. Inserting the lower bounds for $`r,s`$ contradicts $`H<h_0`$ whenever (1) holds with any $`D\le d`$ in place of $`1326`$. For the twelve-percent version, $`3(a+b)/25-c>910h_0`$. For example, $`\ln2>0.693`$, $`\ln3>1.098`$, and $`\ln14<2.64`$ already imply this strict inequality.

## Reading a stronger lower degree directly from the original word

For a nonempty set of positions $`I`$ with $`m=|I|`$ and $`W=\max I-\min I`$, let $`E_I`$ be minus the logarithm of the largest probability of a residue when fair independent bits are used at those positions. Any collection of such masks may be tested. In (1) one may use

~~~math
 D=\max\left(1326,\ \max_I
       \frac{E_I-\ln2-W h_0}{\ln(1+\sqrt{2m})}\right).
 \tag{4}
~~~

In particular an interval of $`m`$ positions on which there is no collision gives $`E_I=m\ln2`$. The original-prime count for a general mask, even if it has collisions, can improve the bound.

Subtract $`\min I`$ from the positions, which multiplies all sums by a unit. At each embedding $`\sigma`$ into the complex numbers normalize by $`A_\sigma=\max(1,|\sigma\alpha|)^W`$. In the resulting real space of dimension $`d`$, use squared Euclidean norm $`d^{-1}\sum_\sigma |z_\sigma/A_\sigma|^2`$, counting both members of a complex pair. Nonzero integers of the field have absolute norm at least one, so distinct native endpoints have distance at least $`\exp(-WH/d)`$ by the arithmetic-geometric mean inequality. For the random native sum its variance in this norm is at most $`m/4`$, since each normalized input has norm at most one. At least half the binary mass is within distance $`\sqrt{m/2}`$ of its mean. Each native endpoint has mass at most $`\exp(-E_I)`$ because it reduces to a modular endpoint. Packing disjoint balls around this many distinct points gives

~~~math
 \tfrac12 e^{E_I}\le
 \left(1+\sqrt{2m}\,e^{WH/d}\right)^d
 \le (1+\sqrt{2m})^d e^{WH}.
~~~

This proves (4). The case of a dissociated prefix is the earlier packing bound. [Packing at the original prime](ordinary-subset-growth-from-the-residual-roots-of-one-shortest-collision.md#recovering-a-factor-of-measured-degree)

## An arbitrarily small fixed overlap at both primes

Let $`0<\delta\le1`$, $`B\ge1`$, and test the same observed gcds. If there is an $`e\le BD`$ with $`b_2(e),b_3(e)\le(1-\delta)D`$, where $`D`$ is given by (4), then as the ambient primes tend to infinity,

~~~math
 \liminf \frac{\ln Y_n(x)}n\gg\frac{\delta^2}{B\ln(2/\delta)} .
~~~

The implied constant is absolute. This permits fixed overlaps smaller than twelve percent, with a corresponding loss in the guaranteed growth exponent.

For any marked factor of degree $`d\ge D`$ dividing the chosen rows we have $`r,s\ge\delta d`$. From (2) at each $`j`$, discard its extra prime-power divisibilities to get $`\ln R_{2ej}\ge\delta d\ln12`$. Substitution in (3) gives

~~~math
 H\ge\frac{3d}{2e(K+1)}
       \left(\delta\ln12-\frac{\ln K}{K-1}\right).
~~~

Taking $`K=\lceil16\delta^{-1}\ln(2/\delta)\rceil`$ makes the expression in parentheses at least $`\delta(\ln12)/2`$. Indeed for $`u=\ln(2/\delta)\ge\ln2`$, we have $`14u/\delta\le K-1`$, $`K\le18u/\delta`$ and $`\ln K\le\ln9+2u\le6u`$. Thus $`H\gg\delta^2/[B\ln(2/\delta)]`$.

To transfer this estimate, write $`g=(\ln Y_n(x))/n`$. At sufficiently small $`g`$ and sufficiently large primes the varying-scale lift supplies a marked $`\alpha`$ with $`H\le g+O(\exp(-c_1/g))\le2g`$ and captures every chosen relation of norm at most $`\exp(12)`$. Decrease the absolute cutoff for $`g`$ if needed to have $`H<h_0`$. A further absolute decrease guarantees $`d\ge1326`$ by the positive lower bound for log measure at bounded degree. The packing argument then gives $`d\ge D`$ for this same marked factor. For $`g`$ above the cutoff the assertion follows by decreasing the absolute implied constant, since $`\delta^2/[B\ln(2/\delta)]`$ is bounded. [Varying-scale marked lift and the captured norm](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width)

The proof gives a uniform exponential result whenever the observed rows meet a fixed overlap condition. Showing such a lower bound for arbitrary multipliers, including cases in which every short-row gcd has large degree outside these periods, remains open.
