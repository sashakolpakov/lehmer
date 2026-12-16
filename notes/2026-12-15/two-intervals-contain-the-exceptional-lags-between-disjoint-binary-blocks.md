# Two intervals contain all exceptional lags between disjoint binary blocks

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order $`r\ge n`$. Write $`Y(x)`$ for the number of distinct sums of subsets of its first $`n`$ powers and $`g(x)=n^{-1}\log Y(x)`$.

There is a set of primes of relative density one with the following property. At each sufficiently large retained prime and each eligible order, a generator $`x`$ of sufficiently small rate can be replaced by a generator $`y`$ of **the same subgroup at the same prime**. Set

~~~math
        h=\left\lfloor\frac{n}{(\log n)^8}\right\rfloor.
~~~

The replacement satisfies

~~~math
 g(y)\le g(x)+Ce^{-c/g(x)}
                +O\!\left(\frac{\log\log n}{(\log n)^3}\right).
 \tag{1}
~~~

There is one integer $`0\le E\le n+h`$ such that the following holds simultaneously at **every** width $`1\le k\le h`$. For disjoint blocks take any $`k\le R\le n`$. Unless

~~~math
                 |R-E|\le k-1\qquad\text{or}\qquad |R-2E|\le k-1,    \tag{2}
~~~

all $`4^k`$ sums on the two blocks of powers starting at $`0`$ and $`R`$ are distinct, including the sum of the empty subset. Every individual $`k`$-site block is itself dissociated. Translating both blocks preserves the conclusion. At most $`4k-2`$ disjoint lags can fail. For equality of two **nonzero positive binary sums**, one from each of the two individual blocks, the single interval $`|R-E|\le k-1`$ suffices. These intervals are in the ordinary integers, without modular wraparound.

If the minimum $`g_r`$ over generators of order $`r`$ tends to zero, then the minimum restricted to generators satisfying this conclusion is $`(1+o(1))g_r`$. The two short intervals control the complete equality partition at all the other lags. Collisions using three or more separated blocks can still occur. On specially selected primes, an earlier result gives dissociation for every four-block union with an arbitrary sublinear width. Here the starting prime and subgroup are both retained, and the rate comparison holds at each order. [Earlier four-block construction](../2026-12-13/when-collisions-between-two-binary-blocks-determine-the-shift.md) · [Same-order replacement for individual locally proper blocks](a-generator-of-the-same-order-with-no-short-relation-and-nearly-the-same-binary-growth.md)

## Two independent block ratios force a low degree

Let $`\alpha`$ be a nonzero algebraic number. Suppose there are two equalities

~~~math
     \alpha^{R_i}=f_i(\alpha),\qquad
     f_i(T)=A_i(T)/B_i(T),\quad 0\le R_i\le n,\quad i=1,2 ,
~~~

where each numerator and denominator is a nonzero signed difference of width at most $`h`$, so its degree is at most $`h-1`$, and all four values at $`\alpha`$ are nonzero. If the classes of $`f_1,f_2`$ are multiplicatively independent in $`\mathbb Q(T)^\times/(\mathbb Q^\times T^{\mathbb Z})`$, then

~~~math
                     [\mathbb Q(\alpha):\mathbb Q]\le 6\sqrt{nh}.
 \tag{3}
~~~

Indeed put $`Q=\lceil\sqrt{n/h}\rceil`$. The $`(Q+1)^2`$ labelled sums $`iR_1+jR_2`$ with $`0\le i,j\le Q`$ lie in $`[0,2Qn]`$. Two distinct labels differ by $`\Delta=uR_1+vR_2`$ with $`|\Delta|\le2n/Q`$ and $`|u|,|v|\le Q`$. Repeated values give $`\Delta=0`$. At $`\alpha`$ the ratio $`f_1^u f_2^v`$ equals $`\alpha^\Delta`$. Formal multiplicative independence ensures that clearing denominators and negative powers gives a *nonzero* polynomial vanishing there. Its degree is at most $`2Q(h-1)+2n/Q\le6\sqrt{nh}`$ for $`h\le n`$. The argument also applies to two different witnesses at the same lag.

## The first unequal digit leaves five possible directions

Suppose $`\alpha`$ has degree greater than $`6\sqrt{nh}`$. Every nonzero polynomial of degree below $`h`$ is nonzero at $`\alpha`$. Use **all** signed block witnesses $`A(\alpha)=\alpha^R B(\alpha)`$ for $`0\le R\le n`$ and $`A,B`$ nonzero of degree below $`h`$. For each, remove the powers of $`T`$ and normalize the first nonzero coefficient of each polynomial to one. This writes

~~~math
               A(T)/B(T)=\epsilon T^a g(T),\qquad
       g(T)=A_0(T)/B_0(T),\quad A_0(0)=B_0(0)=1 ,
~~~

where $`\epsilon=\pm1`$ and both normalized polynomials still have coefficients in $`\{-1,0,1\}`$. The integer $`a`$ has absolute value at most $`k-1`$ when the original widths are at most $`k`$.

These normalized functions generate a finitely generated free abelian group: take their orders at the finitely many irreducible factors appearing in their numerators and denominators. The divisor vector is injective since every function has value one at zero. They have rank at most one by (3), because a product which is a monomial times a rational constant and has value one at zero must be the constant one.

In rank zero all functions are one. In rank one choose a generator $`U`$ of the group they actually generate. It is a product of integer powers of the normalized ratios, so its Taylor series at zero has integer coefficients and constant term one. Write its first nonconstant coefficient as $`c\ne0`$. For each $`g=U^j\ne1`$ the first nonconstant coefficient is $`jc`$, including when $`j<0`$. But it is also the first nonzero difference between the coefficients of $`A_0`$ and $`B_0`$, hence is $`\pm1`$ or $`\pm2`$. Thus $`j\in\{0,\pm1,\pm2\}`$. At least one witness has $`|j|=1`$ since these exponents generate the integers. In particular a generator $`U`$ or its inverse can be read from an actual exceptional witness. [Related first-coefficient test for one perfect power](../2026-12-14/when-signed-blocks-force-the-gcd-denominator-to-be-one-or-two.md)

Use now that $`\alpha`$ is nontorsion. From the witness with $`|j|=1`$ we obtain $`U(\alpha)=\pm\alpha^E`$ for an **integer** $`E`$. Replace $`U`$ by its inverse if necessary to arrange $`0\le E\le n+h`$. Every witness then gives $`\alpha^{R-a-jE}=\pm1`$, so $`R=a+jE`$ in the integers. For $`R\ge k`$ and $`|a|\le k-1`$, this requires $`j=1`$ or $`j=2`$. If the signed polynomials in this witness actually have coefficients in $`\{0,1\}`$, the first coefficient discrepancy for any nonconstant normalized ratio is just $`\pm1`$. In that case $`j=1`$ is the only possibility. In rank zero take $`E=0`$, as $`R=a`$ excludes every disjoint lag.

When the modular block tests agree with those at $`\alpha`$, a collision on the two blocks yields just such a native witness by subtracting the two binary words. A single nonzero signed row cannot vanish. This proves (2) and the positive-overlap claim at the marked generator.

## Transferring just the block tests and preserving the order

Fix in advance any integer width $`h=h(n)=o(n)`$, $`1\le h\le n`$. Work in the dyad $`X=2^{n-1}<p<2X`$. List all monic irreducible nontorsion unit polynomials of degree at most $`n`$ and logarithmic Mahler measure at most one. There are $`\exp(O(n/\log n))`$ labels. For each, delete the primes in the dyad dividing any **nonzero** resultant with a polynomial

~~~math
               A(T)-T^R B(T),\qquad 0\le R\le n,
~~~

where $`A,B`$ are arbitrary signed differences of width $`h`$, allowing a zero row. There are at most $`(n+1)3^{2h}`$ tests. Each resultant has log absolute value at most $`n\log(2h)+(n+h)`$ by the product bound over conjugates. Thus all deletions in the dyad total $`\exp(o(n))=o(X/\log X)`$. At a remaining prime each label and each of its marked roots have exactly the native vanishing tests, simultaneously throughout the two-block family. This uses no properness hypothesis for arbitrary integral polynomials of the degree in (3). [Bounded-measure catalogue](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

For sufficiently small $`g(x)`$ the all-prime inverse theorem supplies one marked label with degree $`d\le n`$ and log measure $`H\le g(x)+Ce^{-c/g(x)}\le1`$. Put $`D=\lceil6\sqrt{nh}\rceil`$. If $`d>D`$, keep $`x`$. Otherwise take $`L=\log\log n`$ and restrict to the density-one set of primes for which some prime $`\ell\le L`$ does not divide $`p-1`$. Indeed the simultaneous congruences $`p\equiv1\bmod\ell`$ for all primes $`\ell\le B`$ have relative density tending to zero as the fixed $`B`$ increases. At the prime in hand, successively take the unique $`\ell`$th root in the prime field. Each such step is an automorphism of its multiplicative group and preserves the subgroup and order. Choose at each step an irreducible factor of the previous marked polynomial at $`T^\ell`$ that vanishes at this new residue. For its root $`\beta`$ the degree grows by a factor between one and $`\ell`$, and the positive absolute logarithmic height is divided by $`\ell`$. Its log Mahler measure is consequently at most the previous log measure. The degree must eventually exceed $`D`$, since the nontorsion units of bounded degree and bounded measure form a finite set. At the first crossing the new degree is at most $`LD`$. This argument permits intermediate reducible binomials. [Same-order root extraction and finiteness](a-generator-of-the-same-order-with-no-short-relation-and-nearly-the-same-binary-growth.md#raising-the-degree-while-keeping-the-prime-and-subgroup-fixed) · [All-prime inverse estimate, equation (1)](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

When $`LD<n`$ this final polynomial belongs to the same sieved catalogue. For a root $`\beta`$ of degree $`d'`$ and measure at most $`e^H`$, its native binary support is at most $`(C_0n)^{d'}e^{(n-1)H}`$, and reduction can only decrease it. Therefore, whether $`x`$ was retained or replaced,

~~~math
      g(y)\le g(x)+Ce^{-c/g(x)}
                   +O\!\left(L\sqrt{h/n}\log n\right).                \tag{4}
~~~

For the displayed width the last term is $`O((\log\log n)/(\log n)^3)`$ and $`LD<n`$ eventually. The general lower bound for eligible generators of sufficiently small rates is $`g(x)\gg(\log\log n/\log n)^3`$. Consequently the two extra terms in (4) are $`o(g(x))`$ whenever $`g(x)\to0`$, proving the near-minimum assertion. [Archimedean count, equation (2), and lower bound at the minimizing order](a-generator-of-the-same-order-with-no-short-relation-and-nearly-the-same-binary-growth.md#controlling-the-original-binary-count-after-replacement)

For the qualitative uniform-gap reduction a wider width suffices. For any fixed $`\epsilon>0`$ one may take $`h=\lfloor n/(\log n)^{2+\epsilon}\rfloor`$ in (2) and (4). Then the additive error in (4) tends to zero, so any uniform positive lower bound on this restricted family still gives positive growth for the original generators on a density-one set of primes. The unrestricted positive exponent is still open.
