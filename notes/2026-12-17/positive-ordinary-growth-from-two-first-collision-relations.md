# Positive ordinary growth from two first-collision relations

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`Y_j(t)`$ for the number of distinct ordinary subset sums of its first $`j`$ powers, starting at one, and $`g=\ln Y_n(x)/n`$. Suppose that $`b`$ is prime, $`b\ge(\ell+1)^{10}`$ and $`b\ell\le\log_2 n`$. At $`t=x^b`$ suppose the first $`\ell`$ sites are injective and the next width has a collision. A **first relation** is a polynomial $`F(T)=T^\ell+\sum_{i<\ell}f_iT^i`$ with $`f_i\in\{-1,0,1\}`$ and $`F(t)=0`$. Its mask is its support, identified with the polynomial $`\bar F`$ over $`\mathbb F_2`$.

If two different first relations differ at **at most three signed coefficients**, then at every sufficiently large prime

~~~math
                            g>\frac16 .
~~~

There are also constant bounds from masks alone. Put $`\rho=(2^{\ell+1}-Y_{\ell+1}(t))/2^\ell`$ and suppose $`\rho\ge\delta`$ for fixed $`0<\delta<1`$. Either of the following conditions gives $`g\ge c>0`$ uniformly at all sufficiently large primes.

* Two different masks disagree at at most $`s`$ positions and these all lie in an interval of span at most $`A\ell/\ln(8\ell)`$, with fixed $`s,A`$.
* There are $`R`$ masks of the form $`E\mathbin{\triangle}\{i\}`$ for a common set $`E`$ and $`R`$ distinct positions $`i`$, with $`R-1\ge\epsilon\ln(8\ell)`$ for fixed $`\epsilon>0`$. Other gaps between the positions are unrestricted.

Explicit margins are given below. All the tests refer to the observed compressed partition. In particular, the first test uses the signs of the coefficients and places no restriction on $`\rho`$. The final section proves that the general gap problem still reduces to prime marks where the valuation of the compressed overlap is arbitrarily close to its maximal possible value. [Exact first-collision progression](exactly-n-subset-sums-at-the-first-collision-suffice-for-a-uniform-gap.md)

## Lifting the complete compressed partition

Choose a monic irreducible factor $`P`$ of one first relation vanishing at $`x^b`$ modulo $`p`$. Its root $`\beta`$ is a unit. Write $`d=\deg P`$ and $`H=\ln M(P)`$. The order of $`x^b`$ is at least $`n/b>2\ell^2`$ for all sufficiently large $`p`$. A cyclotomic factor of degree at most $`\ell`$ has index at most $`2\ell^2`$, so $`\beta`$ is nontorsion. In particular $`2\le d\le\ell`$. Jensen and Parseval give $`H\le\tfrac12\ln(\ell+1)`$. A nonzero signed difference at $`\beta`$ from the first $`\ell+1`$ sites has log absolute norm at most $`\ell H+d\ln(\ell+1)<\ln p`$. Hence every first relation at $`t`$ vanishes at $`\beta`$. All native equalities reduce, so in particular the two compressed overlaps agree.

In this range $`P(T^b)`$ is irreducible for every such pair $`(b,\ell)`$. Indeed, reducibility would put a $`b`$th root of $`\beta`$ in $`\mathbb Q(\beta)`$ by the prime-degree norm argument. That root generates the same degree-$`d`$ field and is a nontorsion unit of log measure $`H/b`$. Put $`m=\ell+1\ge3`$ and $`a_0=(\ln\ln3)^3/4`$. For $`d\ge3`$ Voutier gives a lower bound $`a_0/(\ln m)^3`$ on its log measure. The same bound holds at $`d=2`$ by the quadratic unit bound $`\ln((1+\sqrt5)/2)`$. But

~~~math
     (H/b)(\ln m)^3\le (\ln m)^4/(2m^{10})
                      \le (\ln3)^4/(2\cdot3^{10})\lt a_0 .
~~~

Thus a root $`\xi`$ of $`P(T^b)`$ has degree $`bd\le\log_2 n`$, log measure exactly $`H`$, and marked reduction at $`x`$. [Prime-degree norm argument](exactly-n-subset-sums-at-the-first-collision-suffice-for-a-uniform-gap.md#fixing-the-integer-dyad-from-the-native-first-collision) · [Voutier's explicit height theorem](https://arxiv.org/abs/1211.3110)

If $`0<h\le H\le B`$ for fixed $`h,B`$, set $`q=\min(n,\lfloor(\ln p-(\ln n)^3)/B\rfloor)`$. A signed difference nonzero at $`\xi`$ has log norm at most $`qH+bd\ln(2q)<\ln p`$, hence the ordinary partition lifts through width $`q`$. For

~~~math
 I(H)=\tfrac12\big[(1+z)\ln(1+z)+(1-z)\ln(1-z)\big],
                       \qquad z=\sqrt{1-e^{-2H}},
~~~

the finite-word maximum-atom bound and monotonicity of $`I`$ give

~~~math
              g\ge I(h)\min(1,\ln2/B)-o_B(1).                        \tag{1}
~~~

The term tends to zero uniformly as $`p\to\infty`$ since $`bd\le\log_2 n`$. [Native maximum-atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## Three different signed coefficients

Let $`G`$ be the integral difference of the two first relations. It vanishes at $`\beta`$ and has degree less than $`\ell`$. A one-term relation is impossible. A two-term relation would make a nonzero power of $`\beta`$ a rational unit, hence $`\beta`$ torsion. In the three-term case, every absolute coefficient is one or two. If the three are all equal, division by their common magnitude gives a signed collision in the injective prefix. If exactly one coefficient is odd, $`\bar P`$ divides a monomial modulo two, which is impossible for a unit polynomial of positive degree. Thus the absolute coefficients are $`1,1,2`$. In particular $`H\le\ln M(G)\le\ln\sqrt6`$.

Suppose $`P`$ is reciprocal. After a monomial is removed the equation reads $`A+B u+C v=0`$ with $`u=\beta^j,v=\beta^r`$ and $`0<j<r`$. Inversion gives $`A+B/u+C/v=0`$. Multiplication after moving the last term to the right shows

~~~math
                 u+u^{-1}=(C^2-A^2-B^2)/(AB).
~~~

This is a rational algebraic integer. The three magnitudes $`1,1,2`$ satisfy the triangle inequalities, so it belongs to $`[-2,2]`$. Each integer in this interval makes $`u`$ a root of unity, a contradiction. Consequently $`P`$ is nonreciprocal, so Smyth gives $`H\ge\ln\theta`$ for the real root $`\theta>1`$ of $`T^3-T-1`$. [Reciprocal trinomial identity](../../research/lehmer-mahler-measure/coefficient-independent-end-gaps-for-factors-of-sparse-polynomials.md#trinomials-and-two-successive-constraints-for-quadrinomials) · [Smyth's nonreciprocal bound](https://arxiv.org/abs/math/0701397)

Apply (1) with $`h=\ln\theta`$ and $`B=\ln\sqrt6`$. The limiting lower bound is $`(\ln2/\ln\sqrt6)I(\ln\theta)>1/6`$. For example $`\theta>33/25`$, so $`z^2>464/1089`$ and $`I(\ln\theta)\ge z^2/2+z^4/12>0.228`$. Using $`\ln2>0.69`$ and $`\ln\sqrt6<0.90`$ gives the strict margin.

## Signed pair sums beyond the first collision

The same bound $`g>1/6`$ holds if three distinct powers of $`t=x^b`$ satisfy an equation with coefficient magnitudes $`1,1,2`$ anywhere in a span $`L\le n/\ln(\ell+1)`$. After removing the smallest power, a nonzero value of the trinomial at the compressed source $`\beta`$ would have log absolute norm at most

~~~math
         LH+d\ln4\le n/2+d\ln4\lt\ln p
~~~

for large $`p`$. Hence this relation lifts; the reciprocal obstruction and the bound $`H\le\ln\sqrt6`$ apply verbatim. This class contains actual marks. For the positive golden ratio $`\gamma`$, the first collision is at $`\ell+1=3`$ and $`\gamma^3=2\gamma+1`$. Fix any prime $`b\ge3^{10}`$. At degree-one primes of $`\mathbb Q(\gamma^{1/b})`$ the resulting scalar $`x`$ has $`x^b`$ satisfying these same identities; all finite compressed partitions at these widths lift for sufficiently large primes. A positive proportion of rational primes have such a degree-one prime with $`\mathrm{ord}_p(x)\ge n`$. Indeed on $`(X,2X]`$ the prime ideal theorem gives total degree-one log weight asymptotic to $`X`$ in this fixed field, while summing the log norms of $`(\gamma^{1/b})^i-1`$ up to $`\lceil\log_2(2X)\rceil`$ excludes only $`O_b((\ln X)^2)`$ weight. Each rational prime underlies at most the fixed field degree in degree-one ideals.

Likewise, a signed relation on **four distinct** powers in a span $`L\le n/\ln(\ell+1)`$ yields $`g\ge I(\ln\theta)-o(1)>0.228-o(1)`$. The same norm bound lifts the relation. A reciprocal source would make both the four signed powers and their inverses sum to zero. The first and third elementary symmetric functions of the four signed powers would then vanish. Their monic root polynomial would be even, so two of the signed powers would be negatives of one another, contrary to nontorsion and distinct exponents. Thus $`H\ge\ln\theta`$, and the norm of the coefficient vector now gives $`H\le\ln2`$ in (1). In particular a sequence with $`g\to0`$ must have all unordered pair sums of the powers $`1,x^b,\ldots,(x^b)^{\lfloor n/\ln(\ell+1)\rfloor}`$ distinct, including the pairs with equal entries. Distinctness of the powers themselves follows by the same norm bound applied to a binomial, which would force the native unit to be torsion.

## Differences of two masks over the field of two elements

The normalized overlap supplies an upper bound on $`H`$. The exact first Shannon entropy increment is $`(1-\rho)\ln2`$. Later increments decrease and the maximum-atom bound gives normalized Shannon entropy at least $`I(H)`$ at every width. Hence $`I(H)\le(1-\delta)\ln2`$ and

~~~math
                     H\le B_\delta=I^{-1}((1-\delta)\ln2).
~~~

The inverse exists since $`I`$ increases continuously from zero to $`\ln2`$. The injective prefix also gives $`2^\ell\le (8\ell)^d e^{\ell H}`$. Thus either $`H>(\ln2)/2`$ or $`d\ge\ell\ln2/(2\ln(8\ell))`$. [Exact entropy increment and embedding boxes](the-two-adic-valuation-of-the-overlap-at-the-first-binary-collision.md)

For the first mask condition, add the masks over $`\mathbb F_2`$ and discard an initial monomial. The nonzero result has span $`W\le A\ell/\ln(8\ell)`$ and at most $`s`$ terms, and $`\bar P`$ divides it with all multiplicities. The finite Frobenius determinant bound gives $`WH/d\ge c_s>0`$ with computable $`c_s=c(2,s,1)`$. In (1) one may therefore take

~~~math
                      h=\min\big(\tfrac12\ln2,\,c_s\ln2/(2A)\big),
                            \qquad B=B_\delta .
~~~

For the second condition, differences of its masks give $`\beta^{i-j}=1`$ modulo $`2\mathbb Z[\beta]`$ for all moving positions $`i,j`$. The residue of $`\beta`$ is a unit, so Bézout gives $`\beta^q=1`$ there for the gcd $`q`$ of the positive gaps. The positions all lie in one residue class modulo $`q`$, whence $`(R-1)q\le\ell`$. Both $`\beta^q-1`$ and $`\beta^q+1`$ lie in $`2\mathbb Z[\beta]`$. Taking the norm of their product gives $`4^d\le 2^d e^{2qH}`$. Thus $`H\ge (R-1)d\ln2/(2\ell)`$, and in (1) one may take

~~~math
                     h=\min\big(\tfrac12\ln2,\,\epsilon(\ln2)^2/4\big),
                           \qquad B=B_\delta .
~~~

In both tests one may freely adjoin the reversals $`T^\ell\bar F(T^{-1})`$ of observed masks when checking for a small-measure source. For a reciprocal $`P`$ these are automatically divisible by $`\bar P`$. In the other case Smyth already gives $`H\ge\ln\theta`$ while the observed overlap still gives $`H\le B_\delta`$. Thus the enlarged test uses the smaller of the displayed $`h`$ and $`\ln\theta`$. Reversing a lone word does not supply an observed second signed relation for the $`1/6`$ bound. [Sparse Frobenius determinant estimate (1)](../2026-12-16/a-finite-frobenius-determinant-bound-for-sparse-residue-relations.md)

## A sufficient family with overlap valuation close to its maximum

Prescribe any function $`D(\ell)\to\infty`$, however slowly. In the exact-$`n`$ first-collision reduction it suffices to test marks also satisfying

~~~math
              1\le\ell-v_2\big(2^{\ell+1}-Y_{\ell+1}(x^b)\big)
                          \le D(\ell).                                 \tag{2}
~~~

The lower bound holds at the constructed marks since a finite native support strictly enlarges on translation by a nonzero power. The exponent in the proposed positive bound for $`g`$ must be uniform over these marks.

Indeed, under failure of a positive gap, choose a fixed nontorsion unit $`\gamma`$ of arbitrarily small positive log measure, with first collision at width $`m+1`$ and native overlap $`J_0>0`$. For every sufficiently large prime $`a`$ the first radical $`\beta=\gamma^{1/a}`$ has degree $`a`$ over $`\mathbb Q(\gamma)`$ and the same log measure as $`\gamma`$. Fix such an $`a`$ with $`D(am)\ge m-v_2(J_0)`$. Row independence in the basis $`1,\beta,\ldots,\beta^{a-1}`$ shows its first collision is at $`\ell+1=am+1`$ and its overlap is

~~~math
                             J=2^{(a-1)m}J_0 .
~~~

Thus $`\ell-v_2(J)=m-v_2(J_0)`$ exactly. The collision pairs can differ only at the sites $`0,a,\ldots,am`$. Now keep this $`\beta`$ and its field fixed while applying the outer prime radical $`b`$ and the prime-dyad construction. On a positive proportion of primes in each selected dyad the full native partition lifts, with exactly $`n`$ sums at the first width $`b\ell+1`$, and (2) holds at $`x^b`$. There are two nested prime progressions: the actual changes of bits occur only at $`0,ab,\ldots,abm`$. The square and order tests and the upper bound $`g\le\ln M(\gamma)+o_\beta(1)`$ are those of the fixed-source construction. This also works in the presence of any previously prescribed upper cutoff $`\ell\le L(p)`$ with $`L(p)\to\infty`$, since $`\ell`$ is fixed before the outer dyads vary. [Fixed-source construction and prime proportions](exactly-n-subset-sums-at-the-first-collision-suffice-for-a-uniform-gap.md#fixing-the-integer-dyad-from-the-native-first-collision)

The identity preserves the normalized overlap $`J/2^\ell=J_0/2^m`$ exactly. Condition (2) alone does not give a fixed positive lower bound for this fraction as the source varies. Establishing a uniform exponent on all marks in (2) remains open.
