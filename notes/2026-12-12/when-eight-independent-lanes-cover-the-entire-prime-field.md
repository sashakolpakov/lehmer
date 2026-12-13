# When eight independent lanes cover the entire prime field

Let $`p`$ be an odd prime, $`m=\lfloor(\log_2p)/2\rfloor`$ and $`r=\lfloor\sqrt m\rfloor`$. Write $`A_n(x)`$ for the distinct sums of the first $`n`$ powers of $`x`$ with digits zero and one, and $`S=A_m(y)`$. Retain marks of odd order greater than $`p^{1/3}`$ satisfying

```math
 0.18m\le\log|S|\le0.20m,\qquad \log|A_r(y)|\le0.20r .
```

For each dyadic integer $`J\ge16`$ let $`w_J`$ be the unique $`J`$th root of $`y`$ in its own subgroup, and put $`T_J=A_{Jm}(w_J)`$. On all sufficiently large dyads $`[X,2X)`$, $`X`$ a power of two, outside $`O(X^{0.99})`$ primes, the following holds at every retained mark simultaneously for all such $`J`$.

* One possibility is $`T_J=\mathbb F_p`$. In this case each residue has $`(1+O(X^{-0.01}))2^{Jm}/p`$ representations by ordinary binary words of width $`Jm`$, uniformly in the residue.
* Otherwise, there is a unique $`e\in\{1,2,4\}`$ with $`|S|^e\le |T_J|\le |S|^{1.016e}`$. The whole partition of the $`Jm`$-bit words at this mark lifts to an algebraic unit $`\Omega`$ with $`\Omega^J=u`$, where $`u`$ is the unit modeling $`S`$. The field degree $`[\mathbb Q(\Omega):\mathbb Q(u)]`$ is exactly $`e`$. There is a nontorsion unit $`\eta\in K=\mathbb Q(u)`$ with $`\eta^J=u^e`$, and $`[K:\mathbb Q]h(\eta)=e\log M(u)/J<0.816/J`$. Here $`h`$ denotes absolute logarithmic Weil height.

Under Lehmer's conjecture some fixed dyadic $`J`$ gives full coverage at all these marks on a density-one set of primes. If Lehmer fails, for every fixed dyadic $`J\ge16`$ a positive fraction of primes in each sufficiently large dyad have retained marks with $`|T_J|\le |S|^{1.013}`$. Unconditionally, all dyadic $`J`$ larger than an absolute constant times $`(\log\log p/\log\log\log p)^3`$ give full coverage at all the surviving marks.

## A common native model and its dyadic tower

Pigeonholing binary words at width $`\lceil0.20r/\log 2\rceil+1`$ gives a nonzero signed relation. Trim both ends and normalize the sign to obtain a monic host of degree $`O(r)`$ with constant term $`\pm1`$. Choose an irreducible factor $`P`$ vanishing at the mark and a root $`u`$. Then $`d=\deg P=O(r)`$, $`u`$ is an algebraic unit, and its log Mahler measure $`H=\log M(u)`$ is at most $`\tfrac12\log(r+1)`$ by the coefficient norm of its host. A cyclotomic factor of order $`b`$ would require $`\mathop{\mathrm{ord}}(y)\mid b`$ and $`\deg P=\varphi(b)\ge\sqrt{b/2}`$, excluding it for large $`p`$.

At width $`r`$ every nonzero native binary difference has absolute norm at most $`r^d e^{rH}=\exp(O(r\log(2r)))<p`$. Since $`u\mapsto y`$ gives a ring map from $`\mathbb Z[u]`$, nonzero norms divisible by $`p`$ are necessary for new coincidences. Thus the native partition is exact. The all-width collision estimate for a fair native word of width $`t`$ at a unit of log measure $`s`$ bounds its sum of squared atom masses by $`e^{-tG(s)}`$, where

```math
 G(s)=s-\log\frac{\Theta(e^{-2s}/2)}{\Theta(1/2)},\qquad
 \Theta(b)=\sum_{n\in\mathbb Z}e^{-2\pi^2bn^2}.
```

The support has at least $`e^{tG(s)}`$ points. The function $`G`$ increases and satisfies $`G(0.204)>0.20`$. The prefix cap implies $`H<0.204`$. Now $`m^d e^{mH}<p`$ proves exactness at width $`m`$ as well. Counting integral points in the embedding box gives $`\log|S|\le mH+O(d\log(2m))`$, with an absolute constant, by partitioning real coordinates and real and imaginary parts of complex embeddings into cells of side $`1/4`$. Therefore $`H\ge0.18-o(1)`$ uniformly. Also $`0\le H-G(H)<0.00283`$ follows from $`\Theta(e^{-2H}/2)\le1+2/(\exp(\pi^2e^{-0.408})-1)`$. In particular $`G(H)>0.178`$ eventually, since $`G(0.18)>0.17805`$. [Collision estimate and monotonicity](one-prescribed-power-of-a-slope-of-the-ordinary-subset-sum-grid.md#a-uniform-upper-bound-for-the-mahler-measure-of-a-marked-lift)

For every $`J`$, an irreducible factor of $`P(X^J)`$ vanishing at $`w_J`$ gives an algebraic unit $`\Omega`$ reducing to $`w_J`$. We may identify $`\Omega^J`$ with $`u`$. For every dyadic $`j\mid J`$, the corresponding intermediate root $`\omega=\Omega^{J/j}`$ has $`\omega^j=u`$ and reduces to $`w_j`$. Along the tower over $`K`$ each degree is one or two times the preceding degree. If the final relative degree reaches eight, choose the first $`j`$ with $`[\mathbb Q(\omega):K]=8`$. Then $`j\ge8`$, $`[\mathbb Q(\omega):\mathbb Q]=8d`$ and $`j\log M(\omega)=8H`$ by the absolute-height formula.

Every intermediate root of relative degree at most eight satisfies $`j\ll(\log(3d)/\log\log(6d))^3`$, with an absolute implied constant. Apply Dobrowolski's theorem to this nontorsion integral unit of degree at most $`8d`$ and log Mahler measure at most $`8H/j`$, increasing the constant at bounded degrees. Consequently uniformity in $`J`$ requires only polylogarithmically many candidate intermediate exponents. [Dobrowolski's bound](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/34/4/102213/on-a-question-of-lehmer-and-the-number-of-irreducible-factors-of-a-polynomial)

## An eight-dimensional extension and two disjoint copies of its binary words

For the degree-eight step in the tower put $`F=\mathbb Q(\omega)`$. For each $`0\le i<8`$ take an independent width-$`m`$ fair binary sum $`s_i`$ at $`u`$. Let $`\nu`$ be the native law of $`\sum_{i<8}\omega^i s_i`$. The eight coordinates are independent over $`K`$ as vectors, so a collision of two such sums is exactly a collision in each coordinate. The fair native collision estimate gives

```math
 \sum_b\nu(b)^2\le e^{-8mG(H)}\le e^{-1.424m}.
```

At every embedding $`\sigma`$ the native sums have modulus at most $`8m\max(1,|\sigma\omega|)^{j(m-1)+7}`$. Their real coordinate box, with both coordinates counted at a complex place, has volume in products of radii bounded by

```math
 V\le (8m)^{8d}\exp\!\big((j(m-1)+7)\log M(\omega)\big)
    \le \exp(8mH+o(m))\lt X^2 .
```

The absolute field discriminant $`\Delta_F`$ and the absolute discriminant of the minimal polynomial of $`\omega`$ are both $`X^{o(1)}`$. Indeed for a monic separable degree-$`D`$ polynomial the squared Vandermonde determinant and Hadamard's inequality give $`|\mathop{\mathrm{disc}} P|\le D^D M(P)^{2(D-1)}`$; here $`D=8d=O(\sqrt m)`$. Thus the ring map at $`w_j`$ comes from a degree-one prime ideal of the maximal order: the index of the order $`\mathbb Z[\omega]`$ is coprime to every prime in the dyad.

Apply the rectangular large sieve over $`F`$ to the law $`\nu`$. If $`E_{\mathfrak p}=\sum_{a\in\mathbb F_p^\times}|\widehat\nu_{\mathfrak p}(a)|^2`$ at a degree-one prime ideal, then for an absolute $`C`$ it gives

```math
 \sum_{X\le p<2X}\sum_{N\mathfrak p=p}E_{\mathfrak p}
 \le C^{8d}(V+\Delta_F X^2)\sum_b\nu(b)^2
 \le X^{2-1.424/(2\log 2)+o(1)} .
```

Here $`m=(\log X)/(2\log2)+O(1)`$. The exponent preceding $`o(1)`$ is below $`0.973`$. There are at most $`e^{O(r)}`$ signed hosts, polynomially many factors per host, polylogarithmically many exponents $`j`$, and at most $`jd`$ factors of $`P(X^j)`$ per exponent. Sum over the lists of possible fields and laws satisfying the established numerical bounds. Excluding all rational primes at which any resulting $`E_{\mathfrak p}>X^{-0.01}`$ removes $`O(X^{0.99})`$ primes. [Degree-uniform rectangular large sieve, estimate (2)](../../solved-conjectures/research/lehmer-mahler-measure/simultaneous-pointwise-mixing-at-prime-reductions-of-small-measure-units.md#a-rectangular-large-sieve-with-the-discriminant-visible)

The law at $`w_j`$ is realized in the word of length $`Jm`$ at $`w_J`$ on the sites $`Jh+(J/j)i`$ for $`0\le h<m`$, $`0\le i<8`$. A second copy uses the same sites with a fixed positive shift. If $`j<J`$ take shift one; the first residues are multiples of $`J/j\ge2`$ and the extra copy fits within the $`J`$ sites of each period. If $`j=J`$ take shift eight; here $`J\ge16`$. The two sets of sites are disjoint. Their laws differ only by a nonzero scalar, which permutes Fourier frequencies. For their independent fair sums, Cauchy–Schwarz and Fourier inversion bound the relative pointwise error of the convolution by $`E_{\mathfrak p}\le X^{-0.01}`$. Adding all remaining independent bits preserves the bound. This proves full coverage and the representation estimate, including when $`J`$ grows.

## Recovering the three degrees below coverage

If $`e=[\mathbb Q(\Omega):K]\le4`$, then $`e\in\{1,2,4\}`$, $`J\log M(\Omega)=eH`$ and $`J`$ is bounded polylogarithmically in $`m`$ as above. Every nonzero difference of the native width-$`Jm`$ words has absolute norm at most $`(Jm)^{ed}\exp(e m H)<p`$ since $`eH<0.816<2\log2`$. Thus reduction preserves the complete binary partition. The directions $`1,\Omega,\ldots,\Omega^{e-1}`$ are independent over $`K`$ and their $`e`$ sets of sites of the form $`J h+i`$ each yield a copy of $`S`$. The embedding box upper bound and these independent lanes give

```math
 e\log|S|\le\log|T_J|\le e m H+O(ed\log(2Jm)) .
```

Since $`\log|S|\ge mG(H)`$ and $`\log|S|\ge0.18m`$, the upper bound is at most $`e(1+0.00283/0.18+o(1))\log|S|`$, hence at most $`1.016e\log|S|`$ for all large dyads. These three intervals are disjoint; each ends below $`\log p`$. The norm of $`\Omega`$ to $`K`$ gives $`\eta`$ and the asserted small unit exactly. All compatible choices of native roots give the same classification, since the alternatives are distinguished by this one observed cardinality.

If the Mahler infimum $`H_*`$ is positive, the nonfull alternative requires $`J H_*\le J[K:\mathbb Q]h(\eta)=eH<0.816`$. Conversely, if $`H_*=0`$, fix $`J`$ first. The construction from a power-stable unit gives a fixed source $`u`$ with $`0.19<\log M(u)<0.190001`$ and a root $`v^J=u`$ inside its own field. Its positive-density degree-one reductions have the required order and canonical root and give $`|T_J|\le|S|^{1.013}`$. The additional prefix cap holds eventually by the fixed-field bound $`\log|A_r(u)|\le r\log M(u)+O_u(\log(2r))`$. This proves the full-coverage equivalence. The same argument transfers the additional stride and sparse-site conditions of that construction. [Fixed-source construction and numerical bounds](how-filling-in-the-missing-powers-expands-ordinary-subset-sums-in-a-prime-cycle.md#two-ordinary-counts-with-a-gap-between-exponents)

## Which level first covers

If the Mahler infimum is zero, every specified dyadic $`J_0\ge16`$ occurs as the **first** fully covering level, on a positive fraction of primes in each sufficiently large dyad. Write $`J_0=8\cdot2^a`$, $`a\ge1`$. In the fixed-source construction take the small power-stable unit $`\beta`$ primitive modulo torsion and choose $`k`$ with exact two-adic valuation $`a`$ and $`0.19<k\log M(\beta)<0.190001`$. This choice is possible since consecutive allowed exponents differ by $`2^{a+1}`$. At the chosen primes the reduction of $`\beta`$ has odd order coprime to $`k`$. For $`u=\beta^k`$ the canonical $`J`$th root then has a compatible native lift of relative degree

```math
                e_J=\max(1,J/2^a).
```

For $`J\le2^a`$ use $`\beta^{k/J}\in K`$. For larger $`J`$ take a $`(J/2^a)`$th root of $`\beta^{k/2^a}`$. The norm of this root raised to $`J/2^a`$ equals $`\beta^{(k/2^a)e_J}`$, with $`e_J`$ temporarily denoting the relative degree. Since $`k/2^a`$ is odd and the free unit vector of $`\beta`$ is primitive, $`J/2^a`$ divides $`e_J`$. This proves the degree formula and the irreducibility of the binomial defining the root over $`K`$. Its monicity allows the reduction sending the root to the canonical one in the odd-order group. At each earlier level the degree is at most four. The native norm upper bound then gives $`|T_J|<p`$ also for $`J=1,2,4,8`$. At $`J_0`$ the degree is eight and full coverage follows. The later dyadic words contain the earlier ones by taking every other site.

There are unconditional examples of coverage in the stated size window. Take the real Salem root $`u\simeq1.216391661`$ of $`X^{10}-X^6-X^5-X^4+1`$. Its log measure is between $`0.1958`$ and $`0.1960`$, so its support rate lies strictly between $`0.18`$ and $`0.20`$ by the Gaussian bound and the embedding box. It is nonsquare in its field $`K=\mathbb Q(u)`$. Indeed the polynomial of $`u+u^{-1}+2`$ equals $`B(T)=T^5-10T^4+35T^3-50T^2+24T-1`$. The elementary trace test for a small reciprocal square would give $`B\equiv\mathcal G(B_0)\pmod4`$, where $`B_0=T^5+T^3+1`$ and $`\mathcal G`$ squares polynomial roots. Direct expansion gives $`B-\mathcal G(B_0)\equiv2T^3+2T^2\pmod4`$. Also $`K`$ has a real embedding with $`u>0`$, so its only torsion units are $`\pm1`$ and $`-u`$ cannot be a square. The unit vector of $`u`$ is therefore indivisible by two modulo torsion. The same norm argument gives relative degree $`J`$ at every dyadic level. Positive-density odd-order degree-one reductions, after discarding small orders and the sieve exceptions, consequently give pointwise near-uniform coverage for all $`J\ge16`$ simultaneously. [Salem polynomial and root, Table 1](https://projecteuclid.org/journals/rocky-mountain-journal-of-mathematics/volume-26/issue-3/Small-Salem-Numbers-Exceptional-Units-and-Lehmers-Conjecture/10.1216/rmjm/1181072040.full) · [Trace test modulo four](dyadic-tests-for-a-square-root-of-a-small-reciprocal-unit.md#an-explicit-test-modulo-four)

The remaining finite-group question is whether one fixed dyadic root level gives full coverage at every retained mark on a density-one set of primes.
