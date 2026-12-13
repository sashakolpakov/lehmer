# When two slow multipliers have nearly all residues as mixed binary sums

Fix $`0<\delta<1/2`$. At an odd prime $`p`$ put $`n=\lfloor\log_2p\rfloor`$, $`L=\lfloor\sqrt n\rfloor`$. Write $`S_n(x)`$ for the binary subset sums of the first $`n`$ powers of $`x`$, starting at one. Call $`x`$ slow if $`|S_n(x)|\le p^\delta`$ and $`\mathrm{ord}_p(x)>p^{1/3}`$. For a density-one set of primes the known inverse theorem assigns every slow mark an irreducible nontorsion unit polynomial whose degree is below $`n`$, whose Mahler measure is bounded in terms of $`\delta`$, and whose root has the same binary equality partition at width $`n`$. The polynomial is unique within the common slow-source catalogue. Retain the marks of assigned degree greater than $`C_\delta L(\ln(2L))^{18}`$, with a sufficiently large constant. [Catalogue, exact partitions and exceptional-pair budget](a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md#apply-the-count-to-a-single-cyclic-group)

For two retained marks let $`R_p(x,y)`$ be the number of ordinary binary sums on the labeled grid $`x^i y^j`$, $`0\le i,j<L`$. On a density-one set of primes, simultaneously for every pair, at least one of the following holds.

* The grid has $`R_p(x,y)\ge p^{1-O_\delta(1/\sqrt{\ln(2n)})}`$.
* There exist coprime nonzero integers $`a,b`$ and $`t\mid p-1`$ for which $`x^ay^b`$ has exact order $`t`$ and $`\varphi(t)\max(|a|,|b|)\le L-1`$.

Write $`D_p(x)`$ for the number of retained partners failing the displayed growth bound, with the same implied constant throughout. Let $`I_x=(p-1)/\mathrm{ord}_p(x)`$ and $`T_L(I)=\#\{d\le L:d\mid I\}`$. On these primes one has

```math
 D_p(x)\ll L^3,\qquad
 D_p(x)\ll L^2 T_L(I_x)
         \sum_{\substack{t\mid p-1\\\varphi(t)<L}}\frac1{\varphi(t)} .
 \tag{1}
```

For dyadic prime means on the good set, the mean of $`\max_x D_p(x)/T_L(I_x)`$ is $`O(\ln X)`$, and the mean of $`\max_x D_p(x)`$ is $`O(\ln X\ln\ln X)`$, with an empty maximum zero. In particular the normalized bound is unweighted for primitive-root anchors. A set of retained marks in which every distinct pair fails the grid growth bound has size at most $`1+\max_xD_p(x)`$. The individual small-support hypothesis alone does not impose this pairwise condition.

## A simultaneous transfer for random words

On a dyad $`X<p\le 2X`$, the common source catalogue, including all conjugates, has size $`\exp(O_\delta(n/\ln(2n)))`$, uniformly over the at most two possible widths. Let $`(\alpha,\beta)`$ run through its ordered pairs. For each such pair consider a random integral polynomial $`W`$ in two variables. Its distribution can depend on the pair and on the width. In the applications below both separate degrees are at most $`n`$, and every coefficient has absolute value at most one. Every nonzero value $`W(\alpha,\beta)`$ has nonzero integral norm in $`\mathbb Q(\alpha,\beta)`$ with log absolute value $`O_\delta(n^3)`$, by the degree bound $`n^2`$, the fixed bound on all conjugate moduli and the number of terms. Consequently at most $`O_\delta(n^3)`$ dyadic primes can divide this norm. This holds for each draw, without counting the possible words.

Average this bound over the draw and sum over the catalogue pairs. One may also select any polynomial number of distributions per pair. Outside a fraction $`O_\delta(\exp(-c n/\sqrt{\ln(2n)}))`$ of the dyadic primes, for every pair and every selected distribution, the probability that $`W(\alpha,\beta)\ne0`$ but $`W(x,y)=0`$ at a common reduction is

```math
              \le X^{-1}\exp(O_\delta(n/\sqrt{\ln(2n)})).
              \tag{2}
```

Indeed charge a dyadic prime whenever it divides the nonzero norm and apply Markov to the sum of the charges. For any slow residues choose lifts above one prime in a splitting field of the catalogue; the estimate controls these choices simultaneously. Thus a pair of independent words with probability $`r`$ of equal native readings has modular collision probability at most $`r`$ plus (2). Cauchy–Schwarz bounds the modular support below by the reciprocal. The inverse theorem's other exceptions and this new exceptional set have dyadic relative density tending to zero.

## A degree filter using only the prime-field word

There is a sufficient test for the retained-degree condition in terms of $`K_j(x)=|S_j(x)|`$. For any $`D\ge2`$, if all bits remain distinct at $`j=\lceil C D\ln(2D)\rceil`$ positions, every assigned slow source has degree greater than $`D`$, uniformly at large primes on the good set. Conversely, when $`D\le n`$, an assigned degree greater than $`D`$ implies $`K_D(x)=2^D`$ by equality of the native and modular binary partitions. Thus both the grid and a sufficient filter for using it are finite-group measurements.

Indeed throughout $`\delta<1/2`$ the assigned unit has $`H=\ln M(\alpha)<\ln\sqrt3`$ for all large primes. At $`H\ge\ln\sqrt3`$ the native fair-word collision bound from the reflected Gaussian gives $`n^{-1}\ln K_n(\alpha)\ge\ln(\Theta(1)/\Theta(3))>\ln(3/2)`$. Here $`\Theta(t)=\sum_{r\in\mathbb Z}e^{-tr^2}`$, $`\Theta(1)>5/3`$ and $`\Theta(3)<10/9`$. This contradicts $`n^{-1}\ln K_n(\alpha)\le\delta (\ln p)/n<(\ln2)/2+o(1)`$. [Reflected bound at one stride](how-close-the-quadratic-character-test-comes-to-the-exact-mahler-threshold.md#the-finite-width-restriction)

For a degree-$`d`$ unit with this cap, the archimedean box gives $`K_j(\alpha)\le (C_0j)^d e^{jH}`$ with an absolute $`C_0`$. Use coordinate radii $`j\max(1,|\sigma\alpha|)^{j-1}`$, counting complex planes twice. A nonzero difference has absolute norm at least one. After division by the coordinate radii, distinct outputs have sup distance at least their product to the power $`-1/d`$. Packing in the product of fixed disks and intervals proves the bound. A binary-dissociated prefix in the field also has $`K_j(\alpha)=2^j`$ under any lift. Consequently $`j\ln(2/\sqrt3)\le d\ln(C_0j)`$, contradicting $`d\le D`$ at the stated choice of $`j`$ with a sufficiently large absolute $`C`$.

## The height bound on a mixed collision

If all $`2^{L^2}`$ binary grid words at $`(\alpha,\beta)`$ are distinct, the native collision probability of two fair words is $`2^{-L^2}=p^{-1+O(1/\sqrt n)}`$. Equation (2) gives the first conclusion. Otherwise some nonzero integral polynomial of bidegree at most $`(L-1,L-1)`$ vanishes. Choose a rational irreducible Laurent factor through the point. Its torus curve has degree at most $`2(L-1)`$ in the projective embedding by $`(1,X,Y)`$. The logarithmic projective height of $`(1,\alpha,\beta)`$ is at most the sum of the two absolute heights, hence at most $`2H_\delta/\min(\deg\alpha,\deg\beta)`$ for the catalogue log-measure cap $`H_\delta`$.

Amoroso and Viada's Theorem 1.1 on rational torus subvarieties gives a lower height bound off the torsion cosets contained in this curve. In dimension two on a rationally irreducible curve defined by a polynomial of degree at most $`D`$ the bound is $`1/[D(935\cdot2^5\ln(4D))^{18}]`$. The retained degree cutoff puts the point below that bound. It is nontorsion in both coordinates, so it lies on a one-dimensional torsion coset contained in the curve. Such a coset has equation $`X^aY^b=\zeta_t`$ with $`(a,b)=1`$ and $`\zeta_t`$ of exact order $`t`$. Both exponents are nonzero. [Amoroso and Viada, Theorem 1.1](https://iris.unito.it/retrieve/0630f714-d1ca-4a2c-bf92-9b8e6623c880/Commentarii3.pdf#page=2)

All Galois conjugates of this binomial divide the original grid relation in the Laurent ring. Their product has exponent widths $`\varphi(t)|a|,\varphi(t)|b|`$ in the two coordinates. Coordinate widths add under multiplication, by treating a Laurent polynomial as a polynomial in that coordinate over the other coordinate's rational function field. This proves the bounds on $`a,b,t`$. Also $`t\le 2L^2`$ by $`\varphi(t)\ge\sqrt{t/2}`$. For large $`p`$, reduction preserves exact order $`t`$ since $`p\nmid t`$. The resulting element belongs to $`\mathbb F_p^\times`$, proving $`t\mid p-1`$.

The ordinary grid also detects a short relation in the opposite direction. If $`x^a y^b=1`$ with $`0<\max(|a|,|b|)<L`$, then at every prime

```math
 R_p(x,y)\le 2^{L^2}
   (3/4)^{(L-|a|)(L-|b|)/2}.
```

Indeed the index pairs separated by $`(a,b)`$ give $`(L-|a|)(L-|b|)`$ edges on disjoint finite paths. A matching takes at least half the edges. Each matched pair of equal field elements gives at most three sums for its four bit patterns. In particular any relation with both exponents at most $`(1-\epsilon)L`$ in absolute value costs a positive fraction of the grid exponent. Conversely the torsion-curve alternative produces an exact modular relation with both exponents at most $`Lt/\varphi(t)\ll L\ln\ln(3L)`$ using $`t\le2L^2`$ and the standard totient bound. Thus on the retained marks a fixed fractional loss detects an exact modular dependence at the grid scale up to a factor $`O(\ln\ln(3L))`$. [Totient estimate, Rosser and Schoenfeld, Theorem 15](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.full)

## Counting the exceptional partners

Write $`N=p-1`$ and work with exponents relative to a generator of $`\mathbb F_p^\times`$. Fix $`x=g^w`$ and put $`y=g^v`$. For each order $`t`$, each one of its $`\varphi(t)`$ possible phases is $`g^s`$. Put $`A=\lfloor(L-1)/\varphi(t)\rfloor`$. Reverse the signs of both exponents and the phase if necessary so $`1\le b\le A`$. For each $`b`$ let $`q=(b,N)`$. A solution of $`bv=s-aw\bmod N`$ requires $`aw=s\bmod q`$. If soluble, the latter restricts $`a`$ to one class modulo $`q/(q,w)`$. This modulus is at most $`b\le A`$, so at most $`3A(q,w)/q`$ choices in $`[-A,A]`$ qualify. Each has $`q`$ solutions for $`v`$. By $`(q,w)=(b,I_x)`$ and $`\sum_{b\le A}(b,I_x)\le A T_A(I_x)`$, this order contributes $`O(\varphi(t) A^2 T_A(I_x))`$. Summing gives (1)'s second estimate. Bounding the solutions directly by $`O(\varphi(t)A^3)`$ per order gives the first since $`\sum_{t\ge1}1/\varphi(t)^2<\infty`$.

For the prime averages replace $`L`$ everywhere by its dyadic maximum. All $`t`$ in the count are at most $`2L^2`$. Brun–Titchmarsh bounds the probability that $`v\mid p-1`$ by $`O(1/\varphi(v))`$ for $`v\le2L^3`$. The normalized bound now follows from the same convergent sum. For the unnormalized bound replace $`T_L(I_x)`$ by $`T_L(p-1)`$. The mean of the resulting arithmetic factor in (1) is at most a constant times

```math
 \sum_{d\le L,\ t\le2L^2}
 \frac1{\varphi(t)\varphi(\mathrm{lcm}(d,t))}
 \ll \sum_{d\le L}\frac1{\varphi(d)}
                   \sum_{e\mid d}\frac1{\varphi(e)}
 \ll\ln(2L).
```

Indeed $`\varphi(\mathrm{lcm}(d,t))=\varphi(d)\varphi(t)/\varphi((d,t))`$. Bound the numerator $`\varphi((d,t))`$ by the sum of $`\varphi(e)`$ over its common divisors. The bound $`\varphi(es)\ge\varphi(e)\varphi(s)`$ and the convergent square sum give the first inequality. Apply the same product bound at $`d=ev`$ and use $`\sum_{v\le L}1/\varphi(v)\ll\ln(2L)`$ for the second. The last standard bound follows by expanding $`v/\varphi(v)=\sum_{a\mid v}\mu(a)^2/\varphi(a)`$ and using the convergent sum $`\sum_a1/(a\varphi(a))`$.

## Repeating the observed binary set at the second multiplier

One can use the full ordinary support of the first mark. For any two slow marks with common reductions of catalogue lifts $`\alpha,\beta`$, put $`K=|S_n(x)|`$ and $`e=[\mathbb Q(\alpha,\beta):\mathbb Q(\alpha)]`$. On the same type of density-one set, for every $`1\le j\le\min(e,n)`$,

```math
 |S_n(x)+yS_n(x)+\cdots+y^{j-1} S_n(x)|
 \ge \big(K^{-j}+p^{-1}\exp(O_\delta(n/\sqrt{\ln(2n)}))\big)^{-1}.
 \tag{3}
```

For each distinct native reading in $`S_n(\alpha)`$ choose one binary representative. Their number is $`K`$ by the exact-partition inverse theorem. Draw $`j`$ independent representatives uniformly. The field independence of $`1,\beta,\ldots,\beta^{j-1}`$ makes all $`K^j`$ native evaluations distinct. Subtract an independent second draw and use (2) to obtain (3). This proof permits multiplicatively dependent lifts whenever their relative degree is large enough.

When $`\alpha,\beta`$ are multiplicatively independent, Pontreau's two-height inequality gives

```math
         e\gg_\delta \frac{\deg\beta}{(\ln(3n))^{26}}.
```

In fact for $`D=[\mathbb Q(\alpha,\beta):\mathbb Q]\le n^2`$ the height product is $`\gg1/(D(\ln(3D))^{26})`$, whereas $`h(\alpha)h(\beta)\le H_\delta^2/(\deg\alpha\deg\beta)`$. For any unrelated partner satisfying $`\deg\beta\ge C_\delta (\ln(3n))^{26}\lceil\ln p/\ln K\rceil`$, it therefore takes at most $`\lceil\ln p/\ln K\rceil`$ copies to reach $`p^{1-o(1)}`$ residues. This integer is at most $`n`$ at large primes because $`K\ge n+1`$ by repeated Cauchy–Davenport. The original-width dissociation bound actually gives $`\ln p/\ln K\ll(\ln(3n))^3`$ under the order hypothesis. A sufficient degree cutoff in this last test is consequently $`C_\delta(\ln(3n))^{29}`$. Both estimates concern sums formed from the observed ordinary supports. The unrestricted number of individually slow marks, and the sign of their full prime-field mean, remain open. [Pontreau, Corollary I.1](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=3) · [Original-width dissociation estimate](one-sparse-random-set-retains-nearly-every-binary-digit-at-all-high-order-marks.md)
