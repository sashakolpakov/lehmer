# How many distinct subset sums survive at the predicted covering width

At an odd prime $`p`$ let $`Y_j(x)`$ count the residues obtained by summing subsets of $`1,x,\ldots,x^{j-1}`$ for $`x\in\mathbb F_p^\times`$. Write $`n=\lceil\log_2p\rceil`$, $`Y=Y_n(x)`$, $`g=(\log Y)/n`$ and $`m=\min\{j:Y^j\ge p^n\}`$. All unspecified logarithms are natural. The width $`m`$ predicts when the initial exponential rate would fill the field.

A single test that uses only $`p,Y_n,Y_m`$ suffices. Put $`l(n)=\lceil\log_2\log_2(2n)\rceil`$. Keep the multiplier if

~~~math
                               n^{l(n)}Y_m(x)\ge p .                     \tag{A}
~~~

A uniform positive lower bound on $`g`$ over these multipliers would prove the full gap. Conversely a failure supplies passing multipliers of arbitrarily small rate. One may use any prescribed integer $`l(n)\to\infty`$ with $`l(n)=O(\log n)`$ in this assertion. For a fixed Salem number below $`\sqrt2`$, the exponent of the actual loss $`p/Y_m`$ in powers of $`n`$ is determined exactly below. It recovers the algebraic degree by rounding.

There is an alternative test whose tolerance depends on the observed rate. Use the following exact integers.

~~~math
  v=\lceil\log_2 Y\rceil,\qquad B=2^{\lfloor n^2/v^2\rfloor},
       \qquad Y_m(x)^B\ge p^{B-1}.                                     \tag{1}
~~~

A uniform positive lower bound for $`g`$ just at the multipliers passing (1) is equivalent to the full gap. **On either passing set separately, and hence also on their intersection, we can prove**

~~~math
          \liminf_{p\to\infty}g\log n\ \ge\ \frac{\pi^2}{6e}.
                                                                            \tag{2}
~~~

There is no order condition. The ordinary full-support test with $`B=2^{\lfloor n\log2/\log Y\rfloor}`$ gives a leading coefficient $`(\log2)^2`$ instead. The stronger filter still detects any failure of a uniform gap. [Two-width estimates and the ordinary test](a-two-width-support-test-for-geometric-subset-sums.md)

The arithmetic step counts collisions after choosing just **one word for each distinct algebraic sum**. It yields another concrete conclusion. At a fixed nontorsion algebraic unit with binary support rate $`s>0`$, the first width with $`p/(\log p)^{1+\tau}`$ occupied residues is asymptotic to $`(\log p)/s`$ for every $`\tau>0`$, at every scalar root outside a set of primes of relative density zero. The upper bound on this width includes a saving of $`(1+\tau)\log\log p/s`$ against $`(\log p)/s`$. No rate of convergence to $`s`$ at the fixed unit is assumed.

## The sieve for representative words

Fix a nontorsion unit $`\alpha`$ of degree $`d`$ and logarithmic Mahler measure $`H`$. Write $`K_j`$ for its number of distinct algebraic binary sums at width $`j`$. Concatenation gives

~~~math
          s=\lim_{j\to\infty}\frac{\log K_j}{j}
           =\inf_{j\ge1}\frac{\log K_j}{j},\qquad 0\lt s\le H .
~~~

There is an expanding conjugate. On every $`l`$-th site with its modulus to power $`l`$ at least two, leading-term dominance gives distinct binary sums, proving positivity. The upper bound comes from covering the conjugate coordinates by boxes of diameter less than one and using the nonzero integral norm of a difference. It gives $`K_j\le(6j)^d e^{jH}`$.

At a fixed width $`j`$, choose one binary word per algebraic sum, sample two of these representatives independently and uniformly, and let $`c_{p,x}`$ be their collision probability after reduction at a scalar root $`x`$ of the minimal polynomial. In a dyad $`X<p\le2X`$ one has

~~~math
  \sum_{X\lt p\le2X}\ \sum_x (c_{p,x}-1/K_j)\log p
                              \le d\log j+(j-1)H .                       \tag{3}
~~~

For each distinct pair let $`W`$ be its signed difference polynomial. Its value at $`\alpha`$ has nonzero integral norm of absolute value at most $`j^d e^{(j-1)H}`$. If the pair agrees at $`l`$ distinct roots modulo $`p`$, then $`p^l`$ divides this norm: multiplication by $`W`$ on the integral power basis has nullity at least $`l`$ modulo $`p`$. One may see this by mapping onto the evaluations at these distinct roots, or by taking the gcd with the minimal polynomial in the residue field. Smith normal form gives the divisibility. Sum over prime divisors of the norm and average the pair bound. The diagonal contributes exactly $`1/K_j`$. In particular when $`j=O_\alpha(\log X)`$ the sum of the excess probabilities without the logarithmic weights is $`O_\alpha(1)`$. Also $`Y_j(x)\ge1/c_{p,x}`$ by Cauchy–Schwarz. [Earlier use of representative words for transfers below a prescribed support cutoff](../../research/lehmer-mahler-measure/exact-word-relations-from-a-reflected-resultant-bound.md)

For an exact example take $`\alpha^2=\alpha+1`$, $`\alpha>1`$, and $`16<p\le32`$. There are $`K_5=20`$ and $`K_6=33`$ algebraic sums. The primes with scalar roots are $`19,29,31`$, each with two roots. At each of those roots the measured second width is six. The support counts $`Y_6`$ are $`19,29,27`$, respectively. Counting the ordered pairs of distinct algebraic sums that agree after reduction, across the two roots, gives $`64,16,24`$ respectively. Thus the left side of (3) at $`j=6`$ is exactly $`(64\log19+16\log29+24\log31)/1089`$. These counts can also be obtained by testing the divisors of $`|a^2+ab-b^2|`$ for the $`33\cdot32`$ nonzero differences $`a+b\alpha`$.

Fix $`\tau>0`$, put $`A=2X/(\log X)^{1+\tau}`$, and take $`j=\lceil\log(2A)/s\rceil`$ so that $`K_j\ge2A`$. At most $`O_{\alpha,\tau}(A)`$ prime–root pairs have $`Y_j(x)<A`$, since each would contribute more than $`1/(2A)`$ to the unweighted excess in (3). This also bounds the number of exceptional primes. For every other prime in the dyad and all its scalar roots, $`Y_j(x)\ge p/(\log p)^{1+\tau}`$. The first hitting width is at most

~~~math
    \frac{\log p-(1+\tau)\log\log p}{s}+O_{\alpha,\tau}(1).
~~~

For a lower bound at every reducing prime, $`Y_j(x)\le K_j=\exp(sj+o_\alpha(j))`$. Thus the first hitting width divided by $`(\log p)/s`$ tends to one outside the stated density-zero set. Here the dyadic exceptional count is $`o(X/\log X)`$. The threshold is a fraction of the field tending to zero.

## Testing any prescribed accuracy at the measured width

Now suppose $`H<\log2`$. At the natural width $`n`$, every modular collision lifts for all sufficiently large primes at all scalar roots, since $`n^d e^{(n-1)H}<p`$. Hence $`Y=K_n`$ and $`g\to s`$ from above, with weak inequality. Fix $`0<\delta<1`$. Outside $`O_{\alpha,\delta}(X^{1-\delta})`$ primes of each sufficiently large dyad, **every** scalar root satisfies

~~~math
                              Y_m(x)\ge p^{1-\delta}.                    \tag{4}
~~~

Indeed $`j=\lfloor(1-\delta/3)\log X/s\rfloor\le m`$ throughout the dyad eventually. Then $`K_j\ge e^{-s}X^{1-\delta/3}`$. A root failing (4) contributes at least $`(2X)^{-(1-\delta)}-1/K_j\gg_\delta X^{-(1-\delta)}`$ in (3) without weights. This proves the claim.

More generally, let the integer $`B(n,Y)\ge2`$ be bounded above on all data for which $`g`$ lies in any fixed compact subinterval of $`(0,\log2]`$. It can grow arbitrarily fast as $`g\downarrow0`$. If the full gap fails, choose units with $`H\to0`$. At each fixed source, first bound $`B`$ as $`g\to s>0`$, then apply (4) with a fixed $`\delta`$ below the reciprocal bound. Completely split primes have positive relative density for this fixed field, and roots of order at most $`p^{1/3}`$ can be discarded at relative density zero by the usual norm sieve. Thus arbitrarily slow source rates give arbitrarily large primes passing $`Y_m^B\ge p^{B-1}`$. This order of choosing the source and then the primes is essential. For the converse, any sequence of passing marks with $`g\to0`$ has $`\log Y_m\ge(\log p)/2`$ and order $`r`$ satisfying $`r/(ng)\to\infty`$: otherwise repetition in the $`r`$ exponent classes gives $`\log Y_m\le r\log(1+m/r)=o(\log p)`$. The dissociation-rank inverse then gives nontorsion units of log measure $`O(g)`$. Formula (1) meets the boundedness requirement because $`v\ge ng/\log2`$. [Order reduction and measured-rank inverse](a-two-width-support-test-for-geometric-subset-sums.md#why-this-restriction-suffices) · [Split-prime construction](the-first-extra-collision-and-the-growth-of-a-slow-prime-word.md#a-restriction-on-possible-counterexamples-using-only-the-finite-group)

## A tolerance depending only on the bit width

Let $`u`$ be the number of conjugates of the fixed unit on the unit circle, with each member of a complex pair counted separately. At every width

~~~math
              sj\le\log K_j\le sj+u\log(j+1)+O_\alpha(1).              \tag{5}
~~~

Indeed a decomposition of an endpoint into blocks of widths $`k,l`$ differs from a fixed decomposition by a carry $`c=\alpha^{-k}(a'-a)=b-b'`$ between two prefix and two suffix sums. The two expressions bound its conjugates by a geometric series of constant size at every off-circle embedding, using the first expression at an expanding place and the second at a contracting place. At a neutral embedding $`|c|\le\min(k,l)`$. These algebraic integers occupy at most $`C_\alpha(1+\min(k,l))^u`$ cells of diameter less than one in each coordinate. This also bounds the multiplicity of the decomposition. Concatenating $`v`$ equal blocks of width $`j`$ gives $`K_{vj}\ge K_j^v/[C_\alpha(1+j)^u]^{v-1}`$. Take logarithms, divide by $`v`$ and let $`v`$ tend to infinity. [Two-block carry bound in every signature](../2026-12-12/how-two-block-carries-bound-the-upper-edge-of-the-ordinary-graph.md#the-size-of-the-carry-set-at-a-fixed-source)

For $`H<\log2`$ we therefore have $`ng=ns+O_\alpha(\log n)`$, which gives $`ms\ge\log p-(u\log2/s)\log n-O_\alpha(1)`$. To check the coefficient, use $`Q=\log p=n\log2+O(1)`$ and $`1-s/g=(g-s)/g\le(g-s)/s`$. Put $`D=u\log2/s`$. A single width $`j=\lfloor(\log X-D\log\log X-C_\alpha)/s\rfloor`$ lies below $`m`$ throughout a sufficiently large dyad with $`C_\alpha`$ chosen sufficiently large. It satisfies $`K_j\gg_\alpha X/(\log X)^D`$. For any fixed $`L>\max(1,D)`$, a scalar root with $`Y_m<p/(\log p)^L`$ would contribute at least a constant times $`(\log X)^L/X`$ in (3) without weights. Thus outside $`O_{\alpha,L}(X/(\log X)^L)`$ primes, all scalar roots satisfy that bound on their deficit, $`p/Y_m\le(\log p)^L`$. The exponent $`L`$ is allowed to depend on the fixed source. Every diverging $`l(n)`$ eventually absorbs it, proving that (A) contains witnesses of any failure, on a positive proportion of primes in each sufficiently large dyad for each source. The order argument used for (1) applies to (A) because $`l(n)\log n=o(\log p)`$.

## Exact recovery of a Salem degree from the two counts

Suppose $`1<\lambda<\sqrt2`$ is a fixed Salem number of degree $`d`$. Its fixed-width binary support satisfies $`K_j\asymp_\lambda j^{d-2}\lambda^j`$. The upper estimate counts the embedding box and the lower estimate uses the represented inner box in the Salem order. Thus $`s=H=\log\lambda`$ and $`ng=nH+(d-2)\log n+O_\lambda(1)`$ at every sufficiently large prime having a scalar root. [Binary support asymptotic for small Salem numbers](../2026-12-14/the-least-rational-denominator-for-counts-of-ordinary-sumsets.md#the-unchanged-binary-alphabet-at-a-small-salem-number)

Write $`D_\lambda=(d-2)(\log2/H-1)>1`$. Since $`m=\lceil Q/g\rceil`$ and $`Q=n\log2+O(1)`$, expansion of $`H/g`$ gives

~~~math
         mH=Q-\frac{(d-2)\log2}{H}\log n+O_\lambda(1),
         \qquad K_m\asymp_\lambda p\,n^{-D_\lambda}.                    \tag{6}
~~~

The quadratic remainder in this expansion is $`O_\lambda((\log n)^2/n)`$. The second estimate uses $`\log m=\log n+O_\lambda(1)`$.

In fact $`Y_m(x)/K_m\to1`$ at every scalar root outside a relative-density-zero set of primes. On a dyad $`n`$ takes at most two values. For each such $`n`$, $`g`$ is a fixed native value tending to $`H>0`$, so there are only $`O_\lambda(1)`$ possible $`m`$ as $`Q`$ varies over an interval of length $`\log2`$. For a possible width $`j=m`$, the loss $`1-Y_j/K_j`$ is at most $`K_j(c_{p,x}-1/K_j)`$ by Cauchy–Schwarz. Summing (3) across these widths with (6), the number of prime–root pairs where the loss exceeds $`\epsilon`$ is $`O_\lambda(X/[\epsilon(\log X)^{D_\lambda}])`$. Take $`\epsilon=(\log X)^{-(D_\lambda-1)/2}`$.

Consequently, using only $`p`$ and the two support counts, the nearest integer to

~~~math
          2+\frac{g}{\log2-g}\,\frac{\log(p/Y_m(x))}{\log n}           \tag{7}
~~~

**equals $`d`$** at all sufficiently large primes outside this exceptional set and at all their scalar roots. In (7) the real estimate differs from $`d`$ by $`O_\lambda(1/\log n)`$ before rounding. The zero-density set is taken among all primes, and primes with a scalar root have positive density. Having recovered $`d`$, select the degree-$`d`$ Salem number below $`\sqrt2`$ closest to $`e^g`$ in logarithmic distance. There are finitely many candidates since their monic polynomial coefficients are bounded by $`\sqrt2\binom{d}{i}`$. The fixed source is eventually selected uniquely since $`g\to\log\lambda`$. This is a fixed-source identification theorem; its onset can depend on $`\lambda`$.

For the degree-ten Lehmer number the exponent $`D_\lambda`$ is about $`26.1541`$. More generally a fixed upper bound $`L<D_\lambda`$ in a putative requirement $`p/Y_m\le n^L`$ would exclude this Salem source already in characteristic zero, by (6) and $`Y_m\le K_m`$. If Salem numbers approach one, these exponents are unbounded. Formula (A) accommodates them without specifying a degree ceiling.

## The unconditional rate on the passing set

In the power-row collision bound of the two-width estimate one may take $`\sigma=\pi^2/(2e)`$ in $`\log K_N\ge NH(1-Ce^{-\sigma/H})`$ for all sufficiently small $`H>0`$. Choose the *integer* $`r`$ nearest to $`1/(2H)`$ in that proof. Its stride construction works for every positive integer $`r`$, and its theta estimate for the collision of $`r`$ independent copies is valid for each such $`r`$. Now $`t=rH=1/2+O(H)`$ and $`te^{-2t}=1/(2e)+O(H^2)`$, since the derivative at $`1/2`$ vanishes. Thus $`e^{-\pi^2 r e^{-2t}}\le C e^{-\sigma/H}`$. All other estimates in that proof use $`t`$ bounded away from zero and infinity. [Collision proof and its theta estimate](a-two-width-support-test-for-geometric-subset-sums.md#the-exponential-error-in-the-native-support-estimate)

If a sequence violated (2), pass to a subsequence with $`c=\limsup g\log n<\sigma/3`$. Necessarily $`g\to0`$. The support-deficit estimate with the improved $`\sigma`$ supplies a marked degree $`d\ge1`$ with

~~~math
          \liminf \frac{g}{d}(\log p-\log Y_m)
                    \ge (\log2)\log3-c>0 .
~~~

It uses three groups of power rows and applies at every order. On the other hand $`ng\ge\log2`$ and $`v\le ng/\log2+1\le2ng/\log2`$, so $`B\ge\tfrac12\exp((\log 2)^3/(4g^2))`$. Since $`\log n=O(1/g)`$ and $`\log p=O(n)`$, (1) forces $`\log p-\log Y_m\le(\log p)/B\to0`$. This gives the contradiction for (1). For (A), the case of a cyclotomic marked factor in the deficit proof has $`\log Y_m=o(\log p)`$ and cannot pass. For a nontorsion marked factor that proof gives $`H=O(g)`$. Voutier’s lower bound $`H>2/\log^3(3d)`$ implies $`d\ge\exp(c' g^{-1/3})/3`$ for an absolute $`c'>0`$. Thus $`(g/d)l(n)\log n=o(1)`$ when $`l(n)=O(\log n)`$ and $`g\log n`$ stays bounded. This contradicts the same positive deficit and proves (2) for (A) as well. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4) · [Support-deficit estimate (5)](a-two-width-support-test-for-geometric-subset-sums.md#a-support-deficit-at-the-second-width)

The lower bound (2) still decays as $`1/\log n`$ for the rate $`g`$. A bound on $`g`$ by a positive constant throughout the passing set remains open.
