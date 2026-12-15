# When shifted products of four or six powers force binary growth

Let $`p`$ be an odd prime, let $`n=\lceil\log_2 p\rceil`$, and suppose $`x\in\mathbb F_p^\times`$ has order at least $`n`$. Let $`Y`$ be the number of distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$, and set $`g=(\log Y)/n`$. For a multiset $`I`$ of positive indices define the finite-field polynomial

~~~math
                  F_I(Z)=\prod_{i\in I}(Z-x^i).
~~~

The following tests each imply **$`Y>e^{n/55}`$ at the given prime**.

* Two different four-element multisets drawn from $`1,\ldots,5n`$ have the same values of $`F_I(1)`$ and $`F_I(2)`$. The second argument may also be $`2x^u`$ for any one integer $`0\le u\le5n`$.
* Two different six-element multisets drawn from $`1,\ldots,2n`$ have the same values of $`F_I(1)`$, $`F_I(2)`$ and $`F_I(-2)`$.

Repetitions are allowed, and no second prime is selected. In the contrapositive direction, for $`g\le1/55`$ the coordinatewise products of four entries of the list $`(1-x^i,2-x^i)`$ determine their index multiset. The three-coordinate list with the additional entry $`-2-x^i`$ has the same property for sixfold products on the stated range. This extends the [twofold product test for translated powers](when-three-points-on-a-line-force-exponential-cyclic-subset-growth.md#how-far-a-sparse-modular-equality-lifts).

## A bound on the number of coinciding evaluations

The underlying statement applies to $`h`$-element multisets in $`1,\ldots,m`$. Suppose $`g\le1/55`$. If

~~~math
       \frac{\log(2\cdot3^h)}{12}
               +\frac{19hm}{1000\log p}<1,                       \tag{1}
~~~

then for distinct $`I,J`$ with $`F_I(1)=F_J(1)`$,
the number of labels $`(s,u)`$, $`s\in\{-1,1\}`$ and $`0\le u\le m`$, for which $`F_I(2s x^u)=F_J(2s x^u)`$ satisfies

~~~math
      2\,\#\{(s,u):F_I(2s x^u)=F_J(2s x^u)\}\le h-3.          \tag{2}
~~~

In particular distinct two-element multisets cannot even agree at the first argument $`1`$. For four-element multisets a single additional match is impossible. For six-element multisets two additional matches are impossible.

Indeed the fixed-scale inverse estimate supplies one reciprocal nontorsion algebraic unit $`\alpha`$, of degree $`d\le(\log p)/12`$ and log Mahler measure $`H<19/1000`$, whose monic minimal polynomial vanishes at $`x`$ modulo $`p`$. If an integer polynomial of coefficient one-norm at most $`B`$ and exponent span at most $`t`$ vanishes at $`x`$ but has a nonzero value at $`\alpha`$, removing a monomial gives a nonzero algebraic integer whose norm is divisible by $`p`$ and has absolute value at most $`B^d e^{tH}`$. Every product equality under consideration therefore holds at $`\alpha`$: the difference polynomial has span at most $`hm`$ and one-norm at most $`2\cdot3^h`$. This also applies to any putative vanishing coordinate $`1-x^i`$ or $`2s x^u-x^i`$. The corresponding native value cannot vanish since $`\alpha`$ is a nontorsion unit and a rational number equal to a power of it must be $`\pm1`$. [Fixed-scale inverse estimate, reciprocity and norm bound](when-three-points-on-a-line-force-exponential-cyclic-subset-growth.md#how-far-a-sparse-modular-equality-lifts)

Write $`P_I(Z)=\prod_{i\in I}(Z-\alpha^i)`$ and $`S_I=\sum_{i\in I}i`$. Inversion of $`\alpha`$ is a field automorphism $`\sigma`$. Applying it to the nonzero equality $`P_I(1)=P_J(1)`$ gives $`\alpha^{-S_I}=\alpha^{-S_J}`$, hence $`S_I=S_J`$. For the polynomial $`D=P_I-P_J`$ the constant coefficient is consequently zero, and $`D(1)=0`$. The distinct multisets give different monic polynomials since $`\alpha`$ is nontorsion, so $`D`$ is nonzero and has degree at most $`h-1`$.

For any $`z\ne0`$ in the field,

~~~math
        \sigma(P_I(z))=(-1)^h\alpha^{-S_I}\sigma(z)^h
                               P_I(1/\sigma(z)).
~~~

Each match at $`2s x^u`$ thus gives two roots of $`D`$, namely $`2s\alpha^u`$ and $`s\alpha^u/2`$. They are all distinct as $`(s,u)`$ varies: a coincidence would give an integer power of $`\alpha`$ in $`\{\pm1,\pm4,\pm1/4\}`$; the only such power is $`\alpha^0=1`$. None is $`0`$ or $`1`$. Counting also the roots $`0,1`$ proves (2). One may replace the initial match at $`1`$ by an independent equality $`S_I=S_J`$; with this hypothesis alone the same proof gives the upper bound $`h-2`$ on the right of (2).

For the explicit tests, slow growth implies $`n\ge256`$ by the fixed-scale result. Thus $`n/(\log p)<256/(255\log 2)`$. The left side of (1) is below $`0.975`$ at $`(h,m)=(4,5n)`$ and below $`0.938`$ at $`(6,2n)`$. [Exact rational checks and finite example](verify_shifted_power_products.py)

## Growing multiplicities on the original word

For each $`0<\epsilon<\log 2`$, estimate (2) continues to hold on $`m=n`$ at every sufficiently large eligible prime with sufficiently small $`g`$, for **all** positive integers $`h\le (\log 2-\epsilon)/g`$. Indeed the varying-scale inverse theorem gives a reciprocal unit with $`H\le g+O(e^{-c/g})`$ and $`d/n=O(g/\log(1/g))`$. Uniformly over these $`h`$,

~~~math
        d\log(2\cdot3^h)+hnH
           \le n\big(\log 2-\epsilon+O(1/\log(1/g))\big)<\log p .
~~~

All comparisons therefore lift together. After fixing a common first product $`F_I(1)`$, distinct $`h`$-multisets differ in at least $`k-\lfloor(h-3)/2\rfloor`$ coordinates on every choice of $`k`$ distinct signed labels for $`h\ge3`$. In particular for $`k=\lceil(h-2)/2\rceil`$ the evaluations together with the first product recover the entire multiset. [All-prime inverse bounds, equation (1)](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#the-simultaneous-cost-of-the-degree-and-measure)

For an example with both pairwise Sidon conditions already satisfied on the same window, take $`p=131`$, $`x=49`$ and $`n=8`$. The order is 65. All 36 unordered pair sums of $`x^i`$ for $`1\le i\le8`$ are distinct, as are all 36 unordered pair products of $`1-x^i`$. The disjoint multisets $`(1,4,7,8)`$ and $`(2,6,6,6)`$ each have index sum 20 and both yield $`(F_I(1),F_I(2))=(35,23)`$ modulo 131. The original binary support has 123 elements. A proof that every eligible multiplier passing the product tests has uniform exponential binary growth remains open.

## A fourfold collision with no relation of cost four through the full earlier span

Take $`p=2102494499747`$ and $`x=687388747788`$. Then $`n=41`$ and $`x`$ has order $`1051247249873`$. The disjoint multisets $`I=(1,7,10,14)`$ and $`J=(3,6,11,12)`$ both have index sum 32. They give the same pair of nonzero products

~~~math
               (F_I(1),F_I(2))=(606927920457,948436902813)\pmod p .
~~~

At this same multiplier, no nonzero integer polynomial of coefficient one-norm at most four and exponent span at most $`32n=1312`$ vanishes modulo $`p`$. Thus the fourfold test detects a collision even after all signs, repetitions and both endpoints have been tested across the full span of the earlier criterion. [Earlier cost-four test](erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md) · [Exact primality, order and collision checks](verify_shifted_power_products.py)

Here is the exhaustive check using linear memory. Write $`L=1313`$ for the number of sites from 0 through 1312. Up to a global sign, there are $`L^2+L+1=1725283`$ integer coefficient vectors of one-norm at most two, including zero. Among them select zero and all vectors with a nonzero constant coefficient. These $`2L+1=2627`$ vectors have distinct evaluations modulo sign. Enumerating all $`L^2+L+1`$ vectors gives exactly 2627 preimages of those evaluations, so the selected vectors are their only preimages. Any purported relation of cost at most four could be shifted to have nonzero constant coefficient and split as the difference of two signed vectors of cost at most two. At least one then has a nonzero constant coefficient. The check would force the two formal vectors to agree up to sign. If their signs matched their difference would vanish formally. With opposite signs their common evaluation would be zero, whose only preimage is zero. This excludes the purported relation.
