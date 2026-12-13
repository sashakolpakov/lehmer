# When balanced differences on disjoint sites first realize a prescribed quadratic slope

For every sufficiently large prime $`p`$ fix a positive squarefree integer $`D_p`$ as follows. Put $`v=\lceil\ln p\rceil`$. Take the first prime in each of $`(v,2v],(2v,4v],(4v,8v]`$. Choose the lexicographically first pair having the same Legendre symbol at $`p`$ and multiply them. Bertrand's postulate supplies the three primes, and two have the same symbol. Thus $`v^2<D_p\le64v^2`$, and a square root $`s_p`$ exists in $`\mathbb F_p`$. Either choice of its sign gives the same test.

Let $`x\in\mathbb F_p^\times`$. In the first $`n`$ positions, take two subsets of the even positions, each of size exactly half the number of even positions rounded down. Subtract their ordinary sums of powers of $`x`$ to obtain $`a`$. Independently perform the same operation on the odd positions to obtain $`b`$. Define $`T(p,x)`$ as the least $`n`$ for which

```math
                              a=s_p b\ne0 .                              \tag{1}
```

Within either difference, canceling the common sites leaves two disjoint sets of equal size. The two parities were already disjoint, so (1) is witnessed by four disjoint sets of the original sites. Any witness at one width extends to every larger width: when the rounded-down target for a parity increases, include the new site in both sets for that parity.

Two conclusions link this test to ordinary subset sums.

- Lehmer's conjecture holds if and only if there exists a fixed $`C`$ such that $`T(p,x)\le C\ln p`$ for every $`x`$ of order at least $`2(\log_2 p)^2`$ on a density-one set of primes. Under the conjecture the estimate holds at every sufficiently large prime. In the reverse direction every nontorsion algebraic unit must then satisfy $`\ln M(\alpha)\ge1/(2C)`$.
- Fix any Salem number $`1<\beta<\sqrt2`$. At **every** sufficiently large prime admitting a scalar reduction $`x`$ of $`\beta`$, with no order assumption, one has
  ```math
                  T(p,x)=\frac{\ln p}{2\ln\beta}+O_\beta(\ln\ln p).       \tag{2}
  ```
  Thus the degree-ten Lehmer number has first width $`(2.13463099\ldots+o(1))\log_2p`$. The varying quadratic field works for the same test even at sources containing a preassigned quadratic field.

## The norm obstruction

Let $`K=\mathbb Q(\alpha)`$ for a fixed nontorsion algebraic unit $`\alpha`$, with degree $`d`$ and $`H=\ln M(\alpha)`$. There are finitely many quadratic subfields of $`K`$. The squarefree radicands $`D_p`$ tend to infinity, so $`\sqrt{D_p}\notin K`$ for all sufficiently large $`p`$. Suppose (1) holds at a scalar reduction of $`\alpha`$. Write the two differences as polynomials $`A,B`$ with signed coefficients, supported on their respective parities below degree $`n`$. The integer polynomial $`A^2-D_p B^2`$ vanishes at $`x`$. Its value at $`\alpha`$ is nonzero: since $`B(x)\ne0`$ we have $`B(\alpha)\ne0`$, and a vanishing value would put the square root in $`K`$. The norm of this nonzero algebraic integer is divisible by $`p`$. Bounding the signed words at every embedding by $`n\max(1,|\sigma\alpha|)^n`$ gives

```math
                  \ln p\le 2nH+d\ln(1+D_p)+2d\ln n.                      \tag{3}
```

This proof works for any signed differences on the two parities. The balance and weight restrictions enter the upper bounds.

If $`H<1/(2C)`$, (3) excludes every width through $`C\ln p`$ at every sufficiently large scalar reduction. Completely split primes of the normal closure of $`K`$ have positive density. In a dyad $`X<p\le2X`$ the primes where any reduction has order at most $`2(\log_2(2X))^2`$ divide the product of the nonzero norms of $`\alpha^j-1`$ with $`j`$ up to that bound. The product has logarithm $`O_\alpha((\ln X)^4)`$ by evaluating the norm at each embedding. These exceptions have density zero. Thus (1) through the proposed uniform width forces $`H\ge1/(2C)`$. Nonunits and nonintegral numbers of positive measure have $`M\ge2`$ unless their primitive minimal polynomial has both extreme coefficients equal to units. The lower bound on nontorsion units suffices for Lehmer. [Chebotarev density theorem and completely split primes](https://math.berkeley.edu/~apaulin/NumberTheoryNotes.pdf#page=36)

Conversely, under a Mahler gap the existing logarithmic-width theorem gives at least $`p^{3/4}`$ ordinary binary sums at $`y=x^2`$ on $`w=\lceil C_0\ln p\rceil`$ sites, with an absolute $`C_0`$ under the gap. Here $`y`$ has order at least $`(\log_2 p)^2`$. Some weight layer on those $`w`$ sites has at least $`p^{3/4}/(w+1)`$ distinct sums. Pad all of its words identically through $`2w`$ sites so they have exactly $`w`$ ones. The half-weight layer on $`2w`$ sites then has more than $`\sqrt p`$ distinct sums. On $`4w`$ original positions, the even and odd half-weight supports are that set and its multiple by $`x`$. The map $`(u,v)\mapsto u-s_p v`$ from their Cartesian product to $`\mathbb F_p`$ has two distinct pairs with the same image. Both coordinate differences are nonzero and give (1). [Binary support at logarithmic width under a positive gap, equation (1)](../../solved-conjectures/research/lehmer-mahler-measure/one-binary-collision-tests-the-mahler-gap.md#why-a-positive-gap-forces-both-collisions)

## An elementary estimate for the middle layer on real powers

Fix $`1<z<2`$. The middle-weight binary sums on $`t`$ successive powers of $`z`$ have at least $`c_z z^t/(t+1)^2`$ distinct real values. First consider $`k`$ powers. For each integer $`0\le j<\lfloor z^k\rfloor`$ there is a binary sum in $`(j-1,j]`$. Greedily subtract each power from largest to smallest when it fits: since $`z\le2`$, a remainder smaller than $`z^{i+1}`$ falls below $`z^i`$ after that step. Restrict $`j`$ to multiples of a fixed integer $`M>2+1/(z-1)`$. Some single weight class contains a collection of distinct values of size at least $`c_z z^k/(k+1)`$, any two differing by more than $`1/(z-1)`$. Choose one word for each value.

On $`2k`$ sites use one chosen word on the low half and the complement of a second chosen word on the high half. Every result has exactly $`k`$ ones. For two different high-half choices their contributions differ by more than $`z^k/(z-1)`$, which exceeds the full range of low-half contributions. Thus all ordered pairs give distinct sums. Squaring the cardinality gives the claim. An unused final position handles odd widths.

For a fixed Salem number $`\beta<\sqrt2`$, apply this estimate with $`z=\beta^2`$. At any even width $`n`$, each parity therefore admits at least $`c_\beta\beta^n/(n+1)^2`$ distinct native middle-weight sums. For all $`n=\ln p/(2\ln\beta)+O_\beta(\ln\ln p)`$, distinct same-parity native values remain distinct after reduction: a nonzero difference has norm at most $`n^d\beta^n<p`$ at large $`p`$. Choose $`n`$ the next even integer above $`\ln p/(2\ln\beta)+C_\beta\ln\ln p`$, with sufficiently large $`C_\beta`$. Each parity has more than $`\sqrt p`$ distinct reduced values, so the same Cartesian-product argument proves the upper bound in (2). Equation (3) gives the lower bound. The proof applies unchanged to fixed Pisot units in this range, since again only one conjugate has modulus greater than one.

## Recovering small measures in every signature

Allow the even and odd positions in (1) to be replaced by alternate consecutive blocks of any dyadic length $`e`$: the first $`e`$ sites go to the first mask, the next $`e`$ to the second, and so on. The allowed words have exactly the middle weight on each mask. Write $`T_{\rm blk}(p,x)`$ for the first width at which one such choice works. The lower norm obstruction (3) applies to every choice with the same constants. At every fixed nontorsion algebraic unit $`\alpha`$ with sufficiently small $`H=\ln M(\alpha)>0`$, in **arbitrary signature**,

```math
       1\le\liminf_{p,x}\frac{2H T_{\rm blk}(p,x)}{\ln p}
         \le\limsup_{p,x}\frac{2H T_{\rm blk}(p,x)}{\ln p}
         \le 1+\frac{113}{735}H^2+O(H^3).                               \tag{3a}
```

The prime limits run along all scalar reductions of this fixed unit. The error constant as $`H\downarrow0`$ is absolute. Thus the finite-field width determines a small Mahler measure with a relative error of order $`H^2`$, even when squaring the unit reduces its field degree.

Take the first dyadic $`q`$ with $`q/[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]=2`$. Such a $`q`$ exists: along the doublings the denominator either doubles or stays fixed and is bounded by the degree of $`\alpha`$. Write $`q=2e`$, so $`1,\ldots,\alpha^{e-1}`$ (the first $`e`$ consecutive powers starting at zero) are independent over $`\mathbb Q(\alpha^q)`$, and $`\ln M(\alpha^q)=2H`$ by the absolute height identity. At width $`n`$ divisible by $`q`$, each mask reads $`e`$ independent word values at $`\alpha^q`$, on the $`e`$ consecutive residue classes assigned to it. This follows by factoring out the first power in a mask and using the displayed field independence. The finite fair collision bound at a unit of small log measure $`z`$ gives collision probability at most $`e^{-lJ(z)}`$ on $`l`$ sites, where one may take $`J(z)=z-(113/2940)z^3-Cz^4`$ for an absolute $`C`$. Multiplying the independent collision probabilities gives at most $`\exp[-(n/2)J(2H)]`$ on each entire mask. [Dyadic classes and degree calculation](how-much-the-ordinary-prime-subset-sum-reveals-about-interior-bits.md#reserving-independent-residue-classes) · [Finite fair collision estimate](../../solved-conjectures/research/lehmer-mahler-measure/biased-binary-differences-and-the-largest-polynomial-residue-class.md#a-sharp-coefficientwise-moment-bound-for-one-fair-layer)

The probability of the required middle weight on one mask is at least $`1/(n+1)`$ under fair bits. Conditioning increases the collision probability by a factor at most $`(n+1)^2`$. Thus each middle-weight support has at least $`(n+1)^{-2}\exp[(n/2)J(2H)]`$ native values. Take the next multiple of $`q`$ above $`\ln p/J(2H)+C_\alpha\ln\ln p`$ with $`C_\alpha`$ sufficiently large. For small fixed $`H`$ the ratio $`H/J(2H)`$ is strictly below one, and all distinct values on each mask still have distinct reductions by the norm bound $`n^d e^{nH}<p`$. Both supports exceed $`\sqrt p`$. This proves the upper bound $`\limsup 2HT_{\rm blk}/\ln p\le 2H/J(2H)`$ and yields (3a).

If the number of contracting conjugates is bounded by $`a`$, the upper bound in (3a) improves to $`1+O_a(H^{-1}e^{-c_a/H})`$. Indeed the Shannon entropy rate at $`\alpha^q`$ is at least $`2H-C_a e^{-c_a/H}`$ by the contracting-coordinate Fisher estimate, since the number of contracting conjugates does not increase under powers. Subadditivity makes this a lower bound per site at every word length. Each mask therefore has Shannon entropy at least $`(n/2)(2H-C_a e^{-c_a/H})`$. To enforce its exact middle weight, first take a slightly shorter width $`n'`$ divisible by $`q`$. Conditional entropy given the weight is at least the entropy just obtained minus $`\ln(n'+1)`$. The event that the weight differs from the mean by more than $`(n')^{2/3}`$ has probability tending to zero, and contributes $`o(n')`$ to this conditional entropy since there are at most $`2^{n'}`$ words. Hence some weight within this range has log support at least $`(n'/2)(2H-C_a e^{-c_a/H})-o(n')`$ on each mask. Add $`O((n')^{2/3}+q)`$ sites, a multiple of $`q`$, so every word in each chosen layer can be padded in exactly the same way on its mask to reach the new middle weight. The prime transfer and pigeonhole argument again apply, first allowing a fixed positive slack in the width and then sending it to zero. [Bounded contracting dimension and the Fisher estimate](../2026-12-09/when-a-slow-multiplier-has-many-indistinguishable-binary-prefixes.md#recovering-the-finite-prefix-law)

## An unconditional support bound from the observed slopes

Fix $`B>0`$ and put $`m=\lceil\log_2p\rceil`$, $`A=S_m(x)`$ and $`Y=|A|`$. There is a density-one set of primes on which the following hold simultaneously for every $`x`$ of order greater than $`2m^2`$. Use any positive squarefree radicands $`1<D\le m^B`$ split modulo $`p`$, and either sign of each square root $`s`$.

Suppose more than $`\lfloor\log_2 m\rfloor`$ radicands with independent classes in $`\mathbb Q^\times/(\mathbb Q^\times)^2`$ occur as squares of ratios of nonzero signed differences on the original sites. The signed differences may have arbitrary signs and unrestricted support inside the window. Then

```math
       Y\ \ge\ p^{\,1/(2\log_2 3)}\exp\bigl(-O_B(m/\ln m)\bigr),
            \qquad 1/(2\log_2 3)=0.31546487\ldots.                       \tag{7}
```

A stronger threshold holds if a positive fraction of the actual endpoint pairs has a second representation. In detail let $`E_s`$ be the number of ordered quadruples $`(a,b,a',b')\in A^4`$ with $`a+sb=a'+sb'`$ and $`(a,b)\ne(a',b')`$. Whenever $`Y\le\sqrt p/m^{C_0}`$ for an absolute $`C_0`$, there is a single number field $`K`$ of degree less than $`m`$ such that, simultaneously for all the radicands with $`\sqrt D\notin K`$,

```math
           E_s\ \le\ p^{-1}\exp\bigl(O_B(m/\ln m)\bigr)Y^4,
        \qquad
       |A+sA|\ge
          \bigl(Y^{-2}+p^{-1}\exp(O_B(m/\ln m))\bigr)^{-1}.              \tag{8}
```

For example, for any fixed $`\delta>0`$ and $`Y\le p^{1/2-\delta}`$, at most a $`p^{-2\delta+o(1)}`$ fraction of pairs of **endpoints sampled uniformly and independently from the support** have a second pair at that projected sum. Here the two coordinates of a pair are allowed to coincide. Among any list of independent radicands only $`\lfloor\log_2 m\rfloor`$ can be exceptions. If more than that many exhibit a fraction at least $`p^{-o(1)}`$ of pairs with second representations, then $`Y\ge p^{1/2-o(1)}`$. A list of as many independent split radicands as $`O(\ln m)`$ is easy to prescribe at each prime: choose disjoint triples of distinct primes of size $`m^{O(1)}`$ and take two from each triple with the same Legendre symbol. Using successive doubled intervals supplies these triples by Bertrand's postulate.

For the proof we recall the common-factor sieve for ordinary supports. On a density-one prime set and for $`Y\le\sqrt p/m^{C_0}`$, it supplies a monic irreducible polynomial $`P`$ of degree less than $`m`$ with $`P(x)=0\bmod p`$, a nontorsion unit root $`\alpha`$, and $`Y_*:=|S_m(\alpha)|\le2Y`$. Briefly, draw a fair word difference on the original sites and mark a factor at $`x`$ on any nonzero return. Independently sample a pair uniformly from one representative per native endpoint of this factor. If every marked factor had $`Y_*>2Y`$, the second sample would charge a nonzero word resultant with probability at least $`1/(2Y)`$ conditional on a nonzero first return, whose probability is at least $`1/(2Y)`$. Summed over the dyad, expected resultant charges are polynomial in $`m`$. Markov's inequality gives the stated threshold after choosing $`C_0`$. The finite native atom bound $`\ln Y_*\ge m I(\ln M(\alpha))`$, where $`I`$ increases to $`\ln2`$, forces a fixed upper bound on $`M(P)`$ in this range. Thus all these factors lie in a list of size at most $`\exp(O(m/\ln m))`$. [Canonical representative sieve](../2026-12-11/a-product-bound-for-ordinary-binary-sums-at-two-strides.md#transferring-actual-support-sizes-through-a-common-marked-factor) · [Finite atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Bounded-measure census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

Fix $`X<p\le2X`$ for a power of two $`X`$, so $`m`$ is fixed. For each $`P`$ on the list and $`D\le m^B`$ with $`\sqrt D\notin K=\mathbb Q(\alpha)`$, every pair $`v,w`$ of nonzero native signed differences gives a nonzero norm $`N_{K/\mathbb Q}(v^2-Dw^2)`$. Its log absolute value is $`O_B(m\ln m)`$ by the proof of (3). There are at most $`Y_*^{\log_2 3}`$ distinct signed differences, since their digits are a translate of the ternary digit box and the sharp binary-to-ternary support inequality applies to every abelian list. A modular ratio as in (7) lifts to some native pair with nonzero reductions. Over the dyad and all factors with $`Y_*\le V`$, at most $`V^{2\log_2 3}\exp(O_B(m/\ln m))`$ primes divide any of these nonzero norms. Take $`V=X^{1/(2\log_2 3)}e^{-Km/\ln m}`$ with sufficiently large fixed $`K`$. This removes $`o(X/\ln X)`$ primes. At the remaining ones every successful radicand for a factor with $`Y_*\le V`$ has its square root in $`K`$. Since independent quadratic extensions generate a field of degree $`2^k`$, the number of independent square roots in such a field is strictly below $`\log_2 m`$ when that logarithm is integral, and at most its floor in general. This proves (7). [Sharp comparison of digit alphabets, equation (1)](../../solved-conjectures/research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md)

For (8) count native ordered quadruples, assigning weight $`Y_*^{-4}`$ to each. If both coordinate differences are nonzero, charge the primes dividing the same nonzero norm as above. For each $`P,D`$ the total weighted charge over the dyad is $`O_B(\ln m)`$, since there are at most $`Y_*^4`$ quadruples and each norm has at most $`O_B(\ln m)`$ dyadic prime divisors. Summing over all $`P,D`$ costs $`\exp(O_B(m/\ln m))`$. By Markov's inequality one may exclude $`o(X/\ln X)`$ primes and bound the total weighted charge at each remaining prime by $`\exp(O_B(m/\ln m))/X`$. For a marked $`P`$, choose one native preimage of each modular endpoint in $`A`$. An off-diagonal modular quadruple lifts injectively by these choices to a charged native quadruple, with both differences nonzero. Using $`Y_*\le2Y`$ proves the energy bound. Cauchy–Schwarz gives the support bound from the full energy $`Y^2+E_s`$.

The multiplication in (8) can be iterated quantitatively. Take $`r`$ of the radicands, put $`b=2^r\le4m/\ln m`$, and require that adjoining their square roots to $`K`$ have degree $`b`$. For each subset $`J\subseteq[1,r]`$ put $`s_J=\prod_{j\in J}s_j`$, with $`s_\varnothing=1`$. Then uniformly, after a further density-zero exception,

```math
        \left|\sum_{J\subseteq[1,r]} s_J A\right|
             \ \ge\ \bigl(Y^{-b}+p^{-1}\exp(O_B(m/\ln m))\bigr)^{-1}.     \tag{9}
```

Here the sets are added with independent choices of their ordinary endpoints. Indeed the native square-root monomials form a basis over $`K`$, so any two distinct native tuples have distinct weighted sums. The log absolute norm of a nonzero difference of those sums is at most
```math
   bm\ln M(\alpha)+b[K:\mathbb Q]\bigl(\ln(bm)+(rB/2)\ln m\bigr).
```
This follows by evaluating at all embeddings, using $`\prod_{j\in J}\sqrt{D_j}\le m^{rB/2}`$ in absolute value. It costs only polynomially many dyadic prime divisors per nonzero norm. Use weight $`Y_*^{-2b}`$ on each native pair of tuples. The number of radicand lists through this length is at most $`\exp(O_B((\ln m)^2))`$. The same Markov bound applies. The factor $`(Y_*/Y)^{2b}\le 2^{2b}`$ is absorbed by $`\exp(O_B(m/\ln m))`$. Diagonal modular tuples contribute exactly $`Y^b`$ to the collision count. This proves (9) and it holds simultaneously at all prefixes of an admissible list.

In particular choose a pool of $`3\lceil\log_2 m\rceil`$ independent split radicands of size $`m^{O(1)}`$ by the disjoint-triple construction. Adjoining the whole pool to $`K`$ loses at most $`\log_2[K:\mathbb Q]`$ independent square classes, by the degree of the intersection with the multiquadratic field. Thus a subset of the pool has relative degree $`b=2^{\lceil\log_2(m/\ln m)\rceil}`$. Since order greater than $`2m^2`$ gives $`Y\ge m`$, (9) at that subset gives at least $`p\exp(-O(m/\ln m))`$ values. Along its prefixes the projected support is $`(1-o(1))Y^{2^j}`$ whenever $`Y^{2^j}\le p^{1-\epsilon}`$ for fixed $`\epsilon>0`$. The independence here concerns auxiliary slopes. Returning this iterated growth to the unweighted powers of the original multiplier is an additional requirement.

## How many residue classes distinguish a Salem reduction at the natural width

There is a compatible test for every integer $`b\ge2`$. It uses exactly one ordinary bit per site, with one multiplier on each congruence class of exponents modulo $`b`$. Choose $`b+1`$ distinct primes, one in each successive doubled interval starting at $`v=\lceil\ln p\rceil`$. At fixed $`b`$ these are all below $`p`$ for large $`p`$. At most $`b`$ cosets of $`b`$th powers occur in $`\mathbb F_p^\times`$, so take the first pair $`q_i,q_j`$ in the same coset, with $`i<j`$. Put

```math
            D_{p,b}=q_i q_j^{b-1},\qquad u^b=D_{p,b}\pmod p .
```

The prime $`q_i`$ divides $`D_{p,b}`$ exactly once. For each fixed number field $`K`$, all sufficiently large $`q_i`$ are unramified in $`K`$. The polynomial $`Y^b-D_{p,b}`$ is then Eisenstein at every prime of $`K`$ above $`q_i`$, hence has degree $`b`$ at its root over $`K`$. Its size is $`D_{p,b}\ll_b(\ln p)^b`$.

For a word $`W`$ put $`a_r(W)=\sum_{j\equiv r\bmod b}W_j x^j`$ in the prime field. A collision here means that the scalar $`\sum_{r=0}^{b-1}u^r a_r(W)`$ agrees for two words but their tuples $`(a_r(W))_r`$ are different. The conclusions hold for every choice of the $`b`$th root. At $`b=2`$ this recovers the preceding slope test up to the irrelevant sign.

For a fixed Salem number $`1<\beta<2`$, the least $`b\ge2`$ admitting a collision at width $`m=\lceil\log_2p\rceil`$ is **exactly**
```math
                         b_\beta=\left\lceil\frac{\ln2}{\ln\beta}\right\rceil      \tag{4}
```
at every sufficiently large prime and every scalar reduction of $`\beta`$. If all the residue classes of positions must use exactly their middle weight, the same least $`b`$ occurs at width $`m+\lceil(\ln\ln p)^2\rceil`$. In particular Lehmer's degree-ten number has first $`b`$ equal to five in both experiments. Fixing an integer $`b\ge2`$ with $`\beta^b\le2`$ instead, the least width of a middle-weight collision is $`\ln p/(b\ln\beta)+O_{\beta,b}(\ln\ln p)`$. The statement (4) holds also for a fixed Pisot unit in $`(1,2)`$.

In fact a collision at any fixed source $`\alpha`$ gives a nonzero tuple of signed native differences $`A_r(\alpha)`$ and a prime divisor of
```math
        N_{K(\theta)/\mathbb Q}\left(\sum_{r=0}^{b-1}\theta^r A_r(\alpha)\right),
                  \qquad \theta^b=D_{p,b}.                              \tag{5}
```
The norm is nonzero by the degree over $`K`$ and the nonzero tuple. Divisibility follows by specializing $`\alpha\mapsto x,\theta\mapsto u`$: the monic polynomials presenting the two successive extensions give a map on $`\mathbb Z[\alpha,\theta]`$. Bounding over its embeddings as in (3) gives
```math
             \ln p\le bnH+bd\ln\bigl(bnD_{p,b}^{(b-1)/b}\bigr).           \tag{6}
```
Consequently all $`b<b_\beta`$ fail at the stated widths. At $`b=b_\beta`$ every class on its own evaluates injectively over the reals since $`\beta^b\ge2`$: in a difference the largest power of this base dominates. It still evaluates injectively in the prime field at width $`m+O((\ln\ln p)^2)`$. Indeed, the norm of every nonzero individual-class difference is at most $`n^d\beta^n<p`$ there because $`\beta<2`$. At natural width there are $`2^m>p`$ binary words, all with distinct tuples, so two have the same scalar. On the wider window the number of words of the prescribed middle weight on every class is at least $`2^n/(n+1)^b>p`$. These facts prove (4). At fixed $`b`$ with $`\beta^b\le2`$, apply the two-half middle-layer estimate to the real base $`\beta^b`$ in each class. The conclusion follows by multiplying the $`b`$ lower bounds on class support sizes, since at widths $`n=\ln p/(b\ln\beta)+O_{\beta,b}(\ln\ln p)`$ the individual-class reductions again preserve every distinct value. The middle-layer estimate at base two also follows immediately from binary uniqueness.

### Why fixing a large number of classes cannot settle the original-width question

For every fixed $`B\ge2`$ a positive proportion of primes in each sufficiently large dyad admit a multiplier $`x`$ of order at least $`2(\log_2p)^2`$ at which **every** test $`2\le b\le B`$ fails at the original width. This holds even if all words are allowed and even at width $`m+\lceil(\ln\ln p)^2\rceil`$. These examples require no hypothetical small Mahler measures.

Let $`\tau`$ be the degree-ten Lehmer number, with $`2\ln\tau<\ln2`$. Fix $`r`$ the least common multiple of $`2,\ldots,B`$ and let $`\alpha`$ be the positive $`r`$th root of $`\tau`$. For a test with $`b\mid r`$, split the native word first by residues modulo $`r`$. Each of these $`r`$ classes belongs wholly to one of the $`b`$ test coordinates. Its possible sums are a scalar multiple of binary sums at $`\tau`$ of width at most $`\lceil n/r\rceil`$. Therefore the total number of distinct **tuples** of native test coordinates is $`\ll_B n^{O_B(1)}\tau^n`$. Indeed the number of binary sums at $`\tau`$ of width $`k`$ is at most $`O_\tau((k+1)^{10}\tau^k)`$: use the embedding lattice of $`\mathbb Z[\tau]`$ and the box of radii $`k\max(1,|\sigma\tau|)^k`$, enlarged by a fixed fundamental cell. This argument works irrespective of the relative degree of the radical.

In a dyad $`X<p\le2X`$, use the maximum of the specified widths and allow zero padding. There are $`(\ln X)^{O_B(1)}`$ possible radicands. For all sufficiently large $`X`$, each polynomial $`Y^b-D_{p,b}`$ remains irreducible over the fixed $`K=\mathbb Q(\alpha)`$ by the same unramified-prime argument. For any two distinct native tuples and a candidate radicand, the nonzero norm in (5) has logarithmic absolute value $`O_B(\ln X)`$ by the bound used for (6). It has at most $`O_B(1)`$ prime divisors in the dyad. A union bound over all tuple pairs, radicands and $`2\le b\le B`$ excludes at most $`X^{2\log_2\tau+o(1)}=o(X/\ln X)`$ primes. At the others, every reduction of $`\alpha`$ avoids distinct-tuple collisions in all the tests. Finally require complete splitting and the order bound as in the argument following (3). Those conditions retain a positive dyadic proportion. Thus (4) measures a single expanding conjugate sharply, while bounded-rank tests at natural width can miss every mixed difference for a fixed radical of the very same Salem number.

## Why equal unweighted sums need not exhibit a new phase

For comparison, fix an odd prime $`\ell\mid p-1`$ and a primitive $`\ell`$th root $`\zeta`$ modulo $`p`$. Several disjoint representations of a common nonzero endpoint always produce a phase relation. Give the $`\ell`$ representations distinct coefficients $`1,\zeta,\ldots,\zeta^{\ell-1}`$ and add them. Partition the resulting zero sum into minimal zero sums. At least one part contains two different phases, since otherwise each color total would be zero. Normalizing such a part by its constant-position coefficient gives a nondegenerate relation with coefficient order exactly $`\ell`$. Translating its least exponent to zero preserves the equation. For each fixed $`\ell`$, the disjoint-representation result supplies such a common nonzero value on a prefix of size $`O_\ell(E+\ln n)`$ at any slow eligible sequence, where $`E`$ is minus the log fair collision probability. [Short disjoint equal-size representations](../2026-12-09/how-many-nonzero-residues-have-several-disjoint-equal-size-representations.md#obtaining-one-nonzero-sum-on-a-short-interval)

There is a difference between using all phases equally and obtaining a relation that distinguishes phases. If a native relation at $`\alpha`$ uses powers of a primitive prime-order root $`\omega`$, collect its terms into $`F(Z)=\sum_j A_j Z^j`$ of degree below $`\ell`$, with $`A_j\in K`$. If the normalized relation is nondegenerate and uses at least two phases, each occupied coefficient is nonzero. Put $`s=|\{j:A_j\ne0\}|`$. The Galois conjugates of $`\omega`$ over $`K`$ all annihilate $`F`$. The complex prime Fourier matrix has no singular square minor, so $`F`$ can vanish at at most $`s-1`$ distinct $`\ell`$th roots. This gives the dimension bound
```math
         [K\cap\mathbb Q(\omega):\mathbb Q]\ \ge\frac{\ell-1}{s-1}.
```
[Tao, prime Fourier minors, Lemma 1.3](https://arxiv.org/pdf/math/0308286#page=3)

When the intersection is rational, $`F`$ is a multiple of $`1+Z+\cdots+Z^{\ell-1}`$. Hence all $`\ell`$ class sums are equal, and the relation vanishes at every nontrivial rotation. The common-value construction can realize exactly this behavior. In (1) the two tests with slopes $`s_p`$ and $`-s_p`$ give opposite answers to the same word difference because $`b\ne0`$. Proving such a distinction by logarithmic width for every eligible multiplier remains open.
