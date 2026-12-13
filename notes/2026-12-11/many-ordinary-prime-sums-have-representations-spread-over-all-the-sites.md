# Many ordinary prime sums have representations spread over all the sites

Let $`n=\lfloor\log_2p\rfloor`$, let $`y\in\mathbb F_p^\times`$ have order at least $`n`$, and write $`K`$ for the number of binary subset sums of $`1,y,\ldots,y^{n-1}`$. Put $`L=\ln K`$, $`h=L/n`$ and assume $`h\to0`$. A probability distribution on subsets is $`\kappa`$-spread if the probability of containing any specified $`j`$ distinct sites is at most $`\kappa^{-j}`$, simultaneously for every $`j\ge1`$.

At **every** such prime and multiplier there is one residue $`u`$ and an integer $`\lceil L\rceil/3<\ell\le\lceil L\rceil`$ with the following property. For every fixed $`j\ge1`$ at least $`c_jn^j`$ distinct nonzero residues of the form
```math
                 u-\sum_{i\in D}y^i,\qquad |D|=j,                          \tag{1}
```
have ordinary representations by $`\ell-j`$ distinct sites carrying a $`(c_j/h)`$-spread uniform distribution. Here $`c_j>0`$ depends only on $`j`$. The representations for (1) avoid $`D`$. The same $`u,\ell`$ work for all the indicated values of $`j`$. In particular a positive proportion of the original powers have this property on subtraction from the same residue. The counting measure controls the probability of every specified subset of the sites, including subsets with size growing with $`n`$.

There is a growing-order statement. For $`j\to\infty`$ with
```math
        j=o\!\left(\min\left\{\ln(1/h),
                      (\ln n/\ln\ln n)^{1/4}\right\}\right),
```
the number of distinct residues in (1) is at least $`n^{(1-o(1))j}`$, and their distributions are $`h^{-1+o(1)}`$-spread. All these conclusions concern unsigned sums at the given multiplier. The uniform positive lower bound for $`h`$ remains open.

## Extracting a uniform family on a single cardinality layer

The first step works in every abelian group, for any list of $`n`$ elements with $`K`$ subset sums. Put $`s=\lceil\ln K\rceil`$ and suppose $`1\le s\le n/e^3`$. Some fiber $`\mathcal F`$ of the $`s`$-site subsets has
```math
             |\mathcal F|\ge\binom ns/K\ge(n/(es))^s.
```
Let $`\kappa=n/(e^3s)`$. For any set $`C`$ let $`\mathcal F_C`$ consist of the members containing $`C`$. Choose $`C`$ maximizing $`\kappa^{|C|}|\mathcal F_C|`$. Removing $`C`$ from every member of $`\mathcal F_C`$ gives a family $`\mathcal H`$ of $`\ell=s-|C|`$-sets with a common sum $`u`$. For every set $`A`$ disjoint from $`C`$,
```math
           \Pr_{E\ {\rm uniform\ in}\ \mathcal H}(A\subseteq E)
            =|\mathcal F_{C\cup A}|/|\mathcal F_C|
            \le\kappa^{-|A|}.                                             \tag{2}
```
Sets touching the core have zero inclusion probability. Comparing the maximizing core to the empty core also gives
```math
            \binom n\ell\ge|\mathcal H|\ge
                  |\mathcal F|\,\kappa^{-(s-\ell)}
                     \ge e^{2s}\kappa^\ell .
```
In particular $`\ell>0`$. The binomial upper bound yields $`2s\le\ell\ln(e^4s/\ell)`$. Since $`t\ln(e^4/t)`$ increases on $`(0,1]`$ and its value at $`1/3`$ is below two, $`\ell>s/3`$ as asserted.

## Maintaining all the inclusion bounds after pinning sites

For any $`j\le s/6`$ and any $`j`$-set $`D`$, write $`d_D=\Pr(D\subseteq E)`$. Averaging over all such $`D`$ gives $`(\ell)_j/(n)_j\ge(s/(6n))^j`$, where the parenthesized powers are falling factorials. Each $`d_D`$ is at most $`\kappa^{-j}`$ by (2). Consequently at least
```math
            \tfrac12(6e^3)^{-j}\binom nj                                  \tag{3}
```
choices of $`D`$ have $`d_D\ge\tfrac12(s/(6n))^j`$. For each of them condition on $`D\subseteq E`$ and take $`E\setminus D`$. The result is uniform on a nonempty family with site count $`\ell-j`$ and sum (1). For each nonempty $`A`$ disjoint from $`D`$, (2) bounds its conditional inclusion probability by
```math
             2(6e^3)^j\kappa^{-|A|}
             \le\left(\frac{2(6e^3)^j}{\kappa}\right)^{|A|}.               \tag{4}
```

For distinct powers at the original prime, the proportion of $`j`$-sets containing a nonempty zero subsum is at most $`2^j n^{j-1}/(n)_j`$. Indeed, count ordered tuples, choose the positions of that subsum, and prescribe all but one site in it and all sites outside it. Its last site is uniquely prescribed if it exists. For each fixed $`j`$, and throughout the growing-order range above, this exceptional proportion is $`o((6e^3)^{-j})`$. Thus at least half of (3) survives for sufficiently large $`n`$.

For every surviving $`D`$ the sum of its powers is nonzero and nondegenerate, meaning that no nonempty subsum vanishes. At logarithmic width the number of such representations of any one nonzero target by $`j`$ powers is at most $`U_j=\exp(Cj^5\ln(2j))`$, with absolute $`C`$. The finite-field proof counts representations on the actual prime interval by lifting the ranks of their matrices on short windows and applying the characteristic-zero unit-equation theorem. Hence the number of distinct nonzero values in (1) is at least
```math
            \frac{(6e^3)^{-j}}{4U_j}\binom nj-1.                          \tag{5}
```
The subtraction discards the possible single value zero after translating by $`u`$. For growing $`j`$ as stated, $`j^5\ln(2j)=o(j\ln n)`$, while $`\ln(2(6e^3)^j)=o(\ln(1/h))`$. Since the distinct singleton powers and zero give $`L\ge\ln(n+1)`$, these $`j`$ satisfy $`j\le s/6`$. Equations (4) and (5) prove both assertions. [Finite-field nondegenerate completion estimate, equations (1) and (4)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md#a-prescribed-sum-of-powers).

## Disjoint ordinary representations on a common partition of the sites

For each fixed $`j`$, every one of the targets in (1) has at least
```math
                     c_j/[h\ln(2L)]                                       \tag{6}
```
pairwise disjoint positive representations of the same size $`\ell-j`$. The cardinality itself permits at most $`n/(\ell-j)=O(1/h)`$. In the range $`h(\ln(2L))^2\to0`$, (6) also exceeds the previously established general multiplicity bound of order $`h^{-1/2}`$ for a single positive target. [Disjoint equal-size representations at a slow mark](../2026-12-09/how-many-disjoint-positive-representations-can-share-one-value.md#a-cyclic-shift-matrix-for-genuinely-disjoint-representations).

The spread threshold theorem gives an absolute $`A`$ such that a Bernoulli sample of density at least $`A\ln(2t)/\rho`$ contains an edge with probability at least $`1/2`$ whenever the edge law of a $`t`$-uniform hypergraph is $`\rho`$-spread and this density is at most one. Independently label the sites uniformly with $`a`$ colors, where $`a`$ is the integer part of a sufficiently small fixed multiple of $`1/[h\ln(2L)]`$ for the chosen $`j`$. If this number is below two, one existing representation gives (6) on decreasing the constant. Otherwise each individual color class has the required Bernoulli density by (4). Its chance of containing a representation of a fixed target is at least one half. Hence there is a coloring in which that target occurs in at least $`a/2`$ different colors. More generally, averaging over the entire target list gives one coloring in which at least one third of those targets occur in at least $`a/4`$ different colors. The representations in distinct colors are disjoint for each of those targets. No independence between the target events is needed. [Frankston, Kahn, Narayanan and Park, *Thresholds versus fractional expectation-thresholds*](https://annals.math.princeton.edu/2021/194-2/p02).

## Primitive signed representations at every distinguished site

For a specified site $`v`$, a primitive signed representation of $`y^v`$ uses other sites with coefficients $`\pm1`$ and gives a signed zero relation after adjoining $`-y^v`$, with no proper nonempty zero subsum. At every site, including the two ends of the interval, there is a distribution on these representations that is $`(c/h)`$-spread on the other sites. Each supported representation can be required to use between
```math
        c\left(\frac{\ln(1/h)}{\ln\ln(1/h)}\right)^{1/4}
        \quad\hbox{and}\quad C L
```
other sites. One can use only earlier sites at every $`v\ge n/2`$, and only later sites at every $`v<n/2`$. The constants are absolute. Unlike the ordinary common-target distributions above, this statement fixes the target power itself and permits both signs.

Here is a finite lower bound for the **original** support. On sites other than $`v`$ take any nonnegative weights $`a_T`$ on sets $`T`$ satisfying $`\sum_{T\subseteq P}a_T\ge1`$ for every primitive representation support $`P`$ of $`y^v`$. Then for $`0<\theta\le1`$,
```math
       \frac{\ln K}{n}\ \ge
       \ \frac{\theta\ln2}{2}
           \left[1-\sum_T a_T\theta^{|T|}\right]_+.                         \tag{7}
```
If $`v`$ is the first or last site the factor two can be removed. Thus constraints that cover many different primitive returns by the same smaller sets can certify growth. For example, if each repair of the last site contains some member of a specified family of $`A`$ pairs of positions, then $`h\ge (\ln2)/(2\sqrt{2A})`$ for $`A\ge1`$. This estimate is independent of the lengths and multiplicities of the repairs.

Take a Bernoulli $`\theta`$ mask $`R`$ of other sites and fair independent bits on the included sites and on $`v`$. For a fixed mask let $`I_R`$ be the mutual information between the bit at $`v`$ and the endpoint. The entropy bound
```math
                         \mathbb E_R I_R\le 2h/\theta                         \tag{8}
```
uses the original support. To check it, let $`f(A)`$ be the expected entropy of the sum of fair bits on a Bernoulli $`\theta`$ thinning of $`A`$, with the entropy computed separately at each thinning. Its marginal on adding $`v`$ equals $`\theta\mathbb E I_R`$; marginals decrease on enlarging $`A`$, since adding independent noise reduces this information. Translation of the sites multiplies endpoints by a nonzero scalar, preserving $`f`$. Use the longer of the intervals ending or beginning at $`v`$, of length $`t\ge n/2`$. The marginal at its terminal site is at most $`f([0,t))/t`$ by decreasing interval increments. Also $`f([0,t))\le\ln K`$. This proves (8) even if $`R`$ is taken only on that longer side. At either end take $`t=n`$. [The geometric marginal entropy inequality](../../solved-conjectures/research/lehmer-mahler-measure/how-slow-binary-growth-can-pass-every-local-independence-test.md).

If $`R`$ contains no primitive repair, the two sets of endpoints with opposite values of the bit at $`v`$ are disjoint: any equality gives a signed return, which splits into conformal primitive parts, one containing $`v`$. Here conformal means that each part retains the signs in the original equality. Consequently failure to contain a repair forces $`I_R=\ln2`$. On success $`\sum_{T\subseteq R}a_T\ge1`$. Markov and (8) now give (7).

For the spread distribution take $`\theta=8h/\ln2`$ at sufficiently small $`h`$. By (8) a repair exists with probability at least $`3/4`$. Markov's inequality gives $`|R|\le8\theta n`$ except with probability at most $`1/8`$. Short repairs cost at most $`\sum_{1\le j\le j_0}U_j\theta^j=o(1)`$, with $`j_0=\lfloor c(\ln(1/\theta)/\ln\ln(1/\theta))^{1/4}\rfloor`$ for small enough $`c`$; the bounded sign choices are absorbed into $`U_j`$. Indeed $`Cj^5\ln(2j)\le \tfrac12j\ln(1/\theta)`$ throughout this range. Condition on all three good events, of joint probability at least one half eventually, and choose one primitive signed repair from the mask. Its chance of containing any nonempty $`T`$ is at most $`2\theta^{|T|}\le(2\theta)^{|T|}`$. This proves the assertion, with the one-sided version obtained directly from (8).

There is a version using the signs of a single fair binary tape. Choose any $`\omega\to\infty`$ sufficiently slowly that $`\theta=\omega h\to0`$. With tape probability tending to one, all but $`o(n)`$ sites $`v`$ admit a $`(1/(2\theta))`$-spread distribution of primitive flips of their bit, feasible on that same tape, using between $`j_0`$ and $`2\theta n`$ other sites. At a fixed mask, match as many pairs of opposite-bit tapes as possible within each endpoint fiber. The unmatched tape fraction is the mean absolute posterior sign of the distinguished bit. Pinsker's inequality and Cauchy–Schwarz bound it by $`\sqrt{2I_R}`$, so averaging over $`R`$ costs at most $`2/\sqrt\omega`$. A matched partner gives an actual primitive flip through $`v`$ with all signs from the tape. The probabilities of $`|R|>2\theta n`$ and of a repair with at most $`j_0`$ terms are $`o(1)`$ uniformly at every site, by the binomial tail and the preceding completion sum. The expected fraction of sites for which, conditional on the tape, these tests have joint success probability below one half is therefore $`o(1)`$. Markov gives the stated typical-tape conclusion; selecting the flip from the successful masks gives (2)'s spread argument again. The distributions at different sites can depend on the tape. [Bit matching and posterior sign, equation (1)](../../solved-conjectures/research/lehmer-mahler-measure/how-overlapping-subsets-hide-one-bit-of-a-prime-cycle-sum.md#one-collection-of-weights-controls-every-subset).
