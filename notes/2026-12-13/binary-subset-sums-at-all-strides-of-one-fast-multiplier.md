# Binary subset sums at all strides of one fast multiplier

Write $`A_m(x)=\{\sum_{i=0}^{m-1}\epsilon_i x^i:\epsilon_i\in\{0,1\}\}`$, $`m=\lceil\log_2p\rceil`$. For a nontorsion algebraic unit $`\alpha`$ let $`s(\alpha)=\inf_n n^{-1}\log_2|A_n(\alpha)|`$ and $`\sigma=\inf_\alpha s(\alpha)`$. The inner infimum is a limit by submultiplicativity. The question in the prime cyclic group is whether $`\sigma>0`$. [Native and finite-field growth theorems](https://arxiv.org/html/1810.13363)

Take the **first two distinct primes** $`r,s>\sqrt m`$. For every $`\epsilon>0`$, on a positive proportion of the primes in every sufficiently large dyadic interval there is a single $`w`$ of order $`U>\sqrt p`$ with $`(U,rs)=1`$ such that

```math
 \begin{split}
 |A_m(w^r)|,\ |A_m(w^s)|&\le p^{\sigma+\epsilon},
 \\ |A_m(w^a)|&\ge p/(\ln p)^5
       \quad (1\le a\le 2m,\ \gcd(a,rs)=1).
 \end{split}                                                            \tag{1}
```

In particular the lower bound holds at $`w`$ and at $`w^{r+s}=w^r w^s`$. The three multipliers $`w,w^r,w^s`$ have the same multiplicative order. These assertions are unconditional. Under GRH for the one-unit residual-index theorem one can additionally take $`U=p-1`$.

Thus Lehmer is equivalent to the following finite-field estimate. For some $`\delta>0`$, on a density-one set of primes, every $`w`$ of order greater than $`\sqrt p`$ coprime to $`rs`$ satisfying the second line of (1) obeys

```math
                   \max(|A_m(w^r)|,|A_m(w^s)|)\ge p^\delta.             \tag{2}
```

Indeed, outside a density-zero set of primes the higher-order lower bound is $`|A_m(x)|\ge p^\sigma`$ simultaneously in $`x`$. Taking $`\epsilon<\delta`$ in (1) proves the converse if $`\sigma=0`$. The exact density-one lower exponent of the left side of (2) is $`\sigma`$, since every strictly larger exponent fails on a positive fraction of each sufficiently large dyad. The corresponding density-one upper exponent of $`|A_m(w^{r+s})|/\max(|A_m(w^r)|,|A_m(w^s)|)`$ is exactly $`1-\sigma`$. This follows from (1) and the trivial bound $`|A_m(w^{r+s})|\le p`$. [Lower exponent at all high orders and bounded-index selection](the-smallest-binary-growth-rate-among-primitive-roots.md)

## A construction giving the complete list of growth rates

Fix any nontorsion unit $`\alpha`$, of degree $`d`$ and log Mahler measure $`H`$. Before choosing the prime, assign to each integer $`m`$ a squarefree $`D=D_m`$ with

```math
        m\lt D\le C m,\qquad \min_{\ell\mid D}\ell\longrightarrow\infty,
            \qquad \sum_{\ell\mid D}1/\ell=o(1).                        \tag{3}
```

Here $`C`$ is absolute and $`\ell`$ runs over primes. For $`a\le 2m`$, put $`v=(a,D)`$, $`b=D/v`$, $`c=a/v`$. On a positive proportion of primes in each sufficiently large dyad we construct a single $`w`$ such that, uniformly for all $`1\le a\le 2m`$,

```math
 \frac{\ln |A_m(w^a)|}{\ln p}=
 \begin{cases}
    1+o(1) & v=1,\\[2pt]
    s(\alpha^c)+o(1) & v>1.
 \end{cases}                                                            \tag{4}
```

At $`v=1`$ the support is at least $`p/(\ln p)^5`$. This same bound holds whenever binary words at $`\alpha^c`$ have no nontrivial collision, which includes all $`c`$ above a constant depending only on $`\alpha`$. For every nontrivial divisor $`a\mid D`$ with $`a\le 2m`$, the second line has the single rate $`s(\alpha)`$.

Choose a scalar reduction $`y`$ of $`\alpha`$ of order $`U>\sqrt p`$. Such primes occupy a positive proportion of each sufficiently large dyad. On $`X=2^j<p\le 2X`$ the width is $`m=j+1`$, so $`D`$ is fixed throughout the dyad. Brun–Titchmarsh gives $`O(X/((\ell-1)\ln X))`$ primes in the dyad with $`\ell\mid p-1`$ at any $`\ell\mid D`$, since $`\ell\le C m`$. The sum is $`o(X/\ln X)`$ by (3). On the remaining primes set $`w=y^{D^{-1}\bmod U}`$, which has order $`U`$. Then $`(w^a)^b=y^c`$. [High-order scalar reductions](counting-multipliers-of-one-exact-order-from-independent-units.md#an-unconditional-bound-for-one-source-and-its-powers) · [Brun–Titchmarsh inequality](https://math.dartmouth.edu/~carlp/aks0328.pdf#page=30)

## Independent residue classes in characteristic zero

Write $`K=\mathbb Q(\alpha)`$. In its unit lattice modulo torsion the class of $`\alpha`$ is $`t`$ times a primitive vector, for a fixed positive integer $`t`$. If $`\beta^b=\alpha^c`$ and $`e=[K(\beta):K]`$, taking the relative norm implies $`b[N_{K(\beta)/K}\beta]=ce[\alpha]`$ in that lattice. Since $`(b,c)=1`$ and $`(b,t)=1`$ for all sufficiently large $`m`$ by (3), $`b\mid e`$. The defining binomial gives $`e\le b`$. Thus $`1,\beta,\ldots,\beta^{b-1}`$ are linearly independent over $`K`$.

Let $`m_j`$ be the number of sites $`0\le i<m`$ congruent to $`j\bmod b`$. With $`|A_0|=1`$, the exact native cardinality is

```math
        R_a=|A_m(\beta)|=\prod_{j=0}^{b-1}|A_{m_j}(\alpha^c)|.          \tag{5}
```

Indeed each residue class contributes $`\beta^j`$ times a binary sum at $`\alpha^c`$, and the independent basis separates all the choices. In the prime field these native endpoints map onto $`A_m(w^a)`$. To see this without choosing compatible primes of a splitting field, use irreducibility over $`K`$. The ring $`\mathbb Z[\alpha,\beta]`$ is $`\mathbb Z[\alpha][T]/(T^b-\alpha^c)`$ by division by the monic polynomial and independence. Sending $`\alpha\mapsto y,\ \beta\mapsto w^a`$ defines the required homomorphism. In particular $`|A_m(w^a)|\le R_a`$.

## How many distinct native sums can merge modulo the prime

For each $`a`$ fix a binary representative of each of the $`R_a`$ native endpoints and draw two independently and uniformly. For a difference $`V`$ between distinct endpoints its norm in $`K(\beta)`$ is a nonzero integer. All $`db`$ embeddings give

```math
   \ln |N_{K(\beta)/\mathbb Q} V(\beta)|
                   \le db\ln m+c mH.                                    \tag{6}
```

For each conjugate of $`\alpha`$ its $`b`$ roots in the binomial all occur. This explains the coefficient $`c`$ in the radial contribution. Every modular merger forces $`p`$ to divide the norm. At each retained prime there are at most $`d`$ compatible scalar pairs since $`(b,p-1)=1`$ and each reading of $`\alpha`$ therefore admits just one scalar $`b`$th root of its $`c`$th power. Thus the sum over these dyadic primes and compatible scalar pairs of the excess collision probability for one $`a`$ is at most $`d(db\ln m+cmH)/\ln X=O_{\alpha,C}(\ln m+c)`$. The excess counts distinct native endpoints that merge. This argument uses representatives fixed before the prime was chosen.

Summing over $`a\le2m`$ and discarding primes where any excess exceeds $`m^4/X`$ costs $`O_{\alpha,C}(X/m^2)`$ primes. Cauchy–Schwarz now gives, simultaneously at every compatible pair and stride,

```math
        \frac1{R_a^{-1}+m^4/X}\ \le\ |A_m(w^a)|\ \le\min(p,R_a).       \tag{7}
```

There is complete preservation of all word equalities at every stride with $`R_a^2m^4<2X`$. Indeed any merged pair of distinct native representatives contributes at least $`2/R_a^2`$ to the excess. In particular this applies simultaneously through $`R_a\le p^{1/2-\eta}`$ for each fixed $`\eta>0`$ once $`p`$ is sufficiently large.

For $`v=1`$ one has $`b=D>m`$, so $`R_a=2^m`$. For $`v>1`$ every lane length is at least $`\lfloor m v/D\rfloor\to\infty`$ uniformly by (3). Choose an embedding at which $`|\alpha|=R>1`$. For $`R^c\ge2`$, binary words at $`\alpha^c`$ are injective at all lengths because the modulus of the leading term of a nonzero signed word exceeds the sum of the moduli of all earlier terms. Hence $`R_a=2^m`$ for all such $`c`$. In the remaining finite set of $`c`$ the subadditive limits of the native growth rates hold uniformly as the lane lengths tend to infinity. At all strides the logs of the two cardinalities in (7) differ by $`O(\ln m)`$ since $`R_a\le2^m\le2p`$. This proves (4) by (5) and (7), including the claimed $`p/(\ln p)^5`$ lower bounds. For (1), take $`D=rs`$, which satisfies (3) by the prime number theorem, and choose a fixed $`\alpha`$ with $`s(\alpha)<\sigma+\epsilon/2`$.

For the primitive-root version, the one-unit index theorem under GRH supplies a fixed $`h`$ and a positive dyadic fraction with $`U=(p-1)/h`$. Lift $`y`$ to a primitive $`g`$ satisfying $`g^h=y`$ as in the primitive-root count. The finitely many algebraic $`h`$th roots $`\gamma`$ of the conjugates of $`\alpha`$ supply a scalar lift for every such $`g`$ by using an irreducible factor of $`P_\alpha(T^h)`$ vanishing at $`g`$. For each $`\gamma`$, splitting sites modulo $`h`$ gives $`s(\gamma)\le s(\alpha)`$. Use (5)–(7) with $`\gamma`$ as source and $`w=g^{D^{-1}\bmod(p-1)}`$, excluding the union of finitely many exceptional prime sets. Formula (4) holds with $`s(\gamma^c)`$ for the selected source, and this proves (1) at full order when $`\alpha`$ is near the infimum. [GRH and the index map](https://link.springer.com/article/10.1007/s40993-022-00418-6)

## An explicit modulus with many prescribed slow strides

Here is a sequence satisfying (3) with $`D\le 2m`$ and $`(1+o(1))\ln m/\ln\ln m`$ distinct prime factors. For large $`m`$, put $`L=(\ln m)(\ln\ln m)^2`$. Multiply the consecutive primes in $`[L,3L]`$ in increasing order, stopping just before their product would exceed $`m/L^3`$. The prime number theorem gives log product $`(2+o(1))L`$ in the whole interval, so the process does stop. The product $`P`$ attained satisfies $`m/(3L^4)<P\le m/L^3`$. Adjoin the least prime strictly greater than $`m/P`$. It lies between $`L^3`$ and $`6L^4`$, and Bertrand's postulate gives $`m<D<2m`$. All primes are distinct. Since each of the original primes has logarithm $`\ln L+O(1)`$, their number is $`(1+o(1))\ln m/\ln\ln m`$. Their reciprocal sum tends to zero, and the smallest one divided by $`\ln m`$ tends to infinity.

Consequently (4) gives one center where **every** nontrivial divisor stride of this prescribed $`D`$ attains the same exponent $`s(\alpha)+o(1)`$. There are $`\exp((\ln2+o(1))\ln m/\ln\ln m)`$ such strides. At each stride coprime to $`D`$, a proportion $`1-o(1)`$ of $`1,\ldots,2m`$ by the union bound, the support is at least $`p/(\ln p)^5`$. This gives the actual rates at a center with an almost full set of ordinary subset sums. [Earlier count for strides where the product of two supports is small](../2026-12-11/the-sharp-number-and-spacing-of-integer-strides-with-small-binary-support.md)

## The half determinant distinguishes the divisor strides

For $`n\ge1`$ put $`\mathcal D_n(x)=A_n(x)A_n(x)-A_n(x)A_n(x)`$. Suppose $`K\ge1`$ is fixed and the chosen source satisfies $`4K s(\alpha)<1`$. Take $`n=\lceil K m\rceil`$. On a positive fraction of primes in every sufficiently large dyad the same center as in (4) simultaneously satisfies

```math
 \begin{split}
  \tfrac12&\notin\mathcal D_n(w^a)
                 &&(a\mid D,\ 1\lt a\le 2m),
  \\ \mathcal D_m(w^a)&=\mathbb F_p
                 &&(1\le a\le 2m,\ (a,D)=1).
 \end{split}                                                            \tag{8}
```

For a divisor stride $`a>1`$ use (5) at length $`n`$, with $`c=1`$ and $`b=D/a`$. All lane lengths tend to infinity uniformly in these divisors, so there are at most $`X^{Ks(\alpha)+o(1)}`$ native endpoints per stride. For each native determinant $`V`$, the algebraic integer $`2V-1`$ is nonzero since $`1/2`$ is not an algebraic integer. Its absolute norm has log at most $`db\ln(1+4n^2)+2nH`$ by the same embedding bound as in (6). A reduction representing $`1/2`$ forces the prime to divide this norm. Summing across the four native endpoints and the at most $`2m`$ strides removes at most $`X^{4Ks(\alpha)+o(1)}`$ primes, a negligible fraction. The calculation is uniform across the finitely many sources used in the primitive-root version.

For a coprime stride write $`A=A_m(w^a)`$, so $`|A|\ge p/(\ln p)^5`$. For a prescribed nonzero $`t`$, each nonzero row $`(u,v)\in A^2`$ gives a distinct affine line $`uy-vx=t`$. Count its incidences with $`(x,y)\in A^2`$. For sets of points and lines the incidence count differs from the product of their sizes divided by $`p`$ by at most $`\sqrt{p}`$ times the square root of that product because the point-line incidence matrix times its transpose has diagonal $`p+1`$ and off-diagonal one. Here the main term is at least $`|A|^2(|A|^2-1)/p`$ and the error is at most $`\sqrt p\,|A|^2`$. Thus every nonzero $`t`$ occurs, and zero occurs by repeating a row. This proves (8).

In particular (8) already holds unconditionally at natural width $`K=1`$ by taking Lehmer's degree-ten number $`\tau`$, since $`s(\tau)\le\log_2\tau<1/4`$. The direct norm bound below extends this example through every fixed $`K<1/(2\log_2\tau)`$ for either explicit choice of $`D`$. If Lehmer fails, (8) holds for **each** fixed $`K\ge1`$, choosing the source after $`K`$. Conversely, assuming Lehmer, there is a fixed $`K`$ for which every multiplier of order greater than $`\sqrt p`$ attains the half determinant at this width for all sufficiently large primes. [From a Mahler gap to logarithmic-width coverage](how-many-sites-a-difference-of-two-products-of-binary-words-needs.md#a-logarithmic-window-leaving-only-a-subpower-number-of-possible-exceptions)

Taking $`D=rs`$ gives an unconditional two-stride formulation. It suffices to find one fixed $`K`$ such that, on density-one primes, every high-order $`w`$ as in (2) with natural-width support at least $`p/(\ln p)^5`$ at all coprime strides has $`1/2\in\mathcal D_{\lceil Km\rceil}(w^r)\cup\mathcal D_{\lceil Km\rceil}(w^s)`$. The first line of (8) describes what failure of the conjecture would force in exactly this test. The universal hit at a fixed $`K`$ remains open.

## The first width at the two prescribed strides for Lehmer's number

Let $`\alpha`$ be a fixed Salem number in $`(1,\sqrt2]`$, write $`H=\ln\alpha`$, and take either explicit $`D`$ above, or any $`D`$ as in (3) with least prime factor much larger than $`\ln m`$ in ratio. At every compatible scalar reading of this source and radical center, for each nontrivial divisor $`a\mid D`$, put $`z=w^a`$, $`b=D/a`$ and denote the first width at which $`1/2\in\mathcal D_n(z)`$ by $`n_{1/2}(z)`$. Uniformly in these strides,

```math
 \frac{\ln p}{2H}-O_\alpha(b\ln m)
         \ \le\ n_{1/2}(z)\ \le\ \frac{\ln p}{2H}+O_\alpha(1).          \tag{9}
```

Indeed $`\beta^b=\alpha`$ as above. Any successful quadruple forces the prime to divide the nonzero norm of $`2V(\beta)-1`$, of log absolute value at most $`db\ln(4n^2+1)+2(n-1)H`$. This proves the lower bound for $`n=O_\alpha(m)`$. Here $`b\ln m=o(m)`$ uniformly by the least-prime condition. This norm argument at a divisor stride works for every fixed nontorsion unit, with $`H=\ln M(\alpha)`$.

For the upper bound use the even and odd sites at width $`n=\lceil(\ln p)/(2H)+C_\alpha\rceil`$. The even-site support is $`A_{j_0}(\beta^2)`$, with $`j_0=\lceil n/2\rceil`$, and the odd-site support is $`\beta A_{j_1}(\beta^2)`$, with $`j_1=\lfloor n/2\rfloor`$. For all sufficiently large $`m`$, the odd integer $`b`$ is coprime to $`2t`$, so the independent-lane proof for $`(\beta^2)^b=\alpha^2`$ applies. At the positive real number $`\lambda=\alpha^2\le2`$, successive gaps of a finite binary sumset are at most one by induction. At each step the set and its translate by $`\lambda^j`$ have hulls separated by at most one by the geometric sum formula. Induction gives $`|A_j(\lambda)|\ge1+(\lambda^j-1)/(\lambda-1)\ge\lambda^j`$. Formula (5) therefore gives at least $`e^{2H j_i}`$ native points in mask $`i`$ with no loss per lane.

Both masks reduce injectively. For a nonzero difference in one mask the log absolute norm is at most $`db\ln(2n)+(n+1)H\le(\ln p)/2+o(\ln p)<\ln p`$, and the extra scalar in the odd mask is a unit. Give each mask the uniform law on its support, and denote their collision probabilities by $`\kappa_i`$. Then $`p\kappa_0\kappa_1\le p e^{-2H n}<1/10`$ for sufficiently large $`C_\alpha`$. The two-mask collision inequality gives positive probability of each determinant value under four independent samples from the convolution of those laws. Every sample is an ordinary binary word. This proves the upper bound. [Two-mask collision inequality (8)](two-fixed-palindromic-binary-sums-cover-the-prime-field-by-one-determinant.md#counting-four-fair-words-at-every-target)

For the degree-ten source $`\tau`$, at the two primes $`r,s>\sqrt m`$, the first successful widths at **both** $`w^r`$ and $`w^s`$ are consequently $`(2.13463099\ldots+o(1))\log_2p`$. At the same centers the ordinary natural-width supports at these two strides are $`p^{0.23423252\ldots+o(1)}`$ by (4), using the real gap estimate with $`\lambda=\tau`$ and the native Mahler upper bound. On the positive-proportion family of primes from (4) and (8), every determinant value is already represented at natural width at all coprime strides up to $`2m`$. This supplies a numerical lower limit for the constant in the two-stride half-determinant test. The existence of any working constant remains equivalent to the uniform Mahler gap.

## Recovering the common algebraic source from two small supports

There is also an inverse statement for arbitrary centers, without a source given in advance. Take distinct primes $`r<s\le 2m`$ with $`rs>m`$. On a density-one set of primes, let $`w`$ be any element of order greater than $`\sqrt p`$ coprime to $`rs`$. If

```math
  |A_m(w^r)|,\ |A_m(w^s)|\le\sqrt p/(\ln p)^{C_0}                       \tag{10}
```

for a sufficiently large absolute $`C_0`$, the single residue $`w^{rs}`$ is the scalar reduction of a nontorsion unit $`\gamma`$ of degree at most $`m/s`$ and Mahler measure at most two. One prime set works for every pair in the indicated ranges. In particular if $`r\to\infty`$ arbitrarily slowly and $`s`$ is the first prime greater than $`m/r`$, with $`r=o(\sqrt m)`$, the total number of such centers, over all high orders coprime to $`rs`$, is at most $`\exp(O(r/\ln r))`$ on density-one primes. The forward criterion (2) still holds with these two prescribed strides, since $`D=rs`$ satisfies (3).

To prove this, put $`x=w^r`$, $`y=w^s`$. The square-root support lift gives algebraic units $`\beta_x,\beta_y`$ of degree at most $`m`$ and measure at most two which reduce to $`x,y`$ at a single chosen place. One chooses the appropriate conjugate of each marked polynomial at that place. Both units are nontorsion because a cyclotomic polynomial of degree at most $`m`$ has root order at most $`2m^2`$, and reduction cannot increase it. The polynomial-degree bound and measure cap put both lifts into a catalogue of size $`\exp(O(m/\ln m))`$. Simultaneously for all such polynomials and exponents, $`x^s=y^r`$ lifts to $`\beta_x^s=\beta_y^r=\gamma`$. Indeed the product of all nonzero differences of these powers over pairs of complex conjugates is a nonzero rational integer with log absolute value at most $`m^2\ln2+(s+r)m\ln2`$. A nonzero difference vanishing at the place forces $`p`$ to divide that product. Deleting those primes over the whole catalogue and $`r,s\le2m`$ costs $`\exp(O(m/\ln m))`$ primes per dyad. [Square-root support lift and the measure cap](when-a-binary-product-at-a-fractional-power-forces-growth-at-the-original-multiplier.md#from-ordinary-sums-in-the-field-to-a-bounded-list-of-integral-units) · [Simultaneous power relations](which-fractional-powers-can-miss-a-determinant-at-one-exact-order.md#a-simultaneous-sieve-for-the-products-of-the-exponents)

Set $`F=\mathbb Q(\gamma)`$. If $`[F(\beta_x):F]=e_x\lt s`$, the norm $`u=N_{F(\beta_x)/F}\beta_x`$ obeys $`u^s=\gamma^{e_x}`$. Since $`s`$ is prime, choose $`a,b\in\mathbb Z`$ with $`a e_x+b s=1`$. Then $`\delta=u^a\gamma^b\in F`$ satisfies $`\delta^s=\gamma`$. Now set $`e_y=[\mathbb Q(\beta_y):F]`$ and $`v=N_{\mathbb Q(\beta_y)/F}\beta_y`$. In the unit lattice of $`F`$ one has $`r[v]=se_y[\delta]`$. Since $`(r,s)=1`$ this forces $`[v]=s[\lambda]`$ for some nontorsion unit $`\lambda\in F`$. The absolute logarithmic Weil height satisfies $`h(v)=e_y h(\beta_y)`$ because $`v^r=\beta_y^{r e_y}`$. Thus

```math
 \ln M(\lambda)\le [F:\mathbb Q]h(v)/s
                 =\ln M(\beta_y)/s\le(\ln2)/s .
```

This contradicts the lower bound $`\ln M(\lambda)\gg(\ln(2m))^{-3}`$ through degree $`m`$ since $`s>\sqrt m`$, by Dobrowolski's theorem and bounded-degree finiteness. Hence $`[\mathbb Q(\beta_x):F]=s`$. This proves $`[F:\mathbb Q]\le m/s`$ and $`\ln M(\gamma)=\ln M(\beta_x)`$ by the power rule for height. For $`r\to\infty`$ the symmetric argument shows $`[\mathbb Q(\beta_y):F]=r`$ as well, since the putative smaller unit now belongs to $`F`$ of degree at most $`m/s\lt r`$, where the Dobrowolski lower bound exceeds $`(\ln2)/r`$ eventually. [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

The fixed-measure catalogue through degree $`m/s\lt r`$ supplies $`\exp(O(r/\ln r))`$ scalar roots, including their multiplicities as a counting upper bound. On the union of groups of orders coprime to $`rs`$ the $`rs`$th power map is injective, since this union is the prime-to-$`rs`$ subgroup of $`\mathbb F_p^\times`$. Each scalar reading costs at most one center. This proves the count. The bound still allows a bad center at every large prime and does not establish (2). [Catalogue at bounded Mahler measure](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

In this asymmetric test one obtains a quantitative lower bound for the larger of the two supports. For all sufficiently large $`r`$ and primes in the same density-one set,

```math
   \max\{|A_m(w^r)|,|A_m(w^s)|\}
          \ge p^{c_1(\ln\ln r/\ln r)^3} .                            \tag{11}
```

Here $`c_1>0`$ is absolute. If (10) fails, the result follows immediately after reducing $`c_1`$. Otherwise the square-root support lift gives $`|A_m(\beta_x)|\le(1+o(1))|A_m(x)|`$, uniformly at these marks. Since $`[\mathbb Q(\beta_x):F]=s`$ and $`\beta_x^s=\gamma`$, the native support at $`\beta_x`$ is exactly the product over its $`s`$ independent lanes of the support at $`\gamma`$, as in (5). Each length-$`j`$ lane has at least $`2^{j s(\gamma)}`$ endpoints by subadditivity. Dobrowolski at degree at most $`m/s<r`$ and the native growth lower bound in terms of Mahler measure give $`s(\gamma)\gg(\ln\ln r/\ln r)^3`$. Bounded degrees are covered separately by finiteness and the measure cap. Combining these estimates proves (11). The smaller prime stride $`r`$ may tend to infinity as slowly as prescribed, so (11) gives a correspondingly slow loss in the exponent. A single positive exponent uniform as $`r\to\infty`$ is what the conjecture requires. [Native growth lower bound, Theorem 1](https://arxiv.org/html/1810.13363)

There is a pointwise converse for the coprime strides as well. For the deterministic choices $`r,s`$ above with $`r\to\infty`$ and $`rs=O(m)`$, both prime-degree conclusions show that $`w`$ has a native lift $`\theta`$ with $`\theta^{rs}=\gamma`$ and $`[F(\theta):F]=rs`$. Indeed choose integers $`u,v`$ with $`ru+sv=1`$ and put $`\theta=\beta_x^u\beta_y^v`$. Its $`r`$th and $`s`$th powers are exactly $`\beta_x`$ and $`\beta_y`$ by the lifted relation. Its field over $`F`$ therefore has degree a multiple of both $`r`$ and $`s`$, and at most $`rs`$. It reduces to $`w`$. For $`(a,rs)=1`$ one has $`F(\theta^a)=F(\theta)`$ by Bézout, so every coprime stride is natively injective through $`m<rs`$ sites.

To transfer this assertion to all centers satisfying (10), sieve the degree-$`\le m/s`$, measure-$`\le2`$ catalogue for $`\gamma`$, retaining the entries for which $`T^{rs}-\gamma`$ is irreducible over $`F`$. Write $`d_0=[F:\mathbb Q]`$. For a nonzero signed word $`V`$ of width $`m`$ and a coprime stride $`a\le2m`$, its value at $`\theta^a`$ has nonzero norm of log absolute value at most $`d_0rs\ln m+am\ln2`$. For each prime and each scalar image of $`\gamma`$ there is at most one relevant center in the prime-to-$`rs`$ subgroup. Average over differences of independent fair words, with the identical-word event omitted, as in (6)–(7). The sum of all excess collisions over centers, primes and strides for a single catalogue entry is at most $`O(m(d_0^2\ln m+d_0m))`$. With the catalogue count and Markov this gives, on density-one primes,

```math
 |A_m(w^a)|\ge p\exp[-O(r/\ln r+\ln m)]
      \qquad(1\le a\le 2m,\ (a,rs)=1) .                               \tag{12}
```

For example, choose $`r`$ as the first prime above $`\ln m`$. Then $`d_0\le r`$ and both $`d_0`$ and the catalogue size are $`m^{o(1)}`$. The total charge is $`m^{2+o(1)}`$. The threshold $`m^4/X`$ for excess collisions leaves $`o(X/\ln X)`$ exceptional primes and gives the explicit lower bound $`p/(\ln p)^5`$ in (12). Thus in this test **every** high-order center satisfying (10) automatically has almost full support at every coprime stride. This refines the earlier two-prime transfer to unequal primes, to the square-root support cutoff with a logarithmic saving, and to all the indicated coprime strides. [Earlier common-source result for prescribed prime powers](../2026-12-09/two-and-three-prescribed-prime-powers-at-the-square-root-of-the-word-length.md)

A longer prime stride gives an absolute square-root bound. In the range of (10), if $`s\ge m/13`$, then every eligible center satisfies

```math
        \max\{|A_m(w^r)|,|A_m(w^s)|\}>\sqrt p/(\ln p)^{C_0} .           \tag{13}
```

In fact if both were small, the independent $`s`$ lanes in $`A_m(\beta_x)`$ would have lengths at most $`13`$. For any nontorsion algebraic unit $`\gamma`$, its first $`j`$ powers, starting with one, are nonzero and pairwise distinct up to sign. Choose an integer linear functional on the additive lattice they span for which their images are nonzero and distinct up to sign, avoiding the finitely many forbidden hyperplanes. Changing individual signs translates the corresponding subset-sum set, so the native number of sums is at least that for $`j`$ distinct positive integers. In increasing order of these integers one can list a strictly increasing chain starting with zero and the singletons, then the largest plus each smaller singleton, then the two largest plus each remaining singleton, and so on. Hence $`|A_j(\gamma)|\ge1+j(j+1)/2`$. Since $`(1+j(j+1)/2)^2>2^j`$ for $`1\le j\le13`$, there is an absolute $`\eta>0`$ such that each such lane has at least $`2^{(1/2+\eta)j}`$ outcomes. Multiplying over lanes contradicts the square-root support lift for $`x=w^r`$. This proves (13). The prescribed two strides around $`\sqrt m`$ in (2) remain outside this range.
