# Which adaptive sign repairs can mistake a prime for a native source

Write $`d_*=\inf_\alpha d(\alpha)`$ for the infimum of the limiting mean normalized Hamming distance from a full sign word to a ternary zero at a nontorsion algebraic unit. A repair may erase or flip a sign, paying one in either case. Write $h(t)=-t\log t-(1-t)\log(1-t)$ and $g(t)=h(t)+t\log 2$. Consider two independent sign words of widths $k,m$ with $k\le m$ and $k\to\infty$, each allowed to edit at most a fraction $\eta$ of its own sites. Independently sample a prime of $\lfloor\beta m\rfloor$ bits with fixed $\beta>0$. Common scalar marks must have order greater than $m^{4/3}$. The term *native* means that both repaired polynomials share a characteristic-zero nontorsion factor. [Definition of the repair speed and fixed-source transfer](how-many-coefficients-of-two-random-sign-words-must-change-at-one-prime.md#fixed-source-threshold-and-deterministic-block-orderings)

The two candidate families can each be chosen after seeing both words and the prime. For $`0<\eta<d_*`$ the probability of a purely accidental success is
```math
        O(m^{O(1)})\exp[(m+k)g(\eta)-\beta m\log 2].                  \tag{1}
```
Indeed at each word the number of modified polynomials is at most $\sum_{i\le\eta m}\binom mi2^i$ at width $m$, and similarly at width $k$. For each pair strip initial monomials. Charge every root belonging to an irreducible of the first polynomial that does not divide the second to a nonzero resultant. There are at most polynomially many prime divisors of such resultants per pair and the prime interval has order $2^{\beta m}/m$. Cyclotomic roots cannot reach the order cutoff for large $m$. Estimate (1) holds for every $\eta<1/2$. [Resultant charge and root-order cutoff](two-signings-on-exactly-one-quarter-of-the-positions-at-one-prime.md#transfer-to-the-prime-test)

## Counting all ternary returns at high Mahler measure

For a monic integral $F$ of degree $d$ and Mahler measure $M\ge2$, write $N_m(F)$ for the number of width-$`m`$ polynomials with coefficients in $`\{-1,0,1\}`$ divisible by $F$, including zero. Uniformly in $d\le m$ one has
```math
      N_m(F)\le \exp[m/(2\sigma^2)]D_{\sigma/M}^{m-d}
              \le \exp[O(m\log M/M^2)]
              \quad\big(\sigma=M/\sqrt{4\log M}\big),                 \tag{2}
```
where $D_s=\sum_{j\in\mathbb Z}e^{-j^2/(2s^2)}$. The first inequality holds for every $\sigma>0$. To see this, reflect the roots inside the unit circle across it, replacing each such linear factor $T-z$ by $1-\bar zT$ and leaving the others unchanged. The resulting $F^\sharp$ has the same circle modulus as $F$ and constant coefficient of modulus $M$. Conjugate pairing makes it real. For an integral cofactor $L$ of degree below $m-d$, Parseval gives $`\|FL\|_2=\|F^\sharp L\|_2`$ in coefficient norm. Every ternary numerator has squared norm at most $m$. For the sum of the weights $`\exp(-\|F^\sharp L\|_2^2/(2\sigma^2))`$ over all such integral $L$, retain just the first $m-d$ output coordinates. They depend triangularly on the cofactor coordinates, with diagonal coefficient of modulus $M$. Sum out the last cofactor coordinate first and repeat. A translated Gaussian sum over a one-dimensional lattice is at most its unshifted value by Poisson summation. The bound is $D_{\sigma/M}^{m-d}$. Finally $D_{1/\sqrt{4\log M}}=1+O(M^{-2})$. This proves (2) while counting all erasure supports together. [Reflected Gaussian lattice estimate](../../solved-conjectures/research/lehmer-mahler-measure/what-an-almost-invariant-vector-costs-in-degree-and-mahler-measure.md#a-gaussian-digit-test-retaining-both-degree-and-measure)

Each fixed ternary repair has at most $\sum_{j\le\eta m}\binom mj$ full sign words in its radius-$`\eta m`$ neighborhood, because filling its zeros with fixed signs can only decrease the distance. For a fixed large cutoff $M_0$ and $`\eta<d_*`$, all shared native factors of measure at most $M_0$ together have probability $\exp[-c_\eta m+o_{M_0}(m)]$. The long-word mean repair distance at each such factor is at least $`m d_*`$ by subadditivity, so bounded differences applies uniformly. There are $\exp[O_{M_0}(m/\log(2m))]$ candidates through degree $m$ for **every fixed** $M_0$. [Bounded-measure catalogue](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

For native factors of larger measure, enumerate all edits of the shorter word and expose its at most $k$ factors for each edit. Equation (2) and the neighborhood count give
```math
   \Pr(\text{common native factor with }M>M_0)
     \le m^{O(1)}\exp[k g(\eta)+m(h(\eta)-\log2+\epsilon_{M_0})],
             \qquad \epsilon_{M_0}\to0 .                               \tag{3}
```
In particular for $m$-bit primes the condition $(1+\limsup k/m)g(\eta)<\log2$ controls both (1) and (3). At tolerances above $`d_*`$ choose a fixed source whose speed is less than $\eta$. At a positive limiting lower fraction of the primes an eligible scalar reduction exists, and both words admit native repairs with probability tending to one there.

## Keeping the exact erasure counts in two equal widths

At $k=m$ equation (3) can be sharpened. Write $a_i m$ for the number of erasures of a proposed repair in word $i$. At fixed $a_i$, the entropy price for listing the first possible edit patterns per site is
```math
           h(a_1)+(1-a_1)h((\eta-a_1)/(1-a_1)).
```
For each ternary repair of the second word with $a_2m$ zeros, its full-sign neighborhood has logarithmic size per site at most
```math
          a_2\log2+(1-a_2)h((\eta-a_2)/(1-a_2)).
```
Equation (2) bounds the number of second repairs per exposed factor, independently of $a_2$. Exchange the two words and take the smaller of the two resulting exponents. It is at most their average. Summing over the polynomial number of erasure-count pairs proves the upper bound $\exp[m(V(\eta)-\log2+\epsilon_{M_0})+O(\log m)]$ for common large-measure native factors, where
```math
 V(\eta)
 =\max_{0\le a\le\eta}\{h(a)+a\log2+2(1-a)h((\eta-a)/(1-a))\}
 =\inf_{0\lt t\le1}\{\log(1+2t+3t^2)-2\eta\log t\}.                     \tag{4}
```
Indeed a site of the first type has weight $2t^2$, and the other type contributes $(1+t)^2$ for two independently specified flip decisions. At the minimizing $t$ the mean cost is $2\eta$. The two flip margins are equal by symmetry, so entropy maximization attains (4). Equivalently the minimizer is the positive solution of $3(1-\eta)t^2+(1-2\eta)t-\eta=0$. One gets $V(0.099)<0.663<\log2$.

Consequently, throughout $`\eta<\min(d_*,0.099)`$ genuine common factors are exponentially unlikely even at equal widths. The accidental-prime union remains a separate condition $2g(\eta)<\beta\log 2$. At $\beta=1$ this covers all $\eta$ below $`\min(d_*,0.0839732521)`$. For example if $`d_*<0.099`$, the original $m$-bit-prime test at widths $\lfloor0.77m\rfloor$ and $m$ has exact threshold $`d_*`$ away from equality, since $1.77g(0.099)<\log2$. At equal widths and original prime size, the accidental-prime bound between $0.0839732522$ and $`d_*`$ remains open if that interval is nonempty.

## A sharp limitation of the pairwise prime count

Root counts and even a simultaneous bound on the number of bad primes for every coprime pair permit an abrupt transition at the exponent in (1). The following finite incidence construction isolates the missing arithmetic statement. Fix $0<\eta<1/2$ with $2g(\eta)>\log2$, and let both widths be $m$. For all sufficiently large $m$ there is a table assigning eligible scalars to ternary polynomials at each $m$-bit prime with these properties.

- Each positive-degree polynomial receives at most its degree in labels. Monomial shifts and changes of overall sign preserve labels. Reversing the coefficients inverts the labels.
- Every two integral polynomials in the table with no common positive-degree factor after stripping initial monomials have a common label in at most $O(m/\log m)$ of the primes.
- At every prime and for **every** pair of full input sign words, their radius-$`\lfloor\eta m\rfloor`$ ternary repair lists have a common label.

This table concerns incidence alone. Its labels need not solve the polynomial equations.

For the construction group all nonzero polynomials of width $m$ by stripping initial monomials, overall sign and reversal. A class has size at most $4m$. Assign no labels in degrees zero and one. At each prime choose independently across all remaining classes and primes a uniform scalar of order greater than $m^{4/3}$. There are $p-O(m^{8/3})$ available nonzero scalars up to an absolute additive constant, by counting the roots of $T^j-1$ for each smaller $j$. Choose one normalized representative per class. For a class inequivalent to its reversal under overall sign and shift, assign its sampled scalar to polynomials in one orientation and its inverse in the other. For a class fixed by reversal under sign and shift, assign both inverse labels. Empty labels may be used for zero.

Pairs from distinct classes have probability $O(2^{-m})$ of a common label at each prime, independently across primes. Opposite orientations within a nonsymmetric class have disjoint labels, and identical stripped polynomials of positive degree share an integral factor. The number of common labels across characteristics for a fixed coprime pair counts at most $O(2^m/m)$ independent Bernoulli trials with mean sum $O(1/m)$. The probability that this count reaches $C m/\log m$ is at most $(O(1/m)/(C m/(e\log m)))^{C m/\log m}$. Taking $C$ large allows a union bound over all $9^m$ ordered polynomial pairs.

Each repair list has $\exp[m g(\eta)+O(\log m)]$ elements. Every one has at least $(1-\eta)m$ nonzero digits and hence stripped degree at least two for large $m$. Each list meets exponentially many distinct classes even after dividing its size by $4m$. Select from the two lists equally sized sublists using distinct classes throughout both. This can be done with at least half the smaller class count, even if the two original lists coincide. If necessary thin each sublist further so that its size $N$ satisfies $2^{m/2}\exp(c_\eta m)\le N\ll 2^{(1-\delta_\eta)m}$ for some $c_\eta,\delta_\eta>0$. At a fixed prime each selected polynomial supplies at least one uniform eligible label, independently across these sublists. Except with probability $\exp(-cN)$ the first sublist occupies at least $N/2$ distinct labels. Indeed while exposing the labels the conditional chance of reusing one is $O(N/2^m)$. Conditional on this occupancy the probability that the second sublist misses all of them is at most $\exp(-N^2/(2p))$. These exceptional probabilities are doubly exponentially small. The union over at most $4^m$ input pairs and all $m$-bit primes still tends to zero. Both requested table properties therefore hold simultaneously. Any extension of (1) beyond this threshold for actual polynomial roots requires an arithmetic property beyond these incidence and coprime-pair estimates.

## Equal, opposite and reversed repairs

For $0<\eta<1/4$ put $b=\lfloor\eta m\rfloor$. The probability that the two full words can be repaired to equal or opposite polynomials, without shifts, is exactly
```math
                       2^{1-m}\sum_{j=0}^{2b}\binom mj .
```
For equality each mismatch costs at least one edit across the two words. When there are at most $2b$ mismatches, split them between the two budgets and flip one sign at each. For opposite words the agreements play the same role. The two events are disjoint for $4b<m$. A relative shift by $j\ge0$ forces $j$ endpoint erasures in each word, and the overlap obeys the necessary binomial bound $`\mathop{\mathrm{Bin}}(m-j,1/2)\le2b-2j`$. Its probability is at most $`\Pr(\mathop{\mathrm{Bin}}(m,1/2)\le2b)`$ by adding $j$ independent bits. Reversal preserves this calculation. Thus all these planted identities together have exponent $\log 2-h(2\eta)>0$, even before a prime root is imposed.

## The obstruction for linear forms with genuine readings on every aligned block

The failure of incidence counting also persists for additive readings that implement genuine power evaluation throughout each of many long blocks. Take $m/\log m\ll r=o(m)$ with $r\log m/m\to\infty$, and write $A(T)=\sum_bT^{br}A_b(T)$ with block degrees below $r$. At each eligible mark of each prime choose independent coefficients $u_b$ uniformly in $\mathbb F_p^\times$ and define
```math
                              L_{p,x}(A)=\sum_b u_b A_b(x).
```
The zero test on every polynomial supported in any one aligned block is exact at every $p,x$. The following three properties hold simultaneously for some choice of the table at every sufficiently large width. Every nonzero ternary polynomial has at most its degree many zero marks per prime. Every two ternary polynomials with coprime stripped parts have common marks in at most $O(m/\log m)$ primes. Whenever $2g(\eta)>\log2$, the two radius-$`\eta m`$ repair lists of **every** pair of full words have a common zero mark at **every** prime. These are linear functionals of the polynomial coefficients. The relative scale between successive blocks is random.

For the root bound, forced marks where all blocks vanish are genuine. Their number is at most the degree of the last nonzero block polynomial $A_j$, or $\deg A-jr$. At other marks the probability of zero is at most $1/(p-1)$ by conditioning on all but one nonzero coordinate. These trials are independent across marks. For single-block polynomials there are no additional roots. For multiblock polynomials $j\ge1$, so the budget remaining after forced roots is at least $r$. The probability of exceeding it is at most $(O(1)/r)^r$, allowing a union over all $3^m$ polynomials and all primes.

For the prime budget first suppose the two block vectors are independent over $\mathbb Q(T)$. Some nonzero two-by-two minor has degree below $2r$ and integer coefficients bounded in absolute value by $2r$, so stays nonzero as a polynomial modulo every $m$-bit prime. At all but $2r$ marks, rank two bounds the probability that both readings vanish by $(p-1)^{-2}$. At rank one the bound is $(p-1)^{-1}$. Rank zero implies both ordinary full polynomials vanish at $x$, and for coprime stripped parts contributes to only $O(\log(2m))$ primes by the genuine resultant charge. Apart from those deterministic primes the chance of any common mark is $O(r/p)$. The sum of these probabilities over primes is $O(r/m)$, and the independent-prime tail at $Cm/\log m$ permits a union over all pairs. If the block vectors are rationally proportional, write $A_b=D H_b$ with the $H_b$ collectively coprime. Then $B_b=E H_b$ for a polynomial $E\in\mathbb Q[T]$. The full polynomials share $\sum_b T^{br}H_b(T)$. For coprime stripped parts this is a monomial up to a nonzero scalar. Since $\deg H_b<r$, there is then just one nonzero block for either vector and all their common readings are genuine.

It remains to verify success of every two-word repair list. Work only at eligible marks where evaluation on width-$`r`$ ternary polynomials is injective. There are at most $r5^r$ exceptional scalars, by taking differences. At any prime there are still $(1-o(1))p$ available independent marks. Use four fixed complete blocks in the first repair word to plant the constant polynomials $1,1,0,0$. In the second word plant $0,0,1,1$. Overwriting those blocks costs at most $4r=o(m)$ edits in each word. The remaining positions in each list give $\exp[m g(\eta)+o(m)]$ distinct candidates. Thin to a common size $N$ between $2^{m/2}\exp(c_\eta m)$ and $2^{(1-\delta_\eta)m}$.

At a fixed injective mark the two block-value vectors $v,w$ from any candidate pair are linearly independent. Their span contains no coordinate vector, since every nonzero combination has two equal nonzero entries among the four markers. For uniform unrestricted weights the probability of vanishing on the pair is $p^{-2}$, and conditional on this vanishing each single weight is uniform. Restricting the weights to be nonzero gives probability at least $(1-O(m/p))p^{-2}$. Distinct candidate pairs define distinct two-dimensional spans, by the planted coordinates and injectivity on each block.

Of the ordered choices of two distinct pairs, at most $O(3^r N^3)$ have a joint span of dimension three. If they agree on a vector, there are $O(N^3)$ choices. Otherwise their common nonzero vector forces $w-w'$ proportional to $v-v'$ by comparing markers. After $v,w,v'$ are fixed, choose a block where $v-v'$ is nonzero. There are at most $3^r$ possibilities for the polynomial in that block of $w'$. Each fixes the proportionality scalar and then fixes every block of $w'$ by injectivity. The remaining choices have rank four. The joint zero probability at rank $j$ is at most $(p-1)^{-j}$ by exposing pivot coordinates.

Let $X$ count candidate pairs on which one such marking functional vanishes. The preceding bounds give
```math
 \mathbb E X\gg N^2/p^2,\qquad
 \mathbb E X^2\ll N^2/p^2+3^rN^3/p^3+N^4/p^4\ll N^2/p^2 .
```
Cauchy–Schwarz gives a success probability at least $cN^2/p^2$ per mark. All the retained marks are independent, so the failure probability is at most $\exp[-c'N^2/p]$ for each input pair and prime. The union over all inputs and primes tends to zero. This proves the three properties for a single table. The argument identifies a specific relation unavailable from local scalar data and linearity alone, namely the prescribed factor $x^r$ between all adjacent block readings.
