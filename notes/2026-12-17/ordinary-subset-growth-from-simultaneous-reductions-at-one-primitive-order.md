# Ordinary subset growth from simultaneous reductions at one primitive order

Let $`p`$ be prime, $`x\in\mathbb F_p^\times`$, and let $`Y_n`$ count the distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$. Choose any $`t\ge\max(n,2)`$ and set $`O=\mathbb Z[\zeta_t]`$. Suppose that for a nonzero ideal $`I\subseteq O`$ of index $`N`$, every signed difference $`F`$ between two length-$`n`$ binary words with equal sum at $`x`$ satisfies $`F(\zeta_t)\in I`$. The following bounds apply at the original prime.

* If $`\gcd(N,t)=1`$ and $`\ln N\ge t/4`$, then $`Y_n\ge e^{n/18}`$.
* With arbitrary $`N`$, the same conclusion holds if $`\ln N\ge t/2`$.
* For every fixed $`\delta>0`$, the condition $`\ln N\ge\delta t`$ already gives $`Y_n\ge e^{c(\delta)n}`$ without coprimality.

There is no restriction on $`\varphi(t)/t`$ or on the size of $`t/n`$. More generally, compare an original list of $`n`$ weights with $`\zeta_t^{a_1},\ldots,\zeta_t^{a_n}`$ on **any** $`n`$ distinct sites modulo $`t`$. It suffices that equal binary sums on the original list always give equal readings modulo $`I`$ on the comparison list. This transfers jointly across auxiliary primes by intersecting their observation ideals. Distinct prime ideals contribute their log indices additively, including powers when the readings are made at higher precision. [Previous entropy bound for successive observations](ordinary-subset-entropy-from-successive-residual-evaluations-of-the-same-bits.md)

Multiple orders dividing a common period may also contribute to the same exponential bound. The sum in (3) caps the contribution of each proper order by one quarter of its degree.

## The exact minimum determinant at a finite quotient

Map $`\mathbb Z^t`$ onto $`O/I`$ by $`(a_j)\mapsto\sum_{j<t}a_j\zeta_t^j\bmod I`$, indexing positions from zero. Write $`K`$ for its kernel and $`C_t`$ for the kernel at $`\zeta_t`$ in characteristic zero. Denote by $`\mu(L)`$ the minimum log covolume per rank over nonzero sublattices of $`L`$, using Euclidean covolume in the span. Then

~~~math
 \begin{aligned}
 \gcd(N,t)=1 &\quad\Longrightarrow\quad
       \mu(K)=\min\{\mu(C_t),(\ln N)/t\},
 \\ \mu(K)&\ge\min\{\mu(C_t),(\ln N)/(2t)\}
                  \quad\text{for every }I.
 \end{aligned} \tag{1}
~~~

For the exact formula at ramified ideals, let $`E`$ be a nonempty subset of the divisors of $`t`$, put $`B=\prod_{a\in E}\Phi_a`$, $`A=(X^t-1)/B`$, and $`e=\deg B`$. Then $`\mu(K)`$ is the minimum over $`E`$ of

~~~math
 \frac{1}{e}\left(\frac12\ln|\mathrm{Res}(A,B)|
          +\begin{cases}
             0,& t\notin E,
             \\ \ln N-\ln[O:I+A(\zeta_t)O],&t\in E .
           \end{cases}\right).                                         \tag{2}
~~~

To see this, take a saturated sublattice of minimum log covolume per rank and maximal rank among minimizers. The covolume inequality for intersection and sum shows that the sum of any two minimizers is a minimizer. Hence its span is cyclic-shift invariant. The shift has squarefree rational characteristic polynomial $`X^t-1`$, so the active rational space corresponds to some $`E`$. The integral points in it are exactly the coefficient vectors of $`A`$ times the integral polynomials of degree below $`e`$. Their covolume $`D_E`$ equals $`|\mathrm{Res}(A,B)|^{1/2}`$, since the active lattice and its primitive orthogonal complement have equal covolume and their direct sum has index the absolute Sylvester determinant. [Invariant minimizing spans and covolumes](../2026-12-15/the-exact-minimum-determinant-of-cyclotomic-relations.md#reduction-to-a-cut-in-a-finite-graph)

If $`t\notin E`$, these vectors all vanish at $`\zeta_t`$. Their normalized log covolume is at least $`\mu(C_t)`$. Otherwise $`e\ge\varphi(t)`$, and the available multiples of $`A`$ span exactly the ideal $`A(\zeta_t)O`$ on evaluation, because the first $`\varphi(t)`$ powers already span $`O`$. The image in $`O/I`$ thus has size $`N/[O:I+A(\zeta_t)O]`$. This proves (2).

The index loss divides both $`N`$ and $`|\mathrm{Res}(A,\Phi_t)|`$. Each prime dividing that resultant divides $`t`$, since $`X^t-1`$ is squarefree modulo every other prime. Thus the loss is one in the coprime case. The active lattice then has log covolume at least $`\ln N`$, and $`e\le t`$. In the general case the log loss is at most $`\ln|\mathrm{Res}(A,\Phi_t)|\le2\ln D_E`$. The log covolume of the kernel in this space is therefore at least both $`\ln D_E`$ and $`\ln N-\ln D_E`$. Their maximum is at least $`(\ln N)/2`$. The upper bounds $`\mu(K)\le\mu(C_t)`$ and $`\mu(K)\le(\ln N)/t`$ follow by inclusion and by taking $`K`$ itself. This proves (1).

The cyclotomic determinant inequality gives $`\mu(C_t)\ge1/4`$. Padding with zeros embeds the relations of any mask of distinct sites isometrically into $`K`$. The finite binary support theorem for abelian groups gives at least $`e^{n/18}`$ sums when the minimum normalized log determinant is $`1/4`$ or larger. At any lower value $`a>0`$ it gives $`\ln Y_n\gg n a/(1+\ln\ln(4/a))`$ for $`a\le1/4`$. Finally, each of these different sums in the quotient requires a different original binary endpoint by the observation hypothesis. This proves all three assertions. [Cyclotomic determinant bound](../2026-12-15/the-exact-minimum-determinant-of-cyclotomic-relations.md) · [Finite binary bound and its explicit constant](../2026-12-15/ordinary-subset-counts-from-the-minimum-determinant-of-relations.md)

The factor of two in the general lower bound is asymptotically necessary for the determinant. Take $`t`$ prime and $`I=(1-\zeta_t)`$, of index $`N=t`$. The evaluation is the sum of the integer coordinates modulo $`t`$. Its kernel contains the rank-$`(t-1)`$ lattice of integer vectors with coordinate sum zero, of covolume $`\sqrt t`$. Hence $`\mu(K)\le (\ln t)/(2(t-1))`$, whereas $`\mu(C_t)=(\ln t)/2`$ because the native relation lattice consists of multiples of the all-ones vector. The ratio to $`(\ln N)/t`$ tends to $`1/2`$.

## Adding contributions from different orders in one period

Allow an ideal $`I_a\subseteq\mathbb Z[\zeta_a]`$ of finite index $`N_a`$ at each divisor $`a\mid t`$, using the unit ideal of index one for an unused divisor. Assume every $`N_a`$ is coprime to $`t`$. The original binary partition must determine all the indicated readings on the same list of sites, now evaluated at each $`\zeta_a\bmod I_a`$. Set $`c=1/4`$ and

~~~math
             V=\ln N_t+
                 \sum_{\substack{a\mid t\\a\ne t}}
                           \min\{\ln N_a,c\varphi(a)\}.                  \tag{3}
~~~

When $`V\ge\delta t`$ the original word has a positive exponential rate depending only on $`\delta>0`$. When $`V\ge t/4`$ it has at least $`e^{n/18}`$ distinct sums. Different orders may be tested at the same rational prime. In particular a fixed positive proportion of the total dimension $`t=\sum_{a\mid t}\varphi(a)`$ may be spread across orders with $`\ln N_a\ge\epsilon\varphi(a)`$, for fixed $`\epsilon>0`$.

Indeed let $`K_{\rm all}`$ be the kernel of the simultaneous readings on the full cycle. With the notation from (2),

~~~math
       \mu(K_{\rm all})=
         \min_E\frac{\ln D_E+\sum_{a\in E}\ln N_a}
                        {\sum_{a\in E}\varphi(a)}
                 \ \ge\ \min(c,V/t).                                  \tag{4}
~~~

For the equality, the integral points of the space for $`E`$ are the multiples of $`A`$. They vanish at every order outside $`E`$ and surject onto all indicated quotients inside $`E`$ simultaneously. To verify surjectivity, take $`M=\prod_{a\mid t}N_a`$. When $`M>1`$, the cyclotomic factors of $`X^t-1`$ are pairwise comaximal in $`(\mathbb Z/M\mathbb Z)[X]`$ since their pairwise resultants are units there. Modulo $`B`$, the remaining factor $`A`$ is invertible. The Chinese remainder theorem and reduction by each $`I_a`$ now give every tuple from a multiple of $`A`$ whose multiplier has degree below $`\deg B`$. All the quotients are annihilated by $`M`$. For $`M=1`$ surjectivity is immediate. This proves the claimed image index and hence the equality.

If $`t\notin E`$, the active integer vectors are native relations at order $`t`$ and $`\ln D_E\ge ce`$. If $`t\in E`$, the primitive orthogonal complement consists of such relations, so $`\ln D_E\ge c(t-e)`$. Because $`t-e=\sum_{a\notin E}\varphi(a)`$, this pays for every missing capped term of (3). The active terms pay at least the rest of $`V`$, including the entire $`\ln N_t`$. Dividing by $`e\le t`$ proves the lower bound in (4). Apply the same support estimate and zero padding as in (1). This argument uses the integral covolume of the unobserved orders even when their auxiliary indices are all one.

## A quantitative converse using a uniform torus lift

Put $`g=(\ln Y_n)/n`$. Suppose $`g\to0`$ on the original consecutive positions and $`(N,t)=1`$. Uniformly over the ideals, without a totient restriction,

~~~math
 \frac{\ln N}{t}
 \ \le\ \left(\frac{n\lceil t/n\rceil}{2t\ln2}+o(1)\right)
                       g\ln\ln(1/g).                                   \tag{5}
~~~

Write $`b=(\ln N)/t`$, which tends uniformly to zero by the third assertion. When $`b\le1/4`$, every sublattice of $`K^*`$ has covolume at least $`e^{-be}`$ in its rank $`e`$. Indeed its largest minimizing span is again cyclic-shift invariant. In an active space omitting $`t`$, the dual adds no index beyond the integer points. Every added class in $`K^*/\mathbb Z^t`$, the character group of $`O/I`$, is killed by $`\Phi_t(S)`$ for the cyclic shift $`S`$. In this span it is killed also by $`B(S)`$, so its order divides both $`|\mathrm{Res}(\Phi_t,B)|`$ and $`N`$ and is one. If $`t`$ belongs to $`E`$, the possible index is at most $`N`$. The primitive orthogonal complement of the integral points in this span consists of native cyclotomic relations, hence $`\ln D_E\ge(t-e)/4`$ (including the full span). Thus the dual log covolume is at least $`(t-e)/4-bt\ge-be`$.

Set $`s=e^b`$. The lattice $`K/s`$ has dual $`sK^*`$ whose sublattice determinants are at least one. The lattice lift theorem supplies a symmetric random vector uniform modulo $`K/s`$ with a $`(2\pi/\mathrm e)`$-strongly log-concave density. Multiply the vector by $`s`$ and denote it by $`X`$. Its law modulo $`K`$ is uniform, and each coordinate satisfies $`\Pr(|X_i|\ge su)\le2e^{-c_0u^2}`$ with $`c_0=\pi/\mathrm e`$. [Letwin, Reis and Rothvoss, Theorem 1.1 and Lemma 2.1(iii)](https://arxiv.org/pdf/2610.29238v2#page=2)

Round the coordinates to their nearest integers $`a_i`$. The resulting vector is exactly uniform modulo $`K`$, since its $`N`$ rounding cells on the torus are translates of the unit cube. For $`w\ge1`$ put $`h=2\lceil ws\rceil+1`$ and write $`a_i=h u_i+v_i`$ with $`|v_i|\le(h-1)/2`$. If $`|u_i|\ge j\ge1`$ then $`|X_i|\ge(j-1/2)h\ge jws`$. Put $`z=e^{-c_0w^2}`$. The coordinate tails give $`\mathbb E|u_i|\le2z/(1-z)`$. Comparing the law of $`u_i`$ with probabilities proportional to $`z^{|k|/2}`$ gives the Shannon entropy bound

~~~math
       \mathsf H(u_i)\le c_0w^2 z/(1-z)+\ln((1+\sqrt z)/(1-\sqrt z)).
~~~

By subadditivity the centered digit vector $`v`$ has residue entropy at least $`\ln N-\sum_i\mathsf H(u_i)`$. Translate its digits into $`[0,h-1]`$ and use $`m=\lceil\log_2 h\rceil`$ binary places. Split each binary layer of length $`t`$ into $`\lceil t/n\rceil`$ consecutive blocks. Each block has at most $`Y_n`$ possible residues since shifting a block multiplies its readings by a unit and shorter blocks can be padded with zeros. Consequently $`\ln N\le m\lceil t/n\rceil\ln Y_n+\sum_i\mathsf H(u_i)`$.

Take $`w=\sqrt{4\ln(1/g)/c_0}`$. Then the overflow entropies are $`O(g^2)`$ and $`m=(\ln\ln(1/g))/(2\ln2)+O(1)`$ since $`s\le e^{1/4}`$. Dividing by $`t`$ proves (5). The coefficient is at most $`1/\ln2+o(1)`$ in general and $`1/(2\ln2)+o(1)`$ when $`t/n\to\infty`$.

For a test with no ideals specified, take the ideal generated by all matching word differences evaluated at $`\zeta_t`$. If it is nonzero, (1) uses its full index. If it is zero, all differences vanish in characteristic zero and the native determinant bound gives $`Y_n\ge e^{n/18}`$. The supply of a quotient meeting a fixed positive index threshold at every slow candidate, or an independent growth estimate when this fails, remains open.
