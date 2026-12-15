# Disjoint equal sums with almost maximal integer boxes on their support

Fix an integer $s\ge2$. At an odd prime $p$, write $m=\lceil\log_2 p\rceil$ and sample a uniform ordered pair of disjoint $k$-subsets $I,J$ of $`\{0,\ldots,m-1\}`$. Put

~~~math
                 H_j(p)=\left\lfloor
                    \frac{p^{1/j}}{(\log p)\log\log p}
                          \right\rfloor,\qquad 2\le j\le s .
~~~

Here and below unsubscripted logarithms are natural, and only sufficiently large primes enter the estimates. Let $B_{s,k}(p,x)$ be the probability of both of the following events.

1. The two sums $\sum_{i\in I} x^i$ and $\sum_{i\in J} x^i$ are equal in $\mathbb F_p$.
2. For every $j\le s$ with $j\ge2$ and every choice of $j$ distinct sites $i_1,\ldots,i_j$ in $I\cup J$, the map $(a_1,\ldots,a_j)\mapsto\sum_h a_h x^{i_h}$ is injective on $`\{0,\ldots,H_j(p)\}^j`$.

Each of these smaller boxes takes $p^{1-o(1)}$ distinct values for fixed $j$ as $p\to\infty$. Its side-length exponent $1/j$ is the largest possible by cardinality. The probability uses all disjoint pairs in the denominator.

**For each fixed $s$, the finite-field conjecture is equivalent to the following estimate.** For every $\epsilon>0$ there exists $0<\eta<1/4$ such that the number of primes $p\le X$ admitting an $x$ of order at least $(\log_2p)(\log_2\log_2\log_2p)$ and some $1\le k\le\eta m$ with $B_{s,k}(p,x)\ge2^{-32k}$ is $O_{\epsilon,s}(X^\epsilon)$. The same equivalence holds with threshold $e^{-\lambda k}$ for any fixed $\lambda>0$. [Unrestricted disjoint test and original finite-field criterion](disjoint-equal-weight-subset-collisions-in-a-prime-cycle.md) · [Breuillard and Varjú, Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3)

The converse gives more precise quantifiers. If the conjecture fails, then for **every** fixed $s\ge2$, $\lambda>0$, $0<\delta<1$ and every sufficiently small fixed $\theta>0$ depending only on those three parameters, there is a constant $c>0$ with the following property. For every sufficiently large integer $m$, at least $c2^m/m$ primes in $(2^{m-1},2^m)$ admit an eligible multiplier and satisfy

~~~math
             B_{s,k}(p,x)\ge e^{-\lambda k},\qquad
             (1-\delta)\lfloor\theta m\rfloor\le k\le\lfloor\theta m\rfloor .
~~~

**One weight $k=k_m$ works for all these primes in the same interval.** The shorter-window integer-box criterion used a preselected list of sites at width comparable to $\log\log p$. Here the boxes concern the support of each counted collision at the full width $\lceil\log_2p\rceil$. [Shorter-window box criterion](../2026-12-14/testing-binary-growth-when-every-small-set-of-steps-has-an-injective-integer-box.md)

## A fixed source with few short rational dependencies

Failure provides nontorsion algebraic units $\alpha$ with arbitrarily small positive $H=\log M(\alpha)$ and with no quotient of distinct conjugates a root of unity. One can collapse each torsion class to the product of its members, a relative norm preserving Mahler measure. For these normalized sources, the rank $R$ of the conjugates as a multiplicative group modulo torsion tends to infinity as $H\to0$. Indeed the Galois action on that lattice has finite image in $\mathrm{GL}_R(\mathbb Z)$, of order bounded as a function of $R$ by Minkowski's theorem. The orbit of the class of $\alpha$ has size its degree, since the conjugate classes are distinct. At bounded degree only finitely many monic integer polynomials have measure at most two, by their coefficient bounds. [Torsion collapse and Galois rank bound](../../research/lehmer-mahler-measure/how-the-rank-of-the-conjugates-limits-the-low-support-multiplier-count.md#preserving-the-measure-when-the-degree-drops)

Take $R\ge s-1$. For each $2\le j\le s$ there is an absolute $C_j$ bounding the number of translation classes of minimal rational linear dependencies of size $j$ among the powers of this source. The coefficients here have arbitrary height. The circuit theorem applies at rank $R\ge j-1$ to distinct powers of a nontorsion algebraic unit. In a window of length $m$ each class has at most $m$ translates. Any dependent set of size at most $s$ contains one of these circuits. [Uniform rational-circuit theorem, equation (1)](../2026-12-13/how-many-shapes-of-sparse-rational-dependence-can-a-small-unit-have.md)

The total number $Y_m(\alpha)$ of ordinary subset sums in the window satisfies

~~~math
                     \log Y_m(\alpha)\le mH+O_\alpha(\log m).
~~~

At each embedding the sums have modulus at most $m\max(1,|\alpha_i|)^{m-1}$. The Minkowski image of $\mathbb Z[\alpha]$ is a fixed full lattice. Covering the corresponding real intervals and complex disks by boxes of a sufficiently small fixed diameter gives the stated count, multiplying the radii once per real coordinate and twice per complex pair. [Native counting bound, Lemma 5](https://arxiv.org/pdf/1810.13363#page=4)

## Keeping the collision probability after deletions

Set $a=\min(1,\lambda(1-\delta))/20$ and $\rho=a/8$. Choose an integer $C\ge 2^{3/\delta}$ and a positive $\theta$ so small that $C\theta<1$ and

~~~math
                    \sum_{j=2}^s C_j(C\theta)^{j-1}\le\rho/2 .
~~~

Choose the fixed source above with $H<a\theta/2$. Set $q=\lfloor\theta m\rfloor$ and choose a uniform mask $V$ of $Cq$ sites among the $m$ positions. The expected number of contained circuits of size at most $s$ is at most $m\sum_{j=2}^s C_j(Cq/m)^j\le\rho Cq/2$. With probability at least $1/2$, deleting at most $\rho Cq$ sites, one per contained circuit, gives $V'$ in which every $s$ or fewer powers are rationally independent.

Draw two independent uniform $q$-subsets $A,D$ of $V$. Conditional on a good $V$, the probability that both lie in $V'$ is at least $(1-2\rho)^{2q}\ge e^{-8\rho q}=e^{-a q}$. This follows by exposing sites without replacement, since each draw still has at least $Cq-q$ available sites. Given this event and $V'$, the two subsets are independent and uniform within $V'$. Cauchy–Schwarz gives probability at least $1/Y_m(\alpha)\ge e^{-a q}$ of matching native sums for large $m$. The unconditional probability of matching with every small subset of $A\cup D$ independent is therefore at least $e^{-2a q}/2$.

The chance of $|A\cap D|\ge\lceil\delta q\rceil$ is at most $2^q C^{-\lceil\delta q\rceil}\le2^{-2q}$ by a union bound inside $V$. Removing shared sites preserves the collision and all required independence. Conditional on an intersection of size $q-k$, the two remaining sets have the uniform distribution on ordered disjoint $k$-subsets of the original $m$ positions, by permutation symmetry of the unconditioned mask experiment. For large $m$, averaging over the retained intersection sizes gives some $k>(1-\delta)q$ with native success probability at least

~~~math
                 e^{-2a q}/2-2^{-2q}\ge e^{-3a q}\ge e^{-\lambda k}.
~~~

This choice depends on $m$ and the fixed source, before any prime of this width is chosen.

## Preserving the boxes modulo the primes

Fix a bit interval $(X,2X)$ with $X=2^{m-1}$. A failure of a box gives a nonzero difference vector with at most $j$ nonzero coefficients of magnitudes at most $H_j(p)$. Discard its zero entries, put $u$ equal to the number left, and divide by the lowest power. A single remaining term cannot vanish modulo $p$ for large $p$. For $2\le u\le j$, $H_j(p)\le H_u(p)$. Thus it suffices to consider polynomials

~~~math
          W(T)=b_1+b_2T^{i_2}+\cdots+b_u T^{i_u},\qquad
          0\lt i_2<\cdots\lt i_u\lt m,\quad 0<|b_i|\le H_u(2X).
~~~

For each fixed $u$ there are $O_s(m^{u-1}(2H_u(2X)+1)^u)=O_s(X/[m(\log m)^u])$ such polynomials. For each with $W(\alpha)\ne0$, the absolute norm is a nonzero integer with log magnitude at most $(\deg\alpha)\log(uH_u(2X))+(m-1)H=O_{\alpha,s}(m)$. It has only $O_{\alpha,s}(1)$ distinct prime divisors in this interval. Excluding all of them costs $o_{\alpha,s}(X/\log X)$ primes. At every remaining scalar reduction of $\alpha$, each rationally independent native subset of at most $s$ sites has the claimed injective box. Every native sum equality already survives reduction.

By Chebotarev the primes splitting completely in the fixed normal closure have positive density and hence number $\gg_\alpha X/\log X$ in every large dyadic interval. Each has a scalar reduction. To meet the order requirement, discard prime divisors of the norms of $\alpha^j-1$ for $j\le m^2$. Their product has log magnitude at most $\sum_{j\le m^2}((\deg\alpha)\log2+jH)=O_\alpha(m^4)$, so this discards $o(X/\log X)$ more primes. For all other splitting primes every scalar reduction is eligible. The native probability bound at the common $k_m$ now gives the dyadic assertion. [Splitting primes and the order argument for a fixed unit](https://arxiv.org/pdf/1810.13363#page=4)

For the upper implication, $B_{s,k}$ is at most the unrestricted disjoint collision probability. At the stated $2^{-32k}$ threshold the unrestricted criterion gives the upper prime count directly. At an arbitrary fixed $e^{-\lambda k}$ threshold, its layer estimate gives dissociated rank $b\le 3 e^{2+\lambda}k$ for any qualifying multiplier. Its binary cube has size at most $(em/b)^b$. Making $\eta$ small enough therefore places the prime in the published small-cube exceptional set for the specified $\epsilon$. Conversely the positive dyadic proportion just proved contradicts the upper estimate, for instance at $\epsilon=1/2$, for every candidate $\eta$ upon choosing $\theta<\eta$. Bounding the number of these primes unconditionally at a fixed positive fraction of weights remains open. [Rank estimate (6) and small-cube inclusion](disjoint-equal-weight-subset-collisions-in-a-prime-cycle.md#removing-every-shared-position)
