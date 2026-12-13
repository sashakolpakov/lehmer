# Common prime endpoints whose pairwise differences avoid all shorter hosts

Let $n=\lfloor\log_2 p\rfloor$, let $x$ have order greater than $p^{1/3}$ in $\mathbb F_p^\times$, and let $S$ consist of the ordinary binary subset sums of the first $n$ powers. Write $E=\ln |S|$, $v=E/n$ and $L=\ln(1/v)$. Suppose $v\to0$ along a sequence of such marks. Fix $b,t>0$, $0\le\gamma<1$, and $a$ with $D=a(1-\gamma)-1-b>0$. Put

```math
                r=\lceil aE/L\rceil,\qquad k=\lfloor bE/L\rfloor .
```

Choose a uniform ordinary word with exactly $r$ occupied sites and record its sum at $x$. For any fixed $0<\epsilon<D$, with probability at least $1-\exp[-(\epsilon/2-o(1))E]$, the sampled word belongs to a family at this very endpoint of at least $\exp[(D-\epsilon)E]$ words of the same weight. For **every pair** of different family members $U,V$ and **every** nonzero signed polynomial $F$ on the original $n$ sites with at most $k$ terms,

```math
                  \ln M(\gcd(U-V,F))< t v^\gamma.                         \tag{1}
```

Here a word also denotes its polynomial in $T$. Signed polynomials have coefficients in $`\{-1,0,1\}`$. Remove initial monomials and normalize leading signs before taking a monic gcd over $\mathbb Q$. Multiplicities count in its measure. The family may be chosen so that each such gcd has both degree and binary dissociated rank on these $n$ sites bounded by $O_t(nv^\gamma)$. The constants in the probability estimate allow the specified parameters to be fixed before taking the limit.

For example, take $a=4$, $b=t=1$, $\gamma=1/4$ and $\epsilon=1/2$. Except on a fraction at most $|S|^{-1/4+o(1)}$ of the words of weight $\lceil4E/L\rceil$, the sampled word belongs to a family of at least $\sqrt{|S|}$ words of that weight with (1) against **every** host of weight at most $\lfloor E/L\rfloor$. Each pair gives an actual modular collision supported on at most $2r$ sites. The hosts in the test may take any value modulo $p$.

## Separating one layer by several polynomial remainders

The finite counting argument applies to any width and any multiplier. Write $S_r$ for the endpoint set on the $r$-subset layer. Take a nonempty finite list $\mathcal G$ of nonconstant monic integer polynomials with unit constant coefficient. Let $d_n(G)$ be the largest number of the first $n$ powers whose binary subset sums are all distinct in $\mathbb Q[T]/(G)$. For two independent uniform $r$-subsets $A,B$ and $1\le r\le n/2$, define

```math
       Q=\sum_{G\in\mathcal G}\Pr(G\mid A-B)
       \le e^{2r^2/n}\sum_{G\in\mathcal G}
                        \left(\frac{C r}{d_n(G)}\right)^r .             \tag{2}
```

To see the upper bound, first choose two ordered lists of $r$ sites independently with replacement. In the compact character group dual to the additive group $\mathbb Z[T]/(G)$ their equality probability is the $`2r`$th power of the $L^{2r}$ norm of the normalized sum of the $n$ power characters. On a dissociated mask of size $m$ the norm of its character sum is at most $C_1\sqrt{rm}$. For each real or imaginary part the exponential chord bound gives a moment generating function at most $e^{m u^2/2}$, since every nonconstant term of the resulting product integrates to zero under Haar measure. Thus the complex magnitude exceeds $s$ with probability at most $4e^{-s^2/(4m)}$. Integration gives its $`2r`$th moment at most $4(4m)^r r!$, so one can take $C_1=4$. The $2n-1$ translates of a largest mask, intersected with the interval, cover each site exactly $d_n(G)$ times. Translation preserves dissociation since $T$ is invertible in the quotient. The triangle inequality and Cauchy–Schwarz therefore bound the normalized norm by $C_2\sqrt{r/d_n(G)}$. Each sampled list has no repeated site with probability at least $e^{-r^2/n}$, so conditioning both lists on this event gives (2). Since there are at most $2n$ translates, one may take $C_2=4\sqrt2$ and $C=32$ in (2). This computation permits repeated irreducible factors. [Moment estimate and conditioning, equations (4) and (5)](../2026-12-09/two-collisions-below-the-entropy-scale-in-a-prime-cycle.md#the-finite-estimate)

For an endpoint $z\in S_r$ let $m_z=\Pr(A(x)=z)$. Join two distinct words in its fiber if they agree modulo at least one member of $\mathcal G$. Let $q_z$ be the probability that two independent uniform words in this fiber agree modulo at least one member, including an identical pair. If the fiber contains $N_z$ words, then $N_z^2 q_z$ equals $N_z$ plus twice the number of edges. A uniformly random ordering selects an independent set by taking every vertex preceding all its neighbors. Summing the selection probabilities and applying Cauchy–Schwarz gives an independent set of size at least $1/q_z$.

Since $\sum_z m_z^2 q_z\le Q$, some fiber has an independent set of size at least $1/(|S_r|Q)$. More precisely, if $C_z$ is its maximum independent-set size, a uniform $r$-word satisfies, for every $u>0$,

```math
                    \Pr(C_{A(x)}\lt u)\le\sqrt{|S_r|\,uQ}.                  \tag{3}
```

Indeed each endpoint in the event has $q_z>1/u$. Cauchy–Schwarz bounds its total probability by the square root of its number of endpoints times the sum of their squared masses, giving (3). These statements concern distinctions in every quotient separately.


The family can also contain the sampled word itself. Let $C(A)$ be the largest size of such an independent family containing $A$. In a fiber with $q_z\le1/(4u)$, the expected size of the closed neighborhood of a uniform vertex is $N_z q_z$. Except on a fraction at most $2q_z$ of this fiber, deleting its closed neighborhood leaves at least $N_z/2$ vertices. Their graph has at most $N_z^2 q_z$ ordered equalities including the diagonal, so its independent-set size is at least $1/(4q_z)$. Adding the sampled word preserves independence. By Cauchy–Schwarz the mass of fibers with $q_z>1/(4u)$ is at most $2\sqrt{|S_r|uQ}$ and $\sum_z m_z q_z\le\sqrt{|S_r|Q}$. Consequently
```math
                       \Pr(C(A)\lt u)\le4\sqrt{|S_r|\,uQ}
                       \qquad(u\ge1).                                   \tag{4}
```

In particular, suppose every member of the list has $d_n(G)\ge d_0$, and write $J_0$ for the list size. If a fraction $\rho>0$ of the $r$-words can belong to families of size strictly less than $u$ only, (2) and (4) give the finite lower bound
```math
       \ln |S_r|\ge r\ln\frac{d_0}{32r}-\frac{2r^2}{n}
                 -\ln J_0-\ln u+2\ln\rho-\ln16 .                       \tag{5}
```
The size restriction refers to families at the same endpoint distinguished in every listed quotient. This implication applies directly to any measured family of sparse relations.

## Listing every divisor that a smaller host can contribute

There is an absolute $c_0\in(0,1)$ such that $d_n(G)\ge c_0 n\min(1,\ln M(G))$ for every nonconstant monic unit polynomial, with $d_n(G)\ge\min(n,\deg G)$ by the power basis. The measure estimate for a reducible polynomial works in the full quotient module. Under squaring, its even-power subspace and its odd quotient are cyclic. The two associated characteristic polynomials have total degree $\deg G$ and log measures summing to $2\ln M(G)$, counting repeated roots. The two dissociated masks combine by projecting to the odd quotient first. Iteration until the log measure reaches one and the binary shattering estimate there give the stated absolute constant. [Full-polynomial rank bound and multiplicities, equation (5)](../../solved-conjectures/research/lehmer-mahler-measure/how-two-original-binary-returns-isolate-their-common-algebraic-factor.md#from-sparse-activity-to-the-full-fair-bridge)

Let $h=t v^\gamma$ and $\delta=(c_0/2)\min(1,h)$. Take as $\mathcal G$ every distinct nonconstant monic divisor of every normalized nonzero signed host of at most $k$ terms and width at most $n$ for which $d_n(G)\ge\delta n$. Include also $T^{n}+1$ to cover an empty list. This extra modulus is injective on all ordinary words of width $n$ and has rank $n$. Every divisor of log measure at least $h$ qualifies. A difference avoiding every listed divisor therefore has (1). Its gcd with any host has rank less than $\delta n$ and degree less than $\delta n$, using rank zero for the unit polynomial.

The number of signed hosts is at most $\sum_{j\le k}\binom nj2^j=\exp[(b+o(1))E]$. Indeed $k=(b+o(1))E/L$, and $\ln(n/k)=L+O(\ln L)$. For each normalized host $F$, Parseval and Jensen give $M(F)\le\sqrt n$. Its distinct cyclotomic factors number $O(n^{2/3})$, since $\varphi(j)\ge\sqrt{j/2}$ and their total degree is at most $n$. Each irreducible nontorsion factor of degree at most $n$ has logarithmic measure $\gg1/\ln^3(2n)$; thus the number of these factors, even counted with multiplicity, is $O(\ln^4(2n))$. Each distinct irreducible contributes at most $n+1$ choices of multiplicity to a monic divisor. Consequently the log divisor count is $O(n^{2/3}\ln(2n)+\ln^5(2n))$, uniformly in the host. On the prescribed high-order sequences the interval dissociation bound gives $E\gg n(\ln\ln n/\ln n)^3$, so this divisor cost is $o(E)$ and $E/L\to\infty$. [Uniform divisor bound](../../solved-conjectures/research/lehmer-mahler-measure/how-two-original-binary-returns-isolate-their-common-algebraic-factor.md#two-observed-words-at-fair-activity) · [Every-prime interval rank bound at order at least the width](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md) · [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

Now $\ln(\delta n/(Cr))=(1-\gamma)L+O_{a,t}(\ln L)$ and $r^2/n=o(E)$. Equation (2) gives $Q\le\exp[-(a(1-\gamma)-b-o(1))E]$. Insert $u=\exp[(D-\epsilon)E]$ and $|S_r|\le e^E$ into (4) to obtain the stated probability.

The conclusion persists when some sites are fixed in advance. Prescribe a binary word and a mask $J$ of $m\ge n v^\eta$ sites, with fixed $0\le\eta<1-\gamma$. Sample uniformly by flipping exactly $r$ sites of $J$ in this word. In (2), intersect the translates with $J$. Their sizes now sum to $m d_n(G)$ and the normalization is $m d_n(G)$. The prescribed word only changes the signs of some characters, preserving dissociation. The resulting collision bound for each quotient is
```math
             e^{2r^2/m}\left(\frac{Crn}{m d_n(G)}\right)^r .
```
Here $r/m=o(1)$. All resulting words are ordinary words, so their prime endpoints still take at most $|S|$ values. The same proof bounds every gcd in (1), testing hosts on the entire original interval, with $D$ replaced by $a(1-\gamma-\eta)-1-b$ whenever this is positive. Every family member lies at Hamming distance $r$ from the prescribed word inside $J$. [Translated mask estimate with prescribed signs, equation (3)](../2026-12-09/the-integral-rank-and-common-factors-of-a-family-of-sparse-prime-returns.md#restricting-the-next-return-to-any-remaining-mask)

The estimate allows the tested complexity $k$ to grow at the same scale as the sampled weight $r$. It gives a necessary separation property for a sequence with vanishing growth rate. Ruling out such simultaneous collapses at high-order prime multipliers remains open.
