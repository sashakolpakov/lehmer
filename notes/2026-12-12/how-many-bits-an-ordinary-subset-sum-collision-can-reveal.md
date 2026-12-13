# How many bits an ordinary subset-sum collision can reveal

Let $y$ be a nontorsion algebraic unit with sufficiently small $H=\ln M(y)>0$. Write $U_A=\sum_{i\in A}y^i$, $G_A=|A|-U_A$ for two independent fair binary masks $A,B$ on $0,\ldots,n-1$. Consider either of the events
```math
                U_A=U_B,\qquad
                G_B-yG_A=k(1-y),\quad k=\lfloor(n-1)/2\rfloor .          \tag{1}
```
There are absolute constants $c_1,c_2,c_3>0$ with the following property. For every fixed such $y$ and every sufficiently large $n$ (depending on $y$), one can erase at most $n e^{-c_1/H}$ sites so that the following holds outside the erased set. On **every** set $J$ of at most $c_2/H$ sites, every prescribed pattern of both words has conditional probability
```math
             4^{-|J|}\big(1+O(e^{-c_3/H})\big)                         \tag{2}
```
given the event in (1). The constants and relative error are uniform in the locations of the sites and the pattern. The same set of erased sites can serve both events by taking a union. In particular all their joint patterns have actual returning completions. At the same widths the ordinary collision has exponential cost $H+O(H e^{-c/H})$ per site in the limit, with an absolute $c>0$; (2) concerns the information retained by small projections of those returning words.

This conclusion also holds in the prime field at **every sufficiently large reducing prime** for the fixed unit at $n=\lfloor\log_2p\rfloor$. If Lehmer fails, one gets positive-relative-density prime families for arbitrarily small $H$, with multiplicative order above $n^2$, ordinary support at most $\exp(nH+o_y(n))$, and property (2). The limit in width is taken at each fixed unit.

## A bound for independent changes of law on disjoint groups of sites

Write a character of the free abelian order $\mathbb Z[y]$ at $y^i$ as $e^{i\theta_i}$ with $|\theta_i|\le\pi$. For any fixed $L>0$ the integral over the character torus satisfies, for sufficiently small $H$ and all $n$,
```math
    \int \exp\left(-L\sum_{i\lt n}\theta_i^2\right)\,d\chi
       \le \exp[-n(H-C_L H e^{-a_L/H})]                                \tag{3}
```
for positive constants $a_L,C_L$. To recall the argument, take an integer $r$ nearest to $1/(2H)$ and a power stride $re$ with $e=[\mathbb Q(y):\mathbb Q(y^{re})]$. Such an $e$ exists by iterating the relative degree starting with stride $r$. For $z=y^{re}$, $\ln M(z)=rH$. Divide the stride progressions into $r$ groups of $e$ lanes as in the finite rank bound. Apply Hölder to the $r$ groups. The $e$ lanes of any group restrict a Haar character to independent coordinate lattices over $\mathbb Z[z]$. On one lane compare $e^{-Lr\theta^2}$ to the characteristic function of the integer Gaussian of parameter $s^2=2Lr$ by Poisson summation (pair opposite images). With $D_s=\sum_{j\in\mathbb Z} e^{-j^2/(2s^2)}$, the triangular Gaussian relation-lattice bound gives, after discarding its nonnegative rank term, the cost per site $r^{-1}\ln(D_s/D_{s e^{-rH}})$. Poisson summation makes this at least $H-O_L(H e^{-a_L/H})$ since $rH=1/2+O(H)$. This derivation starts with the Gaussian integrand itself and applies also when the original digit coordinates are coupled inside blocks. [Lane decomposition and Gaussian comparison](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression) · [Integral cofactor bound](../../solved-conjectures/research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md#a-triangular-gaussian-sum)

Let $J_1,\ldots,J_N$ be disjoint groups of at most $s_0$ sites. On each, tilt the uniform law of the paired bits by $e^{t F_j}$ and normalize, where $0\le F_j\le1$. All groups remain independent and the unused sites keep their independent fair bits. Denote this law by $Q_t$. Its one-block law dominates $e^{-2t}$ times the original law. For the linear observation $U_B-U_A$ or $U_B-yU_A$, the modulus of the original one-block Fourier factor is at most $e^{-S/8}$, where $S=\sum_{i\in J_j}\theta_i^2$. Indeed the $B$ bits alone give this bound using $|\cos(\theta/2)|\le e^{-\theta^2/8}$. After tilting, the factor is at most
```math
                      1-e^{-2t}+e^{-2t}e^{-S/8}\le e^{-S/16}
               \quad\text{if}\quad e^{2t}-1\le e^{-\pi^2 s_0/16}.       \tag{4}
```
For the inequality put $v=e^{-S/16}$ and factor the quadratic in $v$. This works even when a test compares nonadjacent sites or both masks within its group. Multiplication of the bounds and (3) at $L=1/16$ give an upper probability $e^{-n(H-D)}$ for **any** prescribed value of the linear observation, where $D=C H e^{-a/H}$ for absolute constants. For the central event in (1), take the union over at most $(n+1)^2$ cardinality pairs before applying this bound to $U_B-y U_A$.

Under the original fair law $Q$, the ordinary collision has probability at least $1/|S_n(y)|$, where $S_n(y)$ is the ordinary endpoint set. The central event has probability at least $4^{-n}\binom{n-1}{k}^2/|S_n(y)|$: use equal ordinary sums on the same weight-$`k`$ layer on the first $n-1$ sites, then shift the second word by one. At fixed $y$ the archimedean embedding box gives $|S_n(y)|\le O_y(n^d e^{nH})$, where $d=[\mathbb Q(y):\mathbb Q]$. Its coordinate radii are at most $n\max(1,|z|)^n$ and the fixed order embeds as a lattice. Consequently for either event $E$ in (1), uniformly in the choice of all tests,
```math
                      \ln (Q_t(E)/Q(E))\le nD+O_y(\ln(n+1)).             \tag{5}
```
The same unmodified bound (3) and the box lower bound on $Q(E)$ give the stated cost of the ordinary collision.

## One exceptional set for all the small marginals

Call a group bad if its paired-bit marginal under $Q(\cdot\mid E)$ has total variation distance greater than $\epsilon$ from the uniform marginal. For a disjoint collection of $N$ bad groups choose $F_j$ to be the indicator of the set attaining this positive discrepancy. Jensen's inequality under the conditional law and Hoeffding's moment bound under the original uniform law give
```math
     \ln \frac{Q_t(E)}{Q(E)}
        =\ln\mathbb E[ e^{t\sum_j F_j}\mid E]
                 -\sum_j \ln \mathbb E_Q e^{tF_j}
        \ge N(t\epsilon-t^2/8).
```
Take $b=a/8$, $\epsilon=t=e^{-b/H}$, and $s_0=\lfloor c_2/H\rfloor$. Choose $c_2$ small enough that $\pi^2 c_2/16<b$ and $c_2\ln4<b/2$. Then (4) holds for sufficiently small $H$. By (5) a maximal disjoint collection of bad groups has union of size at most
```math
       O\left(s_0 e^{2b/H}[n D+O_y(\ln(n+1))]\right).
```
For all sufficiently large $n$ at each fixed $y$ this is at most $n e^{-c_1/H}$, for example with $c_1=a/2$ after absorbing constants. No group of size at most $s_0$ outside the union is bad, by maximality. An individual pattern differs from $4^{-|J|}$ by at most $\epsilon$ in probability. Multiplying by $4^{|J|}$ proves (2). Shrinking $c_1$ accommodates the union for both observations.

For the finite-field assertion, a nonzero algebraic integer arising as one of the two tested differences in (1) has absolute norm at most $(6n)^d M(y)^{n+1}$. This is below $p$ eventually because $M(y)<2$ at fixed $y$. Thus every modular match is an algebraic match at a reducing prime, and conversely. Completely split primes of the fixed field's normal closure have positive relative density. The primes on each dyad $X<p\le2X$ for which a reduction has order at most $n^2$ divide the norms of $y^j-1$ for a polynomially bounded range of $j$; the log of their product is polynomial in $\ln X$. Removing them preserves positive density. To obtain the failure scenario choose a nontorsion unit with arbitrarily small positive $H$; nonmonic irreducible integer polynomials and nonunit monic ones already have measure at least two. [Finite-field formulation and fixed-unit reduction](https://arxiv.org/pdf/1810.13363#page=3)

## What the ordinary endpoint law contributes to the graph spectrum

At these reducing primes let $\mu$ be the ordinary word law on $C_p$, $\rho=\sum_t\mu(t)^2$, and give the additive frequencies the probability weights $\nu(\xi)=|\widehat\mu(\xi)|^2/(p\rho)$ with the unnormalized Fourier transform. For good $J$ as in (2), let $\rho_{-J}$ be the fair collision probability after deleting those sites. Then
```math
  1\le\frac{\rho_{-J}}{\rho}
    =\mathbb E_\nu\prod_{i\in J}\sec^2(\pi\xi x^i/p)
    =1+O(e^{-c_3/H}).                                                    \tag{6}
```
Indeed, the conditional probability of agreeing at all sites of $J$ is $2^{-|J|}\rho_{-J}/\rho$; sum (2) over the $2^{|J|}$ diagonal patterns. Parseval gives the middle equality since the ordinary word transform is a product of one-bit transforms and none vanishes at an odd prime.

In particular the normalized ordinary count vector $`\mu/\|\mu\|_2`$ is almost invariant under each good translation $x^i$. The squared displacement under that translation is $4\mathbb E_\nu\sin^2(\pi\xi x^i/p)$, at most $4\mathbb E_\nu\tan^2(\pi\xi x^i/p)=O(e^{-c_3/H})$. Even including the erased sites, the mean of the lazy Cayley graph eigenvalue $L(\xi)=n^{-1}\sum_{i<n}\sin^2(\pi\xi x^i/p)$ under $\nu$ is $O(e^{-c_4/H})$ with absolute $c_4>0$. The band $L(\xi)\le e^{-c_4/(2H)}$ carries probability $1-O(e^{-c_4/(2H)})$ and consequently contains at least $(1-O(e^{-c_4/(2H)}))p\rho$ frequencies. These weights are supplied by the actual fair word counts. In particular a polynomial-in-$`H`$ lower bound on their mean energy for all sufficiently small fixed sources and their high-order reductions would rule out arbitrarily small positive $H$.

## Removing all exceptions in the cyclic word quotient

For the ordinary comparison, also consider $T_n=\mathbb Z[y]/(y^n-1)\mathbb Z[y]$ with its indexed sites $1,y,\ldots,y^{n-1}$. Now (2) holds on **all** groups $J$ of the allowed size, without erasing any sites. It holds both conditioning on equality of the two word sums in $T_n$ and conditioning in addition on both cardinalities being $\lfloor n/2\rfloor$. Here $T_n$ is a finite abelian group whose order is $|N(y^n-1)|$. The finite prime-field result above retains the exceptional sites.

For a collision in $T_n$, the native difference $D$ has the form $w(y^n-1)$ in the order. At every contracting or expanding embedding $w$ is bounded in modulus by a constant depending on $y$, by summing the geometric series and dividing by $|z^n-1|$. At a neutral embedding $|w|\le n/|1-z^n|\le O_y(n^{C_y})$ by Baker's bound, since a nontorsion conjugate is never a root of unity. The fixed embedding lattice therefore gives at most polynomially many possible $w$. The union over their native targets costs $O_y(\ln(n+1))$ in (5). The fair lower bound follows from Cauchy–Schwarz and $|T_n|\le 2^d e^{nH}$, including the squared middle weight probability when specified. [Baker's bound for neutral embeddings](https://ueaeprints.uea.ac.uk/id/eprint/18601/1/sintdynsys.pdf#page=12)

Rotation of both words by one position multiplies their sums by $y$ in $T_n$ and preserves both cardinalities. If one particular bad pattern test exists on a set of $s\le s_0$ sites, its $n$ cyclic translates are bad as well. Among those translates one can choose at least $n/s^2$ pairwise disjoint translates: choosing one forbids only shifts in the difference set of its sites. Equations (4) and (5) bound their number by $O(e^{2b/H}[nD+O_y(\ln(n+1))])$. For sufficiently small fixed $H$ and sufficiently large $n$ this is less than $n/s_0^2$. Hence there are no bad sets. This argument uses the cyclic boundary condition only in the last rotation step.

For the open word in the prime field, a simple deletion calculation explains why its boundaries matter. Natively let $\rho_m$ be the ordinary collision probability through width $m$ and let $p_m$ be the conditional probability that the two last bits agree. Then $2p_m=\rho_{m-1}/\rho_m$. In particular $\sum_{j=1}^m\ln(2p_j)=-\ln\rho_m$. By (3) this is at least $m(H-D)$. For every sufficiently small fixed source there are infinitely many widths at which $p_m-1/2\ge cH$. This is a boundary statement at native widths; it does not claim any specified dyad contains a reducing prime. It also shows why (2) on open words is stated after erasing sites.

## A finite-width lower bound when some groups are distinguishable

There is also a lower bound for the *original* fair collision cost at any native width. For disjoint groups $J_j$ of sites let $\delta_j$ be the total variation distance of the paired-bit law given an ordinary collision from its unconditioned law on $J_j$. For every sufficiently small positive $H$ and every $n$,
```math
 \begin{split}
  -\frac{\ln\rho_n}{n}\ \ge
     \ &H-C H e^{-a/H}
       +\tfrac12\min(d/n,H)\ln(c/H)
     \\ &+\frac{7}{8n}\sum_j \delta_j
                \min\{\delta_j,\tfrac14 e^{-\pi^2|J_j|/16}\}.           \tag{7}
 \end{split}
```
The constants are absolute. Since $\ln|S_n|\ge-\ln\rho_n$, this also bounds the number of distinct ordinary sums from below. The first term measures the cost of the unit, the second comes from the independent coordinates in the power progressions, and the final term measures the additional cost visible to disjoint pattern tests.

Use in (4) a separate tilt $`t_j=\min\{\delta_j,e^{-\pi^2|J_j|/16}/4\}`$ on each group. This satisfies $e^{2t_j}-1\le e^{-\pi^2|J_j|/16}$. Keep the nonnegative rank term in (3): the full-width rank contribution from the Gaussian bound is $\min(d,n/r)\ln D_{s e^{-rH}}$. At $r$ nearest to $1/(2H)$, this is at least $\tfrac12\min(d,nH)\ln(c/H)$. A test from each group realizes its discrepancy with the favorable sign. Jensen and Hoeffding give a lower bound $\sum_j(t_j\delta_j-t_j^2/8)$ on the log change in collision probability, proving (7). No union over word cardinalities is needed here.

On a density-one set of primes the same inequality holds for the actual word pairs at any sufficiently small-support mark of order above $n^2$, with $H,d$ those of its native label: the full ordinary collision partition agrees at the mark and its label. The marginal law in (7) is then identical at both, including for groups chosen after inspecting the modular word pairs. The finite inequality continues to hold when the width is too short for the exponential erasure estimate (2). [Transfer of the exact ordinary partition](../2026-12-11/three-nearby-powers-with-a-common-multiplier-force-binary-growth.md#numerical-exponent-for-three-consecutive-ordinary-sums)

Both the local conclusion and the periodic conclusion have a fixed-cardinality version away from the middle. Fix $0<\eta<1/2$, let $\eta\le k/n\le1-\eta$, and condition on an ordinary collision and on both masks having size $k$. The comparison product law in (2) now uses independent bits of bias $\lambda=k/n$, with the same relative-error interpretation for each pattern. The constants may depend on $\eta$. Start with this biased law: its probability of the event is at least $|S_n|^{-1}\Pr(\mathrm{Bin}(n,\lambda)=k)^2$, which is $e^{-nH-O_y(\ln n)}$ or larger. Its conditional law is identical to the fair law conditional on this event. A $B$-bit now has Fourier modulus at most $e^{-c_\eta\theta^2}$ by the identity $|1-\lambda+\lambda e^{i\theta}|^2=1-4\lambda(1-\lambda)\sin^2(\theta/2)$. Use (4) with $c_\eta$ and $c_\eta/2$ in place of $1/8$ and $1/16$, then choose the block-size constant so the total variation error is smaller by an exponential factor than the smallest pattern probability $\eta^{2|J|}$. Apply the same maximal disjoint collection argument. In the cyclic quotient use rotation to avoid erasures. These conclusions hold for each such layer; the erased sites in open words may depend on the layer.
