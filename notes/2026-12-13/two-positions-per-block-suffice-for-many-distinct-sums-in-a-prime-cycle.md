# Two positions per block suffice for many distinct sums in a prime cycle

Let $m=\lceil\log_2 p\rceil$, let $x$ have multiplicative order greater than $2m^2$ in $\mathbb F_p^\times$, and put $F(t)=(\ln t/\ln\ln t)^3$ for large $t$. Split the first $n=q\lfloor m/q\rfloor$ powers into $w=\lfloor m/q\rfloor$ consecutive blocks of length $q$, starting at exponent zero. In each block choose an unordered pair of distinct positions, independently and uniformly. Given these pairs $B$, choose exactly one of the two positions in each block by independent fair coins, and sum the selected powers in the prime field. Let $P_B$ be the largest probability of any resulting residue and write $T=-\ln\mathbb E_B P_B$.

For some absolute $c>0$, at every sufficiently large prime, simultaneously for all these multipliers and $2\le q\le m$,

```math
                  T\ge c\min\{m/F(m),\lfloor m/q\rfloor\}.                 \qquad (1)
```

For every integer schedule $q=q(m)\to\infty$ with $q=o(F(m))$, the leading coefficient is sharp in the following arithmetic sense. Define the extended real number

```math
 \mathcal D=\liminf_{\deg\alpha\to\infty}F(\deg\alpha)\ln M(\alpha)
 \quad\text{over nontorsion algebraic units}.
```

Then

```math
             \liminf_{p\to\infty}\frac{F(m)}m\min_x T=\mathcal D
                         \ \ge\ \frac94 .                                 \qquad (2)
```

The small amount of randomness allowed at each block has two consequences. There is one choice of pairs for which the fair sums have at least $\exp(T)$ distinct residues. Those same pairs work for **every** profile of prescribed block weights $1\le k_j\le q-1$. Simply fix $k_j-1$ of the other $q-2$ positions to one, translating all outputs. Also, for the uniform independent selections of exactly $k_j$ positions per block, the largest residue probability is at most $\exp(-T)$. To see this, sample the pairs and then the frozen ones uniformly off the pair. Permutation invariance makes the selected subset uniform. Taking a mixture cannot increase the peak above the average of the conditional peaks. In particular (2) holds with $T$ replaced by the log support of any such profile, uniformly even for profiles depending on $p,x$. The upper estimate proved below applies to all of them. All logarithms in rates are natural.

## Detecting low dissociation with the random pairs

For a scalar $z$, let $b_\ell(z)$ be the largest number of its first $\ell$ powers having distinct binary subset sums. On the dual of the additive prime group, character orthogonality bounds $P_B$ by the integral of the product, over blocks $j$, of the absolute cosines at the phases $\pi\chi(x^{qj}(x^a-x^b))$ of their chosen pairs $0\le a<b<q$. We write characters additively in $\mathbb R/\mathbb Z$ and integrate with normalized counting measure. Since $|\cos t|\le 1-\frac12\sin^2t$, averaging independently over the pairs bounds the integral by that of the exponential of minus one half the sum of the pair-averaged squared sines. By convexity this is at most the average of the integrals of that exponential using **one common pair** over all blocks. Every $x^a-x^b$ is nonzero, so rescaling the character makes these integrals equal.

For $0\le s\le1$ one has $e^{-s/2}\le1-\theta s$ with $\theta=1-e^{-1/2}$. The resulting product integral for the powers of $x^q$ has nonnegative factors at most one. Retain just a dissociated set of $b_w(x^q)$ factors. Expanding each as $1-\theta/2+(\theta/2)\cos(2\pi t)$, only the constant choice can give a zero signed sum on those powers. Hence

```math
 T\ge -b_w(x^q)\ln(1-\theta/2),\qquad b_m(x)\le 2q\,b_w(x^q).            \qquad (3)
```

For the second inequality split the length-$`m`$ window into at most two intervals of length at most $n$, then split each into its $q$ residue classes. The portion of any dissociated set in each class stays dissociated, and translation of the indices only scales the powers. This step detects a small rank in the original consecutive word from a large average peak.

## A direct finite-group estimate in terms of the dissociated rank

Put $b=b_m(x)$. For this section it suffices that the order of $x$ exceed $q$. There are absolute constants with

```math
 T\gg\min(w,b),\qquad
 0\le w\ln2-T\le C w^2/b\quad(q\ge 4).                                   \qquad (8)
```

Here is a direct proof of the first estimate. For $s=1,\ldots,h$ with $h=\lfloor q/2\rfloor$, include just the pairs $(i,i+s)$ with $0\le i<h$ in the sum of squared sines in the proof of (3). These pairs have equal weight among all unordered pairs. Averaging per block and then using one common gap $s$ in the exponential by Jensen yields

```math
 \mathbb E_B P_B\le
 \int \exp\left[-\frac{c}{q}\sum_{i\in U}
                  \sin^2(\pi\chi(x^i))\right]d\chi,\qquad
 U=\{qj+i:0\le j\lt w,\ 0\le i\lt h\}.
```

Indeed the scalar $1-x^s$ can be absorbed into the uniform character for each gap. Here $|U|\ge m/6$. If $D$ is a dissociated set of size $b$ in the original length-$`m`$ window, its $2m-1$ translates restricted to $U$ cover every site of $U$ exactly $b$ times. Set $V=(2m-1)/b$. For any $\lambda\ge0$, Hölder on these translates gives

```math
 \int \exp\left[\lambda\sum_{i\in U}\cos(2\pi\chi(x^i))\right]\,d\chi
 \le \exp(\lambda^2 V |U|/2).
```

On one translate bound the exponential of a cosine by its chord between $-1$ and $1$. The integral of the product of these chords is the product of their constant terms $\cosh(\lambda V)$, because distinct sites on the translate admit no nonzero signed return. Using $\sin^2(\pi t)=(1-\cos(2\pi t))/2$, weaken $c/q$ to a sufficiently small constant times $\min(1/q,1/V)$. The linear term dominates and gives the first bound of (8).

There is a more precise count for the second estimate. For a realized pair mask choose a word in a largest endpoint fiber. Subtract it from each of the other words in the fiber. Each difference is a distinct signed return containing a plus and a minus in each block that changed. For each nonzero return $a$, at most one of $a,-a$ can occur from that starting word. Any specified balanced return of weight $2h$ is supported on the random pairs with probability $\binom q2^{-h}$. Therefore, setting $s=\binom q2^{-1/2}$,

```math
 2^w\mathbb E_B P_B\le 1+\tfrac12(Z(s)-1),\qquad
 Z(t)=\sum_{a\in\{-1,0,1\}^m:\ \sum_i a_ix^i=0}t^{|\{i:a_i\ne0\}|}.
```

For $0\le t\le1/2$, orthogonality writes $Z(t)$ as the integral of the product of $1+2t\cos(2\pi\chi(x^i))$. Bound the nonnegative factors by exponentials and apply the translate estimate on the full window to obtain $Z(t)\le\exp(4m^2t^2/b)$. This proves $w\ln2-T\le8m^2/[q(q-1)b]$ for every $q\ge4$. The balanced returns counted in a collision have weight at least four because the powers in one pair are distinct. When $s\le t_0=\sqrt b/m\le1/2$, the expected number of these nonzero returns on a face is at most $(s/t_0)^4 Z(t_0)$. In particular the probability that the face fails to be injective is $O(w^4/b^2)$ when $w=o(\sqrt b)$. [Signed return generating function](../../solved-conjectures/research/lehmer-mahler-measure/randomly-selecting-geometric-powers-with-almost-no-erasures.md#counting-signed-returns-on-a-prescribed-mask)

These estimates also locate a combinatorial threshold. For any fixed $\gamma\in(0,\ln2)$, the smallest $q\ge2$ with $T\ge\gamma w$ is comparable to $m/b$, with constants depending only on $\gamma$, when the order exceeds $m$. For necessity, on any realized mask the whole unrestricted cube on its $2w$ sites has at most $\sum_{j=0}^{\min(b,2w)}\binom{2w}{j}$ endpoints by the Sauer–Shelah bound on lexicographically first representatives. A shattered set of sites must be dissociated. Some face has at least $\exp(T)$ endpoints, so $T\ge\gamma w$ forces $b\gg_\gamma w$. For sufficiency use (8) at $q\ge C_\gamma m/b$, or $q=m$ if this bound exceeds $m$. For $q=m$ the single chosen pair has two distinct outputs. The same sufficient bound applies at all larger admissible block widths.

At the order and width of (1), $b\gg m/F(m)$. Indeed when $b/m$ is small the rank lift gives a unit of degree at most $m$ with $\ln M(\alpha)\ll b/m$; use the degree lower bound below. Thus (8) independently proves (1), and whenever $q/F(m)\to\infty$ it proves $T=(\ln2-o(1))w$. In this latter range the experiment retains asymptotically one full bit of min-entropy per block. The entire face is injective with probability tending to one whenever $q/\sqrt{mF(m)}\to\infty$.

Finally, under a uniform Mahler gap the rank lift gives $b\gg m$, hence one **fixed** $q$ attains any specified rate $\gamma<\ln2$ at all sufficiently large eligible primes. Conversely, a fixed $q$ achieving any fixed $\gamma>0$ would give ordinary support $\ge\exp(\gamma\lfloor m/q\rfloor)$ there. By reduction of fixed units at eligible primes and the conjugate box upper bound, this would imply the Mahler gap. This identifies exactly where the unbounded block widths enter the conjecture.

## A pair in each block at an algebraic unit

Let $\alpha$ be a nontorsion algebraic unit, $H=\ln M(\alpha)$, $\beta=\alpha^q$, $K=\mathbb Q(\beta)$, $e=[\mathbb Q(\alpha):K]\le q$, and $r=\min(e,q-1)$. The logarithmic measure of $\beta$ is $G=qH/e$ by counting embeddings. Define $P_B^\alpha$ and $T_\alpha$ as for the prime walk, using native sums. For absolute $c,C>0$,

```math
 T_\alpha\ge c w\min(rG,1),\qquad
 T_\alpha\ge wrG(1-C e^{-c/(qH)})\quad\text{if }qH\text{ is small}.       \qquad (4)
```

Both lower bounds allow replacing $H$ by any smaller positive $h$ and $G$ by $qh/e$. This monotonicity is for the estimates and does not require a unit of measure $e^h$.

To prove (4), take Haar measure on the character group of the additive group $\mathbb Z[\alpha]$. At a character, and at block $j$, put $s_{ab}=\sin^2(\pi\chi(\beta^j(\alpha^a-\alpha^b)))$. As in (3) the averaged absolute cosine factor is bounded by $\exp(-\frac12\mathbb E_{a<b}s_{ab})$. We construct a random family $D$ of $r$ pairs with differences linearly independent over $K$, each pair appearing with probability at most $C r/q^2$.

If $e\ge q/4$, use the star with a uniform center on vertices $0,\ldots,r$. Its differences are independent since the consecutive differences $(\alpha-1)\alpha^i$ for $0\le i<r$ are independent and the edges of a tree give a basis of their span. The probability of a given edge is at most $2/(r+1)$. If $e<q/4$, choose $s$ uniformly from $1,\ldots,\lfloor q/2\rfloor$, then $i$ uniformly from $0,\ldots,q-s-e$. Take the $e$ edges $(i+l,i+l+s)$ for $0\le l<e$. Their differences are a fixed nonzero factor times $1,\ldots,\alpha^{e-1}$. For an edge with the prescribed gap at most $e$ starting indices work, giving the asserted marginal.

Consequently the averaged factor is at most $\exp[-(c/r)\mathbb E_D\sum_{v\in D}\sin^2(\pi\chi(\beta^j v))]$, with $v$ denoting its pair difference. Use the same $D$ across the product and apply convexity of the exponential. For this fixed $D$, the additive lattices $v\mathbb Z[\beta]$ have direct sum by their $K$-independence. The Haar character restricted to this sum gives independent Haar characters on its summands. Applying the chord bound to each factor gives

```math
 \mathbb E_B P_B^\alpha\le I_w(\theta,\beta)^r,\qquad
 I_w(\theta,\beta)=\int\prod_{j\lt w}
       (1-\theta\sin^2(\pi\chi(\beta^j)))\,d\chi,\qquad
 \theta=1-e^{-c/r}\asymp 1/r .                                          \qquad (5)
```

Here and below block indices start at zero. To evaluate (5), use any $0<g\le\ln M(\beta)$ and put $u=\lceil1/g\rceil$. There is a stride $l=uf$ with $f=[\mathbb Q(\beta):\mathbb Q(\beta^l)]$. Iterating $l\mapsto u[\mathbb Q(\beta):\mathbb Q(\beta^l)]$ from $u$ gives a bounded divisibility chain. The $l$ residue classes give $u$ groups of $f$ independent lanes each. Apply Hölder with exponent $u$ to the groups. On each lane the powered one-site factor equals $\mathbb E|\cos(\pi t)|^{2Z}$ with $Z$ binomial of parameters $u,\theta$. Use independent $Z$ at the sites. Keep those with $Z\ge h_1$ and apply the reflected Gaussian relation-lattice bound there. For $D_s=\sum_{z\in\mathbb Z}\exp(-z^2/(2s^2))$, $s=\sqrt{h_1/2}$, and $b=\Pr(Z<h_1)$, this gives

```math
 I_w(\theta,\beta)
 \le \left(b+(1-b)\frac{D_{s e^{-ug}}}{D_s}\right)^{w/u}.                \qquad (6)
```

Indeed the actual measure of $\beta^l$ is at least $\exp(ug)$, and decreasing that measure enlarges the Gaussian numerator. The retained index sets may have gaps or be empty. [Finite Gaussian bound on arbitrary sites](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression) · [Binomial and stride calculation](../2026-12-12/the-moment-threshold-for-signs-returning-on-a-random-disagreement-mask.md#the-binomial-bound-at-every-width)

With $h_1=1$, the theta quotient is bounded away from one since $ug\ge1$, and $1-b\gg\min(1,u\theta)$. Thus $-w^{-1}\ln I_w\gg\min(g,\theta)$, including $g\ge1$. When $g/\theta$ is small, $1\le ug\le2$. Choose $h_1=\lfloor u\theta/2\rfloor$. The binomial tail is at most $\exp(-c u\theta)$, and one-dimensional Poisson summation bounds the quotient by $e^{-ug}(1+C e^{-cu\theta})$. Consequently $-w^{-1}\ln I_w\ge g(1-C e^{-c\theta/g})$. Apply this with $g=qh/e$ and use $rG\le qH$ in (5) to obtain (4) and its lower-proxy version.

## Passing the pairs through reduction

Put $v=T/w$. By (3), $b_m(x)/m\le C v$. For $v$ sufficiently small the lattice filtration at measured dissociated rank therefore supplies a marked nontorsion unit $\alpha$ of degree $d\le m$ and a cutoff $W\asymp m/b_m(x)\gg1/v$. On any fixed mask of $s$ sites, each modular fiber contains at most $\exp[sK(1+W)e^{-2W}]$ distinct native binary values, with an absolute $K$. In that filtration the projected evaluation lattice off the low space has all its rank-$`j`$ subdeterminants at least $e^{Wj}$. Applying the translated Gaussian bound on the mask costs only $s$ in the exponent. Equal projections imply equal evaluations at $\alpha$. The lift is uniform at the measured rank, including ranks varying with $p$. [Rank cutoff and mask fiber estimate](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#a-lattice-cutoff-from-the-measured-rank)

For each realized list of pairs the mask has exactly $2w$ sites. A modular endpoint mass of the fair pair choices is a sum of at most that fiber bound many native endpoint masses. The same $\alpha$ works before and after averaging the pairs. In particular,

```math
       \frac{T}{w}\ge \frac{T_\alpha}{w}-2K(1+W)e^{-2W}.                 \qquad (7)
```

The error is $o(v)$ as $v\to0$. This dependence on the occupied sites is what permits $q$ to approach the scale $F(m)$.

For every fixed $0<A<\mathcal D$, the unit in (7) satisfies $H\ge A/F(m)$ for all large primes. This follows from eventual increase of $F$, the definition of the liminf and the positive minimum in bounded degree. Louboutin's theorem gives $\mathcal D\ge9/4$. [Louboutin's bound as stated by Langevin, p. 53](https://www.imo.universite-paris-saclay.fr/~biblio/numerisation/docs/39_SEMINAIRE/pdf/39_SEMINAIRE.pdf#page=58)

Take $A=1$ first. If $v$ exceeds a sufficiently small absolute constant, (1) follows since $qw\ge m/2$. Otherwise the error in (7) is at most $v$. The first bound of (4), with $h=1/F(m)$ and $r/e\ge1/2$, gives $v\gg\min(q/F(m),1)$, proving (1). For (2) restrict to any subsequence with $F(m)T/m$ bounded. Then $v=O(q/F(m))\to0$, and the error in (7) is $o(q/F(m))$. Apply the second estimate of (4) at $h=A/F(m)$. Since $r/e\ge 1-1/q$ and $n/m\to1$, this gives $F(m)T/m\ge A-o(1)$. Taking all $A<\mathcal D$ proves the lower inequality, including the case $\mathcal D=+\infty$.

If $\mathcal D$ is finite, choose record units of degree $d\to\infty$ with $F(d)H\to\mathcal D$. The degree-scale prime reduction estimate gives eligible reductions with $\ln p=d(\ln d)^4+O(1)$. At these primes the full binary support has log size at most $mH+d\ln(2+4m)$ by the conjugate box estimate. Each face peak is at least the reciprocal of this support, and each prescribed layer is contained in the same support. Here $F(m)\sim F(d)$ and $F(m)d\ln(2+4m)/m\to0$. This proves the upper inequality and sharpness for the profiles. [Degree-scale supply of eligible reductions and conjugate box bound](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#choosing-reductions-at-the-degree-scale)

Write $S_m(x)$ for the unrestricted binary support. A fixed positive lower bound for $m^{-1}\ln|S_m(x)|$ is still needed for the uniform Mahler gap. Formula (2) identifies the leading degree-dependent coefficient that survives the pair restriction. For growing $q$ the pair experiment itself has at most $2^w$ outcomes.
