# Long doubling runs at a prescribed binary Fourier loss

For an odd prime $p$ put $n=\lceil\log_2p\rceil$ and $g(v)=-\log|\cos\pi v|$. Write $L_x(h)=\sum_{j<n}g(hx^j/p)$ for the loss of the ordinary binary Fourier amplitude. For a target $T$ and width $w>0$ define

```math
 R_k(T,w)=\#\{h\bmod p:T\le L_x(2^ih)\le T+w\text{ for every }0\le i\lt k\}.
```

Fix **one rational** $0<a<1$, **any** fixed $w_0>0$, and any positive integer sequence $k=o(n)$. Lehmer's conjecture is equivalent to a uniform bound $R_k(a\log p,w_0)\le p^{1-c}$ for some $c>0$, for all $x$ of order greater than $(\log_2p)^2$ on a relative-density-one set of primes. In particular $a=1/2$ permits runs of length $\lfloor n/\log\log n\rfloor$. The same equivalence holds at the binary-width target $T=an\log2$ with any prescribed $0<w\le1$ satisfying $\log(1/w)=o(n)$. At run lengths bounded below by a positive multiple of $n$ the sine telescope gives an unconditional power saving. [All-multiplier telescope bound](which-multiplicative-returns-cost-a-power-in-a-shrinking-fourier-annulus.md#consecutive-doublings-at-an-arbitrary-multiplier)

For **any real** $0<a<1$, the exact prime target $a\log p$ allows shrinking $w$ and a growing run in the range

```math
        k\to\infty,\qquad k\sqrt{n}\,(\log n)^{3/2}=o(n),
               \qquad 0\lt w\le1,\qquad k\log(1/w)=o(n).                 \tag{1}
```

Here the lower construction works on a positive proportion of every sufficiently large dyad, for each fixed nontorsion unit of Mahler measure $M<2$, with count at least $p^{1-\log_2 M-o(1)}$. Both forward implications follow from ordinary support growth and the concentration bound for a single visit, since $a<1$. The converses below use algebraic units for which $\log_2 M$ can be made arbitrarily small if Lehmer fails. [Single-visit implication](a-single-shrinking-annulus-for-the-binary-sum-problem-in-a-prime-field.md#the-implication-from-ordinary-growth) · [Earlier run at the prime target](when-a-doubling-orbit-stays-in-one-fourier-interval.md)

## An odd torsion grid with the same loss after every doubling

Start with a fixed nontorsion algebraic unit of Mahler measure $M<2$. We can choose a unit $\beta$ of measure at most $M$ that represents a primitive element of the free part of its unit group. Indeed in the original number field write the starting unit as $\zeta\beta^m$ with $\zeta$ a root of unity, $m\ge1$, and $\beta$ primitive modulo roots of unity. The absolute logarithmic height of $\beta$ is the original height divided by $m$, and its degree can only decrease. Primitivity persists in $K=\mathbb Q(\beta)$. For every positive integer $q$ the binomial $T^q-\beta$ is irreducible over $K$. Capelli's criterion applies: any prime-power obstruction would make $\beta$ a proper power of a unit. The exceptional case $\beta=-4v^4$ would give $-\beta=(2v^2)^2$, also the square of a unit. [Binomial irreducibility criterion, Theorem 8.1](https://arxiv.org/pdf/0904.3057#page=27)

Write $d=[K:\mathbb Q]$ and choose an odd integer $Q$ with $1-1/Q>a$. Write the rational number $a/(1-1/Q)=u/v$ in lowest terms. Set $q=vQ^d$ and choose $\gamma^q=\beta$. The degree of $\gamma$ is $D=qd$, its minimal polynomial is $P_\beta(T^q)$, and $M(\gamma)=M(\beta)$. The additive lattice $\mathbb Z[\gamma]$ is the direct sum of its $q$ lists $\gamma^r\mathbb Z[\beta]$, $0\le r<q$. A native character can therefore be specified on each list independently.

For every $n$ divisible by $q$, each list has exactly $n/q$ readings. On $uQ^d$ lists, assign $u$ complete copies of the $Q^d$ characters of $\mathbb Z[\beta]/Q\mathbb Z[\beta]$. Set the other lists to zero. Evaluation at $\beta^t$ maps this finite character group onto the $Q$ equally spaced phases with equal multiplicities, since multiplication by the unit $\beta^t$ takes a basis starting at $1$ to one starting at $\beta^t$. Every $2^i$ permutes these $Q$ phases. The product of $|1+e^{2\pi ir/Q}|$ over $0\le r<Q$ is two, so the mean loss on this grid is $(1-1/Q)\log2$. For the combined character $y$ this yields the exact identity

```math
            L(2^i y)=a n\log2\qquad\text{for every integer }i\ge0.       \tag{2}
```

All phases lie at distance at least $1/(2Q)$ from the half-integers. These field degrees and this margin are fixed before the primes vary.

## Rounding the grid at a prime

Use the real trace coordinates of $\mathbb Q(\gamma)$ scaled at embedding $\sigma$ by $\max(1,|\sigma\gamma|^{n-1})$. For the evaluation ideal $I$ at any reducing root $x$, the scaled trace-dual lattice $I^\vee$ has covolume $C_\gamma V$, with $V=M(\gamma)^{n-1}/p$, and covering radius $O_\gamma(V^{1/D})$. A perturbation of scaled Euclidean norm $r$ changes every undilated phase by $O_\gamma(r)$. A scaled ball of radius $r=p^{-o(1)}$, $r=o(1)$, thus contains representatives of $\gg_\gamma V^{-1}r^D$ distinct modular frequencies. Indeed the lattice cells meeting the half-radius ball have centers in the ball. Representatives have bounded multiplicity since periods form a fixed lattice and the unscaled diameter is bounded. These facts also hold with a translated center depending on $n,p$. [Scaled trace lattice and covering radius (2)](how-narrow-a-prescribed-fourier-annulus-can-be-at-a-fixed-unit.md#the-lattice-for-one-reducing-root)

For the target $a\log p$ and fixed width $w_0$, restrict to an interval of $p/2^n$ in $(1/2,1)$ on which $a\log(2^n/p)$ stays in a compact subinterval of $(0,w_0)$. This interval has positive length for every $w_0>0$. By (2) the scaled ball of radius $r=c_{\gamma,a,w_0}2^{-k}/n$ about $y$ gives all the requested losses, by the bound on $g'$ near the grid. Since $k=o(n)$, rounding gives $R_k(a\log p,w_0)\ge p^{1-\log_2 M-o(1)}$.

For the target $an\log2$, (2) lies on the lower edge. On one of the unused zero lists choose an expanding conjugate $\lambda$ of $\beta$. Add the real trajectory $`\delta\mathop{\mathrm{Re}}(\lambda^{t-(n/q-1)})`$ at its time $t$, with $`\delta=c_\beta\,2^{-k}\sqrt w`$ and $c_\beta>0$ sufficiently small. This is a linear functional on that list and leaves all other lists fixed. For every $0\le i<k$ the added loss lies between $c'_\beta w4^{-k}$ and $w/2$. The lower estimate uses the last site; the upper uses $g(v)\ll v^2$ near zero and the convergent geometric sum of squared phase sizes. All phases still avoid the poles uniformly. Rounding a ball of radius $`r=c_\gamma w\,2^{-3k}/n`$ therefore keeps the losses in $[an\log2,an\log2+w]$. Its logarithmic radius is $-o(n)$ under the stated hypotheses, proving the same count.

Completely split primes in the fixed normal closure of $\mathbb Q(\gamma)$ have positive relative density by Chebotarev, including the corresponding asymptotic in each of our fixed-ratio subintervals as $n\to\infty$ through multiples of $q$. Excluding primes dividing $\prod_{j\le n^2}|N(\gamma^j-1)|$ on each such interval costs only a power of $n$, by $|N(\gamma^j-1)|\le 2^D M(\gamma)^j$. This gives the claimed order at every remaining root. The ratio between successive selected binary widths in the prime variable is $2^q$, a fixed number, so these primes have positive lower relative density. Given a proposed saving $c>0$ under failure of Lehmer, choose the starting measure below $2^{c/2}$, then hold the entire construction fixed. [Split-prime argument for fixed units](https://arxiv.org/pdf/1810.13363#page=4)

## Conditioning the adjustment lists for a shrinking prime-centered band

For (1) take the given fixed unit $\beta$, an expanding conjugate $\lambda$, and a prime $\ell\asymp_a k$ with a sufficiently large lower constant, so that $k/\ell<a/4$. Use a root $\gamma^\ell=\beta$. For all large $k$ this has degree $\ell$ over $K$ and $M(\gamma)=M(\beta)$. On a positive proportion of each large dyad the required roots and order exist. In fact the split primes of $K$ have positive density, the primes congruent to one modulo $\ell$ cost a vanishing proportion by Brun–Titchmarsh, and the remaining primes admit unique $`\ell`$th roots of each reduced $\beta$. At most two widths occur per dyad. [Degree and prime selection](when-a-doubling-orbit-stays-in-one-fourier-interval.md#choosing-the-field-and-its-reduction)

The $\ell$ lists have lengths $m_r=\lfloor n/\ell\rfloor$ or $\lceil n/\ell\rceil$. Set

```math
       H=C_{\beta,a}\big(\sqrt n(\log n)^{3/2}+k+\log(1/w)\big).
```

In each of $k$ distinct lists, indexed by $0\le j<k$, choose an independent native Haar character conditioned on its terminal phase being $2^{-j-1}$. This means Haar probability on a translate of the kernel of evaluation at $\beta^{m_r-1}$. Each such terminal contributes a singular term only at dilation $2^j$. Temporarily omit all $k$ terminals. Make further complete lists independently Haar, followed by at most one partially active list, and put all others at zero. Choose the numbers so that the total number of full active sites (excluding the $k$ terminals), plus an integer $m$ between zero and the length of the partial list, equals $\lfloor(a\log p-3H)/\log2\rfloor$. This is possible by adding full lists greedily after the $k$ prescribed ones, since $k/\ell<a/4$, $a<1$ and $H=o(n)$.

At each nonterminal site of a conditioned list the marginal phase is uniform, also after any dilation. Indeed $\beta^t$ for $t<m_r-1$ is independent over $\mathbb Q$ of $\beta^{m_r-1}$ because a nonzero power of the nontorsion unit cannot be rational. We need simultaneous concentration of the sum of these losses.

In the character group of a terminal kernel, the integral directions are $O/\mathbb Z\beta^{m_r-1}$ with $O=\mathbb Z[\beta]$. This quotient is torsion-free, since $\beta^{m_r-1}$ is primitive. All its nonterminal sites partition into $O_\beta(1)$ dissociated families, meaning no nonempty signed sum vanishes in the quotient. To see this take sufficiently large fixed $b,l$ with $|\lambda|^l>2$ and $|\lambda|^{-b}/(1-|\lambda|^{-l})<1$. Up to time $m_r-1-b$, use residue classes modulo $l$. The largest summand dominates earlier terms at $\lambda$. The total magnitude is also less than $|\lambda|^{m_r-1}$, excluding any nonzero integral multiple of the omitted terminal. Assign each of the last $b-1$ nonterminal sites its own family. The same partition works for a full unconditioned list, including a separate terminal family. Families can be united across independent lists in the same partition class. They remain dissociated after multiplication by any nonzero integer, by torsion-freeness.

Let $\rho=1-n^{-10}$ and $g_\rho(v)=\log2-\log|1+\rho e^{2\pi iv}|$. Its mean is $\log2$ and the absolute sum of its nonconstant Fourier coefficients is $O(\log n)$. On a dissociated family, for any one nonzero harmonic, the sum of the corresponding real cosines (with arbitrary phase offsets) has exponential moment at parameter $z\in\mathbb R$ at most $\exp(z^2s/2)$ for $s$ sites. Indeed bound $e^{z t}$ on $[-1,1]$ by $\cosh z+t\sinh z$ and integrate the product using dissociation. Hölder over the bounded number of families and Jensen with the normalized absolute harmonic weights give an exponential moment at most $\exp(C_\beta n z^2\log^2 n)$ for the centered sum of $g_\rho$ on all full active sites, for each dilation. A Chernoff bound and union over $i<k$ yield deviations at most $C_\beta\sqrt n(\log n)^{3/2}$ simultaneously with probability $1-o(1)$. Uniform single-site marginals exclude any distance below $n^{-4}$ from a half-integer on these $kn$ readings with probability $1-o(1)$. On the remaining event $|g-g_\rho|\ll n^{-6}$ at every reading. [Riesz product and regularized logarithm estimates](../../solved-conjectures/research/lehmer-mahler-measure/how-many-singular-values-of-the-forward-affine-walk-can-be-large.md#exponential-moments-of-a-bounded-approximation)

On the partial list of length $L$ use phases $`\mathop{\mathrm{Re}}(v\lambda^{t-(L-m)})`$ with $v$ chosen from a fixed smooth compactly supported density at the expanding place. For each $i<k$ the contribution has mean $m\log2+O_\beta(k+1)$ and variance $O_\beta(m+k+1)$ by the one-list estimate. At scales above a fixed cutoff the phase densities are bounded; below it there is no pole. Hence Chebyshev and a union bound keep this one list within $C_\beta\sqrt{k(L+k+1)}=O_{\beta,a}(\sqrt n+k)$ of all its means and all readings at distance at least $n^{-4}$ from a pole, with probability bounded below. When $m=0$ the list can simply be zero. [Partial-list mean, covariance and marginal density estimates](when-a-doubling-orbit-stays-in-one-fourier-interval.md#setting-the-mean-loss-below-the-target)

Fix a realization with these bounds. At dilation $2^i$ restore the other $k-1$ terminals, still omitting terminal $i$. Their total loss is bounded absolutely because their arguments are integers or form a geometric sequence starting at $1/4$. Write $B_i$ for the resulting loss. Taking the constant in $H$ large enough gives $2H\le T_i=a\log p+w/2-B_i\le4H$ for every $i$. In list $i$ add the trajectory

```math
       -\frac{\arcsin(e^{-T_i})}{\pi 2^i}
                \mathop{\mathrm{Re}}(\lambda^{t-(m_r-1)}).
```

This sets its own terminal loss to exactly $T_i$. All other arguments at all dilations change by $O(2^ke^{-2H})$, and the original nonsingular readings were at distance at least $n^{-4}$ from half-integers. Their total change is $O(n^5 2^k e^{-2H})=o(w)$. Thus the losses now lie in the middle third of every requested band and the distance of every dilated site from a pole is at least $\exp(-O_\beta(H))$.

In the scaled coordinates for the degree-$`D=\ell d`$ radical, a ball of radius $r=w e^{-C_\beta H}/(n2^k D)$ preserves all the bands. The covering estimate for this varying degree is $\exp(O_\beta(\ell\log\ell))(M^{n-1}/p)^{1/D}$. By (1), both $kH=o(n)$ and $k^2\log k=o(n)$, so this radius bound is $o(r)$, and $D\log(1/r)=o(n)$. Counting cells and using the discriminant covolume of the radical yields $pM^{-(n-1)}\exp(-o(n))$ distinct characters, as asserted. [Varying-degree mesh, covolume and injectivity](when-a-doubling-orbit-stays-in-one-fourier-interval.md#counting-prime-field-characters-near-this-trajectory)

## What finitely many correction sites can change

There is a restriction on adjusting the constant in (2) by adding a bounded number of phases. Suppose $J$ fixed phases $t_1,\ldots,t_J$ satisfy $\sum_j g(2^i t_j)=b<\infty$ for every $i\ge0$. Then $b=s\log2$ for an integer $0\le s\le J$.

Indeed the compact doubling-orbit closure has constant cosine product $e^{-b}>0$. Choose a minimal nonempty closed forward-invariant subset of this closure, which exists by compactness and the nested-intersection property. If any coordinate vanishes at a point of this subset, its intersection with the corresponding zero-coordinate subtorus is nonempty, closed and forward invariant. Minimality makes that coordinate identically zero. The remaining $s$ coordinates stay uniformly away from zero modulo one. On them the identity

```math
           g(t)=\log2+\log|\sin\pi t|-\log|\sin 2\pi t|
```

gives $kb=ks\log2+O(1)$ by telescoping along the orbit. Dividing by $k$ proves the claim. Compactness of the initial $J$-tuples gives the same necessity for arbitrarily long runs converging uniformly to a prescribed finite constant $b$. Thus a correction of fixed size on a bounded number of sites has a discrete set of limiting constant losses. For a shrinking band at the original target $a\log p$, the full sublinear-run range remains open.
