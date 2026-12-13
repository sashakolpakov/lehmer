# How many prime subset sums survive exact local Hamming weights

Let $y\ne0,1$ in $\mathbb F_p$ and let $K$ be the number of ordinary binary sums of $1,y,\ldots,y^{n-1}$. Partition these $n$ positions into consecutive intervals of arbitrary positive lengths $k_i$. In interval $i$ prescribe exactly $w_i$ ones. Put $s_i=\min(w_i,k_i-w_i)$ and $H=\sum_i s_i$. For the set $F$ of prime endpoints satisfying every one of the prescribed counts,

```math
                              |F|\ge K^{H/(2n-1)}.                    \tag{1}
```

Let $b$ be the largest number of original positions whose binary sums are all distinct. Draw a word uniformly from the words with these prescribed local counts. The probability that two independent draws have the same prime endpoint satisfies

```math
                       \Pr(X=X')\le\exp[-bH/(600n)].                 \tag{2}
```

Both estimates hold at the original width and for every target profile, including when the intervals and their prescribed counts depend on the multiplier. In particular, when $H$ is a positive fraction of $n$, they preserve a positive original exponential rate in support and give one for the genuinely uniform constrained sampling law. Indeed a positive exponent for $K$ implies $b\gg n$ by the binary shattering inequality. [Dissociated rank and binary support](what-one-split-prime-certifies-about-dissociation-at-every-other-prime.md)

## Adjacent swaps and their translates

In interval $i$ take $s_i$ disjoint adjacent pairs. Put one selected site in each pair, fixing all remaining bits to give the prescribed weight. If $J$ is the set of left endpoints of the pairs, the possible readings contain a translate of $(1-y)S_J$, with $S_J$ the unrestricted subset sums on $J$. Multiplication by $1-y$ is invertible.

The $2n-1$ translates of $J$ by shifts between $1-n$ and $n-1$, intersected with the original interval, cover each site $H$ times. Every clipped translate has support size at most $|S_J|$ since translating indices acts on readings by an invertible scalar. To see $K^H\le|S_J|^{2n-1}$, choose uniformly from the lexicographically first binary representations of the $K$ endpoints. On each mask the projected word is the lexicographically first representation of its partial sum, since replacing it by an earlier one with the same sum preserves the full endpoint. Expand each mask's entropy by the chain rule in site order. At each site the entropy conditional on earlier sites of the mask is at least the entropy conditional on all earlier sites. Sum over masks and use the cover multiplicity. This proves (1).

If all intervals have the same even length $k$ and $s_i\ge s$, then $|F|\ge K^{s/k}$. Use all $k/2$ adjacent pairs in an interval beginning at its even positions. The unrestricted even-position support has size at least $\sqrt K$, since odd positions contribute its multiplicative translate by $y$. Take $k/2$ layouts, each assigning $s$ consecutive pairs in cyclic order from this list of pairs in each interval. Every even site starts a pair in exactly $s$ layouts. The same entropy argument gives a layout whose left-endpoint support has size at least $(\sqrt K)^{2s/k}$. Pair swaps and fixed remaining bits realize its translate scaled by $1-y$.

## Mixed pairs in a uniform weight slice

Fix $m$ disjoint marked pairs in $k$ positions and choose a uniform weight-$`w`$ word. Let $M$ count marked pairs having one selected site. With $s=\min(w,k-w)$ and $\eta=ms/k$,

```math
                           \mathbb E\,2^{-M}\le e^{-\eta/100}.       \tag{3}
```

Condition on there being $h$ ones in the $2m$ marked positions. These positions have a uniform assignment with $h$ ones, so the matching of labeled ones and zeros is uniform. Reveal the partners of currently unmatched sites of the initial minority color first. At least $\lceil\min(h,2m-h)/2\rceil$ reveals are possible. The majority color remains at least as numerous throughout these reveals, so each partner has the other color with conditional probability at least $1/2$. Each revealed mixed pair contributes a factor $1/2$. For $z=\sqrt{3/4}$ this gives $\mathbb E(2^{-M}\mid h)\le z^{\min(h,2m-h)}$.

The last power is at most $z^h+z^{2m-h}$. For the hypergeometric $h$, the first average is the elementary symmetric mean of order $2m$ of $w$ copies of $z$ and $k-w$ copies of one. Maclaurin's inequality bounds it by $(1-(1-z)w/k)^{2m}$. Interchanging the colors gives the second bound. Thus $`\mathbb E\,2^{-M}\le2e^{-2(1-z)\eta}`$, proving (3) for $\eta\ge8$.

For smaller $\eta$, write $\lambda=\mathbb EM=2mw(k-w)/(k(k-1))\ge\eta$ when $k\ge2$. For $k\ge4$ the probability two given pairs are mixed is $4(w)_2(k-w)_2/(k)_4$, where $(a)_j$ denotes the falling factorial. Dividing by the square of the one-pair probability gives at most $k(k-1)/[(k-2)(k-3)]\le6$ whenever $0<w<k$. Thus $\mathbb E M^2\le\lambda+6\lambda^2$, also when $m\le1$. Cauchy–Schwarz gives $\Pr(M>0)\ge\eta/(1+6\eta)$. Losing at least $1/2$ in $2^{-M}$ on this event proves (3) for $0<\eta\le8$. The zero case is immediate.

## Collision probability on the prime word

Use $\lfloor k_i/2\rfloor$ adjacent pairs in interval $i$ and weight their left endpoints by $s_i/k_i$. For any dissociated set of $b$ original positions, its $2n-1$ clipped translates hit each left endpoint $b$ times in total and remain dissociated. Some translate therefore marks $m_i$ pair starts in each interval with

```math
       \sum_i m_i s_i/k_i\ \ge\ (b/(2n-1))
       \sum_i \lfloor k_i/2\rfloor s_i/k_i\ \ge\ bH/[3(2n-1)].
```

The last inequality uses $\lfloor k_i/2\rfloor/k_i\ge1/3$ at $k_i\ge2$ and $s_i=0$ for singleton intervals. Expose every unmarked bit and the total of each marked pair. On the mixed marked pairs the orientations are then independent fair bits. Their changes in reading are $(1-y)y^j$ on a dissociated set of left endpoints $j$, so the conditional endpoint law is uniform on $2^{\sum_i M_i}$ points. Squared probability mass is convex under mixing, giving $`\Pr(X=X')\le\mathbb E\,2^{-\sum_i M_i}`$. The interval samples are independent. Multiply (3) across them and use the last display to get (2).

The comparison transfers growth already present in the ordinary support. Establishing the absolute positive ordinary exponent in Lehmer's finite-field criterion remains open. [Finite-field criterion](https://arxiv.org/abs/1810.13363)
