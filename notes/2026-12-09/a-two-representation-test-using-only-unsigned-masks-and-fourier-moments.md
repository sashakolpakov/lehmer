# A two-representation test using only unsigned masks and Fourier moments

Let $p$ be prime, $n=\lceil\log_2p\rceil$, $x\in\mathbb F_p^\times$ of order greater than $\sqrt p$, and $Y$ the number of distinct subset sums of $1,x,\ldots,x^{n-1}$. On a set $M\subseteq[0,n)$ let $V_j$ consist of the nonzero residues that have **two disjoint** representations on $M$, each using exactly $j$ sites. All coefficients are positive. For any fixed $A\ge0$, a uniform lower bound $\ln Y\ge cn$ is equivalent to the following:

> There is a $\delta>0$ such that each sufficiently large eligible mark has some $M$ of at least $\delta n$ sites for which $|V_j|\le n^A$ at every size $j$.

The equivalence also holds on any prescribed family of eligible marks, with the same family on both sides. Along any sequence with $h=(\ln Y)/n\to0$, every such mask satisfies $\max_j |V_j|\ge n^{c_\delta\ln(1/h)}$ for all large $n$. Here is a proof for two representations. Its only quantitative arithmetic input is a lower bound on the size of a dissociated subset of the full list. The mask amplification itself uses translation, elementary counting and Fourier orthogonality. [General multiplicities and arbitrary signs](how-many-nonzero-disjoint-packing-targets-survive-an-arbitrary-signed-mask.md)

For a direct statement equivalent to Lehmer, require the mask condition for **all marks of order greater than $\sqrt p$ on a set of primes of natural density one**. If Lehmer holds, Theorem 4(c) of the published finite-field formulation gives the uniform positive support exponent there; the binary degree cutoff $\lfloor\log_2p\rfloor$ uses exactly $n$ sites for odd primes. Conversely, if Lehmer fails choose a fixed nontorsion algebraic unit with $H=\ln M$ as small as desired. Its native support at width $n$ is at most $C(1+n)^d e^{nH}$ and every reduction inherits this upper bound. On a positive lower proportion of each large dyad this unit has a degree-one reduction of order greater than $\sqrt p$: the prime ideal theorem counts $(1+o(1))X/\ln X$ roots in $X<p\le2X$, while the log norm product of $\alpha^i-1$ up to $\sqrt{2X}$ is at most $HX+O_d(\sqrt X)$ and accounts for all low-order roots, with their separate prime ideals. Taking $H<1$ and smaller than the putative support exponent gives the contradiction. The bounded-exception test below already suffices for this equivalence. [Published finite-field formulation, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3) · [Norm-product count](disjoint-nonzero-binary-representations-at-minus-lehmers-number.md)

## Finding two equal sums different from zero

On any sublist of $m$ sites, suppose two disjoint equal-size subsets never give the same nonzero sum. Through a specified site there is at most one minimal zero-sum subset of each size $j$. Indeed two different such subsets of that size have a common nonempty proper intersection. Its sum is nonzero by minimality, so their two disjoint differences both give its negative. Retain each site independently with probability $1/4$. The expected number of surviving minimal zero-sum subsets is at most $m\sum_{j\ge2}4^{-j}=m/12$. Removing one site from each gives, for some choice, a zero-sum-free sublist of size at least $m/6$. On this sublist every fixed cardinality has distinct subset sums: remove the common intersection from a collision and the two remaining subsets are disjoint, nonempty and have a nonzero common sum. Therefore $Y\ge 2^{m/6}/(m+1)$. In particular any sublist of size greater than $6[\ln Y+\ln(n+1)]/\ln2$ has the required nonzero pair.

## A two-shift proof for a bounded number of exceptional values

This part works over **any field**, at any width $n\ge2$ with $\operatorname{ord}(x)\ge n$. It uses neither the rank estimate nor Fourier analysis. Its input may be $Y_M$, the number of ordinary subset sums on $M$ alone. Put
$$
 t=1+\left\lfloor\frac{6}{\ln2}[\ln Y_M+\ln(n+1)]\right\rfloor .
$$
For every $1\le d<n$ with $|M\cap(M-d)|\ge2t$, one has
$$
 x^d\in\bigcup_{1\le j\le t}V_j/V_j .                                  \tag{1}
$$
In fact join the sites of $M\cap(M-d)$ at distance $d$. The graph is a union of paths, so there are $t$ sites $J$ with $J$ and $J+d$ disjoint. By the preceding argument $J$ contains two disjoint $j$-sets of common nonzero sum $s$. Their two translates have common sum $x^d s$ and are disjoint from both original sets. Since $x^d\ne1$, this gives two distinct residues on the **same** layer. In particular all but at most $2nt$ unordered pairs of distinct mask sites have a distance certified by (1).

Suppose $|M|\ge\delta n$ and $|V_j|\le K$ at every size, with $K\ge1$. Among distances having at least $2t$ pairs, distinct positive $d<n$ give distinct $x^d$. Their number is at most $tK(K-1)$ by (1), since the diagonal ratio one cannot occur here. Each accounts for at most $n$ pairs. All remaining distances contribute at most $2nt$ pairs. Thus
$$
 \binom{|M|}{2}\le nt[2+K(K-1)] .
$$
For fixed $\delta,K$ this proves $\ln Y_M\ge c\delta^2 n/(1+K^2)-O(\ln n)$ with an absolute $c>0$. The count only requires the cap at sizes $j\le t$. Conversely exponential support gives a linearly large dissociated mask by shattering, as proved below. Thus even the concrete test **at most one nonzero repeated residue per size on some dense unsigned mask** is equivalent to exponential growth. This equivalence, at bounded $K$, is independent of any arithmetic estimate on the power list.

## A geometric progression inside the repeated values

In fact one can impose a restriction only on the *shape* of the set of repeated values. Fix any integer $l\ge2$. Let $G=G(l,\delta)$ be a finite Szemerédi number large enough that a subset of $[0,G)$ of size at least $\delta G/4$ contains an $l$-term arithmetic progression of positive step. In the same field setting, if $\ln Y_M=o(n)$ and $|M|\ge\delta n$, then at every integer scale $1\le a\le\delta n/(4G)$ some positive multiple $d$ of $a$, with $a\le d\le Ga$, and some nonzero $s$ satisfy
$$
       s,\ sx^d,\ldots,sx^{(l-1)d}\ \in V_j
$$
at a **single size** $j\le t$. All $2l$ representing sets may be chosen mutually disjoint. [Finite density theorem for arithmetic progressions](https://doi.org/10.4064/aa-27-1-199-245)

To prove this, split the sites in each class modulo $a$ into successive blocks of length $G$ in that class. Discard at most $aG$ leftover sites. The full blocks of density at least $\delta/4$ contain at least $\delta n/2$ retained sites, and so number at least $\delta n/(2G)$. From each take one $l$-term progression. Among their at most $G$ possible differences $d$ choose the most frequent. The resulting starts $J$ come from distinct blocks and $|J|\ge\delta n/(2G^2)$. All $l$ translates of $J$ by $0,d,\ldots,(l-1)d$ lie in $M$ and are disjoint. Once $|J|\ge t$, take any $t$ starts and apply the elementary nonzero-pair lemma. Translate both rows to all $l$ copies. Their values are distinct since $(l-1)d<n\le\operatorname{ord}(x)$. More generally, for every $1\le b\le l$ and every $b$-subset $I$ of $[0,l)$, the sum $s\sum_{i\in I} x^{id}$ has two disjoint $bj$-site representations. All these conclusions hold for $\delta n/(2G^2)\ge t$ at finite width.

Taking $l=3$ and $a=1$ gives a second equivalent test: some dense mask must have, at every size, **no triple** $s,sx^d,sx^{2d}$ of nonzero repeated values for the finitely many $1\le d\le G(3,\delta)$. This permits any number of other repeated values. The same conclusion suffices if one only rules out triples with the six mutually disjoint translated supports constructed above. If such a triple is absent on a mask of density $\delta$, the inequality on $t$ must fail, forcing $\ln Y_M\ge c(\delta)n-O(\ln n)$. Conversely a dense dissociated mask has no repeated values at all. The existence of such masks at the required primes remains open.

## Averaging the translations

Let $I\subset[0,n)$ have $b$ sites whose powers form a dissociated set $D$. For $2k$ independent shifts take $g_i=a_i+d_i$, where the $a_i$ are independent uniform integers in $[-2n+2,n-1]$ and the $d_i$ are independent uniform elements of $I$. For every $j\in[0,n)$ the chance that $j+g_i\in M$ is exactly $|M|/(3n-2)$, even after fixing $d_i$. Thus with probability at least $\mu/2$, for $\mu=(\delta/3)^{2k}$, the common base $J=\{j\in[0,n):j+g_i\in M\ \forall i\}$ has size at least $\mu n/2$.

Remove tuples with repeated shifts, or for which either sum $U=\sum_{i\le k}x^{g_i}$, $V=\sum_{i>k}x^{g_i}$ vanishes (indices here run from $1$ to $2k$). These exclusions have probability $O(k^2/n)$, by exposing one uniform $a_i$ last and using $\operatorname{ord}_p(x)>3n$ for large $p$. For distinct shifts, join two base sites if their difference is some $g_i-g_j$, $i\ne j$. This graph has maximum degree at most $4k^2$. A greedy independent set gives $J_0\subseteq J$ of size at least $\mu n/[2(1+4k^2)]$ on the common-base event, and all its translates by the $g_i$ are disjoint. Provided this lower bound exceeds the short-pair threshold above, obtain two disjoint equal-size representations of some $s\ne0$ in $J_0$. Unioning their translates over the first $k$ shifts and over the last $k$ shifts separately gives $sU,sV$ in the same $V_j$. This implies $U/V\in\bigcup_j V_j/V_j$ regardless of how $s$ depends on the shifts.

## A moment bound uniform in the ratio

Fix any $y\ne0$ and condition on all the offsets $a_i$. For $f(t)=b^{-1}\sum_{v\in D}e^{2\pi itv/p}$ the chance of $U=yV$ is bounded by $\mathbb E_t\prod_{i=1}^{2k}|f(c_i t)|$, with nonzero scalars $c_i=x^{a_i}$ or $-yx^{a_i}$. Hölder bounds it by $\mathbb E_t|f(t)|^{2k}\le(Ck/b)^k$. For the last inequality, each real or imaginary projection $Z$ of $bf$, with either sign, satisfies $\mathbb E e^{wZ}\le(\cosh w)^b$. Apply the chord bound to each real part and expand: every nonconstant product averages to zero by dissociation. Integrating the resulting Gaussian tail gives the moment bound. This calculation includes degenerate additive relations and is uniform in the offsets. [Expanded moment calculation](how-many-nonzero-residues-have-several-disjoint-equal-size-representations.md#one-independent-choice-of-translation-per-block)

If $k^2/n=o(\mu)$ and the common base clears the threshold, a probability at least $\mu/4$ gives a ratio in the union above. Since there are at most $n$ relevant sizes, we have the finite inequality
$$
 n(\max_j|V_j|)^2\ge (\mu/4)(b/(Ck))^k.
$$
At the high-order marks in the statement there is $b\gg n/\ln^4(2n)$: the known all-prime estimate gives $\ln Y\gg n/\ln^3(2n)$, and maximal dissociation gives $Y\le(2n+1)^b$ by writing every power as a signed sum of $D$. In particular $L=\ln(1/h)=O(\ln\ln n)$. Taking $k=\lfloor L/[8\ln(3/\delta)]\rfloor$ gives $\mu\ge e^{-L/4}$ and clears both thresholds along every sequence with $h\to0$. Inserting $b$ into the finite inequality proves the claimed superpolynomial bound. Conversely if $\ln Y\ge cn$, the set of lexicographically least representatives has size $Y$. Any shattered sites are dissociated, and the Sauer–Shelah bound provides a dissociated mask of size at least $\delta(c)n$. Then all the $V_j$ are empty. [All-prime rank input](what-one-slow-mask-forces-at-every-prime.md#size-of-the-remaining-loss) · [Shattering argument](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#support-size-and-dissociation)
