# Packing weighted subset sums at the counting limit for small radices

For $z\in\mathbb C$ with $|z|=e^h>1$, let $s_a(z)$ be the maximum number of positions in $1,z,\ldots,z^{a-1}$ on which every subset-sum fiber has total weight at most one. A subset $S$ has weight $2^{-|S|}$, including weight one for the empty set. Write $\rho(z)=\inf_{a\ge1}s_a(z)/a$. Put $L=\ln(1/h)$. Uniformly over the angle of $z$, for all sufficiently small $h$,

```math
      \rho(z)\ \ge\ \frac{h}{\ln(3/2)}
                  \left(1-O\!\left(\frac{\ln L}{L}\right)\right).       \tag{1}
```

For a nonreal $z$ there is a stronger estimate, uniform even when its argument approaches zero arbitrarily quickly,

```math
      \rho(z)\ \ge\ \frac{2h}{\ln(3/2)}
                 \left(1-O\!\left(\frac{\ln L}{\sqrt L}\right)\right). \tag{4}
```

In particular any sequence of Salem numbers $\lambda\to1$ would have $\rho(\lambda)/\ln\lambda\to1/\ln(3/2)$. The same leading coefficient per unit of logarithmic Mahler measure holds when the only exterior conjugates form a single nonreal pair and its modulus tends to one. The upper bound comes from counting all endpoints at the fixed number. Existence of a sequence of Salem numbers tending to one remains open. The construction improves the earlier lower coefficient $1/\ln(1.546)$ for a small positive real radix. [Previous real interval](full-weighted-subset-bounds-below-the-golden-ratio.md)

## A finite packing in a prime cyclic group

There is an absolute $C$ such that, for every sufficiently large $m$, there are a prime $C(3/2)^m\le p\le 2C(3/2)^m$ and positive integer weights $w_1,\ldots,w_m\le p$ satisfying

```math
 \max_{y\in\mathbb F_p}
     \sum_{\substack{\varnothing\ne S\subseteq[m]\\ \sum_{i\in S}w_i=y\pmod p}}
                         2^{-|S|}\le 3/4 .                            \tag{2}
```

The counting lower bound for (2) is $p\ge(4/3)((3/2)^m-1)$. For the upper bound take $C=e^{32}$ and apply Bertrand's postulate to $\lfloor C(3/2)^m\rfloor$. Choose the residues independently and uniformly. Write $s=\lceil m/25\rceil$ and $r=\lfloor m/50\rfloor$. With probability tending to one, the subsets of size less than $s$, including the empty subset, have different residues. Any distinct pair collides with probability $1/p$. Their number of pairs is at most $\exp((2H_2(1/25)+o(1))m)$ where $H_2(t)=-t\ln t-(1-t)\ln(1-t)$. Here $2H_2(1/25)<\ln(3/2)$.

Let $W_y$ be the mass at $y$ from subsets of size at least $s$. For an ordered tuple of $r$ such subsets, regard their indicator vectors as rows over $\mathbb F_p$. If their rank is $k$, select $k$ independent rows in at most $\binom rk$ ways. The equations assigning the specified residue $y$ to these $k$ rows hold with probability $p^{-k}$, including when $y=0$. The remaining equations can only decrease this probability. The sum of weights of the independent rows, summed over all their choices, is at most $(3/2)^{mk}$. Their span contains at most $2^k$ Boolean vectors, since projection to a suitable set of $k$ coordinates is injective on the span. Each remaining row has weight at most $2^{-s}$. Summing over tuples and targets gives

```math
  \mathbb E\sum_y W_y^r\le p\sum_{k=0}^r\binom rk
       \left(\frac{(3/2)^m}{p}\right)^k 2^{(k-s)(r-k)}
    \le p\left(\frac{(3/2)^m}{p}+2^{r-s}\right)^r .                 \tag{3}
```

Markov's inequality bounds $\Pr(\max_y W_y>1/4)$ by $p(4/C+4\cdot2^{r-s})^r=o(1)$, since $\ln(3/2)+(\ln4-32)/50<0$. On the joint good event every residue receives at most one nonempty small subset of weight at most $1/2$. Choose representatives in $[1,p]$. This proves (2), and in particular makes the $w_i$ distinct. For exact integer sums the zero fiber consists only of the empty word, and every positive integer fiber has mass at most $3/4$.

For example, six weights $1,3,5,7,9,13$ modulo $23$ attain maximum nonempty mass $48/64$ at residue $13$. This exact calculation includes wraparound.

```python
weights = (1, 3, 5, 7, 9, 13)
mass = [0] * 23
for mask in range(1, 1 << len(weights)):
    residue = sum(w for i, w in enumerate(weights) if mask >> i & 1) % 23
    mass[residue] += 1 << (len(weights) - mask.bit_count())
assert max(mass) == mass[13] == 48
```

## Sampling integer labels on the original powers

Take $m=\lfloor L/2\rfloor$ and a packing (2). Dirichlet approximation gives $1\le q\le\lceil h^{-1/2}\rceil$ with $|q\arg z\bmod 2\pi|\le 2\pi\sqrt h$, taking the representative in $[-\pi,\pi]$. Thus $|z^q-1|=O(\sqrt h)$ and $qh=O(\sqrt h)$. Stop the sequence $1,z^q,z^{2q},\ldots$ at the first term with modulus at least $2p$. Its modulus is at most $3p$ for small $h$. Let $\ell$ be the rotated real projection sending this last term to its modulus. The projected sequence starts at most at one, ends at least at $2p$, and each step has magnitude $O(p\sqrt h)$. At its first crossing of $w_i$ it provides an exponent $e_i$ such that

```math
                   |\ell(z^{e_i})-w_i|<1/(8m),\qquad |z^{e_i}|\le3p.
```

Indeed $mp\sqrt h\to0$ by the chosen $m$. Distinct integer weights give distinct sites. Put $B=32mp$, $b=\lceil\ln B/h\rceil$. All the chosen sites lie in $[0,b)$. Repeat them every $b$ exponents in both directions.

Normalize the target by dividing by the starting power of the highest block under consideration, then apply $\ell$. The current block reading differs from its nonnegative integer subtotal by less than $1/8$. All earlier blocks together have absolute reading at most $3mp/(B-1)<1/8$. Consequently the target identifies a unique integer subtotal whenever a representation exists. At subtotal zero the only current choice is empty. At every other subtotal the combined weight of the possible current choices is at most $3/4$ by (2). After each individual choice the lower blocks have a specified residual target. Induction on the number of blocks bounds its mass by one, and summing over current choices preserves the bound. The same argument covers arbitrary masks inside each block by restriction.

Translation of all exponents preserves every weighted fiber up to scaling its target. Averaging translates of the periodic selection gives at least $\lceil am/b\rceil$ selected sites in every width $a$. Finally $bh\le m\ln(3/2)+O(\ln m)$, proving (1).

## Two real coordinates at every nonreal radix

Use the two arcs for the expanding complex pair. In suitable real coordinates their centers $u_1,u_2$ form a uniformly conditioned basis; in the basis of their tangents each arc satisfies, for $0\le t\le1/10$,

```math
                   \gamma_i(t)=u_i+t e_i+O(t^2),
```

where $e_i$ is the $`i`$th coordinate vector. All implied constants are absolute. Every point on each arc is within $O(\sqrt h)$ of an actual power of exponent at most $4/h$. For the integer $q\le\lceil h^{-1/2}\rceil$ in that construction and any period $b$ divisible by $q$, multiplication by $z^{-jb}$ has norm $O((1+jbh)e^{-jbh})$ in these coordinates. These bounds include near-real angles by rescaling the imaginary coordinate. [Two arcs and the backwards operator estimate](how-quickly-one-complex-pair-gives-distinct-subset-sums.md#a-pair-of-short-arcs-with-uniform-estimates)

Take $m=\lfloor\sqrt L\rfloor$ and a packing (2). Choose a sufficiently large absolute constant $K$, put $R=Kmp$, $\tau=R^{-1}$, $J=\lfloor L/(4\ln R)\rfloor$ and $a_j=\tau R^{-j}$ for $0\le j<J$. On **each** arc at **each** level $j$ take the $m$ points with parameters $a_j w_i/p$. Round them to actual powers by the arc estimate. The rounded sites are distinct for all sufficiently small $h$. Within one level and arc, different weights differ in tangent coordinate by at least $a_j/p-O(a_j^2)-O(\sqrt h)>a_j/(2p)$. Across levels of the same arc their parameters differ by at least $a_j(1/p-1/R)$, with the same error bound at the coarser level $j$. Across arcs the centers have a fixed positive separation. These inequalities use $mJ\sqrt h=o(a_{J-1}/p)$, since $R^J\le e^{L/4}$, $a_{J-1}=R^{-J}$ and $\ln p=O(\sqrt L)$.

Write $T=J\ln R+\ln p+5\ln(L+2)+K$ and take $b=q\lceil T/(qh)\rceil$. Every rounded site lies inside this period. In the coordinates normalized by dividing by the current block's starting power, the total of all earlier blocks has norm at most

```math
       O\!\left(mJ\sum_{l\ge1}(1+lbh)e^{-lbh}\right)
             = O(mJ(1+T)e^{-T})=o(a_{J-1}/p).
```

To decode a block, first recover the two integer counts of chosen sites on the arcs. In every representation their center contribution is $n_1u_1+n_2u_2$. Its distance from the target is at most $O(m\sum_j a_j +mJ\sqrt h)+o(1)=o(1)$. Distinct center count vectors are separated by an absolute positive constant. Subtract the recovered center vector once, leaving only the displacements of the chosen current sites and the earlier blocks.

Read the current levels from coarse to fine. For each fixed choice of the sites already read, subtract their actual displacements, including their rounding errors. At level $j$ the remaining target differs from $(a_j/p)(v_1,v_2)$, where $v_i$ is the sum of the integer weights chosen on arc $i$ at this level, by at most

```math
       O(m a_j^2)+O(m a_j/(R-1))+O(mJ\sqrt h)+o(a_{J-1}/p).
```

The four terms bound the present Taylor remainder, all finer displacements, rounding errors and earlier periods. A sufficiently large fixed $K$ makes their sum less than $a_j/(3p)$ in maximum norm for every level. Hence $(v_1,v_2)$ is uniquely determined among all completions of the current branch. For this pair of integer subtotals the total weight of current choices is at most the product of their two integer fiber masses, hence at most one. This bound permits different choices with the same subtotals and different Taylor remainders. Conditioning on each individual choice at the next level removes its exact remainder. Induction through the levels and blocks bounds the weighted mass at the original target by one. Restrictions on the already determined counts can only reduce the weight.

There are $2mJ$ selected sites per period and $bh=J\ln R+O(\sqrt L+\ln L)$. Also $J\ln R=L/4+O(\sqrt L)$ and $\ln R=m\ln(3/2)+O(\ln m)$. Period translation gives (4) at every width. Thus the second real coordinate can contribute its full leading coefficient uniformly over nonreal angles.

A packing of small total size sharpens the error in (4) to $O(1/\sqrt L)$. Take the positive integer labels of the constant-loss packing theorem and put $p$ equal to their total, so $\ln p=m\ln(3/2)+O(1)$. They satisfy the full integer fiber cap used in the level induction. Use $R=Kp$ and $\tau=R^{-1}$. At any one level the parameters now sum to $a_j$, and their squares sum to at most $a_j^2$. Hence the current Taylor error is $O(a_j^2)$ and the sum of all finer displacements is $O(a_j/(R-1))$. Both are less than $a_j/(10p)$ by increasing $K$ once. The previous rounding and earlier-period bounds still apply. Since $\ln R=m\ln(3/2)+O(1)$ and $m=\lfloor\sqrt L\rfloor$, both the loss from $\ln R/m$ and the relative overhead in $bh$ are $O(1/\sqrt L)$. On the positive real axis direct rounding of the same integer labels gives the smaller relative error $O(1/L)$. For negative real $z$, round down to even exponents and use an even period. The total rounding cost is then at most $2h p$, so the same real-axis error holds. [Integer packing and positive real rounding](weighted-subset-sums-within-a-constant-of-the-counting-bound.md#a-finite-integer-packing-problem-and-the-real-radix-bound)

## Any bounded number of exterior conjugates

Let $`H_*`$ be the sum of the positive logarithmic moduli at a fixed number of chosen expanding real conjugates and nonreal conjugate pairs of a varying native unit $z$, counting both members of each pair. As their largest logarithmic modulus $h$ tends to zero,

```math
                    \liminf \frac{\rho(z)}{H_*}\ge\frac1{\ln(3/2)} .       \tag{5}
```

To see this, pass to a subsequence realizing the lower limit and then to a further subsequence with limiting relative radial rates $c_r=\lim h_r/h$. Discard the zero rates, whose total contribution is $`o(H_*)`$. Use the fixed-dimensional power-orbit lemma on the remaining $D$ real coordinates. In its coordinates the limiting arcs have center basis $C_i$ and tangents $v_i$. Their assigned rates $p_i$ permute the multiset of surviving coordinate rates $c_r$. For each threshold $c$, projection $\pi_c$ onto the rows of rate at least $c$ satisfies

```math
       \left\|\pi_c\sum_{p_i\ge c} b_i v_i\right\|_\infty
                      \ge \sigma\max_{p_i\ge c}|b_i|
```

for some fixed $\sigma>0$. At any finitely many distinct rescaled sampling times the powers approximate the arc points arbitrarily closely along the subsequence, at uniformly bounded rescaled exponents. Going back by a rescaled period $S$ in a row group of rate $c_r$ contracts by at most a constant times $(1+lS)^{D-1}e^{-c_r lS}$ at the $`l`$th earlier period in the limiting estimate. These are the same hypotheses and row assignment used for the dissociated-mask theorem. [Fixed-dimensional orbit construction and row assignment](../2026-12-13/entropy-optimal-dissociated-masks-at-finitely-many-expanding-places.md#assigning-an-exponent-length-to-each-direction) · [Orbit lemma and backward estimates](../2026-12-13/limiting-curves-of-powers-with-coalescing-expanding-conjugates.md)

Fix a large $m$, its integer packing (2), and $R=Kmp$. Here $K$ may depend on the limiting arcs, $D$ and $\sigma$, and is independent of $m$. On direction $i$ use $J_i=\lfloor p_i T/\ln R\rfloor$ levels. On each $0\le j<J_i$ use the parameters $\tau_i R^{-j}w_l/p$, $1\le l\le m$, with $\tau_i\in[\tau,2\tau]$. Choose $\tau>0$ sufficiently small depending on $m,p$ and the arcs. Then the sum of all displacements from the centers is smaller than a quarter of their lattice separation. Also the error in approximating any individual displacement at parameter $t$ by $t v_i$ is at most $\sigma t/(100Dmp)$. Choose the $\tau_i$ in this interval to avoid coincidences of rescaled sampling times, as in the orbit construction; only countably many pairwise equalities are excluded, and $R>p$ separates different levels of the same arc.

For fixed $T$, approximate all these samples by powers, taking a period of rescaled length tending to $S=T+A\ln(2+T)$ as $h\to0$. Read the center counts first. To read level $j$, the active directions are those with $J_i>j$. Let $c$ be the least assigned rate of an active direction. Their projected tangent vectors have the independence inequality above, since the active directions are precisely the ones above a rate threshold. Apply $\pi_c$ after subtracting the fixed center counts and the actual displacements of all choices at earlier levels. Two distinct active integer subtotal vectors have projected linear contributions separated by at least $\sigma\tau R^{-j}/p$. The within-level linearization error is at most $\sigma\tau R^{-j}/(25p)$, using the chosen error per site. All finer displacements contribute $O(Dm\tau R^{-j}/(R-1))$, smaller than $\sigma\tau R^{-j}/(25p)$ for large enough $K$.

There are $O_m(T)$ sites in a block. In the projected rows the earlier periods contribute at most $O_m(T(1+S)^{D-1}e^{-cS})$ in the limiting estimate. Since $j\ln R<cT$ at an active level, choosing $A$ with $A\min_r c_r>D+2$ makes this $o_m(\tau R^{-j}/p)$ as $T\to\infty$, uniformly in the levels. Fix such a sufficiently large $T$ before choosing a source far enough along the subsequence. The simultaneous rounding errors can then be made smaller than the least of the finitely many required margins, and the earlier-period estimates hold with the same strict margins. Thus the integer subtotal vector is unique among completions of any fixed branch. At each level its total choice weight is at most the product of the corresponding integer fiber masses in (2), with mass one for an empty subtotal. Conditioning and iterating proves the strong cap on the periodically repeated mask.

Its site count is $m\sum_iJ_i$ per period. First let the source tend along the subsequence, then take $T\to\infty$. Since $`H_*/h\to\sum_i p_i`$, the ratio of the weighted density to $`H_*`$ has lower limit at least $m/\ln R$. Finally $\ln R=m\ln(3/2)+O(\ln m)$, and $m\to\infty$ proves (5). If the selected places carry $(1-o(1))$ of the full logarithmic measure, the following counting upper bound gives equality to first order. The constants of this fixed-dimensional argument can depend on the limiting arcs.

## Upper bound at a Salem number and transfer to a prime

For each fixed Salem number $\lambda$ of degree $d$, the number of all ordinary endpoints at width $a$ is $O_\lambda(\lambda^a(a+1)^{d-2})$. In the Minkowski embedding of the lattice $\mathbb Z[\lambda]$, the exterior real coordinate is $O_\lambda(\lambda^a)$, the contracting real coordinate is bounded, and each of the remaining $d-2$ real coordinates is $O(a)$. Packing translates of a small fixed ball proves the count. A passing mask of size $s$ contributes total mass $(3/2)^s$, so it has at least this many endpoints. Taking $a\to\infty$ gives $\rho(\lambda)\le\ln\lambda/\ln(3/2)$. The same lattice argument for any fixed unit of logarithmic measure $H$ bounds the endpoint count by $O_z(e^{aH}(a+1)^d)$. This gives $\rho(z)\le H/\ln(3/2)$, matching (4) to first order when a single nonreal exterior pair has $H=2h\to0$. For the original convention excluding the empty subset the total nonempty mass is $(3/2)^s-1$, giving the same limiting upper bound and preserving the lower construction.

More generally, any equality between two original binary words at a native algebraic mark implies equality at each conjugate. A mask certified by one conjugate therefore passes at the native mark. At a prime prefix for which the signed relations agree with a native lift the same weighted fibers are preserved. In particular the short original schedule uses $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$ and $`\mathop{\mathrm{ord}}_p(x)\ge\lceil\log_2p\rceil`$; an injective prefix passes in full. For a fixed unit of degree $d$ and Mahler measure $M$, the explicit condition $a^d M^{a-1}<p$ also prevents any new signed equality upon reduction at a prime root. These statements transfer (1) using the exterior modulus of the native lift. A uniform positive fraction as that modulus approaches one remains open. [Signed-relation lifting on the original schedule](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)
