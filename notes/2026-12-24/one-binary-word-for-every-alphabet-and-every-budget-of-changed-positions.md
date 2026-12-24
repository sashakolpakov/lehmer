# One binary word for every alphabet and every budget of changed positions

## The increase available from changing a few positions

Let $p$ be an $n$-bit prime and $x$ have order at least $n$ modulo $p$. In the additive prime group use

~~~math
 A_t=\sum_{j=0}^{t-1}\{0,x^j\},\qquad S_t=\ln|A_t|,\qquad
 A=A_n,\quad S=S_n,\quad s=S/n,\quad L=\ln(1/s).
~~~

Write $qA$ for the sum of $q$ copies, using digits through $q$. Put

~~~math
   \Delta_b=\ln|2^b A|-S,\qquad
   T=2S-S_{2n},\qquad
   P=\max_{1\le v,w\le n}(S_v+S_w-S_{v+w}).
~~~

Thus $T\le P\le S$. Assume only that $s$ is sufficiently small. The constants below are absolute.

**Theorem.** There is a single starting position in cyclic order on $0,\ldots,n-1$ and a single list of consecutive blocks of lengths

~~~math
                  D_1\ge D_2\ge\cdots\ge0,\qquad \sum_i D_i\le n .
~~~

For any integers $b\ge0$, $0\le r\le n$, replace $x^j$ by $2^{-i}x^j$ on block $i$ if $i\le b$, stopping after $r$ changed positions. Leave every other power as it is. Let $`W_{b,r}`$ be the log number of distinct subset sums of these **same $n$ positions**, each used at most once. Then simultaneously, with $`G_{b,r}=\min\{r\ln2,\Delta_b\}`$,

~~~math
 \boxed{\displaystyle
     0\le G_{b,r}-(W_{b,r}-S)
           \ll sG_{b,r}+T/L .}                                     \tag{1}
~~~

The two upper bounds on $`W_{b,r}-S`$ hold for every placement of such weights. The unchanged positions give at most $`|A|`$ sums, and scaling by $2^b$ gives a subset of $2^b A$. We prove the lower bound by decoding one block at a time, counting the ambiguity of the **entire** word with one Gaussian estimate.

For $J=\ln n$, $`B=\lfloor\log_2 n\rfloor`$, $`\Delta=\ln|nA|-S`$, we also have

~~~math
 \boxed{\begin{aligned}
  0\le\Delta-\Delta_B&\ll T/L,
  \\ \Delta_B&\ge \frac{P}{1-(\ln P)/(2J)}
              \left(1-O\left(\frac1L+\frac{\ln J}{J}\right)\right).
 \end{aligned}}                                                      \tag{2}
~~~

In particular $`W_{B,n}-S=(1+O(1/L))\Delta`$. When $s\to0$ and $\ln P\sim\ln n$, modifying at most $\lceil 2P/\ln2\rceil$ positions gives an increase of at least $(2-o(1))P$. This is a positive lower bound from ordinary binary counts at the same multiplier. Its size relative to $S$ matters for the exponential growth problem.

## Choosing the widths together

Use the integer relation lattice $`\Lambda_v=\{f\in\mathbb Z[Y]:\deg f<v,\ f(x)=0\bmod p\}`$ in coefficient coordinates. At price $a\ge u=\ln\sqrt2$ take the greatest-rank optimizer in the [weighted cost](../2026-12-23/the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#weighted-cost-on-the-modular-kernel)

~~~math
 \begin{aligned}
 C_a(v)&=\min_{M\subseteq\Lambda_v}
       \{\mathcal H_v(M)+a(v-\mathop{\mathrm{rank}} M)\},
 \\ \mathcal H_v(M)&=\tfrac12\inf_{0\lt w_j\le1}
      \left[\ln\det(M\mathop{\mathrm{diag}}(w_j)M^{\mathsf T})
                  +\sum_j(w_j-\ln w_j)\right].
 \end{aligned}
~~~

Use a basis of rows for $M$ and determinant one for the empty Gram matrix. Let $`k_a(v)`$ be the chosen codimension. The costs are nondecreasing and concave separately in price and width, starting at zero in width. At fixed width the right slope in price is $`k_a(v)`$. The [submodularity and padding argument](../2026-12-23/a-submodular-formula-for-all-alphabets.md#exact-submodularity-and-shift-inclusion) shows that the optimizer contains every fitting translate of a shorter optimizer at the same or lower price. Indeed for a coordinate interval the restricted kernel is the corresponding shorter kernel, since $x\ne0$. The optimizer is saturated in $`\Lambda_v`$ by minimality of the determinant. Once nonzero its codimension is nonincreasing in width, since a polynomial space and its shift gain at least one dimension.

We use the [volume comparison (3) and the preceding estimates](the-affine-and-digit-counts-at-every-slow-multiplier.md#the-volume-estimates-used-below). They give

~~~math
 \begin{aligned}
    \ln|q A|&= C_{u+\ln q}(n)+O(T/L) \qquad(q\ge1),
    \\ k_a(v)&\ll (T+(n-v)s)/L\qquad(n/2\le v\le n).
 \end{aligned}                                                       \tag{3}
~~~

For the second estimate the weighted optimizer contains the ordinary optimizer at price $u$, whose codimension is bounded by the cited estimate on $`X_v/L`$. Its primitive polynomial gcd is monic with unit constant term and has no cyclotomic factor vanishing at $x$. This applies at width $v$ because $p>2^{v-1}$ and the order is at least $v$. In particular $T/L\gg1$ by the positive ordinary codimension at $n$.

Choose $K=\lceil C T/L\rceil$ for a sufficiently large absolute $C$, and put $N=n-2K$. Then $`k_a(v)\le K`$ throughout $N\le v\le n$ at every price in use, by (3) and small $s$. All these optimizers are nonzero.

At successive prices $`a_i=u+i\ln2`$, $i=1,2,\ldots$, find nondecreasing widths $`v_i`$ starting the search at $N$. At price $`a_i`$ begin at the previous width and advance until

~~~math
                   k_{a_i}(v_i)=k_{a_i}(v_i+1)=D_i .
~~~

Each advance decreases the codimension by at least one. Price increases cannot increase it, so at most $K$ advances occur **in total**. Once $`D_i=0`$ use the same width and zeros thereafter. This happens eventually since the full lattice costs $\ln p$. Put $`m_b=\sum_{i=1}^b D_i`$. We claim

~~~math
             m_b\ln2=\Delta_b+O(K),\qquad m_\infty\le n.             \tag{4}
~~~

Indeed $`k_{a_i}(n)\le D_i\le k_{a_i}(N)`$. Summing the slopes at right endpoints gives

~~~math
 C_{a_b}(n)-C_u(n)-K\ln2
        \le m_b\ln2\le C_{a_b}(N)-C_u(N).
~~~

By width concavity $`C_u(n)-C_u(N)\le 2K C_u(n)/n=O(sK)`$, which proves (4) using (3). For the last assertion the upper bound is at most $`\ln p-C_u(N)\le n\ln2-S+O(K)`$ and $K\ll S/L$. The same price slope bound and (3) give the first line of (2).

## The integer quotients and a single metric

For $`D_i>0`$ the optimizer $`M_i`$ at $`v_i`$ consists of all fitting multiples of a monic integer polynomial $`F_i`$ of degree $`D_i`$ with unit constant term, vanishing at $x$. Here are the details. The space and its shift gain exactly one dimension by equality of codimensions. Thus the space is spanned by consecutive shifts of one primitive polynomial by the [consecutive dimension argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Both end positions are active, since otherwise shifting the space within the interval gives another optimizer, contrary to uniqueness. The index in the ambient integer saturation divides $p$ and is less than $p$ since $`\ln\det M_i\le \ln p-a_iD_i`$. Gauss's lemma gives the integer span. Containment of the ordinary optimizer gives divisibility into its gcd, so the assertions about the endpoints and the marked factors follow. Also $`F_{i+1}\mid F_i`$ whenever both occur by inclusion of the optimizers.

Write $`M_i'`$ for the fitting multiples of $`F_i`$ in the common $N$ positions. Use the weight vector $w^{(i)}$ attaining the infimum for $`M_i`$. These are the [Lewis weights](../2026-12-23/one-metric-for-all-alphabets-and-all-images.md#the-common-metric) of the columns of the orthogonal projection off $`M_i`$, all nonzero since no monomial belongs to its span. They sum to $`D_i`$ and satisfy

~~~math
  (w_j^{(i)})^2=\max_{0\ne f\perp M_i}
                 \frac{|f_j|^2}{\sum_l |f_l|^2/w_l^{(i)}}.
~~~

In fact with $E$ an orthonormal row matrix for the perpendicular space, the right side is the $`j`$th diagonal of $E^{\mathsf T}(E\mathop{\rm diag}(1/w^{(i)})E^{\mathsf T})^{-1}E$, giving the identity by Lewis normalization.

When $`D_1>0`$, put $w=w^{(1)}$ restricted to the first $N$ positions. We use $`\|z\|_w^2=\sum_j w_j z_j^2`$. At every positive stage $`w_j^{(i)}\le w_j`$ on these positions. Indeed restriction to the first $`v_1`$ sites sends $`M_i^\perp`$ into $`M_1^\perp`$. With $`c=\max_{j<v_1}w_j^{(i)}/w_j^{(1)}`$, dropping later sites in the denominator gives $`(w_j^{(i)})^2\le c(w_j^{(1)})^2`$ for $`j<v_1`$ (a zero restriction has zero numerator). Thus $c^2\le c$.

In the $w$ metric, project $`\Lambda_N`$ off $`M_i'`$. Every rank-$`h`$ sublattice of this projection has covolume at least

~~~math
                              e^{a_i h}.                              \tag{5}
~~~

First work at width $`v_i`$ with weights $w^{(i)}$. Lift a basis of a projected sublattice and adjoin it to $`M_i`$. Testing the old weights bounds the increase in $\mathcal H$ above by the log projected covolume, by Gram orthogonalization. Optimality bounds it below by $`a_i h`$. For vectors on the first $N$ sites distance to the span of $`M_i'`$ in $w$ dominates distance to the span of $`M_i`$ in $w^{(i)}$ by inclusion and weight domination. The latter distance vanishes exactly on the span of $`M_i'`$ there, by polynomial division. The quadratic form comparison thus gives (5) by Gram determinants.

## Placing the blocks and decoding

Take the lexicographically first representative of each distinct binary sum and sample uniformly over the sums. On any subset of the sites, the restricted representative is again lexicographically first for its own partial sum. Otherwise replacing just those bits would improve the whole representative. Thus on every subset the entropy of the restricted bits equals the entropy of their sum. Let $`c_j`$ be the entropy of bit $j$ conditional on all preceding bits in the original order. Then $`\sum_j c_j=S`$, and deleting any set $I$ of positions leaves log count at least $`S-\sum_{j\in I}c_j`$ by the chain rule and conditioning. Start the cyclic order just after a maximum of the partial sums of $`c_j-s`$. Every prefix of length $l$ now costs at most $sl$ on deletion. Place the blocks consecutively in this order.

For given $b,r$ put $`l=\min(r,m_b)`$. Discard the positions $N,\ldots,n-1$ by setting their bits to zero. Also discard the modified bits of a block straddling the cyclic cut, if present. This loses at most $3K$ positions. On the remaining unmodified sites take one representative $`z_0`$ per distinct sum. There are at least $\exp(S-sl-3K\ln2)$ choices. In each retained part of block $i$ choose a binary vector $`\xi_i`$ freely. Its sites are consecutive and number at most $`D_i`$. At least $l-3K$ bits are free in total.

If $l>0$, let $m$ be the last stage used, including a possibly truncated block. Work in $N$ coordinates, with zero padding, and put

~~~math
 z_i=2z_{i-1}+\xi_i,\qquad
 z=2^{-m}z_m=z_0+\sum_{i=1}^m 2^{-i}\xi_i .
~~~

Thus every coordinate of the normalized vector $z$ lies in $[0,1]$ by disjointness. It suffices to count readings of $`z_m`$ since multiplying by $2^m$ is invertible. We prove that each such reading has at most $\exp(O(K))$ representations in this construction, **independently of $m$**.

Use $`M_{m+1}'=\Lambda_N`$ and let $`E_i`$ be the $w$-orthogonal complement of the span of $`M_i'`$ inside the span of $`M_{i+1}'`$. These spaces are mutually orthogonal, with dimensions $`h_i`$ summing to $`D_1`$. Denote their orthogonal projections by $`\pi_i`$.

Start with one scalar reading, so $`z_m`$ is specified modulo $`M_{m+1}'`$. At step $i$ descending from $m$ to $1$, a node knows $`z_i`$ modulo $`M_{i+1}'`$ and all later $`\xi_j`$. Its children are the possible classes of $`z_i`$ modulo $`M_i'`$. Each child determines $`\xi_i`$ by reduction modulo two in the free quotient $`\mathbb Z[Y]/(F_i)`$. Indeed any consecutive $`D_i`$ powers form an integral basis since $`F_i`$ is monic with unit constant term. Subtracting and dividing by two in this quotient now gives $`z_{i-1}`$ modulo $`M_i'`$. At the end the class of $`z_0`$ determines its scalar reading, hence its chosen representative.

At this node the values $`\pi_i z`$ are fixed and distinct for the different children, since
$`z=2^{-i}z_i+\sum_{j>i}2^{-j}\xi_j`$ and $`M_i'`$ is saturated in $\mathbb Z^N$. They lie in one translate of $`2^{-i}\pi_i M_{i+1}'`$. All sublattice covolumes of this lattice are at least one by (5), since projection of $`M_{i+1}'`$ off $`M_i'`$ is precisely $`\pi_i M_{i+1}'`$ and $`2^{-i}e^{a_i}\ge1`$.

Consequently the sum over children of $`\exp(-\|\pi_i z\|_w^2/2)`$ is at most $`\exp(O(h_i))`$ by the [Gaussian bound of Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19) and the centered maximum by Poisson summation. The same bound is one in dimension zero. Multiplying down the tree bounds the sum of path weights by $`\exp(O(D_1))`$. Each path has weight at least $`\exp(-D_1/2)`$ since

~~~math
            \sum_i\|\pi_i z\|_w^2\le\|z\|_w^2\le\sum_j w_j\le D_1 .
~~~

This proves the claimed multiplicity bound. Therefore $`W_{b,r}\ge S+l\ln2-sl-O(K)`$, also true when $l=0$. Together with (4) this proves (1).

## Bounding the gain below by losses at binary cuts

If $`\Delta_B>2P`$ the second inequality in (2) is immediate for large $n$. Otherwise $`\Delta_B\le2S`$. The optimizer at width $`v_B`$ cannot have full rank, since then $`C_{a_B}(n)=\ln p`$ by width monotonicity, contradicting (3) for small $s$. By (4) and decreasing block lengths,

~~~math
                   D_B B\ln2\le m_B\ln2\le\Delta_B+O(K).
~~~

Take a marked irreducible factor $Q$ of $`F_B`$ of degree $d$ and log Mahler measure $H$, with root $\alpha$. The ordinary lift at $`v_B`$ gives a nontorsion unit with $`H\le S_{v_B}/v_B\le2s`$. In particular $dJ=O(S)$. All binary counts through length $2n$ agree at $\alpha$ and at $x$. Indeed the absolute norm of any nonzero difference at $\alpha$ is at most $`\exp(2nH+d\ln(2n))<p`$, so it cannot vanish on reduction. The other direction follows by polynomial division.

The [preservation inequality (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) gives $`S_{v+w}\ge S_v+wH-d\ln64`$ and $`S_w-wH\le S-nH+d\ln64`$. Hence

~~~math
 \begin{aligned}
 P&\le S-nH+2d\ln64
  \\ &\le \tfrac12 dJ+\tfrac12\ln\binom nd+O(d)
   \le dJ-\tfrac12d\ln d+O(d).
 \end{aligned} \tag{6}
~~~

For the middle bound use the [power basis packing argument](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#comparing-consecutive-lengths). The power matrix has row volume at most $n^{d/2}\exp(nH)$ by evaluation at all conjugates and Hadamard, since the absolute Vandermonde determinant is at least one. Cauchy–Binet times the packing factor $2^d$ gives the indicated bound.

Now $d\gg P/J$, so $\ln d\ge\ln P-\ln J-O(1)$. Also $`dJ\le(1+O(1/J))(\Delta_B+O(T/L))`$. Substitution into (6) proves (2) using $T\le P$.

## Rare changes of multiplier give small fibers

The same construction has a consequence for **every** eligible multiplier of small rate. Start $`y_0=1`$ and at each step take

~~~math
             y_{i+1}=x y_i\qquad\text{or}\qquad y_{i+1}=(x/2)y_i .
~~~

There exists a choice of steps for which the exceptional steps using $x/2$ are separated by at least

~~~math
                \exp\left((12^{-1/3}-o(1))s^{-1/3} L\right)
                   \qquad(s\to0)                                    \tag{7}
~~~

positions. The successive gaps can be taken nonincreasing. For independent fair bits $`\epsilon_i`$, this path satisfies

~~~math
 \boxed{\displaystyle
      -\ln\max_z\Pr\left(\sum_{i=0}^{n-1}\epsilon_i y_i=z\right)
                    \ge n\ln2-S-O(T/L).}                            \tag{8}
~~~

Indeed $`m_\infty\ln2=\ln p-S+O(K)`$ by (4) since a sufficiently large alphabet covers the field. In particular $`m_\infty\le N`$ for small $s$. Start at zero, place the full blocks there without wrapping, and use $`y_j=2^{1-i}x^j`$ on block $i$. After the last block keep taking ordinary steps. For the first $`m_\infty`$ bits, use the decoding proof with $`z_0=0`$ and every bit in the blocks free. The factor two in the weights is an invertible overall scaling on this prefix. Every fiber has size at most $\exp(O(K))$. Even on an arbitrary subset of this prefix the same bound holds by fixing the other bits. Adding the independent remaining bits does not increase the peak probability. Since $`0<n\ln2-\ln p<\ln2`$, this proves (8).

At each positive stage a marked factor gives a nontorsion unit of degree $`d_i\le D_i`$ and log measure at most $`S_{v_i}/v_i\le(1+o(1))s`$. Applying the [degree estimate (1)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and dropping the nonnegative log discriminant gives $`\ln d_i\ge(12^{-1/3}-o(1))s^{-1/3}L`$. The gaps are the intervening block lengths, giving (7).

For example, as $s\to0$, changing the multiplier on at most $n\exp(-c s^{-1/3}L)$ steps, for any fixed $`0<c<12^{-1/3}`$, suffices for $2^{n-o(n)}$ distinct binary sums. This result treats a modified path. The rate $s$ in the statement refers to the original powers.

## Equally spaced changes at a retained minimum

In the [retained regime](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#the-bounds) at $n=2^j$, $s\to0$, there is an exact version. Let $d$ be the degree of the lift of a binary winner and $H$ its log measure. Then $H\sim s$ and $dJ=o(S)$ by the [estimates at a binary winner](the-affine-and-digit-counts-at-every-slow-multiplier.md#a-test-at-a-binary-winner). Take the periodic schedule

~~~math
                     y_i=2^{-\lfloor i/d\rfloor}x^i.
~~~

The first $v$ positions have **all $2^v$ sums distinct** whenever $v\le n$ and

~~~math
                   v(\ln2+H)+dJ<\ln p .                             \tag{9}
~~~

In particular this includes a length $v=n-(1+o(1))S/\ln2$. Clear denominators by $2^{\lfloor(v-1)/d\rfloor}$. Any difference polynomial nonzero at the unit has absolute norm at most $`\exp(vH+dJ+v\ln2)<p`$. At the unit, successive reduction modulo two distinguishes each block of $d$ bits, including a final partial block, exactly as in the decoding proof. Thus the original reduction is injective. The asserted length follows by taking the largest integer allowed by (9).

## A fixed block size forced by failure

There is also a consequence with all block sizes prescribed before looking at the multiplier. Put $h=\ln J$ and take

~~~math
        D=\left\lfloor\frac{27}2\,\frac{n h^3}{J^5}\right\rfloor,
                     \qquad r=B D .
~~~

Take $B$ consecutive blocks of exactly $D$ positions starting at a uniformly random cyclic position. On block $i$ use weight $2^{-i}$, and use weight one elsewhere. Write $W$ for the log number of binary readings.

**If uniform exponential growth fails**, there are arbitrarily large lengths $n$ at which every binary winner satisfies

~~~math
                \mathbb E(W-S)=(1-o(1))r\ln2.                        \tag{10}
~~~

The same holds uniformly within the [near-minimum tolerance at those lengths](../2026-12-23/the-local-growth-profile-at-minima-of-ordinary-subset-sums.md#a-finite-choice-of-lengths-and-inputs). In particular a fixed fractional saving in this *upper* bound at one winner per sufficiently large length would suffice to prove uniform exponential growth.

Here is the degree input to (10). Along the selected lengths in the [local growth profile](../2026-12-23/the-local-growth-profile-at-minima-of-ordinary-subset-sums.md#lengths-that-control-both-directions), the lifted unit has $d\ge(1-o(1))D$, $dJ=o(n)$, $H=o(1)$. In detail, when the lower limit $c$ of the minimum rate divided by $(h/J)^3$ is finite, the proof there gives $d\ge(6c-o(1))nh^3/J^5$ with $c\ge9/4$. In the [case of an infinite lower limit](../2026-12-23/the-local-growth-profile-at-minima-of-ordinary-subset-sums.md#arbitrarily-slow-decay), either the excess $X=S-nH$ satisfies $X\gg S/J$ with $S/(nh^3/J^3)\to\infty$, or the minimum rate is $J^{-o(1)}$ and one has $dJ\gg n/(\sqrt J h)$ or $X\gg S/(J^{3/2}\sqrt h)$. In every case with infinite lower limit, $X\le d(J+O(1))$ gives $d/D\to\infty$.

After scaling by $2^B$, even differences of weighted readings lift since $nH+2dJ=o(n)$. Take one binary representative for each sum on the complement. In each block use just $\min(d,D)$ consecutive bits, omitting a block crossing the cut at zero if necessary. The same successive reduction modulo two now distinguishes every choice at the unit with no Gaussian loss. The expected log loss on deleting the whole interval from the binary word is at most $sr$ by the conditional entropies above. Therefore $\mathbb E(W-S)\ge (B-1)\min(d,D)\ln2-sr$, proving (10).

## A sufficient increase

At $n=2^j$ let $`s_j`$ be the minimum binary rate $S/n$ over the eligible inputs. Retain $j$ if $`i^3s_i\ge j^3s_j`$ whenever $`j<i\le2j`$. At a binary winner define

~~~math
           g=S s_j^{1/3}/\sqrt{\ln(1/s_j)},\qquad
           r=\left\lceil g/\ln2\right\rceil .
~~~

For uniform exponential growth it suffices to show that at every sufficiently late retained index with sufficiently small $`s_j`$, **one** winner permits an increase at least $g/2$ by changing weights on at most $r$ consecutive positions in cyclic order to powers $2^{-i}$ with $1\le i\le j$. Indeed the scaled word lies inside $nA$, whereas under failure there would be arbitrarily late such indices with $`s_j\to0`$ and $`\Delta\ll S s_j^{1/3}/\ln(1/s_j)=o(g)`$ at every winner by the [bound at a binary winner](the-affine-and-digit-counts-at-every-slow-multiplier.md#a-test-at-a-binary-winner).

The proved lower bound (2) uses losses at cuts of the original word. It does not yet force those losses to reach the required size.
