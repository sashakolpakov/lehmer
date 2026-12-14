# Which balanced bridges can return after a change of cut

Let $p$ be a prime and let $x\in\mathbb F_p^\times$ have order at least $\lceil\log_2p\rceil$. Take the prefix of length $n=4\lfloor a/4\rfloor$, where $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$. Fix **any** set $S$ of $2m$ occupied sites in that prefix. Choose uniformly which $m$ sites carry a positive sign and give the others a negative sign. Write $Z$ for the resulting sum of signed powers. There are absolute $c>0$ and $m_0$ such that, uniformly over all such supports, all sufficiently large eligible primes, and all $m\ge m_0$,

```math
  \max_y\Pr(Z=y\mid S)
       \le \exp\left[-c\frac{(\ln m)^{5/4}}{(\ln\ln m)^{1/4}}\right].
```

This holds even when $2m/n$ tends to zero arbitrarily fast. For dense supports a finite translation argument below gives a stronger estimate. If the target is zero, allowing **any cyclic cut after seeing the signs** costs at most a factor of $2m$ in either estimate. Indeed a prescribed rotation sends the fixed support to another fixed support and preserves the uniform distribution of signs. All cuts in one cyclic gap between consecutive occupied sites produce scalar multiples of one another, leaving at most $2m$ distinct zero tests. Rotating just the ordered list of signs instead also allows at most $2m$ tests. These statements use ordinary nonperiodic powers. [Central shell](one-central-johnson-shell-on-the-original-prime-power-list.md) · [Complementary experiment with the order of signs fixed](the-largest-atom-for-every-order-of-signs-on-random-power-positions.md)

## Freezing a dense set of occupied positions

Let $b$ be the maximum number of prefix positions whose subset sums are all distinct. Fix such a set $B$. Double-count pairs in $B\times S$ by their difference. There is a translate $B+t$ meeting $S$ in at least $2mb/(2n-1)$ positions. The powers there remain dissociated since all weights have been multiplied by the same nonzero $x^t$. Keep

```math
       j=\min\!\left(m,\left\lceil 2mb/(2n-1)\right\rceil\right)
```

of these positions. Given the positive sites elsewhere, at most one assignment on these $j$ sites can attain any specified target since $p$ is odd. The number of possible assignments elsewhere is at most $(j+1)\binom{2m-j}{\lfloor(2m-j)/2\rfloor}$, by summing over their possible sizes. The central binomial estimates and $j\le m$ therefore give

```math
        \max_y\Pr(Z=y\mid S)\le C(j+1)2^{-j}.
```

In the central shell $2m=n/2$ one has $j\ge b/4$. The known short-prefix rank estimate gives $b\gg n(\ln\ln(3n)/\ln(3n))^3$ uniformly at sufficiently large eligible primes. It follows by taking the larger of the lift's basis and its dissociated-power bound and applying the degree estimate for the logarithmic measure. Thus the fixed-support atom and the optimized-cut return probability are at most $\exp[-c n(\ln\ln(3n)/\ln(3n))^3]$ there. An absolute exponential rate in $n$ remains open. [Short-prefix rank bound and proof](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md#a-choice-of-prefix-that-works-at-every-prime)

## A bound depending only on the number of occupied sites

When all binary sums on the prefix are distinct the atom on a prescribed support is at most $1/\binom{2m}{m}$. Otherwise at every sufficiently large eligible prime there is a nontorsion algebraic unit $\alpha$ such that all pairs of binary words with equal sums at $x$ have equal sums at $\alpha$. To recall why, take a marked irreducible monic factor of a nonzero ternary relation after removing its initial power. Resultants of this factor against all other ternary words have absolute value at most $a^{3a/2}<p$. A modular zero forces the resultant to vanish. The order hypothesis excludes cyclotomic factors of this degree. [Short-prefix lifting and the order cutoff](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md#a-choice-of-prefix-that-works-at-every-prime)

Choose $1\le k\le m$. Expose the first $m-k$ positive positions in a random ordering of the $m$ positives. The remaining $k$ positions are uniform among the $k$-subsets of the $M=m+k$ unexposed positions. To attain the prescribed signed target, their positive sum must take a single modular value because two is invertible. All its representations have the same sum at $\alpha$ by the lifting property. Denote that native value by $w$ when the fiber is nonempty.

Partition a solution of $\sum_{\nu=1}^k\alpha^{i_\nu}=w$ into minimal nonempty zero subsums and, if $w\ne0$, one residual block summing to $w$ with no vanishing subsum. Each zero block has at least three terms, since $\alpha$ is nontorsion. In each such block fix the exponent at its least labeled position in at most $M$ ways, then divide by its power and move that term to the other side. In the residual block divide by $w$. In each case there is a nondegenerate unit equation with $s$ variables in the subgroup $\langle\alpha\rangle^s$ of rank $s$. Its variables specify the ordered remaining exponents since the powers are distinct. Amoroso and Viada bound the number of solutions by $(8s)^{4s^4(2s+1)}$ for $s\ge2$. A one-variable equation gives at most one solution. [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://arxiv.org/abs/math/0409604) · [Amoroso and Viada, *Small points on subvarieties of a torus*, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27)

There are at most $(k+1)^{k+1}$ labeled partitions with a designated residual block. The sum of the fifth powers of the block sizes is at most $k^5$. Multiplying the bounds for the blocks and dividing by the number of possible $k$-subsets gives, for an absolute $C$,

```math
 \Pr(Z=y\mid S)
 \le \frac{\exp[Ck^5\ln(2k)]\,M^{\lfloor k/3\rfloor}}{\binom{M}{k}}
 \le \exp[C'k^5\ln(2k)-(k-\lfloor k/3\rfloor)\ln M].
```

The constants are uniform in the field, target, support, and exposed sites. Taking $k$ to be the integer part of a sufficiently small absolute multiple of $(\ln m/\ln\ln m)^{1/4}$ proves the stated bound.

## A sign order excluded at every placement

Suppose every ternary return on the prefix vanishes at an algebraic source with $R$ distinct positive real conjugates different from one. Split the unpadded balanced sign word into excursions of its running sum away from zero, and let $X$ count changes of sign between successive excursions. A return at any placement requires $X\ge R$. In fact its polynomial $F(T)$ is divisible by $1-T$, and the coefficients of $F(T)/(1-T)$ are the running sums repeated across the inserted gaps. Their nonzero signs change exactly $X$ times. Each of the $R$ conjugates is a positive root of the quotient, so Descartes' rule of signs gives the inequality. Applying the same observation to words of length $2j$ shows that every two distinct equal-size subsets of size $j\le R$ have distinct sums, after removing their common part. Consequently in the preceding exposure argument the last $k$ positions have at most one completion when $k\le R$, giving a fixed-support bound $1/\binom{m+k}{k}$ without an unspecified constant. [The two-positive-root obstruction at six occupied sites](../2026-12-09/where-disjoint-positive-expansions-can-occur-at-a-reciprocal-root.md)

The fraction of sign orders admitting some zero placement is at most the probability of passing this sign-change test, which equals

```math
 \Pr(X\ge R)=\prod_{j=1}^R\frac{m-j}{m+j}
             \le\exp[-R(R+1)/m]\qquad(0\le R\lt m).
```

For $R\ge m$ the fraction is zero. To count the orders, one unsigned primitive excursion has generating function $E(z)=(1-\sqrt{1-4z})/2$ in the half-length. Among $e$ excursions exactly $j$ sign changes give $2\binom{e-1}{j}$ choices of orientation. Thus the generating function for exactly $j$ switches is $2H^{j+1}$ with $H=E/(1-E)$, satisfying $H=z(1+H)^2$. Summing over $j\ge R$ gives $H^{R+1}(1+(1-4z)^{-1/2})$. By Lagrange inversion $[z^m]H^k=(k/m)\binom{2m}{m-k}$ and $[z^m]H^k/\sqrt{1-4z}=\binom{2m}{m-k}$ for $k\ge1$, the latter also following by logarithmic differentiation of $H=z(1+H)^2$. Dividing by $\binom{2m}{m}$ gives the product. Its exponential bound follows from $\ln((1-u)/(1+u))\le-2u$.

This obstruction survives arbitrary changes of the gaps. Allowing any of the sign word's $2m$ rotations multiplies the bound on the realizable fraction by at most $2m$. In particular, for a Salem source $R=2$. An unrotated Dyck word has $X=0$, and a single switch between the two types of excursion is also insufficient.

## Counting the allowable cuts of one noncrossing matching

Regard the balanced signs cyclically and record the height before each step. At a visited height $l$, let $v_l$ be the number of visits and $c_l$ the number of sign changes in the **cyclic** list of excursions from $l$. Cutting there omits just one comparison from this cyclic list. The precise number of marked cuts passing the test is therefore

```math
 \sum_l\left[(v_l-c_l)\mathbf 1_{c_l\ge R}
                  +c_l\mathbf 1_{c_l-1\ge R}\right].
```

For $R=2$ and $m\ge2$, exactly two Dyck words have no passing cut. They are the fully nested matching with signs $+^m-^m$ and the adjacent matching with signs $(+-)^m$. Indeed at each interior height there are both positive and negative excursions, so $c_l$ is even and at least two. For all cuts there to fail requires $c_l=v_l=2$. If the range has at least two levels of ascent, write $e_l$ for the number of upward traversals from $l$ to $l+1$. The number of downward traversals is the same. At every interior height $v_l=e_{l-1}+e_l$, so every crossed edge has $e_l=1$. Starting at the minimum, an early reversal would spend both traversals of an edge before visiting the maximum. The cyclic path therefore rises once to the maximum and descends once. If the entire range is one level of ascent, the signs alternate. Conversely a mountain has $v_l=c_l=2$ at each interior height, and at extrema all excursions have the same sign. The alternating word has only extrema. All other noncrossing matchings have a cut passing this necessary test. Whether a given passing cut permits a zero placement is an additional arithmetic condition.
