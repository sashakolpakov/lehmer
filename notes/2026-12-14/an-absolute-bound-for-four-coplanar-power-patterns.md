# An absolute bound for four coplanar power patterns

Let $\alpha$ be a nontorsion reciprocal algebraic number with at least four distinct conjugacy classes modulo roots of unity. Two conjugates belong to the same class when their quotient is a root of unity. Count an exponent pattern once, after subtracting its smallest exponent.

**The number of patterns of four distinct powers of $\alpha$ contained in a rational affine plane is at most**

```math
                  C_4=\big(24^{24}\exp(48\cdot138^{69})\big)^5.          \tag{1}
```

This constant is independent of the degree, the height, and the affine plane. The number of translates of any one pattern in an interval of $a$ exponents is at most $a$. Thus at the finite primes specified below one can retain an absolute positive fraction of any set of positions and meet every short dilated interval in at most three positions. Formula (1) bounds the number of patterns. The largest gap in a pattern is a different quantity, for which an effective fixed-source bound is known in the Salem case. [Effective recognition at a fixed Salem number](a-degree-cutoff-from-the-gaps-between-four-coplanar-powers.md#computing-every-coplanar-shape-at-a-fixed-salem-number)

## Five determinants and a uniform number of cosets

Choose conjugates $a,a^{-1},b,b^{-1}$ in distinct torsion classes. This is possible because inversion has no fixed nontorsion class. For an exponent vector $r=(r_1,r_2,r_3)$ put $r_0=0$ and take the four columns indexed by these exponents, with entries $\gamma^{r_i}$ at rows $\gamma=1,a,a^{-1},b,b^{-1}$. The constant row records the sum of the coefficients of the affine relation. A coplanar pattern makes all five four-row determinants vanish.

One determinant is a sum of 24 signed characters of $\mathbb Z^3$. At any zero, partition the terms into minimal vanishing subsums. There are at most $24^{24}$ partitions and at most 12 blocks in each. For a block of size $h$, divide through by one term. The tuple of its $h-1$ remaining character ratios belongs to the image of $\mathbb Z^3$ in the product multiplicative group, of rank at most three. The fixed signs enter as coefficients. By minimality this is a nondegenerate unit equation. Evertse, Schlickewei and Schmidt bound the number of such tuples by $\exp((6(h-1))^{3(h-1)}(3+1))\le\exp(4\cdot138^{69})$. A prescribed tuple has a preimage that is empty or a coset of the kernel. Intersections of cosets are empty or cosets. Taking the partitions and then all five determinants gives at most $C_4$ joint cosets. This argument permits coincident characters. [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://annals.math.princeton.edu/2002/155-3/p04)

## Every coset containing four distinct sites is a point

Suppose such a coset contains a point $r$ with distinct $r_i$ and a line $r+kv$ for $k\in\mathbb Z$, where $v\ne0$ and $v_0=0$. The entries on a row are now $\gamma^{r_i}(\gamma^{v_i})^k$. The finitely generated multiplicative group of the row bases, modulo its torsion, is free abelian. Choose an additive real linear functional on this group taking distinct values on the five row classes. Such functionals exist by excluding finitely many hyperplanes. Relabeling and inverting $a,b$ orders the weights as $-B<-A<0<A<B$.

Choose four rows and order the columns by increasing $v_i$. In the determinant expansion along the line, a permutation $\pi$ produces the exponential base $\prod_i\gamma_{\pi(i)}^{v_i}$. By the rearrangement inequality its weight is maximal precisely when the row assignments are increasing between unequal column slopes. Permutations inside an equal-slope block yield the same actual base. The coefficient of the maximal base is therefore, up to sign, the product of the offset determinants $\det(\gamma^{r_i})$ on the successive blocks. Every other base has strictly smaller weight.

The slopes are not all equal since $v_0=0$ and $v\ne0$. For blocks of size one or two any four rows work. The two-row determinant is nonzero because its exponents are distinct and the two row bases have nontorsion quotient. If three slopes agree, use the rows $a^{-1},1,a$ on this block and the row of weight $B$ or $-B$ on the remaining singleton, according to the order of its slope. Multiplying the three columns of the block by the respective $a^{r_i}$ gives a Vandermonde in distinct $a^{r_i}$.

Thus one of the five determinants has a nonzero coefficient on its maximal base. Distinct exponential bases give linearly independent sequences on the integers by the Vandermonde determinant. This contradicts vanishing all along the line. Every positive-rank subgroup of $\mathbb Z^3$ contains a nonzero direction, so only singleton cosets contribute patterns. This proves (1).

## A positive-density mask with at most three interval visits

Use a reciprocal algebraic unit as above. For $X<p\le2X$ write $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$ and let $x$ be any scalar reduction of $\alpha$. Fix $0<\theta<2/3$ and set $L(p)=\lfloor p^\theta\rfloor$, or use the longer interval length

```math
 L(p)=\left\lfloor\frac{p^{2/3}}
 {(\log p)^{2/3}(\log\log p)^{2+\varepsilon}}\right\rfloor,
 \qquad \varepsilon>0.
```

Outside $o_\alpha(X/\log X)$ primes in the dyad, *every* quartet of sites of $1,x,\ldots,x^{a-1}$ in a translate of a nonzero multiple of $[0,L(p)-1]$ is the reduction of a natively coplanar quartet. Indeed, three independent native differences from one anchor would give a nonzero integer norm divisible by $p$, from a combination of the differences with coefficients $O(\sqrt{L(p)})$. Counting those norms costs $O_\alpha((\log\log X)^3\max_{X<p\le2X} L(p)^{3/2})$ primes. The bound holds at once for all roots and intervals. Consequently the union of all such four-site subsets, over all dilated intervals, contains at most $C_4a$ members. [Simultaneous norm count](testing-binary-growth-when-every-dilated-interval-meets-at-most-four-powers.md#excluding-exceptional-primes-simultaneously-for-all-intervals)

**A restriction on the full row preserves every numerical exponent.** For a finite row, record the triple of offsets from the smallest index in each quartet that occurs in any allowed dilated interval. Test a proposed exponent $c>0$ only on those full rows for which (i) each interval contains at most four sites and (ii) at most $C_4$ distinct triples have been recorded over all intervals. This restricted test and the unrestricted full-row test have exactly the same successful exponents. To see the nontrivial direction, for each failed $c$ the cited native-rate theorem supplies one fixed reciprocal unit with at least four torsion classes and native rate strictly below $c$. At all sufficiently large widths its native subset count is below $e^{ca}$. A positive fraction of primes in each sufficiently large dyad split completely and have reductions of order at least $\lceil\log_2 p\rceil$. Outside the simultaneous norm exclusions, every quartet comes from one of the shapes in (1), and no interval contains five powers by the native affine-plane bound. These full rows still fail $c$, since reduction can only identify subset sums. This proves the assertion also at the sharp exponent. [Sharp full-row exponent and four-site cap](testing-binary-growth-when-every-dilated-interval-meets-at-most-four-powers.md#retaining-every-failed-exponent)

Let $J\subseteq[0,a-1]$ be any set of positions. Each pattern has at most $|J|$ translates lying in $J$, by specifying the smallest exponent. Select each position of $J$ independently with probability $q=(4C_4)^{-1/3}$, and remove one site from each surviving forbidden quartet. The expected size left is at least $|J|(q-C_4q^4)$. Hence one can retain a set of size at least

```math
                         \delta |J|,\qquad
                     \delta=\frac{3}{4(4C_4)^{1/3}},                   \tag{2}
```

that meets every allowed dilated interval in at most three sites. The forbidden quartets can also be read directly from the finite prime data.

For example, it suffices for full uniform binary positivity to prove a bound $`|\sum_{j\in I}\{0,x^j\}|\ge\exp(c|I|)`$ for a fixed $c>0$ whenever $|I|\ge\delta a$, the order of $x$ is at least $\lceil\log_2 p\rceil$, and every allowed interval meets $I$ at most three times. Indeed, failure of full uniform positivity supplies fixed reciprocal unit sources with arbitrarily small native binary rates and at least four torsion classes. A positive proportion of the primes in each sufficiently large dyad split at each fixed source and meet the required order and norm exclusions. Use (2) with all positions and a source of native rate below $c\delta$. The binary sumset of the retained positions is contained in the reduction of the full native sumset, giving the contradiction. The factor $\delta$ enters in passing from the submask to the full width. [Native-rate transfer and split primes](testing-binary-growth-when-every-dilated-interval-meets-at-most-four-powers.md#retaining-every-failed-exponent)
