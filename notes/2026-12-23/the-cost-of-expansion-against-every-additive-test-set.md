# The cost of expansion against every additive test set

A change of the finite statistic gives exponentially small error in the degree comparison. The extra maximum is over subsets of the same prime cycle. The bit length can still be polynomial in the width.

## The finite maximum and minimum

Let $m$ be large, $`2\le D\le\lfloor\log_2 m\rfloor`$ and

~~~math
             n\ge m^2\lceil\log_2(2m)\rceil^4 .
~~~

Use $n$-bit primes $p$ and $`x\in\mathbb F_p^\times`$ of order in $(\sqrt p,(p-1)/2]$. Use symmetric $`C\subset\mathbb F_p`$ containing zero. Retain the following inputs from the [many starts test](many-starts-for-one-word-and-a-single-translate-intersection.md#the-bound), with $\tau=10^{-5}$,

~~~math
       2^{m-1}\le k=|C|\le 2^m,\qquad K=|C+C|/k\le 2^D+1/2,\qquad
       \max_{a_0,\ldots,a_m}\left|\bigcap_{i=0}^m x^{-i}(C-a_i)\right|
                       > k e^{-\tau m}.
~~~

The shifts are arbitrary residues. For $`A_m(x)=\sum_{j=0}^{m-1}\{0,x^j\}`$ set

~~~math
      \boxed{\displaystyle
      \lambda(C)=\max_{\varnothing\ne W\subseteq\mathbb F_p}
                  \frac{|W+x^m C+A_m(x)|}{|W+C|}.}                     \tag{1}
~~~

Taking $`W=\mathbb F_p`$ gives $\lambda(C)\ge1$. Fix $`0<\eta<\tau`$. Define $`B_\lambda(m,n,D)`$ as the minimum of $\eta$ and all values $m^{-1}\ln\lambda(C)$ from these inputs, including just $\eta$ for an empty list.

Write $`H_D`$ for the least positive log Mahler measure of an algebraic unit of degree at most $D$. Uniformly when $D\le(\ln n)/(8\ln\ln n)$,

~~~math
             \boxed{\displaystyle
      B_\lambda(m,n,D)=\min(\eta,H_D)+O(e^{-m/(4D)}).}                 \tag{2}
~~~

The lower bound holds without the extra condition on $D$. The estimate remains the same if the threshold $\tau$ for retaining inputs is replaced by any fixed value strictly between $\eta$ and $\tau$. Thus one can choose both exponentials at unit width rational, for example $e^\eta=10^6/(10^6-1)$ and a retention threshold $2\eta$. Then $`e^{-m B_\lambda}`$ is rational. Uniform positivity as $D$ increases is open.

## Lifting the maximum

By [the many starts bound (1)](many-starts-for-one-word-and-a-single-translate-intersection.md#the-bound) a retained input supplies a monic irreducible polynomial vanishing at $x$ modulo $p$ with an algebraic unit root $\alpha$ of degree $d\le D$ and log measure $`0<H\le 1/1000`$. Indeed $2^{D+1}(1-e^{-\sqrt m})>2^D+1/2$.

Take [signed subset generators](lifting-the-whole-set-and-every-affine-edge.md#a-short-list-of-generators) $`g_1,\dots,g_u`$ for $C$, with $u=O(m\ln m\ln\ln m)$. The [rank comparison](lifting-the-whole-set-and-every-affine-edge.md#comparing-ranks-over-the-two-fields) works for all tests

~~~math
                    P_0(x)+\sum_{i=1}^u P_i(x)g_i=0
~~~

of degree at most $m$ and total integer coefficient one-norm at most $e^{3m}$. In fact the log norm bound on a nonvanishing minor of size $a\le u+1$ is

~~~math
                d\ln(a!\,e^{3ma})+amH=o(\ln p).
~~~

The larger bit length allows these larger rows. The normalized nullspace argument there gives $`g_i'`$ in $\mathbb Q(\alpha)$ with all tests preserved in both directions on replacing $`(x,g_i)`$ by $`(\alpha,g_i')`$. Lift $C$ via the chosen signed sums to $C'$, and put $`T'=\alpha^m C'+A_m(\alpha)`$.

We claim that for every nonempty finite $W\subset\mathbb Q(\alpha)$,

~~~math
        |W+T'|\le(1+e^{-m/2})\,\lambda(C)\,|W+C'|.                     \tag{3}
~~~

Let $`Q_v`$ be the image of the integer coefficient box $[-v,v]^b$ on the list

~~~math
           g_i',\quad \alpha^m g_i'\ (1\le i\le u),\quad
           1,\alpha,\ldots,\alpha^{m-1},\qquad b=2u+m .
~~~

Both $C'$ and $T'$ lie in $`Q_1`$. No uniqueness of the parameters is needed. For some integer $e^m\le v\le 2e^m$,

~~~math
                  |Q_{v+2}|/|Q_v|\le1+e^{-m/2},
~~~

by telescoping over steps of two, since $`\ln|Q_{\lfloor3e^m\rfloor}|\le b\ln(6e^m+1)`$ is polynomial in $m$. All coincidences in $`Q_{v+2}`$ transfer in both directions by the tests above. In particular (3) without the error holds for $W$ contained in any translate of $`Q_{v+1}`$, by translating back and applying (1) to its image.

For arbitrary $W$ sum over translations $h\in\mathbb Q(\alpha)$, with only finitely many nonzero terms. Write $`W_h=W\cap(h+Q_v-T')`$. Then

~~~math
 \begin{aligned}
 |W+T'|\,|Q_v|
 &=\sum_h |(W+T')\cap(h+Q_v)|
 \\ &\le\sum_h |W_h+T'|
 \le\lambda(C)\sum_h |W_h+C'|
 \\ &\le\lambda(C)|W+C'|\,|Q_{v+2}|.
 \end{aligned}
~~~

The last inequality uses $`W_h+C'\subseteq h+Q_{v+2}`$. This proves (3).

Put $R=\alpha^m$. At step $i$ apply (3) after scaling by $R^i$ to replace $R^i C'$ by $`R^{i+1} C'+R^i A_m(\alpha)`$ in the sum with $`A_{im}(\alpha)`$, starting with $`A_0=\{0\}`$. Hence for every integer $q\ge1$,

~~~math
            e^{qmH}\le |A_{qm}(\alpha)|
              \le |R^q C'+A_{qm}(\alpha)|
              \le k\big((1+e^{-m/2})\lambda(C)\big)^q .
~~~

The first inequality is the [ordinary volume estimate (8)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums). Let $q$ tend to infinity. This proves the lower bound of (2).

## The lattice box against arbitrary translates

Suppose $`H_D<\eta`$. Take a minimizing unit $\alpha$ of degree $d\le D$. Use [the prime and box construction for (7)](many-starts-for-one-word-and-a-single-translate-intersection.md#matching-the-bound-at-an-exact-integer-degree). Its classical prime estimate applies in the stated range of $D$. In the lattice $\mathcal L=\mathbb Z[\alpha]$ take all points $`C_0`$ in the product of balls of radii

~~~math
             B_\sigma=S a_\sigma^m,\qquad
             a_\sigma=\max(1,|\sigma\alpha|),
~~~

one line per real embedding and one plane per complex pair, of real dimensions $`d_\sigma`$. Choose $S$ so the volume divided by the covolume is $(3/4)2^m$. In particular $S\ge e^{m/(2D)}$ eventually by the covolume lower bound $2^{-d/2}$, the unit ball volume product at most $2^d$ and $`H_D<\eta`$. As in that construction the reduction $C$ satisfies the size and doubling conditions and the zero shifts retain a fraction at least $`e^{-mH_D}(1-O(e^{-2\sqrt m}))`$, enough by the fixed margin.

Put $`T_0=\alpha^m C_0+A_m(\alpha)`$. For any finite $W\subset\mathcal L$, enclose lattice points by centered power basis cells of coordinate radii at most $`\delta=d e^{dH_D}`$. The cells of $`W+T_0`$ are contained in the union around $W$ of products of balls of radii $`b^+_\sigma=B_\sigma a_\sigma^m + m a_\sigma^m+\delta`$. The cells of $`W+C_0`$ cover the union with radii $`b^-_\sigma=B_\sigma-\delta`$, by taking the cell containing each point.

Enlarging one radius from $b^-$ to $b^+$ increases the union volume by at most $`(b^+/b^-)^{d_\sigma}`$. Indeed fix the other coordinates. The section is a union of equal balls with a fixed set of distinct centers. Partition by nearest center, ignoring ties of measure zero. Each part inside the larger balls contracts toward its center by $b^-/b^+$ into the corresponding smaller part by convexity of the Voronoi cell. Integrate over the other coordinates and repeat for each radius. The lattice cell volumes cancel, giving

~~~math
        |W+T_0|\le |W+C_0|
             \prod_\sigma (b^+_\sigma/b^-_\sigma)^{d_\sigma}
          \le |W+C_0|\, e^{mH_D}\big(1+O(e^{-m/(4D)})\big).
~~~

Here each ratio is at most $`a_\sigma^m(1+O((m+\delta)/S))`$.

Finally this inequality descends under reduction $`\pi:\mathcal L\to\mathbb F_p`$. For any nonempty test set $`U\subseteq\mathbb F_p`$ take $W$ to be its full preimage intersected with $[-N,N]^d$ in power basis coordinates. For either finite summand $`E=C_0,T_0`$ the count $`|W+E|/(2N+1)^d`$ tends to $`|U+\pi(E)|/p`$. Indeed each residue occurs with density $1/p$ by periodicity and surjectivity, and only a boundary of bounded thickness depends on the chosen translates. Letting $N$ tend to infinity proves the required upper bound simultaneously for every $U$ in (1). This completes (2).
