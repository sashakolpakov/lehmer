# How far one ordinary binary doubling lifts the digit alphabet

Let $n=\lceil\log_2 p\rceil$ at an odd prime $p$. For $x\in\mathbb F_p^\times$ let $A$ be the subset sums of $1,x,\ldots,x^{n-1}$. Put $K=|A+A|/|A|$, $D=(\log K)/n$ and $g=(\log |A|)/n$. Fix $0<\eta<1$ and assume $|A|\le p^{1-\eta}$. Set

~~~math
             c_\eta=\eta(\log 2)^2/64,\qquad w=c_\eta/D.
~~~

At every sufficiently large prime, if $D$ is sufficiently small in terms of $\eta$, there is an irreducible monic unit polynomial $P$ with $P(x)=0\pmod p$ and degree $d\le(\log p)/w$. Write $A'$ for the same binary list at a complex root of $P$. The following conclusions hold simultaneously.

- Every polynomial of degree below $n$ with coefficient vector of Euclidean norm less than $e^w$ vanishes at $x$ precisely when it is divisible by $P$ over $\mathbb Q$. Thus all equality partitions of digit words through height $J$ lift on the full window whenever $J\sqrt n<e^w$.
- Even when $e^w\le\sqrt n$, the full binary and ternary counts satisfy, for $l=1,2$,

~~~math
          0\le \frac1n\log\frac{|lA'|}{|lA|}
                \le C(1+w)e^{-2w}.                                    \tag{1}
~~~

Here $C$ is absolute. The estimate holds with no condition on $D\log n$. The previous full-window estimate from measured ordinary doubling had error $O(D^2\log(2/D))$. Another all-prime argument gives a growing exact alphabet under a restriction on $(\log K)\log\log p$. [Earlier measured-doubling estimate (5)](a-degree-and-count-bound-from-adding-the-ordinary-subset-sums-to-themselves.md#lifting-with-the-measured-doubling-constant) · [Earlier all-prime result for growing doubling](../../research/lehmer-mahler-measure/an-all-prime-inverse-for-binary-power-supports-with-growing-doubling.md)

## Choosing the slope from the binary observations

The relation lattice at width $t$ consists of the integral coefficient vectors vanishing at $x$. Choose a primitive sublattice minimizing $`\log\det-w\,\mathrm{rank}`$, breaking ties by largest rank, and take its rational span $V_t$. Its codimension is at most $b=\lfloor(\log p)/w\rfloor$. Every nonzero vector of the projected relation lattice perpendicular to $V_t$ has length greater than $e^w$. The two padding maps at either end carry $V_t$ into $V_{t+1}$. On $n\le t\le n+b+1$ the codimensions are nonincreasing because $V_t$ is nonzero. Here $b/n=O_\eta(D)$ and $n$ is sufficiently large. [Lattice filtration, covering bound and equal-codimension lemma](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

If $V_t$ had full dimension at one of these widths, the covering bound just cited would bound the largest atom of independent uniform digits from $0$ to $Q-1$ by $p^{-1}\exp(2t\sqrt{2C_0 e^w/Q})$, with $C_0$ absolute. Take $Q=2^j$ to be the least power of two above $C_\eta e^w$, choosing $C_\eta$ so this atom is at most $p^{-1+\eta/4}$. The Shannon entropy would then be at least $(1-\eta/4)\log p$.

For the upper bound at width $n$, the support of these digits is $(2^j-1)A$. Splitting each digit into its binary places gives

~~~math
          \log |(2^j-1)A|\le\log|A|+(4j-5)\log K,\qquad j\ge2.
~~~

Indeed three ordinary copies cost at most $K^3|A|$ by Plünnecke. Ruzsa's triangle inequality for appending each further scalar binary place bounds the additional factor by $|4A|/|A|\le K^4$, since $-A$ is a translate of $A$. [Binary digit-place estimate (3)](../2026-12-14/how-little-two-row-growth-forces-a-small-mahler-measure.md#an-estimate-uniform-in-the-scalar-and-the-degree)

For this fixed digit law the entropy increments decrease with width. The increment at width $i$ is the mutual information between the first digit and the sum, since conditioning on that digit leaves a scaled translate of the previous sum. Adding an independent last digit decreases this information. Thus entropy at $t\ge n$ is at most $t/n$ times the width-$`n`$ entropy. Now $j=w/\log2+O_\eta(1)$ and $4jD\le \eta\log2/16+O_\eta(D)$. As $D$ decreases and $n$ grows, $t/n\le1+O_\eta(D)+1/n$ and $(\log p)/n\to\log2$. Therefore the entropy is at most $(1-\eta/2)\log p$, contradicting full dimension.

Some two successive positive codimensions consequently agree. At such a pair the smaller space consists of the fitting multiples of a primitive integral polynomial vanishing at $x$, of degree at most $b$. In each width-$`n`$ modular fiber, after zero padding, binary or ternary words project into a translate of the high lattice inside a ball of radius at most $\sqrt n$. The Gaussian-mass bound of the filtration gives at most $\exp(Cn(1+w)e^{-2w})$ distinct projections. In the binary case some fiber has size at least $2^n/|A|\ge p^\eta$, so two distinct binary words have equal projection for $D$ sufficiently small. Their signed difference is a multiple of the primitive polynomial and has leading and lowest nonzero coefficients of magnitude one. Choosing any irreducible factor of the primitive polynomial marked at $x$ gives the required monic unit polynomial $P$. Equal projections imply equal native endpoints, while reduction of native endpoints recovers modular endpoints. This proves (1). Every modular relation with norm less than $e^w$ has zero projection and is consequently divisible by $P$. Conversely a multiple of the monic $P$ in $\mathbb Z[T]$ vanishes at $x$ by Gauss's lemma.

The ordinary doubling itself gives a sharper dimension bound. Put $E=C(1+w)e^{-2w}$. The binary-block deletion inequality gives

~~~math
 d\log\left(1+\exp\left[-\frac{g+E}{1-d/n}\right]\right)
                            \le n(D+E).
~~~

Indeed put $k=\lfloor n/d\rfloor$. Among $k$ disjoint blocks of $d$ consecutive native powers, one can delete a block leaving a support of size at least $|A'|^{1-1/k}$. That block gives a binary cube in an integral basis. Applying the discrete Brunn–Minkowski inequality with the reserved cube yields $|2A'|^{1/d}\ge |A'|^{1/d}+|A'|^{(1-1/k)/d}$. Now use $dk>n-d$ and (1). In particular on every sequence with $g\to0$, $D\le g$ implies $d/n\to0$ and $E=o(D)$. Hence $d\le(1+o(1))\log_2 K$ throughout this range, including when the binary and ternary partitions need not lift exactly. [Deletion and cube inequalities](../2026-12-12/what-one-ordinary-doubling-reveals-about-the-rank-of-local-binary-returns.md#reserving-a-cube-while-keeping-the-other-endpoints)

## Recovering the degree at a prime

Suppose, along a sequence under the hypotheses above, that

~~~math
                    \log K=o\big((n/\log n)^{2/3}\big).
~~~

Choose the integer $q=\lfloor e^w/(4\sqrt n)\rfloor$. Eventually $q\ge1$, and ordinary sumsets in the prime field give

~~~math
      d=\mathop{\mathrm{round}}\left(\log_2\frac{|2qA|}{|qA|}\right),
      \qquad
      \log M(P)=\frac{\log|qA|-d\log q}{n}
                         +O_\eta\left(\frac{d\log(2n)}n\right).          \tag{2}
~~~

The same $P$ is the unique monic modular relation of least degree among those of degree below $n$ and coefficient height at most $2q$. In particular (2) permits recovery when the initial observation is small **ordinary binary doubling**. The earlier rounding test required bounds on the size and doubling of $nA$ as inputs. Neither test presupposes the degree. [Rounding with a prescribed larger alphabet, (7) and (8)](a-degree-and-count-bound-from-adding-the-ordinary-subset-sums-to-themselves.md#recovering-the-exact-degree-from-two-larger-sumsets-at-one-prime)

Indeed $d=O_\eta(\log K)$. Write $H=\log M(P)$. By (1), $\log|A'|/n\le(1-\eta/2)\log2$ for $D$ sufficiently small. The native binary theta bound tends to $\log2$ as $H$ tends to infinity, so $H\le C_\eta$. Mignotte's coefficient bound for irreducible polynomials now gives $`\log(2+\|P\|_1)=O_\eta(\sqrt d\log(2d))`$, also for bounded $d$. The assumption on $\log K$ gives

~~~math
      \log n+\sqrt d\log(2d)=o(w),\qquad
                      d(1+\|P\|_1)/q=o(1).
~~~

In fact $(\log K)^{3/2}\log n=o(n)$, whereas $w=c_\eta n/\log K$. Thus $P$ itself lies in the protected box. Every other modular relation in the box is divisible by it, proving the uniqueness claim. [Native binary theta bound](../../research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md) · [Mignotte's estimate as stated by Amoroso and Mignotte, page 2](https://iris.unito.it/retrieve/d319db0a-3c6d-4f6d-ab8e-9ab54916190b/inequa.pdf#page=2)

Let $Z$ be the real zonotope of the power columns in the integral power basis, and $V$ its Euclidean volume. The exact partitions through height $2q$ allow the finite-field counts to be used in the native rounding bound. For $j=q,2q$ this bound places $|jA|$ between $`(j-2\lceil\|P\|_1/2\rceil-1)^d V`$ and $(j+1)^d V$. It follows that $\log |jA|=d\log j+\log V+o(1)$, proving the rounding formula. The companion Gram determinant estimate gives $\log V=nH+O_\eta(d\log(2n))$, proving the second formula. If $\mathrm{ord}_p(x)\ge n$ in this range, then $P$ is noncyclotomic. Otherwise its conductor $r$ is at least $n$ and $d=\varphi(r)\gg r^{3/4}$, contradicting $d=o(n^{2/3})$. The elementary totient estimate follows by treating $2,3$ separately and using $1-1/l\ge l^{-1/4}$ at primes $l\ge5$. [Integral zonotope and Gram estimates](a-degree-and-count-bound-from-adding-the-ordinary-subset-sums-to-themselves.md#recovering-the-exact-degree-from-two-larger-sumsets-at-one-prime)

For an elementary instance at $x=1$, use $p=2^{2203}-1$, $\eta=1/2$ and $n=2203$. Here $|A|=2204$, $|2A|=4407$ and the stated choice gives $q=811$. The two larger counts are $811n+1$ and $1622n+1$, so (2) rounds to degree one. This example checks the alphabet normalization, including the ceiling in $n$.

The bound (1) applies across the full small-$`D`$ range. Formula (2) additionally imposes the displayed growth condition on $K$ and computes the degree through two enlarged sumsets. The resulting degrees can still increase without bound.
