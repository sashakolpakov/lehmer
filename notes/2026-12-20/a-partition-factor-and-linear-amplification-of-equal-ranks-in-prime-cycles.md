# A partition factor and linear amplification of equal ranks in prime cycles

The two limits here use the same matrices. The first takes the prime size to infinity at fixed degree and yields a generating function with integer coefficients. The second allows the degree to grow linearly with the bit length. In particular, an estimate on the **number** of exceptional multipliers would suffice, even if it allowed exceptions at every prime.

## Finite counts and the alternative

Fix an integer $L\ge68$. At an odd prime $p$ set $n=\lceil\log_2p\rceil$, $m=Ln$. For each $x$ of multiplicative order at least $m$ modulo $p$ form the matrix with $2m-1$ columns whose rows are the coefficient lists, padded with zeros, of

~~~math
              T^i W(T),\quad 0\le i\lt m,\qquad
              W(T)=\sum_{j\lt m} w_j T^j,\qquad
              w_j\in\{-6,\ldots,6\},\quad W(x)=0\bmod p .
~~~

Use column nullities over $\mathbb Q$ and $\mathbb F_p$. Let $C_p(k)$ count multipliers where the two nullities are both $k$. The modular nullity is positive by the column of powers. Put

~~~math
   C_p=\sum_{k\ge1}C_p(k),\qquad
   Z_p(z)=\prod_{k\ge1}(1-z^k)^{-C_p(k)},\qquad
   b_L(k)=\lim_{n\to\infty}\mathop{\mathrm{avg}}_{p} C_p(k).
~~~

The average gives equal weight to the primes of bit length $n$. We also use the limiting product

~~~math
                Z_L(z)=\prod_{k\ge1}(1-z^k)^{-b_L(k)}
                       =\sum_{j\ge0}a_L(j)z^j .
~~~

**Theorem.** The limits $b_L(k)$ exist and are nonnegative integers. The product converges on $|z|<1$. There are two possibilities.

* All $C_p$ are zero. Both products are identically one.
* Some $C_p$ is positive. There is an integer $d\ge1$ such that $Z_L$ has the factor $\prod_{j\ge1}(1-z^{dj})^{-1}$ with a cofactor having nonnegative integer coefficients and constant term one. The unit circle is a natural boundary of $Z_L$. Moreover

~~~math
 \begin{aligned}
     \liminf_{t\downarrow0}t\ln Z_L(e^{-t})&\ge\frac{\pi^2}{6d},
     \\ \liminf_{s\to\infty}\frac{\ln\sum_{j=0}^s a_L(j)}{\sqrt s}
                                 &\ge(\ln2)\sqrt{2/d}.
 \end{aligned}                                                        \tag{1}
~~~

In the second case there are constants $\epsilon,\delta>0$ such that at every sufficiently large bit length a proportion at least $\delta$ of the primes satisfy

~~~math
      \boxed{\displaystyle
        \#\{k:\epsilon n\le k\le n,\ C_p(k)>0\}\ge\epsilon n.}          \tag{2}
~~~

In fact, for any prescribed sequence $t_n\to\infty$ with $t_n\le n$, (2) holds with $t_n$ in place of $n$ inside the box. The constants can stay fixed. For example,

~~~math
       \liminf_{n\to\infty}\frac1{t_n}
             \mathop{\mathrm{avg}}_{p}\ln Z_p(e^{-1/t_n})>0 .             \tag{3}
~~~

This simultaneous assertion needs its own argument. Fixed-degree convergence alone gives no uniformity as $t_n$ increases.

The first case is equivalent to every nontorsion algebraic unit having Mahler measure at least $2^{1/L}$. Thus it suffices to prove, for one fixed $L$, any of the following.

* The limiting product continues holomorphically through any one point of the unit circle.
* Either lower limit in (1), or the one in (3) for a single permitted sequence, is zero.
* Along an unbounded sequence of bit lengths, $C_p/n$ tends to zero in probability over the primes of those lengths.

There is a weaker sufficient sparsity condition that allows any number of multipliers at each occupied nullity. Define the rational coefficient

~~~math
       u_n=\frac1n\mathop{\mathrm{avg}}_p
                 \#\{k:1\le k\le n,\ C_p(k)>0\},\qquad n\ge2 .
~~~

It lies in $[0,1]$. The first case is equivalent to **either** of the conditions

~~~math
       \boxed{\displaystyle
          \liminf_{n\to\infty}u_n=0,\qquad
          \liminf_{z\uparrow1}(1-z)\sum_{n\ge2}u_n z^n=0 .}
~~~

Indeed in the second case (2) gives $u_n\ge\epsilon\delta$ for every sufficiently large $n$, and the geometric tail gives the same lower bound on the Abel lower limit. This uses the propagation across bit lengths in (2). A zero lower limit along a sparse sequence of coefficients does not imply a zero Abel lower limit for general bounded nonnegative sequences.

These tests remain open. The partition factor alone does not prove modularity of the whole product.

## Recovering the product

By the [rank theorem and its fixed-nullity assertion](reading-the-first-divergent-moment-by-comparing-two-ranks.md#the-matrix-and-the-result), $b_L(k)$ counts the monic irreducible nontorsion unit polynomials of degree $k$ and log Mahler measure below $(\ln2)/L$. Each contributes mean one via the prime ideal theorem. A single finite equality forces such a polynomial, and any one of the polynomials gives equalities at every sufficiently large bit length.

The [count by degree and measure](a-linear-height-bound-for-the-logarithm-of-the-polynomial-count.md) gives $\sum_{k\le D}k b_L(k)\le\exp(O(D/\ln(2D)))$. This proves local uniform convergence of the logarithm on the open disk. The product has integer coefficients by finite multiplication at each degree. Its coefficient of degree $j$ counts monic integer polynomials of degree $j$ all of whose irreducible factors belong to this list, allowing repetitions. The cutoff is imposed on each factor separately.

There is also convergence directly from the finite experiments. For every fixed $0<z<1$,

~~~math
               \mathop{\mathrm{avg}}_p\ln Z_p(z)\longrightarrow\ln Z_L(z).
                                                                         \tag{4}
~~~

Indeed the [individual inverse (3)](reading-the-first-divergent-moment-by-comparing-two-ranks.md#from-equal-ranks-to-a-polynomial-at-the-prime) puts every counted multiplier of common nullity at most $D$ among roots of the above polynomials of degree at most $D$, at every prime. Thus $\sum_{k\le D}C_p(k)\le\sum_{k\le D}k b_L(k)$, giving a summable majorant for the logarithm at fixed $z$. This proves (4) by dominated convergence.

## The eta factor and the coefficient bound

Suppose the list is nonempty. Let $d$ be its least degree and choose a nontorsion unit $\beta$ minimizing log measure through degree $d$. Write $P$ for its minimal polynomial and $h=\ln M(P)<(\ln2)/L$. Its degree is $d$. By the [radical degree argument](many-multipliers-attaining-the-doubling-bound.md#a-unit-with-all-radical-degrees), $P(T^j)$ is irreducible for **every** $j\ge1$. For clarity, the class of $\beta$ modulo torsion in the unit group of its field must be primitive, since a proper power up to torsion gives smaller measure through the same degree. For a $`j`$th root of $\beta$, taking the relative norm in the extension of degree $f$ makes $\beta^f$ a $`j`$th power, hence $j\mid f\le j$. Each composition has the same measure. Thus $b_L(dj)\ge1$, giving the asserted factor.

At $z=e^{-t}$ the factor is $e^{-dt/24}/\eta(idt/(2\pi))$ by the [Dedekind eta product](https://www.lmfdb.org/knowledge/show/mf.gl2.history.infinite). By the [inversion formula](https://arxiv.org/abs/2302.03280), it equals

~~~math
       \sqrt{\frac{dt}{2\pi}}\,
         \exp\left(\frac{\pi^2}{6dt}-\frac{dt}{24}\right)
                     \left(1+O(e^{-4\pi^2/(dt)})\right).
~~~

This gives the first inequality of (1). The series has radius one and grows faster than any pole along the radius to one. Thus it is not rational, and the [Pólya–Carlson theorem](https://arxiv.org/abs/2312.00428) gives the natural boundary.

For the second inequality of (1), take the largest $a$ with $da(a+1)/2\le s$. Every subset of $d,2d,\ldots,ad$ contributes a partition counted in the sum, giving at least $2^a$. This coefficient bound uses only positivity and gives a direct converse test without a regularity assumption on the coefficients.

## Recovering many nullities at the same prime

We keep $\beta,P,d,h$ fixed. We first show that there exists $c_0>0$ such that, outside a proportion tending to zero of the primes of each bit length, the following holds simultaneously for every $1\le a\le c_0 n$. If $P(y)=0\bmod p$ and $x^a=y$, then $x$ is counted with common nullity **exactly** $da$.

### One fixed set of short relations

By [exact recovery at a fixed unit](reading-the-first-divergent-moment-by-comparing-two-ranks.md#exact-recovery-at-every-reduction-of-a-fixed-unit), there is a fixed width $w_0$ at which the integer polynomials with coefficients in $[-6,6]$ vanishing at $\beta$ generate all fitting multiples of $P$ over the integers. Indeed choose one sufficiently large prime admitting the reduction in that result. All the short modular relations there vanish at $\beta$, and they generate the stated lattice. In particular $P$ itself is an integral combination of this fixed finite set.

Take $c_0$ small enough that $dc_0\le1$ and $a(w_0-1)<m$ in our range. Substituting $T^a$ in these relations shows that $P(T^a)$ belongs to the integer span of the unpadded rows at $x$. We show that every unpadded row is divisible by $P(T^a)$ outside a negligible set of primes.

### Excluding accidental relations at linear degree

Put $X=2^n$. Fix $a$ in the range and choose $\gamma$ with $\gamma^a=\beta$. By irreducibility its degree is $da$. The number of distinct values $W(\gamma)$ of the permitted short words of length $m$, before any modular test, is at most

~~~math
                 \exp\big(mh+O_P(a\ln(2+m/a))\big).                  \tag{5}
~~~

Indeed group positions by residue modulo $a$. Each group of length $v$ contributes, up to a power of $\gamma$, a word in $\beta$ with digits between $-6$ and $6$. Translation gives the count for digits from zero to twelve. This is at most $e^{vh}(2+v)^{O_P(1)}$ by the [embedding bound (6)](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#uniform-binary-counts-at-the-measure-cutoff), also for short lengths by enlarging the constant. Multiply the bounds and use $\sum v=m$.

The slack $\ln2-Lh$ is positive. Since $c\ln(2+L/c)\to0$ as $c\downarrow0$, we can take $c_0$ small enough that (5) is at most $Xe^{-\eta n}$ for some fixed $\eta>0$ uniformly in $a$. Each nonzero value has an integer norm of log modulus at most

~~~math
                       da\ln(6m)+mh=O_P(n\ln n).
~~~

A nonzero value reducing to zero at any root $x$ of $P(T^a)$ forces $p$ to divide this norm. Taking the union of these prime divisors over all nonzero values and all $a$ excludes $o(X/n)$ primes. For $1\le i\le m$ the nonzero norm of $\beta^i-1$ has log modulus at most $d\ln2+ih<\ln p$ for large $n$, since $Lh<\ln2$. Thus all $y$ and their power preimages have order greater than $m$. Different $a$ give distinct preimages of the **same** $y$ since $a\le n$.

At every remaining prime all unpadded rows are divisible by $P(T^a)$ over the integers, by (5), irreducibility and monicity. They also generate $P(T^a)$ itself. Hence the gcds over both fields have degree $da$. The [padded matrix argument](reading-the-first-divergent-moment-by-comparing-two-ranks.md#from-equal-ranks-to-a-polynomial-at-the-prime) identifies these degrees with the two nullities. Its monic row of degree $m-1$ exists by shifting a signed binary collision from the first $n$ positions.

### Producing preimages on a positive proportion of primes

There is a constant $\delta_0>0$ such that at least a proportion $\delta_0$ of the primes in each large bit interval admit some $y$ as above, even after the exclusions. This follows from the mean root count one and the bound $d$ on the number of roots.

Let $Y\ge3$ be a fixed integer. Over all primes of this bit length the mean of

~~~math
               \sum_{\substack{q\mid p-1,\ q>Y\\ q\ \mathrm{prime}}}1/q
~~~

is $O(1/Y)+o(1)$. Indeed [Brun–Titchmarsh](https://math.dartmouth.edu/~carlp/aks240817.pdf#page=36) gives proportion $O(1/q)$ at each prime $q\le\sqrt X$ by the prime number theorem. At most one larger prime divides $p-1$. Put $D_Y=\prod_{q\le Y}(1-1/q)$ over primes. We have $D_Y\gg Y^{-1/2}$ already by including two and all odd integers from three through $Y$, taking logarithms and summing their reciprocals. Thus we may fix $Y$ large enough that the displayed sum is at most $D_Y/8$ for all but a proportion $\delta_0/2$ of the primes by Markov's inequality.

Fix a remaining prime admitting a root $y$. For $s=t_n\to\infty$, $s\le n$, consider the integers $a$ in $[c_0s/2,c_0s]$. At least $D_Y c_0 s/2-O_Y(1)$ avoid the small primes by periodicity. The larger prime divisors of $p-1$ exclude at most $c_0s D_Y/8$ further integers. For each surviving $a$, powering by $a$ permutes $\mathbb F_p^\times$, so there is an $x$ with $x^a=y$. This yields $\gg s$ distinct common nullities $da$ between $dc_0s/2$ and $s$, proving (2) and its extension. Each contributes at least $-\ln(1-e^{-1})$ to $\ln Z_p(e^{-1/s})$. This proves (3).

The constants in (2) may depend on the first polynomial below the cutoff. The conclusion is uniform in the large bit length. It leaves the required sublinear count for one fixed $L$ as a concrete open step.
