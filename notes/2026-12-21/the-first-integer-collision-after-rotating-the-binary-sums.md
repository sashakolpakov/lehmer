# The first integer collision after rotating the binary sums

Let $p$ be an $n$-bit prime, $x$ a multiplier of order at least $n$, and

~~~math
 Y=\sum_{i=0}^{n-1}\{0,x^i\},\qquad
 S=\ln|Y|,\qquad s=S/n,\qquad V=2S-\ln|Y+x^nY|.
~~~

Here $0\le V\le S$. For a set $U$ of at least two residues put

~~~math
 g_j(U)=\min\{a\ge1:(x^jU+a)\cap x^jU\ne\varnothing\}.
~~~

This is the least circular gap after multiplication by $x^j$. It is also the first positive integer weight giving a collision in $`x^j U+a\{0,1\}`$. The extra bit uses the first position of the original word. Unlike [binary shifts](long-binary-shifts-interleaved-with-powers-of-one-generator.md), this allows the integer weight to be selected after the other rows are given.

## A lower bound for ordinary growth at almost every prime

Outside $O(2^n/n^3)$ primes one has $`g_j(Y)\ge p/|Y|^C`$ **simultaneously for every eligible multiplier** and $n^6\le j\le n^{10}$. For sufficiently small $s$ we prove the sharper bound

~~~math
 \boxed{\displaystyle
    S\le\ln\frac p{g_j(Y)}\le S+C V+C\ln n .}                          \tag{1}
~~~

The constant is absolute. In particular if a nonzero signed sum of the powers at **any one** of these translates has least absolute residue at most $p^{1-\epsilon}$, the ordinary unshifted word has at least $\exp(c\epsilon n)$ distinct sums, for fixed $\epsilon>0$ and sufficiently large $n$. One can use just $x^j$ as the signed sum. When $s$ is sufficiently small, $V=o(S)$ and $\ln n=o(S)$, the first collision has the optimal scale $p\exp(-(1+o(1))S)$.

At sufficiently small $s$ there is also a version without the initial translation. For $0\le j\le n^{10}$ every nonzero signed sum of the translated powers has least absolute residue either at most $n$ or at least $p\exp(-S-CV-C\ln n)$. The small alternative is necessary at $j=0$.

## Choosing the other rows adaptively

Before looking at the prime prescribe a finite list $`\mathcal L_n`$ of systems

~~~math
   (a_i,t_i)_{1\le i\le k},\qquad
   1\le k\le n,\quad a_i\in\mathbb Z,\quad |a_i|\le e^{n^2},
                    \quad 0\le t_i\le n^{10},\quad t_i\in\mathbb Z.
~~~

Give each system a cost $b\ge0$ such that the sum of $e^{-b}$ over the list is at most one. For instance use $`b=\ln|\mathcal L_n|`$. Put

~~~math
                       U=\sum_{i=1}^k a_i x^{t_i}Y .
~~~

Uniformly outside $O(2^n/n^3)$ primes, for all eligible $x$ with $s$ sufficiently small and all systems with $`|U|>1`$, one has

~~~math
 \boxed{\displaystyle
  \ln|U|\le \ln\frac p{g_j(U)}
       \le \ln|U|+b+C(kV+\ln n)
                       \qquad(n^6\le j\le n^{10}).}                  \tag{2}
~~~

The upper estimate uses the **actual** number of distinct outputs, even for systems that are far from direct. For $0\le j\le n^{10}$ the same lower bound on the gap applies to every nonzero difference except those of least absolute residue at most $`n\sum_i |a_i|`$.

For example, one may select $k$ rows with individual spacings $`a_i=q_i^{r_i}`$ using any primes $`q_i\le n^2`$ and nonnegative exponents with $`r_i\ln q_i\le n^2`$, and arbitrary allowed starting positions. This costs $O(k\ln n)$ even after including every $k$. Thus if $s$ is sufficiently small and $V+\ln n=o(S)$, every direct system in this family has a first integer collision at $p\exp(-kS+o(kS))$. For a system in this family, a single nonzero difference of $x^jU$ of least absolute residue at most $p^{1-\epsilon}$ with $n^6\le j\le n^{10}$ and a fixed number of rows forces $`S\gg_k\epsilon n`$. To deduce (1) take a single system of cost zero. For the unrestricted estimate use $\ln n\le S$ from the order hypothesis and $\ln(p/g)\le\ln p=O(S)$ if $s$ is bounded below. The lower bounds on $\ln(p/g)$ follow from averaging the circular gaps.

### Longer searches and short multiplicative orbits

The small-rate bounds (1) and (2) extend to $`n^6\le j<p`$ upon adding $2\ln(1+j)$ on the upper side of the log estimates. In particular, outside the same exceptional primes, **every** relation

~~~math
         0<|a|,\qquad
         a=x^j f\bmod p,\qquad
         n^6\le j\lt p,\qquad 0\ne f\in Y-Y
~~~

satisfies

~~~math
                  S\gg \ln^+\frac{p}{(1+j)^2 |a|}.
~~~

Here $a$ is a freely chosen integer. For rates bounded below this inequality follows from $S\gg n$ alone. For instance, for any fixed $`0<\epsilon<1/2`$ one obtains $S\gg\epsilon n$ whenever $`n\le\mathop{\mathrm{ord}}_p(x)\le p^{1/2-\epsilon}`$ by taking $j$ the least multiple of the order at least $n^6$, and $f=a=1$. This also applies beyond the order restriction if just one low residue occurs in the indicated search.

## Counting the possible lifts by the two-block loss

We give the details of the sieve. All thresholds for small rates below are absolute. The [all-prime lift at a single word](a-totient-obstruction-at-minimizing-multipliers.md#the-degrees-of-all-the-possible-factors) supplies a nontorsion unit $\beta$ reducing to $x$, with degree $d\le n$ and native set $A$ of binary sums of its first $n$ powers, such that

~~~math
                  S\le S'=\ln|A|\le 2S.
~~~

Use the full gcd $F$ of its minimizing rows at $\ln\sqrt 2$, and put $h=\ln M(F)$ and $X=S'-nh$. By [the width bounds (4) and (5)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime), writing $`S'_l`$ for the native log count,

~~~math
 0\lt X\le S',\quad 0\lt h\le S'/n,\quad
 X\ll 2S'-S'_{2n},\qquad S'_l\le lh+C_0X\quad(0\le l\le n).          \tag{3}
~~~

We take $s\le\rho$. For each positive integer $z\le 2\rho n+1$ there are at most $`e^{C_1 z}`$ possible $\beta$ with $X\le z$ and $S'\le 2\rho n$, for sufficiently small fixed $\rho$. In fact choose $`l=\lceil C_2 z\rceil`$ where $`C_2`$ is sufficiently large compared with $`C_0`$, then choose $\rho$ small enough. We have $l\le n$ and $`S'_l<l\ln2`$. Each candidate is a root of a nonzero ternary polynomial of degree below $l$, giving at most $l3^l$ choices. We use $z=\lceil X\rceil$.

Delete primes identifying two distinct members of $A$ for any candidate. This costs $O(2^n/n^3)$ primes after decreasing $\rho$ once more. Indeed there are at most $e^{4\rho n}$ pairs per candidate, and the absolute norms of their nonzero differences have logarithm at most $d\ln n+nh$, since $\ln M(\beta)\le h$ by divisibility. Only polynomially many primes can divide each such norm. Thus at the remaining inputs $S'=S$ and $`S'_{2n}\ge \ln|Y+x^nY|`$, so

~~~math
                             X\ll V.                                \tag{4}
~~~

We also use

~~~math
                           |A-A+A|\le e^{S'+O(X)}.                   \tag{5}
~~~

For instance use [the volume comparison (3)–(5)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). In its notation the disjoint first-coordinate cells for $A-A+A$ fit, up to translation, inside the projection of $[0,4]^n$ modulo $`J_n^F`$. The log volume increases by at most $(\deg F)\ln4$ under dilation by four. The comparison for $A$ has error $o(X)$ and $\deg F\ll X$, yielding (5).

## A set of any smaller size and its differences

For a fixed candidate and system set $`W=\sum_i a_i\beta^{t_i} A`$, of size $N$. Then

~~~math
                         |W-W+W|\le e^{C_3 kX}N.                     \tag{6}
~~~

Indeed use the map $A^k\to W$ and fix its largest fiber, of size at least $`|A|^k/N`$. For each value in $W-W+W$ choose one lift to $(A-A+A)^k$. Subtracting elements of the fiber produces disjoint sets for different values in $(A-A+A-A)^k$. The bound (5) holds also for $A-A+A-A$ by using $[0,5]^n$ in its proof. This gives (6).

For any $1\le T\le N$ integral, we can choose $W'\subseteq W$ of size $T$ with

~~~math
                          |W'-W'|\le 5e^{C_3 kX} T.                  \tag{7}
~~~

The case $T=1$ is immediate. Embed the additive group of the order into $\mathbb R$ by sending an integral basis to rationally independent reals. Let $w$ be the least length of a closed interval containing $T$ points of $W$ and choose these as $W'$. No interval of length $w$ contains more than $T$ points, since otherwise an extreme point can be deleted to shorten it. A maximal subset $C\subset W$ of pairwise distances greater than $2w$ has size at least $N/(4T)$ by covering. Now the translates of $W'-W'$ by the points of $C$ are disjoint and contained in $W-W+W$. This proves (7).

## The prime exclusions for one system

Let $P=2^n$. For each $`0\le j<P`$ put

~~~math
             R=b+C_4(kz+\ln n)+2\ln(1+j),\qquad L=P e^{-R}.
~~~

If $`L<2`$ use the trivial estimate. Otherwise take $T=\min(N,\lfloor L\rfloor)$ in (7), with $W'=W$ if $T=N$. For every $f\in W'-W'$ and integer $`|a|\le L/T`$, remove the prime divisors of the norms of the **nonzero** numbers

~~~math
                              \beta^j f-a.                          \tag{8}
~~~

The log absolute norms are bounded by $(1+j)n^{O(1)}$. Indeed $`\ln^+ |\sigma\beta|\le h`$, the exponents are $O(j+n^{10})$, the digit weights have logarithms at most $n^2$ when nonzero, and $d\le n$. Thus the removal for one system, one candidate, and the given translate costs at most

~~~math
                       n^{O(1)} (1+j)e^{C_3 k z} L
~~~

primes by (7). Since $`\sum_{0\le j<P}(1+j)^{-1}=O(n)`$, this costs at most $`n^{O(1)}e^{C_3kz-b-C_4(kz+\ln n)}P`$ over all translates. With $`C_4`$ large, summing $`e^{C_1 z}`$ candidates per $z$, all $z$, and the systems using $\sum e^{-b}\le1$ costs $O(P/n^3)$ primes.

At a remaining prime distinct elements of $W'$ reduce distinctly, by $a=0$ in (8). If $N>\lfloor L\rfloor$ then $`|U|\ge L/2`$ and the desired bound is trivial up to a factor two. Otherwise $`|U|=N=T`$ and a difference with least absolute residue $`|a|`$ in $[1,L/T]$ must satisfy $\beta^j f=a$ over the number field. Any contracting embedding implies $`|a|\le n\sum |a_i|`$. One such embedding satisfies $`|\sigma\beta|\le\exp(-\ln M(\beta)/d)`$ by the product formula. By [the degree lower bound (3)](the-second-term-in-the-fourth-root-bound.md) we have $\ln M(\beta)\ge n^{-1}$ for all large $n$ since $d\le n$ (bounded degrees use finiteness at bounded measure). For $j\ge n^6$ this gives

~~~math
               |a|\le n^2\exp(n^2-n^4)<1 ,
~~~

so no nonzero such difference exists. By (4), $z\ll V+1$ and in fact $z\ll V$ at sufficiently small rates. Indeed [the codimension estimate (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) gives $X\gg\ln(n/S')$ because the codimension is positive. This proves the extended estimate and the exception for the shorter translates. For $j\le n^{10}$ the term $2\ln(1+j)$ is absorbed in $C\ln n$, as claimed in (2).

## Both extreme gaps at a fixed unit

For the fixed units used to obtain [primitive reductions](fractional-shifts-of-ordinary-windows-at-one-primitive-root.md#choosing-the-primitive-root), even the **largest** gap has the predicted exponential rate. The shift can now be exactly one word length.

Fix a nontorsion unit $\beta$ of degree $d$ and $`0<H=\ln M(\beta)\le 1/400`$. Let $x$ be any reduction in $`\mathbb F_p`$. With constants depending on $\beta$, outside $`O_\beta(2^n/n^3)`$ primes every circular gap $g$ between consecutive points of $x^jY$ satisfies

~~~math
          \boxed{\displaystyle
           n^{-4}\frac{p}{|Y|}\ll_\beta g
                  \ll_\beta n^{4d+1}\frac{p}{|Y|}
                        \qquad(n\le j\le2n).}                       \tag{9}
~~~

In particular no positive percentage of primes is lost in applying this assertion to a fixed finite list.

In the real embedding space of $O=\mathbb Z[\beta]$ use one plane per complex pair. Define radii

~~~math
 R_\sigma=\sum_{l=0}^{n-1}|\sigma\beta|^l,\qquad
        D=\prod_\sigma R_\sigma\asymp_\beta e^{nH}n^\nu ,
~~~

counting each conjugate separately, where $\nu$ is the number of unit-circle conjugates. The number of order points with moduli at most $`rR_\sigma`$ is $`O_\beta(1+r^dD)`$ by [norm packing](the-height-and-distribution-of-all-projection-slopes.md#two-volume-bounds). Also $`|Y|\asymp_\beta D`$. Indeed reduction is injective on the native sums because differences have absolute norm at most $`D<p`$. For the lower bound use the central coverage theorems [with a neutral conjugate](../2026-12-19/every-compatible-order-point-and-ideal-class-at-a-fixed-binary-cardinality.md) and [without one](../2026-12-20/thickness-and-full-density-for-hyperbolic-units.md#statements). They also show that **every** order point in the box of radii $`c_\beta R_\sigma`$ about $`m_n=\tfrac12\sum_{l<n}\beta^l`$ belongs to the native sums. In this application the cardinality can be chosen separately for each point, within $`O_\beta(1)`$ of $n/2$, since $O/(\beta-1)O$ is finite and generated additively by one.

For the lower bound in (9) delete primes from (8) for all $j$ in the displayed range, all $f\in O$ of moduli at most $`R_\sigma`$, and all $`|a|\le 2^n n^{-4}/D`$. Apart from $f=a=0$ the numbers are nonzero, since $`|\sigma\beta|^nR_\sigma\to0`$ at any contracting embedding. The log absolute norms are $`O_\beta(n)`$, so only $`O_\beta(1)`$ primes of the prescribed size occur per choice. There are $`O_\beta(nD\cdot 2^n n^{-4}/D)`$ choices. This proves the lower bound.

For the upper bound put

~~~math
        M=4d+1,\qquad B=2^n n^M/D,\qquad
                         r=n^{-(M+4)/(d+1)} .
~~~

Repeat the deletion with order points of moduli at most $`rR_\sigma`$ and integers $`|a|\le rB`$. The same nonvanishing and prime divisor bounds hold. Since $r^d D$ and $r B$ tend to infinity, the number of choices is

~~~math
                   O_\beta(n r^{d+1} D B)=O_\beta(2^n/n^3).
~~~

For each retained reduction consider the lattice in the embedding space times $\mathbb R$

~~~math
          \Lambda=\{(f,a)\in O\times\mathbb Z:
                            x^j\bar f=a\bmod p\}.
~~~

Here $\bar f$ denotes reduction. Its covolume is $`p\mathop{\mathrm{covol}}(O)`$ by the index. Let $K$ be the centered symmetric convex body of radii $`R_\sigma`$ and final radius $B$, using disks in the complex planes. The first successive minimum of $K$ is greater than $r$ by the deletion. Minkowski's second theorem bounds the last by

~~~math
             O_\beta\left(\frac{p}{D B r^d}\right)
                        =O_\beta(n^{-1/(d+1)})=o(1).
~~~

Choose $d+1$ independent lattice vectors at this last scale. Rounding the coordinates in this basis approximates every point to within $(d+1)/2$ times that scale in the norm of $K$, even if these vectors generate only a sublattice. Apply this to $`(m_n,t)`$ for any real $t$. The resulting $f$ belongs to the native binary sums by central coverage, and $`|a-t|\le B`$ for large $n$. Thus every real interval of length $2B$ meets the periodic lift of $x^jY$, proving (9).

The estimates leave open how to force a collision with a first integer weight $\le p^{1-\epsilon}$ for some fixed $\epsilon>0$ on the translates in (1). In particular, the upper bound in (9) still depends on the measure through $`|Y|`$.
