# The logarithmic correction for subset sums at several Salem conjugates

Let $1<\beta<\sqrt2$ be a fixed Salem number of degree $d$. Fix $s$ distinct conjugates $I$, and allow an independent ordinary binary word of width $n$ at each of them. Write $A_n=\sum_{a\in I}S_n(a)$ for the resulting native sumset in the splitting field $L$. There is a computable integer $q=q(I)$ for which

```math
 |A_n|\asymp_{\beta,I}|A_n-A_n|\asymp_{\beta,I} \beta^{sn}n^q.       \tag{1}
```

Consequently if the signed support $|A_n-A_n|$ exceeds $p$ by a factor tending to infinity, each reading in one prime field loses some native distinction. For four distinct conjugates of Lehmer's degree-ten Salem number the three possible values of $q$ are $32,24,15$, in order of increasing number of complete reciprocal pairs. For five conjugates the values are $37,32,23$. At the original width $n=\lfloor\log_2 p\rfloor$ the four-conjugate native counts including these logarithmic factors hold exactly at every place of a relative-density-one set of split primes. Every five-conjugate reduction already loses native distinctions at that width. [Leading exponents and split-prime transfer](when-subset-sums-at-distinct-salem-conjugates-fill-a-prime-cycle-in-exponent.md)

## Computing the exponent

Let $`G=\mathop{\mathrm{Gal}}(L/\mathbb Q)`$ act on the roots of the minimal polynomial. For a source label $a$ and an output label $z$, put $v_{a,z}(g)=\mathbf{1}_{g(a)=z}$. Then

```math
 q=\mathop{\mathrm{rank}}_{\mathbb Q}
       \{v_{a,z}:a\in I,\ z\ne\beta^{-1}\}-s.                          \tag{2}
```

Indeed consider the sum map $\pi$ from the direct sum of $\mathbb Q(a)$, one copy per source, into their additive span in $L$. After complexifying Minkowski coordinates the columns of this map are exactly $v_{a,z}$. Use the real Minkowski form, taking real and imaginary parts in each neutral conjugate pair. The product box $B$ in the domain has radii $\beta^n,1,n,\ldots,n$ on the expanding, contracting and neutral coordinates of each lane. The $s$ expanding columns have disjoint, nonempty supports. Adding the neutral columns increases their rank by precisely $q$. Finally add the contracting columns to generate the full image. Taking a basis in this order gives a parallelepiped in $\pi B$ of volume $\gg\beta^{sn}n^q$. Expressing each remaining column in the basis from its own or an earlier group gives the reverse volume bound.

The field lattice in each lane is its power order. The native single-lane endpoint set has cardinality comparable to its enclosing box volume $\beta^n n^{d-2}$ in this range of $\beta$. Thus the product of the $s$ native sets has cardinality $\gg\mathrm{vol}(B)$. In each exact sum fiber all differences belong to the lattice in $\ker\pi$ and to a fixed multiple of $B$. The kernel is rational with respect to the product lattice, so this kernel lattice has a fixed bounded fundamental cell. Since $B$ contains a fixed ball, adding this cell costs only a constant enlargement of its central section. Thus each fiber contains $O(\mathrm{vol}_{\ker\pi}(B\cap\ker\pi))$ tuples, with the zero-dimensional volume interpreted as one. [Single-lane native count below the square root of two](../../solved-conjectures/research/lehmer-mahler-measure/many-distinct-binary-sums-at-every-prime-reduction-of-a-salem-number-below-the-square-root-of-two.md)

The product of this section volume and $\mathrm{vol}(\pi B)$ is comparable to $\mathrm{vol}(B)$, uniformly in $n$. For instance, any translated section has volume at most $2^{\dim\ker\pi}$ times the central section by subtracting one of its points. Above each point of $\frac12\pi B$ the section contains a translate of $\frac12(B\cap\ker\pi)$ by convexity. Integrating the sections gives the comparison, up to the fixed Jacobian of the linear map. The preceding fiber bound now gives $|A_n|\gg \mathrm{vol}(\pi B)$. For the matching signed upper bound, the projected product order is a fixed lattice in the image because the kernel is rational. All signed differences belong to this lattice inside a fixed multiple of $\pi B$, which contains a fixed ball in the image. Adding one bounded lattice cell and counting by volume proves (1). The signed upper bound and rank formula for its supporting volume apply to any fixed Salem number, even without a native lower estimate.

## The first collision at a split prime

At a rational prime splitting completely in $L$, fix one place and reduce all sums there. Let $m_p$ denote the first width at which two distinct native sums have the same reading. At every such prime, $|A_n|>p$ forces a collision. Conversely, at a dyadic scale $X\le p<2X$, each nonzero native signed difference at widths $O(\ln X)$ has log absolute field norm $O_{\beta,I}(\ln X)$. It can vanish at some place at only $O_{\beta,I}(1)$ primes in the dyad. Consequently all selected places are injective outside $O_{\beta,I}(\beta^{sn} n^q)$ exceptional primes. Larger widths contain all shorter words by padding with zeros. For every fixed $\epsilon>0$, on a relative-density-one set of split primes,

```math
 \frac{\ln p-(q+1+\epsilon)\ln\ln p}{s\ln\beta}-O_{\beta,I,\epsilon}(1)
 \ \le m_p\le\ \frac{\ln p-q\ln\ln p}{s\ln\beta}+O_{\beta,I}(1).
 \tag{3}
```

The upper bound holds at all split primes. The lower bound follows by sieving the single width given by the left expression at $X$, since the exceptional count is $O(X/(\ln X)^{1+\epsilon})$. A finite union covers all choices of sources and places.

For a single reciprocal pair $`I=\{a,a^{-1}\}`$ one has $q=d-2$ and the upper expression in (3) gives $m_p$ up to $O_\beta(1)$ for every prime admitting the indicated reductions. The native sum is a Laurent word on $[-n+1,n-1]$ with the center bit occurring twice. Its nonzero signed differences have absolute norm at most $C_\beta\beta^{2n}n^{d-2}$ in $\mathbb Q(a)$, giving the lower bound for first collision with no exceptional primes. Pigeonhole and (1) give the upper bound.

For a single shared ordinary word read in $k$ distinct roots at the same prime, reduction takes values in $\mathbb F_p^k$. A nonzero native difference vanishing at every coordinate has norm divisible by $p^k$ in the power order: the $k$ distinct evaluation ideals are comaximal, and their product has index $p^k$. The one-lane norm bound and the native count give a first joint collision at

```math
       \frac{k\ln p-(d-2)\ln\ln p}{\ln\beta}+O_\beta(1).
```

This holds for every available choice of $k$ distinct roots, including at primes that do not split completely. The constant is uniform in $1\le k\le d$ for the fixed source. It explains how multiple readings preserve individual words even after the one-field signed support has grown far beyond $p$.

## Exact ranks at Lehmer's number

The degree-ten Galois group permutes the five reciprocal pairs arbitrarily and changes an even number of their signs. Collapse each chosen reciprocal pair to one source, since $v_{a^{-1},z}=v_{a,z^{-1}}$. Keep all ten target columns for a paired source, and nine for a single source. The two sign coordinates on two different source pairs are independently uniform conditional on the target permutation. The Gram matrix of the retained columns after scaling has diagonal eight. Its off-diagonal entry is one if both sources and target pairs differ, and zero otherwise. Direct rational rank gives the following values. [Galois group and its action](counting-almost-unchanged-binary-collisions-without-an-order-cutoff.md)

| Chosen roots per occupied reciprocal pair | Column rank | Neutral exponent $q$ |
| --- | ---: | ---: |
| $1,1,1,1$ | 36 | 32 |
| $2,1,1$ | 28 | 24 |
| $2,2$ | 19 | 15 |
| $1,1,1,1,1$ | 42 | 37 |
| $2,1,1,1$ | 37 | 32 |
| $2,2,1$ | 28 | 23 |

The following exact calculation reproduces the table. Targets $0,1$ form the real reciprocal pair, with target $1$ omitted in a singleton lane.

```python
from sympy import Matrix

patterns = [(1, 1, 1, 1), (2, 1, 1), (2, 2),
            (1, 1, 1, 1, 1), (2, 1, 1, 1), (2, 2, 1)]

for pattern in patterns:
    columns = [(i, z) for i, count in enumerate(pattern)
               for z in range(10) if count == 2 or z != 1]
    gram = Matrix([[
        8 * (z == w) if i == j else int(z // 2 != w // 2)
        for j, w in columns
    ] for i, z in columns])
    rank = gram.to_DM().rank()
    print(pattern, rank, rank - sum(pattern))
```
