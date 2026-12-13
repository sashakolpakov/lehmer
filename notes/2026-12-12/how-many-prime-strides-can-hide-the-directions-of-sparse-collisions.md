# How many prime strides can hide the directions of sparse collisions?

For an odd prime $p$, $x\in\mathbb F_p^\times$, and $n\ge2$, write $Y=|S_n(x)|$ for the number of ordinary subset sums of $1,x,\ldots,x^{n-1}$. Fix a positive integer $k$. For a stride $q\ge2$, measure each signed collision $G(x)=0$ on at most $2k$ of the initial $n$ positions by the vector

```math
            v_q(G)_a=\sum_{0\le i\lt n,\ i\equiv a\bmod q}G_i x^i,
                  \qquad 0\le a\lt q .
```

Let $r_q$ be the dimension over $\mathbb F_p$ of the span of these actual vectors. Their coordinate sums vanish, so $r_q\le q-1$. The following bound controls how often $r_q$ can be small, keeping the same prime $p$, multiplier $x$, width and sparsity cutoff throughout.

Let $\mathcal B$ be a nonempty family of strides of maximum $B\le n$, let $N=n-B+1$, and assume their least common multiple is at least $N$. Then

```math
     Y\ \ge\ \sum_{i=0}^{\min(k,T)}\binom{T}{i},\qquad
     T=\left\lceil N\prod_{q\in\mathcal B}(1-r_q/q)\right\rceil .        \tag{1}
```

This holds for every $x\ne0$, with no order condition. It uses ranks in the original word, without adjoining artificial cyclic shifts to their spans.

## A set of positions where all small subsets have distinct sums

For each $q\in\mathcal B$ choose $r_q$ coordinates $I_q$ such that projection to $I_q$ is injective on the measured span. Independently choose $h_q$ uniformly in $`\{0,\ldots,q-1\}`$. Keep an index $i$ in $`\{0,\ldots,N-1\}`$ if $i+h_q\bmod q$ avoids $I_q$ for every $q$. Its survival probability is the product in (1). Some choice keeps a set $A$ of at least $T$ positions.

Suppose two different subsets of $A$ of size at most $k$ have equal sums. Their difference has at most $2k$ nonzero signed coefficients. Take an inclusion-minimal nonempty vanishing subsum, with the inherited coefficients, and let $H$ be its signed polynomial. For each $q$, $T^{h_q}H(T)$ is a valid collision in the original width since $h_q\le B-1$. Its vector vanishes on $I_q$ by the choice of $A$. The injective projection therefore makes its whole vector zero. Shifting back shows $v_q(H)=0$. Every nonempty $q$-class of the support now gives a vanishing subsum, so minimality puts the entire support in one class modulo $q$. This holds for every $q\in\mathcal B$, whence the support lies in one residue class modulo their least common multiple. Such a class contains at most one of the initial $N$ positions, and a single term cannot vanish. This proves injectivity on the indicated subsets of $A$ and gives (1).

There is also a version with no loss of $B-1$ end positions. Replace each span by the span of all its cyclic shifts, and use $N=n$ and a least common multiple at least $n$. A cyclic shift of a measured vector then belongs to the enlarged span algebraically. For $p\nmid q$, its codimension is the number of $`q`$th roots of unity $\zeta$ over $\overline{\mathbb F}_p$ for which every observed sparse collision also vanishes at $x\zeta$. Indeed diagonalizing cyclic shift by the finite Fourier transform gives the evaluations $G(x\zeta)$. Equivalently, for the original span the number of such twists is at most $q-r_q$.

## Bounds for the support and the probability of an individual sum

Keep exactly $T$ positions from $A$. The minimal-subsum argument above excludes every nonempty signed relation on at most $2k$ of them, regardless of the numbers of positive and negative signs. Hence any two distinct binary words on these positions with the same sum have Hamming distance at least $d=2k+1$. Write $\rho$ for the largest probability of an endpoint of the full $n$-site word with independent fair bits and $h$ for its Shannon entropy in nats. Conditioning on the other bits shows that $\rho$ is at most the size of the largest fiber on the retained sites divided by $2^T$. In particular $\ln Y\ge h\ge-\ln\rho$.

For each integer $0\le j\le T/2$ with $2j(1-j/T)<d$, the fixed-weight sphere bound gives

```math
              \rho^{-1}\ \ge\ \binom Tj\left(1-\frac{2j(1-j/T)}d\right).
```

Translate a Hamming sphere of radius exactly $j$ to center zero by flipping the same bits in every word. If it contains $L\ge1$ members of a given fiber and the resulting column weights are $c_i$, then $\sum_i c_i=Lj$. The sum of the distances over ordered pairs of these words is at least $dL(L-1)$ and equals $2\sum_i c_i(L-c_i)\le 2L^2j(1-j/T)$ by Cauchy–Schwarz. Thus $L\le d/(d-2j(1-j/T))$. A uniformly chosen center sees $\binom Tj/2^T$ of each fiber in expectation, proving the bound. [Elias–Bassalygo sphere argument](https://courses.csail.mit.edu/6.440/spring08/scribe/lec4.pdf#page=3)

Let $H(v)=-v\ln v-(1-v)\ln(1-v)$. If $T\to\infty$ and $k/T\to u\in(0,1/4)$, the bound gives

```math
        \liminf\frac{-\ln\rho}{T}\ \ge\ H\left(\frac{1-\sqrt{1-4u}}{2}\right)>H(u).
```

Indeed set $j=\lfloor vT\rfloor$ for any fixed $v<(1-\sqrt{1-4u})/2$ with $v>0$. The parenthesis in the finite bound stays bounded away from zero. Taking $v$ up to this endpoint gives the claim by Stirling's formula. If $\liminf k/T\ge1/4$, every fixed $0<v<1/2$ works, so the lower bound becomes $\ln 2$. This includes sequences approaching $1/4$ from below.

For sparse weights, the distinct sums of exactly $k$ retained sites give another bound. There are absolute $c,C>0$ such that for $1\le k\le T$ and $T\ge Ck^3\ln(eT/k)$,

```math
         Y\ \ge\ \min\left\{p/2,\ \frac{cT}{k^2}\binom Tk\right\}.
```

For all sufficiently large $T$ and $1\le k\le c\sqrt T$, one also has

```math
         \rho\ \le\ p^{-1}+\frac{C}{\binom Tk}\sqrt{\frac{k}{T}}.
```

Both estimates apply directly to the retained list. The full support contains its subset sums, and conditioning on the omitted bits transfers its atom bound. Thus for each fixed $k$, sufficiently large $T$, and $p\ge T^{k+1}$, one gets $Y\gg_k T^{k+1}$ and $\rho\ll_k T^{-k-1/2}$. In particular the size condition on $p$ holds eventually at $n=\lceil\log_2 p\rceil$. Both polynomial exponents are sharp for arbitrary lists in prime cycles. [Support from distinct fixed-weight sums](how-the-shortest-signed-relation-bounds-ordinary-subset-sums.md#growth-by-adding-one-available-site) · [Endpoint estimate](how-the-shortest-signed-relation-bounds-ordinary-subset-sums.md#bounding-every-individual-endpoint) · [Sharpness examples](how-the-shortest-signed-relation-bounds-ordinary-subset-sums.md#sharpness-in-a-prime-cycle-and-the-role-of-the-geometric-list)

## Independent directions at most primes in an interval

Assume $\mathop{\mathrm{ord}}_p x\ge n$, $s=\ln Y$, $\lambda=\ln(n/s)\ge8$ and $k=\lceil s/\lambda\rceil$. Suppose $Q\ge2$ and $2Q\le n/2$. Write $t=\lceil\ln n/\ln Q\rceil$. Except for at most $t-1$ primes $q\in[Q,2Q]$, the rank at the stated weight cutoff satisfies

```math
             r_q\ \ge\ q\left(1-(4/\lambda)^{1/t}\right).                \tag{2}
```

To see this take any $t$ of the primes. Their product is at least $n$. From (1) and $\binom{T}{k}\ge(T/k)^k$ if $T\ge k$, one gets $T\le k e^{s/k}$, which also holds for $T<k$. Since $Y\ge n+1$ and $s\ge\lambda$, we have $k\le2s/\lambda$. Hence $k e^{s/k}\le2n/\lambda$. Now $N\ge n/2$ implies $\prod_q(1-r_q/q)\le4/\lambda$ for any such $t$-tuple. This proves (2).

For example, for fixed $A>1$ take $Q=A\ln n$. At least a proportion $1-1/A-o(1)$ of the primes in this interval have $r_q\gg A\ln\ln n$, even at the weight cutoff $2\lceil s/\lambda\rceil$. For $Q=n^a$ with fixed $0<a<1$, at most $\lceil1/a\rceil-1$ primes can fail (2). Along a sequence with $s/n\to0$ the fraction of independent directions at each remaining prime is $1-o(1)$. These are counts of auxiliary strides at one original multiplier. [Prime number theorem](https://math.mit.edu/classes/18.785/2015fa/LectureNotes15.pdf)

More generally take any $k\ge1$. When $2Q<n$ the same proof uses $k e^{s/k}/(n-2Q+1)$ instead of $4/\lambda$ whenever it is below one. The exact binomial sum in (1) is available at finite parameters.

## The behavior of one fixed signed word at large rank

Let $\tau$ be Lehmer's degree-ten Salem number with minimal polynomial

```math
        P(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1.
```

Its unique conjugate of modulus greater than one is $\tau$. In particular no other root of $P$ is $\tau$ times a root of unity. At positive density of primes there are reductions $x$ of order greater than $2n^2$, with $n=\lceil\log_2 p\rceil$, at which the shifts of this nine-site word span all $q-1$ directions **simultaneously** for every integer $2\le q\le n-10$. Their ordinary support satisfies $Y\le p^{\log_2\tau+o(1)}$, where $\log_2\tau<0.235$. [Degree-ten Salem polynomial](../../solved-conjectures/research/lehmer-mahler-measure/when-two-geometric-walks-have-the-same-dyadic-relation-code.md#an-explicit-pair-and-a-certificate-for-its-true-returns)

Indeed split completely in the fixed splitting field of $P$, and reduce $\tau$ and the other roots $\beta$. For any $\beta\ne\tau$ the unit $v=\beta/\tau$ is nontorsion. The product of the absolute norms of $v^j-1$ for $1\le j\le L$ has logarithm $O_P(L^2)$, by bounding each conjugate. The same holds for $v=\tau$. Thus on $[X,2X]$ we can exclude primes where a reduction of some $\beta/\tau$ has order at most $\sqrt X/\ln X$, or $\tau$ has order at most $2\lceil\log_2(2X)\rceil^2$, at cost $o(X/\ln X)$ primes. The remaining split primes have positive relative density, and $P(xZ)$ has just one common root with $Z^q-1$, namely $1$, for all $2\le q\le\sqrt X/\ln X$. Since $p\nmid q$, the corresponding cyclic span has dimension $q-1$. For $q\le n-10$ the $q$ shifts $P,TP,\ldots,T^{q-1}P$ fit in the original width and realize that span. Finally the lattice of $\mathbb Z[\tau]$ gives $O_P(n^{10}\tau^n)$ original endpoints by bounding the archimedean coordinates. These facts distinguish the number of independent directions from the exponential count of subset sums that remains to be bounded.
