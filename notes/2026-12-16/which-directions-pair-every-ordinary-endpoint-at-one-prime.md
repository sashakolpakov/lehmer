# Which directions pair every ordinary endpoint at one prime?

Take $n=\lceil\log_2p\rceil$ at an odd prime, and let $x$ have order at least $n$. Let $S$ be the set of ordinary binary subset sums of $1,x,\ldots,x^{n-1}$, and put $K=|S+S|/|S|$. Call a point $s\in S$ isolated in a nonzero direction $v$ if both $s+v$ and $s-v$ lie outside $S$. In every original direction $v=\pm x^j$, $0\le j<n$, flipping bit $j$ gives a neighbor to every point.

Here is a converse for the actual, unweighted support. Along every sequence of eligible primes on which
~~~math
                       (\log K)\log n=o(n),
~~~
the existence of **any other direction having no isolated point** implies $|S|=p^{1-o(1)}$. There is no exceptional set of primes in this statement. More precisely, for any fixed $\eta>0$, if $|S|\le p^{1-\eta}$ on such a sequence, then all sufficiently large members have the following properties.

* The directions with no isolated point are exactly the $2n$ signed original powers. Every other nonzero direction has at least $2^{d-1}$ isolated points, where $d$ is the degree in the exact lift below.
* Every presentation $S=b+\sum_{i=1}^m\{0,v_i\}$ by nonzero residues has $m=n$. Its generators are the original powers up to individual signs and permutation.
* For any $y\ne0$, $S_n(y)$ is an affine image of $S$ precisely for $y\in\{x,-x,x^{-1},-x^{-1}\}$. The affine permutations of $S$ are exactly the identity and the complement $s\mapsto\sum_{j<n}x^j-s$.

Even **without a doubling hypothesis**, along any sequence with an extra direction pairing every point one has
~~~math
 \liminf_{p\to\infty}\frac{\log |S|}{n}\frac{\log n}{\log\log n}
                   \ \ge\ \log 2 .                                      \tag{1}
~~~
The same bound holds if there is another presentation as in the second assertion which differs in number of generators or sign classes, or an additional affine equivalence in the third assertion. The earlier affine-shape theorem gives $p^{1/2-o(1)}$ at high orders on a density-one set of primes. The small-doubling hypothesis above allows degrees going to infinity and gives exponent one on its entire domain. [Earlier affine-shape theorem](../2026-12-12/recovering-a-slow-multiplier-from-the-affine-shape-of-its-original-support.md)

## A lift of quadruples and two extra powers

Suppose $0<\eta<1$ is fixed and $|S|\le p^{1-\eta}$. The all-prime inverse from observed ordinary doubling gives a marked monic irreducible unit polynomial $P$ of degree $d\le(\log p)/w$, where $w=\eta(\log2)^2 n/(64\log K)$. Every integral relation of degree less than $n$ and coefficient-vector norm less than $e^w$ at $x$ is divisible by $P$, and conversely. Here $w/\log n\to\infty$, so in particular every relation of coefficient height at most ten lifts. Take a root $\alpha$ and let $S'$ be its native binary support at width $n$. Reduction gives a bijection $S'\to S$, preserving all equalities of differences in both directions, since such a comparison uses a polynomial of coefficient height at most two. [Protected relation box at the original width](../2026-12-15/how-far-one-ordinary-binary-doubling-lifts-the-digit-alphabet.md)

The lift is nontorsion. A cyclotomic $P$ of conductor $k$ would give $k\ge n$ since the modular order divides $k$. But $d=\varphi(k)\ge k/(1+\log_2 k)$, whereas $d=o(n/\log n)$. To see the elementary totient bound, arrange the distinct prime divisors in order. Their $i$th member is at least $i+1$, so the product of their factors $l/(l-1)$ is at most one plus their number. The function $k/(1+\log_2 k)$ is increasing for $k\ge2$.

In fact the order of $\bar x$ in $\mathbb F_p^\times/\{\pm1\}$ exceeds $n+1$. There is a monic signed collision polynomial $F$ of degree less than $n$, obtained by subtracting two different binary words with the same endpoint and adjusting the leading sign. It also vanishes at $\alpha$. If $x^k=\pm1$ with $k\le n+1$, reduce $T^k\mp1$ into degree below $n$ by subtracting shifted multiples of $F$ at the leading terms. At most two cancellations are needed and each at most doubles the coefficient height. The resulting modular relation of height at most four lifts, forcing $\alpha^k=\pm1$. This contradicts the preceding paragraph.

## Isolated points and arbitrary binary presentations

Work in the real extension of the rational power basis of $\mathbb Q(\alpha)$ and its lattice $\mathbb Z[\alpha]$. The convex hull $Z$ of $S'$ is the sum of the segments $[0,\alpha^j]$. Their directions are pairwise distinct. Indeed real proportionality of rational vectors would give $\alpha^k\in\mathbb Q$ for some positive $k$, and the only rational units are $\pm1$. Also each vector is primitive in the lattice, as multiplication by $\alpha^j$ is an integral lattice automorphism and $1$ is primitive. Every generator is an edge vector up to sign, by exposing with a covector which annihilates it and no other generator. Every edge arises this way by maximizing a covector on the individual segments.

Take $v\ne0$ outside the original sign classes. If $v$ is a difference of points of $S$, it has a unique lift $\omega$ as a difference of native points by the quadruple property. Project $Z$ along $\mathbb R\omega$. Its dimension is $d-1$ for large $p$, since $d<n$ and the power list spans the field. The projected zonotope has at least $2^{d-1}$ vertices: its normal fan refines that of a parallelotope formed by any basis of its projected generators. For each projected vertex its fiber is an exposed face parallel to $\omega$, thus a point or an edge. If it is an edge, its primitive lattice vector is one original generator up to sign. The vector $\omega$ in that direction is an integer multiple of that primitive vector. Its multiple has absolute value at least two because $v$ is outside the original sign classes. Consequently no two points in any of the selected fibers differ by $\pm\omega$. A vertex of each fiber belongs to $S'$, and its residue is isolated. If $v$ never occurs as a difference, all $|S|\ge 2^d$ points are isolated, by the first $d$ independent powers. This proves the quantitative assertion. Equivalently, the absence of isolated points means that $\{0,v\}$ is a summand of $S$: take all starting points of the occupied pairs as the other summand.

For the stronger uniqueness of presentations, lift every partial sum in a proposed presentation through the bijection, including the common translation $b$. Each step of size $v_i$ has one and the same difference lift $\omega_i\ne0$. Following the steps from $b$ for every binary choice gives $S'=b'+\sum_i\{0,\omega_i\}$ for the lift $b'$ of $b$. The convex hull is now the sum of the corresponding lattice segments. For every generator direction the total lattice length of its collinear generators equals the edge length in that direction, by exposing the edge as above. Each length in $Z$ is one. Thus precisely one generator occurs in each of the $n$ directions, with vector $\pm\alpha^j$. Reduction proves the second assertion.

If $S=b+cS_n(y)$, then the list $(cy^i)_{0\le i<n}$ must give precisely the sign classes of the original powers. In the projective multiplicative group, $\bar c$ belongs to $\langle\bar x\rangle$ and $\bar y=\bar x^a$ for some $a$. The interval $I=[0,n)$ of exponents modulo $q=\operatorname{ord}(\bar x)>n+1$ is a translate of the $n$ distinct indices $0,a,\ldots,(n-1)a$. Thus $|I\cap(I+a)|\ge n-1$. For $1\le a\le q-1$ the number lost by the translation is $\min(a,q-a,n,q-n)$, so $a=\pm1\bmod q$. Conversely independent sign flips and reversal of the original list give the claimed affine images. In the self-map case multiplication by $\bar c$ preserves $I$, which has no nonidentity translational stabilizer. Hence $c=\pm1$. The proper subset $S$ of the prime cycle has no nonzero additive period, fixing the affine translations for the two signs.

## An estimate independent of the doubling

For (1), write $g=(\log|S|)/n$. Fix $0<\delta<\log2$ and suppose $g\le(\log2-\delta)(\log\log n)/\log n$ along an unbounded sequence. The all-prime small-growth inverse provides a monic irreducible nontorsion unit polynomial $P$ at $x$ with $H=\log M(P)\le g+o(g)$ and
~~~math
 \frac dn \big(v-\log v-O(1)\big)\le g+O(g^3),
 \qquad v=\log(1/g).
~~~
In particular $d\log n/n\le\log2-\delta+o(1)$. Here $v\ge(1-o(1))\log\log n$ and $v-\log v$ is increasing for $v>1$. The absolute norm of a nonzero evaluation at $\alpha$ of a polynomial of degree at most $n+1$ and coefficient height at most four is at most $[4(n+2)]^d e^{(n+1)H}<p$ at every sufficiently large member. Reduction to zero at $x$ would make this nonzero integer norm divisible by $p$. Thus each such relation lifts, giving the quadruple property and excluding $x^k=\pm1$ through $k=n+1$ directly. The preceding arguments apply and contradict each stated exception. This proves (1). [Joint degree and height bound at every small-growth prime](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)
