# Ordinary binary growth from scattered visits over a power of the prime

Let $p$ be an $n$-bit prime and $x\in\mathbb F_p^\times$ have order at least $n$. Write

~~~math
        A_n(x)=\sum_{i=0}^{n-1}\{0,x^i\},\qquad u=(\ln2)/68.
~~~

Only the first $n$ powers enter this count. The following sufficient test for exponential growth can look much farther along the orbit.

## Five visits

Fix $\theta>0,\gamma>0$ with $\frac32\theta+4\gamma<1$. Outside at most $2^{(3\theta/2+4\gamma+o(1))n}$ primes of bit length $n$, the following holds for every eligible $x$.

**If any five positions in any window of $\lfloor p^\gamma\rfloor$ consecutive powers have values in one arithmetic progression of length at most $p^\theta$ in the prime field, then**

~~~math
                              |A_n(x)|>2^{n/68}.                       \tag{1}
~~~

The start of the window, positions, translation and common difference are all free. We count positions. In particular for length $\lfloor\sqrt p\rfloor$ one may use $\gamma=1/17$, giving an exceptional exponent $67/68$. For $\theta=3/5$ one may use $\gamma=1/50$.

The earlier [five-site exclusion](../2026-12-14/testing-binary-growth-when-every-dilated-interval-meets-at-most-four-powers.md) used one fixed algebraic unit and a double-logarithmic window to restrict the inputs needed in a growth conjecture. Here the exceptional set is common to all multipliers, and the conclusion is an exponential estimate for the original full bit length. The [dense visit theorem](../2026-12-13/dense-visits-to-bounded-rank-progressions-force-exponential-binary-growth.md) required a positive fraction of a logarithmic window.

## Arbitrary sets with bounded doubling

Fix $k\ge1$ integral, $2^k\le K<2^{k+1}$ and $0<\theta<1$. Write $H_a$ for the minimum positive log Mahler measure of an algebraic unit of degree at most $a$, with infinity for an empty class. Choose an integer $r$ and a real $\gamma>0$ satisfying

~~~math
        r>\frac{k}{1-\theta},\qquad
                 \sigma=\frac{r\theta}{r-k}+(r+1)\gamma<1 .            \tag{2}
~~~

There is a constant $N=N(K,r)$ such that outside at most $2^{(\sigma+o(1))n}$ primes of bit length $n$, simultaneously for every eligible $x$, the following holds.

Suppose $B\subseteq\mathbb F_p$ satisfies $|B|\le p^\theta$ and $|B+B|\le K|B|$. If $x^i$ visits $B$ at least $N$ times in any window of $\lfloor p^\gamma\rfloor$ consecutive positions, then

~~~math
          \boxed{\displaystyle
                   \frac1n\ln|A_n(x)|\ge\min(u,H_{r-1}).}             \tag{3}
~~~

The right side is strictly positive. For a progression of rank at most $k$ and product of side lengths at most $p^\theta$, a bound $N$ depending only on $r$ suffices. In this version at $k=1,r=3$ we can take $N=5$ as in (1).

When $k/(1-\theta)$ is not integral, take $r=\lceil k/(1-\theta)\rceil$. Then (3) is sharp up to the cutoff $u$, even if the required visits are consecutive. More precisely, let $v_n$ be the minimum log rate over the inputs with the stated visits on the remaining primes, with infinity for an empty minimum. Then

~~~math
                         \lim_{n\to\infty}\min(u,v_n)
                                       =\min(u,H_{r-1}).               \tag{4}
~~~

This also holds after excluding any additional set of primes of relative density zero.

## A simultaneous sieve for differences at scattered positions

Only consider $|A_n(x)|\le 2^{n/68}$. By the [all-prime inverse theorem](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) there is a nontorsion algebraic unit $\alpha$ with monic minimal polynomial $P$ of degree $d\le n/40$, with $P(x)=0\bmod p$ and

~~~math
                  nH+0.38d\le \ln|A_n(x)|,\qquad H=\ln M(P)\lt u.        \tag{5}
~~~

By the [bounded-measure polynomial count (1)](a-linear-height-bound-for-the-logarithm-of-the-polynomial-count.md) there are at most $\exp(O(n/\ln n))$ such polynomials on the whole dyad. This allows a common prime exclusion.

Fix any constant $C\ge1$ and consider all

~~~math
      W=\lceil2^{\gamma n}\rceil,\qquad
      F(T)=\sum_{i=1}^r c_i(T^{e_i}-1),\qquad
          1\le e_i\le W,\qquad |c_i|\le C2^{n\theta/(r-k)}
~~~

with integer exponents and coefficients. For each $P$ and each such $F$ with $F(\alpha)\ne0$, discard the $n$-bit prime divisors of its nonzero integer norm. We have

~~~math
  \ln\left|N_{\mathbb Q(\alpha)/\mathbb Q} F(\alpha)\right|
       \le d\ln(2rC2^{n\theta/(r-k)})+W H
       \ll_{r,C} n^2+W .
~~~

There are at most $2^{(r\gamma+r\theta/(r-k))n+O_{r,C}(1)}$ choices of $F$. Thus the number of discarded primes is at most $2^{(\sigma+o(1))n}$. At the remaining primes $F(x)=0$ implies $F(\alpha)=0$ for every such test. Notice that one more factor of window length was paid in the norm estimate.

## Using the volume of a single progression

For a set $B$ in (3) there is a cover by $M=O_K(1)$ translates of one progression of rank at most $k$ and product of side lengths $O_K(p^\theta)$. Indeed translate $B$ to contain zero. The [elementary growth estimate (4)](a-bounded-number-of-decompositions-across-every-cut.md#from-bounded-doubling-to-a-finite-list) gives $|qB|\ll_K q^{K^5}|B|$. Take $q=\lfloor p^{(1-\theta)/(2K^5)}\rfloor$. Then $|qB|=o(p)$, and the [small character lemma and integer cover](the-longest-geometric-progression-in-a-set-of-small-doubling.md#two-consequences-of-bounded-doubling) apply without change. In particular the character dilates $B$ into the centered interval of radius $p/16$, preserving its doubling in the integers. The integer cover uses the strict inequality $K<2^{k+1}$. Reduce it back modulo $p$ and undo the translation and dilation. If the set is already the stated progression, just take $M=1$.

Take any $r+1$ visiting indices $i_0<\cdots<i_r$ lying in one translate. In the field subtract the anchor value $x^{i_0}$ from each of the others and divide by it. The differences $x^{e_j}-1$ with $e_j=i_j-i_0$ lie in a symmetric progression of rank at most $k$ with product of side lengths $O_K(p^\theta)$. All combinations of these differences with coefficients in $[0,L]$ occupy at most $O_{K,r}(L^k p^\theta)$ residues, by enlarging the parameter box by a factor $rL$.

Take $L=\lfloor C p^{\theta/(r-k)}\rfloor$ with $C=C(K,r)$ sufficiently large. There are $(L+1)^r$ tuples, more than this upper bound. Subtract two with the same reading and use the sieve. The resulting nonzero coefficient vector witnesses rational affine dependence of the $r+1$ original powers of $\alpha$, after restoring the anchor. Consequently **all** the powers of $\alpha$ at the visiting indices for this translate have rational affine span of dimension at most $r-1$. This application only tests $r$ offsets even for arbitrarily long lists of visits.

## From affine dependence to degree

Group the conjugates of $\alpha$ by equality up to a root of unity and let $D$ be the number of classes. If $D\ge r$, choose $r$ representatives $\lambda_1,\ldots,\lambda_r$ and add the base $\lambda_0=1$. Project the affine span through the chosen embeddings. A nonzero affine functional on $r$ coordinates vanishes on its image, so the visiting exponents for one translate satisfy

~~~math
                      \sum_{j=0}^r b_j\lambda_j^i=0
~~~

with fixed algebraic coefficients, not all zero. There are at most $J(r)$ such exponents, independently of the coefficients and field. Indeed at each exponent choose a minimal vanishing subsum containing a fixed nonzero term. Divide by that term. The tuples of ratios of powers lie in a multiplicative group of rank at most one, and any ratio determines $i$ because all quotients of distinct bases are nontorsion. Apply the [unit equation theorem of Evertse, Schlickewei and Schmidt](https://annals.math.princeton.edu/2002/155-3/p04) to the nondegenerate solutions and sum over the finitely many choices of subsum. A two-term subsum admits at most one exponent directly.

With $N=M J(r)+1$, some translate must exceed that bound, hence $D\le r-1$.

The product of the members of the class containing $\alpha$ is a nontorsion unit of degree $D$ and log measure $H$. Indeed all classes have equal size by Galois transitivity. The products are distinct, since equality would make the quotient of representatives torsion, and are permuted transitively. The moduli within a class are the same so that the sum of the positive log moduli is unchanged. This proves (3) by (5).

For (1), Smyth's [nonreciprocal bound](https://arxiv.org/pdf/1211.3110#page=2) implies that the polynomial in (5) is reciprocal. Its conjugacy classes modulo torsion come in distinct inverse pairs. If $D=2$, the class product would be a quadratic nontorsion unit, of measure at least the golden ratio by its integral trace and norm. This contradicts $H<u$, so $D\ge4$. The [plane bound for reciprocal units](../2026-12-14/testing-binary-growth-when-every-dilated-interval-meets-at-most-four-powers.md#why-four-powers-are-the-most-that-can-lie-in-a-plane) gives at most four powers in a rational affine plane, by using two distinct inverse pairs of embeddings. With $k=1,r=3$ the sieve placed all visits in such a plane, proving (1).

## Sharpness away from integer thresholds

It suffices to treat $H_{r-1}<u$. Choose a unit $\alpha$ attaining this minimum with degree $d\le r-1<k/(1-\theta)$. Put $l=\min(k,d)$. Then $1-l/d<\theta$. By the [fixed-field prime argument](a-bounded-number-of-decompositions-across-every-cut.md#counting-and-reducing-to-a-prime), a positive fraction of primes at each sufficiently large bit length have a reduction of $\alpha$ of order at least $n$. This permits both exceptional sets in (4). At such primes the binary count has log rate at most $H_{r-1}+o(1)$ by the [embedding bound (6)](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#uniform-binary-counts-at-the-measure-cutoff) and reduction.

Here is a progression containing even the first $\lfloor c n\rfloor$ powers for some fixed $c>0$. Choose $0<\delta<1/d$ so that $1-l/d+l\delta<\theta$. Use the [kernel basis and projection argument](the-longest-geometric-progression-in-a-set-of-small-doubling.md#lattices-for-the-powers) without rescaling the embeddings. In detail, the kernel of reduction on $\mathbb Z[\alpha]$ has covolume comparable to $p$ and shortest length at least $p^{1/d}$ by the norm. It has a basis with all lengths comparable to $p^{1/d}$ and inverse matrix of norm $O_\alpha(p^{-1/d})$. In these coordinates the order is a lattice containing $\mathbb Z^d$ with covering radius $O_\alpha(p^{-1/d})$.

Project onto the first $l$ coordinates. The projected lattice $\Lambda$ still has that covering-radius bound, so cannot equal $\mathbb Z^l$. The induced map on the quotient of prime order is therefore an isomorphism onto $\Lambda/\mathbb Z^l$. The covolume of $\Lambda$ is $1/p$. By the same basis estimates there is a basis $b_i$ of $\Lambda$ with

~~~math
                |b_i|\ll_\alpha p^{-1/d},\qquad
                \prod_i|b_i|\asymp_\alpha 1/p .
~~~

For $c$ sufficiently small all the first $\lfloor cn\rfloor$ powers have embedding lengths $O_\alpha(p^{\delta/2})$. Their projected coordinates in the basis $b_i$ are therefore $O_\alpha(p^{-1/d+\delta/2}/|b_i|)$ by Cramer's rule.

Take the box of integer coefficients of absolute value at most $p^{-1/d+\delta}/|b_i|$ on axis $i$. It maps injectively modulo $\mathbb Z^l$ by its vanishing Euclidean diameter. It contains those powers, has size $O_\alpha(p^{1-l/d+l\delta})\le p^\theta$ and has doubling at most $2^l$. Pull it back by the quotient isomorphism. This gives the required set and finishes (4).

The uniform lower bound in (3) still depends on the rank through the finite degree minimum. The proof gives no absolute lower bound as that rank tends to infinity.
