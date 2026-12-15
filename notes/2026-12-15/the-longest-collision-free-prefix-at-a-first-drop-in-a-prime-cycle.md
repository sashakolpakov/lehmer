# The longest collision-free prefix at a first drop in a prime cycle

Write $K_m(y)$ for the number of different sums of subsets of $1,y,\ldots,y^{m-1}$, with $K_0=1$. Fix a rational $1<\lambda<\sqrt2$. The following integer sequence uses only ordinary subset sums in finite cyclic groups and multiplicative orders in prime fields. The sequence is eventually zero, or it is asymptotic to a strictly positive multiple of $n$. The constant can be expressed using the first binary collision and the first crossing of the target at algebraic units.

## A count at each prime width

Use the primes $2^{n-1}<p\le2^n$, so $n=\lceil\log_2 p\rceil$ for odd primes in this interval. At each prime keep the multipliers $y\in\mathbb F_p^\times$ with

~~~math
 \mathop{\mathrm{ord}}_p(y)>n^2,\qquad
 K_{\lfloor n/2\rfloor}(y)\ge\lambda^{\lfloor n/2\rfloor},\qquad
 K_n(y)<\lambda^n.                                                     \tag{1}
~~~

For such a multiplier record the largest $l\le n$ for which $K_l(y)=2^l$. Order the recorded lengths from largest to smallest, with one entry per multiplier. Keep the entry in position $k_n=\lceil n/\lceil\log_2(2n)\rceil\rceil$, assigning zero if there are too few. Order the results for the primes from largest to smallest. Let $b_n$ be the entry in position $\lceil 2^{n-1}/n^2\rceil$, again using zero for a missing entry. In particular a small number of atypical primes or a bounded set of multipliers per prime cannot produce a positive asymptotic for $b_n$. All comparisons in (1) can be made with integers by clearing the denominator of $\lambda$.

To give the constant, take a nontorsion algebraic unit $\alpha$ at which $K_m(\alpha)<\lambda^m$ for some $m$. Put $`l(\alpha)=\max\{k:K_k(\alpha)=2^k\}`$. Let $L_\alpha(u)$ linearly interpolate $\log K_k(\alpha)$ between consecutive integers $k\ge0$. Put $s=\log\lambda$ and let $u_0(\alpha)$ be the first positive crossing of the line $su$ from above to below. It lies strictly between $m_0-1$ and $m_0$, where $m_0$ is the first passing integer width. Indeed $K_1=2$, and $\lambda^m$ is nonintegral at every positive integer $m$. Define the supremum of the empty set to be zero. Then

~~~math
 R_\lambda=\sup_\alpha \frac{l(\alpha)}{u_0(\alpha)},\qquad
       \lim_{n\to\infty}\frac{b_n}{n}=R_\lambda .                      \tag{2}
~~~

The same limit holds for the maximum recorded length divided by $n$ if the prime fields are replaced by all nontorsion algebraic units and only the two count conditions in (1) are imposed. If $R_\lambda=0$, the prime-field sequence is eventually identically zero. Otherwise, for every $0<\eta<R_\lambda$, a positive fraction of the primes in **every sufficiently large interval** above have at least $c_{\lambda,\eta} n$ different multipliers satisfying (1) and $K_{\lfloor\eta n\rfloor}(y)=2^{\lfloor\eta n\rfloor}$. These multipliers can all be chosen with a common power value, using different exponents.

## How a fixed first crossing persists at every larger scale

Write $P$ for the minimal polynomial of a fixed qualifying $\alpha$, $d=\deg P$, and $g$ for the gcd of the coordinates of $\alpha$ in the free quotient of the unit group of $\mathbb Q(\alpha)$. For every integer $a$ coprime to $g$, every root $\beta$ of $X^a-\alpha$ generates an extension of relative degree $a$. Indeed, if the relative degree is $e$, the unit norm satisfies $(N\beta)^a=\alpha^e$, so $a\mid ge$ by taking coordinates. Since $e\le a$ this gives $e=a$. Thus $P(T^a)$ is irreducible. Separating the digit positions by their residue modulo $a$ gives

~~~math
        \log K_m(\beta)=aL_\alpha(m/a),\qquad l(\beta)=a l(\alpha).   \tag{3}
~~~

For the first identity, different tuples of lane endpoints remain distinct by linear independence of $1,\beta,\ldots,\beta^{a-1}$ over $\mathbb Q(\alpha)$. Each lane has either $\lfloor m/a\rfloor$ or $\lceil m/a\rceil$ positions. For the second identity the first collision occurs just when one lane acquires position $l(\alpha)+1$, counting positions from one. Linear interpolation in (3) also shows that replacing $P$ by an irreducible substitution multiplies $u_0$ by exactly $a$. Hence the supremum in (2) is unchanged if restricted to $P$ whose nonzero exponents have gcd one.

Choose $\alpha$ with $l(\alpha)/u_0(\alpha)>\eta$. Just to the right of $u_0$ we have $L_\alpha(u)<su$, $L_\alpha(u/2)>su/2$ and $l(\alpha)/u>\eta$. Choose a closed interval of positive length there on which all three inequalities hold strictly. Its image under $u\mapsto n/u$ is an interval $I_n\subset(0,n)$ of length $c n$ for a fixed $c>0$. For all sufficiently large $n$, the strict inequalities persist with $u/2$ replaced by $\lfloor n/2\rfloor/a$ when $a\in I_n$. Formula (3) gives the two count conditions and $l(\beta)>\eta n$ whenever $a\in I_n$ is coprime to $g$. Conversely any nontorsion unit passing at width $n$ already has $u_0<n$, hence $l/n\le R_\lambda$. This proves the native limit. In particular $R_\lambda\le\log_2\lambda$, by $2^{l}\le K_n<\lambda^n$ at the passing widths used for the lower bound.

## Transfer at the natural prime width

Write $X=2^{n-1}$ and $V=\lambda^n$. Outside $X^{2\log_2\lambda+o(1)}$ primes in the interval, the full width-$`n`$ binary partition at every slow mark of order $>n^2$ is the partition of a nontorsion algebraic unit. The estimates also preserve the partition of every scalar reduction of every native slow unit in the degree range $d\le n$ at those primes. Here the partition records which binary words give equal sums, so it simultaneously gives every initial width and the first collision.

For details, the short-collision sieve supplies a list of $O(n^2V)$ monic unit factors, of degrees at most $n\log_2\lambda+2$, covering all slow marks. Outside the exceptional bound above, a covering factor at a slow mark has native count at most $2V+1$. A cyclotomic factor in this degree range has order at most twice its squared degree, below $n^2$ for all large $n$. The finite native estimate $n^{-1}\log K_n\ge (1-M^{-2})/2$ bounds the Mahler measure $M$ on the remaining list by a constant depending on $\lambda$. The number of distinct degree-at-most-$`n`$ factors of bounded measure is $\exp(O_\lambda(n/\log(2n)))$. Include **all** such unit factors with native count at most $2V+1$ and the same fixed measure bound. For each factor select one word per native endpoint. A merger between two representatives requires $p$ to divide a nonzero norm of magnitude at most $n^n M^{n-1}$. There are $O(V^2)$ pairs per factor. Excluding the prime divisors in the interval costs at most $X^{2\log_2\lambda+o(1)}$ more primes. Equality in the native field always implies equality after reduction, completing the partition test in both directions. The exceptional exponent is strictly below one. [Cover and first sieve](when-two-prime-powers-of-slow-multipliers-have-the-same-value.md#uniform-lifting-of-two-slow-powers) · [Bounded-measure count](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md) · [Finite native inequality](an-explicit-all-prime-bound-for-ordinary-binary-words.md)

For the upper bound in (2), the outer rank exceeds the number of exceptional primes for all large $n$. With an empty native list, the same argument gives $b_n=0$ from that point onwards.

For the lower bound, Chebotarev gives scalar roots $x$ of the fixed $P$ at a fraction tending to some $\delta>0$ of the primes in the interval. Apart from $n^{O_P(1)}$ primes, all those roots have order $>n^2$. Indeed a prime producing smaller order divides a nonzero norm of $\alpha^i-1$ for $i\le n^2$, bounded by $2^d M(P)^i$. At primes with $\gcd(a,p-1)=1$, each scalar root has a unique $`a`$th root $y$. For $a\in I_n$ coprime to $g$, it is a scalar root of the irreducible $P(T^a)$ with the counts in (3). Its degree is at most $n$ because $K_n(\beta)<\lambda^n<2^n$ forces a signed collision of span below $n$. Its measure equals $M(P)$ and satisfies the native bound used in the sieve. Thus, at the remaining good primes, (1) holds and the first collision occurs at exactly the native position. The order of $y$ is at least that of $x$. Distinct qualifying exponents give different multipliers. Indeed, if $y^a=y^{a'}=x$ with $a\ne a'$ in $(0,n)$, the order of $y$ divides $|a-a'|<n$.

It remains to count eligible exponents **at the same prime**. For a fixed integer $D\ge2$ let $W$ be the product of the distinct primes dividing $g$ or at most $D$. Restrict to $a\in I_n$ with $a\equiv1\pmod W$, giving $|I_n|/W+O(1)$ choices. For each prime $D<q\le n$ not dividing $W$, at most $|I_n|/(Wq)+1$ of them are multiples of $q$. The proportion of primes in $(X,2X]$ that are $1\bmod q$ is $O(1/q)$ uniformly here by Brun–Titchmarsh and the prime number theorem. The expected number of exponents lost to common factors with $p-1$ is therefore

~~~math
            O\left(\frac{|I_n|}{WD}+\log n\right).
~~~

Choose $D$ sufficiently large in terms of $\delta$ and then let $n$ grow with $W$ fixed. Markov's inequality leaves fewer than $\delta/3$ of the dyadic primes losing half their available exponents. Intersecting the others with the scalar-root primes and removing the exceptional sets leaves a fixed positive fraction. At each of them $\gg_{P,\eta}n$ distinct multipliers pass. The inner rank is $o(n)$ and the outer rank is $o(\pi(2X)-\pi(X))$. This proves (2).

## What the generating function and the finite-group test decide

Put $F_\lambda(z)=\sum_{n\ge1} b_nz^n$. The elementary bound $b_n\le n$ gives convergence for $|z|<1$. The exact real-axis asymptotic is

~~~math
                 \lim_{r\uparrow1}(1-r)^2 F_\lambda(r)=R_\lambda.     \tag{4}
~~~

Indeed $\sum n r^n=r/(1-r)^2$, and (2) bounds the tail error by an arbitrarily small multiple of this sum. Thus the series is either a polynomial or grows as $R_\lambda/(1-r)^2$ with positive leading constant. Any proof of $b_n=o(n)$ along even **one unbounded subsequence** of widths, or of a zero lower limit on the left of (4), would force the polynomial alternative.

A fixed unit enters precisely when its limiting binary rate $h=\inf_m m^{-1}\log K_m$ is below $s$, by subadditivity. The bounds $(1-M^{-2})/2\le h\le\log M$ show that existence of a rational $1<\lambda<\sqrt2$ with $R_\lambda=0$ is equivalent to a uniform positive Mahler gap. At a specified such base, vanishing already implies $M\ge\lambda$ for every nontorsion algebraic unit. The unrestricted vanishing estimate remains open. This formulation uses one ordinary binary alphabet, a fast half-width and a collision-free initial segment at the same multiplier. [Native bounds](a-finite-degree-calculation-for-the-density-of-prime-root-indices.md) · [Published finite-field equivalences, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

At $\lambda=2049/2048$ we know an explicit zero prefix for this finite-group sequence. We have $b_n=0$ for $1\le n\le 216\cdot10^{23}$. The all-prime width certificate gives $K_n(y)>\lambda^n$ under the order test in (1) throughout this interval. For example, a proved constant-coefficient recurrence of order at most $216\cdot10^{23}$ for $b_1,b_2,\ldots$, valid starting with the first block and with nonzero leading coefficient, would force $R_\lambda=0$. A recurrence for the unrestricted sequence is unknown. [All-prime width certificate](a-uniform-binary-width-from-paired-conjugates-and-radial-volumes.md)

For a positive calibration take $\lambda=45/32$ and the real root $\rho$ of $T^3-T-1$. It has $l(\rho)=3$. Its first integer crossing is at width 53, with $`K_{52}=50\,844\,706`$ and $`K_{53}=67\,376\,948`$. These values and all earlier comparisons can be reproduced by the finite automaton below. If $A=K_{52}$ and $B=K_{53}$, then

~~~math
 u_0(\rho)=52+\frac{\log A-52\log(45/32)}{\log(45/32)-\log(B/A)},
 \qquad R_{45/32}\ge\frac3{u_0(\rho)}=0.05739307629\ldots .
~~~

Consequently at a positive fraction of the primes in every sufficiently large dyadic interval, linearly many multipliers have every binary sum distinct on the first $`5.7\%`$ of the word, pass the half-width test, and drop below $(45/32)^n$ at the full width. [Exact cubic automaton](../2026-12-13/verify_finite_binary_support_minima.py)

~~~python
import sys

sys.path.insert(0, "notes/2026-12-13")
from verify_finite_binary_support_minima import plastic_lexicographic_counts

counts = [1] + plastic_lexicographic_counts(53)
assert all(32**k * counts[k] > 45**k for k in range(1, 53))
assert 32**53 * counts[53] < 45**53
assert counts[52:] == [50_844_706, 67_376_948]
~~~
