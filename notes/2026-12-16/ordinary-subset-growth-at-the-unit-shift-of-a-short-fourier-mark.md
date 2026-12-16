# Ordinary subset growth at the unit shift of a short Fourier mark

Put $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$ and $e(t)=\exp(2\pi i t)$. For a multiplier $x$ of order at least $n$ in $\mathbb F_p^\times$, write

~~~math
 E=-\log\!\left(p^{-1}\#\{\xi:\ |\sum_{j<a}e(\xi x^j/p)|\ge a-1\}\right),
 \qquad u=\frac1n\log|\{\sum_{j<n}\epsilon_j(1+x)^j:\epsilon_j\in\{0,1\}\}|.
~~~

All powers start at zero and unmarked logarithms are natural. Along **every** sequence of such primes tending to infinity with $E=o(a)$, let $d$ be the degree of the short marked unit at $x$ specified below. Then

~~~math
 \liminf\frac{d\,u}{\log d}\ge\frac{\log2}{J},\qquad
 J=\int_0^1\log^+|1+e(t)|\,dt=0.3230659\ldots .                        \tag{1}
~~~

In particular $u a/(\log a)^2\to\infty$. This uses the full $n$ binary positions at $1+x$ and imposes no order condition there. It improves the scale $1/d$ obtainable by protecting an initial collision-free segment of length comparable with $n/d$. A previous fixed-curve result gives stronger growth on density-one primes. Here the lower bound holds along every qualifying prime sequence. [First collision at a shifted power](the-first-ordinary-binary-collision-at-a-shifted-power-of-a-slow-multiplier.md) · [Fixed-curve theorem on density-one primes](finitely-many-source-pairs-for-slow-ordinary-binary-words-on-a-fixed-curve.md)

There is a fixed positive ordinary exponent on a class defined by a relative field degree. If $u\to0$, a unit $\gamma$ marking $1+x$, recovered from its actual ordinary support below, has the following restriction for **every** choice of conjugates reducing compatibly above $p$. Set

~~~math
 r=[\mathbb Q(\alpha,\gamma):\mathbb Q(\gamma)],\qquad
                 \alpha\bmod\mathfrak p=x,\quad\gamma\bmod\mathfrak p=1+x.
~~~

Then $r\to\infty$ and $\liminf ru/\log r\ge(\log2)/J$. In particular if such recovered marks have $r\le B$ for a fixed $B$, their full ordinary supports have size at least $\exp(c_B n)$ for some $c_B>0$ as $E/a\to0$ and $p\to\infty$. The conclusion about $r$ also holds for any unit $\gamma$ satisfying the degree and height estimates (2) at the indicated residue. Bound (1) itself allows $u\to0$.

## The two marked degrees

The short Fourier inverse supplies a monic irreducible polynomial $P$, a nontorsion unit root $\alpha$, and $P(x)=0\bmod p$. Its degree $d\to\infty$ satisfies $d\log a=o(a)$, and $H(\alpha)=\log M(\alpha)\to0$. Such a marked monic irreducible is unique among degrees below $a$ and measures tending to one by the elementary resultant bound. In particular $x\ne-1$ at large primes. [Short marked unit and degree bound](independent-short-fourier-phases-at-unusually-slow-binary-multipliers.md#a-sharper-bound-when-the-observed-fourier-count-is-subexponential-in-loss)

For (1) it suffices to work on a subsequence with $u\to0$ since $d/\log d\to\infty$. The ordinary measured-rank inverse produces a monic irreducible unit polynomial with a root $\gamma$ specializing to $y=1+x$. Its degree $D$ and logarithmic Mahler measure satisfy

~~~math
        H(\gamma)=O(u),\qquad
        D\le(1+o(1))\frac{nu}{\log(1/u)} .                               \tag{2}
~~~

Here the unit may be cyclotomic. To see why no order assumption on $y$ is required, take $b$ to be the largest number of its original positions with all binary sums distinct. Then $b\log2\le nu$. The measured-rank construction gives a primitive marked divisor of the small-slope polynomial of degree $O(b)$, with $H(\gamma)=O(b/n)$. It bounds the number of native values of the $n$ binary words above each modular endpoint by $\exp(n\eta)$, $\eta=O(e^{-c/u})$. In that construction the order condition is introduced only to discard cyclotomic divisors after the marked factor and the fiber bound are available. Explicitly, the slope parameter there is $(\log p-nu)/b-\log\log(2n/b)-C\gg n/b$, and the fiber loss per digit is $O((1+w)e^{-2w})$ at that parameter $w$. [Measured-rank construction before excluding cyclotomics](../../research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#a-lattice-cutoff-from-the-measured-rank) · [Fiber estimate in terms of the observed support](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width)

For clarity, take $k=\lfloor n/D\rfloor$ disjoint bases of $\mathbb Q(\gamma)$ furnished by consecutive powers. Their ordinary support has size at least $(1+k)^D$. In any rational vector list the number of binary sums is at least the number of independent sublists: adding a nonzero vector gains a point on every occupied parallel line, and one can induct on deletion of the vector and on projection along it. From $k$ disjoint bases the ordered independent choices of length $i$ number at least $k^iD(D-1)\cdots(D-i+1)$. Divide by $i!$ and sum over $i$. Thus $(D/n)\log(1+k)\le u+\eta$. The preliminary $D=O(un)$ gives $\log(1+k)\ge\log(1/u)-O(1)$, proving the second assertion in (2). [Independent sublists of disjoint bases](../../research/lehmer-mahler-measure/palindromic-binary-blocks-multiply-without-spacers-at-reciprocal-units.md#a-necessary-starting-length-for-full-palindrome-alphabets)

## A norm in the common field

Choose compatible conjugates of both sources at a fixed prime above $p$. They exist since each specified root of the respective monic reduction is the reduction of some root in the algebraic closure at that prime. Write $K=\mathbb Q(\alpha,\gamma)$, so $[K:\mathbb Q]=rD$ and $r\le d$. Both coordinates have absolute Weil heights tending to zero. Their pairs form a strict sequence for torus equidistribution: for any fixed $(i,j)\in\mathbb Z^2\setminus\{(0,0)\}$, a relation $\alpha^i\gamma^j=1$ would give $x^i(1+x)^j=1$. Clearing the denominators in $T^i(1+T)^j-1$ gives a fixed nonzero integer polynomial $F$. It is nonzero since the rational function has divisors at $0$ and $-1$ of orders $i$ and $j$. As $d\to\infty$, $F(\alpha)\ne0$ eventually. The integer norm of this value would be divisible by $p$, although its logarithm in absolute value is at most $d\log\|F\|_1+(\deg F)H(\alpha)<\log p$. Every proper algebraic subgroup of the two-torus imposes a nonzero monomial relation of this kind.

Bilu's theorem now gives convergence of the joint conjugate measures to the product Haar measure on the unit circles. This step counts embeddings of the common field and permits arbitrary intersections between the two coordinate fields. The algebraic integer $\gamma-1-\alpha$ is nonzero eventually: individual equidistribution gives $h(1+\alpha)\to J>0$ while $h(\gamma)\to0$. Its norm is a nonzero multiple of $p$ by the compatible reduction. On the other hand

~~~math
 \limsup\frac{1}{rD}\log|N_{K/\mathbb Q}(\gamma-1-\alpha)|
 \le \int_0^1\int_0^1\log|e(t)-1-e(s)|\,dt\,ds=J.                    \tag{3}
~~~

Indeed $\log|w-1-z|-\log^+|z|-\log^+|w|$ is upper semicontinuous, possibly $-\infty$, and bounded above by $\log3$. Truncating from below, applying weak convergence, and then decreasing the truncation proves the upper limit. The means of the two subtracted terms tend to zero since the coordinates are algebraic units of vanishing height. The Haar integral equals $J$ by Jensen's circle formula. [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf#page=1) · [Individual shifted height limit](the-near-maximal-frequency-count-after-a-modular-transformation-of-the-multiplier.md#the-short-marked-unit-and-its-transformed-measure)

Equations (2) and (3) give $ru\ge((\log2)/J-o(1))\log(1/u)$. This forces $r\to\infty$. On any subsequence on which $ru/\log r$ stays bounded one has $\log(1/u)\ge\log r-\log\log r-O(1)$, proving the asserted relative-degree bound. The bounded-$r$ implication follows by contradiction against a sequence $u\to0$ with the same cap $B$. Using $r\le d$ and monotonicity of $t/\log t$ proves (1). Finally $d=o(a/\log a)$, so $(a/(\log a)^2)(\log d/d)\to\infty$, by splitting at $d=\sqrt a$.

## A positive exponent from a modular gcd at the first collision

There is a separate finite test giving an absolute positive rate at $y=1+x$ on the same sequences. Let $L$ be the least degree of a nonzero signed polynomial $V$ with $V(y)=0\bmod p$ and unit constant coefficient. Such $V$ exists with $L<n$ by $2^n>p$ at odd primes, trimming the first nonzero term if needed. The first $L$ powers have all $2^L$ binary sums distinct. For any such shortest relation compute

~~~math
                     s=\deg\gcd_{\mathbb F_p[T]}(V(T),P(T-1)).
~~~

If $s/d\ge\eta>0$ then

~~~math
               \liminf u\ \ge\ \eta\frac{(\log2)^2}{J}.               \tag{4}
~~~

Indeed one conjugate $z$ of $\alpha$ lies in the open disk $|1+z|<1/2$ for all sufficiently large sequence indices. This follows from equidistribution since that disk cuts an open arc on the circle. No signed polynomial with constant coefficient $\pm1$ vanishes at $1+z$, by comparison with the geometric series for its higher terms. Multiplication by $V$ on $\mathbb Z[T]/(P(T-1))$ therefore has nonzero integer determinant of absolute value $|N(V(1+\alpha))|$. Its cokernel modulo $p$ has dimension $s$, so Smith normal form gives

~~~math
 s\log p\le\log|N(V(1+\alpha))|
        \le d\log(n+1)+L\,\log M(1+\alpha)
        =d\log(n+1)+Ld(J+o(1)).
~~~

Since $u\ge L\log 2/n$ and $\log(n+1)=o(n)$, this proves (4). In particular a limiting fraction exceeding $J/\log2$ is impossible. The test involves the original residue and a polynomial gcd, with no factor selection at the companion. For $s=1$, the full-width estimate (1) is stronger than this individual shortest-relation comparison. [Resultant divisibility by the degree of the residue gcd](../2026-12-13/full-binary-partition-lifting-at-twice-the-resultant-degree-threshold.md#consequence-for-reductions)
