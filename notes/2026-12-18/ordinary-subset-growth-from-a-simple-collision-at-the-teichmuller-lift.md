# Ordinary subset growth from a simple collision at the Teichmüller lift

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, and let $x$ in $\mathbb F_p^\times$ have order $r\ge n$. Let $Y_n(x)$ count the distinct subset sums of $1,x,\ldots,x^{n-1}$ and set $g=(\ln Y_n(x))/n$. Write $\omega\in\mathbb Z_p$ for the unique $r$-th root of unity reducing to $x$. It has exact order $r$. For every positive integer $j$, its residue modulo $p^j$ is $a^{p^{j-1}}\bmod p^j$ for any integer representative $a$ of $x$. Indeed $a/\omega\in1+p\mathbb Z_p$, and $\omega^p=\omega$.

Fix $A>0$ and $B\ge2$. Suppose a nonzero integer polynomial $W$ of exponent span at most $An$ and coefficient one-norm at most $B$ satisfies

~~~math
                  W(x)=0,\qquad W'(x)\ne0\quad\bmod p .
~~~

Put $k=v_p(W(\omega))$, allowing $k=\infty$ for an exact zero. The derivative condition is invariant under removal of initial powers of $T$, as is $k$.

**Theorem.** For all sufficiently large primes satisfying these hypotheses,

~~~math
              \frac{\ln Y_n(x)}n\ \gg_{A,B}
                        \ \min\!\left(1,\frac{kn}{r}\right).               \tag{1}
~~~

In particular a collision persisting to precision $j\ge\eta r/n$ gives at least $\exp(c_{A,B,\eta}n)$ distinct ordinary sums at the original multiplier. Certifying divisibility by $p^j$ suffices. There is no need to find the exact depth or decide whether it is infinite.

For any fixed $\epsilon>0$, along sequences with $r\ge n^{1+\epsilon}$ and $g\to0$, the depth is eventually finite and

~~~math
                 g\ \ge\ (2\ln2-o(1))\frac{kn}{\varphi(r)}.              \tag{2}
~~~

Thus even at composite orders, $k\ge\eta\varphi(r)/n$ suffices for a uniform positive rate in this range. A simple collision persisting to that precision need not be known at an arbitrary multiplier.

## The resultant at the original prime

After removing the initial monomial take $\deg W\le An$. For sufficiently small $g$, the marked inverse supplies a monic irreducible unit polynomial $P$ with $P(x)=0\bmod p$. Its roots are nontorsion, its degree $d$ satisfies $d/n\ll g/\ln(1/g)$, and $H=\ln M(P)\le g+O(e^{-c/g})$ for an absolute $c>0$. It is reciprocal for sufficiently small $g$ by the lower bound for nonreciprocal Mahler measure. [Marked inverse, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

If $P$ did not divide $W$, their nonzero integer resultant would be a multiple of $p$. Bounding $W$ at each conjugate gives its log absolute value at most $d\ln B+AnH<\ln p$ once $g$ is sufficiently small in terms of $A,B$. Hence $W=PU$ with $U\in\mathbb Z[T]$. At $x$ the product rule gives $W'(x)=P'(x)U(x)\bmod p$, so $U(\omega)$ is a $p$-adic unit. Thus $v_p(P(\omega))=k$. Exact vanishing would make $\omega$ a root of the irreducible nontorsion polynomial $P$, which is impossible since $\omega^r=1$. A test with $k=\infty$ therefore puts $g$ above the small-$`g`$ range.

Let $`L_r=\ln\|\Phi_r\|_1`$, where $\Phi_r$ is the $r$-th cyclotomic polynomial. Both $T^r-1$ and $\Phi_r$ split over $\mathbb Z_p$ into distinct roots, since $r\mid p-1$. Each contains $\omega,\omega^{-1}$, which are distinct for $r>2$. Reciprocity gives equal valuations $k$ at those two roots, and every remaining factor in the product of evaluations of $P$ is integral at $p$. The resultants are nonzero. Bounding $T^r-1$ and $\Phi_r$ at each complex root of $P$ gives respectively

~~~math
       2k\ln p\le rH+d\ln2,\qquad
       2k\ln p\le\varphi(r)H+dL_r.                                     \tag{3}
~~~

The first inequality and $n\le r$ give $kn/r\ll g$ throughout the small-$`g`$ range. Above that range $g$ already has a positive lower bound depending only on $A,B$. This proves (1).

For (2), one has $L_r=r^{o(1)}$ as an upper bound. Indeed take $\rho=1-1/r$ in the Möbius product for $\Phi_r$. Each $|1-z^m|$ with $m\mid r$ lies between $1/r$ and $2$ on $|z|=\rho$. Thus $|\Phi_r(z)|\le(2r)^{\tau(r)}$, where $\tau(r)$ is the divisor count. Cauchy's coefficient bound costs at most $\rho^{-r}(r+1)$ on summing, and $\tau(r)=r^{o(1)}$. Also $\varphi(r)=r^{1-o(1)}$, for example from $r/\varphi(r)\le 2^{\omega_0(r)}\le\tau(r)$ with $\omega_0(r)$ the number of distinct prime factors. Consequently $nL_r/\varphi(r)=o(1)$ uniformly for $r\ge n^{1+\epsilon}$. In this range $\varphi(r)>An$ eventually, so the degree alone also excludes $\Phi_r\mid W$ and $k=\infty$. The second error term $dL_r$ in (3) is $o(g\varphi(r))$. Use $H\le(1+o(1))g$ and $(\ln p)/n\to\ln2$ to obtain (2).

## Dense signed collisions on a density-one set of primes

There is a single set of primes of relative density one on which (1) and (2) hold for **every** simple collision between two ordinary width-$`n`$ binary words, allowing all $n$ sites to differ. In (1) the implied constant here is absolute. The multiplier and the pair of words may both be selected after seeing the prime.

Indeed choose the exceptional-set parameter $t=1/2$ in the simultaneous bounded-digit lifting theorem. At sufficiently small $g$ the same marked $P$ used above lies in its sieved list. Every nonzero signed difference $W$ of two width-$`n`$ words satisfies the theorem's size condition $g\log_2 3\le1/2$, independently of its weight. All such collisions are therefore divisible by $P$. At each simple collision, the unit-cofactor argument and both inequalities in (3) apply unchanged. The excluded dyadic count $\exp(n/2+O(n/\ln n))$ is negligible among the primes between $2^{n-1}$ and $2^n$. [Simultaneous lifting theorem and the catalogue it covers](../2026-12-17/simultaneously-lifting-all-bounded-digit-collisions-at-a-slow-prime.md#counting-native-evaluations)

## How often a bounded-weight witness can reach the required precision

For fixed $A,B,\eta,\epsilon>0$, consider primes $X<p<2X$ with $X=2^{n-1}$ and orders $n^{1+\epsilon}\le r\le R$. The number of these primes admitting any nonzero integer word of span at most $An$ and one-norm at most $B$ with $v_p(W(\omega))\ge\eta\varphi(r)/n$ is $O_{A,B,\eta}(n^{\lfloor B\rfloor}R)$ for sufficiently large $n$ depending also on $\epsilon$. Simplicity is unnecessary for this count. In particular bounded-weight witnesses of that depth through order $X^{1-\delta}$ occur on a relative-density-zero set of primes in this range for each fixed $\delta>0$.

After removing the initial monomial there are $O_{A,B}(n^{\lfloor B\rfloor})$ choices of $W$. Here $\varphi(r)>An$ for large $n$, so $\Phi_r$ cannot divide $W$. Evaluating $W$ on the primitive complex roots gives $\ln|\mathrm{Res}(W,\Phi_r)|\le\varphi(r)\ln B$. Each contributing prime divides this nonzero integer to a power whose logarithmic contribution is at least $(\eta\ln2-o(1))\varphi(r)$. There are therefore only boundedly many such primes per pair $(W,r)$. Sum over the pairs and apply the prime number theorem for the density claim. What can be forced with dense collision words remains open.
