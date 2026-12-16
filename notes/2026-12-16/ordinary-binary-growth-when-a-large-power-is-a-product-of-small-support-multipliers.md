# Ordinary binary growth when a large power is a product of small-support multipliers

For an odd prime $p$, put $n=\lceil\log_2 p\rceil$. For $z\in\mathbb F_p^\times$ write $Y_n(z)$ for the number of subset sums of $1,z,\ldots,z^{n-1}$. There is a single set of primes of relative density one with the following property. At each sufficiently large retained prime, choose any positive integers $t$, $h\le p$, any signs $\sigma_i$, and any nonzero residues $x,y_1,\ldots,y_t$ satisfying

~~~math
                             x^h=\prod_{i=1}^t y_i^{\sigma_i}.
~~~

Put $B=\prod_iY_n(y_i)$. At any integer width

~~~math
          1\le m\le \min\{n,\lfloor h/(4t)\rfloor,
                                      \varphi(\operatorname{ord}_p x)\}
~~~

one has, for an absolute constant $C$,

~~~math
                  \frac1{Y_n(x)}
                    \le 2^{-m}+\frac{C n^4(4n)^t h^2}{p}\, B .          \tag{1}
~~~

Thus small auxiliary supports give a lower bound for the original ordinary subset sums. For example, fix $t$, $c>0$ and $\epsilon>0$. If $\varphi(\operatorname{ord}_p x)\ge n$, $cn\le h=p^{o(1)}$ and $B\le p^{1-\epsilon}$, then

~~~math
                        Y_n(x)\ge p^{\,\min(c/(4t),\epsilon)-o(1)}.
~~~

In particular, at $4tn\le h=p^{o(1)}$, an auxiliary product $p^{o(1)}$ forces $p^{1-o(1)}$ original sums. For $h\le p^\theta$, the factor $h^2$ in (1) costs at most $2\theta$ in the exponent. The factor $(4n)^t$ costs $p^{o(1)}$ whenever $t=o(n/\ln n)$. The estimate itself permits every $t$, every multiplicative order of each auxiliary residue and repeated residues.

There is a stronger conclusion for a band of exponents. Suppose $1\le J\le p/2$ is an integer and at least $fJ$ integers $h\in[J,2J]$ admit such a factorization with $t$ factors and auxiliary product at most $B$. The factors and their signs can differ at every successful $h$. With the same cutoff on $m$ using $J$ in place of $h$, one has

~~~math
                   \frac1{Y_n(x)}
                     \le 2^{-m}+\frac{C n^4(4n)^t J}{fp}\, B .         \tag{2}
~~~

For example, if $Y_n(x)\le p^\lambda$, $m=n$, $J=p^{\theta+o(1)}$, $t=o(n/\ln n)$, and $\lambda+\theta+\beta<1$, at most a fraction $p^{-(1-\lambda-\theta-\beta)+o(1)}$ of the exponents allow even one factorization with $B\le p^\beta$. Taking $t=1$ counts the strides at which $Y_n(x^h)\le p^\beta$. The bound is uniform also for the choice of multiple arbitrary factors after seeing $h$. Whether every potentially slow original multiplier admits a factorization that gives an absolute positive exponent in (1) or (2) remains open.

## Why the tensor determinant is nonzero

Write $u_k(z)$ for the probability that two independent uniform binary words of width $k$ are different and have the same value at $z$. This is their ordinary collision probability minus $2^{-k}$. Reversing both words and multiplying by $z^{1-k}$ gives $u_k(z^{-1})=u_k(z)$, as well as $Y_k(z^{-1})=Y_k(z)$. We may therefore take all signs positive. The house of an algebraic number is the maximum modulus of its conjugates.

Sample independently a pair of words of width $m$ for the original mark and a pair of width $n$ for each auxiliary mark. If a pair consists of identical words, its contribution to the events defining $u$ is zero. For each remaining pair remove the initial monomial and leading sign from its nonzero difference. The resulting $F_i$ is monic with integer coefficients in $\{-1,0,1\}$ and constant coefficient $\pm1$. If it is constant it has no reduction roots. Every complex root and its inverse have modulus strictly less than two. Indeed at modulus at least two the leading monomial strictly exceeds the sum of the moduli of all lower monomials, and the reversed polynomial has the same property.

Remove all cyclotomic factors of the polynomial for the original mark, retaining the remaining monic factor $F_0^\circ$ with multiplicities. For any admissible $m$, this still vanishes at $x$ whenever the initial difference vanishes there. If a removed $\Phi_a$ vanished at $x$, then $\operatorname{ord}_p x\mid a$ because $\Phi_a$ divides $T^a-1$. This implies $\varphi(\operatorname{ord}_p x)\le\varphi(a)=\deg\Phi_a<m$, a contradiction even if $p\mid a$. No factors are removed at the auxiliary marks. The existence of an admissible $x$ forces $\deg F_0^\circ\ge1$ for any draw contributing to a collision there. A draw with constant $F_0^\circ$ may therefore be discarded.

Write $P_0=F_0^\circ$, $P_i=F_i$ for $1\le i\le t$, and $d_i=\deg P_i$. In the free integral tensor product $\bigotimes_{i=0}^t \mathbb Z[T_i]/(P_i)$ consider the determinant of multiplication by $T_0^h-\prod_{i=1}^t T_i$. Its complex value is the product of $\alpha^h-\prod_i\beta_i$ over the full tuple of complex roots of the polynomials, including multiplicities. This follows by triangularizing the multiplication matrices in each variable. For every such tuple, Dimitrov's house bound gives an embedding sending the nontorsion unit $\alpha$ to a conjugate of modulus at least $2^{1/(4\deg\alpha)}$. Extend this embedding to the number field of the whole tuple. Since $h\ge4tm$ and $\deg\alpha<m$, the image of $\alpha^h$ has modulus greater than $2^t$. Every image of the auxiliary product has modulus strictly less than $2^t$. This proves that the determinant $A$ is a nonzero rational integer. [Dimitrov, *The Schinzel–Zassenhaus conjecture*](https://annals.math.princeton.edu/articles/22975)

For each prime, every admissible tuple of reduction roots with $x^h=\prod_i y_i$ defines an evaluation on the tensor product modulo $p$. Evaluations at distinct tuples are linearly independent by interpolation on their distinct coordinates over $\mathbb F_p$. Each kills the image of the multiplication map. Smith normal form shows that $p$ raised to the number of such tuples divides $A$. In particular this counts repeated auxiliary marks correctly and allows repeated roots in the reduced polynomials.

Let $D=\prod_{i=0}^t d_i$. Bounding each archimedean factor by twice the product of the truncated moduli gives

~~~math
 \ln|A|\le D\ln2+
          h\frac D{d_0}\ln M(P_0)
          +\sum_{i=1}^t\frac D{d_i}\ln M(P_i).
~~~

Each word difference has measure at most $\sqrt n$ by Jensen's inequality and Parseval on the unit circle; removing cyclotomic factors preserves measure. In particular $\ln|A|\le n^{t+1}\ln2+(h+t)n^t(\ln n)/2$. On a dyad $X=2^{n-1}<p<2X$ put

~~~math
 S_p(t,h,m)=
 \sum_{\substack{x,y_1,\ldots,y_t\ne0,\ x^h=\prod_i y_i\\
                            \varphi(\operatorname{ord}_p x)\ge m}}
                       u_m(x)\prod_{i=1}^t u_n(y_i).
~~~

The expectation of the number of contributing tuples equals $S_p$ by independence. Taking expectations in the divisibility bound gives, whenever $2\le m\le n$ and $4tm\le h$,

~~~math
             \sum_{X<p<2X}(\ln p) S_p(t,h,m)
                    \le n^{t+1}\ln2+(h+t)n^t(\ln n)/2.                \tag{3}
~~~

At $m=1$ there is no nonzero word difference vanishing at a nonzero mark, so $S_p(t,h,1)=0$ and (3) also holds. The earlier multiplicative tensor bound used a rational coefficient with a nonzero finite valuation to prove nonvanishing. The present archimedean bound handles coefficient one and places the conclusion at the original multiplier. [Earlier tensor bound, equation (2)](../2026-12-11/binary-growth-at-rational-multiples-of-products-of-slow-multipliers.md#a-finite-inequality-for-arbitrary-binary-supports)

## One exceptional set and the support estimates

For $1\le h\le2X$ sum (3) over all admissible $m$ and all $t\ge1$, with weight $(2n)^{-t}h^{-2}$. The right-hand side is $O(n^2\ln n)$: at most $n$ widths occur, $\sum_{h\le2X}h^{-1}=O(n)$, and $\sum_{t\ge1}(1+t)2^{-t}$ is bounded. Dividing by $\ln X$ bounds the unweighted prime sum by $O(n\ln n)$. Outside $O(X/n^2)$ primes on the dyad the full weighted sum at a single prime is at most $C n^4/p$, by Markov's inequality. The prime number theorem on dyads gives a relative-density-one set. The exceptional set has already accounted for all the parameters in (1) and (2).

Fix one retained prime. A single tuple contributes at most $C n^4(2n)^t h^2/p$ to the unweighted sum. Suppose first that all $Y_n(y_i)\le2^{n-1}$. Cauchy–Schwarz on the respective fibers gives $u_n(y_i)\ge1/Y_n(y_i)-2^{-n}\ge1/(2Y_n(y_i))$, and $1/Y_n(x)\le1/Y_m(x)\le u_m(x)+2^{-m}$. This proves (1). If some auxiliary support exceeds $2^{n-1}$ the second term of (1) already exceeds one on enlarging $C$.

For (2) keep just one tuple for each successful $h$. If $B\ge2^{n-1}$ the claimed upper bound is again immediate. Otherwise every chosen auxiliary support is at most $2^{n-1}$ and the product of its $u_n$ factors is at least $2^{-t}/B$. The total across $fJ$ or more exponents is thus at least $fJ\,u_m(x)2^{-t}/B$. The weighted bound above puts this total at most $C n^4(2n)^t(2J)^2/p$. Enlarging the absolute constant gives (2).

## Large exponents on the auxiliary multipliers

Suppose $x^h=\prod_{i=1}^t y_i^{e_i}$ with nonzero integers $e_i$. Write $a_i=|e_i|$, $E=\sum_i a_i$ and $W=\prod_i v(a_i)$, where $v(a)=2^k(k+1)(k+2)$ for $2^k\le a<2^{k+1}$. On a single relative-density-one set, (1) still holds with the two changes

~~~math
              m\le\lfloor h/(4E)\rfloor,\qquad B\ \longmapsto\ WB .
~~~

Here $B=\prod_iY_n(y_i)$ has one factor for each auxiliary input, regardless of the magnitude of its exponent. In particular, if $x^h=y^e$, $h/|e|\ge cn$, $h=p^{o(1)}$, $\varphi(\operatorname{ord}_p x)\ge n$ and $Y_n(y)\le p^{1-\epsilon}$, then $Y_n(x)\ge p^{\min(c/4,\epsilon)-o(1)}$. This applies to a growing $|e|$. In the band estimate (2), $E$ can be replaced by a common upper bound over the successful factorizations, and $B$ by a common upper bound on $W\prod_iY_n(y_i)$. The exponent tuples themselves may then depend on $h$.

Indeed after inverting the negatively marked residues, multiply by $T_0^h-\prod_i T_i^{a_i}$ on the very same integral tensor product. At the chosen archimedean embedding, the auxiliary product has modulus strictly less than $2^E$, which is exceeded by the powered original root when $4Em\le h$. In the determinant norm estimate the $i$th auxiliary measure acquires the factor $a_i$. Thus (3) has $h+E$ in place of $h+t$, bounded by $2h$ throughout the range. In the weighted dyadic sum insert the additional weight $1/W$ for each positive exponent tuple. Its sum over all tuples for a given $t$ is one since the $2^k$ exponents in each dyadic block contribute $1/[(k+1)(k+2)]$ to $\sum_{a\ge1}1/v(a)=1$. In particular each exponent costs at most $O(a\ln^2(2a))$. All subsequent bounds follow as before. For (2), choose one tuple for each successful $h$ and keep its actual $1/W$ weight when summing the lower bounds. Taking the intersection with the earlier prime set proves all the claims together.
