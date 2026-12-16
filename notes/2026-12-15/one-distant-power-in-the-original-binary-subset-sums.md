# One distant power in the original binary subset sums

For an odd prime $`p`$, set $`n=\lceil\log_2p\rceil`$. For $`x\in\mathbb F_p^\times`$ write $`S_n(x)=\{\sum_{i=0}^{n-1}\epsilon_i x^i:\epsilon_i\in\{0,1\}\}`$ and $`Y=|S_n(x)|`$. There are an absolute $`C>0`$ and a set of primes of relative natural density one on which the following implication holds simultaneously for every $`x`$ of order at least $`n`$ and every sufficiently large $`p`$.

~~~math
 \left.
 \begin{gathered}
 n-1+4n\log_2 n<u\le p^{1/4},\qquad u\in\mathbb Z,\\
 x^u\in S_n(x)
 \end{gathered}
 \right\}
 \quad\Longrightarrow\quad
 Y>\sqrt p\,\exp\!\left(-C\frac{\log p}{\log\log p}\right).
 \tag{1}
~~~

The membership test permits every choice of a binary word at the original width. The exponent can be chosen after the prime and multiplier. More generally, fix $`0<\delta<1/2`$ and $`\kappa>0`$ with $`\delta+2\kappa<1`$. On a density-one set of primes, a hit in the same lower range through $`p^\kappa`$ forces $`Y>p^\delta`$.

## Which powers a native word can represent

Let $`P`$ be the monic irreducible polynomial of a nontorsion algebraic unit $`\alpha`$ of degree $`d<n`$. Let $`R`$ be the largest modulus of its conjugates. Dimitrov's bound applied to $`T^dP(1/T)`$, whose constant term is one, gives $`\log R\ge(\log 2)/(4d)`$. At a conjugate of modulus $`R`$, a binary word of width $`n`$ has absolute value at most $`nR^{n-1}`$. Consequently

~~~math
 \alpha^u\in S_n(\alpha)\quad\Longrightarrow\quad
 u\le n-1+\frac{\log n}{\log R}\le n-1+4d\log_2 n.                      \tag{2}
~~~

Here $`u`$ is a nonnegative integer. [Dimitrov, *The Schinzel–Zassenhaus conjecture*](https://annals.math.princeton.edu/articles/22975)

If $`P`$ is reciprocal and has a positive real root $`r`$, its reciprocal $`1/r`$ is also a root. For $`\alpha^u=\sum_{i\in I}\alpha^i`$, multiplying the identities at these two roots yields

~~~math
 1=\left(\sum_{i\in I}r^i\right)\left(\sum_{i\in I}r^{-i}\right)\ge |I|^2.
~~~

Thus $`I`$ consists of a single exponent and nontorsion gives $`u\in I\subset[0,n)`$. This includes every Salem source. On the primes constructed below, a single hit with $`n\le u\le p^{1/4}`$ at a multiplier below the right-hand threshold in (1) therefore excludes **every** such source in the bounded-measure catalogue for that multiplier.

## The endpoint sieve

Work on $`X<p\le2X`$ for dyadic $`X`$, and put $`L=\log X`$. The square-root inverse theorem supplies absolute constants $`H_0,C_0`$ with the following properties. Outside $`O(X/(L\log L))`$ primes, every nonzero $`x`$ whose inverse fair collision probability at width $`\lfloor\log_2p\rfloor`$ is at most $`\sqrt p/(\sqrt{\log p}\,\log\log p)`$ is marked by a monic irreducible unit polynomial $`P`$ of degree less than $`n`$ and $`H=\log M(P)\le H_0`$. Here marking means $`P(x)=0\bmod p`$. There are at most $`\exp(C_0 L/\log L)`$ possible polynomials on the dyad. The inverse collision probability at the shorter width is at most the shorter support size and hence at most $`Y`$. [Square-root inverse and bounded-measure catalogue](../2026-12-11/four-of-six-consecutive-powers-give-a-multiplier-with-many-binary-sums.md#transfer-from-a-complex-conjugate-to-the-finite-field)

Discard also the $`o(X/L)`$ primes at which some divisor $`r\ge n`$ of $`p-1`$ has $`\varphi(r)\le n`$. For a cyclotomic factor in the catalogue the conductor is at most $`2n^2<p`$, so its reduction has exactly that order. On the retained primes an eligible marked root thus has a nontorsion source. [Totient exclusion on shifted primes](the-typical-binary-collision-exponent-at-every-exact-order.md#the-first-moment-within-one-order)

Fix a support bound $`B\ge1`$ and an upper exponent $`R_0\ge1`$ on the dyad. For each nontorsion catalogue polynomial take $`\alpha=T\bmod P`$ and compute the first width $`j\le n`$ at which $`|S_j(\alpha)|>B`$, stopping at $`n`$ if no such width exists. The support at the stopping width has size at most $`2B`$, since adjoining one bit can at most double it. Choose one word polynomial for each distinct native endpoint there. Delete primes dividing the norm of a nonzero difference of two representatives. Its log absolute norm is at most $`d\log(2n)+(n-1)H`$, by the coefficient one-norm and the product over conjugates. After this deletion the reduction at every marked root is injective on that endpoint set. If $`Y\le B`$, a crossing is impossible, even at width $`n`$. A noncrossing catalogue source therefore gives the full original endpoint partition exactly. This stopping argument also applies to wider digit alphabets. [Earlier endpoint sieve for a growing digit alphabet](../../research/lehmer-mahler-measure/exact-word-relations-from-a-reflected-resultant-bound.md#exact-partitions-on-almost-all-primes-at-the-original-allowance)

For every noncrossing source compare its at most $`B`$ representative words $`W`$ with every monomial $`T^u`$ for $`0\le u\le R_0`$. When $`W(\alpha)-\alpha^u\ne0`$, its absolute norm is a nonzero integer and

~~~math
 \log|N(W(\alpha)-\alpha^u)|\le d\log(n+1)+\max(n-1,u)H.
~~~

A modular equality at any marked root makes $`p`$ divide this integer. Delete all such prime divisors in the dyad. Counting the two norm sieves together, the number of additional primes excluded is at most

~~~math
 \frac{O(1)\exp(C_0L/\log L)}{L}
 \left[B^2 n\log(2n)+B\{(R_0+1)n\log(2n)+(R_0+1)^2\}\right].          \tag{3}
~~~

Thus at every remaining eligible slow multiplier, each power hit through $`R_0`$ lifts at every catalogue polynomial marking it. This covers all word representations because the endpoint partition already agrees.

Take $`B=\sqrt X\exp(-A L/\log L)`$ and $`R_0=\lfloor(2X)^{1/4}\rfloor`$, with $`A>C_0+2`$. The bound (3) is $`o(X/L)`$ and $`B`$ lies below the inverse theorem's threshold throughout the dyad. Equation (2) excludes the indicated hits when $`Y\le B`$. Absorbing the dyad endpoints into $`C`$ proves (1). For the power-scale version use $`B=(2X)^\delta`$ and $`R_0=\lfloor(2X)^\kappa\rfloor`$. The strict inequalities $`2\delta<1`$ and $`\delta+2\kappa<1`$ bound (3) by $`o(X/L)`$. In both versions the dyadic deletion bounds imply relative density one.

## A bound on the multiplication table of the nonzero endpoints

At the cube-root threshold the same argument gives a test involving only the original endpoint set and its products. On a density-one set of primes, if $`x`$ is eligible and $`Y\le p^{1/3}\exp(-C'\log p/\log\log p)`$ with a sufficiently large absolute $`C'`$, there are real numbers $`h_y`$, indexed by $`y\in S_n(x)\setminus\{0\}`$, satisfying simultaneously

~~~math
 h_1=0,\qquad h_x=1,\qquad h_y\le n-1+4n\log_2 n,\qquad
 h_{y_1y_2}=h_{y_1}+h_{y_2}\quad(y_1,y_2,y_1y_2\in S_n(x)\setminus\{0\}).
~~~

Indeed use $`B=X^{1/3}\exp(-A L/\log L)`$ in the same endpoint-partition sieve. Additionally sieve all nonzero native differences $`W_1W_2-W_3`$ for representatives of noncrossing sources. There are at most $`B^3`$ per source and each log absolute norm is $`O(n\log(2n))`$. The additional prime count is at most $`O(\exp(C_0L/\log L)B^3n\log(2n)/L)=o(X/L)`$. All modular product equalities among endpoints now lift, including every equality specified after inspecting the table. At a conjugate of largest modulus take $`h_y=\log|W_y(\alpha)|/\log R`$ with evaluation at that conjugate. Endpoint injectivity identifies $`1,x`$ with $`1,\alpha`$ and makes this independent of representatives. Inequality (2)'s embedding estimate gives the cap. Infeasibility of this finite system of real linear constraints therefore forces the original support above the stated threshold.

At a reciprocal source with positive conjugates $`r>1,1/r`$ one may take $`h_y=(\log W_y(r)-\log W_y(1/r))/(2\log r)`$. Both evaluations are positive for a nonempty word, and the inequalities $`r^{-i}\le r^i\le r^{2(n-1)}r^{-i}`$ at each occupied site give $`0\le h_y\le n-1`$. The unrestricted growth question remains open when the distant powers all miss and the displayed linear system is feasible.
