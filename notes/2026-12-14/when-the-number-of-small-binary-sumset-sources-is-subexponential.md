# When the number of small binary sumset sources is subexponential

Let $Y_n(\alpha)$ count the distinct values of $\sum_{0\le i<n}b_i\alpha^i$ with $`b_i\in\{0,1\}`$. For integers $1\le K<2^n$, let $D(n,K)$ be the sum of the degrees of the distinct monic minimal polynomials of nontorsion algebraic units with $Y_n(\alpha)\le K$. Write $D_{\rm rec}$ for the same sum restricted to reciprocal polynomials.

For every sequence of such thresholds $K_n$, the following three conditions are equivalent:

~~~math
\begin{aligned}
 &\log(1+D(n,K_n))=o(n),
 \\ &\log(1+D_{\rm rec}(n,K_n))=o(n),
 \\ &\log\frac{1}{1-K_n/2^n}=o(n).
\end{aligned}
~~~

Thus even a missing fraction of $\exp(-\sqrt n)$ leaves a subexponential list of possible sources. An exponentially small missing fraction on a subsequence permits exponentially many reciprocal sources on that subsequence. At a prescribed threshold $K\to\infty$, **a single width $w=\lceil\log_2 K\rceil+1$ gives one list of total degree $K^{o(1)}$ that covers every width $n\ge w$**. Indeed $K/2^w\le1/2$, $w=O(\log K)$, and the supports increase with width. Factoring all nonzero signed differences at width $w$ and filtering by their exact binary counts constructs the list. The reflection test uses fewer input polynomials at its longer width. [Reflected search](a-finite-reciprocal-catalogue-for-small-binary-sumsets.md)

At every sufficiently large prime $p$, put $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$. Among all multipliers in $\mathbb F_p^\times$ of order at least $\lceil\log_2p\rceil$, at most $\exp(o(a))=(\log p)^{o(1)}$ have at most $2^a(1-e^{-\sqrt a})$ distinct ordinary binary sums. The same upper count holds for any prescribed missing fraction $0<\delta_a<1$ with $\log(1/\delta_a)=o(a)$. Indeed each colliding multiplier is a root modulo $p$ of a nontorsion signed-word factor with exactly the same binary partition at width $a$. A factor contributes at most its degree many field roots. Apply the first condition with $K_a=\lfloor 2^a(1-\delta_a)\rfloor$ whenever $K_a\ge1$. [Native partition at every eligible prime](the-exact-binary-count-at-all-but-one-prime-root-of-a-residue.md#lifting-a-collision-at-a-root)

## A collision forces either bounded measure or a sparse signed relation

Fix a contributing polynomial $P$, let $d=\deg P$ and write $M=M(P)$ for its multiplicative Mahler measure. Since a collision occurs, $d<n$. A nonzero signed relation is a polynomial $W$ of degree below $n$ with coefficients $0,1,-1$ and $P\mid W$. Let $s$ be the smallest number of nonzero coefficients in such a relation. Set $E=2^n/K-1>0$ and $\vartheta(t)=\sum_{j\in\mathbb Z}\exp(-t j^2)$. Then

~~~math
  E\le 2^{-s/2}\,
       \vartheta\bigl((\log2)M^2/2\bigr)^{n-d}.                       \tag{1}
~~~

Indeed $2^{n-\mathrm{wt}(W)}$ ordered pairs of binary words give exactly the difference $W$. Cauchy–Schwarz on the endpoint counts gives at least $2^{2n}/K$ equal pairs, including $2^n$ identical pairs. Dividing by $2^n$ shows that the sum of $2^{-\mathrm{wt}(W)}$ over nonzero signed relations is at least $E$. Extract $2^{-s/2}$ and majorize the remaining weights by summing $`\exp(-t\|W\|_2^2)`$ over **all** integer relation vectors, including zero, with $t=(\log2)/2$. A signed vector satisfies $`\|W\|_2^2=\mathrm{wt}(W)`$.

The relation lattice has the ordered integral basis $P,XP,\ldots,X^{n-d-1}P$ by monic division. Subtracting any real linear combination of earlier vectors from a basis vector leaves $P$ times a monic polynomial. Its coefficient two-norm is at least its Mahler measure, which is at least $M$. Thus every Gram–Schmidt length is at least $M$. In orthogonalized coordinates, sum the coefficient of the first basis vector while the later coefficients are fixed, then continue in that order. At each step Poisson summation bounds a shifted one-dimensional Gaussian sum by the centered sum, at most $\vartheta(tM^2)$. This proves (1). [Gaussian bound for the shift lattice](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md#a-bound-for-all-supports-at-once)

Under the third condition, $\log^+(1/E)=o(n)$ since $E\ge1-K_n/2^n$, where $\log^+x=\max(0,\log x)$. For any fixed $B>1$, (1) implies, uniformly over all contributing $P$ with $M>B$,

~~~math
 \frac{s}{n}\le \rho(B)+o(1),\qquad
 \rho(B)=\frac{2}{\log2}\log\vartheta\bigl((\log2)B^2/2\bigr).
~~~

Here $\rho(B)\to0$. For each fixed $B$, the total degree from $M\le B$ is at most $n\exp(O_B(n/\log(2n)))$ by the bounded-measure polynomial count. For $B$ sufficiently large, all other sources divide one of at most $\sum_{j\le2\rho(B)n}\binom nj2^j$ nonzero signed polynomials, each of degree below $n$. The logarithm of this number divided by $n$ is at most $H(2\rho(B))+2\rho(B)\log2+o(1)$, with $H(u)=-u\log u-(1-u)\log(1-u)$. First take the limit superior over $n$, then let $B\to\infty$. This proves the first condition, which implies the second by inclusion. [Count at fixed Mahler measure](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

## Exponentially many reciprocal sources when the missing fraction is too small

Set $\delta=1-K/2^n$ and $b=\log_2(1/\delta)$. As $b\to\infty$, one has the quantitative lower bounds

~~~math
 \log_2 D_{\rm rec}(n,K)\ \ge
 \max\left\{(3/2-o(1))\min(n/2,b),\quad
              (\log_2 3-o(1))\min(n/2,3b/4)\right\}.                   \tag{2}
~~~

A signed relation of weight $s\le b$ among the first $n$ positions puts its source on the list. Indeed its $2^{n-s}$ pairs of binary words are disjoint as unordered pairs: the digits on the nonzero positions distinguish the two members and the other digits distinguish different pairs. Thus $Y_n\le2^n-2^{n-s}\le K$, including when several collapsed pairs have the same value.

For $q=2$ or $3$, the norm-one subgroup of $\mathbb F_{q^{2m}}^\times$ over $\mathbb F_{q^m}$ has order $q^m+1$. Its intersection with $\mathbb F_{q^m}$ has at most two elements. Any other element of degree below $2m$ belongs to $\mathbb F_{q^{2m/\ell}}$ for some odd prime $\ell\mid m$, because maximal proper subfields correspond to prime divisors of $2m$. Their union contains at most $(\log_2(2m))q^{2m/3}$ elements. The remaining elements have degree $2m$ and their $q^m$-power is their inverse. Each Frobenius orbit therefore gives a monic self-reciprocal irreducible of degree $2m$ with constant term one. There are at least $(1-o(1))q^m/(2m)$ such polynomials.

For $q=2$, let $h=\min(n/2,b)$ and $m=\lfloor h-4h^{2/3}\rfloor$. A self-reciprocal binary polynomial has $m-1$ freely chosen inner coefficient pairs and one central coefficient. By the binomial tail bound, at most $O(2^m\exp(-c m^{1/3}))$ of these polynomials have a number of nonzero inner pairs outside $(m-1)/2\pm m^{2/3}$. Discard them. Independently lift each nonzero inner pair to $+1,+1$ or $-1,-1$, keeping the ends equal to one and the center unchanged. Each of the remaining irreducibles gives at least $2^{m/2-o(m)}$ distinct integral lifts. Every lift is irreducible by reduction, is reciprocal, and supplies a signed relation of width $2m+1\le n$ and weight at most $m+2m^{2/3}+2\le b$.

For $q=3$, take $h=\min(n/2,3b/4)$ and $m=\lfloor h-4h^{2/3}\rfloor$. In the ternary coefficient lists each inner pair is nonzero with probability $2/3$. The same binomial bound discards only $o(3^m/m)$ lists with more than $2(m-1)/3+m^{2/3}$ nonzero inner pairs. Lift each residue coefficient to its unique representative in $`\{-1,0,1\}`$. The resulting reciprocal lifts are irreducible, their width is at most $n$, and their weight is at most $4m/3+2m^{2/3}+3\le b$.

At either degree only $O(m^2)$ lifts can be cyclotomic, since $\varphi(j)=2m$ implies $j\le 2(2m)^2$. Indeed the factors $\varphi(p^a)^2/p^a=p^{a-2}(p-1)^2$ are at least one at every odd prime and at least one half at two. Removing cyclotomic lifts proves (2). If the third condition of the theorem fails then $b\gg n$ on a subsequence, so (2) contradicts the second condition there. This proves the converse. The criterion counts the possible sources. A uniform positive exponent for binary sums at each individual nontorsion source remains open.

## Many high-order square multipliers at the same prime

The subexponential upper count at the natural width can exceed every polynomial in that width. For every sufficiently large $X$, put $A=\lfloor\log_2\lceil\log_2 X\rceil\rfloor$ and $L=\lfloor A/(\log A)^2\rfloor$. At a proportion $\gg1/L$ of the primes $X<p<2X$ there are at least

~~~math
               \exp\bigl((1/\log 2-o(1))(\log A)^2\bigr)
~~~

distinct square multipliers $x$ of order greater than $\sqrt p$ whose ordinary binary counts, at $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$, satisfy

~~~math
         \varphi^a \le Y_a(x)\le 2^a\exp(-c(\log A)^2),
               \qquad \varphi=(1+\sqrt 5)/2,                           \tag{3}
~~~

for an absolute $c>0$. Here $a$ equals $A$ or $A+1$. These examples retain a positive binary exponent even though a vanishing fraction of the full support survives.

Let $m=\lfloor\log_2 A-4\log_2\log A\rfloor$ and choose any $m$-element subset $S$ of the even integers in $[4,L]$. There is a unique $r=r_S$ in $(\varphi,2)$ satisfying

~~~math
                      1=r^{-1}+r^{-2}+\sum_{j\in S} r^{-j}.
~~~

The right side decreases strictly, exceeds one at $\varphi$, and is below one at two. Distinct $S$ give distinct $r$: at a common root the largest differing term of two finite sums of powers of $r^{-2}<1/2$ strictly dominates all smaller terms. Clearing denominators with $r^{\max S}$ gives a monic signed relation $F_S$ of weight $m+3$, unit constant term and degree at most $L$. Every root has modulus at most $r_S$ by the triangle inequality in this equation. Thus $r_S$ is the largest conjugate modulus of its own minimal polynomial $P_S$, so these polynomials are distinct. Parseval gives $M(P_S)\le\sqrt{m+3}$. The number $N$ of choices has $\log N=(1/\log2+o(1))(\log A)^2$ by the binomial count with $L/2+O(1)$ available indices.

There are at least $a-L$ translations of the support of $F_S$ into the first $a$ positions. Selecting one removes at most $(m+3)^2$ possible translations whose supports meet it, since an intersecting pair of translates determines an offset in the support difference set. Greedy selection gives at least $(a-L)/(m+3)^2$ disjoint copies. On each copy two binary patterns have equal sums, leaving at most $2^{m+3}-1$ values. The joint support is at most the product of these block sizes and the unrestricted bits on the other sites. This proves the upper bound in (3) wherever the relation holds, since $2^{-m}\ge(\log A)^4/A$ and $m=O(\log A)$. At the real root $r$ the sorted binary sums have largest gap at most one. Inductively the next list adjoins the translate by $r^j$ of the current list, whose maximum is $1+\cdots+r^{j-1}\ge r^j-1$ for $r<2$. Hence $Y_a(r)\ge 1+\sum_{j<a}r^j\ge r^a$.

For a fixed $S$, take the number field $E=\mathbb Q(\sqrt r)$ of degree $D\le2L$. The minimal polynomial of $\sqrt r$ divides $P_S(T^2)$, of the same Mahler measure as $P_S$. The Vandermonde bound gives $\log(3|\Delta_E|)+D\log(2D)=O(L\log L)=o(A)$. Since $A\asymp\log\log X$, the uniform degree-one prime count gives $\gg X/(L\log X)$ rational primes in the dyad at which $\sqrt r$ has a scalar reduction $y$. Then $x=y^2$ is a square reduction of $r$. Every signed difference of width $a$ that is nonzero at $r$ stays nonzero there: its norm has absolute value at most $a^L M(P_S)^a<X$. Thus the native binary partition, including the lower bound in (3), survives. [Uniform degree-one count and partition transfer](../2026-12-13/realizing-the-worst-weighted-subset-masks-in-every-prime-dyad.md#an-effective-count-of-degree-one-reductions)

To retain orders greater than $\sqrt p$, take $J=\lfloor\sqrt X/\log X\rfloor$. For this $S$, all primes where any reduction of $r$ has order at most $J$ divide the product of the nonzero norms of $r^j-1$ for $1\le j\le J$. Its log magnitude is at most $JL\log2+J(J+1)\log M(P_S)/2$. Dividing by $\log X$ shows that these primes cost $o(X/(L\log X))$ uniformly in $S$. By Ford's shifted-prime divisor bound, the number of primes $X<p<2X$ with any divisor of $p-1$ in $(J,\sqrt{2X}]$ is at most $X/(\log X)^{1+\kappa-o(1)}$ for an absolute $\kappa>0$, again $o(X/(L\log X))$. [Divisor-window estimate and its dyadic application](the-exact-binary-count-at-all-but-one-prime-root-of-a-residue.md#a-finite-minimum-attained-at-the-prescribed-prime-width) · [Ford, Corollary 2 and Theorem 6](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf)

At any retained prime, distinct $P_S,P_{S'}$ have distinct reducing roots. Their resultant is a nonzero integer with log absolute value at most $L^2\log 2+L\log(m+3)<\log X$, by bounding each difference of two complex roots. Choose one good scalar per contributing source and prime. Summing over the sources gives $\gg NX/(L\log X)$ incidences, with at most $N$ at any one prime. Since the dyad has $O(X/\log X)$ primes, a proportion $\gg1/L$ of them have $\gg N/L$ incidences. This gives (3) for the stated number of distinct square multipliers.

At the near-full threshold from the opening prime-field bound there are even more examples. Keep $A,L$ and take $m=\lfloor\sqrt A/\log2\rfloor-3$. Now one relation suffices: its missing fraction is at least $2^{-(m+3)}\ge e^{-\sqrt A}\ge e^{-\sqrt a}$. Its measure still obeys $\log M(P_S)=O(\log A)$, so the same discriminant, order and resultant estimates apply. The binomial count gives $\log N=(1/(2\log2)+o(1))\sqrt A\log A$, since $\log(L/m)=(1/2+o(1))\log A$. Thus at a proportion $\gg1/L$ of the primes in every large dyad, at least $\exp((1/(2\log2)-o(1))\sqrt A\log A)$ distinct squares of order greater than $\sqrt p$ have $\varphi^a\le Y_a(x)\le2^a(1-e^{-\sqrt a})$.
