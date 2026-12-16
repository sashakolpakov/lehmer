# The least modular level detected by the parity of ordinary binary supports

Let $p$ be an odd prime, $x\in\mathbb F_p^\times$, and write

~~~math
 Y_j(x)=\left|\left\{\sum_{i=0}^{j-1}\epsilon_i x^i:
                         \epsilon_i\in\{0,1\}\right\}\right|,
 \qquad n=\lceil\log_2 p\rceil,\quad Q=\ln p,\quad g=\frac{\ln Y_n(x)}n .
~~~

For a prime $q$, let $J_q$ be the first power of $q$ at which $Y_j(x)$ is odd. This counts lengths starting at one. These powers always exist. For each nonempty finite set $B$ of **odd** primes, the parity of the ordinary supports determines a section of a weight-two Eisenstein form whose least modular level is exactly

~~~math
                              \prod_{q\in B} J_q .                       \tag{1}
~~~

There is a set of primes of relative density one with the following property. Along every sequence from this set with $p\to\infty$, $\operatorname{ord}_p(x)\ge n$ and $g\to0$, **each fixed prime** $q$, including two, satisfies

~~~math
                         \liminf \frac{J_q g}{\ln p}\ \ge\ 1.            \tag{2}
~~~

Thus for fixed odd $q$ the exact modular level in (1) gives an original-width lower bound $\ln Y_n(x)\ge(1-o(1))n\ln p/J_q$ in the slow regime. In particular, on this set of primes, $J_q\le Cn$ forces a positive original exponential rate depending only on $C,q$. For *any* two distinct primes $q,\ell$, even if both vary, (2) holds with $\max(J_q,J_\ell)$ in place of $J_q$. A deterministic estimate below gives (2) at **all** primes when $g\ln n=o(\ln(1/g))$.

## The exact section from the support counts

Put $c_m=\mathbf1_{Y_m(x)\ {\rm even}}$, $A_k=\sum_{m\mid k}m c_m$, and let $B^*$ be the positive integers supported on $B$, including one. Formula (1) concerns the coefficients $A_k$ at every $k\in B^*$. Some holomorphic weight-two form at the displayed level has positive-index integral coefficients and matches them as integers. For every holomorphic form on $\Gamma_1(N)$ of integer weight at least two with integral positive-index coefficients, even a match merely modulo two forces the product in (1) to divide $N$.

Indeed the reflection $z\mapsto \sum_{i<m}x^i-z$ permutes the support. Its size is odd exactly when the fixed point is attained, equivalently when some polynomial $R(T)=\sum_{i<m}e_iT^i$ with every $e_i\in\{-1,1\}$ satisfies $R(x)=0$. Concatenating two such signed words of lengths $u,v$ gives one of length $u+v$. An odd support at $u$ therefore forces odd support at every multiple of $u$. Thus $S=\{m:c_m=1\}$ is divisor-closed and contains one. It is finite since adjoining one bit increases the support size by at least one until it fills the field. In fact a nonempty proper subset of $\mathbb F_p$ is different from its translate by $x^i\ne0$, so the union with that translate is larger. Consequently $Y_j=p$ for $j\ge p-1$.

For each $q\in B$ the first omitted $q$-power of the divisor-closed selector is precisely $J_q$. The local necessity in the conductor theorem applies because the series of $A_{q^i}\bmod 2$ is $(1+\cdots+T^{b-1})/(1-T)$ for $J_q=q^b$. Its degree at infinity is $b-2$. The local series of any such modular form has degree at infinity at most $v_q(N)-2$. For existence, let $R_B=\prod_{q\in B}q$, let $V_q f(z)=f(qz)$, and use

~~~math
  E_B=-\frac1{24}\prod_{q\in B}(1-qV_q)E_2,\qquad
  f_B(z)=\sum_{m\in S\cap B^*} m E_B(mz).
~~~

The first form has coefficient one at every $k\in B^*$. The second has coefficient $A_k$ there and level dividing $R_B\operatorname{lcm}(S\cap B^*)=\prod_{q\in B}J_q$. This proves (1). The definition of $J_2$ is also useful for (2). Formula (1) uses odd level primes. [Local conductor bound, Eisenstein construction and references](the-least-modular-level-of-prime-power-sections-of-the-first-drop-series.md#every-exponent-in-the-level-is-necessary)

For a single odd prime $q$ write $J_q=q^b$. The matching form and the generating function of the matched integer coefficients have simple expressions. With $E_2$ normalized to have constant term one, they are
~~~math
 \frac{J_q E_2(J_q z)-E_2(z)}{24},
 \qquad
 \sum_{a\ge0} A_{q^a}T^a
       =\frac{1-(qT)^b}{(1-T)(1-qT)}.
~~~
The matching form follows by telescoping the oldforms in $f_B$. The numerator in the local series deletes exactly the contributions from lengths $q^b,q^{b+1},\ldots$. In particular the three-power section determines $J_3$ from the integer coefficients and determines the same least level from their parities. A match on all odd indices at once would require every odd prime to divide the level by (1). Thus each finite set of prime-power sections has an exact modular realization, while the global series at this fixed $p,x$ has no such finite-level parity match.

## Every signed return up to a growing width

For sufficiently small $g$, the all-prime inverse theorem gives a monic irreducible nontorsion unit polynomial $P$ with $P(x)=0\bmod p$, degree $d\le n$, logarithmic measure $H=\ln M(P)$ and root $\alpha$. There are absolute constants $C,c>0$ such that the same $P$ satisfies

~~~math
 \ln Y_n(\alpha)\le n(g+Ce^{-c/g}),\qquad
 H+\frac dn(v-\ln v-C)\le g+Cg^3,\qquad v=\ln(1/g).
                                                                    \tag{3}
~~~

In particular $H\to0$, and $d\to\infty$ along every slow sequence. At bounded degree there are finitely many monic polynomials of measure at most two and every nontorsion unit has positive logarithmic measure. [Inverse theorem, equations (1) and (4)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width)

We prove that on one set of primes of relative density one the modular and algebraic word supports have **exactly the same parity** at all integers

~~~math
 1\le j\le \frac{Q-C_1 n/\ln(2+n)}{g+Ce^{-c/g}}-n                 \tag{4}
~~~

for an absolute $C_1$. In fact every individual signed word of these lengths vanishing at $x$ vanishes at $\alpha$. The converse follows by reducing its polynomial modulo $P$ and $p$. Applying the reflection argument in the characteristic-zero field gives the parity assertion.

To see this, fix a dyad $X<p\le2X$ and write $L=\ln X$. All possible polynomials from (3) have $d=O(L)$ and $H\le1$ for small $g$. Their number is at most $\exp(C_2 L/\ln L)$ by the bounded-measure polynomial count. For each such $P$ and each $1\le j\le 10L^2$ with $Y_j(\alpha)\le X\exp(-C_3 L/\ln L)$, choose one signed word per **nonzero algebraic value** at that width. There are at most $Y_j(\alpha)$ such representatives, because signed values are an affine image of the ordinary binary values. Two representatives of the same algebraic value differ by a multiple of $P$ and so have the same evaluation at every reduction root. For each chosen $R$, the nonzero integer resultant satisfies

~~~math
       \ln|\operatorname{Res}(P,R)|\le d\ln j+(j-1)H=O(L^2).
                                                                    \tag{5}
~~~

This follows from $|R(z)|\le j\max(1,|z|)^{j-1}$. Each prime at which the representative can vanish at any reduction root of $P$ divides this resultant. Summing over representatives, degrees and widths, and taking $C_3>C_2+2$, discards $O(Xe^{-L/\ln L})$ primes in the dyad. The surviving primes across dyadic intervals have relative density one. The set is independent of the multiplier, its growth rate, the tested primes $q,\ell$, and the choice of $P$. [Bounded-measure census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

To apply this sieve split a length-$j$ word into blocks of at most $n$ sites. Multiplication by $\alpha^n$ shifts one block, giving
$\ln Y_j(\alpha)\le(j+n)(g+Ce^{-c/g})$.
Choosing $C_1$ large in (4) puts this within the sieve threshold uniformly on the dyad. The bound $j\le10L^2$ also holds because the order assumption supplies $n$ distinct singletons and zero in $Y_n(x)$, so $g\ge\ln(n+1)/n$. This proves (4). If only $j\le(1-\eta)Q/g$ is needed, a fixed $0<\eta<1$ and sufficiently small $g$ allow the same argument to discard only $X^{1-\eta/2+o(1)}$ dyadic primes by imposing that fixed power cutoff on the native support. The older test concerns lengths through the original prefix $n$. [Original-prefix parity and common-period test](../2026-12-11/which-unbalanced-binary-collisions-lift-at-the-square-root-threshold.md#reading-the-common-factor-from-the-parity-of-subset-sum-counts)

## A single prime power and two arbitrary prime powers

Let $t$ be the order of $T$ in the unit group of $\mathbb F_2[T]/((T-1)\overline P)$. If any signed return of length $j$ is a multiple of $P$, reduction modulo two shows that $\overline P\mid 1+T+\cdots+T^{j-1}$. Consequently $t\mid j$, and $t\ge d+1$ by degree. Thus all odd-support lengths in (4) have the same divisor $t\to\infty$. In particular a collection with gcd one cannot lie in that range. Powers of two distinct primes give such a collection even if the primes vary.

For one fixed $q$, more follows. Since $\alpha^t-1\in2\mathbb Z[\alpha]$, also $\alpha^t+1\in2\mathbb Z[\alpha]$. The nonzero norm of $\alpha^{2t}-1$ is at least $4^d$, and its archimedean upper bound is $2^d e^{2tH}$. Hence $H\ge d\ln2/(2t)$. If $t\mid q^a$ for odd prime $q$, then $t=q^h$ with $h\ge1$, and $(T-1)\overline P$ divides the squarefree polynomial $T^t-1$. Its roots have orders with least common multiple $t$, so some root of $\overline P$ has order exactly $t$. Put $f=\operatorname{ord}_q(2)$ and $b=v_q(2^f-1)$. The order-lifting formula gives

~~~math
           \frac dt\ge\frac{\operatorname{ord}_{q^h}(2)}{q^h}
                    =\frac{f q^{\max(0,h-b)}}{q^h}\ge\frac f{q^b}.
~~~

If $q=2$, the only root is one and $t$ is the least power of two at least $d+1$, hence $t\le2d$. Thus a signed native return at any $q$-power gives a positive lower bound on $H$ depending only on $q$. For odd varying primes the same conclusion holds uniformly if $f/q^b$ stays bounded below. In the slow regime this excludes every such $q$-power from (4). The right endpoint in (4) is $(1-o(1))Q/g$, proving (2) and its two-prime version. [Prime-power norm test](../2026-12-11/which-unbalanced-binary-collisions-lift-at-the-square-root-threshold.md#a-single-odd-support-at-a-prime-power-length)

## An estimate at every prime

Fix $q$, and put $J=J_q$. Alternatively take $J$ to be the largest length in any finite collection of odd-support lengths with gcd one, including the two-varying-primes test. Every sufficiently large prime and eligible multiplier with sufficiently small $g$ satisfy the following bound. In the single-prime test the threshold for $g$ may depend on $q$.

~~~math
 Q\le (g+Cg^3)\max\!\left\{J,\frac{n\ln J}{v-\ln v-C}\right\}.
                                                                    \tag{6}
~~~

Indeed at least one signed modular return of a tested length must have nonzero value at $\alpha$. Otherwise the common divisor or the positive norm bound above gives a contradiction. For that word of length $j\le J$, the resultant in (5) is divisible by $p$. This gives $Q\le JH+d\ln J$. Combining the two terms using the joint bound in (3) proves (6). In particular, if $g\to0$ and $g\ln n=o(v)$, then a supposed $J\le(1-\eta)Q/g$ would have $\ln J\le \ln n+v+O(1)$, making the second term in (6) times $g+Cg^3$ equal to $o(Q)$. The first term falls short by a fixed fraction, which proves (2) without any exceptional primes in this regime.

For $J\le C_4 n$ with $C_4$ fixed, (6) also gives, at every prime,

~~~math
                g\ge(\ln2-o(1))\frac{\ln\ln n}{\ln n}.               \tag{7}
~~~

It suffices to test slow sequences under the upper bound $g=O(\ln\ln n/\ln n)$, on which $v\ge(1-o(1))\ln\ln n$. Then $J(g+Cg^3)=o(Q)$, so the second term in (6) is necessary. Substitution gives (7). A uniform linear upper bound for $J_q$ at a fixed prime $q$, or for two such lengths at distinct varying primes, on a density-one set would prove the positive growth target. The existence of the Eisenstein form at its measured level supplies no such upper bound.

## A linear upper bound for almost all multipliers at each prime

At every sufficiently large prime, all but $O(p n^{-1/3}(\ln n)^{4/3})$ multipliers $x\in\mathbb F_p^\times$ have **full support** by width $6n+4\lceil n/\ln n\rceil$. In particular, at all these multipliers simultaneously for every prime $q$,

~~~math
                         J_q < q\big(6n+4\lceil n/\ln n\rceil\big).
                                                                    \tag{8}
~~~

No order restriction on the multipliers is needed. More generally, with $h=\lceil n/\ln n\rceil$, every fixed integer $k\ge4$ gives full support by width $(k+2)n+kh$ outside $O_k(pn/h^{k/3}+n^{2k+1})$ multipliers. Thus the exceptional fraction can be smaller than any prescribed fixed inverse power of $\ln p$ by using a larger fixed linear width. For $k=4$ this also gives (8) for a proportion $1-o(1)$ of any prescribed set whose size divided by $p n^{-1/3}(\ln n)^{4/3}$ tends to infinity.

Here is a test using only additions and multiplications at the given prime. Write $A$ for the ordinary width-$n$ support and $\Delta=p/|A|-1$. For $1\le i\le k$ choose $e_i$ independently from the $h$ consecutive integers starting at $in+(i-1)h$. Let $N$ count the distinct **nonzero** scalars $s=x^{e_1}+\cdots+x^{e_k}$. If

~~~math
                                   N>\Delta^3,                         \tag{9}
~~~

then the stated full-coverage conclusion holds at this individual multiplier. Indeed, for $\mu$ uniform on $A$, write $\widehat\mu(\xi)=\sum_a\mu(a)e^{2\pi i a\xi/p}$. The sum of $|\widehat\mu(\xi)|^2$ over nonzero frequencies is $\Delta$. For fixed $\xi\ne0$ the $s\xi$ are distinct, so some $s$ has $\sum_{\xi\ne0}|\widehat\mu(\xi)|^2|\widehat\mu(s\xi)|^2\le\Delta^2/N$. Parseval and Cauchy–Schwarz give $p/|A+sA|-1\le\Delta^2/N$. If $\Delta=0$ the conclusion already holds. Otherwise (9) implies $|A+sA|+|A|>p$. Every translate of $-x^W A$ intersects $A+sA$, where $W=(k+1)n+kh$. Therefore $(A+sA)+x^W A=\mathbb F_p$. Each sum here is an ordinary binary word. Use one independent initial $n$-bit block, put identical copies of a second word in the $k$ disjoint blocks starting at the chosen $e_i$, and use a final independent word starting at $W$. This fits inside $W+n$. At every later width the support remains full, hence odd, giving the upper bound on $J_q$. [General sparse-scalar support amplification](../2026-12-09/how-sparse-power-sums-amplify-the-last-part-of-binary-support-growth.md#the-slope-average-at-one-prime)

To verify (9) for the claimed multipliers, the $h^k$ formal scalar polynomials are distinct since the exponent windows are disjoint. A difference is a nonzero polynomial of degree $O_k(n)$ over $\mathbb F_p$. Root counting over all pairs discards at most $O_k(nh^{2k})$ multipliers before $N\ge h^k-1$ holds. Independently, let $c(x)$ be the probability of equality of two fair $n$-bit sums. The words are identical with probability $2^{-n}$. Every nonzero difference is a nonzero polynomial over $\mathbb F_p$ of degree at most $n-1$. Thus

~~~math
                  \sum_{x\in\mathbb F_p^\times} c(x)
                   \le (p-1)2^{-n}+(n-1)(1-2^{-n})\le n .
~~~

Since $1/|A|\le c(x)$, the number of multipliers with $\Delta^3\ge h^k-1$ is $O(pn/h^{k/3})$. Removing both exceptional sets proves the claim, including the strict inequality used to cover every residue. The exceptional multipliers can still include a slow eligible multiplier at a given prime.
