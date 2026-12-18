# How many powers of one multiplier can have deficient binary growth?

At a prime $p$, put $n=\lceil\log_2 p\rceil$. Write $Y_n(x)$ for the number of distinct subset sums of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$ and $g=n^{-1}\ln Y_n(x)$. Fix $0<\epsilon<1$ and any cap $U(p)\ge1$ with $U(p)=p^{o(1)}$. Call an integer stride $1\le j\le U(p)$ deficient if $Y_n(x^j)\le p^{1-\epsilon}$. Define

~~~math
             L(t)=\left(\frac{\ln(2t)}{\ln\ln(5t)}\right)^4,\qquad t\ge1 .
~~~

On a set of primes of relative density one, every $x$ of order at least $n$ with $g$ sufficiently small has **one integer** $m\ll ng/\ln(1/g)$ such that **every deficient stride** satisfies

~~~math
               \frac{j}{\gcd(j,m)}\le C_\epsilon L(n).                  \tag{1}
~~~

The constant is independent of $p,x,j$ and $U$. Thus at most $C_\epsilon L(n)\tau(m)=n^{o(1)}$ strides in the entire cap can be deficient, where $\tau(m)$ counts the divisors of $m$. Indeed each such $j$ equals $hs$ for a divisor $h$ of $m$ and an integer $1\le s\le C_\epsilon L(n)$. The divisor bound $\max_{m\le n}\tau(m)=n^{o(1)}$ is uniform. When $m=1$, all deficient strides lie in the initial interval $[1,C_\epsilon L(n)]$. Equation (1) applies also to composite strides sharing prime factors with $p-1$.

## A lower bound for the measure at every power

Let $\alpha$ be any nontorsion algebraic unit of degree $d$, and take $m$ to be the gcd of the positive exponents of its minimal polynomial. Put $h=\gcd(j,m)$, $s=j/h$, $\gamma=\alpha^h$ and $B=\mathbb Q^{\rm ab}$. The cyclotomic containment for powers gives $B(\gamma)=B(\alpha^j)$. Indeed $\gamma$ belongs to the compositum of $\mathbb Q(\alpha^j)$ and a cyclotomic field, and $\alpha^j=\gamma^s$. Write $D=[B(\gamma):B]$. Then $D\le\deg(\alpha^j)$ and $D\le d/h$. [Cyclotomic containment, equation (1)](the-cyclotomic-field-between-a-unit-and-its-powers.md#proof-of-the-containment)

For the absolute logarithmic Weil height, Rovera's relative lower bound over the maximal abelian extension of $\mathbb Q$ gives $D h_{\rm W}(\gamma)\ge (1.4\cdot10^{42} L(D))^{-1}$. Since $L$ is eventually increasing and positive on the bounded range, $L(D)\ll L(d/h)$ uniformly. Multiplying by the stride left after the common exponent factor yields

~~~math
 \ln M(\alpha^j)=\deg(\alpha^j)\,s h_{\rm W}(\gamma)
            \ \ge\ sD h_{\rm W}(\gamma)
            \ \gg\ \frac{j/\gcd(j,m)}{L(d/\gcd(j,m))}.                 \tag{2}
~~~

Here the unrestricted ordinary degree of $\alpha^j$ may drop. The equality of its degree over $B$ with that of $\gamma$ is what makes the estimate uniform in the prime factors of $j$. [Rovera, Theorem 1.2](https://arxiv.org/pdf/2612.08848#page=2)

## Applying the estimate at one prime

For sufficiently small $g$ the marked inverse theorem supplies a nontorsion unit $\alpha$ with minimal polynomial $P$ satisfying $P(x)=0\bmod p$, $d=\deg P\ll ng/\ln(1/g)$ and $\ln M(P)\le1$. Use its exponent gcd $m$ in (1), so $m\le d$. On a dyad $X=2^{n-1}<p<2X$, the list of all such irreducibles of degree at most $n$ and log measure at most one has size $\exp(O(n/\ln n))$. Form the minimal polynomials of their powers through the maximum of $U(p)$ on the dyad. Each has degree at most $n$ and log measure at most its stride. The sum of these degrees and log measures is $X^{o(1)}$. The full-width transfer theorem therefore gives, simultaneously for all reductions from the list at all but $O(X/(\ln X)^2)$ primes,

~~~math
                  \ln Y_n(x^j)\ge\ln Y_n(\alpha^j)-o(n).
~~~

Here the count on the right is in characteristic zero. The discarded primes have relative density zero after summing over dyads. [Marked inverse, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Bounded-measure polynomial count](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md) · [Full-width transfer, equation (2)](../2026-12-15/the-full-width-binary-count-at-radicals-of-the-golden-ratio.md#comparing-full-width-supports-at-many-polynomials-at-once)

For a native unit of log measure $v$, the log support per site is at least $I(v)=\ln2-\mathcal H((1-\sqrt{1-e^{-2v}})/2)$ at every width, with $\mathcal H$ the binary entropy in nats. This increasing function tends to $\ln 2$. Deficiency therefore implies $\ln M(\alpha^j)\le A_\epsilon$ for a constant depending only on $\epsilon$. For example, take any $A_\epsilon$ with $I(A_\epsilon)>(1-\epsilon/2)\ln2$ and use $\ln p/n\le\ln2$. Equation (2) now proves (1), even with $C_\epsilon L(d/\gcd(j,m))$ in place of $C_\epsilon L(n)$ after adjusting the constant. [Native support bound, equations (1) and (6)](../2026-12-11/when-all-strides-follow-the-original-growth-rate-on-the-same-binary-word.md#the-native-rate-on-an-arbitrary-set-of-sites)

## A finite test that forces growth at the original multiplier

Set $B_n=\max(1,\lfloor C_\epsilon L(n)\rfloor)$. Given any finite nonempty set $J$ of observed deficient strides at the same $x$, compute

~~~math
 M_*(J)=
 \min_{\substack{a_j\mid j,\ j/a_j\le B_n\\ j\in J}}
                 \mathop{\mathrm{lcm}}_{j\in J} a_j .
~~~

This is the least positive integer compatible with (1) for every $j\in J$. Any compatible integer supplies the divisors $a_j=\gcd(j,m)$, whose lcm divides it. Conversely the lcm of any allowed choice contains each chosen divisor and therefore satisfies all the inequalities.

If $g$ is sufficiently small, $`M_*(J)\le m\ll ng/\ln(1/g)`$. In particular, for each fixed $\delta>0$, observing $`M_*(J)\ge\delta n`$ forces $Y_n(x)\ge e^{c_{\epsilon,\delta} n}$ for some $c_{\epsilon,\delta}>0$ at sufficiently large retained primes. For pairwise coprime strides one may use the simpler sufficient condition

~~~math
                     \prod_{j\in J}\max(1,j/B_n)\ge\delta n ,
~~~

because their selected divisors are pairwise coprime as well. This is a test at the original $x$ from the sizes of its powered words. The uniform positive bound for all $x$ would also have to handle marks whose deficient strides pass the divisor test.

## Counting small readings when the first multiplier is arbitrary

Fix $A>0$, take $T=\lfloor n^A\rfloor$, and suppose $\mathop{\mathrm{ord}}_p(x)\ge n T$. On a density-one set of primes, uniformly over these $x$, at most $n^{o(1)}$ indices $1\le j\le T$ have $\ln Y_n(x^j)/n$ below a sufficiently small absolute constant $g_0$. Moreover, as soon as there is even one such index, the number of all deficient indices through $T$ is $n^{o(1)}$ for each fixed $\epsilon$.

Indeed, let $j_0$ be such an index. The order of $x^{j_0}$ is at least $n$, so it has a marked nontorsion polynomial $Q$ from the same bounded-measure catalogue. Some irreducible factor $P$ of $Q(T^{j_0})$ vanishes at $x$ modulo $p$. This $P$ is monic and nontorsion, has degree at most $nT$ and log measure at most one by multiplicativity and power-substitution invariance of Mahler measure. Enlarge the catalogue to include every such factor for $j_0\le T$, increasing its size by at most $nT^2$. The powered list through $T$ still has total degree plus log measure $X^{o(1)}$, so the same transfer applies. Equation (2) now bounds the deficient count by $O_\epsilon(L(nT)\tau(m))=n^{o(1)}$, since $m\le nT$. For the first claim take $\epsilon=1/2$ and $g_0<(\ln2)/3$ small enough for the inverse. In the absence of a qualifying $j_0$ that count is zero. Every tested word uses all $n$ sites at its own multiplier $x^j$. [Earlier bound for powers and multiplicatively translated progressions](../2026-12-16/exponential-subset-sum-growth-at-most-strides-in-one-power-progression.md)
