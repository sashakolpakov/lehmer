# Common divisors of the position gaps in short prime-field collisions

Let $p$ be prime, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$ of order at least $n$. Write $S_t(x)$ for the distinct sums of subsets of $1,x,\ldots,x^{t-1}$, including the empty sum, and $`S_0(x)=\{0\}`$. Put $Y_n=|S_n(x)|$. A signed collision is an equality between two different subset sums, recorded after canceling common positions. More generally, use any nonzero relation $\sum_{i\in I}c_i x^i=0$ with nonzero integer coefficients on distinct sites. Its length is $\sum_i|c_i|$, its span is $\max I-\min I$, and its stride is $\gcd_{i\in I}(i-\min I)$ when there are at least two sites. Call it minimal if no nonempty proper subset of its terms sums to zero with those same coefficients.

Fix an integer $L\ge2$. The following integer is independent of the prime, the width, and the number of observed collisions.

~~~math
 B_L=\mathop{\mathrm{lcm}}\{1,\ldots,\lfloor 65L^4\ln L\rfloor\},
 \qquad C_L=2B_L .
~~~

**Two-collision criterion.** Suppose two minimal relations of lengths at most $L$ and spans at most $W$ have strides $j_1,j_2$. If, in either ordering,

~~~math
                 \frac{j_1}{\gcd(j_1,j_2)}\nmid C_L ,
                 \tag{1}
~~~

then, at every sufficiently large prime, the negative logarithm $E$ of the largest atom of the fair binary sum at $x$ satisfies

~~~math
 \ln Y_n\ \ge E\ \gg n\min\left(1,\frac{n}{W},
                      \frac{\ln(2+\ln L)}{\ln(2L)}\right).
 \tag{2}
~~~

The implied constant is absolute. Thus two collisions of bounded length and linear span passing (1) force exponentially many distinct sums in the original $n$ positions. For example, it suffices that a prime $q>65L^4\ln L$ divide one stride and that the second collision meet two different residue classes modulo $q$. The signs and spacings within the two collisions can otherwise be unrelated. Inequality (2) also applies with variable length and span under (1).

More precisely, for fixed $A,L$ all sufficiently large primes with sufficiently small $E/n$ have one integer $m$ such that every minimal collision of span at most $An$ and length at most $L$ with a stride $j$ satisfies

~~~math
                          m\mid j,\qquad j/m\mid C_L.                  \tag{3}
~~~

There may be no bounded-length collisions. Condition (3) leaves that case open.

## A common full-degree part of a radical

Let $\alpha$ be a nontorsion algebraic unit such that $F(\alpha^j)=0$ for a nonzero integer polynomial $F$ of coefficient length at most $L$. Let $P$ be its monic minimal polynomial and $m$ the gcd of the positive exponents occurring in $P$. Since its constant coefficient is nonzero, $m$ is the largest integer for which $P(T)$ is a polynomial in $T^m$. Then

~~~math
           k=\frac j{\gcd(j,C_L)}\mid m,\qquad
           [\mathbb Q(\alpha):\mathbb Q(\alpha^k)]=k.                  \tag{4}
~~~

For $q^a\Vert j$, put $K=\mathbb Q(\alpha^{q^a})$, $E_0=\mathbb Q(\alpha)$ and $e=[E_0:K]$. The generator of $K$ is a root of $F(T^{j/q^a})$, still of length at most $L$. The prime-power degree estimate gives $a-v_q(e)\le v_q(B_L)$. [Prime-power estimate for every factor of a relation](prime-power-degree-loss-for-every-unit-factor-of-a-bounded-length-relation.md)

Take $K'=K(\mu_q)$ for odd $q$ and $K'=K(i)$ for $q=2$. The action on the $q^a$ roots of $T^{q^a}-\alpha^{q^a}$ gives an integer $0\le t\le a$ with $[K'(\alpha):K']=q^t$ and $\alpha^{q^t}\in K'$. Indeed, labeling these roots by $\mathbb Z/q^a$ with $\alpha$ labeled zero gives affine permutations $z\mapsto uz+b$ with $u=1\bmod q$ and, at two, $u=1\bmod4$ where this congruence is needed. The orbit of zero has $q^t$ points. Iterating one permutation gives a cycle of length $q^{a-v_q(b)}$ if $b\ne0$, so every translation parameter is divisible by $q^{a-t}$. This fixes $\alpha^{q^t}$. [Orbit computation](prime-power-degree-loss-at-radicals-of-units-with-bounded-coefficient-length.md#recovering-a-root-in-the-ground-field)

Since $K'/K$ is Galois, $e=q^t[E_0\cap K':K]$. The second factor is prime to $q$ for odd $q$ and divides two at $q=2$. Thus $a-t\le v_q(C_L)$. Moreover $\mathbb Q(\alpha^{q^t})\subseteq K'$, so the degree of $\alpha$ over $\mathbb Q(\alpha^{q^t})$ is at least $q^t$ and its binomial equation gives equality. If $G$ is the minimal polynomial of $\alpha^{q^t}$, then $G(T^{q^t})=P(T)$ by equality of degrees. Hence $q^t\mid m$. Combining this divisibility over all prime powers in $j$ proves $k\mid m$. For every divisor $b$ of $m$, writing $P(T)=P_b(T^b)$ proves $[\mathbb Q(\alpha):\mathbb Q(\alpha^b)]=b$ by irreducibility and degrees. This also proves the degree assertion in (4).

## Lifting the two observed collisions

Put $z=E/n$. If $z$ is below a sufficiently small absolute constant, the inverse estimate supplies a monic irreducible unit polynomial $P$ with $P(x)=0\bmod p$. At order at least $n$ the small-atom estimate excludes a cyclotomic source. For a root $\alpha$ we have

~~~math
        H=\ln M(P)\ll z,\qquad d=\deg P\ll nz/\ln(2+1/z).
~~~

For any trimmed relation $Q$ of length at most $L$ and span at most $W$ with $Q(\alpha)\ne0$, its nonzero integral resultant with $P$ is divisible by $p$. Hence $\ln p\le d\ln L+WH$. [Inverse estimate, norm bound and cyclotomic exclusion](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

When $d\ln L+WH<\ln p$, every such collision lifts to the same $\alpha$. A relation of stride $j$ is a monomial times $F(T^j)$ with $`\|F\|_1\le L`$, so (4) gives $j/\gcd(j,C_L)\mid m$. For a minimal relation we also have $m\mid j$. Indeed the basis $1,\alpha,\ldots,\alpha^{m-1}$ over $\mathbb Q(\alpha^m)$ splits the lifted equality into vanishing subsums, one for each occupied residue modulo $m$. Each integral subsum reduces to zero at $x$ because $P(x)=0\bmod p$. Minimality forces all sites into one residue class. The two divisibilities give (3) prime by prime.

In particular if both observed relations lifted, (3) would give $j_1/\gcd(j_1,j_2)\mid j_1/m\mid C_L$. Under (1), therefore, the resultant bound applies to at least one of them. If $z$ is small, either $zW/n\gg1$ or $z\ln L/\ln(2+1/z)\gg1$. In the latter case monotonicity of $u/\ln(2+1/u)$ gives $z\gg\ln(2+\ln L)/\ln(2L)$. This proves (2). With $W\le An$ and $L$ fixed, all relations lift as soon as $z$ is sufficiently small in terms of $A,L$, proving the simultaneous assertion.

## How often different residue classes can give the same sum

Keep $A,L$ fixed. Suppose $F(x^j)=0$, $j\deg F\le An$, $`\|F\|_1\le L`$ for a nonzero integer polynomial $F$, and let $k=j/\gcd(j,C_L)$. Put $g=(\ln Y_n)/n$ and $`l_r=|\{i:0\le i<n,\ i=r\bmod k\}|`$ for $0\le r<k$. On every sequence with $g\to0$, the surjective map

~~~math
   \prod_{r=0}^{k-1} S_{l_r}(x^k)\longrightarrow S_n(x),
           \qquad (u_r)_r\longmapsto\sum_{r=0}^{k-1}x^r u_r
~~~

has at most $\exp(Cn e^{-c/g})$ preimages over any output, for absolute $c,C>0$ and all sufficiently large indices of the sequence. In particular,

~~~math
 0\le\frac1n\sum_{r=0}^{k-1}\ln|S_{l_r}(x^k)|-g
                   \le C e^{-c/g}.                                     \tag{5}
~~~

For the proof choose the small-support mark that has both $d=O(ng)$, $H=O(g)$ and at most $\exp(Cn e^{-c/g})$ distinct characteristic-zero endpoints above each prime-field endpoint. The span and length bounds force $F(\alpha^j)=0$ by the same resultant argument. For each modular endpoint in each residue class choose one representing binary word, and evaluate it at $\alpha^k$. Different endpoints give distinct lifted values, since equality there would imply equality after reducing $\alpha$ to $x$. Equation (4) makes the resulting sums from distinct tuples different over $\mathbb Q$. All tuples over one modular output therefore count toward its characteristic-zero fiber bound. Multiplying the fiber bound by $Y_n$ gives (5). [Simultaneous degree, measure and full-width fiber bounds](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

This gives a growth criterion from one relation and a count. If some output has at least $e^{\delta n}$ different tuples above it, for fixed $\delta>0$, then $g$ is bounded away from zero in terms of $A,L,\delta$. Neither (3) nor (5) establishes exponential growth for every high-order multiplier.
