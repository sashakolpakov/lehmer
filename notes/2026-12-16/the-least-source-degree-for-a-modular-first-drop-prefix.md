# The least source degree for a modular first-drop prefix

For $m\ge1$ let $c_m=(G_{64m^6}/1024)\bmod2$, where $G_k$ is the minimum of $2^{\deg P}\|P^{[k]}\|_1$ over minimal polynomials of nontorsion algebraic units. The polynomial $P^{[k]}$ raises roots to the $k$th power with multiplicity. The associated mod-two series $F$ has coefficient zero at even indices and $f_n=\sum_{d\mid n}c_d\bmod2$ at odd indices. For a **single** polynomial $P$, define its bits by $c_m(P)=\|P^{[64m^6]}\|_1\bmod2$ and use the same rule to form $F_P$. Each $F_P$ is a holomorphic weight-twelve cusp form modulo two at a level depending on $P$. The true bits satisfy $c_1=1$, $c_{dm}\le c_m$, and $c_{31}=0$. [Individual modular forms and the score series](../2026-12-15/a-weight-twelve-cusp-form-test-at-primes-and-their-squares.md#what-is-modular-before-taking-the-minimum)

Let $N\ge31$. Among the odd $a\le N$ with $c_a=0$, let $A_N$ consist of those whose every proper divisor has bit one. For each such $a$ put

~~~math
 R(a)=\prod_{q\mid a,\ q\text{ prime}}q^{6(v_q(a)-1)+1},
 \qquad d(a)=\operatorname{ord}_{R(a)}(2).
~~~

The **least degree** of a nontorsion monic irreducible integer unit polynomial with $F_P=F$ through $q^N$ is

~~~math
 D_N=\sum_{a\in A_N}d(a).                                             \tag{1}
~~~

If $P$ is required to be reciprocal, the exact minimum doubles the summand for each $a$ with $-1\notin\langle2\rangle$ in $(\mathbb Z/R(a)\mathbb Z)^\times$ and keeps all other summands. Thus every finite prefix has an individual-polynomial modular realization, with an explicit degree cost.

At the benchmark the degree cost is exactly **five**, or **ten** under reciprocity, for every $N\ge31$. After a first drop the eventual cost is exactly

~~~math
 D_N=C+\sum_{\substack{\ell\le N\\\ell\text{ odd prime}}}\operatorname{ord}_\ell(2)       \tag{2}
~~~

for a constant depending on the finite support of the bits. For reciprocal sources the prime summand doubles precisely when its order is odd, with a possibly different constant. In particular a first drop forces degree $\gg N^{3/2}/\ln N$ even though the weight stays at twelve. Constructing individual models of degree $o(N^{3/2}/\ln N)$ along an unbounded subsequence would exclude a drop.

## Why the formula is exact

At all odd indices through $N$, matching $f_n$ is equivalent to matching the bits $c_n$ by triangular inversion over $\mathbb F_2$. Reducing the fixed-polynomial coefficient sum modulo two replaces it by $P^{[64m^6]}(1)\bmod2$. It vanishes precisely when some root of $P\bmod2$ has multiplicative order $r$ dividing $64m^6$. The roots are nonzero and all such orders are odd. Write

~~~math
 a(r)=\prod_{q\mid r}q^{\lceil v_q(r)/6\rceil}.
~~~

The corresponding forbidden indices are exactly the multiples of $a(r)$. If $a$ is minimal missing, some root must have $a(r)=a$, since a proper divisor of $a$ is active. Then $R(a)\mid r$, and $r=R(a)$ attains $a(r)=a$. A root of odd order $r$ over $\mathbb F_2$ has Frobenius orbit of size $\operatorname{ord}_r(2)$. Distinct members of $A_N$ require distinct orbits. This proves the lower bound in (1). For a reciprocal polynomial each orbit must occur with its inverse. If the inverse coincides with the orbit at $r$, some power of two is $-1$ modulo $r$, hence also modulo $R(a)$. Otherwise it costs a second orbit. These facts give the strengthened lower bound under reciprocity. [Root-order formula for an individual score](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#the-modular-unit-of-one-polynomial)

For the upper bound take over $\mathbb F_2$ one irreducible orbit polynomial of order $R(a)$ per $a\in A_N$, adjoining the inverse orbit when required. Their product has exactly the prescribed forbidden divisors through $N$. There is at least one such divisor because $31\in A_N$. The constructed polynomial has degree $D\ge2$. It lifts to an irreducible nontorsion monic unit polynomial of the same degree. In the general case take an element of order $(3^D-1)/2$ in $\mathbb F_{3^D}^\times$. This order exceeds $3^{D-1}-1$, so its degree is $D$, and its norm to $\mathbb F_3$ is one. Impose its minimal polynomial modulo three and lift the coefficients by the Chinese remainder theorem, fixing the constant to $(-1)^D$.

In the reciprocal case $D=2e$ is even: a Frobenius orbit equal to its inverse has even length for the orders in question. An element of order $3^e+1$ over $\mathbb F_3$ has degree exactly $2e$. Indeed $3^e\equiv-1\bmod(3^e+1)$, and any proper divisor of $2e$ is at most $e$ and cannot give a power congruent to one. Its minimal polynomial is reciprocal with constant one. Lift symmetrically modulo two and three. In either case the monic lift is irreducible modulo three, hence over $\mathbb Q$. Increasing an interior coefficient by multiples of six, using the middle coefficient in the reciprocal case, makes its magnitude greater than $2^D$. A cyclotomic polynomial of degree $D$ cannot have such a coefficient by expansion in its unit-modulus roots. The lift is therefore nontorsion.

## The degree increase at primes

At the benchmark the only minimal omission is $31$, whose order of two is five. Its inverse orbit is distinct. After a drop the active indices form a finite set $S$ with $1\in S$. All primes above $B=\max S$ are minimal omissions, and every composite minimal omission is at most $B^2$ since its largest proper divisor is at least its square root. This proves (2). At an odd prime $\ell$ the unique element of order two modulo $\ell$ is $-1$, proving the stated reciprocal cost. [Finite-support alternative](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

The lower degree bound persists if a positive fraction of prime coefficients alone are explained, even by choosing different individual polynomials at different primes. More precisely fix $\eta>0$. Suppose a collection of individual sources matches the target at a set of $\ge\eta X/\ln X$ primes in $[X,2X]$, where the choice of source is allowed to depend on the prime. After a drop and for all sufficiently large $X$, the **sum of the degrees of the distinct sources** is $\gg_\eta X^{3/2}/\ln X$.

Indeed the target prime coefficient is one at every sufficiently large odd prime. A source having $c_1(P)=0$ has zero at all indices and supplies no matches. For other sources a prime match at $\ell$ requires an orbit of order $\ell^j$, $1\le j\le6$, of degree at least $\operatorname{ord}_\ell(2)$. Assign each matched prime to one explaining source and count separate orbits within each. The number of dyadic primes with $\operatorname{ord}_\ell(2)\le T$ is at most $T(T+1)\ln2/(2\ln X)$, since all divide $\prod_{k\le T}(2^k-1)$. Take $T=c_\eta\sqrt X$ small enough that at least half the matched primes have larger order. This proves the claim. For the full prefix use the prime number theorem on a dyad below $N$.

The degree in (1) measures the cost of matching Fourier coefficients. The constructed polynomial can have large Mahler measure. Whether the actual minima admit the smaller degree budget above remains open. Excluding every first drop would prove the sharp bound given by the degree-ten benchmark, which in turn implies the uniform positive gap. A smaller positive uniform gap would also be compatible with a first drop.
