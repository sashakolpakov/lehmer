# The algebraic list at one prescribed prime power

Fix $0\lt a\lt b\le u=(\ln 2)/68$. For an odd $n$-bit prime $p$ let $L_n(y)$ be the natural logarithm of the number of distinct binary sums on $1,y,\ldots,y^{n-1}$ in $\mathbb F_p$, divided by $n$. For each prime $q\le n$ put

~~~math
 N_p(q)=\#\{y\in\mathbb F_p^\times:
           a\lt L_n(y)\lt b,\quad L_n(y^q)\lt a,\quad
                      \mathop{\rm ord}_p(y^q)>p^{1/3}\}.
~~~

This is the [single prescribed power count (3)](a-harmonic-sum-over-multipliers-in-one-rate-interval.md#two-lower-bounds). We give an exact polynomial list and an upper bound for all these counts on the same set of primes.

For a monic irreducible integer polynomial $Q$ of a nontorsion unit $\beta$, write $H(Q)=\ln M(\beta)$, let $A_j(Q)$ be the natural logarithm of the number of distinct binary sums of width $j$ at $\beta$ in $\mathbb Q(\beta)$, and put $L_j(Q)=A_j(Q)/j$. Let $r_p(Q)$ count distinct roots in $\mathbb F_p$. Define $\xi_b$ as the solution in $(0,1/\mathrm e)$ of $\xi_b\ln(1/\xi_b)=b$. Write $D=n/q$, $k=\lfloor D\rfloor$ and

~~~math
 F_Q(q/n)=\frac{(k+1-D)A_k(Q)+(D-k)A_{k+1}(Q)}{D}.
~~~

## The list and the bound

**Theorem.** For all sufficiently large $n$, outside at most $e^{0.47n}$ primes of bit length $n$, the following statements hold simultaneously. For every prime

~~~math
                a\left(\frac{\ln n}{\ln\ln n}\right)^3\le q\le n
~~~

form the list $\mathcal V_{n,q}$ of all $Q$ as above with

~~~math
      \deg Q\lt \xi_b D,\qquad H(Q)\lt a,\qquad L_n(Q)\lt a,
                          \qquad a\lt F_Q(q/n)\lt b .
~~~

Then

~~~math
   \boxed{\displaystyle
      N_p(q)=\sum_{Q\in\mathcal V_{n,q}}r_p(Q(X^q))
       =g_p(q)\sum_{Q\in\mathcal V_{n,q}}
         \#\{x\in(\mathbb F_p^\times)^q:Q(x)=0\},}
       \qquad g_p(q)=\gcd(q,p-1).                                   \tag{1}
~~~

In particular when $q\nmid p-1$ the sum is simply $\sum_Q r_p(Q)$. The roots in (1) account for exactly the requested multipliers, with no multiplicities across the list.

For **every prime** $q\le n$, including smaller primes, and each $\epsilon>0$,

~~~math
       \boxed{\displaystyle N_p(q)\le C_{a,b,\epsilon}\,g_p(q)
                       \exp\big((a\xi_b/2+\epsilon)D\big).}           \tag{2}
~~~

For a prescribed sequence of primes $q\to\infty$ with $q\le n$, the factor $g_p(q)$ is one on a proportion tending to one of the $n$-bit primes, by [Brun–Titchmarsh, Lemma 11.1](https://math.dartmouth.edu/~carlp/aks240817.pdf#page=36) and the prime number theorem. The passage from an exponential in $D$ to a fixed multiple of $D$ when $D\to\infty$ remains open.

## Simultaneous preservation of low rates

Let $\mathcal U_n$ be the list of polynomials as above of degree at most $n$ with $H(Q)\lt u$. By [Dubickas and Konyagin, Theorem (ii)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3) with $T=e^u$, it has size at most $e^{0.0052n}$ for large $n$, since $u/2\lt 0.0052$. We remove three kinds of primes.

1. For distinct $P,Q\in\mathcal U_n$ exclude the prime divisors of their resultant. For every pair, including equal polynomials, and every prime $q\le n$, exclude the prime divisors of each **nonzero** resultant of $P(X)$ and $Q(X^q)$. The coefficients of a list member of degree $d$ have absolute values bounded by $e^u\binom dj$ in the respective positions $j$. The Sylvester matrices have size $O(n^2)$ and row norms at most $2^n e^u$, so each nonzero resultant has log absolute value $O(n^3)$ by Hadamard's inequality. The exclusions cost at most $e^{(0.0104+o(1))n}$ primes.

2. At each $P\in\mathcal U_n$ select one binary word per distinct value at width $n$, stopping after $\lfloor e^{un}\rfloor+1$ values if there are that many. Exclude every prime dividing the nonzero absolute norm of a difference between selected values. This norm has logarithm at most $n\ln n+nu$ by the embedding bounds. The cost is at most $e^{(0.0052+2u+o(1))n}$ primes. At any root $y$ of $P$ modulo a remaining prime, reduction is a homomorphism on the power order, and equal reductions would force the prime to divide the corresponding norm by taking a multiplication determinant. Consequently if either $L_n(y)$ or $L_n(P)$ is below $u$, then $L_n(y)=L_n(P)$. Indeed, if the selection omitted any values, even the selected words already exceed the cutoff in both settings.

3. For each $Q\in\mathcal U_n$ with root $\beta$, exclude the prime divisors of the norms of $\beta^i-1$ for $1\le i\le 2^{n/3}$. These are nonzero and their log absolute values are at most $n\ln 2+iu$. This costs at most $e^{(0.0052+(2/3)\ln 2+o(1))n}$ primes and ensures that every reduction of every list member has order above $p^{1/3}$.

The sum of these bounds is below $e^{0.47n}$ for large $n$. All further arguments concern the remaining primes.

## The exact formula before extracting roots

Write $P^{[q]}$ for the minimal polynomial of $\gamma^q$ when $P$ is the minimal polynomial of $\gamma$. For every prime $q\le n$ we have

~~~math
        N_p(q)=
        \sum_{\substack{P\in\mathcal U_n,\ a\lt L_n(P)\lt b
                 \\ P^{[q]}\in\mathcal U_n,\ L_n(P^{[q]})\lt a}} r_p(P).
                                                                        \tag{3}
~~~

In fact if $y$ is counted and $x=y^q$, both orders exceed $p^{1/3}>n$ for large $n$. The [all-prime cutoff theorem (1)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives $P,Q\in\mathcal U_n$ reducing respectively to $y,x$, with $H(P)\lt b$ and $H(Q)\lt a$. The resultant exclusions imply uniqueness and $P(X)\mid Q(X^q)$, hence $Q=P^{[q]}$. Rate preservation proves membership in (3). Conversely, every root of a listed $P$ satisfies both rate bounds by reduction, since its $`q`$th power is a root of $P^{[q]}$. The order exclusion applies to that power. The first exclusion prevents all double counting.

Here and below $H(P^{[q]})\lt a$ for each term in (3), even if it has no root modulo $p$. This follows from $H(P^{[q]})\lt u\lt \tfrac12\ln(49/48)$ and the [binary volume lower bound (8)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums), which gives $H(P^{[q]})\le L_n(P^{[q]})$.

### Degree from ordinary supports

For any $P$ in (3), put $d=\deg P$. The first $d$ powers at a root are a rational basis, so $d/n\le L_n(P)/\ln2\lt b/\ln2\le 1/68$. Moreover

~~~math
            e^{n L_n(P)}\ge(1+\lfloor n/d\rfloor)^d,
                       \qquad d\lt \xi_b n .                             \tag{4}
~~~

Here is the [independent subset argument](../2026-12-16/ordinary-subset-growth-at-the-unit-shift-of-a-short-fourier-mark.md). The number of binary sums of a rational vector list is at least the number of linearly independent indexed subsets. Indeed adding a nonzero vector gains at least one new sum on every occupied line parallel to it. Projecting along that vector counts the lines, and independent sets containing the added vector correspond to the independent subsets of the projected list. This proves the inequality by induction, with a zero vector changing neither count. In the $\lfloor n/d\rfloor$ disjoint consecutive bases, any ordered independent $i$-tuple has at least $\lfloor n/d\rfloor(d-i)$ extensions. Multiplication, division by factorials and summation give the first bound in (4). Thus $(d/n)\ln(n/d)\lt b$, and monotonicity on $(0,1/\mathrm e)$ proves the second.

## Extracting a root over the powered field

Set $Q=P^{[q]}$, $\beta=\gamma^q$ and $K=\mathbb Q(\beta)$, with $r=\deg Q$. If $X^q-\beta$ is irreducible over $K$, then $P(X)=Q(X^q)$, since $\gamma$ generates a field of degree $qr$ containing $K$. Hence $r\lt \xi_bD$ by (4). Also $H(P)=H(Q)$ by taking all $q$ roots over each conjugate. The independence of $1,\gamma,\ldots,\gamma^{q-1}$ over $K$ gives $L_n(P)=F_Q(q/n)$ by grouping terms according to their indices modulo $q$. There are $n-kq$ groups of length $k+1$ and $q-(n-kq)$ of length $k$.

If $X^q-\beta$ is reducible over $K$, the product $z$ of the roots of a monic proper factor of positive degree $j$ belongs to $K$ and satisfies $z^q=\beta^j$. Bézout's identity gives $w\in K$ with $w^q=\beta$ since $q$ is prime. This is a nontorsion unit and $\mathbb Q(w)=K$. Its minimal polynomial $W$ satisfies

~~~math
              \deg W=r\le d\lt \xi_b n,\qquad H(W)=H(Q)/q\lt a/q .          \tag{5}
~~~

For all sufficiently large $n$, every nontorsion unit of degree at most $n$ has log measure at least $(\ln\ln n/\ln n)^3$ by the [Dobrowolski–Louboutin bound](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=1), eventual monotonicity and positivity in bounded degree. Thus (5) is impossible throughout the range of (1). This also proves irreducibility of $Q(X^q)$ for every $Q\in\mathcal V_{n,q}$ in that range. For such a $Q$ its composition has degree $qr\lt \xi_b n$, log measure $H(Q)\lt u$ and rate $F_Q(q/n)$, giving the converse inclusion in (3). This proves the first equality of (1). The second follows from the kernel size of the power map on $\mathbb F_p^\times$.

## Counting the possible powered roots

In both cases count $x=y^q$ first. Each has at most $g_p(q)$ preimages. In the irreducible case there are at most

~~~math
             \sum_{r\lt \xi_bD} r\,\#\{Q:\deg Q=r,\ H(Q)\lt a\}
~~~

possible $x$. By [Dubickas and Konyagin, Theorem (ii)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3) with $T=e^a$, this is at most $C_{a,b,\epsilon}\exp((a\xi_b/2+\epsilon)D)$, absorbing the polynomial factors.

In the reducible case $W$ in (5) determines $Q=W^{[q]}$, hence contributes at most $r$ candidates for $x$. It is enough to count $W$, even when different $`q`$th roots have different minimal polynomials. For every $\eta>0$ the number of possibilities at degree $r$ is at most

~~~math
                      C_\eta\exp\left((1/2+\eta)ar/q\right)
~~~

uniformly in $q$. Indeed for large $r$ use the same theorem with $T=e^{a/q}$ whenever $a/q\ge 2(\ln\ln r/\ln r)^3$. Below that threshold no such nontorsion units exist by the Dobrowolski–Louboutin bound. Bounded degrees are covered by the coefficient bounds with $H(W)\lt u$. If this case occurs, (5) forces $q\lt a(\ln n/\ln\ln n)^3$ for large $n$, so $\ln n=o(D)$ uniformly here. Summing over $r\lt \xi_b n$ with the root factor $r$ costs at most $n^2$, absorbed by taking $\eta$ sufficiently small in terms of $a,b,\epsilon$. This proves (2).
