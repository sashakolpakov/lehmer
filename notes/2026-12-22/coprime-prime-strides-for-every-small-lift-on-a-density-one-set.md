# Coprime prime strides for every small lift on a density-one set

## One exceptional set independent of the lift

Use the uniform measure on primes $2^{n-1}\lt p\lt 2^n$. Fix any real $Y\ge2$, possibly depending on $n$. Outside a proportion

~~~math
              O(Y^{-1/2})+2^{-n+o(n)}                               \tag{1}
~~~

of these primes, the following hold simultaneously, with the exceptional bound uniform in $Y$.

* Let $P$ be any monic irreducible polynomial in $\mathbb Z[X]$ of degree at most $n$, with unit constant term, nontorsion roots and $H(P)=\ln M(P)\le1$. For any root $x$ modulo $p$ and any complex root $\alpha$ of $P$, the field $\mathbb Q(\alpha)$ has a place of residue degree one above $p$ reducing $\alpha$ to $x$.
* At every power of two $Q\ge Y$ we have

~~~math
       \#\{q\text{ prime}:Q\le q\lt 2Q,\ q\mid p-1\}\le\sqrt Q .         \tag{2}
~~~

In particular every choice $Y(n)\to\infty$, however slow, gives relative density one. For fixed $Y$ the quantitative bound (1) still applies. If we only need $Q\le n^2$, the stronger cutoff of **at most one** prime in each such interval holds outside a proportion $O(1/\ln Y)+2^{-n+o(n)}$.

Suppose the gcd of the positive exponents occurring in $P$ is one. For every positive integer $a$ coprime to $p-1$,

~~~math
        \boxed{\displaystyle
        \mathbb Q(\alpha^a)=\mathbb Q(\alpha),\qquad
        H(\alpha^a)=aH(P),}                                         \tag{3}
~~~

where $H$ at a unit uses its minimal polynomial. This includes arbitrary products with repetitions of the primes left after deleting the divisors of $p-1$ in all the intervals in (2). No bound on the size of the product is needed.

## Proof

The [bounded-measure count](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md) at $M=e$ bounds the number of polynomials by $\exp(O(n/\ln n))$. Each has nonzero discriminant of log absolute value $O(n\ln n)$, by Hadamard on its Vandermonde matrix, bounding the row at $z$ by $`\sqrt n\max(1,|z|)^{n-1}`$. Discard the prime divisors of all these discriminants. The prime number theorem gives the second error in (1). Every indicated root is now simple, so Hensel lifting gives an embedding $`\mathbb Q(\alpha)\hookrightarrow\mathbb Q_p`$ sending $\alpha$ to a lift of $x$, as required.

For $Q\le n^2$ let $`N_Q`$ be the count on the left of (2). By the [Brun–Titchmarsh estimate on this dyad](../2026-12-21/the-two-binary-minima-in-the-same-prime-cycle.md#how-many-primes-need-to-be-excluded) and the prime number theorem, $\Pr(m\mid p-1)\ll 1/\varphi(m)$ for $2\le m\le4n^4$, since $\ln(2^n/m)\asymp n$. Taking $m$ to be a prime in the interval or a product of two distinct such primes gives

~~~math
       \mathbb E N_Q\ll\sum_{\substack{Q\le q\lt 2Q\\q\text{ prime}}}\frac1{q-1}
                       \ll\frac1{\ln Q},\qquad
       \mathbb E\binom{N_Q}{2}\ll\frac1{(\ln Q)^2}.
~~~

Markov's inequality and the geometric sum of $Q^{-1/2}$ over dyadic $Q\ge Y$ give (1)–(2). For $Q>n^2$ there are fewer than $n$ distinct prime factors of $p-1$ in total. The second moment bound summed over dyadic $Y\le Q\le n^2$ gives the asserted alternative. It even permits replacing $O(Y^{-1/2})$ in (1) by $O(1/(Y\ln^2Y))$ since $`N_Q>\sqrt Q`$ implies $`\binom{N_Q}{2}\gg Q`$.

Finally the [cyclotomic containment (1)](../2026-12-18/the-cyclotomic-field-between-a-unit-and-its-powers.md#proof-of-the-containment) makes $\mathbb Q(\alpha)/\mathbb Q(\alpha^a)$ abelian under the exponent gcd hypothesis. Each automorphism multiplies $\alpha$ by an $`a`$th root of unity in $\mathbb Q(\alpha)$. In $`\mathbb Q_p`$ roots of unity of order prime to $p$ inject into $`\mathbb F_p^\times`$ by simple lifting. There is no primitive $`p`$th root $\zeta$ in $`\mathbb Q_p`$ for odd $p$, since then all $p-1$ factors of $`\prod_{i=1}^{p-1}(1-\zeta^i)=p`$ would belong to $`p\mathbb Z_p`$. Thus $\gcd(a,p-1)=1$ forces every multiplier to equal one. The extension is trivial. Taking powers therefore preserves the full degree, giving the log measure identity in (3).
