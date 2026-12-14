# When multiplying earlier witnesses costs more than finding a new binary equality

There are Salem polynomials in every sufficiently large even degree $d$ with the following two properties.

- Two distinct subset sums first agree modulo $2^d$ by width $d^2+1$. Their values in $R=\mathbb Z[\alpha]$ are different.
- If a nonzero ternary polynomial $G$ factors over $\mathbb Z[T]$ as $G_0P_1\cdots P_d$, where every $P_i(\alpha)$ is nonzero and belongs to $2R$, its width is at least $\exp(c d^{1/4}(\ln d)^{3/4})$ for an absolute $c>0$.

The multipliers may depend on every earlier step. Only the final product must have coefficients in $`\{-1,0,1\}`$. At these sources every strict gain in the coordinatewise $2$-adic valuation along a polynomial divisibility chain requires such an even multiplier. Consequently an argument using one new polynomial factor per bit cannot attain the quadratic bound on this family. A multiplier that gains many bits at once counts as one step. Changing to a new polynomial representing the same value can also break divisibility of the actual polynomials. [One-step signed products of translates](a-fixed-set-of-shifts-for-every-doubling-of-the-remainder-modulus.md) · [First extra binary equalities](the-first-extra-binary-equality-modulo-an-integer.md)

## The degrees required by a cyclotomic multiplier

For any monic irreducible nontorsion unit polynomial $f$ with root $\alpha$, group the irreducible factors of $f\bmod2$ by the multiplicative order $t$ of their roots. Each $t$ is odd. Let $b_t$ be the greatest multiplicity among factors of that order and put $D_2(f)=\sum_t b_t\varphi(t)$. If a polynomial $G$ with $w$ nonzero ternary coefficients and degree below $N$ is a product as above with $L$ even multipliers, then

```math
 L\le \frac{N}{D_2(f)}
       + O\!\left(\ln(2w)\left(\frac{\ln(3N)}{\ln\ln(9N)}\right)^3\right).                \tag{1}
```

Factors may be made monic by changing signs because the final leading coefficient is a unit. Remove initial monomials, which are units upon evaluation at $\alpha$. The product has Mahler measure at most $\sqrt w$ by Jensen's inequality and Parseval. Every nontorsion irreducible factor has degree at most $N$ and logarithmic measure $\gg(\ln\ln(9N)/\ln(3N))^3$, by the degree bound and bounded-degree finiteness. Thus the error term in (1) bounds, with multiplicity, the number of multipliers containing such a factor. [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

Every remaining multiplier is cyclotomic up to a sign and a monomial, by Kronecker's theorem. Its value belongs to $2R$ exactly when $f\bmod2$ divides its reduction. For odd $t$, $\Phi_t\bmod2$ is squarefree with all roots of order $t$ and

```math
           \Phi_{t2^j}\bmod2=(\Phi_t\bmod2)^{\varphi(2^j)}\qquad(j\ge0).
```

Thus the multiplicities of the factors $\Phi_{t2^j}$ in such a multiplier, weighted by $\varphi(2^j)$, sum to at least $b_t$. Their total degree is at least $b_t\varphi(t)$. Orders contribute disjoint factors, so each such multiplier costs at least $D_2(f)$ degrees. This proves (1).

## Salem examples with short genuine witnesses

Set $d=2e$, $t=2^e+1$. A primitive $t$-th root in characteristic two has degree $2e$. Indeed $2^e\equiv-1\pmod t$, no $2^i$ with $0<i<e$ is one modulo $t$, and $2^{e+i}\equiv-2^i\not\equiv1\pmod t$ for $0\le i<e$. Its monic minimal polynomial $F_0$ is self-reciprocal because inversion is the $e$-fold Frobenius. It has the form $T^e Q_0(T+T^{-1})$ with $Q_0$ monic of degree $e$: the symmetric Laurent polynomials $T^j+T^{-j}$ are polynomials in $T+T^{-1}$ by the two-term recurrence.

Take the monic integral polynomial $P(X)=U_{e-1}(X/2)$, with its $e-1$ distinct roots in $(-2,2)$, where $U$ denotes the Chebyshev polynomial of the second kind. For even integers $A$ choose one integral $B(X)$ of degree below $e$ such that $Q_A(X)=(X-A)P(X)+B(X)$ reduces to $Q_0$ modulo two. The choice is independent of $A$. Around each of the $e-1$ simple real roots of $P$, the signs at a pair of nearby endpoints of $(-1/A)Q_A$ eventually equal those of $P$. This gives $e-1$ real roots in disjoint intervals inside $(-2,2)$. The remaining root is real and tends to $+\infty$, by the sum of all roots.

Now $f=T^e Q_A(T+T^{-1})$ is monic integral with constant coefficient one. Its reduction is the irreducible $F_0$. Its roots consist of $d-2$ unit-circle roots and one real reciprocal pair, with the expanding root greater than two for large $A$. Hence it is a Salem polynomial. At this real root all binary words have different values, because the highest differing power dominates the sum of all smaller powers. By width $d^2+1$ there are more binary words than the $2^{d^2}$ values of $R/2^dR$.

Here $D_2(f)=\varphi(t)\ge\sqrt{t/2}$. The elementary inequality $n\le2\varphi(n)^2$ follows by multiplying the prime-power factors $p^{2-b}/(p-1)^2$ over $p^b\parallel n$. If $N\le\exp(c d^{1/4}(\ln d)^{3/4})$, the first term of (1) is $o(1)$. Since $w\le N$, the second is strictly below $d$ for sufficiently small absolute $c$ and all large $d$, which proves the stated separation. Finally $R/2R$ is a field for these $f$. If $z/2^k$ is nonzero modulo two and $P(\alpha)z$ is divisible by $2^{k+1}$, then $P(\alpha)\equiv0\pmod{2R}$. This verifies the assertion about strict valuation increases.


There is also a lower bound on the number of times a construction must change polynomial representatives. Suppose all its ternary witnesses have width at most $C d^2$ on these examples, and it performs $d$ successive one-bit increases, using either multiplication by an even-valued polynomial or a step that changes the representative by some other operation. At this width (1) bounds every uninterrupted run of multiplicative steps by $O_C((\ln d)^4/(\ln\ln d)^3)$. If there are $b$ other steps, there are at most $b+1$ such runs. Hence at least $\gg_C d(\ln\ln d)^3/(\ln d)^4$ of the steps must use a different representative. This quantifies the need for operations such as replacing a product by a ternary representative after adding a multiple of $f$.

## A width bound for every source

At every $f$, regardless of its reduction modulo two, the same product with $L$ even multipliers satisfies

```math
                             L\ll\sqrt{N\ln(2w)} .                       \tag{2}
```

Fix any one order $t$ occurring in $f\bmod2$. Each cyclotomic multiplier as above supplies a factor $\Phi_{t2^j}$ for some $j$. Consider the final polynomial after removing its initial monomial, let $n$ be its degree and denote the multiplicity of $\Phi_b$ by $v_b$. Nonconstant products here have $w\ge2$. Define $\nu=\max_{|z|=1}|G(z)|$ and $r=\max(3,n/\ln\nu)$. The root-of-unity multiplicity estimate of Pinner and Vaaler gives, for every $b\le r$,

```math
                 \sum_{s\mid b}v_s\varphi(s)\ll n\sqrt{b/r}.
```

For $b=t2^j\le r$ this implies $v_{t2^j}\ll (n/\sqrt r)(\sqrt t/\varphi(t))2^{-j/2}$. The absolute constant covers $j=0$. Since $\sqrt t/\varphi(t)\le\sqrt2$, summing over $j$ costs $O(n/\sqrt r)$. For $b>r$ we have $\varphi(b)>\sqrt{r/2}$, so the total number of such factors is also $O(n/\sqrt r)$ by their degrees. As $\nu\le w$, this is $O(\sqrt{N\ln(2w)})$. The noncyclotomic term of (1) is absorbed in this bound because $w\le N$. This proves (2). [Pinner and Vaaler, Theorem 1, inequality (1.10)](https://doi.org/10.1090/S0002-9947-1993-1150018-X)

Even at fixed $f$, $L$ individual multiplicative lifts therefore require width $\gg L^2/\ln(2L)$. Actual witnesses at $2^L$ exist by $O_f(L)$ positions by the native binary support estimate. This distinction concerns divisibility in $\mathbb Z[T]$ across the chosen witnesses; a fresh binary collision or an addition of a multiple of $f$ may change their factors. [Native upper bound at every modulus](the-first-extra-binary-equality-modulo-an-integer.md#bounds-at-every-modulus)
