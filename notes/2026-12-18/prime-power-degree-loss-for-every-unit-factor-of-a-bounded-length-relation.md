# Prime-power degree loss for every unit factor of a bounded-length relation

Let $F\in\mathbb Z[T]$ be nonzero with coefficient length $L=\sum_i|F_i|$, and let $\beta$ be any nontorsion algebraic unit with $F(\beta)=0$. For any $j\ge1$ and any $\alpha$ with $\alpha^j=\beta$, set $e=[\mathbb Q(\alpha):\mathbb Q(\beta)]$. There is a uniform bound on every prime power exactly dividing $j/\gcd(j,e)$, including for a reducible $F$ and arbitrarily many other roots.

Choose an inclusion-minimal vanishing subsum of the given terms of $F(\beta)$. After removing its initial monomial let $V$ be the resulting polynomial, $k$ its number of terms, $N$ its degree, and $A=N h(\beta)$, where $h$ denotes absolute logarithmic Weil height. Then

~~~math
 \frac1{64k^2}\le A\le(k-1)\ln L,\qquad
 q^s\Vert\frac{j}{\gcd(j,e)},\quad s\ge1
 \quad\Longrightarrow\quad
 q^s\le64k^2 A L\exp\left(\frac1{64k^2}\right).                      \tag{1}
~~~

In particular each such prime power is at most $65 L^4\ln L$. If $B_L$ is the least common multiple of the positive integers through $\lfloor65L^4\ln L\rfloor$, then

~~~math
                 \ln M(\alpha)=\frac ej\ln M(\beta)
                                   \ge\frac{\ln M(\beta)}{B_L}.          \tag{2}
~~~

Here $M(\beta)$ is the Mahler measure of the minimal polynomial of the chosen root. Equation (2) transfers a positive lower bound for that particular factor to all its radicals. The other factors may contribute to $M(F)$.

## Estimating the width of the chosen subsum

Write $d=[\mathbb Q(\beta):\mathbb Q]$ and $H=\ln M(\beta)=d h(\beta)$. Across a gap $g$ between consecutive terms write $V=U+T^bW$, with $\deg U=b-g$. Both terms of this decomposition are nonzero at $\beta$ by minimality. For $|\sigma\beta|\le1$ use $|W(\sigma\beta)|\le L$. For $|\sigma\beta|>1$ use $W(\sigma\beta)=-(\sigma\beta)^{-b}U(\sigma\beta)$ to bound its modulus by $L|\sigma\beta|^{-g}$. Thus the nonzero integer norm of $W(\beta)$ satisfies $1\le|N_{\mathbb Q(\beta)/\mathbb Q}W(\beta)|\le L^d e^{-gH}$. Summing $g h(\beta)\le\ln L$ over the $k-1$ gaps gives the upper bound for $A$. [Sparse multiple gap estimate](../2026-12-15/a-finite-sparse-multiple-test-for-the-determinant-degree-series.md#why-there-is-a-last-exponent-to-test-at-each-degree)

For every nontorsion unit root $v$ of $V$, let $P_v$ be its minimal polynomial. The coefficient correlation inequality applied to the multiple $V$ gives

~~~math
         N h(v)\ge\frac1{64}
                       \left(\frac{\max_i|V_i|}{\sum_i|V_i|}\right)^2
                   \ge \frac1{64k^2}.                                 \tag{3}
~~~

The same estimate holds for the roots of $V(-T)$ since the coefficient magnitudes are unchanged. In particular it proves the lower bound for $A$. This estimate applies to each irreducible unit factor separately. [Coefficient correlation inequality, equation (1)](../../research/lehmer-mahler-measure/a-coefficient-correlation-bound-for-every-multiple-of-a-small-measure-factor.md)

## Taking several congruence steps at once

For $q^s$ in (1), the prime-power degree-loss lemma supplies $z=\pm\beta$ and a unit $w$ in $K=\mathbb Q(\beta)$ with $w^{q^s}=z$. It uses the sign only at two. This field statement concerns $\alpha^j=\beta$ alone and applies before choosing a defining polynomial. Select $V_0(T)=V(T)$ or $V(-T)$ so $V_0(z)=0$. Put $v_r=w^{q^{s-r}}$ for $0\le r\le s$. Each $v_r$ generates $K$ because it is in $K$ and a power generates $K$. Also $N h(v_r)=A/q^r$. [Ground-field root from an individual prime-power degree defect](prime-power-degree-loss-at-radicals-of-units-with-bounded-coefficient-length.md#recovering-a-root-in-the-ground-field)

Take the least $i\ge1$ for which $q^i>64k^2 A$. Since $64k^2 A\ge1$, one has $q^{i-1}\le64k^2 A$. If $i>s$ then $q^s\le64k^2 A$ and (1) holds. Otherwise (3) gives $V_0(v_i)\ne0$, regardless of which earlier powers were roots of $V_0$.

Write $P_r$ for the characteristic polynomial of multiplication by $v_r$ on $\mathcal O_K$. These are monic minimal polynomials. The prime-power trace congruence, applied also to each exterior power of the integral matrix of multiplication by $w$, gives $P_{r-1}\equiv P_r\bmod q^{s-r+1}$ for $1\le r\le i$. It follows that

~~~math
                  P_0\equiv P_i\pmod {q^{s-i+1}}.
~~~

The monic $P_0$ divides $V_0$ in $\mathbb Z[T]$ since $z$ is its root. Evaluating the congruence at $v_i$ thus gives $V_0(v_i)\in q^{s-i+1}\mathcal O_K$. Its absolute norm is nonzero. The archimedean estimate $|V_0(\sigma v_i)|\le L\max(1,|\sigma v_i|)^N$ at each embedding now yields

~~~math
        q^{s-i+1}\le L\exp\left(\frac{A}{q^i}\right)
                    \le L\exp\left(\frac1{64k^2}\right).
~~~

Multiplication by the upper bound for $q^{i-1}$ proves (1). In a single step $v_1$ can be a root of a different factor, in which case the norm at that step is zero. The choice of $i$ above guarantees that the norm used in the proof is nonzero. [Trace congruence proof](prime-power-degree-loss-at-radicals-of-units-with-bounded-coefficient-length.md#bounding-a-root-exponent-by-a-coefficient-congruence)

Finally, $2\le k\le L$, so $64\exp(1/(64k^2))<65$. This gives the stated length-only bound. Each prime power exactly dividing $j/\gcd(j,e)$ divides $B_L$. Taking heights in $\alpha^j=\beta$ gives the identity in (2), and $e/j\ge\gcd(j,e)/j\ge1/B_L$.

Earlier division-line estimates give uniform positivity when the relation width is bounded by a fixed multiple of the factor degree. The minimal subsum here always controls $N h(\beta)$, and (1) gives a polynomial bound on each prime power in the degree defect without a width-to-degree bound. Establishing a positive measure for every individual factor at bounded coefficient length and unbounded relative width remains open in this argument. [Earlier division-line bound in terms of height times width](../../research/lehmer-mahler-measure/a-sparse-division-line-gap-without-field-torsion-bounds.md#exponent-bounds-in-terms-of-height-times-width)
