# Ordinary subset growth when many powered trace gcds vanish

Consider the signed Salem factors of unbounded degree obtained from
$A=X^5-X^4-X^3-X^2+1$ and $`X^n A-A^*`$, where $`n=3\mathop{\mathrm{lcm}}(1,\ldots,L+1)`$. Here $`A^*(X)=X^{\deg A}A(1/X)`$. On every marked prime prefix of width $a$, at least $\lceil2a/3\rceil$ original positions have distinct binary subset sums. Write $2s$ for the degree of the Salem factor and $Q$ for its degree-$`s`$ trace polynomial. The construction, the positive fraction and its transfer to prime inputs are proved in [the original family](full-weighted-masks-with-no-trace-roots-in-any-field-up-to-a-growing-bound.md).

Even allowing **each trace root its own stride** misses this family. For $q\in[s,2s]$ a prime power, at most $O(s^{5/6})$ distinct geometric roots of $Q$ can enter $\mathbb F_q$ by any stride $h\le s^{1/3}$. The sufficient criterion at this scale requires order $s$ such roots on average. Meanwhile, every prescribed finite list of these gcds can equal one simultaneously. More precisely they all equal one for $h(q+1)\le L+1$ and $q\le L$. [Pooled trace criteria](averaging-sparse-trace-gcds-over-a-prime-interval.md)

## The count over all strides

For a root $t=z+z^{-1}$ of the reduced $Q$, let $h_q(t)$ be the least positive $h$ for which $D_h(t)=z^h+z^{-h}\in\mathbb F_q$. Equivalently $z^{h(q-1)}=1$ or $z^{h(q+1)}=1$. For every integer $J\ge1$, uniformly in the source and the residue characteristic,

```math
 \#\{t:h_q(t)\le J\}\ll J^2+J\sqrt q,\qquad
 \sum_{t:\,h_q(t)\le J}\frac{1}{h_q(t)}
        \ll J+\sqrt{q\ln(2J)} .
```

To see this, fix $k=q-1$ or $q+1$. Partition the distinct oriented roots $z$ into cosets of $\mu_k$ in the algebraic closure of the residue field and let $m_C$ be the population of each coset. Every ratio $w\ne1$ of roots occurs as an ordered quotient at most ten times, by the degree-ten polynomial calculation in the [construction](full-weighted-masks-with-no-trace-roots-in-any-field-up-to-a-growing-bound.md#the-count-at-all-larger-fields). Hence

```math
                       \sum_C m_C(m_C-1)\le10(k-1).
```

The least positive $h$ for which $z^{kh}=1$ is the order of its coset. By the map $z\mapsto z^k$, the quotient group identifies with the multiplicative group of the algebraic closure, which has at most $\varphi(h)$ elements of exact order $h$. For any nonnegative weights $w_C$ on the cosets of order at most $J$, Cauchy–Schwarz gives

```math
   \sum_C w_C m_C\le \sum_C w_C+
                 \sqrt{10(k-1)\sum_C w_C^2}.
```

Use $m_C\le1+\sqrt{m_C(m_C-1)}$. Weight one gives $\sum_{h\le J}\varphi(h)\le J(J+1)/2$. Weight $1/h$ gives total weight at most $J$ and total squared weight at most $1+\ln J$. Sum the bounds for both $k$ and pass from oriented roots to traces. At $q\asymp s$, $J=\lfloor s^{1/3}\rfloor$, the first estimate yields the asserted exponent $5/6$.

More generally, if $X=s^\gamma$ with fixed $1/2<\gamma<2$, $q\in[X,2X]$ and $J=O((X^2/s)^{1/3})$, the weighted count is $o((sX)^{1/3})$, uniformly in $q$. This follows by dividing each term by $(sX)^{1/3}$. Both powers of $s$ in the resulting ratios are negative for $\gamma<2$. Thus the short-stride weighted gcd hypothesis also fails at every scale in its stated open range.

For the exact simultaneous vanishing, $z^{h(q\pm1)}=1$ would give $z^n=1$ since $h(q\pm1)\le L+1$. Also the characteristic divides $n/3$. The signed host after removal of $X^3-1$ is $A(X)(1+X^3+\cdots+X^{n-3})-X$, which evaluates to $-z\ne0$ at every such $z$. This covers $z^3=1$ by the divisibility of $n/3$. The claimed gcd is that of the squarefree part of the reduced $Q$ with $D_h(Y)^q-D_h(Y)$.

## A uniform positive class independent of the gcd values

Suppose a nontorsion marked factor divides $`F=X^n P+\epsilon P^*`$ for **any** monic minimal polynomial $P$ of a Pisot number $\theta$, either sign $\epsilon$, and $n\ge8$. Then at least $\lceil a/5\rceil$ of the original positions have distinct sums at every width $a$, uniformly in the degree and coefficients of $P$ and across all the gcd profiles above. In the prime problem one can use any such signed word fitting in the marked prefix and vanishing at the multiplier, because the native factor preserves every signed equality. [Transfer of signed equalities](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

Here is a direct bound. Set $r=23/20$. For each conjugate $u\ne\theta$, one has $|1-r u|\le|r-u|$ by subtracting squared magnitudes and using $|u|<1$. Thus

```math
       \left|\frac{P^*(r)}{P(r)}\right|
       \le \frac{\theta r-1}{\theta-r}\lt r^8 .
```

Indeed $\theta>33/25$ by the smallest Pisot number theorem and evaluation of $X^3-X-1$ at $33/25$. The final inequality is the rational comparison $(r^9-1)/(r^8-r)<33/25$. Since $P(r)<0$, this gives $F(r)<0$. Its positive leading coefficient supplies a real root $b>r$. On the unit circle $`|X^nP|=|P^*|`$, so Rouché applied first to $`X^nP+v\epsilon P^*`$, $0<v<1$, gives just one exterior root counting multiplicities. Continuity gives at most one for $F$. Since $F$ is monic with unit constant term, any nontorsion factor must contain an exterior root by Kronecker's theorem and hence contains $b$. Now $r^5>2$. On positions $0,5,10,\ldots$ the largest differing term at $b$ exceeds the sum of all preceding terms. [Salem's construction and the smallest Pisot number](https://webhomes.maths.ed.ac.uk/~chris/papers/Salem_survey270814.pdf#page=6) · [Boyd's study of the construction at small indices](https://doi.org/10.1090/S0025-5718-1978-0491587-8)

The finite-profile argument would give a uniform fraction if every member of each profile had one bound uniform in degree. The family with vanishing powered gcds proves a positive fraction for explicit inputs in that profile. A uniform fraction for its other members remains open.
