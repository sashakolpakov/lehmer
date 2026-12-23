# The norm of the cyclotomic part at regular widths

## A restriction on every removable divisor

Let $`n=\lceil\log_2 p\rceil`$ for a prime $p$ and take $x$ of order at least $n$ modulo $p$. Let $S$ be the log number of distinct subset sums of the first $n$ powers and $R$ the largest size of a set of positions with all subset sums distinct. Use the [regular widths and their polynomials](a-bounded-number-of-nontorsion-factors-at-one-short-prefix.md#the-criterion). Thus $v=\ln\sqrt2$, $B(w)$ is the minimum of log covolume plus $v$ times codimension in the relation lattice at width $w$, and at a regular width $`w\ge C_0R`$ the greatest-rank minimizing lattice consists of all fitting multiples of the monic unit polynomial $`G_w`$. We take the absolute constant $`C_0`$ sufficiently large throughout.

Factor $`G_w=AC`$ in monic integer polynomials with $A(x)=0$ modulo $p$ and $d=\deg A\ge1$, $c=\deg C\ge1$. No coprimality is needed. In particular we can take $C$ to be the entire cyclotomic part, because a nontorsion irreducible factor of $`G_w`$ vanishes at $x$ by the [common lift](a-bounded-number-of-nontorsion-factors-at-one-short-prefix.md#the-minimizing-polynomials-on-the-prime-word).

Use normalized circle measure $dm$ and $`\|C\|_r=(\int |C|^r\,dm)^{1/r}`$ for $`0<r<\infty`$, also allowing $r=\infty$ for the maximum on the circle. Write $`f_C(j)`$ for the log volume of the first $j$ coefficient shifts of $C$. Put

~~~math
                    g=\frac{vw-B(w)}{w-d}.
~~~

**Theorem.** For every $`0<r\le\infty`$ and $y>0$,

~~~math
    \tfrac12 c\ln\lfloor w/c\rfloor+cg
       \le f_C(w-c)+cg
       \le d\ln\|C\|_r+\frac{d}{r}\ln(w/d),                         \tag{1}
~~~

~~~math
    f_C(w-c)+cg
       \le d\ln y+w\int\ln^+(|C|/y)\,dm .                          \tag{2}
~~~

Here $1/\infty=0$ and $\ln^+ a=\max(0,\ln a)$ for $a>0$, extended by zero at zero. In particular the coefficient two-norm satisfies

~~~math
    \boxed{\displaystyle
      d\ln\|C\|_2\ge\tfrac12(c-d)\ln(w/c)+c/10 .}                    \tag{3}
~~~

The bounds apply to each divisor separately. They restrict the size of a factor that is unnecessary for vanishing at the multiplier but present in the minimizing lattice.

## A determinant comparison with the other factor held fixed

Let $L$ be the $w$-by-$`(w-c)`$ matrix of multiplication by $C$ on polynomial coefficients, and $T$ the $(w-c)$-by-$`(w-c-d)`$ matrix of multiplication by $A$. Their product represents multiplication by $`G_w`$ on all fitting shifts. Write $`s_1\ge\cdots\ge s_{w-c}>0`$ for the singular values of $L$. We have

~~~math
      f_{G_w}(w-c-d)\ge f_C(w-c)+ f_A(w-c-d)
                                     -\sum_{i=1}^d\ln s_i.            \tag{4}
~~~

Indeed factor $T$ as an isometric frame on its range times a square invertible matrix of absolute determinant $`\exp(f_A(w-c-d))`$. The squared volume of $L$ on that frame is the determinant of the compression of $`L^*L`$ to the range. By the min-max principle it is at least the product of the smallest $w-c-d$ eigenvalues of $`L^*L`$. This gives (4).

Put $`f=f_{G_w}(w-c-d)`$. Trial with all fitting shifts of $A$ gives $`f_A(w-d)\ge f+vc`$. The successive orthogonal lengths for shifts of a fixed polynomial are nonincreasing by translation, so $`f_A`$ is concave from zero. Thus

~~~math
        f_A(w-c-d)-f\ge\left(1-\frac c{w-d}\right)(f+vc)-f
                         =cg
~~~

since $B(w)=f+v(c+d)$. We obtain $`f_C(w-c)+cg\le\sum_{i=1}^d\ln s_i`$. For the lower bound on $`f_C(w-c)`$ use the [disjoint block argument (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) on the shifts of $C$. Its hypotheses use only that these shifts span the full lattice of fitting multiples and that $C(0)\ne0$. In detail their integer span is saturated by monic division, and every block of $c$ consecutive coordinate vectors is independent after projection off their span. Each projected block has volume at least $`\exp(-f_C(w-c))`$ in the projected lattice. The sums of outer products for $\lfloor w/c\rfloor$ disjoint blocks add to at most the identity. Concavity of log determinant applied to their average proves the bound.

## Averaging over the wrap phase

For each complex $\eta$ of modulus one, multiplication by $X$ modulo $X^w-\eta$ in the power basis is a unitary cyclic shift. Its eigenvalues are exactly the $w$ distinct solutions of $z^w=\eta$. Multiplication by $C$ is therefore normal with singular values $`|C(z)|`$ at these solutions. Restricting the domain to the first $w-c$ coordinates gives $L$ exactly since there is no wrap of the coefficients. By the min-max principle each singular value of $L$ is at most the corresponding one of the full operator in decreasing order. Consequently

~~~math
       \sum_{i=1}^d \psi(s_i)\le \sum_{z^w=\eta}\psi(|C(z)|)
~~~

for every nonnegative increasing function $\psi$. Average over uniform $\eta$ to replace the right side by $`w\int\psi(|C|)\,dm`$. Taking $\psi(a)=a^r$ for $`0<r<\infty`$ and applying the arithmetic-geometric mean inequality to the first $d$ powers $`s_i^r`$ gives (1). The maximum bound follows directly. Taking $\psi(a)=\ln^+(a/y)$ gives (2).

For (3), Parseval identifies $`\|C\|_2`$ with the coefficient two-norm. In (1) use $\lfloor w/c\rfloor\ge(w/c)(1-c/w)$ and

~~~math
           d\ln(w/d)=d\ln(w/c)+d\ln(c/d)
                               \le d\ln(w/c)+c/\mathrm e .
~~~

By [shattering and the degree bound on the minimizer](a-bounded-number-of-nontorsion-factors-at-one-short-prefix.md#the-minimizing-polynomials-on-the-prime-word), $B(w)/w$ and $c/w$ are arbitrarily small for sufficiently large absolute $`C_0`$. Thus $g+\tfrac12\ln(1-c/w)-1/(2\mathrm e)\ge1/10$, since $v-1/(2\mathrm e)>1/10$. This proves (3).

## Consequences for the sum of the ranks

Suppose $`n\ge2C_0R`$. Fix any regular $`w_0\in[C_0R,2C_0R)`$ and write $h$ for the number of distinct nontorsion factors of $`G_{w_0}`$. For each regular $`w\ge w_0`$ let $`C_w`$ be the cyclotomic part of $`G_w`$, including multiplicities. If for fixed $`0<r\le\infty`$, $K\ge1$ and $a\ge0$ we have

~~~math
               \|C_w\|_r\le K(w/R)^a
                \quad\text{at every such regular width},              \tag{5}
~~~

then

~~~math
                   \boxed{S\ll_{r,K,a} R\ln(2+h).}                    \tag{6}
~~~

In fact (1) implies $`c\ll_{r,K,a} d`$ at every such width, taking $`C=C_w`$ and allowing $c=0$ trivially. To see the absorption for arbitrary $r$, put $b=c/d$ and suppose $b\ge1$. We have $c\ll R$, so $\ln(w/R)\le\ln(w/c)+O(1)$, and $w/c$ is sufficiently large. Since $g>0$, (1) gives

~~~math
                  b\ll_{r,K,a} 1+\ln b .
~~~

Here we divided by $d\ln(w/c)$ and used $\ln(w/d)=\ln(w/c)+\ln b$. This bounds $b$, even for $`r<1`$. By [the nontorsion rank sum (8)](a-bounded-number-of-nontorsion-factors-at-one-short-prefix.md#the-contribution-of-all-nontorsion-factors-to-the-rank-sum), the sum of $k(w)/w$ over these regular widths is therefore $`O_{r,K,a}(R\ln(2+h))`$. There are only $O(R)$ nonregular widths, each contributing at most one. The [comparison (5) over all widths](a-triple-logarithm-in-the-number-of-independent-positions.md#a-comparison-over-all-widths-with-one-error-budget) now gives (6).

### Products of cyclotomic polynomials

For example, (5) holds with $a=0$ when $`C_w`$ is a product of at most $m$ cyclotomic polynomials, counting multiplicity, each order having at most $m$ distinct prime factors, for a fixed $m$. There is no bound on the sizes of these primes or on their exponents. By divisibility of the minimizing polynomials it suffices that this hypothesis hold at $`w_0`$.

Indeed by factoring $X^j-1$ and using Möbius inversion, the cyclotomic polynomial of order $j$ equals a product of factors $(X^{j/b}-1)^{\mu(b)}$ over squarefree divisors $b$ of $j$. Thus $`C_w`$ is a quotient of two products, each with at most $N=m2^m$ binomials. Take $m\ge1$ and $r=1/(2N)$. Bound the numerator by $2^N$. For the denominator apply Hölder to the $`r`$th powers of the reciprocal absolute values, padding with constants one to $N$ factors. Each required integral is

~~~math
                  \int |z^k-1|^{-1/2}\,dm(z)
                   =\int |z-1|^{-1/2}\,dm(z)<\infty
                       \qquad(k\ge1).
~~~

This gives a constant $K$ depending only on $m$. The same proof works if a quotient expression with at most $N$ binomials on each side is known separately at each width. It leaves unrestricted cyclotomic parts open.
