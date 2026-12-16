# Polynomial tests at fractional powers of the original slow multiplier

Let $p$ be a prime, $n=\lceil\log_2 p\rceil$, and $x\in\mathbb F_p^\times$ of multiplicative order at least $n$. Let $Y$ count the distinct sums of subsets of $1,x,\ldots,x^{n-1}$ and put $g=(\log Y)/n$. All logarithms below are natural. The following conclusions apply at every sufficiently large prime.

As $g\to0$, put $v=\log(1/g)$. Fix $0<c<12^{-1/3}$ and $0<\epsilon<\log2$. Set $m=\lfloor\exp(cv/g^{1/3})\rfloor$. At any $y\in\mathbb F_p^\times$ with $y^b=x^a$, $a\ne0$, $b\ge1$, the first $m$ powers of $y$ have **all** their sums with digits $0,\ldots,D$ distinct whenever the integer $D\ge1$ satisfies

~~~math
        \frac{gb}{v}\log((m+1)D)
             +\frac{g|a|m}{n}\le\log2-\epsilon.                         \tag{1}
~~~

This is uniform in $a,b,D,y$ at the original prime. At binary digits the allowed denominators include $b$ of order $g^{-2/3}$ at the same time as the numerator span $|a|m$ is of order $n/g$, with sufficiently small constant factors. Taking $b=1$ gives the test on every arithmetic progression of $m$ exponent positions with the stated span, and a translation of the positions just scales the sums. The [full-width inverse for a large power](../2026-12-15/a-degree-bound-for-two-binary-words-related-by-a-growing-power.md) permits a much longer word at the second reading on a density-one set of primes. Here the shorter word is exactly injective, both exponent indices may vary, and there are no exceptional primes.

## A lower bound on the original count from one modular gcd

More generally take any nonzero $W\in\mathbb Z[T]$ of degree $h\ge1$ and coefficient one-norm $B$ whose reduction is nonzero. The integer

~~~math
             f=\deg\gcd_{\mathbb F_p[T]}(W(T),T^b-x^a)
~~~

uses polynomial gcd with multiplicity, including factors without a scalar root. If $f>0$ and $h\to\infty$, set

~~~math
    s_h=\frac94\left(\frac{\log\log h}{\log h}\right)^3,
    \qquad v_h=\log(1/s_h).
~~~

Whenever the following condition holds on a sequence with $p,h\to\infty$, the original multiplier has $g\ge(1-o(1))s_h$:

~~~math
          \frac{s_h b\log B}{f v_h}
                  +\frac{s_h |a|h}{fn}\le\log2-\epsilon.               \tag{2}
~~~

In particular $Y\ge e^{\delta n}$ for a fixed $\delta>0$ if $h$ is bounded, $b\log B\le C f$, and $|a|h\le Cfn$, for any fixed $C$. One scalar collision between binary words on the powers of $y$ suffices for $f\ge1$ if $y^b=x^a$. In the bounded-width version, $\delta$ may depend on $C$ and the width bound. Existing [sparse fractional-power tests](../2026-12-15/one-sparse-collision-at-a-fractional-power-forces-ordinary-binary-growth.md) allow larger exponent spans with a density-zero exception. The gcd here gives a separate factor $f$ in both terms of (2).

## Divisibility at the given prime

It suffices to work with sequences $g\to0$. The all-prime inverse supplies a nontorsion algebraic unit $\alpha$ reducing to $x$ with degree $d$ and logarithmic Mahler measure $H$ satisfying

~~~math
                H\le(1+o(1))g,\qquad
                d\le(1+o(1))ng/v.
~~~

The second bound follows by dropping the nonnegative $H$ term in the inverse theorem's second inequality. Both errors are uniform. [Full-width inverse and degree estimate (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

In $K=\mathbb Q(\alpha)$ consider $R=\operatorname{Res}_T(T^b-\alpha^a,W(T))$, an algebraic integer also for negative $a$ since $\alpha$ is a unit. At each embedding $\sigma$ the $b$ roots of the binomial have modulus $|\sigma(\alpha^a)|^{1/b}$. Multiplying the elementary bound on $|W|$ at those roots gives

~~~math
            \log |N_{K/\mathbb Q} R|
                       \le b d\log B+|a|hH                              \tag{3}
~~~

if $R\ne0$. Here the positive parts of $\log|\sigma\alpha|$ and of $-\log|\sigma\alpha|$ have equal total because $\alpha$ is a unit.

Choose a prime ideal $\mathfrak p$ of the integers of $K$ above the given reduction of $\mathbb Z[\alpha]$. Over its discrete valuation ring take the free rank-$b$ algebra with basis $1,T,\ldots,T^{b-1}$ and relation $T^b=\alpha^a$. Multiplication by $W$ has determinant $R$. After passing to the residue field, its kernel has dimension $f$: in the polynomial quotient by a monic polynomial $V$, the kernel of multiplication by $W$ has dimension $\deg\gcd(V,W)$, also for repeated factors. Extending the residue field from $\mathbb F_p$ preserves the gcd degree. At least $f$ elementary divisors are therefore divisible by the local uniformizer. Thus $p^f$ divides the nonzero rational norm in (3). This proves the alternative

~~~math
       b d\log B+|a|hH\ge f\log p
       \qquad\text{or}\qquad R=0.                                      \tag{4}
~~~

## Degree of the unit detected by a vanishing resultant

If $R=0$, some root $\gamma$ of $W$ satisfies $\gamma^b=\alpha^a$. Hence $K_0=\mathbb Q(\alpha^a)$ lies in $\mathbb Q(\gamma)$, so $[K_0:\mathbb Q]\le h$. Let $e=[K:K_0]$ and $\nu=N_{K/K_0}(\alpha)$. Then $\nu^a=(\alpha^a)^e$, showing $\nu$ is nontorsion and its absolute logarithmic height is $e$ times that of $\alpha$. Thus $H(\nu)\le H$ since $\deg\nu\le d/e$. In particular a nontorsion unit of degree at most $h$ has logarithmic Mahler measure at most $(1+o(1))g$. [Relative norm argument](../2026-12-15/a-degree-bound-for-two-binary-words-related-by-a-growing-power.md#a-relative-norm-in-the-smaller-field)

At bounded $h$ this contradicts $g\to0$ by finiteness at bounded degree and height. As $h\to\infty$, Louboutin's asymptotic lower bound gives $H(\nu)\ge(1-o(1))s_h$ uniformly for $\deg\nu\le h$. Indeed the function $(\log\log t)/\log t$ decreases for $t>e^e$, and bounded degrees have a fixed positive lower bound. Thus, if (2) holds but $g\le(1-\delta)s_h$ infinitely often for some $\delta>0$, (3)–(4) and the inverse bounds force $R=0$, giving the required contradiction. The same argument under the bounded-width hypotheses proves the fixed positive rate. [Louboutin’s asymptotic constant as stated by Smyth, §2.1](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

Finally, a collision of two distinct digit words in (1) supplies a nonzero polynomial $W$ of degree $h<m$ and one-norm at most $mD$. Its reduction is nonzero for small $g$. Indeed $Y\ge n$ since the first $n$ powers are distinct, so $v/(ng)\le\log(n/\log n)/\log n<1$ eventually. By (1), $\log D\le(\log2-\epsilon)v/g<\log p$ for large $p$. A constant nonzero difference cannot vanish. A nonconstant difference has $f\ge1$, and (1), (3) and (4) force $R=0$. Since $h\le m$, the resulting small unit has measure in logarithmic units at least $(1-o(1))s_m$. But

~~~math
     \frac{s_m}{g}\longrightarrow\frac{1}{12c^3}>1,
~~~

from $\log m\sim cv/g^{1/3}$ and $\log\log m\sim v/3$. This contradicts $H(\nu)\le(1+o(1))g$ and proves exact injectivity. A proof of positive growth for original multipliers passing every injectivity test would finish the uniform bound. That implication remains open.
