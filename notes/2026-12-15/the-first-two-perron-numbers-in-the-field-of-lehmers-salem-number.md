# The first two Perron numbers in the field of Lehmer's Salem number

Let $\tau=1.176280818\ldots$ be the largest real root of

~~~math
                 P(X)=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1
~~~

and let $K=\mathbb Q(\tau)\subset\mathbb R$ in this embedding. The **house** of an algebraic integer is the largest absolute value of its conjugates. The elements of $\mathcal O_K$ of house at most $7/5$ are exactly

~~~math
                        0,\qquad \pm\tau^j\quad(-2\le j\le2).
~~~

Thus $\tau$ and $\tau^2$ are the two smallest Perron numbers in $K$. In particular, $K$ contains no real algebraic integer between $1$ and $\tau$ that strictly exceeds every other conjugate in modulus. The census includes elements of every subfield of $K$. [Reproducible interval certificate](verify_small_house_in_lehmer_field.py)

## A finite coefficient box

The polynomial is irreducible and has discriminant $36497^2$, where $36497$ is prime. The index of $\mathbb Z[\tau]$ in $\mathcal O_K$ divides $36497$. If the index were $36497$, the absolute field discriminant would equal one, impossible by Minkowski's discriminant bound. Thus the power basis is integral. Since $\tau$ is a unit, each integer $\beta\in K$ has a unique expression $\beta=\tau^{-4}f(\tau)$ with $f(X)=\sum_{i=0}^9 a_iX^i$ and $a_i\in\mathbb Z$.

At each root $r$ of $P$, the house bound gives $|f(r)|\le(7/5)|r|^4$. Interpolating the degree-nine polynomial $f$ on all ten roots gives

~~~math
 |a_i|\le \frac75 \sum_{P(r)=0} \frac{|r|^4}{|P'(r)|}
                       \left|[X^i]\frac{P(X)}{X-r}\right|.
~~~

The certificate isolates the roots at 128-bit precision, computes the coefficients of each quotient by synthetic division, and encloses these ten sums using complex and real ball arithmetic. The floors, in order $i=0,\dots,9$, are

~~~math
                             (2,1,1,1,1,1,1,1,1,2).
~~~

The resulting box contains $`5^2\,3^8=164025`$ integer vectors. At each vector the certificate evaluates $f$ at both real roots and at one representative of each of the four complex-conjugate pairs. For every excluded vector at least one interval proves $|f(r)|>(7/5)|r|^4$. For the eleven surviving vectors every interval proves the strict reverse inequality. The surviving polynomials are zero and the signed monomials of degrees two through six. Dividing by $\tau^4$ gives the asserted list. The positive powers $\tau,\tau^2$ strictly dominate their other conjugates because $\tau$ is Salem. [FLINT root enclosures for integer polynomials](https://python-flint.readthedocs.io/en/latest/fmpz_poly.html#flint.fmpz_poly.complex_roots)

## Measures with a power in this field

A Mahler measure $m>1$ of an algebraic unit is a Perron unit, so $\mathbb Q(m)=\mathbb Q(m^q)$ for every positive integer $q$. The census therefore gives an exact list across **all source degrees**. If $m^q\in K$ for some $q\ge1$ and $1<m\le7/5$, then $m=\tau$ or $m=\tau^2$. Both occur as measures, since the indicated powers of $\tau$ are Salem numbers. In particular any smaller record must have every positive power outside $K$. Its ratio $\ln m/\ln\tau$ must be transcendental. A rational ratio would put a positive power in $K$, and an algebraic irrational ratio is ruled out by Gelfond–Schneider. [Perron field property and the cutoff for record measures](when-a-recurrence-for-record-measures-gives-an-exact-last-degree.md#from-the-recurrence-to-a-finite-field) · [Algebraic powers and logarithms of algebraic numbers](https://www.cambridge.org/core/journals/mathematika/article/abs/linear-forms-in-the-logarithms-of-algebraic-numbers/55674A9E93007ADD34DCEDC12EA4FB4D)

There is a structural restriction even when the Salem field varies. Let $K'=\mathbb Q(s)$ for a Salem number $s$ of degree at least four, in its real embedding with $s>1$. A Perron algebraic integer $1<m<2^{1/4}$ in $K'$ is itself a Salem number and generates $K'$. Indeed $\iota(s)=s^{-1}$ defines the nontrivial automorphism over the totally real field $\mathbb Q(s+s^{-1})$. The element $y=m\iota(m)$ is a nonzero totally real algebraic integer, and all its conjugates have modulus at most $m^2<\sqrt2$. Such integers are $0$ or $\pm1$. To check this, solve $u+u^{-1}=y$. Every conjugate of the algebraic integer $u$ has modulus one, so $u$ is a root of unity by Kronecker. If its order is at least eight, one conjugate trace is $2\cos(2\pi/\mathop{\rm ord}(u))\ge\sqrt2$. Orders one through seven are immediate, with orders five and seven ruled out by their conjugate traces $2\cos(4\pi/5)$ and $2\cos(6\pi/7)$. At a complex embedding of $K'$, the involution acts by conjugation and $y$ is positive. Hence $y=1$. The complex embeddings of $K'$ give $|m|=1$, and its two real embeddings give $m$ and $m^{-1}$. Only one embedding of $K'$ gives the value $m>1$, which proves that $m$ generates $K'$. The field bound just proved for the particular $K=\mathbb Q(\tau)$ also covers the larger interval up to $7/5$.

## Adjoining all totally real numbers

For $E$ the field of all totally real algebraic numbers, even $E(\tau)$ admits a finite search up to $2^{1/4}$. With $s=\tau+\tau^{-1}$ the element $(m-m^{-1})^2$ has degree at most two over $\mathbb Q(s)$ for every Perron integer $m$ in this range in $E(\tau)$. One can also test membership for a small Perron integer using only its conjugates. The two numbers $m+m^{-1}$ and $(m-m^{-1})/(\tau-\tau^{-1})$ must be totally real, since the involution over $E$ inverts both $m$ and $\tau$. Conversely if both are totally real, their linear combination gives $2m=(m+m^{-1})+(\tau-\tau^{-1})(m-m^{-1})/(\tau-\tau^{-1})\in E(\tau)$. [Degree cutoff in the infinite extension](a-quadratic-trace-cutoff-in-the-totally-real-extension-of-lehmers-field.md)
