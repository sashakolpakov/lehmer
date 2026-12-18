# The nullity of a binary return and its reversal

Use the [integer experiment and weights](the-exponential-rate-of-one-binary-return-and-its-reversal.md) at width $n$. Choose $m$ from $1,\ldots,n$ with probabilities proportional to $w_{n-m}$, where $w_j=(3/4)^j/(j+1)^2$. Subtract two independent fair binary polynomials of length $m$ to form $F$. Exclude $F=0$. Remove powers of $T$ and normalize the leading sign to get $B$, and put
~~~math
        B^\vee(T)=T^{\deg B}B(1/T),\qquad G=\gcd(B,B^\vee)
~~~
with monic gcd in $\mathbb Q[T]$. Condition on **success**, meaning that $G$ has at least one root which is not a root of unity. Equivalently test whether $G$ has any nonconstant factor left after removing all cyclotomic factors. To do this at width $m$ only orders at most $2m^2$ are needed.

Let $D_n$ denote the nullity over $\mathbb Q$ of the ordinary Sylvester matrix of $B,B^\vee$ under this conditional law. Take its **full** nullity, including any contribution from cyclotomic factors and repetitions. Indeed $D_n=\deg G$ because all solutions $XB+YB^\vee=0$ with individual degrees below $\deg B$ are multiples of $(B^\vee/G,-B/G)$ by polynomials of degree below $\deg G$.

Write $P_m$ for the unconditional success probability at length $m$, including zero differences among failures. Put
~~~math
  C_n=\sum_{m=1}^n w_{n-m}P_m,\qquad
  R_n=\frac{C_{2n}}{C_n^2},
  \qquad d_n=\min\{d:\Pr(D_n\le d)\ge1/2\}.
~~~
Thus a particular success at length $m$ has its original mass multiplied by $w_{n-m}/C_n$. The exclusion of $F=0$ is made after drawing the length.

**Theorem.** There are absolute constants $c,C>0$ such that for all sufficiently large $n$,
~~~math
       \boxed{\displaystyle
       c\left(\mathbb E e^{D_n/25}\right)^2
                    \le R_n\le (Cn)^{C d_{2n}} .}                       \tag{1}
~~~
In particular
~~~math
       \frac{2}{25}\mathbb E D_n-O(1)
                   \le\ln R_n\ll d_{2n}\ln n .                          \tag{2}
~~~
This compares a scalar probability ratio with a rank statistic of the **same** binary experiment. No choice or ordering of the irreducible factors enters the statistic.

## Counting full common divisors of large measure

For each nonzero $F$ the divisor $G$ is integral, has unit constant coefficient and is reciprocal up to sign. It divides $`F-F^*`$, with $`F^*(T)=T^{m-1}F(1/T)`$. We claim
~~~math
           \Pr(F\ne0,\ M(G)\ge50)\ll e^{-0.21m}.                       \tag{3}
~~~
Expose $`F-F^*`$. The zero case costs $(3/8)^{\lfloor m/2\rfloor}$. A nonzero outcome $J$ has at most $e^{o(m)}$ monic divisors uniformly. To see this, fix $k$. The irreducible factors of degree greater than $k$ have total multiplicity at most $m/k$, giving at most $2^{m/k}$ choices of their multiplicities in a divisor. In degrees at most $k$ the cyclotomic factors and $T$ give at most $(m+1)^{O_k(1)}$ choices. Every other monic irreducible factor of those degrees has log measure bounded away from zero in terms of $k$ by Kronecker's theorem and bounded-degree finiteness. Their total multiplicity is $O_k(\ln(2m))$ since $M(J)\le 2\sqrt m$. Letting $k$ increase proves the claim on the count.

For each candidate of measure at least $50$, [the cofactor estimate (6)](the-exponential-rate-of-one-binary-return-and-its-reversal.md#exposing-reflected-differences) gives at most $e^{0.006m}$ choices of $F$. The proof only uses monicity and the measure. The expected conditional peak in the same argument is at most $(5/8)^{\lfloor m/2\rfloor}$. This proves (3) since $\ln(8/5)/2-0.006>0.21$.

## The exponential moment

The [weighted overlap estimate (9)](the-exponential-rate-of-one-binary-return-and-its-reversal.md#squaring-after-a-weighted-sum-over-widths) applies to the entire list of monic polynomials reciprocal up to sign with measure at most $50$, constant term $\pm1$ and at least one nontorsion root. Here is the argument with the quotient specified. For each such $Q$ of degree $d<n$ put
~~~math
 q_m(Q)=\Pr(Q\mid F),\qquad Z_n(Q)=\sum_{d\lt m\le n}w_{n-m}q_m(Q).
~~~
Work in the additive group of $\mathbb Z[T]/(Q)$. Multiplication by $T$ is invertible, and each $d$ consecutive powers are a basis even for repeated factors. Thus the overlap bound with $d$ shared sites gives
~~~math
 q_m(Q)q_l(Q)\le (2/3)^d q_{m+l-d}(Q)
      \le (2/3)^d(P_{m+l-d}+2^{-(m+l-d)})
                      \quad(m,l>d).
~~~
Indeed every nonzero multiple of $Q$ succeeds by reciprocity. The weight convolution in the linked proof gives
~~~math
 Z_n(Q)\ll(d+1)(8/9)^{d/2}
                    \big(C_{2n}^{1/2}+(3/4)^n\big).
~~~
There are $e^{o(d)}$ choices of $Q$ by [the bounded-measure count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md), including arbitrary multiplicities. Since $1/25<\tfrac12\ln(9/8)$, we can sum after multiplying by $e^{d/25}$.

Each success with $M(G)\le50$ is counted at least once with its full weight by taking $Q=G$. By (3) and $D_n<m$, the remaining successes contribute at most
~~~math
                O\left(\sum_{m=1}^n w_{n-m}e^{-0.17m}\right)
                    =O(e^{-0.17n})
~~~
to $C_n\mathbb E e^{D_n/25}$. The exponential rate of $C_{2n}^{1/2}$ is below $0.163$, so both errors are absorbed. This proves the lower bound in (1).

## The median at twice the width

At width $2n$ let $d=d_{2n}$. At least half the success weight $C_{2n}$ has nullity at most $d$. By [the reciprocal factor estimate (7)](the-exponential-rate-of-one-binary-return-and-its-reversal.md#summing-over-the-remaining-roots), except for weight $O(e^{-0.42n})$ after convolution, every success has a monic irreducible nontorsion reciprocal factor $Q$ of log measure below $0.23$. Such a factor divides $G$, so for at least $C_{2n}/3$ of the unnormalized weight we have such a $Q$ with $h=\deg Q\le d$.

For a fixed $Q$ and length $2\le m\le2n$ split the signed polynomial at $i=\lfloor m/2\rfloor$, and put $j=m-i$. For a complex root $\alpha$ of $Q$ the two pieces, evaluated with exponents starting at zero, must satisfy
~~~math
                        X+\alpha^i Y=0 .
~~~
In each embedding $Y$ has modulus at most $2n$, by its own coefficients inside the circle and the identity $Y=-\alpha^{-i}X$ outside it. The maximum distance between distinct possible values in the product of embeddings is at least one by the integer norm of their difference. Packing in the real intervals and complex disks thus gives at most $(1+4n)^h$ choices. Each choice specifies $X$ as well. By Cauchy–Schwarz any prescribed bit-string difference in the field has probability at most that of zero. Independence and reciprocity now give
~~~math
   q_m(Q)\le (1+4n)^h q_i(Q)q_j(Q)
          \le (1+4n)^h(P_i+2^{-i})(P_j+2^{-j}).
~~~
For $a=n-i$ and $b=n-j$ we have $w_{a+b}\le(n+1)^2 w_a w_b$. Summing in $m$, the pairs $(i,j)$ are distinct, so
~~~math
 \sum_{m=2}^{2n}w_{2n-m} q_m(Q)
 \le (1+4n)^h(n+1)^2
          \left(C_n+\sum_{i=1}^n w_{n-i}2^{-i}\right)^2
 \ll (1+4n)^h(n+1)^2 C_n^2 .
~~~
Only $e^{O(d)}$ factors have to be considered by the bounded-measure count, and $d\ge1$. This proves the upper bound in (1). Jensen gives (2).

## How much nullity can accumulate

We obtain the unconditional bound
~~~math
   \sum_{j\ge j_0}2^{-j}\ln\mathbb E\exp(D_{2^j}/25)<\infty.             \tag{4}
~~~
A sufficient condition for the gap is
~~~math
   \sum_{j=j_0}^J \frac{j^4 d_{2^j}}{2^j}=o((\ln J)^4)
               \quad\Longrightarrow\quad b_*>0 .                        \tag{5}
~~~
Here $`b_*`$ is the limit of $a_j=2^{-j}\ln(1/C_{2^j})$. In particular a median bound $d_{2^j}=O(2^j/j^5)$ would suffice. These estimates concern the conditional law given success, even if successes are exponentially rare. For (4) sum the lower bound in (1) using
~~~math
               a_j-a_{j+1}=2^{-j-1}\ln R_{2^j}.
~~~
It follows also that $\sum_j 2^{-j}\mathbb E D_{2^j}<\infty$.

Suppose $`b_*=0`$. Then (2) and telescoping to infinity give
~~~math
             a_j\ll\sum_{i>j} i\,2^{-i}d_{2^i}.
~~~
But $a_j\gg(\ln j/j)^3$ by [the degree lower bound and its weighted application](the-exponential-rate-of-one-binary-return-and-its-reversal.md#squaring-after-a-weighted-sum-over-widths). Put $U(J)=\sum_{j=j_0}^J j^4 2^{-j}d_{2^j}$. Summing the preceding bounds with weights $j^2$ yields
~~~math
   (\ln J)^4\ll\sum_{j=j_0}^J j^2 a_j
     \ll U(J)+\sum_{h\ge0}2^{-3h}U(2^{h+1}J).
~~~
Under the hypothesis in (5) the right side is $o((\ln J)^4)$ by geometric summation, a contradiction. This proves (5).

Failure of the gap would force $d_n\to\infty$ even away from dyadic lengths. Indeed if $D_n\le d$ for fixed $d\ge10$, the argument in the median section bounds its unnormalized success mass by $O_d(e^{-nb(d)}+e^{-0.21n})$, since each of finitely many candidates has $q_m(Q)\le e^{-mb(d)}$ and $b(d)<\ln(4/3)$. If $`b_*=0`$ this is $o(C_n)$. The weighted upper estimate in (5) remains open.
