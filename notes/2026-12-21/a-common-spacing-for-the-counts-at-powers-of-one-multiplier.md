# A common spacing for the counts at powers of one multiplier

## An arithmetic statement about ordinary binary sums

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, $m=\lfloor\sqrt{n/\ln(n+1)}\rfloor$. For $y\in\mathbb F_p^\times$ use natural logs and write

~~~math
 S_l(y)=\left\{\sum_{i=0}^{l-1} b_i y^i:b_i\in\{0,1\}\right\},\qquad
                       L_l(y)=l^{-1}\ln |S_l(y)|.
~~~

For $x$ of order at least $m^2$ take

~~~math
         J=\{1\le j\le m:L_m(x^j)\le 1/200\},\qquad
         E=2m\ln(2n)/n .
~~~

Only a short initial count enters the definition of $J$. The rates we compare below use all $n$ bits.

**Theorem.** At every sufficiently large prime, if $J\ne\varnothing$ there are a real $\lambda>0$ and positive integers $c_j$ of joint gcd one such that

~~~math
  \boxed{\displaystyle
         0\le L_n(x^j)-c_j\lambda\le E\qquad(j\in J).}                \tag{1}
~~~

In fact $\lambda$ is the log Mahler measure of a nontorsion unit of degree at most $m/40$. In particular $\lambda\ge h_{\lfloor m/40\rfloor}$ where $h_D$ denotes the least such log measure through degree $D$.

**The spacing is attained in the same prime cycle.** There is $y\in\mathbb F_p^\times$ such that simultaneously for every integer $b\ge1$ with $b\lambda\le 1/200$,

~~~math
     \mathrm{ord}_p(y^b)>n,\qquad
                0\le L_n(y^b)-b\lambda\le E .                         \tag{2}
~~~

In particular the difference of any two displayed rates in (1) is either at most $E$ in absolute value or its absolute value is within $2E$ of $L_n(y^b)$ for some $b$. More generally if $u_j$ are any integers and $b=|\sum_j u_j c_j|$ is positive with $b\lambda\le1/200$, then

~~~math
     \left|\,\left|\sum_j u_j L_n(x^j)\right|-L_n(y^b)\right|
                        \le E(1+\sum_j|u_j|).
~~~

The same $y$ works whatever the coefficients.

The argument has two separate parts. Small counts give lifts with one common base. Taking field norms over an intersection of power fields then produces the spacing, including its realization at the original prime.

## One lift for every observed power

Since $1/200<(\ln2)/68$ and $\mathrm{ord}_p(x^j)\ge m$ for $1\le j\le m$, the [inverse theorem at the short length](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives, for every $j\in J$, a monic irreducible unit polynomial $P_j$ of degree $d_j\le m/40$ with

~~~math
       P_j(x^j)=0\bmod p,\qquad
       0\lt H_j=\ln M(P_j)\le L_m(x^j)\le1/200.
~~~

The polynomials $P_j(T^j)$ have degree at most $m^2/40$ and log measure $H_j$. Choose any monic irreducible factor of each vanishing at $x$ modulo $p$. All these factors must coincide. Indeed two distinct ones have a nonzero integer resultant divisible by $p$. Use the Vandermonde on the union of the two root sets. With total degree $D$ and total log measure $H$ the log absolute discriminant is at most

~~~math
                         D\ln D+2(D-1)H .
~~~

This follows by Hadamard applied to the rows of powers. Here $D\le m^2/20$ and $H\le1/100$. Thus $D\ln D\le n/20$ and $2(D-1)H=o(n)$. The discriminant contains the square of the resultant and two nonzero integer discriminants. Its log absolute value is less than $\ln p$ for large $n$, contradicting divisibility by $p$.

Write $\alpha$ for a root of the common factor. Then $\alpha^j$ has minimal polynomial $P_j$ and reduces to $x^j$ via $\alpha\mapsto x$. The latter reduction extends to the full ring of integers of $\mathbb Q(\alpha)$. Indeed the same discriminant bound on the single factor excludes divisibility by $p$. The square of the index of the power order divides this discriminant. Thus an integer prime to $p$ clears all denominators in the power basis, and the reduction extends by inverting that integer.

## A unit that realizes the gcd

Take $l$ divisible by all $j\in J$ and by all orders of those quotients of conjugates of $\alpha$ which are roots of unity. Put

~~~math
  K=\mathbb Q(\alpha^l),\quad d=[K:\mathbb Q],\quad
  K_j=\mathbb Q(\alpha^j),\quad e_j=[K_j:K],\quad
  g=\gcd_{j\in J}(j e_j).
~~~

Every positive power of $\alpha^l$ generates $K$ by the choice of $l$. In particular $d\le\min_j d_j$. The relative norms

~~~math
                     \eta_j=N_{K_j/K}(\alpha^j)
                              =\zeta_j\alpha^{j e_j}
~~~

are units in $K$, with $\zeta_j$ roots of unity since every factor of the norm has the same $`(l/j)`$th power. Choose integers $u_j$ with $\sum u_j j e_j=g$. Then

~~~math
                      \eta=\prod_j\eta_j^{u_j}
                               =\zeta\alpha^g\in K
~~~

for a root of unity $\zeta$. Every positive power of $\eta$ generates $K$, since raising it further by $l$ times the order of $\zeta$ gives a positive power of $\alpha^l$.

For a unit $\beta$ let $h(\beta)$ denote its log measure divided by its degree. It is the average of the positive parts of log moduli over embeddings of any field containing $\beta$. Therefore it is unchanged by a root of unity factor and multiplied by $q$ on taking the $`q`$th power. It follows that

~~~math
        \lambda=\ln M(\eta)=dg h(\alpha),\qquad
        H_j=d e_j j h(\alpha)=c_j\lambda,\qquad
                              c_j=j e_j/g .
~~~

In particular $\lambda>0$, $\lambda\le1/200$, and $\ln M(\eta^b)=b\lambda$. Take $y$ to be the reduction of $\eta$ via the same map as before. This step permits a root of unity in the expression for the new multiplier.

## Reading a small unit at the full length

We give details uniform in all units $\beta$ just obtained, namely $\alpha^j$ and $\eta^b$. They have degree $d'\le m/40$ and $0<H=\ln M(\beta)\le1/200$. Write $z$ for their reduction. A nonzero difference $F(\beta)$ between two length-$`n`$ words has nonzero integer norm of log absolute value at most

~~~math
                       d'\ln n+nH<\ln p.
~~~

It cannot vanish after reduction since the norm would be divisible by $p$. Thus the two binary partitions agree exactly. The same calculation for $\beta^v-1$, $1\le v\le n$, gives order greater than $n$.

The [binary self-affine bound (8)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) gives at least $\exp(nH)$ words with distinct values since $H<\frac12\ln(49/48)$. For the upper bound put the values in real embedding coordinates, using real and imaginary parts for one conjugate from each complex pair. In each coordinate the absolute value is at most $n\max(1,|\sigma\beta|)^n$. Two values in the same half-open cube of side $1/2$ agree, since their difference has all conjugates of modulus below one. Covering this box gives log cardinality at most $nH+d'\ln(6n)$. This proves (1) and (2).

There is also exact transfer for repeated vanishing. For every difference $F$ of two binary words of width at most $n+1$ and the minimal polynomial $P_\beta$,

~~~math
       P_\beta^r\mid F\ \text{in }\mathbb Z[T]
          \quad\Longleftrightarrow\quad
          (T-z)^r\mid F\ \text{in }\mathbb F_p[T]
          \qquad\left(1\le r\le
               \left\lfloor\frac{20n}{m\ln(n+2)}\right\rfloor\right).
~~~

This range includes $r=m$ for all sufficiently large $n$. In fact it suffices that

~~~math
                      d'r\ln(n+2)+(n+1)H<\ln p .
~~~

For the displayed range the first term is at most $n/2$ and the second at most $(n+1)/200$. If $P_\beta^r$ does not divide $F$, some coefficient of $U^i$ in $F(\beta+U)$ with $i<r$ is nonzero by separability. The sum of the absolute coefficients of $[U^i]F(T+U)$ is at most $\binom{n+1}{i+1}\le(n+2)^r$. Hence the left side of the last inequality bounds the log absolute norm of that nonzero value, which therefore stays nonzero at the prime. Monic division gives the converse. This argument only needs $P_\beta(z)=0\bmod p$ since the norm is a resultant. In particular the sufficient condition also applies with other degrees and log measures.

## A finite separation bound

The [degree bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights) gives

~~~math
       h_{\lfloor m/40\rfloor}\gg
               \left(\frac{\ln\ln n}{\ln n}\right)^3
                 \gg E .
~~~

In fact the first quantity divided by $E$ tends to infinity. Thus the counts in (1) form at most $O((\ln n/\ln\ln n)^3)$ classes at resolution $E$. Two rates are in the same class exactly when they differ by at most $E$, and values in different classes differ by at least $h_{\lfloor m/40\rfloor}-E$. This also justifies the statement about a difference after (2).

Let $h$ be the infimum of the positive log measures of algebraic units. If $h>0$ the number of classes is bounded by $1/(200h)$ independently of $p$. Moreover all ratios of the measured rates are within $O_h(E)$ of fractions whose numerator and denominator are positive integers at most $1/(200h)$. A [construction at consecutive powers](all-finite-lists-of-growth-rates-at-consecutive-powers.md) gives a converse using just two fixed positive target rates.
