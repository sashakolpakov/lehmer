# The energy of the folded traces at the first crossing

Let $`P_+,P_-`$ be coprime monic integer polynomials with constant terms $\pm1$. In the combined list of roots $`z_i`$ use multiplicities and signs $`\sigma_i`$ according to the two polynomials. Put

~~~math
 \begin{aligned}
   h&=\ln M(P_+)+\ln M(P_-)>0,\qquad U=\max_i\ln |z_i|,
   \\ t_n&=\sum_i\sigma_i z_i^n,\qquad
   s_n=\sum_i\sigma_i\left(\frac{z_i}{\max(1,|z_i|)^2}\right)^n,
   \qquad R_n=(t_n-s_n)/n .
 \end{aligned}
~~~

Take $h$ sufficiently small. Let $N$ be the first index with $`\sum_{n\le N}|R_n|^2\ge c^2/h`$, for a sufficiently small absolute constant $c>0$. The [finite distance theorem](separating-rational-functions-modulo-cyclotomic-factors.md#a-finite-distance-bound) gives existence and an upper bound on $N$. In particular when $`P_-`$ is cyclotomic or one,

~~~math
           N\ll U^{-1}\left(\ln\frac2{hU}+\frac hU\right).
~~~

Adding or subtracting the traces of any cyclotomic products leaves $R$, $N$, $h$ and $U$ unchanged. Define

~~~math
       \mathcal E_N=\sum_{n\le N}\frac{|s_n|^2}{n},
             \qquad L=1+\ln\ln(10N).
~~~

**Theorem.** For any $1\le M\le N$ such that at least half the crossing energy is at indices $n\ge M$,

~~~math
 \boxed{\displaystyle
     \mathcal E_N\ \ge
       \ \frac{M}{h}\, L^{-C}
           \exp\!\left(-C(\ln(1/h))^{2/3}\right).}                    \tag{1}
~~~

The constant is absolute. This holds simultaneously after every cyclotomic correction, with no restriction on its degree or multiplicities. One can always take

~~~math
        M=\left\lfloor c_1\frac{1+\ln^+(U/h^3)}{\max(U,h^3)}
                                                   \right\rfloor      \tag{2}
~~~

with a sufficiently small absolute $`c_1>0`$. For example, if the denominator is cyclotomic or one and $U\asymp h$, then $N\asymp h^{-1}\ln(1/h)$ and the right side of (1) is $h^{-2+o(1)}$. In general the factor $M$ measures how late the error occurs. A large correction at small indices could in principle propagate to all their multiples. The proof bounds this propagation.

The same lower bound, up to an absolute factor, holds for the Abel sum
$`\sum_{n\ge1}|s_n|^2 e^{-n/N}/n`$ by positivity. More precisely any fixed nonnegative kernel bounded below on $[0,1]$ works in place of the exponential, with the corresponding factor.

## Recovering integral coefficients

Write $`y_n=s_n/n`$, $`f_n=t_n/n`$, and define the operators on the prefix by

~~~math
 (Cx)_n=\sum_{a\mid n}\frac{x_{n/a}}a,\qquad
 (C^{-1}x)_n=\sum_{a\mid n}\frac{\mu(a)}a x_{n/a}.
~~~

We use $C$ also for absolute constants in estimates. Then $\lambda=C^{-1}f$ has integer entries by the integral Euler factorization. Put $A=C^{-1}R$. We have

~~~math
       \|A\|_\infty<1/2,\qquad
       |A_n|\le |(C^{-1}y)_n|,\qquad
       |\lambda_n|\le 2|(C^{-1}y)_n|.                               \tag{3}
~~~

Indeed the [recurrence with both signs](separating-rational-functions-modulo-cyclotomic-factors.md#the-recurrence-with-both-signs) writes

~~~math
 R_m=J_m-\sum_{j+k=m,\ j,k>0}\frac{k}{m}g_j R_k,\qquad
                      \|J\|_2+\|g\|_2\ll\sqrt h .
~~~

Apply the [bilinear divisor inequality (4)](the-number-of-prime-divisors-at-the-first-trace-crossing.md#a-bilinear-estimate-on-divisors) to the second term after inversion, and Cauchy–Schwarz to the first term. This gives $`\|A\|_\infty\ll\sqrt h(1+\|R_{\lt N}\|_2)\ll\sqrt h+c`$. Fix $c$ and then the upper limit on $h$ small enough. Since $A+(C^{-1}y)=\lambda$ is integral, both remaining inequalities in (3) follow.

## Restricting the output to a small set

Use the [smooth divisor estimate (1)](a-restricted-bound-for-a-smooth-divisor-sum.md) with $B=16$. For $Q\ge2$ take its cutoff $`\psi_Q`$, equal to one through $\sqrt Q$ and zero from $Q$ on, and put $`B_a=\sum_{r\mid a}\mu(r)\psi_Q(a/r)`$. For any set $S\subseteq[1,N]$ of at most $Q^{16}$ integers,

~~~math
  \left\|\sum_{a\mid n}\frac{|B_a|}{\sqrt a} x_{n/a}
                       \right\|_{\ell^2(n\in S)}
         \ll L^2\|x\|_2.                                             \tag{4}
~~~

Also, for every nonempty $S$ with $`K=|S|`$,

~~~math
  \left\|\sum_{a\mid n}\frac{2^{\omega(a)}}{\sqrt a}|x_{n/a}|
                          \right\|_{\ell^2(n\in S)}
       \ll L^2\exp\!\left(C(\ln(2K))^{2/3}\right)\|x\|_2 .             \tag{5}
~~~

Here $\omega$ counts distinct prime factors. To obtain (5), use the [proof of the unsmoothed estimate (6)](a-restricted-bound-for-a-smooth-divisor-sum.md#two-variants) with every $`\xi_p=2`$. The Gram comparison there has factor $O(L^4)$, and the off-diagonal row bounds $`h_p`$ merely double. Taking $\delta=\min(1/2,(\ln(2K))^{-1/3})$ as there leaves the same three estimates for the logarithm of the norm.

## Reducing the number of indices repeatedly

Write $`X=\mathcal E_N/M`$ and $`K_0=(C_0 L)^{256}(1+X)^{16}`$ for a sufficiently large absolute $`C_0`$. Start with $S=[M,N]\cap\mathbb Z$. Whenever $`K=|S|>K_0`$, take $Q=K^{1/16}$ and retain just

~~~math
        S'=\{n\in S:\lambda_{n/a}\ne0
                        \text{ for some divisor } a\le Q\text{ of }n\}.
~~~

Let $J$ count all $\ell\in[M/Q,N]$ with $`\lambda_\ell\ne0`$. By integrality, (3) and (5) applied to $`x_n=\sqrt n\,|y_n|`$, if $J>0$ then

~~~math
   \frac{JM}Q\le \sum_{\ell}\ell|\lambda_\ell|^2
       \ll L^4\exp\!\left(C(\ln(2J))^{2/3}\right)\mathcal E_N ,
~~~

where the sum is over the $J$ indices. Bounding the exponential by $O(\sqrt J)$ gives $J\ll L^8 Q^2 X^2$. Thus $`|S'|\le QJ\le\sqrt K`$ by the choice of $`K_0`$, also true for $J=0$.

On $S\setminus S'$ the exact identity

~~~math
    0=\sum_{a\mid n}\frac{\psi_Q(a)}a \lambda_{n/a}
         =\sum_{a\mid n}\frac{B_a}a(y_{n/a}+R_{n/a})
~~~

isolates $`R_n`$ since $`B_1=1`$ and $`B_a=0`$ for $`1<a\le\sqrt Q`$. The $y$ terms have the form in (4) with input $`\sqrt j\,|y_j|`$ and an extra factor $1/\sqrt n$. The remaining $R$ terms have an extra factor $1/\sqrt a\le Q^{-1/4}$. Therefore

~~~math
     \sum_{n\in S\setminus S'} |R_n|^2
                \ll L^4\left(X+K^{-1/32}\|R\|_2^2\right).             \tag{6}
~~~

Continue with $S'$ in place of $S$. There are $O(L)$ passes since the logarithm of the set size at least halves. The deleted sets are disjoint. Their total cost is at most $`O(L^5 X)+\|R\|_2^2/4`$ by increasing $`C_0`$.

For the remaining at most $`K_0`$ indices, $R=CA$ and (3) imply

~~~math
              |R_n|\le\sum_{a\mid n}\frac{2^{\omega(a)}}a|y_{n/a}|
~~~

because $a$ has $2^{\omega(a)}$ squarefree divisors. Apply (5) with the same weighted input. Combining this with (6) gives

~~~math
   \sum_{n=M}^N|R_n|^2
     \le\tfrac14\|R\|_2^2+
         C L^5 X\exp\!\left(C(\ln(2+X))^{2/3}\right).                \tag{7}
~~~

Here the factor $\exp(C(\ln L)^{2/3})$ in the last squared norm is $O(L)$ and has been absorbed. If the tail has at least half the total energy, the second term in (7) is at least $c^2/(4h)$. Either $X\ge1/h$ or we may replace $X$ inside the logarithm by $1/h$. This gives (1) with an enlarged constant.

Finally, $`|R_n|\le 2h e^{nU}`$ by summing over expanding roots. For the integer in (2) the energy below it is at most $4h^2 M e^{2MU}$. Multiplying by $h$ gives at most

~~~math
       4 c_1(1+\ln v)e^{2c_1}v^{2c_1-1},\qquad v=\max(1,U/h^3).
~~~

This is below $c^2/2$ uniformly for small enough $`c_1`$. This proves (2), including $M\le N$. A matching upper bound that would preclude small $h$ is open.
