# The exact radius test for a product of ordinary counts

Let $`Y_m(y)`$ count the distinct sums of subsets of $1,y,\ldots,y^{m-1}$, including zero. Fix an integer $K\ge300$ and any set $`J\subseteq\{2,\ldots,K\}`$ containing $K$. Only one stride is needed, so one can take $`J=\{K\}`$. Put

~~~math
           R_m(y)=\min_{j\in J}\frac{Y_m(y)Y_m(y^j)}{Y_{(j+1)m}(y)},
                       \qquad n_m=(K+1)m .
~~~

For a prime $p$ call $`x\in\mathbb F_p^\times`$ eligible if $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$. The coefficients of the series below are finite nonnegative rationals,

~~~math
      a_N=\mathbb E_{p\ \text{of }n_N\text{ bits}}
                   \max_{x\ \text{eligible}} (R_N(x)-1)_+,
                        \qquad F(z)=\sum_{N\ge1}a_N z^N .
~~~

Use a uniform prime average and put the empty maximum equal to zero. Define

~~~math
           \sigma=\sup_{m\ge1,\ \alpha}
                 \frac{\ln^+ R_m(\alpha)}{m},
~~~

where $\alpha$ runs over nontorsion algebraic units. Here $\ln^+t=\max(0,\ln t)$.

## No boundary case at radius one

**Theorem.** The following alternatives exhaust all possibilities at this fixed choice of $K,J$.

* If $\sigma=0$, then $`a_N\le 2^{-n_N/2}`$ for all sufficiently large $N$. The radius of $F$ is at least $2^{(K+1)/2}$.
* If $\sigma>0$, then $`a_N=\exp((\sigma+o(1))N)`$. The radius is exactly $`e^{-\sigma}<1`$.

In particular, any single $`R_m(\alpha)>1`$ forces radius at most $`R_m(\alpha)^{-1/m}`$, even if the excess is just one in the integer product compared with the full count at one stride. There is also an entirely prime-field formula,

~~~math
   \boxed{\displaystyle
      \sigma=\sup_{\substack{m\ge1,\ p>2^{n_m^2}\\ x\ \text{eligible}}}
                           \frac{\ln^+ R_m(x)}m .}                    \tag{1}
~~~

There is no averaging on the right side. A single strict violation there suffices to prove exponential growth of the averaged excess at the original bit lengths.

By the [ordinary product theorem (1)–(2)](one-product-inequality-for-ordinary-subset-sums-at-every-fixed-stride.md#the-remaining-inequality), uniform growth of ordinary sums is equivalent to finding one fixed $K\ge300$ for which $F(1)$ is finite. This applies both to $`J=\{K\}`$ and to $`J=\{2,\ldots,K\}`$. Under growth every sufficiently large $K$ gives an eventual zero tail since $K\in J$. Under failure the positive fraction of simultaneous violations gives exponential lower growth at each $K$. Excluding the second alternative for one $K$ remains open.

## The upper bound at the original bit length

Put $`n=n_N`$. If $`R_N(x)>1`$ then $`Y_n(x)<4^N`$, by using $K\in J$. There is a collision in the first $2N+1$ positions. Trim a nonzero difference to its nonzero ends and adjust its sign. Some monic irreducible unit factor $P$ vanishes at $x$ modulo $p$. It has degree at most $2N$ and log measure $H\le\tfrac12\ln(2N+1)$ by Parseval and Jensen. It is noncyclotomic since a cyclotomic factor of degree at most $2N$ has order at most $8N^2$ by $\varphi(r)^2\ge r/2$, whereas $\sqrt p>8N^2$.

There are at most $2N\cdot3^{2N+1}$ candidate polynomials. For each fix one root $\alpha$. Keep one word for each distinct value at $\alpha$ at length $n$, stopping as soon as $4^N+1$ words have been kept. A nonzero difference between kept values has log absolute norm at most

~~~math
                    2N\ln n+nH=O(n\ln n)
~~~

and excludes $O(\ln n)$ primes of this bit length. Exclude the primes for all pairs and candidates. The number excluded is at most

~~~math
                    O\left(N\ln n\cdot 3^{2N+1}(4^N+1)^2\right).
~~~

At every other prime, the kept values stay distinct at every root of $P$ in the field. When $`Y_n(x)<4^N`$, the stopping threshold could not have been reached. All the values were therefore kept. The entire partition by sums agrees at $\alpha$ and $x$, since an algebraic equality always reduces to an equality in the field. This also gives equality for every sublist, hence $`R_N(x)=R_N(\alpha)`$.

Each excluded prime costs at most $4^N$ in the maximum. By the prime number theorem the total contribution to the average is at most $2^{-n/2}$ for large $N$, since $`2\log_2 3+6<(K+1)/2`$. We obtain

~~~math
                      a_N\le e^{N\sigma}-1+2^{-n/2}.                  \tag{2}
~~~

## Amplifying one strict violation

Fix $`R_m(\alpha)>1`$. Then $`Y_{n_m}(\alpha)<4^m`$. In particular $`H=\ln M(\alpha)<1/50`$ by the [small ordinary support bound after (5)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain), since $2/(K+1)\le1/150$.

Apply the [repetition proof (6)](one-product-inequality-for-ordinary-subset-sums-at-every-fixed-stride.md#repetition-at-all-large-prime-widths) to this $m,\alpha$. Its hypotheses hold since $`Y_{n_m}(\alpha)<4^m\le2^{n_m/8}`$ and $`2H<1`$. In particular the proof of (6) requires no degree stability at the fixed strides. For each large $N$, either of the two largest primes $b\le N/m$ gives an irreducible substitution and a root $\beta$ satisfying $\beta^b=\alpha$. The $b$ independent residue classes give

~~~math
             \ln R_N(\beta)=b\ln R_m(\alpha)+o(b).
~~~

The error remains $o(b)$ under the minimum over the fixed finite list. At a positive fraction of the $`n_N`$-bit primes, one choice of $b$ and an eligible $x$ transfer the entire partition at $\beta$. The fraction is bounded below in terms of the fixed example and $K$. Therefore

~~~math
               \liminf_{N\to\infty}\frac{\ln a_N}{N}
                          \ge\frac{\ln R_m(\alpha)}m .
~~~

Taking the supremum gives the matching rate in (2) when $\sigma>0$. The assertions on radii follow by the root test.

## A single finite test for each width

In the right side of (1), a positive contribution gives the same short factor $P$ as before with $N=m$. Now every nonzero difference norm at $\alpha$ has logarithm bounded by $`2m\ln n_m+(n_m/2)\ln(2m+1)<n_m^2\ln2`$. Consequently the full partition transfers with no excluded primes. This proves the upper bound in (1).

Conversely, for any fixed positive contribution on the algebraic side, $`2H<1`$ as above. The [degree-one prime count](recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) provides arbitrarily large primes with an eligible reduction. Avoid the prime divisors of the finitely many nonzero difference norms to preserve the fixed partition. This proves (1).

Although the prime formulation allows arbitrarily large primes, the exact maximum of $`\max(1,R_m)`$ at each $m$ uses only the noncyclotomic irreducible unit factors of the nonzero ternary words on $2m+1$ sites and the default value one. The number of widths is still unbounded. The result supplies no degree or length cutoff.
