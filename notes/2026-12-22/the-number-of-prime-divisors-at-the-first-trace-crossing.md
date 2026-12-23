# The number of prime divisors at the first trace crossing

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit. Write $d$ for its degree, $`z_i`$ for its conjugate roots and

~~~math
     H=\ln M(P),\qquad U=\max_i\ln|z_i|,\qquad
     Y=dU,\qquad D=\ln d,\qquad L=\ln D .
~~~

We take $H>0$ sufficiently small, so $d$ is large. There is no assumption on the number of expanding roots or on quotients of conjugates. Fold the roots outside the disk inside along their rays and compare the resulting traces with the original integer traces,

~~~math
       w_i=\frac{z_i}{\max(1,|z_i|)^2},\qquad
       t_n=\sum_i z_i^n,\qquad s_n=\sum_i w_i^n,\qquad
       R_n=\frac{t_n-s_n}{n} \qquad(n\ge1).
~~~

Let $\omega(n)$ denote the number of **distinct** prime divisors of $n$, with $\omega(1)=0$.

## A bound on the distribution of the error

There is an absolute constant $c>0$ such that for the first $N$ with

~~~math
                    \sum_{n\le N}|R_n|^2\ge c^2/H
~~~

we have, for every fixed real $\alpha\ge1$,

~~~math
    \boxed{\displaystyle
       \sum_{n\le N}\frac{|R_n|^2}{(1+1/\alpha)^{\omega(n)}}
                      \ll_\alpha L^2 Y D^\alpha .}                   \tag{1}
~~~

The crossing exists and $N\le d^{O(1)}$. This uses the full list of expanding roots, including arbitrarily many roots very close to the unit circle.

**Scope and correction.** The [quadratic bound from radial slits](../../research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md) gives $(6+10Y)H\ge1$. In particular a proposed application with $H\le D^{-3+o(1)}$ and $Y\le D^{o(1)}$ has empty hypotheses. In fact the total crossing energy is $O(1/H)=O(Y)$ by the recurrence below, so (1) alone imposes no further restriction. We retain the proof to isolate its local estimate. For every integer $1\le K\le N$, writing $`\mathcal E_N=\sum_{n\le N}|s_n|^2/n`$, we have

~~~math
 \sum_{n\le N}\frac{|R_n|^2}{(1+1/\alpha)^{\omega(n)}}
     \ll_\alpha L^2\left(\sum_{n\le K}|R_n|^2+
                              \frac{D^{\alpha-1}}K\mathcal E_N\right).
                                                                    \tag{2}
~~~

This follows by using $K$ in place of $M$ in the last two sections of the proof of (1), before invoking the global bounds (7). The [iteration using a smooth divisor sum](the-energy-of-the-folded-traces-at-the-first-crossing.md) removes the weights and gives a lower bound for $`\mathcal E_N`$ even after arbitrary cyclotomic corrections.

The proof uses the [first crossing for normalized traces](separating-rational-functions-modulo-cyclotomic-factors.md#a-finite-distance-bound). We need a new estimate on the **divisors** of each index to make Möbius inversion preserve the small size of the error at that crossing.

## A bilinear estimate on divisors

For arbitrary sequences $u,v$ on the positive integers and every positive integer $m$,

~~~math
             \sum_{a\mid m}\frac1a
               \sum_{j+k=m/a,\ j,k\ge1}|u_j v_k|
                       \ll \|u\|_2\|v\|_2 .                         \tag{4}
~~~

It suffices by symmetry to treat $j\le k$. Split into dyadic ranges $`Q\le a<2Q`$ with $Q\le m$ and set $B=m/Q$. Then $`B/4<k\le B`$. The possible values of $m/a$ in this range are separated by at least $B/(4Q)$, by subtracting the two fractions.

First take $j\le B/Q$. For each $k$ there are $O(1)$ such $j$, and for each $j$ there are at most $Q$ possible $k$. Applying Cauchy–Schwarz to the pairs and dividing by $Q$ gives a bound $`O(Q^{-1/2}\|u\|_2\|v\|_2)`$, summable over dyadic $Q$.

For the other $j$ use ranges $`2^{-\ell-1}B<j\le2^{-\ell}B`$ with $\ell\ge0$ and $2^{-\ell}>1/Q$. Each $k$ has $O(2^{-\ell}Q)$ possible $j$ by the same separation. Thus this part costs at most

~~~math
            C 2^{-\ell/2}
              \|u\|_{2,(2^{-\ell-1}B,2^{-\ell}B]}
              \|v\|_{2,(B/4,B]} .
~~~

For fixed $\ell$ sum over dyadic $Q$ by Cauchy–Schwarz, using the bounded overlap of both families of intervals. Summing in $\ell$ proves (4).

## Integrality after inversion

Write $`y_n=s_n/n`$ and let $\mu$ be the Möbius function. Put

~~~math
                A_m=\sum_{a\mid m}\frac{\mu(a)}a R_{m/a}.
~~~

By the [Euler factorization for the integer traces](integer-traces-and-displacement-of-the-angles.md#the-two-trace-sequences),

~~~math
                 A_m+\sum_{a\mid m}\frac{\mu(a)}a y_{m/a}
                                       \in\mathbb Z .                \tag{5}
~~~

We claim $`|A_m|<1/2`$ for all $m\le N$. Indeed, let

~~~math
       1+b(T)=\prod_{|z_i|>1}\frac{1-z_iT}{1-\bar z_i^{-1}T}.
~~~

Its boundary modulus is $e^H$, so $`\|b\|_2=\sqrt{e^{2H}-1}\ll\sqrt H`$ for the coefficients of positive index. Logarithmic differentiation gives

~~~math
             R_m=-b_m-\sum_{j+k=m,\ j,k\ge1}\frac{k}{m}b_j R_k .
~~~

The recurrence and unboundedness of $R$ are also proved in [the Blaschke calculation (5)](integer-traces-and-displacement-of-the-angles.md#no-large-jump-in-the-error-sequence). The [stopping estimate (2)](separating-rational-functions-modulo-cyclotomic-factors.md#a-finite-distance-bound) with denominator one gives

~~~math
            N\ll U^{-1}\left(\ln\frac{2}{HU}+\frac HU\right)
                     \le d^{O(1)}
~~~

by $U\ge H/d$ and the [one-variable bound](a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) $H\gg 1/d$. We may decrease the constant $c$ from that estimate since an earlier crossing satisfies the same upper bound.

On the divisors of $m$ the linear term in the recurrence costs at most $`\|b\|_2(\sum_{a\ge1}a^{-2})^{1/2}`$ after weighting by $1/a$. For the other term drop the ratio bounded by one and apply (4) with $v=R$ restricted to indices below $N$. We obtain

~~~math
       |A_m|\ll\sqrt H(1+\|R_{\lt N}\|_2)\ll\sqrt H+c .
~~~

Taking $c$ and then $H$ small proves the claim. In (5) the distance from $`A_m`$ to an integer is now $`|A_m|`$. Consequently

~~~math
               |A_m|\le\left|\sum_{a\mid m}
                              \frac{\mu(a)}a y_{m/a}\right|
                                \qquad(m\le N).                     \tag{6}
~~~

## Controlling the short prefix

Put $M=\lceil1/U\rceil$. We record

~~~math
             \sum_{n\le\max(2M,N)} n |y_n|^2\ll dD,
              \qquad
             \sum_{n\le M}|R_n|^2\ll YD .                            \tag{7}
~~~

For the first estimate take $B=\max(d,2M,N)$ and $r=e^{-1/B}$. Then

~~~math
           \sum_{n\ge1}\frac{|s_n|^2}{n}r^n
                             =-\sum_{i,j}\ln|1-rw_i\bar w_j|.
~~~

The diagonal contributes $O(d\ln B)$. Off the diagonal,

~~~math
       |1-rw_i\bar w_j|\ge \sqrt r\,|1-w_i\bar w_j|
                    \ge\sqrt r\,\frac{|z_i-z_j|}
                              {\max(1,|z_i|)\max(1,|z_j|)} .
~~~

The last inequality follows directly for one root inside and one outside, and from $`|1-u\bar v|\ge|u-v|`$ in the disk for roots on the same side. The product of the distances over ordered pairs of distinct roots is the absolute discriminant, at least one. The off-diagonal sum is therefore at most $2dH+d^2/(2B)$. This gives the first estimate since $\ln B\ll D$.

For the second put $`u_i=\ln|z_i|`$. For $\ell\ge1$ define

~~~math
          v_{\ell,n}=\sum_{u_i>0}(u_i/U)^\ell w_i^n .
~~~

Use the probability measure on the circle whose moments of orders $n\ge1$ are $`w_i^n`$, given by the Poisson measure at $`w_i`$ or a point mass on the boundary. Sum these measures over all roots and convolve with the Fejér kernel of order $2M$ having Fourier coefficients $`(1-|n|/(2M))_+`$. Call the resulting density $f$. Use just the expanding roots with weights $`(u_i/U)^\ell`$ and the same convolution to make a density $g$. By positivity and the first estimate in (7),

~~~math
       0\le g\le f,\qquad \int f=d,\qquad \int g\le H/U,
                    \qquad \|f-d\|_2^2\ll MdD .
~~~

Consequently $`\|g\|_2^2\le\int fg\le dH/U+\|g\|_2\|f-d\|_2`$, so $`\|g\|_2^2\ll MdD`$. The Fejér coefficients are at least $1/2$ through $M$. Parseval gives $`\sum_{n\le M}|v_{\ell,n}|^2\ll MdD`$ uniformly in $\ell$. Now use $`z_i^n=w_i^n e^{2nu_i}`$ at the expanding roots to write

~~~math
             R_n=\sum_{\ell\ge1}
                   \frac{2^\ell U^\ell n^{\ell-1}}{\ell!}v_{\ell,n}.
~~~

Since $MU\le2$, the triangle inequality gives $`\|R_{\le M}\|_2\ll U\sqrt{MdD}`$, proving (7).

## The weight on distinct prime factors

Set $W(m)=(1+1/\alpha)^{-\omega(m)}$. For every sequence $x$ we have

~~~math
         W(m)\left|\sum_{a\mid m}\frac{\mu(a)}a x_{m/a}\right|^2
          \le\sum_{a\mid m}\frac{\mu(a)^2\alpha^{\omega(a)}}{a^2}
                                                    |x_{m/a}|^2 .   \tag{8}
~~~

This is Cauchy–Schwarz since the sum of $\alpha^{-\omega(a)}$ over squarefree divisors of $m$ is $1/W(m)$.

For $u\ge1$,

~~~math
       \sum_{a\le u}\alpha^{\omega(a)}
                \le u \prod_{p\le u}\left(1+\frac{\alpha-1}{p}\right)
                \ll_\alpha u\big(\ln(2u)\big)^{\alpha-1} ,             \tag{9}
~~~

where $p$ ranges over primes. The first inequality expands the weights into a sum over squarefree divisors. For the second we use $`\sum_{p\le u}1/p\le\ln\ln u+O(1)`$ for $u\ge3$. Indeed $`\sum_{p\le u}(\ln p)/p\ll\ln u`$ by counting their multiples up to $u$ and bounding by twice $\ln(\lfloor u\rfloor!)/u$. Thus replacing $1/p$ by $p^{-1-1/\ln u}$ costs $O(1)$, and the latter sum is at most $\ln\zeta(1+1/\ln u)\le\ln(1+\ln u)$.

For $m\le\min(M,N)$ apply (8) with $x=R$. Summing and using (9) gives

~~~math
             \sum_{m\le\min(M,N)}W(m)|A_m|^2
                       \ll_\alpha\sum_{n\le M}|R_n|^2\ll_\alpha YD .
~~~

For $`M<m\le N`$ use (6) before (8), so we may use $x=y$. Group by $n=m/a$. By (9) on dyadic intervals, uniformly for $n\le N$,

~~~math
       \sum_{M/n\lt a\le N/n}\frac{\alpha^{\omega(a)}}{a^2}
                        \ll_\alpha D^{\alpha-1}\frac nM
~~~

since $\ln(2N)\ll D$. We get

~~~math
        \sum_{M\lt m\le N} W(m)|A_m|^2
             \ll_\alpha\frac{D^{\alpha-1}}M\sum_{n\le N}n |y_n|^2
             \ll_\alpha YD^\alpha .                                \tag{10}
~~~

## Returning from the Möbius transform

For the operator $`(Cx)_n=\sum_{a\mid n} x_{n/a}/a`$ on indices through $N$, we claim

~~~math
                         \|C\|_{2\to2}\ll L .
~~~

Split each denominator into a factor supported on primes at most $D^2$ and a factor supported on larger primes. The corresponding operators compose to give $C$. For the first one use the triangle inequality. Each individual dilation has operator norm at most one before its weight, so the first norm is at most $`\prod_{p\le D^2}(1-1/p)^{-1}\ll L`$ by the prime sum estimate above.

For the second operator restrict $a$ to the integers with all prime factors above $D^2$, including $a=1$. For any $n\le N$ the sum of $1/\sqrt a$ over such divisors of $n$ is bounded by

~~~math
                \prod_{\substack{p\mid n\\p>D^2}}
                      (1-p^{-1/2})^{-1}
                \le \exp\big(O((\ln N)/D)\big)\ll1 .
~~~

Cauchy–Schwarz bounds the square of the second operator at $n$ by a constant times $`\sum_{a\mid n}|x_{n/a}|^2/a^{3/2}`$. Summing over $n$ gives a bounded squared norm, proving the claim.

Since $W(n)\le W(n/a)$ whenever $a\mid n$, the same norm bound holds with weights $W$. Indeed $`\sqrt{W(n)}|(Cx)_n|\le (C(\sqrt W\,|x|))_n`$. Möbius inversion gives $R=CA$ on this prefix. Combining the short prefix bound for $A$ with (10) and the squared operator norm proves (1).
