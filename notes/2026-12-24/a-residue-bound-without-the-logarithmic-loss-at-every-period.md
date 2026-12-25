# A residue bound without the logarithmic loss at every period

## The two cutoffs in a prime cycle

For each $n$ take an $n$-bit prime $p$ and a multiplier $x$ of order at least $n$ minimizing the full count of ordinary subset sums. Write

~~~math
    S_v=\ln\left|\sum_{i=0}^{v-1}\{0,x^i\}\right|,\qquad
                        s=S_n/n,\quad L=\ln(1/s).
~~~

Use the same tests as in the [earlier estimate at typical periods](removing-the-logarithmic-loss-at-typical-periods.md#a-bound-in-the-original-prime-cycle). Each input $A\subseteq[0,n)$ must have a value of its binary sum with at least $`2^{|A|}\exp(-S_{|A|})`$ representations. Fix a Boolean expression on finitely many cyclic translates of such sets, and intersect its output with an arbitrary interval. For each $q$ let $`Z_q`$ be the supremum, over all resulting sets $V$ and all minimizing pairs at this width, of

~~~math
            \frac1n\sum_{j\bmod q}
             \left|\#\{i\in V:i\equiv j\bmod q\}-|V|/q\right| .
~~~

**Theorem.** Suppose uniform exponential growth fails. Fix $`0<\epsilon<1`$, $`0<r\le1`$ and $D>1+\eta$ with $\eta>0$. On a set of band indices $j$ of lower logarithmic density at least $1-\epsilon$, for all sufficiently large $j$, all $`2^j\le n<2^{j+1}`$ and all integers $s^{-1-\eta}\le X\le s^{-D}$,

~~~math
  \boxed{\begin{aligned}
        \max_{q\le X} Z_q
             &\ll \frac{s^{1/3}}{L}\sqrt{Xs},
        \\ \left(\frac1X\sum_{q\le X} Z_q^r\right)^{1/r}
                +\max_{2^l\le X} Z_{2^l}
             &\ll \frac{s^{1/3}}{L^2}\sqrt{Xs}.
  \end{aligned}}                                                       \tag{1}
~~~

Implied constants depend only on the fixed parameters and the expression. The second maximum uses nonnegative integers $l$. Its bound holds also for the maximum over $q\le X$ with an odd divisor in $[s^{-\kappa},s^{-1/3}]$ for any fixed $`0<\kappa<1/3`$, allowing dependence on $\kappa$.

Thus vanishing discrepancy is necessary

* for **all** moduli through $X=o(s^{-5/3}L^2)$,
* for every power of two and outside a proportion tending to zero of the moduli through $X=o(s^{-5/3}L^4)$.

For smaller $X$ than in (1), use the first maximum at $\lceil s^{-1-\eta}\rceil$ with any fixed $`0<\eta<2/3`$. The average and the pointwise bounds allow different witnesses at each modulus. These cutoffs gain factors $L$ and $L^2$ respectively over the preceding all-period and typical-period estimates.

## The integral on one word

Use the [integral and row notation](removing-the-logarithmic-loss-at-typical-periods.md#a-divisor-estimate-for-arbitrary-lists). Thus $\alpha$ is a nontorsion unit with small log measure $H$, exponent gcd one and no nontorsion unit of at most its degree having log measure at most $H/2$. Write $`L_H=\ln(1/H)`$. For Haar probability on the character group of $\mathbb Z[\beta]$ let

~~~math
   F_{\beta,t}(A)=-\ln\int\exp\left(-\frac t4\sum_{i\in A}
                    (1-\cos(2\pi x_i))\right)d\chi,
                    \quad \chi(\beta^i)=\exp(2\pi\mathrm i x_i).
~~~

Put $`f=F_{\alpha,1}`$. This is a monotone, translation invariant submodular lower bound on the negative logarithm of the largest ordinary binary atom. For a nonempty finite set of positions $A$ let $`z_q(A)`$ denote its total variation distance from uniform modulo $q$. Fix $R\ge1$ and define

~~~math
 \mathcal D(A)=\frac{f(A)}{H|A|}-1+C_R H^R,\qquad
                      g(v)=\sqrt{\frac{1+v}{\ln(2+v)}} .
~~~

For $q\le H^{-D}$ and $`C_R`$ sufficiently large, we claim

~~~math
 \boxed{\begin{aligned}
        z_q(A)&\ll_R \mathcal D(A)\, g(qH L_H),
        \\ z_q(A)&\ll_R \mathcal D(A)\, g(qH/\ln m)
          &&\text{if }m\mid q,\quad L_H^7\le m\le H^{-1/2},
         \quad m\text{ odd or }q/m\text{ a power of two}.
 \end{aligned}}                                                       \tag{2}
~~~

Here $H$ must be small in terms of $D,R$. We use that $g$ is increasing by differentiation and $`g(Cv)\ll_C g(v)`$ for every fixed $C>0$.

**Every modulus.** Choose a prime $`m\asymp_R L_H`$ with $y=\alpha^m$ having exponent gcd one. This is possible by the [count of primes requiring no further splitting](independent-tests-on-the-rows-of-an-odd-stride.md#many-primes-need-no-further-splitting). The log measure of $y$ is $b=mH$. For $`A_i=\{j:i+mj\in A\}`$, $`0\le i<m`$, the [prime row estimate (3)](independent-tests-on-the-rows-of-an-odd-stride.md#the-integral-and-the-lattice-costs-of-the-rows) gives

~~~math
               f(A)\ge(1-O_R(H^R))m^{-1}\sum_i C_y(A_i)
~~~

at price $\ln\sqrt2$ by taking the lower constant for $m$ sufficiently large. Put $h=\gcd(q,m)$ and $Q=q/h$. The [pivot covering bound (1)](covering-the-pivots-in-a-cyclic-family-of-relation-spaces.md#a-logarithmic-improvement-for-all-periods) at $y$ gives

~~~math
         \sum_{i:A_i\ne\varnothing}\frac{|A_i|}{|A|} z_Q(A_i)
                            \ll \mathcal D(A)\, g(Qb).
~~~

Its cutoff exceeds $Q$, since $`b\ll_R H L_H`$. If $Q=1$ the left side is zero and the lower bound $`C_y(A_i)\ge b|A_i|`$ still gives $\mathcal D(A)\ge0$. The left side plus $`z_h(A)`$ dominates $`z_q(A)`$ by replacing the conditional laws by uniform on the corresponding classes modulo $h$. If $h=m$ the [direct residue estimate](a-binary-count-at-growing-periods-by-averaging-over-prime-rows.md#combining-the-rows-in-fourier-inversion) gives $`z_m(A)\ll\mathcal D(A)`$ since $b\to0$ and its smaller Gaussian parameter is $\gg1/H$. Otherwise $h=1$. This proves the first part of (2).

## Charging more on the rows of a divisor

For general $m$ as in the second assertion of (2) let

~~~math
   y=\alpha^m,\quad e=[\mathbb Q(\alpha):\mathbb Q(y)],\quad
   a=\text{exponent gcd at }y,\quad \gamma=y^a,\quad t=m/e,\quad b=tH .
~~~

The [divisor argument (3)](removing-the-logarithmic-loss-at-typical-periods.md#a-divisor-estimate-for-arbitrary-lists) gives $\sqrt m\le t\le m$, $\ln M(\gamma)=b\le\sqrt H$, and

~~~math
        f(A)\ge t^{-1}\sum_{i,j} F_{\gamma,t}(A_{ij}),\qquad
        A_{ij}=\{k:i+mj+ma k\in A\}
                             \quad(0\le i\lt m,\ 0\le j\lt a).
~~~

Let $`C_{\gamma,v}`$ denote lattice cost at $\gamma$ with price $v$ for each dimension missing from the relation lattice. We use

~~~math
  F_{\gamma,t}(I)\ge(1-O(\exp(-c\sqrt t)))C_{\gamma,v}(I),
                    \qquad v=\tfrac18\ln t .                        \tag{3}
~~~

Here is the dependence on $t$ in the [large parameter proof (4)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#large-parameters). Its integral parameter is $t/4$ and its Gaussian width is $\sigma=\sqrt t/\pi$. Choose the intermediate optimizer at price $`w=v+1+\ln C_0`$ with $`C_0\ge1`$ the absolute constant bounding the projected lattice there. Since $\sigma\ge e^w$ for large $t$, the negative log cost per missing dimension from the projection is at least $`w-\ln C_0\ge v`$.

For the optimizer determinant use the [relative estimate (4) for the dual lattice](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) with slope parameter $`a_0=e^{-w}`$ and dual width $`s_0=1/(2\pi\sigma)`$. In that proof the blocks of small slope have relative loss at most
$`-\ln(1-\exp(-c a_0^4/s_0^2))/\ln(1/a_0)`$.
The single vectors have relative loss $`O(\exp(-c a_0^2/s_0^2))`$ by the one-dimensional derivative bound there. Since $`a_0^4/s_0^2\gg\sqrt t`$, the relative error is $O(\exp(-c'\sqrt t))$. This proves (3) by testing the intermediate optimizer in the minimum at $v$. In particular the error is $`O_R(H^R)`$ since $`t\ge L_H^{7/2}`$.

Take $h=\gcd(a,q/m)$ and $Q=q/(mh)$. At $\gamma$ the modulus $Q$ is admissible, and below the cutoff since $b\le\sqrt H$. Now the [pivot bound at growing price (13)](covering-the-pivots-in-a-cyclic-family-of-relation-spaces.md#a-growing-price-for-a-missing-dimension) gives

~~~math
       \sum_{i,j:A_{ij}\ne\varnothing}\frac{|A_{ij}|}{|A|}z_Q(A_{ij})
                  \ll \mathcal D(A)\,g(Qb/v).
~~~

The [residue recombination](removing-the-logarithmic-loss-at-typical-periods.md#combining-the-residue-counts) is unchanged. Adding $`z_{mh}(A)`$ to the left side bounds $`z_q(A)`$ from above, and $`z_{mh}(A)\ll\mathcal D(A)`$ by the direct test since the log measure at $mh$ is still $b$. As $Qb\le qH$ and $v\gg\ln m$, this proves (2).

## Extending a small odd divisor

The following intermediate estimate is useful for the first moment. For every odd $m\mid q$ with $1\le m\le H^{-1/2}$ we have

~~~math
             z_q(A)\ll_R\mathcal D(A)\,
                         g\big(qH\max(1,L_H/m)\big).                 \tag{4}
~~~

To prove this extend $m$ to $k=3^j m$ with the first $j\ge0$ for which
$`t=k/[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]\ge C'_R L_H`$, for a sufficiently large fixed $`C'_R`$. Such $j$ exists since $t\ge\sqrt k$. The value grows by at most a factor of three per step by field inclusion. Thus $`t\le\max(m,3C'_R L_H)`$, and $b=tH\le\sqrt H$ for $H$ small. Let $a$ be the exponent gcd at $\alpha^k$ and take $\gamma=\alpha^{ka}$. Apply the [ordinary fixed-price row estimate (3)](independent-tests-on-the-rows-of-an-odd-stride.md#the-integral-and-the-lattice-costs-of-the-rows) with this stride. The error is $`O_R(H^R)`$.

Take $h=\gcd(q,ka)$, $Q=q/h$. The row coordinate maps $i+kj+ka l$ carry the $Q$ residues of $l$ bijectively to one class modulo $h$ in $\mathbb Z/q$. The row bound from (1) of the pivot argument uses $g(Qb)$, with every modulus admissible since $k$ is odd. As $m\mid h$ this factor is at most a constant times the one in (4). Finally $\ln M(\alpha^h)\le\ln M(\alpha^{ka})=b$ since powering by $ka/h$ loses degree by at most that factor. Thus the [direct residue estimate](a-binary-count-at-growing-periods-by-averaging-over-prime-rows.md#combining-the-rows-in-fourier-inversion) at $h$ applies again, with smaller Gaussian parameter $\gg1/H$. Recombination as above proves (4).

## Returning to the prime and counting the moduli

Use the [same band selection](a-residue-test-for-slow-binary-growth-throughout-dyadic-bands.md#selecting-the-bands) and the [submodular intersection estimate](a-residue-test-for-slow-binary-growth-throughout-dyadic-bands.md#applying-the-binary-estimate) with $R=1$. Throughout the selected bands, the binary partitions agree with those at a unit satisfying our assumptions, $H\sim s$, and every nonempty intersection $U$ needed in the Boolean expansion satisfies

~~~math
                      |U|\mathcal D(U)/n\ll s^{1/3}/L .
~~~

Use (2) with $D$ increased by one, multiply by $`2|U|/n`$ and sum by inclusion–exclusion. This gives for every $q\le X$,

~~~math
           Z_q\ll (s^{1/3}/L)\, g(XsL)
                   \ll_\eta (s^{1/3}/L)\sqrt{Xs}
~~~

since $\ln(Xs)\ge\eta L$. If $m\mid q$ is odd or $q/m$ is a power of two, and $L^8\le m\le s^{-1/3}$, we also have

~~~math
         Z_q\ll (s^{1/3}/L)\, g(Xs/\ln m)
                   \ll_\eta \frac{s^{1/3}}{L^2}\sqrt{Xs}
                                      \sqrt{\frac{L}{\ln m}} .        \tag{5}
~~~

Here $\ln(Xs/\ln m)\ge\eta L-\ln L$ and $Xs/\ln m\to\infty$. This proves the assertion for suitable odd divisors and for powers of two at least $s^{-1/3}$ by choosing the largest dyadic $m\le s^{-1/3}$. For smaller powers the first part of (2) with $q$ itself gives $`Z_q\ll s^{1/3}/L`$, which suffices.

For a uniform $q\le X$ take $M(q)$ to be the largest odd divisor at most $s^{-1/3}$. By [counting the small prime factors (9)](removing-the-logarithmic-loss-at-typical-periods.md#counting-the-moduli-and-proving-the-theorem),

~~~math
          \Pr(\ln M(q)\lt yL)\ll_D y+1/L\qquad(0\lt y\le1/6).
~~~

Divide $`Z_q`$ by $s^{1/3}\sqrt{Xs}/L^2$. For $`m=M(q)<L^8`$ we use (4). Since $\ln(Xs)\ge\eta L$ it bounds the ratio by
$O(\sqrt L+L/\sqrt m)$.
The total contribution of the first term to the mean is $O((\ln L)/\sqrt L)$. For $`2^j\le m<2^{j+1}`$ the second contributes $O((j+1)2^{-j/2})$ by the small prime factor estimate, summable uniformly. This proves a bounded first moment on this part. For $M(q)\ge L^8$ use (5) at $m=M(q)$. On each dyadic interval $[y/2,y)$ for $\ln M(q)/L$ below $1/6$ meeting this range we have $1/L\le y$. Its contribution is $O(y^{1-r/2})$. The sum is bounded for $`0<r\le1`$ and the ratio is bounded above that range of intervals. This proves (1), using concavity for the smaller moments on the first part.

The estimates give a larger range in which a qualifying discrepancy would contradict slow growth. Establishing the existence of such a discrepancy, or an absolute positive lower bound on $s$, remains open.
