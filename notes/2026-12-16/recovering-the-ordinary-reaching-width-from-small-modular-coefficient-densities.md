# Recovering a subset-sum reaching width from a small Eisenstein coefficient discrepancy

Fix a prime $B$. The positive coefficients of the weight-two form $(B E_2(B\tau)-E_2(\tau))/24$ are $a_0(j)=\sum_{d\mid j,\,B\nmid d}d$. Suppose a sequence of bits $c_d$ agrees with $\mathbf 1_{B\nmid d}$ below $M$, vanishes above $CM$ for a fixed $C\ge1$, and is arbitrary in between. Write $a(j)=\sum_{d\mid j}d c_d$, the coefficient of $q^j$ in $\sum_d d c_d q^d/(1-q^d)$. Let $\rho_\ell$ be the natural density of $j$ for which $a(j)\ne a_0(j)\pmod\ell$, with the density taken at fixed $M$ and fixed prime $\ell$.

**Theorem.** Put $L=\ln\ln M$. For every fixed $c>0$, along every sequence with $\ell\to\infty$, $c\ell\le L$ and $L=o(\ell^2)$,
~~~math
                 \rho_\ell=(1+o(1))\exp[-L/(\ell-1)] .                 \tag{1}
~~~
The estimate is uniform over the transition bits and remains relative when the density tends to zero. The earlier additive approximation determines its limit when $L/\ell$ stays bounded. [Additive approximation and Eisenstein normalization](the-density-of-modular-coefficient-disagreements-at-the-first-drop.md)

## A factorization with error below the density being measured

Write $v=L/(\ell-1)$ and $b=\sqrt{\ell(1+v)}$. Then $b/(1+v)\to\infty$, $b=o(\ell)$ and $b=o(L)$. Let $y$ be the largest dyadic power at most $M^{\exp(-b)}$, let $Z$ be the first dyadic power greater than $CM$, and put $T=M^{\exp(-b/2)}$.

At a fixed finite collection of primes $r$, the natural densities of prescribed valuations are their joint probabilities for independent $V_r$ with $\Pr(V_r\ge k)=r^{-k}$. This follows from the Chinese remainder theorem by truncation. At each fixed $\ell$ the coefficient $a_0(j)=\sigma(j/B^{v_B(j)})$ vanishes modulo $\ell$ at density one. Indeed the reciprocal sum over primes $r\ne B$ congruent to $-1\bmod\ell$ diverges, and $V_r=1$ gives a zero factor. The coefficient $a(j)$ is periodic, so $\rho_\ell=\Pr(\ell\nmid a(j))$. All events below involve finitely many primes at each $M$.

Let $H=\prod_{r<y}r^{V_r}$. Since $\mathbb E\ln H=O(\ln y)$, the probability that $H\ge T$ is $O(e^{-b/2})$. For the primes in $[y,Z)$ discard repeated factors and pairs of distinct factors in the same dyadic bin. Their combined probability is $O(1/\ln y)$ by summing $r^{-2}$ and the squared reciprocal sums in each bin. The number $K$ of distinct prime factors in this range has mean $b+O(1)$ by Mertens' theorem. Independence gives $\mathbb E e^K\le\exp((e-1)(b+O(1)))$, so the event $K>10b$ also costs $O(e^{-b})$.

Discard integers with a divisor in $(M/(2T),2CMT]$. For these endpoints $u,z$ we have $2u\le z\le u^2$ and $\ln(z/u)/\ln u\asymp e^{-b/2}$. Ford's Theorem 1(v), with the integer-counting endpoint sent to infinity at fixed $M$, gives an upper density $O(e^{-\kappa b/2})$ with $\kappa=1-(1+\ln\ln2)/\ln2>0$. Thus the total probability discarded is $o(e^{-v})$. [Ford, Theorem 1(v)](https://arxiv.org/pdf/math/0401223#page=5)

When the bins have admissible occupancy and $K\le10b$, write $s_i$ for their left endpoints and $r_i$ for the actual primes. Define
~~~math
 Q(z_1,\ldots,z_K)=
       \sum_{\substack{I\subseteq\{1,\ldots,K\}\\\prod_{i\in I}s_i<M}}
                   \prod_{i\in I}z_i .
~~~
Outside these occupancy conditions assign the large-prime factor the value one. In either case this factor depends only on primes at least $y$ and is independent of $H$. Off the discarded events,
~~~math
                        a(j)=a_0(H)Q(r_1,\ldots,r_K).                  \tag{2}
~~~
Indeed $2^{10b}<T$ eventually. A selected prime product divides $j$ and is below $MT$, so it is at most $M/(2T)$. Every divisor of $H$ keeps this product below $M$. An omitted prime product is at least $M$ and therefore greater than $CM$. Also $B<y$ eventually. This proves (2) for every choice of the transition bits.

Conditional only on the pattern of bins with one exponent-one prime in each occupied bin and all other exponents zero, the $r_i$ are independent and weighted proportionally to $1/r_i$ in their own bin. Each residue modulo $\ell$ has mass at most $2/(\ell-1)$ for large $M$, by Siegel–Walfisz on dyadic intervals and partial summation. Here $\ell\ll L$ and $\ln y=\exp(L-b+o(1))$. The polynomial has constant term one, hence the independent-input polynomial root bound gives $\Pr(\ell\mid Q)\le 20b/(\ell-1)=o(1)$. This bound follows inductively by expanding in one variable and applying the univariate root bound where the leading coefficient survives. No conditioning on divisors near $M$ is needed. [Siegel–Walfisz theorem](https://kskedlaya.org/ant/chapter-11.html)

## The relative contribution from small primes

For $r<y$ other than $B$, let $t_r=\Pr(\ell\mid \sigma(r^{V_r}))$. We have $t_r\le1/r$. The sum of contributions from $V_r\ge2$ is $o(1)$ by dominated convergence using the summable majorant $\sum_r\sum_{k\ge2}r^{-k}$. Each fixed nonzero integer $\sigma(r^k)$ is eventually indivisible by $\ell$. For $V_r=1$ the contribution is $(1/r-1/r^2)\mathbf1_{r\equiv-1\bmod\ell}$. Partial summation gives
~~~math
 \sum_{\substack{r<y\ \mathrm{prime}\\r\equiv-1\bmod\ell}}\frac1r
       =\frac{\ln\ln y}{\ell-1}+o(1)=v+o(1).
~~~
Up to $\exp(\sqrt\ell)$ even the reciprocal sum over all candidate integers is $O(\ell^{-1/2})$. Above that point the Siegel–Walfisz error is integrable with tail $o(1)$ uniformly, and the main term discarded at the splitting point is $O(\ln\ell/\ell)$. The change from $\ln\ln y$ to $L$ costs $O(b/\ell)=o(1)$. Consequently $\sum t_r=v+o(1)$ and $\sum t_r^2=o(1)$, the latter also by dominated convergence. Independence now gives
~~~math
        \Pr(\ell\nmid a_0(H))=\prod_{r<y,\ r\ne B}(1-t_r)
                           =\exp[-v+o(1)] .
~~~
Multiplying by $\Pr(\ell\nmid Q)=1-o(1)$ and charging $o(e^{-v})$ for (2) proves (1).

## A first drop in the polynomial score

For fixed $1<t\le2$, take the minimum $G_{D,m}$ of $2^{\deg P}\|P^{[m]}\|_1$ over monic minimal polynomials of nontorsion units of degree at least $D$. Here the powered roots retain their multiplicities. Set $c_m=\mathbf1_{3\nmid m,\,G_{D,m}\ge t^m}$. Take $\ell_D$ to be the least prime at least $(\ln\ln D)^{2/3}$. If every unit has Mahler measure at least $t$ then all coefficients agree with the level-three Eisenstein benchmark. If some unit has measure below $t$, the first omitted eligible index is $M_D\asymp_t D$ and all bits vanish beyond $2M_D$. This uses the uniform score estimate and persistence in the linked proof. Formula (1) therefore gives
~~~math
       \exp[(\ln\ln D)/(\ell_D-1)]\,\rho_{\ell_D}
            \longrightarrow 1
~~~
in the latter case, while the quantity is identically zero in the former. This distinguishes an arbitrarily late drop on a scale where the unnormalized density tends to zero in both cases. It leaves open which alternative holds for any fixed $t>1$ below the known benchmark. [Threshold proof](the-density-of-modular-coefficient-disagreements-at-the-first-drop.md#a-fixed-tolerance-for-one-positive-threshold)

## The original cyclic subset sums

Let $Y_j$ count distinct sums of subsets of $1,x,\ldots,x^{j-1}$ in $\mathbb F_p$. Fix $0<\delta<1$, set $n=\lceil\log_2 p\rceil$, and let $w$ be the least $j$ for which $Y_j\ge p^\delta$. Use the least prime $\ell\ge n$. Set $k(1)=1$ and $k(d)=1+\max(0,\lfloor\ln\ln d\rfloor)$ for $d\ge2$. For $c_d=\mathbf1_{3\nmid d,\,Y_{k(d)}<p^\delta}$ and every $x$ of order at least $n$,
~~~math
             \ln\rho_\ell=-w/n+o(1)                                    \tag{3}
~~~
uniformly as $p\to\infty$. In particular the density recovers $w$ to additive error $o(n)$ even if $w/n$ grows without bound.

Indeed the transition is at $M=\lceil\exp(\exp(w-1))\rceil$, giving $L=w-1+o(1)$. The word count gives $w\ge\delta\log_2 p$. Put $Q_0=\ln p$ and $D_0=(\ln Q_0/\ln\ln Q_0)^3$. The all-prime width for nearly full binary collision entropy gives $w=O(Q_0 D_0\ln D_0)=o(n^2)$. Hence (1) applies. The prime number theorem with its logarithmic error bounds gives $\ell=n+O(n/(\ln n)^6)$, so replacing $\ell-1$ by $n$ changes the exponent by $o(1)$. [All-prime width](an-all-prime-width-for-nearly-full-binary-collision-and-peak-entropy.md) · [Prime number theorem with error term](https://kskedlaya.org/ant/chapter-11.html)

There is an absolute $\delta_0>0$ such that for fixed $0<\delta\le\delta_0$ and $A>4\delta/9$, at all but $X^{\delta+o(1)}$ primes $X<p\le2X$ every eligible multiplier satisfies
~~~math
              \rho_\ell\ge\exp[-(A\ln2+o(1))D_0].
~~~
This follows from (3) and the bound $w\le\lceil A(\ln X)D_0(1+o(1))\rceil$ at that exceptional-set size. A lower bound independent of $p$ on the required family would give $w=O(n)$ and $Y_n\ge p^{\delta/\lceil w/n\rceil}$ by splitting the word into consecutive blocks. Establishing such a lower bound remains open. [Exceptional-set estimate for support](a-lower-bound-for-the-cyclic-modular-density-from-ordinary-word-fibers.md#a-smaller-exceptional-set-for-the-support-at-a-slow-original-multiplier)
