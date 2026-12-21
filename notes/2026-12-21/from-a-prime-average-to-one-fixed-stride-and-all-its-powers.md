# From a prime average to one fixed stride and all its powers

At a prime $p$ of bit length $2N$ take $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$. Write $`S_v(y)`$ for the natural log of the number of distinct sums of subsets of $1,y,\ldots,y^{v-1}$. Set

~~~math
       s=S_N(x)/N,\qquad R=\ln(1/s),\qquad
          L_a=1-\frac{S_{\lceil N/a\rceil}(x^a)}{S_N(x)} .
~~~

Fix a tolerance $`0<\eta<1/4`$ on the doubling ratio,

~~~math
                  |S_{2N}(x)/S_N(x)-3/2|<\eta .                       \tag{1}
~~~

Uniform growth means $`S_v(x)\ge cv`$ for an absolute $c>0$ at all sufficiently large $v$-bit primes for every multiplier of order at least $v$.

## A fixed stride with an inverse logarithmic bound

**Theorem.** If uniform growth fails, then for every $\eta$ as above, for **all but $O(1/\eta)$ primes $q$**, the following holds. For every $\epsilon>0$, at every sufficiently large $N$ a positive fraction of the primes $p$ admit one eligible $x$ satisfying (1), $`s<\epsilon`$, and

~~~math
     \boxed{\displaystyle
            L_{q^j}\le C\,\frac{j\ln q}{R}
                 \qquad\left(1\le j\le c_0\eta\,\frac R{\ln q}\right).} \tag{2}
~~~

Both $`C,c_0>0`$ are absolute. The fraction of primes can depend on $q,\eta,\epsilon$. In particular we may make $R$ arbitrarily large at **the same fixed stride**. The exponent range in (2) is a fixed fraction of the scale $R/\ln q$ at which the number of remaining bits alone forces a loss. For larger $j$ the bound extends with $C$ replaced by $C'/\eta$ by using $`L_{q^j}\le1`$.

The theorem also holds for every fixed integer $q\ge2$ whose prime factors avoid a finite exceptional set depending on $\eta$. In particular given any fixed finite list of strides with sufficiently large least prime factors, take $q$ to be their least common multiple. The **same** inputs then satisfy (2) for the $j$-th powers of every stride on the list, with $\ln q$ on the right and in the range. This follows because $`L_a\le L_b`$ whenever $a\mid b$.

**Sufficient lower bound.** It would suffice to find a single fixed $\eta$ and infinitely many primes $q$ such that at arbitrarily large $N$, on every eligible input with (1) and sufficiently small $s$,

~~~math
                  \boxed{\displaystyle L_q\ge g_q(R)/R, \qquad
                                      g_q(R)\longrightarrow\infty .} \tag{3}
~~~

The functions, the cutoff on $s$ and the sequence of lengths may depend on $q$. One can discard a vanishing proportion of primes $p$. There is no requirement that the lower bound be uniform in $q$. Indeed fix a nonexceptional $q$ among them and take $\epsilon$ small enough in (2). Conversely growth gives $s\ge c$ by subadditivity at $2N$.

The [all-stride lower bound](a-lower-bound-for-the-loss-at-every-stride-in-a-prime-cycle.md#all-strides-with-one-common-dimension) on (1) is at least $(1-2\eta-o(1))\ln q/\ln N$ at fixed $q$ as $s\to0$. In (3) the denominator is $`\ln(N/S_N)`$, which can be much smaller. Establishing (3) remains open.

## A sum over coprime powers with a growing product

Under failure take the [algebraic records and quantitative prime estimate (2)](a-growing-prime-stride-cutoff-at-a-degree-record.md#the-algebraic-inputs). We use its notation. In particular $\alpha$ has degree $d$, $H=\ln M(\alpha)\to0$, each positive power has degree $d$, and

~~~math
 \begin{gathered}
      L=\ln(1/H),\qquad K=\exp(L/10000),\qquad
      T=nH,\quad d=o(T),\qquad K=d^{o(1)},
      \\ S_n(\alpha)\sim2T,\qquad S_{2n}(\alpha)\sim3T .
 \end{gathered}
~~~

Here $S$ at an algebraic argument counts ordinary binary sums in characteristic zero.

We need that estimate for any family $\mathcal B$ of **pairwise coprime integers** $b\ge2$ with product $M\le K$. With $Y=\max(L,\max\mathcal B)$, we have

~~~math
         \sum_{b\in\mathcal B} L_b(n,\alpha)
                  \ll 1+|\mathcal B|\frac{\ln Y}L .                   \tag{4}
~~~

Here are the changes in the proof to justify the same absolute constant bound. In [the proof through (12)](a-growing-prime-stride-cutoff-at-a-degree-record.md#uniform-removal-with-a-growing-number-of-factors) the striding integer may be composite. The primes in the removal argument are auxiliary primes. In the rotation sum (11) the nontrivial divisors of different strides are disjoint since the strides are pairwise coprime. All layer degree and cap estimates through (15) use only the bounds on the strides and their product.

For the multiplicity count preceding (16), suppose a common root $\gamma$ occurs at a chosen multiplicity threshold in first layers for $h$ strides. For each such $b$ there is a corresponding root $\beta$ of the extra factor $`B_b`$ with $\beta^{M/b}=\gamma$. The field $\mathbb Q(\gamma)$ cannot contain a $b$-th root of $\gamma$. Otherwise Bézout with $M/b$ and $b$ produces an $M$-th root in $\mathbb Q(\beta)$, of log measure at most $`H_{B_b}/b<H'`$ as in that proof. Hence for some prime $`l_b\mid b`$, the field lacks an $`l_b^{v_{l_b}(b)}`$-th root of $\gamma$, since roots for coprime orders combine by Bézout.

For each **other** stride $b'$ in the list, its preimage field contains that prime power root because $b\mid M/b'$. Its relative degree over $\mathbb Q(\gamma)$ is divisible by $`l_b`$, by taking the norm and using Bézout if the degree were coprime to $`l_b`$. Thus each of the $h$ preimage fields has relative degree at least $2^{h-1}$, since the missing primes for the other strides are distinct. The conjugates have the same multiplicity. This gives the same $h2^{h-1}$ lower bound on the number of pooled layers and completes the proof of (4) by [the weighted sum (16)](a-growing-prime-stride-cutoff-at-a-degree-record.md#pooling-the-charges-at-a-common-power).

## Choosing the start of the progression

Take any fixed $r$ pairwise coprime integers $`q_1,\ldots,q_r\ge2`$ and on each record put

~~~math
        h_i=\left\lfloor\frac L{10000r\ln q_i}\right\rfloor,\qquad
                           b_i=q_i^{h_i}.
~~~

Eventually every $`h_i`$ is positive. The product is at most $K$ and $r\ln Y/L$ stays bounded by an absolute constant for all sufficiently late records. By (4), along a subsequence one **fixed** $`q=q_i`$ with $`h=h_i`$ satisfies

~~~math
                        L_{q^h}(n,\alpha)\le A/r                      \tag{5}
~~~

for an absolute $A\ge1$. Take $r=\lceil 100A/\eta\rceil$. Increase $n$ to the next multiple of $q^h$. This changes all log counts through the doubled width by $O(K)$, and $K=o(T/L^2)$. We use the rounded $n,T=nH$ henceforth and allow $2A/r$ in (5).

Put $`u_i=L_{q^i}(n,\alpha)`$ for $0\le i\le h$, with $`u_0=0`$. These are nondecreasing by inclusion of the selected positions. Put $\lambda=5A/(rh)$ and choose $i$ maximizing $`u_i-\lambda i`$. Since the maximum is nonnegative, $i\le 2h/5$. Moreover

~~~math
                 u_{i+j}-u_i\le\lambda j\qquad(1\le j\le h-i).       \tag{6}
~~~

This choice controls all subsequent increments from the chosen position at once.

Take $a=q^i$, $\theta=\alpha^a$, $m=n/a$. Now use $m$ as the full length and $\theta$ as the new multiplier. For $1\le j\le h-i$ we have exactly

~~~math
      L_{q^j}(m,\theta)
             =\frac{u_{i+j}-u_i}{1-u_i}
             \ll \frac{j\ln q}L .                                    \tag{7}
~~~

The rate $`S_m(\theta)/m=(2+o(1))(1-u_i)aH`$ tends to zero, and its negative logarithm is $L-\ln a+O(1)$, between $L/2$ and $2L$ eventually. The implied constant in (7) is absolute as $h\ge L/(20000r\ln q)$ eventually.

It is essential that the new length still satisfies the doubling restriction. The upper estimate is by inclusion and the lower one by the [preservation inequality (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) at the unit $\theta$ of log measure $aH\le KH=o(1)$,

~~~math
           S_m(\theta)+T-O(d)\le S_{2m}(\theta)
                       \le S_{2n}(\alpha)=(3+o(1))T .
~~~

As $`S_m(\theta)=(2+o(1))(1-u_i)T`$ and $`u_i\le 2A/r\le\eta/50`$, the ratio lies between $3/2-o(1)$ and $3/(2(1-\eta/50))+o(1)$. This leaves strict room in (1).

## Transfer and the exceptional strides

Fix a sufficiently late record so the rate is below $\epsilon/2$ and the doubled rate is below $(\ln2)/8$. Apply [repetition at all large prime widths](one-product-inequality-for-ordinary-subset-sums-at-every-fixed-stride.md#repetition-at-all-large-prime-widths) to the fixed unit $\theta$ and length $m$. The argument there uses the degree-one prime count for this unit and either of the two largest primes $l\le N/m$ as the repetition factor. The polynomial for an $l$-th root of $\theta$ is irreducible for large $l$. Each of the finitely many strides $q^j$ in (7) divides $m$ and is coprime to $l$ eventually. Splitting by position modulo $l$ gives $l$ independent copies of the same reading at $\theta^{q^j}$. The additional $o(l)$ positions cost $o(l)$ in every log count as $N\to\infty$ with the record fixed. The entire binary partition at length $2N$ transfers to the prime field on a positive fraction of primes.

Thus for all sufficiently large $N$ we can make every loss in (7) accurate to within $1/L^2$, and keep $`L/2<R<2L`$, $`s<\epsilon`$ and (1). As $h-i\ge h/2$, this proves (2) with absolute constants by decreasing $`c_0`$ and increasing $C$ if necessary.

We have proved that any $r$ pairwise coprime candidates contain one good stride, with the same constants. In particular at most $r-1$ primes are bad. For general integers choose a maximal pairwise coprime family of bad strides. Its size is less than $r$, so only finitely many primes divide any of its members. Every bad stride must have a prime factor in this finite set. This proves both assertions.

## Abel averages at the same fixed stride

For $`0<z<1`$ form the Abel average

~~~math
                  B_q(z)=(1-z)\sum_{j\ge1} L_{q^j}z^{j-1}.
~~~

For every input, every $j\ge1$, and $`D_j=j^{-1}\sum_{i=1}^j L_{q^i}`$, monotonicity and $`0\le L_{q^i}\le1`$ give

~~~math
           D_j\le L_{q^j}\le z^{1-j}B_q(z),\qquad
                      B_q(z)\le L_{q^j}+z^j.                         \tag{8}
~~~

These are elementary Tauberian and Abelian comparisons. In particular an upper bound for the average at $z=\exp(-1/j)$ bounds the endpoint up to a factor $e$.

On the same inputs as (2), summing the linear bound up to $`J=\lfloor c_0\eta R/\ln q\rfloor`$ and bounding the remaining tail gives

~~~math
              B_q(z)\le \frac{C\ln q}{R(1-z)}+z^J.
~~~

In the other direction **every** input has $`L_{q^j}\ge1-(e^R q^{-j}+1/S_N(x))\ln2`$ by counting bits. Hence as $R\to\infty$ for fixed $q$ the Abel average tends to one if $(1-z)R/\ln q\to0$. Indeed keep $j\ge\lceil 2R/\ln q\rceil$ and use $`S_N(x)\to\infty`$ as the individual powers are distinct. On the constructed inputs it tends to zero if $(1-z)R/\ln q\to\infty$. Thus the transition occurs on the scale $\ln q/R$ in $1-z$. The unresolved bound (3) asks for a larger loss already at the first power.

## One polynomial and a two-sided Tauberian estimate

The lower bound (3) can be weakened further. For a **single finite input** set $`J_*=\lceil\ln N/\ln q\rceil`$ and $`L_1=0`$. Define

~~~math
       F_q(z)=\sum_{j=1}^{J_*}(L_{q^j}-L_{q^{j-1}})z^{j-1},
       \qquad
       U_q=\max_{0\le z\le1}(1-z)F_q(z).
~~~

All coefficients are nonnegative. The loss is constant once $q^j\ge N$, since the stride then keeps just the constant bit. Summation by parts gives $`F_q(z)=B_q(z)`$ on $`0<z<1`$. The entire series is thus known from $`J_*+1`$ ordinary counts, including $`S_N`$. We have

~~~math
       \boxed{\displaystyle
       e^{-1}\max_{j\ge1}\frac{L_{q^j}}j
          \le U_q\le \max_{j\ge1}\frac{L_{q^j}}j.}                    \tag{9}
~~~

Indeed if the maximum on the right is $M$, the Abelian direction follows by summing $`L_{q^j}\le M j`$ against $(1-z)^2 z^{j-1}$. For the Tauberian direction keep the first $j$ nonnegative coefficients at $z=1-1/j$. Their contribution to $`(1-z)F_q(z)`$ is at least $`(1-1/j)^{j-1}L_{q^j}/j\ge L_{q^j}/(e j)`$ for $j\ge2$. At $j=1$ use $z=0$. Both estimates hold before optimizing over the prime or multiplier.

In particular, put

~~~math
             W_q(N,x)=\frac{R}{\ln q}\ U_q .
~~~

On all eligible inputs as $s\to0$, for every fixed $q$,

~~~math
                         W_q(N,x)\ge e^{-1}-o(1).                     \tag{10}
~~~

Take $j=\lceil(R+\sqrt R)/\ln q\rceil$ in the bit count above and then in (9). Under failure, for every nonexceptional $q$ the constructed inputs give the complementary upper bound $`W_q\le C'/\eta`$ by (2), including its extension to all $j$.

Consequently, **uniform growth is equivalent** to the following assertion. There is some fixed $\eta$ for which, for infinitely many fixed primes $q$, the following holds for each $B>0$. There is a cutoff $\epsilon>0$ such that at arbitrarily large $N$ every eligible input with (1) and $`s<\epsilon`$ satisfies

~~~math
                             W_q(N,x)>B .                             \tag{11}
~~~

As before a vanishing proportion of primes may be excluded. Necessity follows from the positive lower bound for $s$ under growth. For sufficiency choose one nonexceptional $q$ and $B>C'/\eta$ if growth fails. This contradicts the positive proportion in the theorem.

In (11) one may choose the witnessing power or the parameter $z$ after seeing the input. In fact (9) shows that any unbounded improvement on (10) must come from $j=o(R/\ln q)$, since $`L_{q^j}\le1`$. Equivalently a maximizing $z$ must have $(1-z)R/\ln q\to\infty$ along such an improvement, since $`F_q(z)\le1`$. This distinguishes the required early loss from the eventual loss forced by the number of available positions.
