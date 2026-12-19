# The exact price of small ordinary counts at prescribed powers

A small ordinary count at several powers of the same multiplier has an exact cost. Divide the length by the least common multiple of the exponents and minimize at that shorter length. The same prescription works if each of the counts is only required to be within a factor $3/2$ of the minimum on the log scale, or if every power must strictly lower the count. We use primes having the original number of bits throughout the finite comparison.

## Two finite minima

At length $n$ use all pairs $p,y$ with $p$ an $n$-bit prime and $y\in\mathbb F_p^\times$ of order at least $n$. Put

~~~math
 \begin{aligned}
    S_w(y)&=\ln\left|\left\{\sum_{l=0}^{w-1} c_l y^l:
                                    c_l\in\{0,1\}\right\}\right|,
    \\ S&=\min_{p,y} S_n(y),\qquad \rho=S/n,\qquad
    k=\lceil(\ln2)/\rho\rceil-1.
 \end{aligned}
~~~

We use $k$ only when it is large. Let $I$ be any nonempty set of integers from $2$ through $k$, and let $R$ be their least common multiple. Define

~~~math
 \begin{aligned}
        P_n(I)&=\min_{p,y}
           \{S_n(y): S_n(y^q)\le 3S/2\ \text{for every }q\in I\},
        \\ W_n(R)&=\min_{p,z}\{(R-i)S_m(z)+i S_{m+1}(z)\},
                    \qquad n=Rm+i,\quad 0\le i\lt R .
 \end{aligned}
~~~

The second minimum uses one multiplier at both lengths. Both tests are finite comparisons of integers by exponentiating and, for $3S/2$, squaring. The order condition in the first minimum applies to $y$ alone.

We give the result in the case where the minimum rate can tend to zero. This is the case to exclude to prove uniform exponential growth. Call a set of positive indices exceptional here if the sum of their reciprocals is finite.

**Theorem.** Suppose uniform exponential growth fails. Write $2^j\le n<2^{j+1}$ and put $L_j=\lfloor j/(\ln j)^2\rfloor$ for $j$ sufficiently large. There is an exceptional set $\mathcal E$ with the following properties outside it.

1. At **every** $p,y$ with $S_n(y)\le 11S/10$ there is a positive integer $a<n$ such that simultaneously for $2\le q\le k$,

~~~math
 \boxed{\begin{aligned}
       q\mid a &\ \Longrightarrow\ S_n(y^q)< S_n(y),
       \\ q\nmid a &\ \Longrightarrow\ S_n(y^q)> 7S/4 .
 \end{aligned}}                                                       \tag{1}
~~~

2. For every $I$ with $\ln R\le 10L_j$, put $h=\lfloor\log_2(n/R)\rfloor$. Provided $h\notin\mathcal E$ we have

~~~math
             \boxed{S\lt P_n(I)=W_n(R)=(1+o(1))S.}                      \tag{2}
~~~

The same minimum is obtained if the conditions in $P_n(I)$ are replaced by $S_n(y^q)<S_n(y)$ for each $q\in I$. At **every** attaining pair the exponents in (1) with smaller count are exactly the divisors of $R$ in the indicated range. All assertions are uniform.

3. For $n=2^j$, take $I$ to consist of **all** integers from $2$ through $\min(k,L_j)$. Then (2) and the assertion about all ties hold outside an exceptional set of $j$ without a separate test at $h$.

For example, if $R\mid n$, (2) is $R$ times the minimum log count on $n/R$ bits in the same prime size. If the prescribed list is all integers through $L\le k$ then one gets the identical minimum by prescribing just the largest power of each prime through $L$, subject to the same width conditions.

## Regularity at two lengths

Use $S_w(\alpha)$ also at a nontorsion algebraic unit. Let $s(w)$ be the minimum of $S_w(\alpha)/w$ over such units and put $s_j=s(2^j)$. By the [ordinary width results](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths), $s_j$ decreases to zero under the failure hypothesis, and $s_j\gg j^{-3}$. Write $`h_D^*`$ for the least positive log Mahler measure in degree at most $D$. We use the following two consequences of dyadic summation.

For any fixed $C$ large enough, outside an exceptional set of $j$,

~~~math
 \begin{aligned}
    s_{j-\lceil C L_j\rceil}&\sim s_{j+\lceil C L_j\rceil}\sim s_j,
                   &h_{2^{j+1}}^*&\ge(1-o(1))s_j .
 \end{aligned} \tag{3}
~~~

Indeed the nonnegative differences $d_i=\ln(s_i/s_{i+1})$ sum to $O(\ln J)$ through $J$. Partial summation gives $\sum_i d_i/(\ln(2i))^2<\infty$. Each $d_i$ contributes to the log ratio of the outer rates in (3) for only $O_C(i/(\ln i)^2)$ indices $j\asymp i$. Thus the log ratios divided by $j$ are summable. For any nonnegative $b_j$ with $\sum b_j/j<\infty$, one has $b_j=o(1)$ off an exceptional set. Indeed for each $l\ge1$ discard the tail of $b_j>1/l$ starting sufficiently late to have reciprocal sum below $2^{-l}$. For the height comparison take a unit attaining $`h_{2^{j+1}}^*`$ and read it at width $2^{j+\lceil C L_j\rceil}$. The [embedding box estimate (5)](a-local-descent-and-a-summable-bound-for-all-marked-classes.md#a-common-unit-and-its-powers) gives a rate at most $`h_{2^{j+1}}^*+O(j 2^{-C L_j})`$. This proves (3).

Fix a large absolute integer $A$, larger by at least four than the shift in the [nearby width estimates (4)–(8)](the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime). At a band index $h$ set $\Delta_h=s_{h-2}-s_{h+A}$. Outside another exceptional set,

~~~math
             h\Delta_h s_h^{-2/3}/\ln(1/s_h)=o(1).                     \tag{4}
~~~

In fact (3) compares $s_{h-2}$ to $s_h$, so $\Delta_h s_h^{-2/3}\ll s_{h-2}^{1/3}-s_{h+A}^{1/3}$ there. Sum and use the same tail argument. Include both exceptional sets and the one for [equality of the native and original minima](the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments) in $\mathcal E$. Enlarge it to include finitely many initial bands. In particular $\rho=s(n)\sim s_j$ there by the nearby width estimates. In the range of part 2, $h\sim j$ and $s_h\sim s_j$ by (3), taking for example $C=40$. Also $\ln R=o(j)$, so $m=2^{j-o(j)}$.


## The exponents giving a smaller count

Assume $S_n(y)\le11S/10$ and choose $k'=\lceil n(\ln2)/S_n(y)\rceil-1$. We have $k'\ge(10/11-o(1))k$. Use the [lift with all masks through the full length](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) at $k'$. Write $\beta$ for its unit, $d$ for the degree, $H$ for the log Mahler measure and $X$ for the excess at the initial width. We have

~~~math
 \begin{aligned}
        S_n(\beta)&=S_n(y)+o(X),\qquad
                  1\le d\ll X\,\rho^{1/3}/\ln(1/\rho),
        \\ (1-o(1))\rho&\le H\le S_n(y)/n\le 11\rho/10 .
 \end{aligned} \tag{5}
~~~

Here $`H\ge h_{2^{j+1}}^*`$ by the degree estimate and (3), while the upper bound uses divisibility of the full gcd by the minimal polynomial. Write $a$ for the gcd of the positive exponents of this minimal polynomial. Since $`H<2h_d^*`$ the [stride factorization (5)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#when-the-original-log-measure-is-less-than-twice-the-minimum) gives for every positive integer $q$

~~~math
     H(\beta^q)=t_q H,\qquad t_q\in\mathbb Z_{\ge1},\qquad
                t_q=1\ \Longleftrightarrow\ q\mid a .                 \tag{6}
~~~

For $q\le k$ and $q\nmid a$ use $\ell=\min(n,\lceil k'n/q\rceil)$. On the sites $0,q,\ldots,(\ell-1)q$, the mask estimate and the [native bound (10)](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power) give

~~~math
       S_n(y^q)\ge \ell\big(\min(2H,(\ln2)/68)-O(k^{-4})\big)
                     \ge(20/11-o(1))S .
~~~

This exceeds $7S/4$ for all sufficiently late bands.

For every $q\mid a$ with $q>1$, even beyond $k$, we claim

~~~math
                     S_n(\beta^q)\le S_n(y)-c X                      \tag{7}
~~~

for an absolute $c>0$. Put $\gamma=\beta^q$, $l=\lceil n/q\rceil$. The degree $[\mathbb Q(\beta):\mathbb Q(\gamma)]$ equals $q$ by polynomial substitution. The first $q$ powers are independent over $\mathbb Q(\gamma)$. Therefore the width-$`n`$ count at $\beta$ is the product of the counts at $\gamma$ on the $q$ classes, whose lengths are $l$ or $l-1$. In particular

~~~math
             S_n(\beta)\le qS_l(\gamma)\le S_n(\beta)+q\ln2.
~~~

Since $q\le d=o(X)$ and $X\le S_n(y)$, the rate at $l$ tends to zero.


The native greatest-rank minimizing lattice at threshold $\ln\sqrt2$ is also a direct sum over the classes. Indeed the kernel splits orthogonally. Projecting any minimizing lattice to each coordinate block places its image in that block's greatest-rank minimizer by the [variational inequalities](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#one-polynomial-at-consecutive-widths). The reverse containment follows by isometric inclusion. If $G_l$ is the primitive gcd of the minimizing rows at $\gamma$ at length $l$, the corresponding gcd at $\beta$ is exactly $G_l(T^q)$. The shorter block rows, if present, are divisible by $G_l$ before substitution by nesting, and the class starting at zero has length $l$. Thus the two gcds have the same log measure $H_0$.

By the lift, $S_n(\beta)-nH_0=X+o(X)$, so $q(S_l(\gamma)-lH_0)=X+o(X)$, using $q=o(X)$. Pairing blocks of length $l$ and using the [two-block decrement (1)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md) gives

~~~math
      S_n(\gamma)\le S_{ql}(\gamma)
              \le qS_l(\gamma)-c_0\lfloor q/2\rfloor
                                      (S_l(\gamma)-lH_0) .
~~~

This proves (7), and reduction gives the first line of (1). Also $y^q$ has order at least $n$ for every $q\mid a$, since the log absolute norm of $\gamma^i-1$ for $1\le i<n$ is at most $d\ln2+nH=o(n)$. This proves part 1.


## The interpolated minimum at the shorter length

Let $U$ be the minimum defining $W_n(R)$ taken over nontorsion algebraic units $\delta$, and write $U(\delta)=(R-i)S_m(\delta)+i S_{m+1}(\delta)$. The minimum exists because there are only finitely many possible integer counts at these two lengths. Put $v=m+1$. We will use

~~~math
         s_{h+A}\le U/n\le s_h+O(\Delta_h+1/m).                       \tag{8}
~~~

Indeed for the upper bound use a unit minimizing at $m$ and $S_{m+1}\le S_m+\ln2$ along with (6) of the [nearby width estimates](the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime). The lower bound holds at each length by (7) there for units with small rate and trivially otherwise. Thus $U/n\sim s_j$.

Let $Z$ be the native excess at $v$ for any $\delta$ of small rate at $v$, defined using the full gcd as in the [two-block theorem](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). The same nearby width estimates (7)–(8) give

~~~math
 \begin{aligned}
           c_1 Z/v&\le S_v(\delta)/v-s_{h+A},
       \\ \deg\delta&\ll Z\,s_h^{1/3}/\ln(1/s_h)
                    \qquad\text{if } S_v(\delta)/v\asymp s_h.
 \end{aligned}                                                       \tag{9}
~~~

Here $v$ is in band $h$ or $h+1$. For a minimizing unit of $U$, the rate at $v$ differs from $U/n$ by $O(1/m)$, so $Z\ll v\Delta_h+1$. Consequently

~~~math
                 R(\deg\delta)\ln(4n)=o(S) .                         \tag{10}
~~~

Indeed after division by $S$ the bound is $O(j(\Delta_h+1/m)s_h^{-2/3}/\ln(1/s_h))=o(1)$ by $h\sim j$, (4) and the lower bound for $s_h$.

We will use the same conclusion for units with $U(\delta)\le U+o(RZ)$ and $S_v(\delta)/v$ small. In this case (9) first gives

~~~math
          c_1 Z/v\le U/n-s_{h+A}+O(1/m)+o(Z/v).
~~~

Absorption gives $Z\ll v\Delta_h+1$ again and the rate at $v$ is comparable to $s_h$ by (3), (8) and (9). Thus (10) follows.

In fact $U=W_n(R)$. For a minimizing $\delta$ of $U$, (10) and $H(\delta)=o(1)$ allow [reduction at a prime of the given bit length](the-original-prime-width-at-almost-every-dyadic-scale.md#exact-comparison-and-the-exceptional-set) with order at least $n$. Here $H(\delta)$ is at most the rate at $v$ by the native binary bound. This gives $W_n(R)\le U$. Conversely take a minimizing modular $z$ for $W_n(R)$. Its rate at $v$ is small by (8) and $S_{m+1}(z)\le S_m(z)+\ln2$. Lift at length $v$ with parameter $\lceil v(\ln2)/S_v(z)\rceil-1$, tending to infinity. The weighted mask bound at both $m$ and $v$ gives $U(\delta)\le U+o(RZ)$, since the modular and native excesses agree up to a factor tending to one. Thus (10) holds. Every nonzero signed difference of length at most $v$ has log absolute norm at most $(\deg\delta)\ln v+vH(\delta)=o(n)$. Reduction preserves both counts exactly, proving $U=W_n(R)$.


## Attainment, lower bound and ties

Take a minimizing unit $\delta$ for $U$ and any root $\xi^R=\delta$. Its degree is at most $R\deg\delta$, and its log measure is at most $H(\delta)$ by grouping the embeddings. Thus (10) again gives an $n$-bit prime and a reduction $y$ of $\xi$ of order at least $n$. For every $q\mid R$, including $q=1$,

~~~math
                       S_n(y^q)\le S_n(\xi^q)\le U .                 \tag{11}
~~~

For the second inequality split the $n$ indices of the word at $\xi^q$ by their residues modulo $R/q$. Each class is a word at $\delta$ up to scaling. Its length is the sum of the lengths of its component classes modulo $R$. Concatenate blocks of those lengths to bound the log count by their sum at $\delta$. This uses $R-i$ blocks of length $m$ and $i$ of length $m+1$ in total. By (8), $U\sim S$, hence $P_n(I)\le U$ and $S_n(y)\le 11S/10$ for all sufficiently late bands. By (1) this same pair also satisfies the strict version.

For the reverse bound take any pair attaining $P_n(I)$. Its lift $\beta$ in (5) has $R\mid a$ by (1). Put $\delta=\beta^R$. Splitting into the $R$ classes as in (7) gives

~~~math
                S_n(\beta)=U(\delta)\le U+o(X).
~~~

Since $S_v(\delta)\le U(\delta)/R+\ln2$, its rate is small. The gcd calculation in that argument gives $X\le RZ+o(X)$ when $R$ does not divide $n$, since $q=R$ and $l=m+1=v$. When $R\mid n$, the same calculation instead gives $X=R Z_m+o(X)$, with $Z_m$ the excess at $m$. In this last case the gcd at $v$ divides that at $m$, so $Z_m\le Z+H_0$ by monotonicity of the count. Since $R\le d=o(X)$ this also gives $X\le RZ+o(X)$. Thus (10) applies and $d=R\deg\delta$. Every nonzero signed difference at $\beta$ of length at most $n$ has log absolute norm bounded by

~~~math
                             d\ln n+nH=o(n).
~~~

Reduction preserves the width-$`n`$ count, so $P_n(I)=U(\delta)\ge U$. This proves equality and also shows that every attaining pair gives a minimizing shorter unit.

If $a>R$, put $b=a/R>1$. The reduction $y^b$ is eligible by (7), and has strictly smaller count. At each required power $q\in I$ we have $bq\mid a$, so (7) also gives $S_n(y^{bq})<S_n(y)<3S/2$. This contradicts minimality. Hence $a=R$. In particular (7) for any $q\in I$ shows $P_n(I)>S$. The strict version has the same minimum and ties, since any pair of log count at most $U$ satisfying either set of constraints satisfies the other by (1).

## A moving list at dyadic lengths

At $n=2^j$ off $\mathcal E$ we have $\rho=s_j$. Define an auxiliary list for all sufficiently large indices by using $k_j'=\lceil(\ln2)/s_j\rceil-1$ and forming $R_j$ as the lcm through $\min(k_j',L_j)$. This agrees with the desired list off $\mathcal E$. Then $R_j$ is nondecreasing and $\ln R_j\le 10 L_j$ by the [elementary prime power sum](abel-and-cesaro-averages-of-all-strides-at-the-full-bit-length.md#the-two-averages-of-divisors) or directly by summing the log binomial bound on dyadic intervals. Indeed every prime power in $(m,2m]$ contributes its prime's logarithm to $\ln\binom{2m}m\le 2m\ln2$.

The map $j\mapsto h(j)=j-\lceil\log_2 R_j\rceil$ increases by at most one per step and differs from $j$ by $O(j/(\ln j)^2)$. On $J\le j<2J$ it takes at least $J-O(J/(\ln J)^2)$ distinct values by the endpoint difference. Thus repeats cost a summable total reciprocal weight over dyadic $J$. For the remaining indices $h(j)\asymp j$ and the image intervals overlap a bounded number of times. The preimage of $\mathcal E$ has finite reciprocal sum. This proves part 3.

## All decreasing averages at the constrained minimum

Under part 2 of the theorem take **any** pair attaining $P_n(I)$. Let $w_q\ge0$ decrease weakly with $q\ge1$, with $\sum_q w_q=1$ and $\sum_q q w_q\le Ck$ for fixed $C$. Then uniformly over all such laws,

~~~math
      \boxed{\displaystyle
          \sum_{q\ge1} w_q\frac{S}{S_n(y^q)}
             =(1+o(1))\sum_{q\ge1}w_q\,\frac{\gcd(q,R)}q .}           \tag{12}
~~~

In particular the arithmetic and Abel means reduce to explicit finite sums. With $B(x)=\sum_{1\le l\le x}1/l$ the expressions on the right before the relative error are respectively

~~~math
 \begin{aligned}
       \frac1M\sum_{b\mid R}\frac{\varphi(b)}b B(M/b)
                             &&\text{for uniform }1\le q\le M\le k,
       \\ (e^{1/k}-1)\sum_{b\mid R}\frac{\varphi(b)}b
                     \ln\frac1{1-e^{-b/k}}
                             &&\text{for } w_q=(1-e^{-1/k})e^{-(q-1)/k}.
 \end{aligned}
~~~

Indeed $\gcd(q,R)=\sum_{b\mid q,\ b\mid R}\varphi(b)$. The formula goes beyond the indicator of a small count. It gives the leading value for every list satisfying the two length conditions even when only a few exponents are prescribed.

### The unit on the shorter word

Keep the lifts $\beta$ and $\delta=\beta^R$ from the proof of (2). We have $a=R$, $H(\delta)=H(\beta)\sim\rho$ by (5) and (2), and $d\ln(4n)=o(S)$ by (10), where $d=\deg\beta=R\deg\delta$. Write $f=\deg\delta$. It tends to infinity since $H(\delta)\to0$ and there are only finitely many units of bounded degree and bounded measure. The minimal polynomial of $\delta$ has exponent gcd one. By minimization of $U$,

~~~math
            S_m(\delta)\le \min_z S_m(z)+\ln2 ,
~~~

where $z$ ranges over nontorsion units. Indeed the objective divided by $R$ lies in $[S_m(z),S_m(z)+\ln2]$ for each $z$. Hence $\delta$ satisfies the [fixed power theorem (1)](excluding-every-fixed-power-collision-by-counting-over-the-powered-field.md#theorem-and-applications) at width $m$. In detail the minimality error is $o(f)$, $mH(\delta)\sim S_m(\delta)$ by (8) and (3), the height comparison comes from (3), and the determinant excess is $O(f\ln(2m))=o(S_m(\delta))$ by the embedding estimate in its exact-minimum application.

Thus $E_t=[\mathbb Q(\delta):\mathbb Q(\delta^t)]$ eventually equals one at each fixed $t$. The [uniform subgroup estimate (4)–(5)](the-leading-coefficient-of-the-reciprocal-rate-at-a-binary-minimum.md#a-uniform-tail-on-the-subgroups) gives nonnegative coefficients $c_l$ such that

~~~math
                 E_t-1=\sum_{l\mid t} c_l,\qquad
                          \sum_l c_l/l=o(1).                         \tag{13}
~~~

Specifically use the numbers of generators of the nontrivial cyclic subgroups with $b_W=l$ in that estimate. The estimate applies uniformly here by taking arbitrary sequences of the data satisfying part 2.


### Controlling all exponents in one comparison

For each $q$ put $b=\gcd(q,R)$, $t=q/b$, $v=R/b$ and $\gamma=\beta^b$. The compositum of the fields generated by $\beta^q=\gamma^t$ and $\delta=\gamma^v$ is $\mathbb Q(\gamma)$ since $\gcd(t,v)=1$. Their intersection contains $\mathbb Q(\delta^t)$. Hence

~~~math
          e=[\mathbb Q(\gamma):\mathbb Q(\beta^q)]\le E_t,
              \qquad H(\beta^q)=tH(\beta)/e ,
~~~

where $H(\gamma)=H(\beta)$ follows from $b\mid R$. In fact $e=E_t$ by the [relative degree calculation (3)](detecting-vanishing-averages-by-the-primes-that-lower-the-count.md#removing-the-common-divisor-of-the-exponents). The weaker inequality suffices. We claim

~~~math
            \frac{1-o(1)}t \le \frac S{S_n(y^q)}
                  \le (1+o(1))\frac{E_t}t+O\left(\frac{1+q/k}k\right).  \tag{14}
~~~

Indeed $S_n(y^q)\le S_{tn}(y^b)\le tS_n(y^b)\le tS_n(y)$ by inclusion, concatenation and (7) when $b>1$. This gives the lower bound on the quotient. If $H(\beta^q)\le1/100$, a nonzero signed difference on $n$ positions at $\beta^q$ has log absolute norm at most $d\ln n+n/100<\ln p$. Thus reduction preserves the full count and the [native bound (10)](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power) gives $S_n(y^q)\ge nH(\beta^q)$. Otherwise apply the mask estimate as after (6) on $\min(n,\lceil k'n/q\rceil)$ sites of step $q$. It gives $S_n(y^q)\gg n/(1+q/k)$, which proves (14).

Group the terms by $b\mid R$, so the allowed $t$ have $\gcd(t,R/b)=1$. For every $l$,

~~~math
             \sum_{\substack{(t,R/b)=1\\l\mid t}}\frac{w_{bt}}t
                        \le\frac1l\sum_{(u,R/b)=1}\frac{w_{bu}}u
~~~

by writing $t=lu$ and decreasing the index in the weight. By (13) the contribution of $(E_t-1)/t$ is therefore $o(1)$ times the mean of $1/t$. The additive error costs $O_C(1/k)$. The mean of $1/t$ is at least that of $1/q$, which is $\gg_C(\ln k)/k$. Indeed at least half the mass lies through $M=\lceil2Ck\rceil$, where the two decreasing sequences $w_q$ and $1/q$ have mean product at least the product of their means. This proves (12).

### All fixed thresholds

For any fixed integer $T\ge1$ and fixed $C>0$, simultaneously for $1\le q\le Ck$ at these same pairs,

~~~math
          \boxed{\displaystyle S_n(y^q)\le(T+1/2)S
              \quad\Longleftrightarrow\quad
                      q/\gcd(q,R)\le T .}                             \tag{15}
~~~

For bounded $t$ we have $E_t=1$ eventually, so (14) gives $S_n(y^q)\sim tS$. Conversely the left condition forces $E_t/t$ bounded away from zero by (14). By (13), $E_t/t\le1/t+\sum_l c_l/l$, so $t$ must be bounded. This proves the equivalence. In particular the set at each fixed threshold consists precisely of the divisors of the integers $R,2R,\ldots,TR$ in the stated range.
