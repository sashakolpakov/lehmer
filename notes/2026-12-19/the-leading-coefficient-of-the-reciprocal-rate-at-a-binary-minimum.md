# The leading coefficient of the reciprocal rate at a binary minimum

The reciprocal rates have the same logarithmic leading term as the sequence with no power collisions. This holds at the original prime size outside a set of dyadic bands of finite harmonic sum, and at selected first crossings. It follows from a sharper statement about the sorted rates. The first $1/68$ of the ranks have a uniform linear asymptotic, including rank one. The proof requires control of the **total** weight of exponents with a degree loss, even when the first such exponent tends to infinity arbitrarily slowly.

## The two finite settings

Use the natural log count of binary sums

~~~math
       S_m(z)=\ln\left|\left\{\sum_{i=0}^{m-1} b_i z^i:
                                      b_i\in\{0,1\}\right\}\right| .
~~~

At a prime $p$ with at least $n$ bits let $y$ have order at least $n$. Write $\rho=S_n(y)/n$. We use either of the following settings, with $k\to\infty$.

1. **Minimum at a given prime size.** For any $b\ge n$, minimize $\rho$ over all primes of $b$ bits and multipliers of order at least $b$. Take any minimizing pair and put $k=\lceil(\ln 2)/\rho\rceil-1$. Use $2^j\le n\lt 2^{j+1}$ outside an exceptional set of band indices with finite sum of $1/j$. In particular $b=n$ is allowed.
2. **First crossing.** Put $u=(\ln 2)/k$ and take $n=v_k$, the first width at which any nontorsion algebraic unit has log count per bit strictly below $u$. Take any $p,y$ as above with $\rho\lt u$. Assume that the least positive log Mahler measure of a unit of degree at most $n$ is at least $(1-o(1))u$. This includes the [selected intervals of thresholds](all-strides-at-the-first-binary-crossing.md#selecting-entire-intervals-of-thresholds) under failure of uniform growth. The [finite realization of this first width](all-strides-at-the-first-binary-crossing.md#the-unrestricted-width-and-its-realization) uses primes of $n^2$ bits. The result holds even when a crossing occurs at a smaller prime with at least $n$ bits.

In both settings write $u=(\ln 2)/k$, $r_q=S_n(y^q)/n$, and for $t>0$ let

~~~math
              F(t)=(1-e^{-t})\sum_{q\ge1}e^{-(q-1)t}r_q^{-1}.
~~~

**Theorem.** In either setting,

~~~math
      \boxed{\displaystyle
          F(1/k)\sim\frac{\ln k}{\ln2},\qquad
          \frac1k\sum_{q=1}^k \frac1{r_q}\sim\frac{\ln k}{\ln2}.}     \tag{1}
~~~

More precisely, uniformly for $1\le M\le k$ and $1/k\le t\le1$,

~~~math
 \boxed{\begin{aligned}
        \sum_{q\le M}r_q^{-1}
             &\sim u^{-1}\sum_{q\le M}\frac1q,
        \\ F(t)&\sim u^{-1}(e^t-1)\ln\frac1{1-e^{-t}} .
 \end{aligned}}                                                       \tag{2}
~~~

The second comparison even holds for $0\lt t\le1$ with $kt\sqrt{\ln k}\to\infty$. For $1\le M\le k$ sort $r_1,\ldots,r_M$ in increasing order, retaining repetitions. Then

~~~math
     \boxed{\displaystyle
         r_{(i)}=(1+o(1))iu\qquad(1\le i\le\min\{M,k/68\}) .}         \tag{3}
~~~

All the comparisons hold along every sequence meeting the assumptions. They describe the regime of small $\rho$. They give no uniform bound on $k$ itself.

## A uniform tail on the subgroups

Here is the arithmetic statement. Let $\beta$ be a nontorsion unit with exponent gcd one in its minimal polynomial and log measure less than twice the least positive log measure of a unit in $\mathbb Q(\beta)$. Write

~~~math
          e_q=[\mathbb Q(\beta):\mathbb Q(\beta^q)] .
~~~

Suppose along a sequence that for every fixed positive integer $q$ we eventually have $e_q=1$. Then uniformly for real $Y,T\ge1$,

~~~math
      \boxed{\begin{aligned}
            \sum_{q\le Y} (e_q-1)&=o(Y),
            \\ \#\{q\ge1:q/e_q\le T\}&=\lfloor T\rfloor+o(T).
      \end{aligned}}                                                  \tag{4}
~~~

We need a little more than the [linear count for one unit](a-linear-count-of-powers-of-small-measure-at-one-unit.md). In its notation let $W$ range over the cyclic subgroups of the common group, and $b_W$ be the order of $\sigma(\beta)/\beta$ for a generator $\sigma$ of $W$. Thus $W$ is a subgroup of the group fixing $\beta^q$ exactly when $b_W\mid q$. For any fixed $0\lt\delta\lt1$ we claim the uniform bound

~~~math
       \sum_W (1+\ln b_W)^\delta\,\frac{|W|}{b_W}\ll_\delta 1 .       \tag{5}
~~~

For clarity use the [assignment of primes and product (3)](a-linear-count-of-powers-of-small-measure-at-one-unit.md#primes-forced-by-the-action). Denote by $P_W$ the product of the distinct primes assigned to the full primary subgroups of $W$ of order greater than two. Then $|W|P_W\mid b_W$. The primary orders assigned to any one $p$ divide $p-1$ and are pairwise coprime. Thus $|W|\le 2P_W$, including the possible factor two without an assignment. Since $(1+\ln x)^\delta/x$ is decreasing for $x\ge1$, the summand in (5) is at most

~~~math
              \frac{C}{P_W}\left(1+\sum_{p\mid P_W}(\ln p)^\delta\right).
~~~

Write $D_p$ for the number of choices allowed at $p$ in that product, including no assignment. Expanding the product, and marking one occupied prime for the sum, shows that it suffices to bound

~~~math
                   \sum_p \frac{D_p-1}{p}(\ln p)^\delta .
~~~

Repeat the [dyadic estimates](a-linear-count-of-powers-of-small-measure-at-one-unit.md#uniform-convergence-of-the-product). In $P\le p\lt 2P$ the primes receiving an assignment of order at most $\sqrt{2P}$ cost $O(P^{-1/4}(\ln(2P))^\delta)$. For the remaining primes count individual assignments. Those of order $r^j$, $j\ge2$, cost at most a constant times $\sum_r\sum_{j\ge2}(1+j\ln r)^\delta/r^j$, using $p>r^j$ and the preceding monotonicity. This converges. For order $r$ put $p=ar+1$. The terms with $a>\ln^2 r$ cost $O_\delta(\sum_{r\ge3}1/(r\ln^{2-\delta}r))$, since there are at most three assignments at each $r$. For $R\le r\lt2R$ with smaller $a$, the [sieve bound (4)](a-linear-count-of-powers-of-small-measure-at-one-unit.md#an-elementary-sieve-for-the-two-primes) with the same weights as in the linear count now costs

~~~math
                     O_\delta\left(\frac{(1+\ln\ln(2R))^4}
                                              {\ln^{2-\delta}R}\right).
~~~

This is summable on dyadic blocks and proves (5).

If $W$ is nontrivial then $e_{b_W}>1$. Thus the least $b_W$ over nontrivial $W$ tends to infinity, using infinity for an empty list. By (5),

~~~math
                        \sum_{W\ne1}|W|/b_W=o(1).
~~~

Counting generators gives $e_q=\sum_{W:b_W\mid q}\varphi(|W|)$, proving the first line of (4). For an index $q>T$ counted in the second line, the group fixing $\beta^q$ is nontrivial and has a nontrivial cyclic subgroup $W$ of order at least $e_q/2$ by the same group description. Now $b_W\mid q$ and $q\le2T|W|$. The total number of these indices is $o(T)$. All indices through $T$ qualify, proving (4).

## Why the degree losses disappear

We verify that in each finite setting there is one nontorsion unit $\beta$ reducing to $y$, of log Mahler measure $H\sim u$, with exponent gcd one, satisfying the assumptions of (4). We will also use the following comparison for $`m_q=\min\{n,\lceil kn/q\rceil\}`$,

~~~math
                 n r_q\ge S_{m_q}(\beta^q)-O(m_q k^{-4}).            \tag{6}
~~~

Take $\beta$ from the [weighted lift (1)](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) at the indicated $k$. Indeed $\rho<u$ in both settings for large $k$, and the arithmetic progression of $m_q$ sites at stride $q$ fits inside $[0,kn)$. This gives (6). Write $P$ for the minimal polynomial of $\beta$, $d$ for its degree, and $E_P(m)$ for the log volume of its first $m$ consecutive coefficient shifts less $mH$. Use $F$ for the common polynomial of the lift, $H_0$ for its log measure and $X=n\rho-nH_0$.

We apply the [fixed power collision theorem (1)–(2)](excluding-every-fixed-power-collision-by-counting-over-the-powered-field.md#theorem-and-applications). The accuracy required in its minimality hypothesis is on the scale of $d$. We check this even at first crossings when the prime has only $n$ bits.

### At the original minimum

Consider a sequence of minimizing pairs with $k\to\infty$. This implies failure of uniform growth. Use the union of the two exceptional sets of the [original prime comparison (1), (11)–(12)](the-original-prime-width-at-almost-every-dyadic-scale.md), of finite harmonic sum. Write $s_j$ for the minimum log count per bit over nontorsion units at $2^j$ and let $\Delta_j=s_j-s_{j+A}$, $T_j=\ln(1/s_j)$ as there. On the remaining bands $n\rho$ is the exact native minimum at $n$, $\rho\sim s_j\to0$ and

~~~math
                      j\Delta_j\le T_j s_j^{5/6}.
~~~

In fact the weighted lift itself is a native minimizer. To see this, apply [the nearby width estimates (6)–(7)](the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime) to the minimum and to this lift. Its log count is $n\rho+o(X)$ and its excess is $X+o(X)$ by the weighted lift, so

~~~math
              s_{j+A}\le \rho-cX/n,\qquad
                         \rho\le s_{j+1}+C\Delta_j.
~~~

It follows that $X\ll n\Delta_j$. By the degree bound of the weighted lift,

~~~math
           d\ln(4n)\ll n j \Delta_j s_j^{1/3}/T_j
                    \ll n s_j^{7/6}=o(n\rho).
~~~

A nonzero difference of binary words at $\beta$ has log absolute norm at most $nH+d\ln n<\ln p$. Thus reduction preserves the full partition and $S_n(\beta)=n\rho$. This is the exact-minimum application of the fixed power collision theorem. In particular $H\sim\rho\sim u$ by embedding boxes and $H\le H_0\le\rho$. The theorem and its application give the strict comparison with twice the least positive log measure in degree at most $d$, exponent gcd one, and eventual $e_q=1$ at each fixed $q$.

### At a first crossing, including smaller primes

Here the degree comparison in the hypothesis and $d\le\deg F<n$ give

~~~math
                 (1-o(1))u\le H\le H_0\le \rho\lt u .
~~~

Thus $X=o(nu)$. In fact $F=PC$ with $C$ purely cyclotomic. Any further nontorsion factor, even a repetition, would make $H_0>u$ by the degree comparison. By the [removal of cyclotomic factors (1)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison) and the bounds on $F$ in the weighted lift,

~~~math
                   E_P(n)\ll X=o(nu),\qquad d=o(nu).
~~~

The exponent gcd is one. Otherwise for a common divisor $a\ge2$ the crossing of the lift at $j\le(1+o(1))n$ would give a crossing at $\beta^a$ in width at most $\lceil j/a\rceil<n$ by the [direct product of the class counts](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#the-integer-controlling-all-exceptions).

We now sharpen the comparison at just width $n$ to

~~~math
                       S_n(\beta)\le S_n(y)+o(d).                     \tag{7}
~~~

Use the quotient argument of the [weighted lift](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#one-polynomial-at-consecutive-widths) on $\mathbb Z[T]/(P)$, here using ordinary orthogonal projection off the fitting multiples of $P$. For $n\le w\le n+d$ the log covolume of these multiples is at most $nH+E_P(n)=o(n)$. Thus the modular kernel on the remainder space has log covolume $\ln p-o(n)>dU'$ at $U'=n/(10d)$. Take greatest-rank minimizers there at $U'$. Both paddings contract this metric since the adjoints restrict recurrence vectors for $P$ to such vectors. The ranks are nondecreasing, below $d$, and equal at some consecutive widths. The earlier rational span is therefore a proper ideal in $\mathbb Q[T]/(P)$, necessarily zero by irreducibility.

Consequently in the earlier width every sublattice of the modular kernel on remainders scaled by $e^{-U'}$ has determinant at least one. A binary difference on the initial $n$ sites has projected length at most $\sqrt n$. The [Gaussian fiber estimate](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#all-masks-the-crossing-and-the-degree) thus bounds the log number of different native readings over one modular reading by $O((d+nU')e^{-2U'})=o(d)$, since $n/d\to\infty$. This proves (7).

Every nontorsion algebraic unit $z$ has $S_n(z)\ge(n-1)u$ by the first width definition. By (7) this is at least $S_n(\beta)-o(d)$. We also have $nH\sim S_n(\beta)$ and the strict comparison with twice the least positive log measure in degree at most $d$. This verifies the remaining hypotheses of the fixed power collision theorem. It gives eventual $e_q=1$ at each fixed $q$, as required in (4).

## The sorted rates

For every $q$ summing over the embeddings gives $\ln M(\beta^q)=qH/e_q$. Use [the lower bound (10) at every width](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power) in (6). Since $e_q\le q$ and $H\sim u$, the additive error is uniformly negligible. Also $r_q\le q\rho$ by concatenation, since the sites of stride $q$ fit inside $qn$ positions. Thus

~~~math
     (1-o(1))\frac{m_q}{n}u\min\{q/e_q,k/68\}
                     \le r_q\le qu .                                  \tag{8}
~~~

For $M\le k$ we have $r_{(i)}\le iu$ by the first $i$ exponents. If $i\le k/68$ and $r_{(i)}\le(1-\epsilon)iu$ for some fixed $\epsilon>0$, (8) would give at least $i$ positive indices with $q/e_q\le(1-\epsilon/2)i$ for all sufficiently large $k$. This contradicts (4), or $e_q\le q$ if the threshold is below one. This proves (3), uniformly even at bounded ranks.

## The logarithmic coefficient

For $M\le k/68$ the first assertion of (2) follows by summing (3). For larger $M\le k$, the remaining ranks have rates bounded below by a positive constant by monotonicity at rank $\lfloor k/68\rfloor$. They add $O(k)$ to the sum, as do the corresponding terms of $u^{-1}\sum 1/q$. The leading term is of order $k\ln k$, proving the uniform comparison.

For the Abel estimate first sum only through $k$. A sum with decreasing nonnegative weights is a positive combination of prefix sums, by taking differences of the weights. The uniform comparison of prefix sums therefore remains valid with the Abel weights. The full comparison series is

~~~math
      (1-e^{-t})\sum_{q\ge1}\frac{e^{-(q-1)t}}{qu}
                      =u^{-1}(e^t-1)\ln\frac1{1-e^{-t}} .             \tag{9}
~~~

To control the later terms use $r_q^{-1}\ll e_q+q/k$ for $q>k$ by (8). The same bound holds for $(qu)^{-1}$. By (4) we have $\sum_{q\le Y}e_q\ll Y$. For $0<t\le1$ the tails past $k$ of both weighted sums are bounded by

~~~math
             C e^{-kt/2}\left(1+\frac1{kt}\right).
~~~

Indeed extract $e^{-kt/2}$ and sum the remaining geometric weights with exponent $-tq/2$, by partial summation for $e_q$ and differentiation of the geometric series for $q/k$. This is negligible compared with (9) if $kt\to\infty$, since (9) is at least a constant times $kt$. For bounded $kt$ the expression in (9) is at least a constant times $kt\ln k$. The tail is again negligible whenever $kt\sqrt{\ln k}\to\infty$. These alternatives prove the claimed uniformity in (2), and (1) follows.

In particular, in the regime of (1) the multiplier-dependent factor $\sum_W\varphi(|W|)/b_W$ tends to one. The theorem gives the exact limiting coefficient without requiring that every power at each finite stage preserve the degree.

## The transition near the reciprocal exponent

The logarithmic term in (1) resolves into a uniform distribution across the scales of the index. Let $L=\ln k$ and use either weight

~~~math
             a_{k,q}=\frac{\mathbf 1_{\{q\le k\}}}{k}
                \quad\text{or}\quad
             a_{k,q}=(1-e^{-1/k})e^{-(q-1)/k}.
~~~

For complex $\lambda,\mu$ in any fixed compact set we have uniformly

~~~math
 \boxed{\displaystyle
      \frac{\ln2}{L}\sum_{q\ge1}a_{k,q}\,
                 q^{\mu/L}r_q^{-1-\lambda/L}
           \ \longrightarrow
           \ \int_0^1 e^{\mu v+\lambda(1-v)}\,dv .}                       \tag{10}
~~~

In particular at $\mu=0$ the limit for the exponent $1+\lambda/L$ is $(e^\lambda-1)/\lambda$, continued by $1$ at zero. The convergence holds for every fixed mixed derivative as well. Thus the joint moments of $\ln q/L$ and $\ln(1/r_q)/L$ under the weights proportional to $a_{k,q}/r_q$ tend to those of $(V,1-V)$ for $V$ uniform on $[0,1]$.

To prove this, write $x_q=r_q^{-1}$, $z_q=(qu)^{-1}$. The one-sided comparison $x_q\ge z_q$ turns (2) into

~~~math
                       \sum_{q\le k}|x_q-z_q|=o(kL).
~~~

For $q\le k$, both arguments lie between $1$ and $Ck$ by (8). The derivatives of $x\mapsto x^{1+\lambda/L}$ on this interval and the factors $q^{\mu/L}$ are uniformly bounded on compact parameter sets. We can therefore replace $x_q$ by $z_q$ through $k$ in (10) at cost $o(1)$. The Abel weight there differs from $1/k$ by $O(q/k^2)$, so after the replacement this change of weights costs $O(1/L)$.

For $q>k$, (8) gives $1\le x_q\ll e_q+q/k\ll q$. Hence $|q^{\mu/L} x_q^{\lambda/L}|\ll 1+q/k$ on each compact parameter set for large $k$. The Abel tail in (10) is $O(1/L)$ by the same partial summation as before, absorbing $1+q/k$ into half of the exponential decay. We are left with

~~~math
          \frac{(\ln 2)^{-\lambda/L}}{L}
             \sum_{q\le k}\frac1q
                 \exp\left(\mu\frac{\ln q}{L}
                              +\lambda\left(1-\frac{\ln q}{L}\right)\right).
~~~

This tends to the integral by Riemann summation, since $\ln(q+1)-\ln q=1/q+O(1/q^2)$. Local uniform convergence gives the derivative statement by Cauchy's formula.
