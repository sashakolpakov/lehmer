# One ratio of three-digit counts shared by many generators

## An integer test at the next power

Let $p$ be an $n$-bit odd prime and $x\ne0$ a multiplier. Use the powers $1,x,\ldots,x^{n-1}$. Fix an integer $B\ge2$. At each position allow a plus, a minus or a zero. A zero can have any of $B$ colors. Count words by their signed sum modulo $p$, including the colors in the number of words. Write

~~~math
          Q_{n,x}(1/B)=
       \frac{\#\{\text{words summing to }x^n\}}
            {\#\{\text{words summing to }0\}} .
~~~

In particular at $B=2$ these count **ordered pairs of ordinary subsets** by the difference of their sums. The two zero colors mean taking the position in both subsets or in neither.

Fix $C\ge1$. For each multiplicative subgroup of order in

~~~math
                       (C\sqrt p,(p-1)/2]                            \tag{1}
~~~

ask how many generators give **one and the same rational number** $`Q_{n,x}(1/B)>1/2`$. Let $`M_p(B)`$ be the largest such multiplicity over all these subgroups and values, or zero if none.

**Theorem.** Uniform exponential growth of ordinary binary sums at order at least $n$ is equivalent to the following assertion. For **some fixed integer** $B\ge2$, along arbitrarily large bit lengths $n$,

~~~math
             M_p(B)=o(n) \quad\text{in probability over the
                              uniform }n\text{-bit prime }p.          \tag{2}
~~~

That is, along one subsequence, for every $\epsilon>0$ the proportion with $`M_p(B)\ge\epsilon n`$ tends to zero. Uniform growth actually gives $`M_p(B)=0`$ for all large $n$ at all sufficiently large fixed $B$. We have not proved (2).

### The stronger conclusion under failure

Extend $`Q_{k,x}(t)`$ to general $`0<t\le1/2`$ using $k$ powers, target $x^k$ and weight $t$ per occupied position, with a single empty symbol of weight one. At $t=1/B$, clearing the common denominator gives precisely the counts above. Let $`Z_{k,x}(t)`$ denote the weighted count at zero. Then

~~~math
        Q_{k,x}(t)=\frac{Z_{k+1,x}(t)/Z_{k,x}(t)-1}{2t}.             \tag{3}
~~~

Indeed fix the last digit and use sign reversal. Thus the ratio can be obtained from two consecutive counts at zero.

Suppose uniform growth fails. Prescribe any finite set $\mathcal T\subset(0,1/2]$, any $`0<\epsilon<1/4`$ and any $\eta>0$. There are reciprocals of integers $`t_-,t_+,t_0`$ with

~~~math
             0\lt t_-\lt t_+\lt t_0<\min(\eta,1/2),\qquad
                           t_+/t_-<1+\epsilon
~~~

and constants $\gamma,c>0$ with the following property. At **every sufficiently large** bit length $n$, at least a fraction $c$ of its primes admit at least $cn$ distinct generators $x$ of one common subgroup as in (1). These generators can all be taken to be squares. For **all** these generators and **all** integer lengths $`|k-n|\le\gamma n`$, the rational functions $`Q_{k,x}`$ are identical, even across the different primes and lengths. Their common value $Q$ satisfies

~~~math
       \boxed{\begin{aligned}
        Q(t)&\le\epsilon^2/100 &&(0\lt t\le t_-),
        \\ Q(t_+)&\ge\epsilon/20,
        \\ Q(t)&\ge1-\epsilon &&(t\in\mathcal T\cup\{t_0\}).
       \end{aligned}}                                                \tag{4}
~~~

The common function depends only on the fixed choices in the construction. One can include $1/2$ in $\mathcal T$. Thus (4) applies to the literal uncolored pairs of subsets at the same time as the onset of a positive ratio at small weights. The lower bound at $`t_+`$ is proportional to the relative separation of the weights. No monotonicity of the three-digit ratio is assumed.

## Finding a single row length

At a nontorsion algebraic unit $\alpha$ of degree $D$ and log Mahler measure $H$, use the same definitions with equalities in the number field. Fourier inversion on the characters of $\mathbb Z[\alpha]$ expresses $`Q_{k,\alpha}(t)`$ as the mean of $\Re\chi(\alpha^k)$ with density proportional to

~~~math
                    \prod_{i\lt k}(1+2t\Re\chi(\alpha^i)).
~~~

Thus $`0\le Q_{k,\alpha}(t)\le1`$. For

~~~math
       D_k(t)=k\ln(1+2t)-\ln Z_{k,\alpha}(t)
~~~

we have

~~~math
       D_{k+1}(t)-D_k(t)
          =\ln\frac{1+2t}{1+2t Q_{k,\alpha}(t)}
                        \ge t(1-Q_{k,\alpha}(t)).
                                                                         \tag{5}
~~~

Also $`D_k(t)\le kH+D\ln(1+2k)`$. Indeed each normalized factor is at least $(1+\Re\chi(\alpha^i))/2$ since $t\le1/2$. The integral of their product is at least the fair binary collision probability, bounded below by the reciprocal support size. The latter size is at most $e^{kH}(1+2k)^D$ by [embedding packing](a-sharp-transition-for-the-weighted-middle-power.md#the-sharp-law-on-a-long-reduction).

We need an upper bound below the transition **at every length**. Let $`P_\alpha(v)`$ be the limiting log integral per position for factors $\exp(v\Re\chi(\alpha^i))$. By the [pressure theorem](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement), $`P_\alpha(H)=o(H)`$ as $H\to0$ and every finite-length log integral is at most the length times $`P_\alpha(v)`$. Put $T=H/2$ and $\rho(t)=2t/(1+\sqrt{1-4t^2})$. If $`0<t<1/2`$ and $`\rho(t)<T`$ then

~~~math
          Q_{k,\alpha}(t)\le
        \frac{P_\alpha(H)+O(H^2)}{T-\rho(t)}+O(H) .                   \tag{6}
~~~

To see this, as in [the comparison with geometric digits](one-central-target-for-geometric-digits-in-a-prime-cycle.md#sparse-activity), the absolute log cosine coefficients of the three-digit factors equal those of the Poisson kernel with parameter $\rho(t)$. The two-copy argument works unchanged on the character torus, since the sum and difference of independent Haar characters are independent Haar characters. Apply the first bound of [the finite estimates (3)](a-sharp-transition-for-the-weighted-middle-power.md#finite-estimates-with-no-rank-parameter) to this dominating kernel. The only target used is $\alpha^k$, so the change of variables there uses just multiplication by an algebraic unit and preserves Haar measure. The double-length Poisson log integral at $T$ is at most $`2k(P_\alpha(H)+O(H^2))`$ by the first-order expansion of each log factor. This gives (6).

Take $\delta=\epsilon/8$ and fix the reciprocal of an integer $`0<t_0<\min(\eta,1/2)`$. Under failure choose $\alpha$ with arbitrarily small $H>0$ by [the common lift](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients). Take reciprocals of integers $`t_-,t_+`$ in

~~~math
       ((1-2\delta)T,(1-\delta)T),\qquad
       ((1+\delta)T,(1+2\delta)T)
~~~

respectively. Each interval contains a reciprocal of an integer for sufficiently small $H$, by taking reciprocals of the endpoints. These choices have the required ratio and size. By (6), $`Q_{k,\alpha}(t)\le\epsilon^2/100`$ for $`0<t\le t_-`$ at every length $k$.

For the high side set $`a=\lfloor m_0/2\rfloor`$ for a large integer $`m_0`$ and use $`a\le k<m_0`$. At each fixed $`t\in\mathcal T\cup\{t_0\}`$ the sum of the defects $`1-Q_{k,\alpha}(t)`$ there is at most $`(m_0 H+D\ln(1+2m_0))/t`$ by (5). For $`t_+`$ subtract the lower bound

~~~math
      D_a(t_+)\ge D_a(T)
         \ge a\big(\ln(1+H)-P_\alpha(H)\big).
~~~

Here $`D_a(t)`$ is nondecreasing since each normalized Fourier factor is nonincreasing, and at $T$ the factors before normalization are bounded by the exponential factors. In particular, by (3),

~~~math
 \begin{aligned}
   2t_+\sum_{a\le k\lt m_0} Q_{k,\alpha}(t_+)
    &\ge\ln Z_{m_0,\alpha}(t_+)-\ln Z_{a,\alpha}(t_+)
    \\ &\ge (m_0-a)(\ln(1+2t_+)-H)
    \\ &\quad-a(H-\ln(1+H)+P_\alpha(H))-D\ln(1+2m_0).
 \end{aligned}
~~~

Take $H$ sufficiently small, then $`m_0`$ sufficiently large at that unit. The mean of $`Q_{k,\alpha}(t_+)`$ on this interval is at least $\delta/(1+\delta)-o(1)>\epsilon/10$. The fraction with any of the fixed-weight defects above $\epsilon$ can be made less than $\epsilon/25$ using the preceding sum bound. Since $Q\le1$, some single $`m\in[a,m_0)`$ satisfies all of (4). We can require $m$ as large as desired, then keep it **fixed** at all subsequent bit lengths.

The endpoint estimate here differs from the [middle-power transition](a-sharp-transition-for-the-weighted-middle-power.md#the-sharp-law-on-a-long-reduction). At the endpoint, averaging (3) over increasing lengths measures the gain from one new position. The argument gives no jump to one just above $H/2$.

## An exact product on many residue classes

Let $K=\mathbb Q(\alpha)$. There is an integer $`B_0`$ such that

~~~math
      [K(\beta):K]=r\quad\text{whenever}\quad
         \beta^r=\alpha,\quad\gcd(r,B_0)=1 .                         \tag{7}
~~~

Indeed let $e=[K(\beta):K]$ and $`b=N_{K(\beta)/K}(\beta)`$. Then $b^r=\alpha^e$. Write $g=\gcd(r,e)$ and choose integers $u,v$ with $ue+vr=g$. The unit $b^u\alpha^v$ in $K$ has $r$-th power $\alpha^g$, so its logarithmic Weil height is the height of $\alpha$ divided by $r/g$. The positive heights of units of $K$ are bounded away from zero by bounded-degree finiteness. Thus $r/g$ is bounded in terms of $K,\alpha$. Take $`B_0`$ divisible by every prime through this bound. Then $g=r$ and $e=r$.

For an integer $r$ satisfying (7), group the sites into residue classes modulo $r$. In each class read a word at $\alpha$, with the result multiplied by $\beta^i$ for the class $i\in[0,r)$. The $r$ multipliers are independent over $K$. Thus equalities hold exactly when they hold separately on all classes. In particular, for $k=lr+j$, $`0\le j<r`$,

~~~math
                 Z_{k,\beta}=Z_{l,\alpha}^{r-j}Z_{l+1,\alpha}^j,
               \qquad Q_{k,\beta}=Q_{l,\alpha}.                     \tag{8}
~~~

The endpoint formula follows also when $j=r-1$, by taking the ratio with the next length. These are identities of polynomials and rational functions respectively.

At bit length $n$ use all integers $r$ in

~~~math
            \frac n{m+3/4}\le r\le\frac n{m+1/4} .                   \tag{9}
~~~

For sufficiently small fixed $\gamma>0$ depending on $m$, every $`|k-n|\le\gamma n`$ has $\lfloor k/r\rfloor=m$ and $k+1\le(m+1)r$. Thus it suffices to preserve the **whole binary partition** through $(m+1)r$ simultaneous positions. This will give (8) for the required signed counts, since every signed return is a binary equality.

## Removing the exceptional primes for all these products

Put $X=2^n$. For each $r$ in (9) coprime to $`B_0`$, choose one $\beta$ as in (7). The number of different binary values at length $(m+1)r$ is at most

~~~math
          \big(e^{(m+1)H}(1+2(m+1))^D\big)^r
                       \le e^{3Hn}.
~~~

The last inequality holds by requiring $m$ sufficiently large at the fixed unit. For every pair of distinct values the absolute norm of the difference is a nonzero integer with logarithm at most

~~~math
                  (m+1)rH+rD\ln((m+1)r)=O_\alpha(n\ln n).
~~~

Indeed $\beta$ has degree $rD$ and log Mahler measure $H$ by (7). Every difference norm has $`O_\alpha(\ln n)`$ prime divisors in $(X/2,X)$. Exclude these divisors for all pairs and all selected $r$. This removes at most

~~~math
                    O_\alpha(n\ln n)\,e^{6Hn}=o(X/\ln X)
~~~

primes since we choose $`6H<\ln2`$. This argument counts pairs of **values**, even if exponentially many words give each value.

At any remaining prime where $\alpha$ reduces to $y$ and $x^r=y$, the map extends to $\beta\mapsto x$ on $\mathbb Z[\alpha,\beta]$. Indeed division by the monic polynomial $T^r-\alpha$ and (7) give the presentation over $\mathbb Z[\alpha]$. Nonzero differences cannot vanish under this map, since then their integral norms would be divisible by $p$ (use the constant term of the characteristic polynomial). We have therefore preserved the binary partition at every such $x$.

## Choosing the same subgroup at a positive fraction of primes

Take $H$ sufficiently small that $`C^2 H<1/8`$. The [degree-one prime ideal count for a fixed unit](one-short-nonzero-sum-of-forward-and-reverse-powers.md#keeping-the-prescribed-orders-in-every-bit-interval) gives a fixed positive fraction $\nu$ of the $n$-bit primes at every large $n$ having a reduction $y$ of $\alpha$ which is a square of order above $C\sqrt p$. Its order is at most $(p-1)/2$. We show that after removing a fraction less than $\nu/2$ and the norm exceptions, every such $p$ has $\gg n$ integers in (9) coprime to $`B_0(p-1)`$.

In fact for any fixed large $Q$ the mean over $n$-bit primes of

~~~math
                    \sum_{\substack{Q\lt q\le n\\q\mid p-1\\q\ \mathrm{prime}}}
                             \frac1q
~~~

is $O(1/Q)$. For each $q$ the [Brun–Titchmarsh bound, Corollary 1.4.3](https://dms.umontreal.ca/~andrew/PDF/Book.To2.1.pdf#page=45) gives $O(X/((q-1)\ln X))$ such primes, so sum $O(1/(q(q-1)))$. Take $Q$ above all prime divisors of $`B_0`$. For fixed $Q$ the count in (9) avoiding all primes through $Q$ is the interval length times $`\prod_{q\le Q}(1-1/q)`$ plus $`O_Q(1)`$, the product over primes. This product is $\gg Q^{-1/2}$ even using all odd integers above one in place of the odd primes, by summing the logs. Thus at least $`c_m n/\sqrt Q`$ integers are available for large $n$. Each larger prime divisor $q\le n$ of $p-1$ removes at most $n/q$ choices. By Markov the proportion of primes losing more than half is $`O_m(1/\sqrt Q)`$. Choose $Q$ sufficiently large in terms of $`m,\nu,B_0`$.

For each surviving $p$ fix one such $y$. Each retained $r$ gives the unique $x$ with $x^r=y$, a generator of $\langle y\rangle$. Distinct $r$ give distinct $x$, since their differences are smaller in magnitude than the common order. By (8) all the ratios are exactly $`Q_{m,\alpha}`$, proving (4).

## The two implications

Under uniform growth the [binary Sauer bound](../2026-12-13/how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum) gives a uniform positive lower bound for the fraction $\delta$ of sites one can retain with distinct binary sums. Apply [the signed estimate (3)](one-central-target-for-geometric-digits-in-a-prime-cycle.md#sparse-activity) with target $x^n$ and both fixed exponents equal to one. At $t=1/B\le\delta$ this gives $`Q_{n,x}(1/B)\ll1/(B\delta)`$. Thus for all sufficiently large fixed $B$ there are no generators to count.

If growth fails, for any proposed $B$ use $`\mathcal T=\{1/B\}`$ in (4). Then $`M_p(B)\ge cn`$ on a positive fraction of primes at every large bit length, contradicting (2). The unresolved estimate is the sublinear multiplicity in (2), even with the common value required to be the same across many primes.

## What one large ratio forces at any prime

Let $p>2^{n-1}$ be an odd prime, $`r=\mathop{\mathrm{ord}}_p(x)\ge n`$, and $I$ **any** subset of the first $n$ positions. Write $`R_{I,t}(v)`$ for the signed count at residue $v\ne0$ divided by the count at zero, with weight $t$ per occupied site. The same conclusions hold for either of the [geometric and exponential kernels](a-sharp-transition-for-the-weighted-middle-power.md#a-test-using-only-the-slope-in-a-fixed-range-of-correlations), with $R$ the corresponding cosine mean.

**Theorem.** Fix $\eta>0$. Along any sequence $t\to0$ with $`R_{I,t}(v)\ge\eta`$, there is a reciprocal nontorsion algebraic unit $\alpha$ reducing to $x$ with degree $D$ and log Mahler measure $H$ satisfying

~~~math
        \boxed{\displaystyle
              D\ll_\eta n t^{5/4}\sqrt{\ln(1/t)},\qquad
              H\le (2+o(1))t.}                                      \tag{10}
~~~

Consequently for any fixed $\epsilon>0$, at **every** such prime and uniformly in the lists, multipliers and nonzero targets,

~~~math
 R_{I,1/B}(v)=o(1)
 \quad\text{if}\quad
 B\ge\left(\tfrac89+\epsilon\right)
                    \left(\frac{\ln n}{\ln\ln n}\right)^3
 \qquad(n\to\infty).                                                  \tag{11}
~~~

There is also a restriction on orders independent of this cutoff. For $B\to\infty$ and $`R_{I,1/B}(v)\ge\eta`$, simultaneously for all divisors $q\mid r$ with $1\le q\le B$,

~~~math
       \boxed{\displaystyle
              r\frac{\varphi(q)}q\ge(1-o(1))B\ln p .}                \tag{12}
~~~

In particular even orders must be at least $(2-o(1))B\ln p$. Neither (11) nor (12) excludes a large endpoint ratio at fixed $B$ throughout (1).

### Comparing the return counts at twice the length

Let $\delta$ be the largest fraction of sites on which binary sums are distinct. The [sparse estimate (3)](one-central-target-for-geometric-digits-in-a-prime-cycle.md#sparse-activity) with both exponents one shows $`\delta\ll_\eta t`$, including the trivial case $t>\delta$. For the exponential weight use domination by the geometric kernel at $t$ by cosine comparison. In particular $n\to\infty$. By the binary Sauer bound the log support divided by $n$ is $`O_\eta(t\ln(1/t))`$.

In the notation of the [lattice profile theorem (1)–(4)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md), the normalized minimum cost $b$ at price $\ln\sqrt2$ is thus $`O_\eta(t\ln(1/t))`$. The proof there only uses $\ln p>(n-1)\ln2$ and $r\ge n$ for the profile through (4). Its width $\lfloor n/(256b)\rfloor$ exceeds $2n$ and its price threshold $\ln(1/b)/(256b)$ exceeds nine. We obtain a single nontorsion unit $\alpha$ reducing to $x$, with

~~~math
              H\le b,\qquad D\ll nb^{5/4}\ln(1/b)^{-3/4}.
~~~

This proves the degree estimate. The unit is reciprocal for small $t$ by [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169).

Put $w=2n$. Let $M$ minimize $\ln\det M+9(w-\mathop{\mathrm{rank}}M)$ among sublattices of the modular relations at width $w$, with greatest rank in a tie. By the profile theorem it consists of relations at $\alpha$ as well. Its cost is $o(n)$ by taking two copies of the original minimizer at price $\ln\sqrt2$ and increasing the price, which increases the cost by a factor of at most $9/\ln\sqrt2$. In particular the cost is below $\ln p$.

Use the [projection comparison (5)](a-finite-pressure-bound-at-every-stride-and-every-long-prefix.md#a-derivative-estimate-for-one-finite-word) with parameter $H$. That comparison needs only the price-nine minimizer and saturation, which follows from the cost being below $\ln p$. The stronger order and shift conditions there are used for the derivative estimate. With $T=H/2$, restricting the signed returns to $M$ and then allowing all returns at $\alpha$ gives

~~~math
             \ln Z_{w,x}(T)\le\ln Z_{w,\alpha}(T)+O(wH^3)
                              \le wP_\alpha(H)+O(wH^3).
~~~

Thus we need no assumption that **every** dense signed relation lifts. The second inequality follows by bounding $1+H\cos\theta$ by $\exp(H\cos\theta)$ and using superadditivity. For the Poisson kernel let $`F_w(T)`$ be the log mean of the product of its factors at $x$. The log of each factor differs from $\ln(1+H\cos\theta)$ by $O(H^2)$ uniformly. Therefore $`F_w(T)=o(wH)`$ by the pressure bound used in (6).

All three target ratios are dominated by the Poisson mean at $\rho(t)=t+O(t^3)$ by the comparison used in (6). If $H\ge(2+\epsilon)t$ on a subsequence, then $`T-\rho(t)\gg_\epsilon H`$. The [finite estimate (3)](a-sharp-transition-for-the-weighted-middle-power.md#finite-estimates-with-no-rank-parameter) on the full double interval gives

~~~math
       \eta\le R_{I,t}(v)
         \le \frac{F_w(T)}{w(T-\rho(t))}+\frac{2T}{1-T^2}=o(1).
~~~

This proves (10).

### Two numerical consequences

Since $D\le n$ eventually, the [real-weight determinant inequalities (2) and (4)](the-degree-correction-in-the-finite-prime-bound.md#the-determinant-with-real-weights) give

~~~math
          H\ge F_0(\ln n)
               \sim\frac94\left(\frac{\ln\ln n}{\ln n}\right)^3 .
~~~

Indeed the degree of the class product is at most $D$, and its absolute discriminant is at least one. Combining with (10) at $t=1/B$ proves (11) by contradiction for every fixed $\eta>0$.

For (12) let $`\Phi_q`$ be the cyclotomic polynomial of index $q$. The algebraic integer $`\Phi_q(\alpha^{r/q})`$ is nonzero. Reduction at each of $x$ and $x^{-1}$ kills it, since both are roots of the minimal polynomial modulo $p$ and their $(r/q)$-th powers have order $q$. The two maps on $\mathbb Z[\alpha]$ are distinct for large $n$, so the quotient by this element maps onto $`\mathbb F_p\times\mathbb F_p`$ by the Chinese remainder theorem. Its absolute norm is therefore divisible by $p^2$. Using the linear factors of $`\Phi_q`$ at each embedding gives

~~~math
        2\ln p\le \varphi(q)\left(D\ln2+\frac rq H\right).
~~~

Uniformly for $q\le B$, the degree contribution is $`O_\eta(n B^{-1/4}\sqrt{\ln B})=o(\ln p)`$. Applying (10) proves (12).
