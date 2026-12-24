# Oscillation for fast pair products at one base

## A test using only binary counts and distinct products

Use the [common-base experiment](a-slow-product-in-every-large-list-of-roots-at-one-base.md#two-counts-at-one-multiplier). At a prime $`2^{n-1}<p\le 2^n`$ put

~~~math
        S_j(x)=\ln\left|\sum_{i=0}^{j-1}\{0,x^i\}\right|.
~~~

Choose $`b_0\in\mathbb F_p^\times`$ of order at least $n$. Take a list $`x_i`$ with integer labels $`1\le h_i\le n`$, satisfying $`x_i^{h_i}=b_0`$ and

~~~math
      ((m_i+1)h_i-n)S_{m_i}(b_0)
          +(n-m_i h_i)S_{m_i+1}(b_0)\le sn,
                     \qquad m_i=\lfloor n/h_i\rfloor .
~~~

Require all subset products to be distinct. Write $`I_n^0(s)`$ for the $\lceil 2^n/n^2\rceil$-th largest maximum size over the primes, allowing zero and padding by zeros. Use the same convention for each additional test below.

* For $`P_n(s,\tau)`$ require $`S_n(x_i x_j)>\tau n`$ whenever $i\ne j$. Thus $`P_n(s,\tau)=P_n^0(s,\tau/s)`$ in the common-base notation.
* For $`A_n(s,\tau)`$ require $`S_n(\prod_{i\in J}x_i)>\tau n`$ for every subset $J$ with at least two members.

Neither test puts any restriction on the ratios of labels. We have $`A_n\le P_n\le I_n^0`$. The stronger test takes each selected entry exactly once.

Use the [single-unit count](the-exact-rank-at-a-common-base-for-slow-binary-generators.md#an-experiment-at-the-original-bit-length) $\kappa(s)$. Explicitly, use the same binary log counts for nontorsion algebraic units $\beta$, and for $`0<\theta\le1`$ put

~~~math
      D_\beta(\theta)=((m+1)\theta-1)S_m(\beta)+(1-m\theta)S_{m+1}(\beta),
      \qquad m=\lfloor 1/\theta\rfloor ,
      \qquad \kappa(s)=\max_\beta |\{\theta:D_\beta(\theta)\le s\}|,
~~~

where the last bars denote length. Let $`\ln_j`$ denote the $j$-fold iterated natural logarithm and use

~~~math
   U(x)=\begin{cases}1,&x\le1,\\xU(\ln x),&x>1,\end{cases}
   \qquad M_*(n)=\frac n{\ln n} U(\ln_3 n),
   \qquad B_s=\ln_2(1/s).
~~~

**Theorem.** Suppose the ranks $\kappa(s)$ are positive down to zero. Write $\kappa(s(t))=e^{-t}$ for the [inverse on the positive range](the-exact-rank-at-a-common-base-for-slow-binary-generators.md#regularity-of-the-limiting-count). Take $s=s(t)$ with

~~~math
                         s(t+8\ln t)>0.8s(t).                        \tag{1}
~~~

This excludes only a set of $t$ of finite logarithmic measure by [the adjacent-scale estimate (7)](the-decrease-of-the-inverse-rank-at-adjacent-scales.md#excluding-additional-factors-at-most-levels). There is an absolute $`\tau_0>0`$ such that for either $R=P$ or $R=A$, uniformly for $`\sqrt s\le\tau\le\tau_0`$,

~~~math
   \boxed{\begin{aligned}
       \liminf_{n\to\infty}\frac{R_n(s,\tau)}{M_*(n)}
                    &=(1+o(1))\frac{\kappa(s)}{U(B_s)},
       \\ \limsup_{n\to\infty}\frac{R_n(s,\tau)}{M_*(n)}
                    &=(1+o(1))\frac{\kappa(s)}{U(\ln B_s)} .
   \end{aligned}}                                                      \tag{2}
~~~

The errors tend to zero as $t\to\infty$ through (1), after the limits in $n$. Thus at each sufficiently late such level the normalized counts oscillate, and the upper limit divided by the lower limit is asymptotic to $\ln\ln(1/s)$.

In particular the [Abel criterion below](#the-abel-criterion) can use the pair product threshold $\sqrt s$ alone. The theorem is conditional on positivity of the ranks and uses (1). We do not establish a positive threshold of vanishing rank.

## The field degree lost at a power

Write $H(z)=\ln M(z)$ for log Mahler measure and $h(z)=H(z)/\deg z$ for the absolute logarithmic height of an algebraic unit. Fix a maximizing $\beta$ for $s=s(t)$ as above.

First, $\deg\beta\le e^t$ and $`H(\beta)<s`$. In fact the largest admissible $\theta$ is at least $\kappa(s)$ and the [row bound](the-exact-rank-at-a-common-base-for-slow-binary-generators.md#controlling-the-right-side) gives a binary collision at width $\lfloor1/\theta\rfloor$ and the strict measure bound. Moreover **no** nontorsion unit of degree at most $e^t$ has $H\le s/2$ for sufficiently large $t$ satisfying (1). Indeed the [degree and measure lower estimate (6)](the-exact-rank-at-a-common-base-for-slow-binary-generators.md#comparison-with-the-degree-and-measure) and $\ln(1/s)\le3\ln t+O(1)$ from the adjacent-scale proof would give

~~~math
        \kappa(0.8s)\gg \frac{s e^{-t}}t\gg e^{-t}t^{-4},
                   \qquad \kappa(0.8s)\le e^{-t}t^{-8}
~~~

by (1). In particular $`H(\beta)>s/2`$.

The minimal polynomial of $\beta$ cannot be a polynomial in $Z^j$ for any $`j>1`$. Otherwise $[\mathbb Q(\beta):\mathbb Q(\beta^j)]=j$, so grouping positions modulo $j$ gives

~~~math
     D_\beta(\theta)=D_{\beta^j}(j\theta)\quad(0<\theta\le1/j),
           \qquad D_\beta(\theta)=\ln2\quad(1/j\le\theta\le1).
~~~

Indeed at each endpoint $\theta=1/m$ this follows by splitting the $m$ positions into rows independent over $\mathbb Q(\beta^j)$. The two sides are affine between consecutive endpoints, and the first $j$ powers are independent. This would make the sublevel length at $\beta^j$ equal to $j\kappa(s)$, contradicting maximality.

Let $L=\mathbb Q(\beta)$. Let $`\beta_0`$ be the product of all conjugates of $\beta$ differing from it by roots of unity, including $\beta$ itself. Write $`K=\mathbb Q(\beta_0)`$ and $f=[L:K]$. By the [reduced degree construction](the-buchstab-factor-in-counting-slow-multipliers.md#the-integers-attached-to-the-list), $K$ is the field fixed by the stabilizer of the class of $\beta$ modulo roots of unity. In particular it is contained in the field of every unit whose class is a nonzero rational multiple of that of $\beta$. We have

~~~math
          \beta^f=\zeta\beta_0,\qquad H(\beta_0)=H(\beta)
~~~

for a root of unity $\zeta$. The class of $`\beta_0`$ in the unit lattice of $K$ modulo torsion is primitive. Otherwise $`\beta_0=\xi\gamma^j`$ with $\xi$ torsion in $K$, $\gamma$ a unit of $K$ and $j\ge2$. Then $`H(\gamma)\le H(\beta_0)/j<s/2`$ and $\deg\gamma\le e^t$, which was excluded.

Write $`\mu_\infty`$ for all roots of unity. We have $`\beta\in K(\mu_\infty)`$. Indeed over that field all conjugates of $\beta$ are obtained by multiplying by a full group of roots of unity, since $\beta^f$ belongs to the field. A nontrivial such group would make the set of absolute conjugates stable under that group, by conjugating the rotations. This would give a forbidden polynomial in $Z^j$. Also

~~~math
              \min\{j\ge1:\beta^j\in K^\times\mu_\infty\}=f .
~~~

The minimum divides $f$, and a proper divisor would express the class of $`\beta_0`$ as a proper power in $K$. Thus $L/K$ is abelian, and $\beta$ has minimum relative degree among all its twists by roots of unity.

### A square-root bound independent of the relative degree

For an integer $e\ge1$ put $\delta=[L:\mathbb Q(\beta^e)]$. We claim

~~~math
                              \delta^2\le 2e .                         \tag{3}
~~~

In fact $\delta\mid f$, and $\delta\mid e$ as well. To see the latter, take the norm of $\beta^e$ from $\mathbb Q(\beta^e)$ to $K$. Its class is that of $\beta^{ef/\delta}$, so the minimal power just proved divides $ef/\delta$.

The group $`\mathop{\mathrm{Gal}}(L/\mathbb Q(\beta^e))`$ of order $\delta$ acts faithfully on the group $`\mu_e\cap L`$ of $e$-th roots of unity in $L$. If an element in the kernel sends $\beta$ to $c\beta$, it fixes $`c\in\mu_e\cap L`$. Iteration therefore supplies every rotation by a power of $c$ among the conjugates. For $c\ne1$, conjugating this orbit to every other absolute conjugate again gives the forbidden substitution. For $c=1$ the element is the identity.

Now use the [roots of unity in a minimum field](all-fields-of-minimal-degree-among-the-root-of-unity-twists.md#the-roots-a-minimum-field-can-acquire), with $a=f$. At every odd prime dividing $f$, the prime-power roots of unity in $L$ already belong to $K$. This holds at two as well if $2\mid f$ and $\mathrm i\in K$. In the exceptional case $2\mid f$, $\mathrm i\notin K$, the action on the two-primary component has image of order at most two. Thus on all the primary components at primes dividing $f$ the combined image has size at most two. If $e'$ is the largest divisor of $e$ coprime to $f$, the remaining image has size at most $e'$, so $\delta\le2e'$. Since $\delta\mid e$ and $\delta\mid f$, we have $\delta e'\le e$, proving (3).

For **any** root $w$ of $w^v=\beta^e$, with positive integers $e,v$, the consequence we need is

~~~math
         \boxed{\displaystyle
               H(w)\ge H(\beta)\frac{\sqrt{e/2}}{\gcd(e,v)} .}        \tag{4}
~~~

Indeed $\mathbb Q(w)$ contains $\mathbb Q(\beta^e)$ and hence $K$. Write $m=[\mathbb Q(w):K]$. The norm of $w$ down to $K$, raised to the $v$-th power, has class $\beta^{em}$ modulo torsion. Multiplying this identity of classes by $f$ in additive notation gives $fv$ times the norm class equal to $em$ times the primitive class of $`\beta_0`$ in the unit lattice of $K$. Thus $fv\mid em$. Also $f/\delta\mid m$. Writing $m=(f/\delta)j$ gives $v\mid (e/\delta)j$. As $h(w)=(e/v)h(\beta)$,

~~~math
       \frac{H(w)}{H(\beta)}
          =\frac{em}{vf}\ge
            \frac{e/\delta}{\gcd(e/\delta,v)}
          \ge \frac{\sqrt{e/2}}{\gcd(e,v)} .
~~~

## Labels for all subset products

Use the [dissociated reciprocal counts](oscillations-in-the-number-of-dissociated-reciprocals.md#an-integer-problem-and-a-prime-field-consequence) $`H_D(T)`$ and $`N_D(T)`$. In $`H_D`$ the reciprocals have distinct subset sums and no two labels have ratio $a/b$ with $1\le a,b\le D$. In $`N_D`$ the reciprocals have distinct subset sums, each label is squarefree with prime factors above $D$, and successive prime factors in each label grow at least by squaring. Denote by $`N_D^*(T)`$ the latter maximum after also requiring that for each prime $q$ dividing a label, the product of all its smaller prime factors be at most $(\ln q)/50$.

Both exact equivalents in [the oscillation theorem (1)](oscillations-in-the-number-of-dissociated-reciprocals.md#an-integer-problem-and-a-prime-field-consequence) hold unchanged for $`N_D^*`$. To check this, in its [integral recursion (3)](oscillations-in-the-number-of-dissociated-reciprocals.md#an-integral-recursion-with-bounded-error) take $`q>100T/\ln T`$ in the lower bound. Multiplying each label from $T/q$ by $q$ preserves the added condition since $`T/q<(\ln T)/100\le(\ln q)/50`$ eventually. Division by the largest prime also preserves it. The change of endpoint in the integral costs at most $\ln 100$ since the count is at most $T$. The initial estimates there use only the forbidden ratios for the upper bound and individual primes for the lower bound. Both still apply. Thus the same proof gives both equivalents and the [Abel averaging formula (10)](oscillations-in-the-number-of-dissociated-reciprocals.md#a-ratio-of-two-ordinary-generating-functions).

Take any subset of two or more distinct labels in such a family and write

~~~math
                   v=\mathop{\rm lcm}_{h\,\text{in the subset}} h,
                  \qquad e=\sum_h v/h .
~~~

Remove the largest prime from all labels repeatedly while it divides every label. Equivalently write $h=G h'$ where $G$ is the product of these removed primes. Let $Q$ be the largest remaining prime. It exists since the labels are distinct, and at least one residual label lacks $Q$. Put $v'=v/G$ and $M=\max h'$. Then $M\le Q\ln Q/50$ and $`e=\sum_{h'}v'/h'\ge Q`$ by the label lacking $Q$.

If there is a removed prime, the smallest such prime has logarithm at least $50M$ by the extra condition. Meanwhile $e\le Mv'$ and $v'$ divides the least common multiple through $M$, whose logarithm is at most $2M$ for large $D$. Hence $\gcd(e,G)=1$.

For each prime $q\mid v'$ above $(\ln Q)/50$, every residual label divisible by $q$ has $q$ as its largest prime. Its quotient $a=h'/q$ is at most $(\ln q)/50$. Let $A$ be the least common multiple of these quotients. Modulo $q$,

~~~math
           e\equiv \frac{v'}{qA}\sum_{h':\,q\mid h'} \frac{A}{h'/q}.
~~~

The factor is invertible by squarefreeness. The sum is a positive integer at most $`A(\ln q)/50<q`$ for large $D$ by the prime number theorem. Thus $q\nmid e$. We have shown

~~~math
               e\ge Q>D,\qquad
               \gcd(e,v)\le
                   \mathop{\rm lcm}(1,\ldots,\lfloor(\ln Q)/50\rfloor)
                         \le Q^{1/25}.                               \tag{5}
~~~

This uses positivity of the subset coefficients. No claim for arbitrary signed products is needed.

## Moving the product tests to prime fields

Let $`D_+=\lceil s^{-3}\rceil`$ and take labels for $`N_{D_+}^*(T_-)`$ at $`T_-=a_-(s)\kappa(s)n`$, where $`a_-(s)\to1`$ is chosen as in the [transfer for the two counts](oscillations-in-the-number-of-dissociated-reciprocals.md#transfer-to-the-prime-field). In particular $`D_\beta(\theta)\le s`$ for all $`0<\theta\le T_-/n`$. For a product supported on at least two labels, (4) and (5) give, for every root $w$ of $w^v=\beta^e$,

~~~math
                  H(w)\gg s Q^{2/5}\ge s D_+^{2/5}\to\infty
                                                       \quad(s\downarrow0).
~~~

At fixed $s$ take any fixed $`\epsilon>0`$. By [the splitting field argument](a-slow-product-in-every-large-list-of-roots-at-one-base.md#accounting-for-prime-divisors-of-the-group-order), at $`\gg_{s,\epsilon}2^n/n`$ primes we can retain a fraction at least $1-\epsilon$ of the labels and solve $`x_h^h=\bar\beta`$ simultaneously. Here one chooses the two fixed cutoffs large enough to make the average omitted fraction below $\epsilon/2$. The base has order at least $n$, the row test holds by reduction, and the subset products are distinct outside the negligible exceptional set in that argument.

We now exclude further primes, simultaneously for every subset of at least two labels before omissions. Its product $z$ when available satisfies $z^v=\bar\beta^e$. Write $`c_s=a_-(s)\kappa(s)`$, which tends to zero with $s$. By the prime number theorem and the [upper bound on dissociated lists](the-iterated-logarithm-count-at-fixed-exponent-bounds.md#dissociated-rational-numbers),

~~~math
            \ln v\le (c_s+o(1))n,\qquad e\le nv,\qquad
                  \#\{\text{subsets}\}=\exp(o(n)).
~~~

First, $z$ has order at least $n$ outside $`\exp((c_s+o(1))n)`$ primes. Indeed a smaller order $j$ forces $\bar\beta^{ej}=1$, and the corresponding nonzero integer norm of $\beta^{ej}-1$ has log modulus $`O_\beta(1+ej)`$.

Next choose a sufficiently small absolute $`\tau_0`$ for the [two-stride lift and polynomial count](the-buchstab-factor-in-counting-slow-multipliers.md#one-line-at-a-prime). If $`S_n(z)\le\tau_0 n`$, the lift supplies a unit $w$ of degree at most $n$ and $`H(w)\le\tau_0`$ reducing to $z$. We choose the conjugate at the same place as the reduction of $\beta$. The number of possible $w$ including conjugates is $\exp(o(n))$. By (4)–(5) the difference $w^v-\beta^e$ is nonzero. Its integer norm from $\mathbb Q(w,\beta)$ has log modulus $`O_\beta(n(1+v+e))`$, since every conjugate of $w$ has modulus at most $`\exp(\tau_0)`$. Excluding all prime divisors of these norms costs at most $`\exp((c_s+o(1))n)`$ primes. This is $o(2^n/n)$ at each fixed sufficiently small $s$. Thus every available subset product passes the test at $`\tau_0`$.

### The two bounds for the counts

For the upper side put $`D_-=\lfloor 1/(9\sqrt s)\rfloor`$. Whenever two labels have a ratio $a/b$ with $`1\le a,b\le D_-`$, the [short progression estimate (9)](a-slow-product-in-every-large-list-of-roots-at-one-base.md#recovering-the-small-quotients-from-products) gives $`S_n(x_i x_j)\le9D_-sn\le\sqrt s\,n`$. This also covers equal labels. In that estimate the required row count is at most $`D_-`$ times the larger label and hence at most $n$ for large $n$, by the [largest label estimate](oscillations-in-the-number-of-dissociated-reciprocals.md#transfer-to-the-prime-field) and $\kappa(s)=o(\sqrt s)$.

Combining with the [finite group count](oscillations-in-the-number-of-dissociated-reciprocals.md#transfer-to-the-prime-field) gives, for large $n$ and $`T_+=a_+(s)\kappa(s)n`$ with $`a_+(s)\to1`$,

~~~math
    (1-\epsilon)N_{D_+}^*(T_-)
       \le A_n(s,\tau_0)\le R_n(s,\tau)\le P_n(s,\sqrt s)
                    \le H_{D_-}(T_+)+O(T_+/\ln T_+).                \tag{6}
~~~

Both $`\ln_2 D_\pm=B_s+O(1)`$. The derivative bound $U'(x)\le2U(x)/x$ almost everywhere for $`x>1`$ shows that either shift gives the same equivalents in (2). Indeed $`M_*(cn)\sim c M_*(n)`$ for fixed $`c>0`$, and a nondecreasing count takes the same normalized limiting extrema on the grid $cn$ as on all real arguments, by squeezing between successive grid points. Apply the integer equivalents on both sides of (6) and send $\epsilon$ to zero. This proves (2).

## The Abel criterion

For either test use the ratio

~~~math
      \mathcal R(r,s)=\frac{\displaystyle\sum_{n\ge2} R_n(s,\sqrt s)\,r^n}
           {\displaystyle 1+\sum_{n\ge2} I_n^0(s)\,r^n},
                   \qquad 0\lt r<1 .                                   \tag{7}
~~~

Under positivity down to zero, for every sufficiently late level (1) we have

~~~math
      \liminf_{r\uparrow1}\mathcal R(r,s)\ll\frac1{U(B_s)},\qquad
      \limsup_{r\uparrow1}\mathcal R(r,s)\gg\frac1{U(\ln B_s)} .
~~~

Indeed set $r=\exp(-1/N)$ and divide both sums by $`N M_*(N)`$. By [Abel averaging (10)](oscillations-in-the-number-of-dissociated-reciprocals.md#a-ratio-of-two-ordinary-generating-functions) applied to the two sides of (6) the normalized numerator has the same limiting extrema as in (2), up to relative errors tending to zero with $s$. The normalized denominator stays between absolute positive multiples of $\kappa(s)$ by the [unrestricted bounds (3)](a-slow-product-in-every-large-list-of-roots-at-one-base.md#two-counts-at-one-multiplier). The ratio of the two comparison scales is $`B_s`$, so (7) cannot converge at these levels.

Consequently uniform exponential binary growth is equivalent to existence of the limit of (7) for **every sufficiently small fixed** $`s>0`$. Indeed if the ranks vanish at some positive level, both series terminate at all sufficiently small levels by the [lift argument](oscillations-in-the-number-of-dissociated-reciprocals.md#a-ratio-of-two-ordinary-generating-functions). Conversely, under failure there are arbitrarily small levels satisfying (1). The missing implication for an unconditional gap is convergence throughout such an interval of levels.
