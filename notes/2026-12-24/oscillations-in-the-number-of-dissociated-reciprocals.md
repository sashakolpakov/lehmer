# Oscillations in the number of dissociated reciprocals

## An integer problem and a prime field consequence

Fix a sufficiently large integer $D$. Let $`H_D(T)`$ be the largest size of a set of integers $1\le h\le T$ satisfying two conditions.

* All subset sums of their reciprocals are distinct.
* No two different members have ratio $a/b$ with $1\le a,b\le D$ integers.

Let $`N_D(T)`$ be the maximum under the first condition when every member is squarefree, every prime factor exceeds $D$, and in each member the successive prime factors grow at least by squaring. Allow one as a member. Then $`N_D(T)\le H_D(T)`$, since in any nontrivial ratio a prime exceeding $D$ survives cancellation.

Use the natural logarithm iterated $j$ times, denoted by $`\ln_j`$, and define at large arguments

~~~math
   U(x)=\begin{cases}
       1,&x\le1,\\ xU(\ln x),&x>1,
    \end{cases}
    \qquad M_*(T)=\frac T{\ln T}U(\ln_3 T),\qquad b=\ln_2 D .
~~~

**Theorem.** For either $`F=H_D`$ or $`F=N_D`$, taking the limits in $T$ first and then letting $D\to\infty$,

~~~math
 \boxed{\begin{aligned}
     \liminf_{T\to\infty} \frac{F(T)}{M_*(T)}&=\frac{1+o(1)}{U(b)},
     \\ \limsup_{T\to\infty} \frac{F(T)}{M_*(T)}&=\frac{1+o(1)}{U(\ln b)} .
 \end{aligned}}                                                       \tag{1}
~~~

The ratio of the upper limit to the lower one is asymptotic to $b=\ln\ln D$. Thus **neither normalized count converges** for any sufficiently large fixed $D$.

For the prime field version use the [common-base product test (1)](a-slow-product-in-every-large-list-of-roots-at-one-base.md#two-counts-at-one-multiplier). For each $n$-bit prime take any $`b_0`$ of order at least $n$ and a list of $`x_i`$ with $`x_i^{h_i}=b_0`$ for distinct integer labels $`1\le h_i\le n`$. Test the binary row budget from (1) there at each label, and require the products over all subsets of the list to be distinct. Impose also the second condition above on the ratios of labels. Let $`I^D_n(s)`$ be the $\lceil2^n/n^2\rceil$-th largest maximum size, padding by zeros.

**Corollary.** For every sufficiently small fixed $s>0$, with the [single-unit count](the-exact-rank-at-a-common-base-for-slow-binary-generators.md#an-experiment-at-the-original-bit-length) $\kappa(s)$, we have

~~~math
 \boxed{\begin{aligned}
       \liminf_{n\to\infty}\frac{I^D_n(s)}{M_*(n)}
                    &\asymp\frac{\kappa(s)}{U(b)},
       \\ \limsup_{n\to\infty}\frac{I^D_n(s)}{M_*(n)}
                    &\asymp\frac{\kappa(s)}{U(\ln b)} .
 \end{aligned}}                                                       \tag{2}
~~~

The constants are absolute. On positive levels, in the joint limit $D\to\infty$, $s\downarrow0$ after the limits in $n$, both comparisons have ratio tending to one. Fixing any sufficiently large $D$ once and for all, **convergence at any one sufficiently small fixed $s>0$ is equivalent to $\kappa(s)=0$**. The existence of such a level is equivalent to uniform exponential binary growth. Thus convergence alone would suffice, with no prescribed value or rate. The same conclusion holds for the [ratio of two ordinary generating functions](#a-ratio-of-two-ordinary-generating-functions), which needs neither a prescribed limit nor an explicit normalization. We do not prove convergence at a positive threshold.

## An integral recursion with bounded error

Use $F$ for either $`H_D`$ or $`N_D`$. For $T\ge D^2$ and $D$ sufficiently large,

~~~math
 \sum_{8T/\ln T\lt q\le T} F(T/q)
       \le F(T)
       \le C T/\ln T+\sum_{T/\ln T\lt q\le T}F(T/q),                    \tag{3}
~~~

summing over primes. The upper argument actually holds for all sufficiently large $T$ independently of $D$. The labels supported on primes at most $T/\ln T$ have common denominator with logarithm $O(T/\ln T)$ by summing over prime powers. Hence their count is $O(T/\ln T)$ by the distinct subset sums, as in the [rational count (5)](the-iterated-logarithm-count-at-fixed-exponent-bounds.md#dissociated-rational-numbers). Every other label has a unique larger prime divisor $q$. Dividing all labels in that group by $q$ preserves the conditions.

For the lower bound multiply an optimal set at each $T/q$ by $q$ and take the union. Each $q>D$ and $q>(T/q)^2$, so the restrictions for $`N_D`$ hold, and across groups a large prime survives in both sides of the reduced ratio. To check dissociation, consider a nonempty signed sum and a participating group. Write $u=T/q$ and $A=\mathop{\rm lcm}(1,\ldots,\lfloor u\rfloor)$. Within this group the signed sum is $a/(qA)$, with $a\ne0$ by dissociation and $`|a|\le u A<q`$ for large $T$ since $`u<(\ln T)/8`$. Here the prime number theorem gives $\ln A\le2u+O(1)$. No other group has denominator divisible by $q$. Thus the sum is nonzero.

Both functions are nondecreasing and at most $T$. For $c=1$ or $1/8$, partial summation gives

~~~math
   \frac{\ln T}{T}\sum_{T/(c\ln T)\lt q\le T} F(T/q)
             =\int_1^{\ln T} \frac{F(u)}{u^2}\,du+O(1).              \tag{4}
~~~

Indeed the [classical prime number theorem with remainder](https://arxiv.org/pdf/1805.08873#page=9) gives $`\pi(x)-\mathop{\mathrm{Li}}(x)=O(x/\ln^4 x)`$. The monotone weight has supremum at most $\ln T$, so the error after normalization is $O(1/\ln^2 T)$. Substitution $u=T/x$ in the integral gives the factor $`\ln T/\ln(T/u)=1+O(\ln_2 T/\ln T)`$, costing $o(1)$ as $F(u)\le u$. Extending the integral from $(\ln T)/8$ to $\ln T$ costs at most $\ln8$. All error bounds are independent of $D$.

Write $T(y)=\exp(\exp(\exp y))$ and set

~~~math
                     f(y)=\frac{\ln T(y)}{T(y)}F(T(y)).
~~~

By the [unconditional rational bound](the-iterated-logarithm-count-at-fixed-exponent-bounds.md#dissociated-rational-numbers), $0\le f(y)\ll U(y)$ on $y\ge1$, with an absolute constant. Using $`v=\ln_2 u`$ in (4) and absorbing the fixed initial interval gives

~~~math
                 f(y)=\int_1^y f(\ln v)\,dv+O(1)
                         \qquad(T(y)\ge D^2,\ y\ge1).               \tag{5}
~~~

The upper inequality holds without the $D^2$ requirement. Values of $f$ on $[0,1]$ are absolutely bounded.

## Propagating a difference through every iteration

We claim uniformly for $x\ge b$,

~~~math
     \left|\frac{f(e^x)}{U(e^x)}-\frac{f(x)}{U(x)}\right|\ll 1/x .
                                                                         \tag{6}
~~~

For sufficiently large $D$ we have $T(b/2)>D^2$ since $\ln T(b/2)=\exp(\sqrt{\ln D})$. For $x/2\le z\le x$, subtract (5) at $z$ from its value at $x$. This gives

~~~math
                    |f(x)-f(z)|\ll1+(x-z)U(\ln x).
~~~

Evaluate (5) at $e^x$ and divide by $e^x$. The contribution from $1\le v\le e^{x/2}$ is $O(e^{-x/2}U(x))$. For the rest apply the last difference estimate with $z=\ln v$, using $`e^{-x}\int_1^{e^x}(x-\ln v)\,dv\le1`$. Therefore $e^{-x}f(e^x)=f(x)+O(U(\ln x))$. Divide by $U(x)=x U(\ln x)$ to prove (6).

Starting at any $`x_0\ge b`$, take $`x_{j+1}=e^{x_j}`$. The total error in (6) over arbitrarily many iterations is $`O(1/x_0)`$. In particular $`f(x_j)/U(x_j)`$ has a limit within $`O(1/x_0)`$ of $`f(x_0)/U(x_0)`$.

### The count before the next iteration

For $T\le D$ we have $F(T)=1$. For $T\ge D$,

~~~math
    \pi(T)-\pi(D)\le F(T)\le
            \pi(T)+O(T/D+\sqrt T\ln T+\ln T).                         \tag{7}
~~~

For the upper bound assign each label with a prime divisor above $T/D$ to one such prime. Each prime occurs at most once in this assignment since the quotients would both be at most $D$. The other labels contribute the error term by the least common multiple argument. For the lower bound use all primes in $(D,T]$, which have dissociated reciprocals by clearing denominators and reducing modulo any participating prime.

Now apply (3)–(4) at $T=T(y)$. In the integral through $\ln T(y)$ the part below $D$ is bounded. The integral of $\pi(u)/u^2$ from $D$ to $\ln T(y)$ is $y-b+O(1)$ by the prime number theorem with remainder. The integrated lower error is at most $\pi(D)/D$. The upper error integrates to $`O(1+\ln_2 T(y)/D)`$, which is $O(1)$ for $y\le e^b$. Hence

~~~math
             f(y)=y-b+O(1)\quad (b\le y\le e^b),\qquad
             f(y)\ge y-b-O(1)\quad (y\ge b).                         \tag{8}
~~~

### The upper limit

Every sufficiently large argument comes from iterating exponentials starting in $[b,e^b]$. On this interval (8) gives $f(y)/U(y)\le(1+o(1))/U(\ln b)$. The error $O(1/b)$ over all iterations is negligible because $U(v)\ll v^2$ for $v\ge1$. Starting at $y=b\ln b$, the lower estimate in (8) gives the matching lower bound, since $U(\ln(b\ln b))\sim U(\ln b)$. This uses the [derivative bound](the-iterated-logarithm-count-at-fixed-exponent-bounds.md#a-comparison-for-the-recursion) $U'(x)\le2U(x)/x$ almost everywhere for $x>1$. This proves the second line of (1).

### The lower limit

At $y=e^b$ we have $f(y)/U(y)\sim1/U(b)$ by (8). Starting there, the total iteration error is $O(e^{-b})$, giving the required upper bound for the lower limit.

For the reverse bound take the starting point $x\in[b,e^b]$.

* If $x\le b+\sqrt b$, start measuring at the first iterate. The lower bound of (8) gives $f(e^x)/U(e^x)\ge(1-o(1))/U(x)=(1-o(1))/U(b)$ and the subsequent error is $O(e^{-x})$.
* For $b+\sqrt b\le x\le b^2$, (8) gives $f(x)/U(x)\gg 1/(\sqrt b(\ln b)^2)$ since $U(\ln x)\ll(\ln b)^2$. This dominates both $1/U(b)$ and the $O(1/x)$ error.
* For $b^2\le x\le e^b$ we have $f(x)/U(x)\ge(1-o(1))/U(\ln x)\ge(1-o(1))/U(b)$. The error $O(1/b^2)$ is negligible since $U(b)=bU(\ln b)\ll b(\ln b)^2$.

This proves the first line of (1). The arguments through real $T$ give the same subsequences through integers by taking floors, since the counts are unchanged and $`M_*(\lfloor T\rfloor)\sim M_*(T)`$.

## Transfer to the prime field

Fix $s$ with $\kappa(s)>0$. There exist $`a_-(s),a_+(s)>0`$, both tending to one through positive levels as $s\downarrow0$, with these properties.

* Every eligible label is at most $`T_+=a_+(s)\kappa(s)n`$ for large $n$.
* One fixed unit $\beta$ has $`D_\beta(\theta)\le s`$ throughout $`0<\theta\le a_-(s)\kappa(s)`$, in the notation of the common-base proof.

For the first, use the [transfer for large labels](a-slow-product-in-every-large-list-of-roots-at-one-base.md#recovering-the-small-quotients-from-products) with cutoff $\epsilon=\kappa(s)/2$ and the [largest admissible parameter estimate (1)](the-decrease-of-the-inverse-rank-at-adjacent-scales.md#a-bound-for-two-consecutive-decreases) in place of the crude factor two. For the second use [the estimate for smaller row parameters (4)](the-decrease-of-the-inverse-rank-at-adjacent-scales.md#moving-a-single-admissible-row) at the largest admissible point of a maximizing unit, retaining all fractions through $1-o(1)$ as in that proof.

By the [finite group count](a-slow-product-in-every-large-list-of-roots-at-one-base.md#the-finite-group-count) with $`T=T_+`$ we have

~~~math
           I^D_n(s)\le O(T/\ln T)+
                       \sum_{T/\ln T\lt q\le T}H_D(T/q)
                      \le H_D(T)+O(T/\ln T) .
~~~

The last step follows from (3)–(4). The finite group argument uses the row test, box injectivity and the excluded ratios, which are imposed directly here. The discard of primes dividing the group order costs $o(T/\ln T)$ indices at fixed $s$.

For the lower bound take an optimal set for $`N_D(T_-)`$ with $`T_-=a_-(s)\kappa(s)n`$. The labels satisfy exactly the prime factor restrictions needed for the [uniform reduction argument](a-slow-product-in-every-large-list-of-roots-at-one-base.md#accounting-for-prime-divisors-of-the-group-order). Given any fixed $\epsilon>0$ we can retain a fraction $1-\epsilon$ at $`\gg_{s,\epsilon} X/n`$ primes. Indeed choose both cutoffs in that argument large enough in succession to reduce the average omitted fraction below $\epsilon/2$. The field is fixed before letting $n$ grow. All ratios remain admissible and the row and distinctness tests hold. Thus $`I^D_n(s)\ge (1-\epsilon) N_D(T_-)`$ for sufficiently large $n$.

Since $`M_*(cn)\sim c M_*(n)`$ for fixed $c>0$, these bounds give (2) by (1) and then $\epsilon\downarrow0$. Both limiting values in (1) are preserved on the grids $`T_\pm`$, as the counts are nondecreasing and the successive grid points have ratio tending to one. When $\kappa(s)=0$ both upper bounds are already zero by the unrestricted common-base count.

This proves a failure of convergence for the integer counts unconditionally. For the prime field counts the conclusion depends on positivity of the single-unit length. No oscillation assertion is made here without the fixed ratio restriction.

## A ratio of two ordinary generating functions

There is a version of the criterion in which the iterated logarithms do not occur in the test at all. Use the unrestricted common-base count $`I_n^0(s)`$ and set, for $`0<r<1`$,

~~~math
         R_D(r,s)=
          \frac{\sum_{n\ge2} I_n^D(s) r^n}
               {1+\sum_{n\ge2} I_n^0(s) r^n}.
~~~

Both series converge, since distinct subset products give list size at most $n$. For every sufficiently large fixed integer $D$ and every sufficiently small fixed $s>0$,

~~~math
       \boxed{\displaystyle
          \lim_{r\uparrow1}R_D(r,s)\ \text{exists}
                          \quad\Longleftrightarrow\quad
                        \kappa(s)=0 .}                               \tag{9}
~~~

If $\kappa(s)=0$, no nontorsion unit has log measure strictly less than $s$. The [two-stride lift (1)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) would give such a unit at every sufficiently large eligible prime with $`S_n(x)\le sn`$, since the measured excess is strictly positive. Hence both series terminate.

Suppose $\kappa(s)>0$. Put $r=e^{-1/N}$ and use a common normalizing factor $`N M_*(N)`$. For each of the two integer counts $F$ and any fixed $c>0$,

~~~math
          \frac{\sum_{n\ge2} F(cn)e^{-n/N}}{N M_*(N)}
                     = c\,\frac{F(N)}{M_*(N)}+o(1),                  \tag{10}
~~~

where $F$ is zero below one. Indeed (3)–(4) show that replacing $N$ by $xN$ in $F(N)\ln N/N$ changes its value by $O(1)$ uniformly for $x$ in a fixed compact subinterval of $(0,\infty)$. The change of upper endpoint in (4) costs $O(1/\ln N)$ since $F(u)\le u$. Divide by $`U(\ln_3 N)\to\infty`$. On each such compact range of $n/N$ the sum in (10) now follows from Riemann sums for $x e^{-x}$, whose integral over the positive axis is one.

For the tails use $`F(T)\ll M_*(T)`$ for large $T$. By the derivative bounds on $U$, eventually $`1/2\le d\ln M_*(T)/d\ln T\le2`$ almost everywhere. Thus $`M_*(xN)/M_*(N)\le\max(x^{1/2},x^2)`$ when both arguments are large. These bounds give uniformly negligible tails after multiplication by the exponential and summation, and bounded initial terms have vanishing contribution. The same argument gives $`\sum_{n\ge n_0}M_*(n)e^{-n/N}\sim N M_*(N)`$ for a fixed large $`n_0`$.

Apply (10) to the upper and lower comparisons in the transfer proof. The additive $O(T/\ln T)$ is negligible after summing, since it is $`o(M_*(T))`$. By [the unrestricted bounds (3)](a-slow-product-in-every-large-list-of-roots-at-one-base.md#two-counts-at-one-multiplier) the normalized denominator is between absolute positive multiples of $\kappa(s)$ for large $N$. Taking the two sequences from (1) therefore gives

~~~math
              \liminf_{r\uparrow1} R_D(r,s)\ll\frac1{U(b)},\qquad
              \limsup_{r\uparrow1} R_D(r,s)\gg\frac1{U(\ln b)} .
~~~

The constants are absolute. This proves (9) since $U(b)/U(\ln b)=b$. Thus even after Abel averaging, convergence of a ratio of two prime-field counts at one small threshold would suffice. The missing step is to prove that convergence for some positive threshold.
