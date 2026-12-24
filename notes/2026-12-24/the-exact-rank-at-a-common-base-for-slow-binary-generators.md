# The exact rank at a common base for slow binary generators

## An experiment at the original bit length

For an $n$-bit prime $p$ set $`S_m(x)=\ln|\sum_{i=0}^{m-1}\{0,x^i\}|`$. Fix a sufficiently small constant $s>0$. Choose one $b$ of order at least $n$ and a list of distinct primes $`q_i\le n`$ with $`x_i^{q_i}=b`$. Require for every $i$ that

~~~math
       S_n(x_i)\le ns,\qquad
       S_{\lfloor n/q_i\rfloor}(b)<\lfloor n/q_i\rfloor\ln2 .        \tag{1}
~~~

Thus the complete row at $b$ already has a collision. Let $`K_p(s)`$ be the largest possible number of primes on this list, or zero for the empty list. We can optionally impose all the [mixed product conditions (1)](slow-generators-with-fast-products-throughout-a-multiplicative-box.md#a-rank-test-on-a-single-prime-cycle), requiring $`S_n(\prod_i x_i^{c_i})\ge(\ln2-s)n`$ and binary injectivity through width $\lfloor n(\ln2-s)/\ln3\rfloor$ when $`|c_i|\le\lfloor\sqrt n\rfloor`$ and at least two integer exponents are nonzero.

Let $`K_n^{\rm ord}(s)`$ be the $\lceil 2^n/n^2\rceil$-th largest $`K_p(s)`$ among the primes of this bit length, padding with zeros if necessary.

**Theorem.** With or without the mixed product conditions the following limit exists and has the same value.

~~~math
        \boxed{\displaystyle
            \lim_{n\to\infty}\frac{\ln n}{n} K_n^{\rm ord}(s)
               =\kappa(s)
               =\max_\alpha\left|\{\theta\in(0,1]:
                              D_\alpha(\theta)\le s\}\right| .}       \tag{2}
~~~

Here the maximum runs over nontorsion algebraic units and the bars on the right mean Lebesgue measure. Use $`S_m`$ also at a unit in characteristic zero. With $m=\lfloor1/\theta\rfloor$ put

~~~math
       D_\alpha(\theta)=
       ((m+1)\theta-1)S_m(\alpha)
              +(1-m\theta)S_{m+1}(\alpha) .                          \tag{3}
~~~

The limit is positive precisely when some such unit has log Mahler measure **strictly less** than $s$. As $s\downarrow0$ we have unconditionally

~~~math
 \boxed{\displaystyle
        \kappa(s)\le
         \exp\left[-\left(12^{-1/3}-o(1)\right)
                      s^{-1/3}\ln(1/s)\right].}                     \tag{4}
~~~

The open question is whether $\kappa$ vanishes at any positive argument. This would give uniform exponential growth at all eligible multipliers by the [two-stride lift](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients).

## Controlling the right side

Write $d=\deg\alpha$, $H=\ln M(\alpha)$. If $`D_\alpha(\theta)\le s`$, then since $`S_{m+1}\ge S_m`$ we have $`S_m/m\le s/(m\theta)\le2s`$. Thus there is a binary collision, so $m>d$. By the [volume bound and converse](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain), for sufficiently small $s$ we have $`H<1/50`$ and $`S_j\ge jH`$ at every $j$. The [overlap argument (3)–(4)](the-delay-from-restricting-a-coset-collision-to-binary-words.md#upper-bound-by-splitting-the-overlap) gives $`S_j\ge jH+d(\ln(3/2)-H)`$ for $j\ge d$. Substitute in (3) to obtain

~~~math
                   s\ge H+0.38d\theta .                            \tag{5}
~~~

Conversely for any fixed $\alpha$ the embedding box estimate $`S_j\le jH+d\ln(8j)`$ shows $`\limsup_{\theta\downarrow0} D_\alpha(\theta)\le H`$. Hence $`H<s`$ gives an interval of positive length. If the supremum in (2) is positive it is attained, since (5) bounds the degrees of all candidates coming within a factor two of it, and only finitely many polynomials have bounded degree and bounded measure.

For small $s$ any unit with $`H<s`$ must have $d\to\infty$. The [degree estimate (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) yields

~~~math
      \ln d\ge((9/4)^{1/3}-o(1))s^{-1/3}\ln\ln d .
~~~

First $\ln\ln d\ge\tfrac13\ln(1/s)+O(1)$, then substitution and (5) give (4). In particular all admissible $\theta$ are at most $s/100$ for sufficiently small $s$.

A finite truncation has an absolute error bound. On restricting (2) to $\theta\ge\epsilon>0$ the loss is at most $\epsilon$. Every candidate comes from factoring a signed word of length at most $\lfloor1/\epsilon\rfloor$, since $`S_m<m\ln2`$. On each of the finitely many pieces, (3) is affine. This gives finite bounds to arbitrary additive accuracy, as explained in the final section. A zero lower bound at a fixed cutoff does not decide vanishing of the limit.

## Transferring short rows and long readings

Fix $`0<\epsilon<s/100`$ and first consider $q\ge\epsilon n$. Set $X=2^n$. All bases giving even one such row collision in (1) are reductions of members of a **fixed finite list** of nontorsion units. Indeed use all nonzero signed words of length at most $\lfloor1/\epsilon\rfloor$, removing zero roots. The endpoints after a shift are units, and cyclotomic factors give bounded orders. For large $p$ each $b$ corresponds to just one irreducible polynomial in the list, since resultants between different factors are fixed nonzero integers. All row partitions through length $\lfloor 1/\epsilon\rfloor+1$ lift exactly by the same argument, and the polynomial discriminants are prime to $p$.

For each unit $\alpha$ in the list with polynomial $P$, the substitution $P(T^q)$ is irreducible for all sufficiently large primes $q$. Otherwise $\alpha$ would have a $q$-th root in $\mathbb Q(\alpha)$ by the prime step norm argument. This gives a nontorsion unit of bounded degree with log measure at most $H/q$, impossible for large $q$. By the basis over $\mathbb Q(\alpha)$ the binary log count in characteristic zero at this radical is exactly $`nD_\alpha(q/n)`$. Indeed the row lengths are $m$ and $m+1$ with multiplicities $(m+1)q-n$ and $n-mq$. Reduction at any $x$ with $x^q=b$ never increases the count.

We also need the reverse comparison up to a small tolerance. For a fixed polynomial $P(T^q)$ choose one representative among the binary words for each distinct native reading of length $n$. Write $N$ for their number. For every two different representatives their difference has nonzero resultant of log modulus at most $nH+qd\ln n$. At most $`O_\epsilon(\ln n)`$ primes in the interval can give any collision of this pair at any reduced root. For two independent uniform representatives, the sum over primes of the probability of a collision of **distinct** representatives at any root is therefore $`O_\epsilon(\ln n)`$.

If at some root $`S_n(x)\le ns`$ but $\ln N>n(s+\xi)$ for a fixed $\xi>0$, this probability at that prime is at least $e^{-ns}-1/N\ge e^{-ns}/2$ for large $n$, by Cauchy–Schwarz. The union over all $q\le n$ and the fixed list costs $`O_\epsilon(n\ln n\,e^{ns})=o(X/n^2)`$ primes. At every remaining prime all the large $q$ at one $b$ therefore satisfy $`D_\alpha(q/n)\le s+\xi`$ with the same $\alpha$.

By the prime number theorem the number of such primes $q$ divided by $n/\ln n$ has upper limit at most the length of this sublevel set on $[\epsilon,1]$, since it is a finite union of intervals and points. Take the maximum over the finite list, allowing also zero. All $`q<\epsilon n`$ contribute at most $\epsilon+o(1)$ after normalization. Sending $\xi\downarrow0$ preserves the non-strict sublevel set by continuity from above, even on flat pieces of (3). Letting $\epsilon\downarrow0$ proves the upper bound in (2).

## Realizing a whole sublevel set at once

Fix a unit $\alpha$ with a positive length in (2). At $`\gg_\alpha X/n`$ primes it reduces to $b$ of order at least $\sqrt X/n^2$ by the [degree-one prime estimate](slow-generators-with-fast-products-throughout-a-multiplicative-box.md#choosing-the-generators). Take **all** primes $q$ with $q/n\ge\epsilon$ and $`D_\alpha(q/n)\le s`$. Omit those dividing $p-1$. Outside $o(X/n)$ primes the omissions cost $o(n/\ln n)$ terms by the [same divisor count](slow-generators-with-fast-products-throughout-a-multiplicative-box.md#choosing-the-generators), using the lower endpoint $\epsilon n$ and at most $O(n/\ln n)$ available primes. Every remaining $q$ gives a unique $x$ with $x^q=b$ satisfying both inequalities of (1) by reduction, including at equality $`D_\alpha(q/n)=s`$.

To include the optional product conditions, use the [mixed resultant argument](slow-generators-with-fast-products-throughout-a-multiplicative-box.md#the-denominators-of-the-mixed-products). All primes in use are in $[\epsilon n,sn/100]$ by (5) and the degree argument for (4). For every such $q$ the fixed $\alpha$ has no $q$-th root in its own field eventually, which is all the norm argument requires. A product involving at least two positions has reduced denominator $v\ge\epsilon^2 n^2>n$. By the prime number theorem

~~~math
         \ln v\le(s/100+o(1))n,\qquad
         \ln\#\{\text{coefficient lists}\}\le(s/200+o(1))n .
~~~

Thus a fixed nonzero signed difference of width $n$ can vanish at some mixed product on at most $\exp(sn/20)$ primes eventually. The [prefix exclusion and collision averaging](slow-generators-with-fast-products-throughout-a-multiplicative-box.md#all-mixed-products-simultaneously) now apply with error parameter $sn/2$ in the exponents. They exclude $o(X/n)$ primes and give both required conclusions for all the mixed products.

The normalized number of retained $q$ tends to the length at $\alpha$ on $[\epsilon,1]$ by the prime number theorem. There are more than $\lceil X/n^2\rceil$ available primes. Sending $\epsilon$ to zero and maximizing proves (2).

## Comparison with the degree and measure

The row length in (3) also gives two-sided estimates for the limit. For small $s>0$ we have

~~~math
 \boxed{\displaystyle
    \sup_{H\lt s}\frac{s-H}{d\ln(8d/(s-H))}
        \ll \kappa(s)
        \ll \frac{s^{1/3}}{\ln(1/s)}
                      \sup_{H\lt s}\frac{s-H}{d}.}                     \tag{6}
~~~

Use $d=\deg\alpha$, $H=\ln M(\alpha)$, and zero for an empty supremum. The right supremum is half the [prime-order component limit](what-prime-order-cosets-detect-in-the-inverse-moments.md#the-prime-order-limit). Thus (6) compares a count of distinct prime root degrees with a count of exceptions inside one coset.

For the lower side the embedding bound in (3) gives $`D_\alpha(\theta)\le H+d\theta\ln(16/\theta)`$. For every $`0<\theta\le c(s-H)/(d\ln(8d/(s-H)))`$ this is at most $s$ with a sufficiently small absolute $c$, since $\theta\ln(16/\theta)$ increases up to one.

For the upper side take $`D_\alpha(\theta)\le s`$. At both $j=m$ and $j=m+1$ the binary rate $`\sigma_j=S_j(\alpha)/j`$ is at most $4s$. This follows from $`S_m/m\le2s`$ and $`S_{m+1}\le S_m+\ln2\le2S_m`$. We claim

~~~math
                  S_j(\alpha)-jH\gg d\,s^{-1/3}\ln(1/s).
~~~

Apply the [two-stride degree bound (1)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) at a sufficiently large prime where $\alpha$ has a reduction into the prime field. We may take this prime arbitrarily large for the fixed unit and width. Indeed for a finite list of primes of product $B$ the polynomial $P$ has $P(lB)\equiv\pm1\bmod B$ and $`|P(lB)|>1`$ for large $l$, giving a new prime divisor. Avoiding finitely many nonzero norms ensures the order is at least $j$ and all the binary equalities through width $j$ lift exactly.

The marked factor in the two-stride bound must be $P$. For this fixed $j$ there are only finitely many possible monic marked factors of degree $\le j$ and measure at most $e$ by the bounds there. We can exclude the nonzero resultants with $P$ of all other such factors before choosing the prime. The full polynomial in that bound has log measure at least $H$, proving the claim. Inserting the two estimates into (3) yields $`D_\alpha(\theta)\ge H+c'\theta d\,s^{-1/3}\ln(1/s)`$. The upper bound of (6) follows.

## Regularity of the limiting count

The function $\kappa$ is continuous on the small positive interval of the theorem. Wherever it is positive it is strictly increasing and locally piecewise affine, with finitely many pieces in a neighborhood of each point. Thus a different sufficient condition for uniform growth is **differentiability everywhere on some interval $`(0,s_0)`$**. Differentiability almost everywhere already follows from the formula and does not give that conclusion.

Indeed write $`Y_m=e^{S_m(\alpha)}`$. A constant piece of (3) would give $`Y_m^{m+1}=Y_{m+1}^m`$. By prime factorization $`Y_m=a^m`$, $`Y_{m+1}=a^{m+1}`$ for an integer $a$. Since $`1<Y_m\le2^m`$, necessarily $a=2$, and the constant is $\ln2$. All pieces relevant at small levels therefore have nonzero slope. On restricting to $\theta\ge\epsilon$ each sublevel length is a continuous piecewise affine function of $s$, calculated by clipping the inverse affine functions to their intervals. A finite maximum has the same properties. The uniform error at most $\epsilon$ proves continuity of $\kappa$. In particular computable levels permit arbitrary additive accuracy without having to decide equality to an endpoint.

If $`\kappa(s_*)>0`$, continuity and (5) reduce the local maximum to a fixed finite collection of units. Those with $`H\ge s_*`$ can be left out in a small neighborhood, since each one's sublevel length is zero at $`s_*`$ and continuous. For the others $`H<s_*`$, and a fixed initial interval next to $\theta=0$ is entirely included by the embedding estimate, uniformly near $`s_*`$. There are then only finitely many affine pieces to examine. The limit also increases strictly wherever positive. For a maximizing unit at the smaller level, $D_\alpha$ is continuous from its limit $H$ at zero to $\ln2$ at one. The preimage of the open interval between the two levels therefore has positive length.

Under failure $\kappa(s)>0$ at every small positive $s$. If differentiable everywhere there, all consecutive affine pieces would have equal slope and $\kappa$ would be affine throughout. By (4) it is $o(s)$ at zero, which rules out a positive affine function. The existence of an interval without corners remains open.
