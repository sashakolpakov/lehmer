# The convex entropy rank of connected lists

## Changing the individual test

For a multiplier $x$ in a prime field or a nontorsion algebraic unit, put

~~~math
   h_j(x)=\mathsf H\left(\sum_{i=0}^{j-1}B_i x^i\right),
   \qquad
   S_j(x)=\ln\left|\sum_{i=0}^{j-1}\{0,x^i\}\right|,
~~~

with independent fair bits and entropy in nats. In the [connected list experiment](the-buchstab-factor-in-counting-slow-multipliers.md#a-test-with-only-two-indices), change the requirement on each separate generator to $`h_n(x_i)\le ns`$. Keep all order, connectivity and mixed product tests unchanged. In particular the mixed products are still tested using ordinary support.

For $`0<\theta\le1`$ put $m=\lfloor1/\theta\rfloor$ and take

~~~math
  D_\alpha(\theta)
     =((m+1)\theta-1)h_m(\alpha)+(1-m\theta)h_{m+1}(\alpha),
  \qquad F(\theta)=\min_\alpha D_\alpha(\theta),
~~~

where $\alpha$ runs over nontorsion algebraic units. Define

~~~math
   \lambda_{\rm ent}(s)=\sup\{\theta:F(\theta)\le s\},
~~~

using zero for the empty set.

**Theorem.** For all sufficiently small fixed $s>0$, the [pair and box formulas (2)–(3)](the-buchstab-factor-in-counting-slow-multipliers.md#a-test-with-only-two-indices), the [three and four index formulas](three-and-four-multipliers-at-the-cube-root-cutoff.md#the-change-between-three-and-four-tests) and the [logarithmic range formula (1)](counting-slow-multipliers-at-logarithmic-exponent-bounds.md#a-criterion-with-just-three-exponent-choices) hold with $`\lambda_{\rm ent}(s)`$ replacing $\lambda(s)$. The [fixed exponent bounds](the-iterated-logarithm-count-at-fixed-exponent-bounds.md#the-count-for-both-tests) have the same upper estimate, and the lower estimate holds whenever $`\lambda_{\rm ent}(s)>0`$.

The function $`\lambda_{\rm ent}`$ is convex, continuous and locally piecewise affine wherever positive at small levels. The ordinary and entropy constants satisfy

~~~math
    \boxed{\displaystyle
        \lambda(s)\le\lambda_{\rm ent}(s)
                       \le \kappa((1+o(1))s)
                       \le \lambda((1+o(1))s) .}                     \tag{1}
~~~

Here $\kappa$ is the [ordinary common-base rank](the-exact-rank-at-a-common-base-for-slow-binary-generators.md#an-experiment-at-the-original-bit-length). The error is a change in the level $s$. In the entropy problem even the common-base experiment gives exactly $`\lambda_{\rm ent}`$.

There are two-sided derivative bounds. Put $`\theta=\lambda_{\rm ent}(s)>0`$. Use an active unit $\alpha$ giving the chosen one-sided affine piece, with $d=\deg\alpha$. For either one-sided derivative,

~~~math
     \boxed{\displaystyle
       \frac{1}{d\ln(6/\theta)}
         \le \lambda_{\rm ent}'(s)
         \ll \frac{s^{1/3}}{d\ln(1/s)} .}                            \tag{2}
~~~

The degree in the upper bound may be replaced by the least active degree. At the end we use the lower bound to force changes of algebraic line at degrees nearly as large as $1/\theta$ under failure of uniform growth.

## Concavity and the exact derivative

Write $`h_j=h_j(\alpha)`$ and $`I_j=h_j-h_{j-1}`$, with $`h_0=0`$. The increment is the information about the first bit in the sum. Conditioning on that bit leaves a scaled translate of the previous reading. Appending a new independent summand decreases this information weakly, so the $`I_j`$ are nonincreasing. On the interval $1/(m+1)\le\theta\le1/m$ we have

~~~math
        D_\alpha(\theta)=I_{m+1}+\theta K_m,
                  \qquad K_m=h_m-mI_{m+1}.
~~~

Thus $`K_m\ge0`$ and $`K_m-K_{m-1}=m(I_m-I_{m+1})\ge0`$. A zero slope requires all increments through $m+1$ to equal $\ln2$. Consequently each $`D_\alpha`$ is concave nondecreasing and is strictly increasing below $\ln2$. On any closed interval away from zero only finitely many labeled binary partitions are possible through the required widths. Thus $F$ is a minimum there, concave and piecewise affine, strictly increasing below $\ln2$. Its inverse extended by zero below its limiting value is convex and continuous at small levels.

Every nonempty small sublevel set at a unit is an interval starting at zero with the zero endpoint omitted. Hence even the union over a whole algebraic line contributes at most the largest single-unit length over all units. This proves the identity of the two length formulas. At $`D_\alpha(\theta)\le s`$ we have $`h_m/m\le2s`$. Thus there is a collision at width $m$, so $`d<m`$. These conclusions hold also for either adjacent piece contributing at a knot. By the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md),

~~~math
                    h_m\le S_m\le96 h_m .
~~~

In particular the [ordinary estimate (5)](the-exact-rank-at-a-common-base-for-slow-binary-generators.md#controlling-the-right-side) at level $96s$ gives $`H_\alpha=\ln M(\alpha)\ll s`$ and $\theta\le s/100$ for sufficiently small $s$. On $\theta\ge\epsilon>0$ there are just finitely many eligible units since each is a root of a signed difference of bounded length.

For the derivative, apply the [fourth-root bound (11)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#consequences-at-small-rates) with $b=2s$. The negative log of the largest atom is at most $`h_m`$. At the resulting width $j\le m$, since $`I_{m+1}\le h_m/m\le b`$, we get

~~~math
                 K_m\ge h_j-jI_{m+1}\gg d s^{-1/3}\ln(1/s).
~~~

For the opposite bound split a word of length $2m$ into two blocks $U,V$ with total $U+\alpha^m V$. At fixed total, the possible $V$ have diameter at most $m$ at every embedding. At conjugates of modulus at most one use $V$ itself, and at expanding conjugates divide a difference of $U$ by the $m$-th power. Different $V$ are separated by at least one in the maximum of the real absolute values and complex moduli, by integrality of the nonzero norm. Packing balls of radius $1/2$ therefore gives at most $(2m+1)^d$ choices. Hence

~~~math
       2h_m-h_{2m}\le d\ln(3m),\qquad
       K_m\le h_m-m\lim_{j\to\infty}h_j/j\le d\ln(6m).
~~~

For the last inequality sum the first at $2^k m$ with weights $2^{-k-1}$. Taking reciprocals of the slopes proves (2).

## Passing to connected lists

The sole change to the upper counts is the transfer of the individual bound. At an $n$-bit prime $p$ write $X=2^n$. The binary comparison gives $`S_n(x_i)\le96ns`$, so the [one-line lift](the-buchstab-factor-in-counting-slow-multipliers.md#one-line-at-a-prime) and [native upper count](the-buchstab-factor-in-counting-slow-multipliers.md#the-upper-count) at level $96s$ apply. For fixed sufficiently small $s$ there are $\exp(o(n))$ candidate lifts $z$. Except at $o(X/n^2)$ primes every contributing lift satisfies $`S_n(z)\le97ns`$.

Fix such a candidate and write $`p_i`$ for the positive masses of its different native readings, $1\le i\le Y$ with $Y\le e^{97ns}$. Under any reduction to the prime field the entropy loss equals

~~~math
       \sum_i p_i\ln\left(1+
                 \sum_{j\ne i:\ j\sim i}\frac{p_j}{p_i}\right)
               \le\sum_i\sum_{j\ne i:\ j\sim i}p_j ,
~~~

where $j\sim i$ means that reduction identifies those readings. Each distinct pair can be identified at any reduced root for only $O(\ln n)$ primes, by the same norm bound as in the native upper count. Thus the sum over primes of the **maximum** entropy loss over reductions is $O(Y\ln n)$. Summing over all the candidates and excluding losses above $n\xi$ for fixed $\xi>0$ costs $o(X/n^2)$ more primes, since $`97s<\ln2`$.

In the [field degree decomposition (11)](the-buchstab-factor-in-counting-slow-multipliers.md#why-small-prime-factors-disappear), the row readings are independent and the basis determines them all from the sum. Thus $`h_n(z_i)=nD_{\beta_i}(r_i/n)`$, with the same identity for a retained large prime in the box argument. On $`r_i\ge\epsilon n`$ the preceding transfer gives $`D_{\beta_i}(r_i/n)\le s+\xi`$. This uses exactly the same finite set argument and count of integers, now with one interval. Send $\xi$ and then $\epsilon$ to zero. For the lower bounds one maximizing unit suffices. Grouping the bits modulo each chosen denominator $r$ gives entropy at most $`nD_\alpha(r/n)`$ after reduction because the reduced sum is a function of all the independent row readings. In the fixed exponent construction take its constant $c$ below $`\lambda_{\rm ent}(s)`$ and $s/100$. All other restrictions in the cited proofs concern power relations, orders, injectivity and support at mixed products. They are unchanged.

For the common-base experiment use the same entropy bound for each generator, keeping the complete-row collision. Its [finite-list transfer](the-exact-rank-at-a-common-base-for-slow-binary-generators.md#transferring-short-rows-and-long-readings) for prime denominators $q\ge\epsilon n$ uses a fixed list of base units and their degree-$`q`$ radicals. For these lifts use the same native support exclusion at level $96s$ and the entropy loss bound above. The converse uses the same row grouping, and $`h_m/m\le2s`$ ensures the required collision. This proves the common-base assertion including the optional mixed tests.

## Comparing the levels

The first inequality of (1) follows since entropy is bounded by log support. Take $`\theta=\lambda_{\rm ent}(s)>0`$ and an active $\alpha$. At $m=\lfloor1/\theta\rfloor$ we have $`h_m\le(m+1)s`$, and $m\to\infty$ as $s\downarrow0$. In the native kernel at $\alpha$ take the minimizing gcd $G$ at width $m$ and threshold $\ln\sqrt2$. It is an eligible polynomial of degree at most $m$ in the [comparison of global minima (4)](../2026-12-23/a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#comparing-two-global-minima). Indeed $`S_m/m\le192s`$, so the [gcd estimates (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) apply. Its log measure $`H_G`$ is $O(s)$, and $`0<X_m=S_m-mH_G\ll ms`$. The [entropy estimate (18)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-full-coefficient-for-the-peak-and-shannon-entropy) gives for the log volume $`f_G(m)`$ of its first $m$ shifts

~~~math
        f_G(m)\le h_m+o(X_m)+O(mH_G e^{-c/H_G})\le(1+o(1))ms .
~~~

The comparison of global minima now gives a unit $\beta$ with $`S_m(\beta)/m\le(1+o(1))s`$. To cover the **whole** interval below $1/m$ use the [row bound (4)](the-decrease-of-the-inverse-rank-at-adjacent-scales.md#moving-a-single-admissible-row) there at $\beta$, starting at $1/m$. The ordinary interpolated rates on this interval are at most $(1+o(1))s$. Hence $\kappa((1+o(1))s)\ge1/m\ge\theta$, proving (1).

## The degree on entering a different line

Assume uniform exponential growth fails. Then $F(e^{-t})=s(t)>0$ tends to zero as $t\to\infty$, by (1) and positivity at every fixed $\theta$. Choose one active unit on each successive open affine interval, refining the intervals as needed so the unit and its row length are fixed. These choices are locally finite and can be made using just finitely many candidates on each compact interval. Follow them in order of **increasing** $t$. At an entry time $t$ into a different algebraic line let $`d_0(t)`$ be the degree of the product of the conjugates of the incoming unit whose ratios to it are roots of unity. Align conjugates when comparing lines. This reduced degree is common to all units of the line by the [stabilizer argument (6)](the-buchstab-factor-in-counting-slow-multipliers.md#the-integers-attached-to-the-list).

**Transition bound.** There are infinitely many such entries, and for every choice as above

~~~math
       \boxed{\displaystyle
        \limsup_{t\to\infty\ \mathrm{at\ line\ entries}}
            \frac{d_0(t) t^5 (\ln\ln t)^2}{e^t(\ln t)^2}
                  =\infty .}                                         \tag{3}
~~~

At entries where only a change of the chosen unit is required, its full degree $d(t)$ satisfies

~~~math
       \limsup_{t\to\infty\ \mathrm{at\ unit\ entries}}
            \frac{d(t)t^2\ln t\,(\ln\ln t)^2}{e^t s(t)}
                  =\infty .                                         \tag{4}
~~~

To prove this, on an open piece at time $v$ write $d$ for its unit's degree. The derivative estimate gives

~~~math
    0\le U(v)=-\frac{s'(v)}{s(v)}
       \le\frac{d\,e^{-v}(v+\ln6)}{s(v)},\qquad
       \int^{\infty} U(v)\,dv=\infty .                               \tag{5}
~~~

There is no full substitution in an active unit's minimal polynomial. If it were $`P_0(Z^q)`$ with $q>1$, the first $q$ powers would be a basis over the field of $\beta=\alpha^q$. Splitting positions modulo $q$ gives $`D_\alpha(\theta)=D_\beta(q\theta)`$, including fractional rows by linear interpolation. Here $`q\theta<1`$ since $`q\le d<m`$. Strict increase below $\ln2$ gives a better candidate $\beta$, a contradiction.

Thus the rotation degree $[\mathbb Q^{\rm ab}(\alpha):\mathbb Q^{\rm ab}K]$ in the stabilizer argument is one, where $K$ is the field of the reduced product. Indeed a larger degree would give exactly such a full substitution. Consequently $`d/d_0\le [\mathbb Q(\alpha)\cap\mathbb Q^{\rm ab}:\mathbb Q]`$. The [relative height estimate (1)](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) and $`H_\alpha\ll s(v)`$ give

~~~math
           d\ll d_0 s(v)(v/\ln v)^3 ,
           \qquad U(v)\ll d_0 e^{-v}v^4/(\ln v)^3 .                  \tag{6}
~~~

Here $`d<e^v`$ and $d\to\infty$ by bounded-degree finiteness. An eventual single line would make (6) integrable. Otherwise let $t\le v$ be the last line entry. If the ratios in (3) stayed bounded, plugging the resulting bound for $`d_0(t)`$ into (6) when $v\le2t$ would give

~~~math
                     U(v)\ll\frac1{v\ln v\,(\ln\ln v)^2}.
~~~

For $v>2t$ use $`d_0(t)\le e^t`$ in (6), giving exponential decay. Both estimates are integrable, contradicting (5).

For (4) take $t$ to be the last change of unit. The ratio $e^{-v}/s(v)$ is nonincreasing, since $F$ is concave with limit zero at zero. For $v\le2t$, a bounded ratio in (4) therefore gives the same integrable bound on $U(v)$ by (5). For $v>2t$ use $d\le e^t$ and $s(v)\gg(\ln v/v)^3$ by the relative height estimate at the active unit. This proves (4). Bounds on the incoming degrees that contradict either (3) or (4) would suffice for uniform growth. Such upper bounds remain open.
