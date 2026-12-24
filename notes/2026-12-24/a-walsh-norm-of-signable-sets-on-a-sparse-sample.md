# A Walsh norm of signable sets on a sparse sample

## One test on the binary cube

Let $p$ be an odd $n$-bit prime and $x$ have multiplicative order at least $n$ modulo $p$. Choose a uniform $m$-set $J$ in $[0,n)\cap\mathbb Z$. On its binary cube consider the function

~~~math
 f_J(I)=\mathbf1\{I\text{ splits into two parts of equal size
                and equal sum of the powers } x^i\bmod p\},
                       \qquad I\subseteq J.
~~~

Include the empty set. Write $`w_I`$ for the fraction of the $`2^{|I|}`$ signings with zero sum of signs and zero signed sum of powers, so $`f_J(I)=w_I^0`$ using $0^0=0$. For any function on this cube write

~~~math
      \widehat f(A)=2^{-m}\sum_{I\subseteq J}(-1)^{|A\cap I|} f(I),
                   \qquad \|f\|_A=\sum_{A\subseteq J}|\widehat f(A)|.
~~~

Define $`W_m=\mathbb E_J\|f_J\|_A`$. Always $`1\le W_m\le2^{m/2}`$ by inversion at the empty set and Parseval. There is a second, scalar test using just the number $`C_k`$ of signable $k$-sets in the whole list. Put

~~~math
   D_m=2^{-m}\sum_{0\le 2j\le m}(-1)^j\binom m{2j}
                                      \frac{C_{2j}}{\binom n{2j}}.
~~~

Equivalently choose $J$ as above and retain its positions by independent fair bits. Then $`D_m`$ is the probability of a signable set of size zero modulo four minus the probability of a signable set of size two modulo four.

**Theorem.** Let the two upper limits below run over all such primes and multipliers and all $m\to\infty$ with $m/n\to0$. Uniform exponential growth means the log number $S$ of ordinary binary sums satisfies $S\gg n$ uniformly. Then

~~~math
 \boxed{\begin{array}{c|cc}
  & \limsup W_m^{1/m} & \limsup |D_m|^{1/m}
  \\ \hline
 \text{uniform exponential growth} & 1 & \le 1/2
 \\ \text{failure of uniform exponential growth} & \sqrt2 & 1
 \end{array}}                                                        \tag{1}
~~~

In the second row both limits on a common sequence are attained with

~~~math
                         m\sim 2S/\ln2 .
~~~

In fact the Walsh conclusion under failure holds [at the exact size](#a-range-of-sample-sizes) $m=\lfloor 2S/\ln2\rfloor$, and at every asymptotically equivalent size. Thus any uniform exponential saving over the general Walsh bound, even just on average over sparse samples, would suffice. Alternatively it suffices to prove $`|D_m|\le e^{-\epsilon m}`$ for some $\epsilon>0$ throughout the sparse range. We have not proved either saving.

To see why the second test controls the first, for any real $\tau$ use Walsh inversion,

~~~math
 \sum_{I\subseteq J} f(I)(\mathrm i\tau)^{|I|}
   =\sum_{A\subseteq J}\widehat f(A)
       (1-\mathrm i\tau)^{|A|}(1+\mathrm i\tau)^{m-|A|}.
~~~

Thus the absolute value is at most $`(1+\tau^2)^{m/2}\|f\|_A`$. At $\tau=1$ averaging $`f_J`$ in this formula gives $`2^{m/2}|D_m|\le W_m`$.

## Upper bounds under growth

Let $d$ be the largest size of a subset on which all binary sums are distinct. By the [binary Sauer bound](the-rank-from-the-roots-of-the-signable-set-polynomial.md#counting-each-support-once), under growth $d\gg n$. Each indicator of a single point on the cube has Walsh norm one. Thus, with $`F_0(z)=\sum_k C_k z^k`$,

~~~math
        W_m\le\mathbb E_J\sum_{I\subseteq J} f_J(I)
          \le F_0(m/n)\le \exp(O(m^2/n)).
~~~

The second inequality uses $`\Pr(I\subseteq J)\le(m/n)^{|I|}`$. The last is [the translated dissociated set bound (6)](the-rank-from-the-roots-of-the-signable-set-polynomial.md#two-estimates-on-the-positive-ray). The same upper bound applies to $`2^m|D_m|`$ by the triangle inequality. This proves the first row.

## Extracting an exact sample size

Under failure take the [sequence and imaginary-axis estimate (6)](an-annulus-with-few-zeros-for-fractional-signing-moments.md#restriction-to-any-ray) at $h=0$. Set $b=1/\ln2$. There exist $r\sim b S/n\to0$ with

~~~math
                     |F_0(\mathrm i r)|=\exp((b+o(1))S).
~~~

For $J$ with independent inclusion probability $r$, every fixed set $I$ is included with probability $`r^{|I|}`$. Averaging the signed sum over subsets of $J$ first, and then conditioning on its size, gives exactly

~~~math
       F_0(\mathrm i r)=\sum_m\binom nm r^m(1-r)^{n-m}2^mD_m
                        =(1+r)^n\mathbb E D_B,\qquad
                B\sim\mathop{\mathrm{Bin}}\left(n,\frac{2r}{1+r}\right).
~~~

As $n\ln(1+r)\sim b S$ and $`|D_m|\le1`$, the absolute expectation is at least $\exp(-o(S))$. Outside any fixed relative neighborhood of $2b S$, the binomial probability is $\exp(-\Omega(S))$ by Chernoff's inequality. Consequently one can select $m\sim2b S$ with $`|D_m|\ge\exp(-o(m))`$ by shrinking the neighborhood sufficiently slowly. The Walsh inequality now proves the second row of (1).

This also gives a statement about typical frequencies on a collection of samples. For a fraction $\exp(-o(m))$ or more of these $J$, at least $2^{m-o(m)}$ of the Walsh coefficients have absolute value at least $2^{-m/2-o(m)}$. Indeed $`2^{-m/2}\|f_J\|_A\le1`$ has mean at least $\exp(-o(m))$. At least half that mean as a fraction of samples reach half the mean. For each such sample discard coefficients below $`\|f_J\|_A/(2\cdot2^m)`$ and apply Cauchy–Schwarz to the rest using Parseval.

## A range of sample sizes

In fact for each fixed $1/2\le u\le 2/3$ and $m\sim bS/u$ along the sequence under failure we have

~~~math
        \limsup\frac1m\ln W_m\le\tfrac12\mathcal H(u),\qquad
        \mathcal H(u)=-u\ln u-(1-u)\ln(1-u).
~~~

For each such $u$ there are choices of $m$ with the prescribed asymptotic and equality in the limit. For $`1/2\le u<2/3`$ every such choice works.

For the upper bound apply Cauchy–Schwarz and Parseval first on the cube and then over the samples,

~~~math
                    W_m^2\le \sum_{k=0}^m\binom mk C_k/\binom nk .
~~~

By [the coefficient formula (3)](an-annulus-with-few-zeros-for-fractional-signing-moments.md#coefficients-and-the-positive-axis) the upper log rate per $m$ is at most the maximum over $0\le v\le1$ of

~~~math
                  \mathcal H(v)+(u/b) f_0(bv/u),
~~~

with continuous endpoint values. This follows by taking a maximizing even index with $k/m\to v$ along a subsequence, using the trivial probability bound at zero. On $`0<v<u/b`$ the derivative is $\ln(2b(1-v)/u)$, nonnegative since $u\le2/3$ and $b>1$. On $`u/b<v<u`$ it is $\ln(2(1-v)/v)\ge0$. Above $u$ it is nonpositive. The maximum is $\mathcal H(u)$.

For the lower bound take $\tau=\sqrt{u/(1-u)}$ and $c=b/\tau$. Then $`b/2<c\le b`$. Use (2) or (6) of the [annulus estimate](an-annulus-with-few-zeros-for-fractional-signing-moments.md#restriction-to-any-ray) to choose $r\sim c S/n$ attaining the real-axis log rate at $\mathrm i r$. To sample $J$ now use inclusion probability $r/\tau$. Its expected complex sum with weights $`(\mathrm i\tau)^{|I|}`$ is $`F_0(\mathrm i r)`$. We next justify selection of a size in this more general argument.

## Selection with fractional powers

For $`0\le h<1`$ put $`W_{h,m}=\mathbb E_J\|I\mapsto w_I^h\|_A`$ at uniform size $m$. Thus $`W_{0,m}=W_m`$. Take fixed $\tau>0$, $`a<c\le b`$ with $a=2^{h-1}b$, and $r\sim c S/n$ as above for $`F_h`$. There exist

~~~math
         m\sim(b+c/\tau)S,\qquad u=\frac{b}{b+c/\tau}
~~~

satisfying

~~~math
 \boxed{\displaystyle
   \frac{\ln W_{h,m}}m\ge
      \mathcal H(u)+u\ln\tau-\tfrac12\ln(1+\tau^2)-h u\ln2-o(1).}    \tag{2}
~~~

Indeed with $J$ sampled at density $r/\tau$ the expected sum of the absolute terms is $`F_h(r)`$. In this positive sum the normalized law of $I$ assigns mass $`w_I^h r^{|I|}/F_h(r)`$. It puts all but $\exp(-\Omega(S))$ of its mass in any fixed relative neighborhood of $`|I|=b S`$. This follows from the unique maximizing size in [the positive-axis calculation (4)](an-annulus-with-few-zeros-for-fractional-signing-moments.md#coefficients-and-the-positive-axis), also at $c=b$. Conditional on $I$, the extra sites of $J$ are independent with density $r/\tau$. Thus the total weight outside a fixed relative neighborhood of $(b+c/\tau)S$ for $`|J|`$ is exponentially negligible, also for the complex sum by the triangle inequality.

Since $`|F_h(\mathrm i r)|/F_h(r)\ge e^{-o(S)}`$, for some $m\sim(b+c/\tau)S$ we therefore have

~~~math
      \Pr\{|J|=m\}(1+\tau^2)^{m/2} W_{h,m}
          \ge \exp\big((b(1+\ln(c/b))-h-o(1))S\big).
~~~

Use the Walsh inequality, at most $n+1=e^{o(S)}$ sizes and the slowly shrinking neighborhood argument. Stirling gives $`m^{-1}\ln\Pr\{|J|=m\}=-\ln(1/(1-u))+u+o(1)`$ since $nr/(\tau m)\to1-u$. Substituting gives (2). At $h=0$, $\tau=\sqrt{u/(1-u)}$, $c=b/\tau$, this is exactly $\mathcal H(u)/2-o(1)$, as claimed.

Finally $`W_{h,m}`$ is nondecreasing in $m$. Indeed restricting to a smaller cube by setting the extra bits to zero merely adds the Walsh coefficients in groups, which cannot increase the norm. Couple the uniform samples by inclusion. Given $`1/2\le u<2/3`$ and **any** $m\sim bS/u$, apply the preceding lower estimate at $u'>u$ close to $u$. Its sample size $m'\sim bS/u'$ is eventually smaller than $m$, giving $`\liminf m^{-1}\ln W_m\ge (u/u')\mathcal H(u')/2`$. Let $u'$ decrease to $u$.

## A discontinuity at the first moment

At $h=1$ the Walsh norm is exactly one for every sample. Indeed if $B$ is a uniform binary word on $J$ and $L(B)$ records its size and its sum in the prime cycle, then

~~~math
     w_I=\sum_y\mathbb E_B
                  \mathbf1_{L(B)=y}\mathbf1_{L(B\mathbin\triangle I)=y}.
~~~

The Walsh coefficients are sums of squares, so their absolute sum is $`w_\varnothing=1`$.

For every fixed $`0\le h<1`$, on the same sequence under failure of growth, every $m\sim (7b/2)S$ satisfies

~~~math
   \liminf\frac1m\ln W_{h,m}
      \ge\ln\frac7{\sqrt{29}}-\frac{2h}7\ln2>0.06 .                  \tag{3}
~~~

Apply (2) with $c=b$ and $\tau>2/5$, then use monotonicity to move to the prescribed size. Let $\tau$ decrease to $2/5$, giving $u=2/7$. The lower bound stays positive as $h$ tends to one from below **after** the size limit. In particular, a uniform bound of $e^{0.06m}$ on this average throughout the sparse range for even one fixed $`h<1`$ would suffice for growth. Under growth the earlier point-indicator bound on $`W_m`$ applies unchanged to every $`W_{h,m}`$, since $`w_I^h\le f_J(I)`$.

## Testing only integer moments of the information

There is a version using only a sublinear number of derivatives at $h=1$. For $m\ge1$ define

~~~math
    L_{J,k}(I)=
     \begin{cases}
      w_I\left(\dfrac{\ln(1/w_I)}{m\ln2}\right)^k & w_I>0,
      \\ 0 & w_I=0 .
     \end{cases}
~~~

Use $`L_{J,0}=w`$. For $k\ge1$, the logarithm in parentheses measures the information in a successful signing of $I$, normalized by the largest possible loss on $m$ bits.

Under failure, at $m=\lfloor(7b/2)S\rfloor$ on our sequence, there exist integers $k=o(m)$ with $k\ge1$ such that

~~~math
         \boxed{\displaystyle
        \liminf\frac1m\ln\mathbb E_J\|L_{J,k}\|_A
                     \ge\ln\frac7{\sqrt{29}}-\frac27\ln2 .}           \tag{4}
~~~

In contrast, under growth the point-indicator argument gives $e^{O(m^2/n)}$ as an upper bound simultaneously for all $k$ on all sparse samples in expectation, since $`0\le L_{J,k}\le f_J`$.

Indeed fix $\eta>0$ small. For $`0<\epsilon<1`$ expand

~~~math
          w^{1-\epsilon}=
             \sum_{k\ge0}\frac{(\epsilon m\ln2)^k}{k!}\,L_{J,k}
~~~

pointwise on the cube. For $k>\eta m$, Parseval bounds each norm by $2^{m/2}$, while $k!\ge(k/\mathrm e)^k$. Choose $\epsilon=\epsilon(\eta)$ sufficiently small that $`\mathrm e\epsilon\ln2/\eta<e^{-2/\eta}`$. The entire tail has norm at most $e^{-m}$ for large $m$. The other coefficients sum to at most $2^{\epsilon m}$. Thus

~~~math
       W_{1-\epsilon,m}\le e^{-m}
            +2^{\epsilon m}\max_{0\le k\le\eta m}
                              \mathbb E_J\|L_{J,k}\|_A .
~~~

Apply (3), and decrease $\eta$ to zero by a diagonal choice, also taking $\epsilon(\eta)\to0$. The term at $k=0$ has norm one and so cannot realize the maximum eventually. This proves (4). It does not identify a bounded derivative order that suffices.
