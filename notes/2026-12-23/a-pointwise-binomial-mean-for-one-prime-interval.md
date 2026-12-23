# A pointwise binomial mean for one prime interval

## A count on lengths from j to 2j

For each $j\ge3$ use one fixed family throughout the interval of lengths. Take all $2j$-bit primes $p$ and all multipliers $x$ of order at least $2j$ at these primes. For $0\le m\le2j$ define

~~~math
    c_y(m;p,x)=\#\left\{U\subseteq[0,m):
                           \sum_{i\in U} x^i=y\bmod p\right\},
    \qquad
    H_m(p,x)=m\ln2-2^{-m}\sum_{y:c_y>0}c_y\ln c_y .
~~~

Thus $`H_m`$ is the entropy of the sum of a uniform subset. Put $\tau=10^{-5}$ and

~~~math
       F_j(m)=\min\left(\{\tau m\}\cup\{H_m(p,x):p,x
                                       \text{ in the family}\}\right).
~~~

The cap keeps a high entropy input from giving a spurious small last increment near saturation. It is inactive throughout $[j,2j]$ at all sufficiently large $j$ if uniform exponential growth fails.

Use the following binomial mean and its transform

~~~math
   W_m=\binom{2j}{m-j}\exp(-F_j(m)),\qquad
   G_j^{\rm ent}=\frac{\sum_{m=j}^{2j}(2j-m)W_m}
                          {j\sum_{m=j}^{2j}W_m},\qquad
   R_j=\ln\frac{1+G_j^{\rm ent}}{1-G_j^{\rm ent}}.
~~~

The weights are computable from finite counts. They use the full multiplicities of the subset sums. The [permutation mean](a-fixed-radius-test-with-one-permutation-for-all-primes-of-a-given-length.md#a-linear-cutoff-and-a-finite-inequality-for-the-mean) instead searches for many disjoint blocks admitting matchings. The same binomial kernel works here with a pointwise lower bound.

For $D\ge2$ let $`h_D`$ denote the smallest log Mahler measure of a nontorsion algebraic unit of degree at most $D$. Set

~~~math
             d_j=\left\lfloor j\exp(-(\ln\ln j)^2)\right\rfloor.
~~~

**Theorem.** At every sufficiently large index,

~~~math
    \boxed{\displaystyle
          G_j^{\rm ent}\gg\min(1,h_{2j})
                \gg \left(\frac{\ln\ln j}{\ln j}\right)^3 .}          \tag{1}
~~~

If $`R_j`$ is sufficiently small then one of the tested inputs supplies a nontorsion unit $\alpha$ reducing to its multiplier such that

~~~math
    \boxed{\displaystyle
         \deg\alpha\le (8+O(e^{-c/R_j}))j R_j,\qquad
         \ln M(\alpha)\le R_j(1+C e^{-c/R_j}).}                     \tag{2}
~~~

In the small-measure regime $`h_{2j}\to0`$ we have at **every** sufficiently large index

~~~math
   \boxed{\displaystyle
      h_{2j}(1-C e^{-c/h_{2j}})\le R_j
          \le h_{d_j}+O\left(\ln j\, e^{-(\ln\ln j)^2}\right).}      \tag{3}
~~~

The two errors are smaller than every fixed power of $`h_{2j}`$. The two degree cutoffs in (3) are different. The estimate does not bound the possible decrease of $`h_D`$ between them.

Consequently **uniform exponential growth is equivalent to $`\limsup_j G_j^{\rm ent}>0`$**, and also to $`\liminf_j G_j^{\rm ent}>0`$. Equation (1) is a decaying lower bound. The fixed positive margin remains open.

## Comparing adjacent weights

Write $`a_j=F_j(2j)-F_j(2j-1)`$ and $`b_j=F_j(j)/j`$. For each input the entropy increments are nonnegative and nonincreasing by the information formula in the [endpoint estimate](the-rank-and-the-common-factor-from-one-entropy-increment.md#a-bound-using-the-last-bit). The same is true of the minimum, including the cap. Indeed test the two neighbors with a minimizing input or the cap at the middle. Thus the increments on $[j,2j]$ lie in $`[a_j,b_j]`$.

Replace $`F_j(m)`$ by $t m$ in the weights. Then $m-j$ has the law of $`X_t\sim\mathrm{Bin}(2j,1/(1+e^t))`$ conditioned on $`X_t\le j`$. At $`t=a_j`$ the likelihood ratio of the original weights to the new ones is nonincreasing in $m$, and at $`t=b_j`$ it is nondecreasing. This gives the two comparisons of means by pairing terms in their covariance. The mean fractional deficit before conditioning is $\tanh(t/2)$ and conditioning only increases it. For $0\le t\le\tau$ the deleted probability is at most $\exp(-c j t^2)$ by the binomial tail inequality and the retained probability is at least $1/2$. Therefore

~~~math
        \tanh(a_j/2)\le G_j^{\rm ent}\le
                 \tanh(b_j/2)+O(e^{-c j b_j^2}).                     \tag{4}
~~~

## A lift at the right endpoint

If $`R_j`$ is small enough then $`a_j\le R_j<\tau`$. The cap cannot win at $2j$, even in a tie, since that would give $`a_j\ge\tau`$. For an input winning there put $n=2j$ and $`a=H_n-H_{n-1}`$. We have

~~~math
        0\lt a\le a_j\le R_j,\qquad H_n\le\tau n,\qquad
                 g=\ln p-H_n\gg n .
~~~

Apply the [two-half rank bound and common factor theorem (2)](the-rank-and-the-common-factor-from-one-entropy-increment.md#a-bound-using-the-last-bit). Its condition $`g\ge C_0na\ln(2/a)`$ holds for sufficiently small $`R_j`$. Its nontorsion condition holds with this explicit $\tau$ since $`48\tau/(1-48\tau/\ln\sqrt2)<(\ln2)/3`$. The theorem gives (2), using $g/(na)\gg1/a$.

In particular $\deg\alpha\le2j$ for sufficiently small $`R_j`$. Thus $`h_{2j}\le R_j(1+C e^{-c/R_j})`$. This proves the first inequality in (1), also immediate for $`R_j`$ bounded away from zero. The remaining inequality is the [unconditional degree estimate](../2026-12-21/the-second-term-in-the-fourth-root-bound.md#the-degree-and-discriminant). To get the lower bound of (3), it suffices to consider $`R_j<h_{2j}`$, when the error above can be bounded with $`h_{2j}`$ in place of $`R_j`$.

## A competitor at the left endpoint

If $`h_{2j}\to0`$, then also $`h_{d_j}\to0`$ by monotonicity and $`d_j\to\infty`$. Take a unit of degree $`d\le d_j`$ attaining $`h_{d_j}`$. Since $d\ln(2d)=o(j)$, the [degree-one reduction at the required bit length](the-original-prime-size-and-the-same-minimizing-partitions.md#when-the-minimizing-partitions-coincide) supplies a $2j$-bit prime with a root of its minimal polynomial. This root has order at least $2j$, since each nonzero difference from one of a positive power below $2j$ has absolute norm at most $`2^d\exp(2j h_{d_j})<p`$ at the unit.

At this input the [embedding box count](a-sharp-threshold-for-many-disjoint-coset-matchings.md#comparing-the-three-ordinary-rates) gives $`H_m\le m h_{d_j}+d\ln(1+2m)`$ for $j\le m\le2j$. In particular the cap is inactive and $`b_j\le h_{d_j}+O((d_j/j)\ln j)`$. By (1) and the lower bound on $`a_j`$ obtained by the same lift with $`a_j`$ in place of $`R_j`$, we have $`b_j\ge a_j\gg(\ln\ln j/\ln j)^3`$. More explicitly, if $`a_j`$ is small, the right-endpoint argument only requires $`a\le a_j`$ to apply the theorem and get $`h_{2j}\le 2a_j`$. Hence the tail in (4) is smaller than $j^{-2}$ for large $j$. Applying $`2\mathop{\mathrm{arctanh}}`$, which has bounded derivative here, proves (3).

Finally the [all-length dimension comparison](../2026-12-20/the-abel-limit-of-additive-dimensions-at-finite-primes.md#a-series-with-binary-coefficients) identifies failure of uniform exponential growth with $`h_D\to0`$. The two alternatives in the theorem now follow from (1) and (3).

## A uniform decrease inside each binomial window

The lower estimate also has a local form. For $`j\le l<m\le 2j`$ we have

~~~math
      \frac{W_m}{W_l}\le
          \frac{\binom{2j}{m-j}}{\binom{2j}{l-j}}\,
          \exp\big(-c(m-l)\min(1,h_{2j})\big).
~~~

Indeed every increment is at least $`a_j\gg\min(1,h_{2j})`$ as just proved. In particular the decrease in the factor multiplying the binomial coefficient holds on every consecutive pair of lengths. The previous average estimate for the permutation experiment did not require such monotonicity.
