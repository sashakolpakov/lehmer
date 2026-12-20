# A matching test on a balanced half of the powers

Let $p$ be an $n$-bit prime and let $x$ have multiplicative order at least $n$ modulo $p$. Write $A$ for the ordinary binary subset sums of $1,x,\ldots,x^{n-1}$ and $A_I$ for those on a set $I$ of positions. Take

~~~math
              b=\lfloor c n/\ln n\rfloor,\qquad 0\lt c<1/2 .
~~~

Choose $I$ uniformly from the masks of size $\lfloor n/2\rfloor$. Keep the **entire** starting set $bA$. Join each $y\in bA$ to $y+a$ for every $a\in A_I$. Call the mask bad if we cannot assign two neighbors to every left vertex with all assigned neighbors distinct. Equivalently, by Hall's theorem on two copies of the left side, the mask is bad if some nonempty $Y\subseteq bA$ satisfies

~~~math
                         |Y+A_I|<2|Y| .
~~~

The witnessing subset may depend on the mask.

## A sufficient inequality with an exact converse

Uniform exponential growth means $|A|\ge\exp(c_0 n)$ for some absolute $c_0>0$ and all sufficiently large eligible inputs. This is equivalent to the following assertion involving just finite sets.

**Find constants $0<c<1/2$ and $C>0$ such that for infinitely many $n$, at every eligible input of bit length $n$,**

~~~math
            \boxed{\displaystyle
               \Pr_I(I\text{ is bad})\ge\exp(-C n/\ln n).}            \tag{1}
~~~

In fact the following alternatives hold.

* With uniform exponential growth there is a fixed $c<1/2$ such that the probability is at least $1/2$ on **every** sufficiently large input.
* If uniform growth fails, at each sufficiently large bit length there is an input for which, for each fixed $0<c<1/2$, the negative logarithm of this probability divided by $n/\ln n$ tends to infinity. Use $-\ln0=+\infty$.

In the second statement the input sequence can be chosen independently of $c$. Formula (1) asks for a small fraction of all balanced masks. It allows the proportion to vanish much faster than any power of $1/n$.

## Composing the two assignments

Let $h$ be the infimum of log Mahler measures of nontorsion algebraic units. The [binary growth criterion](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent) identifies uniform growth with $h>0$. In this case choose

~~~math
            \max\left(0,\frac{\ln2-h}{2\ln2}\right)\lt c<\frac12 .
~~~

By the [sharp minimum expansion threshold (1)](two-disjoint-choices-after-adding-one-copy.md#sharp-thresholds) at $b-1$, for all sufficiently large inputs there is a nonempty $Y\subseteq (b-1)A$ with $|Y+A|<4|Y|$, since the limiting maximum expansion ratio is $\exp((\ln2-h)/c)<4$.

For every mask $I$, at least one of $I,I^c$ must then be bad. Indeed if both were good, $|Y+A_I|\ge2|Y|$ and $Y+A_I\subseteq bA$. Applying the other expansion gives

~~~math
           |Y+A|=|Y+A_I+A_{I^c}|\ge2|Y+A_I|\ge4|Y|.
~~~

The bad event is decreasing under inclusion of the mask. For a uniform mask of size $\lfloor n/2\rfloor$ the complementary mask is uniform of size $\lceil n/2\rceil$. By coupling via an ordering, its chance of being bad is no larger. Since the two probabilities total at least one, the smaller size has probability at least $1/2$.

## The Tauberian direction

Suppose uniform growth fails. At $m=n$ choose an input maximizing

~~~math
        \sum_{l\ge1}(l/m)e^{-l/m}\ln\frac{|(l+1)A|}{|lA|}.
~~~

By the [sharp Abel theorem (1)](a-sharp-abel-average-for-repeated-ordinary-sums.md#one-value-and-a-converse-at-the-same-prime), the displayed average is $(1+o(1))D$ for $D=\ln p/\ln n$. First include each position independently in $I$ with probability $1/2$. By the [random mask theorem (2)](sharp-expansion-on-random-blocks-down-to-ordinary-subset-sums.md#the-expansion-theorem) with the full starting mask, for every fixed $\rho>0$ sufficiently small, except with probability at most $\exp(-c_\rho D/\gamma)$,

~~~math
      \min_{\varnothing\ne Y\subseteq bA}\ln\frac{|Y+A_I|}{|Y|}
          \ge (1-\rho)D\ln\left(1+\frac{1}{2(b+\gamma)}\right)
                    \longrightarrow (1-\rho)\frac{\ln2}{2c}.
~~~

Here $\gamma=o(1)$ is the largest column length in the projected Lewis coordinates. Choose $\rho<1-2c$, so the bound on the right eventually exceeds $\ln2$. Condition on exactly $\lfloor n/2\rfloor$ positions being retained. This conditioning costs a factor of at most $n+1$, since a central binomial probability is maximal among the $n+1$ possibilities. As $\ln(n+1)=o(D)$, the failure probability is smaller than $\exp(-C n/\ln n)$ eventually for every fixed $C$. This proves the second alternative and the equivalence.

## A version with many colors

For any fixed integer $q\ge2$ replace $1/2$ by $1/q$ in the range for $c$ and the fraction of positions retained, using $\lfloor n/q\rfloor$ positions. The same criterion (1) holds with this sampling law. If $h>0$, take $c$ between $\max(0,(\ln2-h)/(q\ln2))$ and $1/q$. Use the full expansion threshold at $b-q+1$ to obtain growth less than $2^q$ for some subset. In any partition with sizes differing by at most one, at least one part fails by composing the $q$ expansions, since just before the last addition the domain is still contained in $bA$. Thus the failure probability at the smaller size is at least $1/q$. In the other direction sample with probability $1/q$ in the previous argument. The conditioning still costs at most $n+1$ since $\lfloor n/q\rfloor$ is a mode. The limiting lower bound becomes $(1-\rho)(\ln2)/(qc)$, which exceeds $\ln2$ for sufficiently small $\rho$.

The estimates here leave (1) open. One bad mask at a given input gives only the reciprocal of a binomial coefficient as a lower bound on the probability, exponentially smaller in $n$ than the fraction required in (1).
