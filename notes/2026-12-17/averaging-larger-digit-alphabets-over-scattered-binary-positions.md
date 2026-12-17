# Averaging larger digit alphabets over scattered binary positions

Let $`v_1,\ldots,v_m`$ be elements of a finite abelian group. For a subset $`S`$ of the positions put $`Q_b(S)=\{\sum_{i\in S} c_i v_i:0\le c_i\le b,\ c_i\in\mathbb Z\}`$. Write $`Y=|Q_1(\{1,\ldots,m\})|`$. In the prime cycle take $`v_i=x^{i-1}`$, so $`Y=Y_m(x)`$.

**Theorem.** For an integer $`b\ge1`$ retain each position independently with probability $`1/b`$, and let $`T_b`$ be the resulting subset. Then

~~~math
                 \mathbb E |Q_b(T_b)| \le Y.                             \tag{1}
~~~

The expectation is nonincreasing as $`b`$ increases. In particular, for a uniformly random subset $`S`$ of prescribed size $`s\le \lfloor m/b\rfloor`$,

~~~math
                   \mathbb E_s |Q_b(S)| \le 2 Y .                       \tag{2}
~~~

There is no requirement that the selected positions have disjoint translates. The constant one in (1) is attained, for example, when all $`v_i`$ coincide and their order exceeds $`bm`$. Then $`|Q_b(T_b)|=1+b|T_b|`$.

## Concavity in each digit bound

For a nonempty finite set $`A`$ and one group element $`v`$, let $`B_j=A+\{0,v,\ldots,jv\}`$. Translation by $`v`$ takes the newly added elements $`B_j\setminus B_{j-1}`$ onto a set containing $`B_{j+1}\setminus B_j`$: any new point in the latter difference is $`z+v`$ for $`z\in B_j`$, and $`z\in B_{j-1}`$ would give $`z+v\in B_j`$. Thus $`|B_j|`$ is concave in the nonnegative integer $`j`$, using linear interpolation between integers.

Consequently the support cardinality as a function of all digit bounds is separately concave. If these bounds are independent nonnegative integer random variables with mean one in each coordinate, successive conditional Jensen inequalities give expected cardinality at most $`Y`$. Taking bounds equal to $`b`$ or zero proves (1). For $`b'\ge b`$, start with the $`b`$-valued experiment and, independently at each retained position, raise its bound to $`b'`$ with probability $`b/b'`$ and set it to zero otherwise. Conditionally the means equal the old bounds, and the new mask has the $`b'`$-valued law. Jensen proves monotonicity.

The expected support on a uniform subset of size $`j`$ increases with $`j`$ by taking successive sites of a random permutation. The binomial variable $`|T_b|`$ is at least $`\lfloor m/b\rfloor`$ with probability at least one half by the binomial median bound. Conditioning (1) on the size of $`T_b`$ proves (2). [Kaas and Buhrman, Mean, Median and Mode in Binomial Distributions](https://doi.org/10.1111/j.1467-9574.1980.tb00681.x)

## Counting all the injective boxes

Suppose a proportion $`1-\epsilon`$ or more of the $`d`$-element subsets give distinct sums for all digits $`0,\ldots,b`$, where $`1\le d\le m`$ and $`b\ge2`$. A random $`j`$-subset of a random $`d`$-subset is uniform, and injectivity passes to subsets. Hence the same proportion works for each $`0\le j\le d`$. Keeping only the injective subsets in the expectation (1) gives

~~~math
 Y\ \ge\ (1-\epsilon)\sum_{j=0}^{d}\binom mj
             (1-1/b)^{m-j}(1+1/b)^j
 \ \ge\ (1-\epsilon)(1-1/b)^m\sum_{j=0}^{d}\binom mj .                \tag{3}
~~~

In the restricted prime test with $`p>2^{m-1}`$, $`d\le\ln\ln m`$ and $`(b+1)^d\ge p/m^5`$, the ratio $`m/b`$ decays faster than any negative power of $`m`$. The estimate applies directly to any mark meeting that finite test. For the fixed-dimensional prime selection with $`\epsilon=O_\alpha(m^{-3})`$ and $`(b+1)^d\gg_\alpha p/m^4`$, it gives $`Y_m(x)\ge\sum_{j=0}^d\binom mj-O_\alpha(m^{d-3})`$. The leading term counts all the choices of $`d`$ sites, including overlapping choices. For fixed $`d`$ this is polynomial growth, and the required exponential lower bound remains open. [Scattered-set prime test and the fixed-source estimates](three-close-positions-in-dependent-power-bases.md#boxes-at-the-same-prime-multiplier)

## The digit fibers of a slow word

Let $`g=\ln(Y_m(x))/m\to0`$, with $`m<p`$ and $`x\ne0`$. Then $`mg\ge\ln(m+1)`$, since adding $`\{0,v_i\}`$ increases any proper nonempty subset of the prime cycle by at least one. Put $`s=\lfloor mg\rfloor`$ and $`b=\lfloor m/s\rfloor`$. For all but a fraction $`\exp(-\sqrt{mg})`$ of all $`s`$-site sets, (2) and Markov's inequality give

~~~math
                  |Q_b(S)|\le 2\exp(mg+\sqrt{mg}).                    \tag{4}
~~~

One fiber of the map from $`\{0,\ldots,b\}^s`$ to $`Q_b(S)`$ has at least $`(b+1)^s/|Q_b(S)|`$ elements. If its rational affine span has dimension $`r`$, a choice of $`r`$ coordinates determines each point of this span, so the fiber size is at most $`(b+1)^r`$. Thus at each of the sets satisfying (4) there are $`r`$ rationally independent differences from one fiber, all with coefficient magnitudes at most $`b`$ and all vanishing modulo $`p`$, where

~~~math
 s-r\le \frac{mg+\sqrt{mg}+\ln 2}{\ln(b+1)}
     =(1+o(1))\frac{mg}{\ln(1/g)}.                                    \tag{5}
~~~

The estimate holds for almost every scattered set already at $`s\sim mg`$. The comparison for specified packable patterns gives its leading-coefficient bound on shorter sets of $`\lfloor mg/\sqrt{\ln(1/g)}\rfloor`$ sites. More generally (4) holds with these same probability and size bounds at every prescribed $`1\le s\le m`$ if $`b=\lfloor m/s\rfloor`$. [Specified-pattern comparison](comparing-ordinary-binary-words-with-larger-digit-alphabets-in-a-prime-cycle.md#a-necessary-condition-inside-a-slow-prime-cycle)

One random ordering also controls all the shorter sizes at once. Let $`S_s`$ consist of its first $`s`$ sites, and test each dyadic $`u\le m`$ using $`b_u=\lfloor m/u\rfloor`$. In Markov's inequality use threshold $`2Y(1+\lfloor\log_2m\rfloor)e^{\sqrt{mg}}`$. The union bound gives failure probability at most $`e^{-\sqrt{mg}}`$ simultaneously over these $`u`$. For each $`1\le s\le m/2`$ take the first dyadic $`u\ge s`$. Since $`u\le2s`$, the sumset $`Q_{\lfloor m/(2s)\rfloor}(S_s)`$ lies in $`Q_{b_u}(S_u)`$. Hence one ordering, with the stated probability, gives

~~~math
 \ln |Q_{\lfloor m/(2s)\rfloor}(S_s)|
 \le mg+\sqrt{mg}+O(\ln\ln(3m))
 \qquad (1\le s\le m/2).
~~~

In particular every one of these logarithmic counts is at most $`(1+o(1))mg`$.
