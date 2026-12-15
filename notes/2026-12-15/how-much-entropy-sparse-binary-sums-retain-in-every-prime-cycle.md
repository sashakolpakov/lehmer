# How much entropy sparse binary sums retain in every prime cycle

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and $`x`$ a multiplier of order at least $`n`$ in $`\mathbb F_p^\times`$. Give the sites arbitrary fixed signs $`s_j\in\{-1,1\}`$. For independent Bernoulli bits $`B_j`$ with probability $`0<q<1`$ of one, write $`\mu`$ for the law of $`\sum_{0\le j<n}s_j B_j x^j`$ in $`C_p`$. Write $`H_a`$ for Rényi entropy in natural units, with $`H_1`$ Shannon entropy and $`H_\infty`$ minus the log maximum atom. The entropy of the entire input is $`nh_a(q)`$, where $`h_a(q)`$ is the entropy of one bit.

**At every prime, uniformly over eligible multipliers, choices of signs, and all entropy orders from one to infinity,**

~~~math
              \sup_{1\le a\le\infty}
              \left|\frac{H_a(\mu)}{nh_a(q)}-1\right|\longrightarrow0       \tag{1}
~~~

whenever $`n\to\infty`$, $`q\to0`$ and $`\log\log n=o(\log(1/q))`$. This includes $`q=n^{-\theta}`$ for any fixed $`\theta>0`$, even when the expected number of selected sites tends to zero. There is a more precise transition **on both sides** of Shannon entropy. For $`L=\log(1/q)`$ and $`(a-1)L\to\sigma\in\mathbb R`$,

~~~math
          \frac{H_a(\mu)}{nqL}\longrightarrow
                \frac{1-e^{-\sigma}}{\sigma},                              \tag{2}
~~~

with value one at $`\sigma=0`$. Thus for example order $`1+1/L`$ retains $`(1-e^{-1}+o(1))nqL`$ nats, whereas every fixed order $`a>1`$ retains $`(a/(a-1)+o(1))nq`$.

The width-dependent result and the unrestricted conjecture differ in the order of limits. A uniform positive support rate is equivalent to (1) holding for **every** sequence $`q\to0`$ at eligible marks, however slowly it tends to zero. It is also equivalent to (1) holding just at order infinity for every such sequence. The remaining interval of biases is quantified below. The [fixed-weight collision estimate](disjoint-equal-weight-subset-collisions-in-a-prime-cycle.md#estimates-on-each-layer) is the combinatorial input.

## A bound on a mixture of Hamming layers

Let $`b`$ be the largest number of sites all of whose subset sums are distinct, $`V=(2n-1)/b`$, $`C=e^2 V`$ and $`t=q/(1-q)`$. Sign changes preserve $`b`$, since complementing some binary coordinates just translates the list of sums. If $`\mu_k`$ is the law for a uniform $`k`$-subset, the squared-norm estimate at the link above gives

~~~math
                  \sum_y\mu_k(y)^2\le C^k/\binom nk .
~~~

Its proof works at every choice of signs. In the character estimate a sign conjugates a character value, which simply conjugates the chosen coefficient in its real part. Complementing all sites gives the estimate for $`k>n/2`$ using $`C\ge1`$. It also holds for $`k=0`$.

For $`0<a\le2`$, $`a\ne1`$, set $`w=t^a C^{a-1}`$ and take $`K_w`$ binomial of parameters $`n,w/(1+w)`$. One gets a two-sided comparison

~~~math
 \frac{an\log(1-q)+n\log(1+w)}{1-a} - H_{1/a}(K_w)
              \ \le\ H_a(\mu)\ \le\ nh_a(q).                           \tag{3}
~~~

The upper bound follows because the sum is a function of the input. For the lower bound, monotonicity in the order gives $`H_a(\mu_k)\ge\log\binom nk-k\log C`$. The layer $`k`$ enters with mass $`(1-q)^n\binom nk t^k`$. Apply the triangle inequality for $`a>1`$, or the reverse triangle inequality for nonnegative vectors for $`0<a<1`$, to the sum of these layers. In both cases the comparison quantity for the $`a`$-norm is

~~~math
      (1-q)^n\sum_{k=0}^n \big[\binom nk w^k\big]^{1/a}.
~~~

Taking logarithms and multiplying by $`a/(1-a)`$ yields (3). The reverse triangle inequality here follows by normalizing the summands to unit $`a`$-norm and applying concavity of the $`a`$-th power to their convex combination. At order one, conditioning on the binomial weight gives the finite inequality

~~~math
        0\le nh_1(q)-H_1(\mu)\le H_1(\mathrm{Bin}(n,q))+nq\log C.
~~~

Indeed the conditional input on a layer has entropy $`\log\binom nk`$, and the conditional loss is at most $`k\log C`$.

## Controlling the largest atom and the higher orders

Let $`F_y(v)=\sum_I v^{|I|}`$ over the subsets with signed sum $`y`$, and put $`\Phi(v)=\max_y F_y(v)`$. Character inversion and the exponential-moment bound for translates of a dissociated mask give, for every $`v>0`$,

~~~math
          1\le \Phi(v)\le\exp\big(n(V+1)v^2/2\big).                     \tag{4}
~~~

In fact $`|1+v z|\le\exp(v\Re z+v^2/2)`$ for $`|z|=1`$. The uniform character average of $`\exp(v\sum_j\Re\chi(s_jx^j))`$ is at most $`\exp(nVv^2/2)`$. The empty subset gives the lower bound. [Character exponential-moment estimate (2)](disjoint-equal-weight-subset-collisions-in-a-prime-cycle.md#the-upper-bound-for-powers)

For $`a>1`$, Hölder on the subsets with a specified endpoint gives

~~~math
 F_y(t)^a\le F_y(v)^{a-1} F_y(t^a/v^{a-1}).
~~~

Sum over endpoints and use $`\sum_y F_y(u)=(1+u)^n`$. With $`D=V+1`$ and $`v=t(Dt)^{-1/(a+1)}`$ this gives

~~~math
 0\le \frac1n\log\sum_y F_y(t)^a
     \le\frac{a+1}{2}\,t(Dt)^{(a-1)/(a+1)} .                          \tag{5}
~~~

The lower bound again follows from the empty subset. Multiplication of the sum by $`(1-q)^{an}`$ gives the actual Rényi power sum. In particular, whenever $`q\to0`$ and $`qV\to0`$, every fixed $`a>1`$ satisfies $`H_a(\mu)/(nq)\to a/(a-1)`$, and (4) gives $`H_\infty(\mu)/(nq)\to1`$. At natural width this already holds for $`q=o((\log\log n/\log n)^3)`$ uniformly. [All-prime bound on $`b`$ at logarithmic width](../../research/lehmer-mahler-measure/three-fixed-block-constructions-for-every-prime-cycle.md#an-unconditional-product-at-logarithmic-width)

## The limit at moving orders

It suffices in (1) and (2) that $`\log C=o(L)`$. The cited all-prime bound $`b\gg n(\log\log n/\log n)^3`$ gives this under the stated hypothesis. Take first $`(a-1)L\to\sigma\ne0`$ finite. Then $`a\to1`$, $`w/q\to e^{-\sigma}`$ and the first term in (3), divided by $`nqL`$, tends to $`(1-e^{-\sigma})/\sigma`$. The input upper bound has the same limit since its formula uses $`w=t^a`$.

If $`nq`$ stays bounded away from zero, the binomial entropy term is $`O(\log(2+nq))=o(nqL)`$. Indeed $`1/a\ge1/2`$ eventually, and Cauchy–Schwarz with weights $`1+k`$ gives $`\sum_k\sqrt{\Pr(K_w=k)}\le(\sum_k(1+k)^{-2})^{1/2}(\mathbb E(1+K_w)^2)^{1/2}=O(1+nw)`$. This proves the required estimate even when $`nq`$ stays bounded.

If $`nq\to0`$, use just the empty and singleton inputs. None of the singletons has sum zero. At each nonzero sum there are at most two singletons, since the unsigned powers are distinct. Let $`\nu`$ be this subprobability law before adding the other inputs, whose total mass is at most $`(nq)^2/2`$. Then

~~~math
 \sum_y\nu(y)^a=(1-q)^{an}
       \left(1+t^a\sum_{y\ne0} m_y^a\right),\qquad
 \sum_y m_y=n,\quad 0\le m_y\le2 .
~~~

In particular $`\sum_y m_y^a=n(1+o(1))`$. For $`a<1`$, adding the other inputs increases the power sum, giving the required entropy lower bound. For $`1<a\le2`$, the $`a`$-norm increases by at most $`(nq)^2/2`$ by the triangle inequality. Since the empty atom tends to one, this changes the logarithm of the power sum by $`O((nq)^2)`$. In both cases the singleton expression has log equal to $`an\log(1-q)+nq(e^{-\sigma}+o(1))`$, which gives (2) after division by $`1-a`$ with the appropriate inequality. Subsequences cover the intermediate possibilities for $`nq`$. At $`\sigma=0`$, squeeze by the orders $`1\pm\epsilon/L`$ and send $`\epsilon`$ to zero.

To see uniformity in (1), consider an arbitrary sequence of orders $`a\ge1`$. Formula (2) deals with bounded $`(a-1)L`$ after subselection. If $`(a-1)L\to\infty`$ and $`a`$ is finite, the error in (5) divided by $`aq`$ tends to zero: $`(a-1)\log(1/(Dt))/(a+1)\to\infty`$ and $`(a+1)/a\le2`$. The input log power sum is also $`an\log(1-q)+o(anq)`$, since $`t^a/(aq)\to0`$. Taking the ratio proves (1), including orders tending to infinity. Formula (4) handles $`a=\infty`$ itself.

## Where fixed-density growth enters

Let $`Y`$ be the number of endpoints of the full binary cube and $`g=(\log Y)/n`$. This support size is independent of the signs. If $`g`$ is uniformly bounded below on the eligible marks, then $`b/n`$ is bounded below. Indeed $`Y\le\sum_{j\le b}\binom nj`$ by taking the lexicographically first representative of each endpoint and applying the Sauer–Shelah bound: a shattered set of sites must be dissociated. Thus $`C`$ is bounded, so (1) holds along every vanishing-bias sequence. Conversely, if $`g\to0`$ along a sequence, set $`q=\sqrt g`$. For every signing, $`H_\infty(\mu)\le\log Y=ng`$, while $`nh_\infty(q)\sim n\sqrt g`$. Its entropy fraction tends to zero. This proves the equivalences above. The all-prime support bound at order at least $`n`$ is the project's strengthened finite formulation. The published exceptional-prime formulation has different quantifiers. [All-prime inverse and its implications](../2026-12-11/how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md) · [Published finite-field formulation, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

The critical-order estimate also gives an unconditional bound at a fixed logarithmic power. If $`q=(\log n)^{-A}`$, $`A>3`$, then $`\liminf H_1(\mu)/(nqL)\ge1-3/A`$ by the finite Shannon inequality. On the narrower class of multipliers passing the integer test for nearly uniform fibers, this improves to $`1-1/A`$ for every $`A>1`$. Indeed $`g\gg1/\log n`$ on that class. The binomial bound on $`Y`$ then gives $`b/n\gg1/(\log n\log\log n)`$, hence $`\log C\le(1+o(1))\log\log n`$. These estimates still let the bias tend to zero with width. A uniform positive rate at an absolute fixed bias remains open. [Inverse-logarithmic lower bound on the passing class](an-inverse-logarithmic-rate-for-nearly-uniform-subset-sums.md)
