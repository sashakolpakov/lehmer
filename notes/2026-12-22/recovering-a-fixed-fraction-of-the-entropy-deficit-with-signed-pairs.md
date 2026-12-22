# Recovering a fixed fraction of the entropy deficit with signed pairs

The [repeated-position estimate](how-many-signed-pairs-match-the-entropy-of-ordinary-weights.md#the-finite-comparison) uses the number of draws and the length of the list. Here we count **all** entropy lost to coincidences of sums, including those involving many distinct positions. We use only two positions per new weight.

## The comparison

Use an arbitrary nonempty list in a finite abelian group. Sample ordinary weights and signed pairs independently with replacement. An ordinary weight uses one uniform position. A signed pair uses the sum or difference of two independent uniform positions, with a fair sign. Reveal all positions and signs. Each weight carries one independent fair bit. Write $G(k,l)$ for the mean entropy of the sum in bits given the labels of $k$ ordinary weights and $l$ signed pairs. Set

~~~math
              H_k=G(k,0),\qquad \Delta_k=k-H_k .
~~~

For integers $0\le k\le M$, $M\ge1$, we have

~~~math
     \boxed{\displaystyle
       G\left(k,\left\lfloor M-k-\frac{\Delta_M-\Delta_k}{3}
                           \right\rfloor\right)
                            \ge H_M-C M^{3/4}.}                      \tag{1}
~~~

All constants are absolute. Thus a third of the entropy deficit of the discarded part can be saved in the bit count, up to a sublinear error in entropy. The bound is useful when this deficit dominates $M^{3/4}$. For a smaller deficit the repeated-position estimate can have a better error.

Suppose that $`H_M-H_{M-1}\ge\kappa>0`$. For every $0\le B\le M$,

~~~math
 \boxed{\displaystyle
    G(0,B)-H_B\ge
           \kappa\min\{M-B,\Delta_B/3\}-C' M^{3/4}.}                 \tag{2}
~~~

Indeed apply (1) with no ordinary weights retained and with $`A=\min(M,B+\lfloor\Delta_B/3\rfloor)`$ in place of $M$. As $`\Delta_A\ge\Delta_B`$, at most $B$ pairs suffice. The ordinary entropy increments decrease by data processing, so $`H_A-H_B\ge\kappa(A-B)`$. Adding any missing pairs cannot decrease entropy.

Two particular choices give

~~~math
 \begin{aligned}
  G(0,R)-H_R &\ge \frac{\kappa}{3}\Delta_M-O(M^{3/4}),
              &R&=\lfloor M-\Delta_M/3\rfloor,
  \\ G(0,B)-H_B &\ge \frac{\kappa^2}{3}\Delta_M-O(M^{3/4}),
              &B&=\lfloor H_M\rfloor .
 \end{aligned}                                                       \tag{3}
~~~

The first follows directly from (1). For the second use (2) and $`\Delta_B\ge H_M-H_B-1\ge\kappa\Delta_M-1`$. At the latter count only two terms per signed weight already recover a fixed fraction of the deficit. The [comparison with longer signed sums](matching-ordinary-entropy-with-one-bit-on-several-random-weights.md#a-finite-bound) instead bounds the loss from $`H_M`$ itself.

## A scalar estimate for parity

Put $`f(v)=1-h_2((1-v)/2)`$, with $`h_2`$ binary entropy in bits. We use

~~~math
          f(v^2)\le \tfrac12 f(v)(1+f(v))
                      \qquad (-1\le v\le1).                          \tag{4}
~~~

By evenness take $0\le v\le1$. For $v\le23/25$, we claim $1-f(v)\le 2(1-v^2)$. Up to $v=\sqrt{3}/2$ this follows from $1-f(v)\le\sqrt{1-v^2}$ as in the [posterior variance bound](repeated-directions-and-information-in-a-signed-pair.md#ordinary-powers-at-a-unit). Above that point $t=(1-v)/2$ lies between $1/25$ and $1/10$, so

~~~math
         h_2(t)\le t\log_2(e/t)\le t\log_2(25e)
                                  \le8t(1-t)=2(1-v^2).
~~~

The positive even power series of $f$ starts at degree two and gives $f(v^2)\le v^2 f(v)$. This proves (4) in this range.

For $`23/25\le v<1`$, set $L=\ln(2/(1-v))\ge\ln25$. Integrate $`f'(w)=\mathop{\mathrm{arctanh}}(w)/\ln2`$ from $v^2$ to $v$ and use $1+v^2\ge v(1+v)$. This yields

~~~math
 \frac{f(v)-f(v^2)}{1-f(v)}
      \ge \frac{v\ln((1+v^2)/(1-v^2))}{1+L}
      \ge \frac{23}{25}\,\frac{L-\ln(50/23)}{1+L}
      \ge\frac12 .
~~~

Here we used the same entropy upper bound in the denominator. The last expression before $1/2$ increases with $L$ and exceeds $1/2$ at $\ln25$. This proves (4), with the endpoint by continuity.

For independent copies $U,V$ of any variable in $[-1,1]$, set $z=\mathbb E f(U)$. The power series and Cauchy give $f(UV)\le\sqrt{f(U^2)f(V^2)}$. By (4) and concavity of $x\mapsto\sqrt{x(1+x)/2}$,

~~~math
                     \mathbb E f(UV)\le\tfrac12 z(1+z).             \tag{5}
~~~

The same statement holds conditionally for independent copies given a common background.

## Comparing the two derivatives

Use independent Poisson counts with means $a,b$ for ordinary weights and pairs. Write $g(a,b)$ for the mean entropy with all labels revealed and $`j_1,j_2`$ for its two derivatives. Put $H(a)=g(a,0)$ and $J(a)=H'(a)$. We use the [one-sided estimate](matching-ordinary-entropy-with-one-bit-on-several-random-weights.md#comparing-a-mixed-state-with-the-ordinary-one) for the following variables.

* $W$ is the sampled background sum and its labels.
* $P(W)$ is the conditional mean given $W$ of $f(V)$, where $V$ is the posterior sign mean of a fresh ordinary bit from the enlarged sum and all labels. In particular $`\mathbb E P=j_1`$.
* $`E(a)=\mathbb E(U_K-J(a))_+`$ uses the conditional expected surprise increment $`U_K`$ in the ordinary experiment alone with $K$ Poisson of mean $a$.

By (5) and (6) of that estimate, for $a>0$ and uniformly in $b$,

~~~math
      \mathbb E P^2\le J(a)j_1+E(a)+O(a^{-1/4}),\qquad
                   \int_0^M E(a)\,da\ll M^{3/4}.                   \tag{6}
~~~

To test parity add two fresh ordinary weights with independent bits. Given the enlarged observation let $p$ be their joint posterior, let $U,V$ be their posterior sign means, and let $`W_\times`$ be the posterior mean of the product of the signs. Write $`U_*,V_*`$ for the sign means when the **other** bit is disclosed as well. The [parity identity](repeated-directions-and-information-in-a-signed-pair.md#revealing-the-local-sum) gives

~~~math
       j_2=2j_1-D-\mathbb E f(W_\times),\qquad
       D=-\partial_a j_1\le \min(1,C/\sqrt a).
~~~

Here $D$ is the conditional mutual information of the two bits given the observation. We have

~~~math
           \mathbb E f(W_\times)
                    \le \mathbb E f(U_*V_*)+O(\sqrt D)
                    \le \tfrac12\mathbb E[P(1+P)]+O(\sqrt D).
~~~

Indeed replacing $p$ by the product of its two marginals costs $D$ bits in mean relative entropy. This also bounds the cost for the parity laws by data processing. Replacing each marginal by its version with the other bit revealed has the same mean cost in the direction from the refined law to the marginal. In each comparison the mean change in parity entropy is $O(\sqrt D)$, since binary entropy is Lipschitz in the square roots of the two probabilities, whose squared distance is bounded by relative entropy in nats. For a single marginal replacement, taking the product with the other fixed marginal and passing to parity only decreases the divergence pointwise. Finally $`U_*,V_*`$ are independent copies given $W$, since each test can subtract the other bit. Apply (5) conditionally.

Combining this with (6) gives

~~~math
               j_2\ge\left(1+\frac{1-J(a)}2\right)j_1
                               -\frac{E(a)}2-C a^{-1/4}.            \tag{7}
~~~

## Integrating and removing the random counts

Set $T(a)=(2a+H(a))/3$, so $T'=1-(1-J)/3$. For $0\le u\le1$ we have $(1-u/3)(1+u/2)=1+u(1-u)/6\ge1$. Hence along $b=T(M)-T(a)$,

~~~math
     \frac{d}{da}g(a,b)=j_1-T'(a)j_2
                              \le E(a)/2+C a^{-1/4}
~~~

by (7). Integrate from $k$ to $M$ and use (6). The result is

~~~math
          g(k,T(M)-T(k))\ge H(M)-O(M^{3/4}).
~~~

Changing either count by one affects mean entropy by at most one bit. Thus $`|H(a)-H_a|\le\sqrt a`$ at integer $a$. Replacing the two Poisson counts by the counts in (1) costs $O(\sqrt M)$ including this change of means and rounding. This proves (1).

## What remains at the ordinary crossing

At an $n$-bit prime $p$, take the first $n$ powers of $x$ of order above $p^{1/3}$. Let $M$ be the first ordinary count at which mean overlap with a fresh ordinary translate reaches one half. This crossing exists because even the repeated occurrences of one position eventually give convergence to uniform on the fixed prime cycle. Also the overlap at count $k$ is at most $2^k/n$, since the $n$ translates of any given point are distinct and the sum law has support of size at most $2^k$. In particular $M\to\infty$ uniformly. The increment $`H_M-H_{M-1}`$ is at least $`\kappa=1-h_2(1/4)`$ by the posterior error bound. For $R$ as in (3) we therefore have the two-sided comparison

~~~math
     \frac{\kappa}{3}\Delta_M-O(M^{3/4})
          \le G(0,R)-H_R\le\Delta_R\le\Delta_M.                       \tag{8}
~~~

The upper bound uses only $G(0,R)\le R$. Thus, as $M\to\infty$, a positive gain per bit at this explicit count is equivalent to a positive fraction of entropy lost by the ordinary crossing.

The remaining uniform question can be stated using ordinary samples alone. Is there a constant $c>0$ with $`\Delta_M\ge c M`$ on all these inputs for sufficiently large $n$? A positive answer would give uniform exponential growth. Indeed if growth fails, the [long prime inputs](localization-of-the-posterior-for-ordinary-powers.md#at-the-crossings-under-failure-of-uniform-growth) have $M\to\infty$ and $`\Delta_M=o(M)`$ by the [sampling law](the-entropy-of-samples-with-several-independent-positions.md#the-sampling-law) and the deterministic crossing comparison in [the preceding note](matching-ordinary-entropy-with-one-bit-on-several-random-weights.md#consequence-at-the-half-crossing). That note uses one less draw, changing the deficit by at most one.

Conversely uniform growth gives $M\gg n$ by the [rotation and shattering bounds](predicting-one-bit-after-a-few-more-pair-comparisons.md#exact-translation-of-the-observations). One earlier occurrence of the tested position already costs half a bit. Consequently

~~~math
           \Delta_M\ge\frac12\sum_{k=0}^{M-1}(1-(1-1/n)^k)
                         \gg M\min(1,M/n)
~~~

for $M\ge2$. This proves necessity. The last estimate still loses a factor $M/n$ on sparse inputs. The comparison (8) transfers the entire ordinary deficit to a gain up to constants and the stated error, but gives no uniform lower bound for the deficit itself.
