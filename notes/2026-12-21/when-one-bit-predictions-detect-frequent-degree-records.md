# When one-bit predictions detect frequent degree records

Let $n=2^j$, $j\ge2$. Among all $n$-bit primes and multipliers of order at least $n$ minimize the number of binary subset sums on their first $n$ powers. Take $`s_j`$ equal to the log of this minimum divided by $n$, and put

~~~math
       T_j=\ln(1/s_j),\qquad K_j=T_j s_j^{-5/6}.
~~~

Choose any minimizing pair at each index. For a uniform subset let $`X_i`$ be twice the indicator at position $i$ minus one, and $Y$ the observed sum. Form one number from the individual predictions,

~~~math
          b_j=\min\left\{1,\frac{K_j^2}{n}
                       \sum_{i=0}^{n-1}\mathbb E[\mathbb E(X_i\mid Y)^2]
                         \right\}.
~~~

This tests all positions including both ends. The unclipped average over $i$ needs only two conditional counts at each position of each fiber.

For a positive integer $D$ let $`h_D`$ be the least positive log measure among algebraic units of degree at most $D$. Write $f(t)=(\ln t/t)^3$.

## Equivalence at the critical size

Suppose uniform exponential growth fails. Then

~~~math
        \limsup_{z\uparrow1}(1-z)\sum_{j\ge2} b_j z^j>0              \tag{1}
~~~

holds **if and only if** there exist constants $c,C>0$ and arbitrarily large integers $J$ for which at least $cJ$ integers $l$ in $[cJ,J]$ satisfy

~~~math
 \boxed{\displaystyle
    h_{2^{l+1}}\le C f(J),\qquad
               h_{2^l}-h_{2^{l+1}}\ge c f(J)/J.}                     \tag{2}
~~~

A positive liminf in (1) is equivalent to (2) at every sufficiently large $J$ with fixed constants. Both equivalences hold for **every** choice of ties and with the sum of squared predictions replaced by any of

~~~math
       r,\qquad \frac4{T_j}(F(1)-F(\sqrt{s_j})),\qquad
                    \frac4{T_j}(C(1)-C(\sqrt{s_j})).
~~~

Here $r$ is the number of independent real linear forms in the bits determined by the sum, and $F,C$ are the [two masked entropies](thinning-the-binary-word-measures-its-linear-rank.md) computed from the same binary partition. The constants may change. No restriction on the number of conjugates near the unit circle is needed. In fact, [the comparison at two densities](comparing-one-bit-predictions-at-two-densities.md#an-abel-limit-of-the-errors) shows that the clipped statistics from these tests have Abel averages differing by $o(1)$, and even [the sum of the two-thirds powers of the prediction eigenvalues](comparing-one-bit-predictions-at-two-densities.md#counting-the-small-eigenvalues-as-well) gives the same average to this accuracy.

One may make the equivalence unconditional by setting $`b_j=0`$ when $`s_j>1/\ln(2j)`$. Indeed under a positive gap both sides are then false. Under failure, in the proof of the reverse implication every index we construct has $`s_j\ll f(j)`$.

## From predictions to falls in the degree minimum

A positive Abel limsup for bounded nonnegative numbers is equivalent to having $\gg J$ indices $j\le J$ with values above a fixed positive threshold along arbitrarily large $J$. The liminf version uses every large $J$. This is the [elementary truncation argument](an-abel-average-of-the-least-likely-binary-pattern.md#from-the-abel-average-to-indices).

Write $`\sigma_j`$ for the minimum rate on nontorsion units. Outside a set of density zero the original and native minimizing partitions agree, $`s_j=\sigma_j`$, and $`s_j\le(1+\eta)h_n`$ with the required fixed small $\eta$. At any such sufficiently large index choose a native unit realizing the prescribed partition, with degree $`d_j`$ and log measure $`H_j`$. The [rank and prediction estimates (1)–(4)](thinning-the-binary-word-measures-its-linear-rank.md#averaged-linearity-of-the-bit-predictions) give in all four versions

~~~math
     b_j\ll K_j^2 (\sigma_j-H_j+\sigma_j^4)\sigma_j^{1/3}/T_j
              = T_j \sigma_j^{-4/3}(\sigma_j-H_j+\sigma_j^4).
~~~

This is precisely the last inequality of [the record argument (4)](an-abel-average-of-the-least-likely-binary-pattern.md#paying-for-a-deviation-at-one-width). The rest of that argument uses only this upper bound and the presence of $\gg J$ indices above a fixed threshold. In particular it gives $\gg J$ distinct indices $`j\in[c_1J,J]`$ with strict record degrees $`m_j\asymp 2^j f(J)/J^2`$, $`h_{m_j}\asymp f(J)`$, and with the [two-sided control (2)](an-abel-average-of-the-least-likely-binary-pattern.md#many-strict-records-or-a-vanishing-average) around these degrees.

Take $`p_j=\lfloor\log_2 m_j\rfloor`$ and a sufficiently large fixed integer $B$. On $`[p_j-B,p_j+B]`$ the decrease of $`h_{2^l}`$ is at least a fixed positive multiple of $f(J)/J$ by that two-sided control. The values throughout this interval are comparable to $f(J)$. Thus one of its $2B$ steps satisfies (2). These intervals lie in $`[c_2J,J]`$ for large $J$ and have bounded overlap because $`p_j=j+\log_2(f(J)/J^2)+O(1)`$. This gives (2) on the required number of distinct indices.

## Every large fall can be tested at a specified later width

Conversely suppose (2) holds. Use the **same offset for all the falls** in the list. For a sufficiently large constant $B$ depending on $c$, put

~~~math
      u_J=\left\lceil\log_2\frac{B J^2}{f(J)}\right\rceil,
      \qquad j=l+u_J.
~~~

Let $m\le2^{l+1}$ be a degree attaining $`h_{2^{l+1}}`$. By [the elementary packing bound (7)](an-abel-average-of-the-least-likely-binary-pattern.md#passing-to-actual-degree-records),

~~~math
    \sigma_j\le h_{2^{l+1}}+\frac{m\ln(8\cdot2^j)}{2^j}
         \le h_{2^{l+1}}+\frac{c f(J)}{2J}\lt h_{2^l}.
~~~

Here $`j\le J+O_B(\ln J)`$ and the error is $O(f(J)/(BJ))$. The degree lower bound gives $`\sigma_j\ge h_{2^j}\gg f(J)`$ while (2) gives $`\sigma_j\ll f(J)`$. Every native minimizer has log measure at most $`\sigma_j`$ by [the small-rate bounds (4)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime). Its degree must therefore exceed $2^l$.

Drop $o(J)$ indices to ensure the original partitions agree with the native ones and the uniform conclusion of [the thinning theorem (5)](thinning-the-binary-word-measures-its-linear-rank.md#a-test-on-the-original-minimizing-pairs) holds. We now have

~~~math
       K_j^2\asymp J^2/f(J),\qquad
       \frac{K_j^2}n\sum_i\mathbb E[\mathbb E(X_i\mid Y)^2]
             \ge \frac{K_j^2}n r\ge K_j^2 2^{-u_J}\gg1 .
~~~

The two normalized entropy differences differ from the normalized rank by $o(1)$ by (5) there. Thus (1) follows, with a positive liminf when the hypothesis holds at every large $J$. Indeed the translated list contains $\gg J$ indices through $2J$, which suffices by taking $J$ to be half the desired cutoff, rounded down.

Consequently the one-bit statistic detects exactly the indicated frequency of degree drops under failure. This does not prove that either event occurs. For the gap it would suffice, for example, to prove a positive Abel limsup for the statistic **without the cutoff** and to show that (2) cannot hold on the stated sets of indices.
