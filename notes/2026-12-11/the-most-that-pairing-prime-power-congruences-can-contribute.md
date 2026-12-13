# The most that pairing prime-power congruences can contribute

Let $`L=\ln(n/d)`$. For a degree-$`d`$ unit whose powers all have degree $`d`$, each leaf test in the power-merging argument uses an ordinary exponent $`b=\prod_p p^{i_p}\le n/d`$. Even for an unbounded number of prime directions, a tree using the Frobenius congruences along those directions has total available logarithmic gain per unit degree at most

```math
           \frac{L}{2\ln2}\big(\ln L-\ln\ln L+O(1)\big)
                         \qquad(L\to\infty).                             \tag{1}
```

Here the gain counts the precision supplied by the matched congruences. The two-prime construction attains this ceiling to additive $`O(L)`$. This comparison concerns the estimates obtained by matching powers. The actual binary entropy can be much larger. [Two-prime lower bound, equation (1)](merging-the-dyadic-and-triadic-relations-of-one-ordinary-binary-word.md)

## A counting statement for any tree of exponents

Let $`S`$ be any finite set of distinct exponent vectors $`i=(i_p)`$ of nonnegative integers, with $`\sum_p i_p\ln p\le L`$ on $`S`$. Form any rooted binary tree whose leaves are the elements of $`S`$. At each internal node, and separately for each prime $`p`$, choose any partial matching between the two children’s leaf sets. A pair $`(i,j)`$ can be used for $`p`$ if $`i_q=j_q`$ for every $`q\ne p`$. Give it weight $`(1+\min(i_p,j_p))\ln p`$. The sum of all the weights divided by $`|S|`$ obeys (1). Matching sets and precisions may vary between nodes and primes. Children may have unequal sizes. The statement therefore grants credit for partial matches even when a specific Gaussian argument can only use a whole-product congruence.

Take $`I`$ uniformly on $`S`$. Fix $`p`$ and any nonnegative weight $`g(I)`$. Define $`\mu_g(E)=\mathbb E[g(I)\mathbf1_E]`$. For $`\mathbb Eg>0`$, let $`H_g`$ denote entropy under $`\mu_g/(\mathbb Eg)`$. At each node with children $`A_0,A_1`$, fix the coordinates $`u=I_{-p}`$ away from $`p`$. Write $`x=\mu_g(A_0,I_{-p}=u)`$, $`y=\mu_g(A_1,I_{-p}=u)`$. The total weight $`|S|^{-1}\sum_{(i,j)}\min(g(i),g(j))`$ of the matched pairs on this line is at most $`\min(x,y)`$. The homogeneous binary entropy satisfies

```math
 x\ln((x+y)/x)+y\ln((x+y)/y)\ \ge\ 2(\ln2)\min(x,y).
```

This follows from concavity of binary entropy on either half of the unit interval. Sum over all nodes and all $`u`$. The entropy chain rule for the successive branches gives an upper bound for the normalized total matched weight of

```math
             \frac{\mathbb E g}{2\ln2}H_g(I_p\mid I_{-p}).             \tag{2}
```

The zero-weight case contributes zero. This proof treats every coordinate and tree separately, so taking products of certified moduli at a node is already allowed.

For the extra $`\ln p`$ in the Frobenius precision, apply (2) with constant weight $`g=\ln p`$. Conditionally on $`I_{-p}`$, $`I_p`$ is uniform on $`m`$ distinct nonnegative integers. Thus its entropy is $`\ln m\le m-1\le2\mathbb E[I_p\mid I_{-p}]`$. The total contribution of these extra terms is at most $`L/\ln2`$.

For the remaining weights use $`g_p=I_p\ln p`$ and let $`R=L-\sum_p g_p`$. Given $`I_{-p}`$, the integer $`J_p=\lfloor R/\ln p\rfloor`$ determines $`I_p`$ because $`I_p`$ is an integer. The entropy of a nonnegative integer variable of mean $`z`$ is at most $`\ln(e(1+z))`$, by comparison with the geometric distribution of that mean. In particular, (2) is bounded by

```math
 \frac{\mathbb E g_p}{2\ln2}
 \ln\!\left(e\left[1+
       \frac{\mathbb E(g_pR)}{(\ln p)\mathbb E g_p}\right]\right).
```

Write $`x=\mathbb E R`$ and $`B=\sum_p\mathbb E g_p=L-x`$. Since $`\sum_p\mathbb E(g_pR)=\mathbb E[(L-R)R]\le Bx`$, concavity of the logarithm bounds the sum over all primes by

```math
             \frac{L-x}{2\ln2}\ln\!\big(e(1+x/\ln2)\big).
```

The maximum over $`0\le x\le L`$ occurs at $`x\asymp L/\ln L`$, as differentiation shows. Its value is $`L(\ln L-\ln\ln L+O(1))/(2\ln2)`$. Adding the extra terms proves (1).

## What changing the Gaussian widths can buy

In the coefficient-matching argument, give the two child lattices Gaussian standard deviations $`s_1,s_2`$. Their difference uses $`S_0=\sqrt{s_1^2+s_2^2}`$, and the completed-square Gaussian on the common kernel has standard deviation $`s_1s_2/S_0`$. If the forced difference in one remaining coefficient is a multiple of $`q`$, the normalized gain from that coordinate before the matching-tail loss is

```math
        \ln\frac{\sqrt{2\pi}S_0}{\sum_{j\in\mathbb Z}
                         \exp[-q^2j^2/(2S_0^2)]}\ \le\ \ln q.
```

Poisson summation gives the inequality by retaining the zero dual frequency. Integrating the frequencies on their actual unit interval only decreases the available gain. Thus varying the child widths does not increase the logarithmic credit beyond the modulus used on that coordinate. At a node with $`a`$ matched pairs of degree-$`d`$ leaves for a common prime precision $`q`$, the corresponding bill is $`ad\ln q`$. The normalized root Gaussian in the equal-degree physical construction contributes at most $`O(dL)`$ after averaging the leaves, since the binomial leaf widths are $`O(\sqrt{n/d})`$. This gives (1) for the full standard merger certificate.

The estimate only charges congruences certified by pairs differing on a single prime axis. Congruences between different prime directions arising from the specific finite-field factorization of a polynomial, or higher divisibility arising from cancellation inside a product, are additional inputs.

If many factors share a common polynomial reduction, their product belongs to a corresponding power of the ideal generated by that polynomial and the modulus. This imposes different divisibilities on successive coefficient blocks and yields a larger entropy bound. [Merger using powers of the congruence ideal](using-powers-of-a-congruence-ideal-to-bound-every-binary-atom.md)
