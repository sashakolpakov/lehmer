# Matching at half the positions and the entropy of 210 roots

Let $p$ be an $n$-bit prime and let $x$ have order $r\ge n$. Take exactly $k=\lfloor n/2\rfloor$ positions uniformly in $`\{1,\ldots,n-1\}`$. On that set, match subsets to distinct subsets whose sums are larger by $1$ in the prime field. Write $`d_k`$ for the expected fraction left unmatched under a maximum matching. Put $`h_n`$ equal to the smallest positive log Mahler measure of an algebraic unit of degree at most $n$.

## A single test with no sampling parameter

**Theorem.** Uniform exponential growth of the original binary sums is equivalent to an absolute positive lower bound on $`d_{\lfloor n/2\rfloor}`$ at every sufficiently large eligible input.

More precisely, on **any** sequence where $`d_{\lfloor n/2\rfloor}\to0`$, one necessarily has $r/n\to\infty$ and

```math
      \boxed{\displaystyle
       d_{\lfloor n/2\rfloor}
          \ge \left(\sqrt{8/\pi}-o(1)\right)
                         \sqrt{\max\{h_n,2\ln p/r\}}.}                \tag{1}
```

For every fixed $C$ the unmatched fraction therefore stays uniformly positive for $n\le r\le Cn$. Without restricting $r$, the [degree estimate (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md#the-degree-and-discriminant) gives the unconditional bound

```math
     d_{\lfloor n/2\rfloor}\gg
          \max\left\{\left(\frac{\ln\ln n}{\ln n}\right)^{3/2},
                                    \sqrt{n/r}\right\}.
```

A fixed positive bound with unbounded $r/n$ is still open.

For the proof use the notation of [the bounded-order criterion](when-one-step-matching-can-saturate-at-bounded-order-ratios.md#the-limiting-criterion). It suffices to prove the strict inequality

```math
           \boxed{\displaystyle
           h_{210}(1,1/2)<0.28068<0.28072\lt b=e^{-\gamma}/2 .}          \tag{2}
```

Indeed $210$ is a primorial. By monotonicity in relative width, (2) excludes every subsequence with $`d_k\to0`$ and $n/r$ tending to a positive limit. At $r/n\to\infty$ use the [small-deficit theorem (1)](a-lower-bound-for-every-small-endpoint-deficit.md#the-lower-bound), proving (1). The same proof works for $k/n\to c$ with $`0<c\le 1/2+1/20000`$, with coefficient $2/\sqrt{\pi c}$, since $`h_{210}`$ is $\ln2$-Lipschitz in density.

If the unmatched fraction tends to zero then (1) forces $`h_n\to0`$, which rules out uniform exponential growth by the [ordinary minimum argument](../2026-12-19/a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths). Conversely, at every input the log support $S$ of the full word satisfies $`S\ge(k+1)d_k^2/2`$ by the [fixed-size estimate (1)](one-endpoint-on-a-uniform-set-of-fixed-size.md#the-fixed-size-estimate). This proves the equivalence.

There is a sharpness statement. Under failure of growth, on a set of dyadic indices $j$ of density one, with $n=2^j$,

```math
       \min_{p,x} d_{\lfloor n/2\rfloor}
                    =(\sqrt{8/\pi}+o(1))\sqrt{h_n} .                 \tag{3}
```

The minimum ranges over eligible inputs of that bit length. For the upper bound take a pair minimizing $S$ and use the [ordinary minimum comparison](../2026-12-21/one-random-set-of-powers-for-all-ideal-quotients.md#at-a-single-prime) and the [fixed-size asymptotic (6)](one-endpoint-on-a-uniform-set-of-fixed-size.md#the-sharp-profile-near-the-minimum). The lower bound follows from (1) at pairs minimizing the unmatched fraction. The two minima need not use the same input.

## An entropy inequality for a rectangular array

Work at density one half, with all masks known. Let $X$ be the sum of the fair bits at the retained sixth roots of unity. Write $H$ for its entropy conditional on the mask. Take independent copies $`X_1,\ldots,X_q`$ including independent masks. Define

```math
   L_q=\mathsf H(X_1,\ldots,X_q\mid
                   (X_i-X_1)_{i>1},\ \text{all masks}).
```

Thus $`L_q`$ measures the uncertainty in the common translation after all differences are known. We have

```math
      210 h_{210}(1,1/2)\le 35H-7L_5-5L_7+L_{35}.                    \tag{4}
```

Indeed write the roots of order dividing 210 as the products of sixth, fifth and seventh roots. The masked sum has the form

```math
           Z=\sum_{i=0}^4\sum_{j=0}^6\zeta_5^i\zeta_7^j X_{ij},
```

where the 35 entries are independent copies and the two displayed roots are primitive. Let $U$ record differences within each of the seven columns and $V$ differences within each of the five rows. Work conditionally on all masks. Each of $U,V$ separately determines $Z$ since the corresponding sum of roots is zero. Hence $\mathsf H(Z)\le\mathsf I(U;V)$. The entropies of $U,V$ are $`35H-7L_5,35H-5L_7`$ respectively. Together they determine all differences in the connected array, giving joint entropy $`35H-L_{35}`$. This proves (4). The last term accounts exactly for the overlap of the two losses.

## A lower bound using only six directions

Identify the six directions with

```math
             e_0=(1,0),\ e_1=(1,1),\ e_2=(0,1),
                    \quad e_{i+3}=-e_i\quad(0\le i<3).
```

These coordinates use a basis at angle $120$ degrees. Write $\mu$ for the law of $X$ given its mask, and similarly $`\mu_j`$ for the copies. For a lattice point $v$ set

```math
          R_v=\prod_{j=1}^q\frac{\mu_j(X_j+v)}{\mu_j(X_j)} .
```

The conditional probability of the observed tuple given its differences is $`1/\sum_v R_v`$. Consequently $`L_q=\mathbb E\ln\sum_v R_v`$.

Keep $v=0$ and the six nearest neighbors. Put $`A_q=\mathbb E\ln(1+R_{e_0})`$ and $T(a,b)=\ln(1+ab/(1+a+b))$. Symmetry and the first two terms of inclusion-exclusion give

```math
      L_q\ge 6 A_q-\sum_{0\le i\lt j\le5}
                        \mathbb E T(R_{e_i},R_{e_j}).                \tag{5}
```

For nonnegative $`a_i`$, apply the two-term union lower bound to independent events of probabilities $`1-e^{-t a_i}`$, then integrate with measure $`e^{-t}\,dt/t`$. Each singleton integrates to $`\ln(1+a_i)`$, and each pair to $`T(a_i,a_j)`$, by integrating exponential differences. This also proves (5) if some ratios vanish.

For separations $j=2,3$ around the hexagon, $T(a,b)\le\sqrt{ab}/2$ by $\ln(1+y)\le y$ and $a+b\ge2\sqrt{ab}$. Define the one-copy averages

```math
 \begin{aligned}
   B_j&=\mathbb E_{\rm mask}\sum_{y:\mu(y)>0}
                 \sqrt{\mu(y+e_0)\mu(y+e_j)},\quad j=2,3,
   \\ C&=\mathbb E_{\rm mask}\sum_y
             \big(\mu(y)\mu(y+e_0)\mu(y+e_1)\big)^{1/3}.
 \end{aligned}
```

For the six pairs of separation two and the three opposite pairs the individual bounds are $`B_2^q/2`$ and $`B_3^q/2`$. Multiplying by the mass of the observed tuple cancels the denominators on its support. The sums restricted to that support then factor over the independent copies.

For adjacent pairs we claim the sharper individual bound $\ln(4/3)C^q$. At fixed masks write $a,b',c'$ for the tuple masses at three points obtained from a tuple by common translations $`0,e_0,e_1`$. On averaging over masks and summing over tuples we may use each of the three vertices as base and average the results. Indeed translating the summation variable and rotating or reflecting the directions preserves the averaged expression since the other two displacements form an adjacent pair. The sum over the three choices before division by three is

```math
 \begin{aligned}
   \sum_{\rm cyc} aT(b'/a,c'/a)
     &=\int_0^\infty
         (1-e^{-at})(1-e^{-b't})(1-e^{-c't})\,\frac{dt}{t^2}
     \\ &\le 3\ln(4/3)(ab'c')^{1/3}.
 \end{aligned}
```

The identity follows by integration by parts and the same exponential differences as above. Terms with zero mass are defined by continuity. Apply Hölder to the three factors, evaluating the identical-factor integrals by the equality at three equal arguments. The average of the summed geometric means factors over the $q$ copies, proving the claim. Thus

```math
    L_q\ge 6A_q-6\ln(4/3)C^q-3B_2^q-\tfrac32 B_3^q .               \tag{6}
```

## Small finite sums and a rational certificate

The [integer certificate](verify_half_mask_210.py) uses these strict bounds.

```math
 \begin{aligned}
       H&<1.715036,\quad C<0.378,\quad B_2<0.206,\quad B_3<0.127,
       \\ 6A_5&>0.143899,\qquad 6A_7>0.037707,\qquad L_{35}<10^{-6}.
 \end{aligned}
```

Here are the finite sums to reproduce them. Group the sites into opposite pairs on the axes $(1,0),(0,1),(-1,-1)$. Given the mask, reverse the negative bits and absorb the known translation. Each of the three directions has independently $i,j,k$ retained bits respectively with counts distributed as $`\mathop{\mathrm{Bin}}(2,1/2)`$. The multiplicity $m(y)$ of a point is the sum of

```math
     \binom{i}{a}\binom{j}{b'}\binom{k}{c'}
               \quad\text{over }(a-c',b'-c')=y .
```

Set $w=\binom2i\binom2j\binom2k 2^{6-i-j-k}$. The probability of this count triple and point is $w m(y)/4096$. This gives $H=3\ln2-\mathbb E\ln m(y)$, and for $`B_2,B_3,C`$ simply use multiplicities in the respective formulas with weight $w/4096$. For $`A_q`$, tabulate each pair $`(m(y),m(y+e_0))`$ of positive multiplicities with weight $w$, adding weights on repetition. Multiply $q$ independent tables componentwise, multiplying weights and combining equal pairs. A resulting pair $(a,b')$ of weight $W$ contributes $Wa\ln(1+b'/a)/4096^q$ to $`A_q`$.

For any nonzero displacement the probability that the translated point is in the same one-copy support is below $0.55$ by the same table of points. There are at most 80 possible nonzero displacements since both coordinates have range at most four. Thus the probability of ambiguity in 35 copies is at most $80(0.55)^{35}$. The differences and masks determine whether there is ambiguity, and there are at most 64 possibilities for the first point given its mask. This proves the bound on $`L_{35}`$.

For reproducibility, the certificate encloses logarithms of integers by extracting powers of two and using 19 terms of the series for $`2\mathop{\mathrm{arctanh}}`$ with argument at most $1/3$. Roots are rounded up by integer comparison. The bound on $b$ uses $`\gamma<\sum_{j=1}^{2^{17}}1/j-17\ln2`$ and a lower Taylor bound for the exponential.

Substitution into (6) gives $`L_5>0.1294`$ and $`L_7>0.0357`$. Consequently

```math
     h_{210}(1,1/2)
        \le\frac{35H-7L_5-5L_7+L_{35}}{210}
        <\frac{35(1.715036)-7(0.1294)-5(0.0357)+10^{-6}}{210}
        <0.28068.
```

This proves (2). The finite check involves distributions on six sites and their products, independent of the bit length of the prime.
