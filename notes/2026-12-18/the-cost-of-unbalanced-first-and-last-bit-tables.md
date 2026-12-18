# The cost of unbalanced first and last bit tables

At a fixed nonzero multiplier $x$ in any field, take independent fair bits $B_i$ and write
~~~math
   Y_r=\sum_{i=0}^{r-1} B_i x^i,\qquad s_r=\mathsf H(Y_r),\qquad
   b(r)=s_r/r,\qquad \varepsilon_i=2B_i-1 .
~~~
All entropies are in nats. We bound the part of the [first-bit test](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#a-test-on-four-integer-counts) arising from tables with a large bias or determinant. The estimate charges an entire group of widths at once.

## Bounds for a group of widths

Given $Y_{k+1}=y$, let $A=A(k,y)$ be the two-by-two table counting the words with each possible pair $(B_0,B_k)$. Write $M$ for its positive total, $D$ for its determinant and $\mathcal I(A)$ for the mutual information under the law $A/M$. For the signs at the two ends let
~~~math
 \begin{aligned}
 u&=\mathbb E(\varepsilon_0\mid Y_{k+1}=y),&
 v&=\mathbb E(\varepsilon_k\mid Y_{k+1}=y),
 \\ w&=\mathbb E(\varepsilon_0\varepsilon_k\mid Y_{k+1}=y),&
 c&=w-uv=4D/M^2 .
 \end{aligned}
~~~
Use $A_k=A(k,Y_{k+1})$ for the random table. In particular a table of size $M$ is weighted by $M/2^{k+1}$. For the rational table statistic $V$ in [equation (11) and the comparison (15)](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-determinants-measure-the-loss), the inequalities hold separately for each table,
~~~math
         \mathcal I(A)\le V(A)/M\le10\mathcal I(A).
~~~
Thus the information cost $C_n=s_n-n\mathsf I(B_0;Y_n)$ and the rational cost $R_n$ there are
~~~math
   C_n=\sum_{k=1}^{n-1}k\,\mathbb E\mathcal I(A_k),\qquad
   R_n=\sum_{k=1}^{n-1}k\,\mathbb E[V(A_k)/M_k],
~~~
where $M_k$ is the total of $A_k$. Indeed $\mathbb E\mathcal I(A_k)=i_k-i_{k+1}$ for $i_k=\mathsf I(B_0;Y_k)=s_k-s_{k-1}$, since given $B_k$ we can recover $Y_k$ from $Y_{k+1}$.

For any integer $1\le m\le n/2$ and real $T\ge1$, put
~~~math
   G_m=\{k:2m-1\le k\le\min(4m-2,n-1)\},\qquad a=512 b(m)T.
~~~
At $k\in G_m$ retain a table when
~~~math
                 |u|,|v|\le\sqrt a,\qquad |w|,|c|\le a .                \tag{1}
~~~
Write $E_k$ for failure of at least one inequality. Then
~~~math
 \begin{aligned}
  \sum_{k\in G_m}\mathbb E[\mathbf1_{E_k}\mathcal I(A_k)]
     &\le 4096\,b(m)T e^{-T},
  \\ \sum_{k\in G_m} k\,\mathbb E[\mathbf1_{E_k}\mathcal I(A_k)]
     &\le 16384\,s_m T e^{-T},
  \\ \sum_{k\in G_m} k\,\mathbb E[\mathbf1_{E_k} V(A_k)/M_k]
     &\le 163840\,s_m T e^{-T}.
 \end{aligned}                                                         \tag{2}
~~~
There is also a pointwise bound without any restriction on the table,
~~~math
                i_k-i_{k+1}\ll b(m)^2 \qquad(k+1\ge2m).                 \tag{3}
~~~

For $a\le1/16$ every retained table has positive entries. For signs $`s,t\in\{-1,1\}`$ its corresponding cell probability and its information satisfy
~~~math
      p_{st}=\frac{1+su+tv+st w}{4},\qquad
      \mathcal I(A)=\frac{c^2}{2}(1+O(a)).                             \tag{4}
~~~
Indeed $p_{st}\ge(1-2\sqrt a-a)/4$. The product probability $q_{st}=(1+su)(1+tv)/4$ differs from $p_{st}$ by $-st c/4$, so $|p_{st}/q_{st}-1|\le a/(1-\sqrt a)^2$. Expanding the relative entropy about ratio one and summing gives $(1+O(a))c^2/(2(1-u^2)(1-v^2))$, which proves (4).

## A subgaussian bound for the first sign

With $b=b(m)$ put $U=\mathbb E(\varepsilon_0\mid Y_m)$. We claim
~~~math
                  \mathbb E\exp\left(\frac{U^2}{512 b}\right)\le4.       \tag{5}
~~~
For $b>1/8$ this follows from $|U|\le1$. For smaller $b$ we extract independent fair bits of weight one from the suffix distribution. This uses the [entropy argument for disjoint sets of sites](../../research/lehmer-mahler-measure/how-slow-binary-growth-can-pass-every-local-independence-test.md#disjoint-ways-to-change-prescribed-bits-while-keeping-the-endpoint).

Color the sites $1,\ldots,m-1$ independently and uniformly with $q=\lfloor1/(8b)\rfloor$ colors. For a fixed coloring and color $h$ let $Z_h$ be the sum on that color. The average over colorings of $\mathsf I(B_0;B_0+Z_h)$ is at most $qb$. To see this let $F_r$ be the average entropy of the sum on an independently $1/q$-retained subset of the first $r$ positions, with the mask known. Its last increment is $1/q$ times the average information of the first bit added to the retained suffix. This follows by conditioning on retention of site zero and shifting the other positions by one, using $x\ne0$. These increments decrease by data processing under addition of independent sites, coupling the suffix masks by restriction. Since $F_0=0$ and $F_m\le s_m$, the claimed bound follows at $r=m$.

For each fixed coloring let $\mu_h$ be the law of $Z_h$ and $\delta_h$ its total variation distance from its translate by one. Pinsker's inequality for the two conditional laws against their average gives $\delta_h\le\sqrt{2\mathsf I(B_0;B_0+Z_h)}$. Jensen's inequality therefore supplies a deterministic coloring with
~~~math
                    \sum_h\delta_h\le q\sqrt{2qb}\le q/2 .
~~~
The color sums for this coloring are independent.

Define $\nu_h(z)=\min(\mu_h(z),\mu_h(z+1))$. The measure $(\nu_h(z)+\nu_h(z-1))/2$ is bounded above by $\mu_h(z)$ and has total mass $1-\delta_h$. Hence with probability $1-\delta_h$ one may generate $Z_h$ as an independent fair bit plus a variable of law $\nu_h/(1-\delta_h)$, and otherwise use the normalized remaining measure. Omit zero-mass alternatives. Make the choices independently across colors and independently of $B_0$.

Let $L$ count the colors supplying a fair bit. Reveal all the mixture choices and all residual variables together with the integer total of these $L$ fair bits and $B_0$. This observation determines $Y_m$, including in positive characteristic. Conditional on the choices and residuals, the posterior mean $X$ of the first sign after revealing that total is the average of $L+1$ independent fair signs by exchangeability. For $0\le t\le1$ the standard fair-sign exponential bound gives
~~~math
 \begin{aligned}
  \Pr(|X|>t)
   &\le 2\mathbb E e^{-(L+1)t^2/2}
    \le 2\exp\left(-(1-e^{-t^2/2})\sum_h(1-\delta_h)\right)
   \\ &\le 2e^{-qt^2/8}\le 2e^{-t^2/(128b)} .
 \end{aligned}
~~~
Here $1-e^{-t^2/2}\ge t^2/4$ and $q\ge1/(16b)$. The probability is zero for $t>1$. Integrating the tail gives $\mathbb E\exp(X^2/(512b))\le1+2/3$. Conditional Jensen applied to $U=\mathbb E(X\mid Y_m)$ proves (5). The same result holds for the last sign by reversing the word and multiplying its sum by $x^{1-m}$, which changes the multiplier to $x^{-1}$ and preserves $s_m$.

## Two disjoint blocks

Take $r=k+1\ge2m$. Keep $U$ from the first $m$ positions and write $V_r$ for the posterior mean of the last sign given the sum on the last $m$ positions. Given both block sums and all intervening bits, the two signs are independent with means $U,V_r$. These data determine $Y_r$. Therefore, conditionally on $Y_r$, the quantities $u,v,w,c$ are the two means, product mean and covariance of $U,V_r$. Put
~~~math
           P_r=\mathbb E(U^2\mid Y_r),\qquad Q_r=\mathbb E(V_r^2\mid Y_r).
~~~
Cauchy–Schwarz gives
~~~math
       u^2\le P_r,\qquad v^2\le Q_r,\qquad |w|,|c|\le\sqrt{P_r Q_r}.
                                                                         \tag{6}
~~~
In particular the discarded event in (2) requires $P_r>a$ or $Q_r>a$.

For (3) we have $\mathcal I(A_k)\le4P_r Q_r$ at every endpoint. If $P_r,Q_r\le1/2$, relative entropy is bounded by the chi-squared divergence $c^2/((1-u^2)(1-v^2))$, which suffices by (6). For all endpoints, conditional independence given the two blocks and intervening bits bounds the information between the signs by the information of either sign about those data under the conditional law. For the first sign the latter equals
~~~math
       \mathbb E(\psi(U)\mid Y_r)-\psi(u),\qquad
       \psi(z)=\ln2-h_2((1+z)/2),
~~~
where $h_2$ is binary entropy in nats. We have $0\le\psi(z)\le z^2$ by comparing relative entropy against the fair bit with chi-squared divergence. Thus $\mathcal I(A_k)\le\min(P_r,Q_r)$, sufficient when either second moment exceeds $1/2$. Now $\mathbb E P_r^2\le\mathbb E U^4\ll b^2$ by (5), and the same holds for $Q_r$. Taking expectations and applying Cauchy–Schwarz proves (3).

## Stopping at the first excess

For the first end, reveal the bits backwards from the observation of $Y_n$. The information available at width $r$ is
~~~math
          \mathcal F_r=\sigma(Y_r,B_r,\ldots,B_{n-1}),\qquad
          \mathcal F_n\subseteq\cdots\subseteq\mathcal F_m .
~~~
Independence of the later bits gives
~~~math
   P_r=\mathbb E(U^2\mid\mathcal F_r),\qquad
   Z_r=\mathbb E(U\mid\mathcal F_r)=\mathbb E(\varepsilon_0\mid Y_r).
~~~
The last equality uses the fact that $U$ is also the conditional mean of $\varepsilon_0$ at $\mathcal F_m$. The step from $r$ to $r-1$ reveals exactly $B_{r-1}$ in addition to $\mathcal F_r$. Thus
~~~math
   \mathbb E(\psi(Z_{r-1})\mid\mathcal F_r)-\psi(Z_r)
               =\mathcal I(A_{r-1})\ge0\qquad(r>m).                     \tag{7}
~~~

In decreasing order of $r$ stop at the first $r$ with $r-1\in G_m$ and $P_r>a$. Let $E$ be the event of a stop and $p=\Pr(E)$. The event of stopping at any specified $r$ belongs to $\mathcal F_r$. Summing over these disjoint events and using (5) with conditional Jensen gives, for $p>0$,
~~~math
      ap\le\mathbb E[\mathbf1_E U^2]\le512 b\,p\ln(4/p).
~~~
It follows that $p\le4e^{-T}$, and
~~~math
                  \mathbb E[\mathbf1_E U^2]\le2048 b T e^{-T}.           \tag{8}
~~~
Indeed $z\ln(4/z)$ increases through $4/e$ and $4e^{-T}\le4/e$. The same bound holds for $p=0$.

Every term charged to $P_r>a$ in the group occurs at or after the stop in the revealing order. By nonnegativity in (7) we may include all steps from the stop down to width $m$. On each event of stopping at $r$ the conditional expected sum of these steps given $\mathcal F_r$ is $\mathbb E(\psi(U)\mid\mathcal F_r)-\psi(Z_r)$ by telescoping. Consequently
~~~math
  \sum_{k\in G_m}\mathbb E[\mathbf1_{\{P_{k+1}>a\}}\mathcal I(A_k)]
       \le \mathbb E[\mathbf1_E\psi(U)]
       \le2048 b T e^{-T}.                                              \tag{9}
~~~
For $Q_r$ apply (9) to a tape with multiplier $x^{-1}$. For each fixed $r$, reversing the first $r$ bits and scaling the sum by $x^{1-r}$ transposes the table and sends $Q_r$ to the first-block conditional second moment at $x^{-1}$. This matches the expectations separately for each $r$, which suffices to sum them. Combining the two bounds by (6), multiplying by $k\le4m$ for the weighted sum and applying the factor ten for $V$ proves (2).

## Summing the width groups

For $n=2^j$ the $j$ groups with $m=1,2,\ldots,2^{j-1}$ running through powers of two partition $1\le k<n$. At the chosen multiplier $s_m\le s_n$, since adding independent bits cannot decrease entropy. The total discarded contribution to $R_n$ is at most
~~~math
                     163840\,j s_n T e^{-T}.                           \tag{10}
~~~
At the minimizer of the first-bit test, $s_n=S_n$, while every shorter $s_m$ still refers to that same multiplier. With $T=3\ln(2j)$, the discarded contribution divided by $S_n$ is $O(\ln(2j)/j^2)$, summable in $j$. With $T=6\ln(2j)$ the discarded contribution is $O(S_n\ln(2j)/j^5)$, summable even after multiplying by $j^3/2^j$ since $S_n\le2^j\ln2$.

In groups with $b(m)\ln(2j)\to0$ the latter choice leaves only tables whose four cell probabilities approach $1/4$. Their information is controlled by (4). The accumulated contribution of the retained tables still requires an upper bound to settle the first-bit test.
