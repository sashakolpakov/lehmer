# Separation of binary partitions by joint entropy

At an $n$-bit prime $p$ take any of the [exceptional vertices](the-component-graph-of-exceptional-multipliers.md#a-graph-at-one-prime). These are the $x$ of order at least $n$ in $`\mathbb F_p^\times`$ for which

~~~math
  \ln\left|\sum_{j=1}^n\{0,\ldots,\lceil e^{\sqrt n}\rceil\}
                            (x^j-x^{-j})\right|\le \tau n,
                       \qquad 0\le\tau\le0.17 .
~~~

Use the same independent fair bits $`B_j`$ for all readings
$`W_{x,m}=\sum_{j=0}^{m-1}B_j x^j`$, and put $`W_x=W_{x,n}`$. We use Shannon entropy in nats. Write $`L_x=\mathsf H(W_x)`$ and

~~~math
 \mathop{\mathrm{VI}}(x,y)=\mathsf H(W_x\mid W_y)+\mathsf H(W_y\mid W_x).
~~~

**Theorem.** Uniformly at all sufficiently large $n$, two exceptional vertices either induce exactly the same partition of the binary words or satisfy

~~~math
           \mathop{\mathrm{VI}}(x,y)>0.60(L_x+L_y).                     \tag{1}
~~~

The first alternative holds precisely for equal irreducible lift polynomials. It can also be recognized by a [rational test using separate lists of signed collisions](#a-rational-test-for-exceptional-vertices). There is no restriction on the order of $y/x$.

For any list of vertices with distinct lift polynomials let $S$ be the sum of their log Mahler measures. The joint entropy is at least $ng(S)$ with $g$ below. If $S\to0$, it is asymptotic to the sum of the marginal entropies, even for lists of growing length. This is a relative entropy estimate. It does not assert convergence of the joint law to a product in total variation.

## A projection bound at every prime

For this part the prime, length and nonzero multipliers are arbitrary. Let $I$ index a nonempty finite list. For each $x\in I$ form the real subspace

~~~math
 V_x=\mathop{\mathrm{span}}_{\mathbb R}
 \left\{v\in\{-1,0,1\}^n:\ \sum_{j=0}^{n-1}v_jx^j=0\bmod p\right\},
 \qquad
 \eta_I=\mathop{\mathrm{dist}}\left(e_0,\bigcap_{x\in I}V_x\right)^2 .
~~~

Here $`e_0`$ is the first coordinate vector. Compute the intersection after taking the individual spans. This only needs individual collision data, and $`\eta_I`$ is rational by linear algebra. Write $`\eta_x`$ for a singleton and $`\eta_{xy}`$ for a pair. Define

~~~math
 \Phi(t)=\tfrac12\big((1+t)\ln(1+t)+(1-t)\ln(1-t)\big),\qquad
 g(s)=\Phi\left(\sqrt{1-e^{-2s}}\right)
~~~

with continuous endpoint values. Put $`L_{I,m}=\mathsf H((W_{x,m})_{x\in I})`$ and $`L_{I,0}=0`$. Then

~~~math
      \boxed{\displaystyle
      \frac{L_{I,n}}n\ \ge\ L_{I,n}-L_{I,n-1}
                     \ \ge\ \Phi(\sqrt{\eta_I})\ \ge\ \eta_I/2 .}    \tag{2}
~~~

To prove it, put $`\sigma_j=2B_j-1`$ and $`Y_m=(W_{x,m})_{x\in I}`$. Given the first bit, the remaining sum in each coordinate is a translate and invertible rescaling of a fresh word of length $m-1$. Thus $`L_{I,m}-L_{I,m-1}=\mathsf I(\sigma_0;Y_m)`$. Each extra independent bit adds independent vector noise, so the increments decrease by data processing.

Let $v$ be the orthogonal projection of $`e_0`$ onto the orthogonal complement of the intersection. The scalar $R=\langle v,\sigma\rangle$ is determined by $`Y_n`$, since the difference of two bit vectors giving that same tuple belongs to every $`V_x`$. We have $`\mathbb E R^2=\mathbb E[\sigma_0 R]=\eta_I`$. Consequently for $`b=\mathbb E(\sigma_0\mid Y_n)`$, Cauchy–Schwarz gives $`\mathbb E b^2\ge\eta_I`$. The binary information identity and the expansion

~~~math
 \mathsf I(\sigma_0;Y_n)=\mathbb E\Phi(b),\qquad
 \Phi(t)=\sum_{j\ge1}\frac{t^{2j}}{2j(2j-1)}
~~~

give (2) by Jensen applied to the convex increasing function $u\mapsto\Phi(\sqrt u)$. This retains the full binary information function in the [linear prediction argument](../2026-12-23/a-strict-abel-inequality-for-the-information-between-two-bits.md#the-converse-and-the-location-of-the-mass).

In particular, if $`T=\sum_{x\in I}L_x`$, the inequality $`n\Phi(\sqrt{\eta_I})\ge (1-\delta)T`$ certifies joint entropy at least $(1-\delta)T$ directly at the prime. Conversely small joint entropy forces the first coordinate vector to lie close to the intersection. For two readings, any lower bound on $`L_{\{x,y\},n}`$ gives a lower bound on variation of information by the identity $`\mathop{\mathrm{VI}}=2L_{\{x,y\},n}-L_x-L_y`$.

## Applying the bound to distinct lifts

By the [lift bounds (1)](the-component-graph-of-exceptional-multipliers.md#lifting-an-entire-path), an exceptional vertex has a monic irreducible nontorsion unit polynomial $`P_x`$ vanishing at $x$ modulo $p$, with

~~~math
           d_x=\deg P_x\le 0.35\sqrt n,\qquad
           0\lt H_x=\ln M(P_x)\le\tau
~~~

for all sufficiently large $n$. Indeed the degree term in that bound is nonnegative. For a signed difference $A$ of degree below $n$, the absolute norm of its evaluation at a root of $`P_x`$ is at most $`n^{d_x}e^{(n-1)H_x}<p`$. If $A(x)=0\bmod p$ that norm is divisible by $p$, by the resultant. Thus every such difference is divisible by $`P_x`$ over the integers. The converse follows by reduction. This identifies the partition at every width through $n$ and shows directly that equal polynomials give identical partitions.

For distinct polynomials in $I$ put $`F=\prod_{x\in I}P_x`$, $`S=\sum_{x\in I}H_x`$. Each vector in the intersection of the $`V_x`$, viewed as a real polynomial $A$, is divisible by every $`P_x`$ and thus by $F$, by coprimality. For $A=FQ$ the unit constant term and Jensen's inequality on the unit circle give

~~~math
             |A(0)|=|Q(0)|\le M(Q)=e^{-S}M(A)
                                    \le e^{-S}\|A\|_2 .
~~~

The last norm is coefficient length by Parseval. Taking the supremum over unit vectors in the intersection bounds the length of the projection of $`e_0`$ onto it by $e^{-S}$, also true for a zero intersection. Hence

~~~math
      \eta_I\ge 1-e^{-2S},\qquad L_{I,n}-L_{I,n-1}\ge g(S),
                   \qquad L_{I,n}\ge n g(S).                        \tag{3}
~~~

There is no degree restriction on the product. The [largest-atom theorem](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) already gives the same function $g$ for min-entropy of the joint reading, since this reading is equivalent to the remainder modulo $F$. The projection proof gives the increment and the rational statistic as well. See also the [list-decoding bound for two fixed polynomials](../2026-12-12/what-one-binary-partition-determines-about-its-algebraic-sources.md#predicting-one-reading-from-another).

## A rational test for exceptional vertices

The [embedding box bound](../2026-12-12/what-one-binary-partition-determines-about-its-algebraic-sources.md#predicting-one-reading-from-another) gives $`L_x\le nH_x+d_x\ln(Cn)`$ with $C$ absolute. By the [degree estimate (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md#the-degree-and-discriminant), $`H_x\gg(\ln\ln n/\ln n)^3`$ uniformly in this range. For bounded degrees this follows by finiteness at bounded measure. Thus with $`b_n=(\ln n)^4/(\sqrt n(\ln\ln n)^3)`$,

~~~math
                    T\le nS(1+O(b_n)) .                             \tag{4}
~~~

The error is uniform in the length of the list because the same relative error applies to each summand.

For a distinct pair of polynomials $`0<S\le0.34`$. The function $g$ is concave and vanishes at zero, since with $t=\sqrt{1-e^{-2s}}$ its derivative

~~~math
             g'(s)=\int_0^1\frac{1-t^2}{1-u^2t^2}\,du
~~~

decreases. Thus $g(S)/S\ge g(0.34)/0.34>0.8$. For the strict inequality, the Taylor upper bound through degree six for $e^{-0.68}$ gives $1-e^{-0.68}>0.4933$. The first six terms of the series for $\Phi$ at $t^2=0.4933$ sum to more than $0.272$. Equations (3) and (4) now give (1) with a fixed strict margin for large $n$.

In fact, for any pair of exceptional vertices exactly one of the following holds at all sufficiently large $n$.

* Equal polynomials give identical partitions, hence equal spaces and $`\eta_{xy}=(\eta_x+\eta_y)/2`$.
* Distinct polynomials give $`\eta_{xy}>0.725(\eta_x+\eta_y)`$.

Indeed (2) gives $`\eta_x+\eta_y\le 2T/n`$, whereas (3) gives $`\eta_{xy}\ge S(1-e^{-0.68})/0.34`$ by concavity. Apply (4) and $(1-e^{-0.68})/0.34>1.45$. Each singleton statistic is positive by (3). This proves the rational test without any comparison between the labels of the two partitions.

## Relative entropy for arbitrary lists

For distinct polynomials and $S\to0$, (3) and (4) give $`L_{I,n}\sim T\sim nS`$. There is a stronger error bound. Write $D$ for the total correlation, the relative entropy of the joint law with respect to the product of its marginals. Then for absolute $c,C>0$ and sufficiently small $S$,

~~~math
  0\le D=T-L_{I,n}
          \le CnS e^{-c/S}+\sum_{x\in I}d_x\ln(Cn)
          \ll T\big(e^{-c/S}+b_n\big).                               \tag{5}
~~~

Indeed the [weighted binary atom bound (1)](../2026-12-23/weighted-binary-atoms-after-revealing-the-mask.md#a-bound-uniform-in-the-weights) applies to $F$ with unit weights, no erasures and fair bits. It gives min-entropy at least $nS(1-Ce^{-c/S})$. Subtract from the sum of the embedding bounds. For every partition of the list into two groups, their mutual information is at most $D$ by subadditivity. This estimate is relative to the full sum $T$ and may exceed the entropy of a small group.

## A test from the separate predictions of one bit

There is a second finite test that also needs no lifts. Return to arbitrary nonzero multipliers at any prime. Use the conditional means of a single sign at width $n$,

~~~math
 b_x=\mathbb E(\sigma_0\mid W_x),\qquad
 Z=\frac{\prod_{x\in I}(1+b_x)+\prod_{x\in I}(1-b_x)}2,
 \qquad
 A_x=L_x-n\mathsf I(\sigma_0;W_x)\ge0 .
~~~

Each $`b_x`$ is the signed imbalance of the first bit in the fiber of the observed value. Evaluate them all on the same random word. Then

~~~math
   \boxed{\displaystyle
         0\le D\le\sum_{x\in I} A_x+n\mathbb E\ln Z
                  \le \sum_{x\in I} A_x+n(\mathbb E Z-1).}           \tag{6}
~~~

For a pair this bounds $`\mathsf I(W_x;W_y)`$ by $`A_x+A_y+n\mathbb E[b_x b_y]`$. In particular a list with $`\sum_x A_x=o(T)`$ and $\mathbb E Z\le 1+o(T/n)$ has joint entropy $(1-o(1))T$ solely from these finite statistics.

To prove (6), the predicted probability of a sign $`s\in\{-1,1\}`$ given all readings can be taken to be $`\prod_x(1+s b_x)/(2Z)`$. The product for the actual sign is positive, so normalization is valid even for deterministic individual predictions. Expected log loss for this predictor is at least the conditional entropy of the sign. Equivalently,

~~~math
 \mathsf I(\sigma_0;Y_n)
   \ge \sum_x \mathbb E\ln(1+\sigma_0 b_x)-\mathbb E\ln Z
   =\sum_x \mathsf I(\sigma_0;W_x)-\mathbb E\ln Z .
~~~

Use $`L_{I,n}\ge n\mathsf I(\sigma_0;Y_n)`$ from decreasing increments and $\ln z\le z-1$. Applying the same calculation at every width $m$ and summing also gives $`D\le\sum_{m=1}^n\mathbb E\ln Z_m`$, with $`Z_m`$ formed from the width-$`m`$ predictions.

The first test can lose all information at unrestricted lengths. For example, at fixed odd $p$ and $n\ge p$ the space $`V_1`$ contains the coordinate differences and the sum of the first $p$ coordinate vectors, so it is the whole space. The same holds for $`V_{-1}`$ by alternating the signs. Their partitions differ already on the first two bits, and both entropies are at most $\ln p$. This example lies outside the exceptional graph. Equations (2) and (6) apply without a lift, while the uniform verification of separation here uses the lift bounds. Neither test bounds the number of exceptional vertices sharing one polynomial.
