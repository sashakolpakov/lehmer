# The transition with both sample counts fixed

For a list of elements in any finite abelian group, compare an ordinary random weight and a signed sum of two such weights. Each carries one fair bit. We prove that when the two give nearly the same information at an intermediate level in a Poisson experiment, the **total count alone** predicts the outcome of a fresh test. The prediction holds even after prescribing the two counts separately at distances of order the square root of the total mean.

## Statement

Use any nonempty finite list $y$. An ordinary weight is $`y_i`$ at a uniform position. A pair weight is $`y_i+\sigma y_j`$ with independent uniform positions and a fair sign $\sigma$. Use independent weights and reveal all their labels. On each weight take an independent hidden fair bit. Write $G(k,l)$ for the entropy in bits of the sum given the labels, averaged over the lists, with $k$ ordinary weights and $l$ pair weights. Put

~~~math
        J_1(k,l)=G(k+1,l)-G(k,l),\qquad
        J_2(k,l)=G(k,l+1)-G(k,l).
~~~

Both are in $[0,1]$ and nonincreasing in each argument by data processing. At independent Poisson counts $K,L$ with means $a,b$ let $g(a,b)=\mathbb E G(K,L)$ and $`j_i(a,b)=\mathbb E J_i(K,L)`$. These are the two partial derivatives of $g$ by Poisson differentiation. The input list and group may vary.

**Theorem.** Write $N=a+b\to\infty$, with $a/N,b/N$ bounded away from zero. Suppose

~~~math
              j_1(a,b)\to 1/2,\qquad j_2(a,b)-j_1(a,b)\to0.          \tag{1}
~~~

At any deterministic counts with

~~~math
      k=a+O(\sqrt N),\qquad l=b+O(\sqrt N),
         \qquad |k+l-N|\ge\epsilon\sqrt N
~~~

for some fixed $\epsilon>0$, we have

~~~math
       \boxed{\displaystyle
             J_i(k,l)=1_{\{k+l\lt N\}}+o(1)
                         \qquad(i=1,2).}                            \tag{2}
~~~

The same conclusion holds in mean absolute deviation for the information density from inserting one more bit of either type. With $\Phi$ the standard normal distribution function, for fixed real $s,t$ we have

~~~math
 \begin{aligned}
      j_i(a+s\sqrt N,b+t\sqrt N)&\longrightarrow\Phi(-s-t),
      \\ \sqrt N\,\partial_a j_i(a,b),\quad
      \sqrt N\,\partial_b j_i(a,b)&\longrightarrow-1/\sqrt{2\pi}.
 \end{aligned}                                                       \tag{3}
~~~

In particular two alternative sources of an intermediate average are excluded. One cannot have a persistent intermediate value at a positive fraction of the nearby count pairs. Nor can the two counts enter the limiting decision with different coefficients. We make no assertion at a prescribed count pair on the separating line.

## The cost of an insertion on a sampled word

Write $W$ for the labels and the sampled sum $Z$, with sum law $\mu$ for these labels. Its surprise is $`C=-\log_2\mu(Z)`$. On adding a known weight $u$ with a new fair bit $B$, the increment of surprise at the new sampled sum is

~~~math
      T(u,B;W)=\log_2\frac{2\mu(Z)}
                                  {\mu(Z)+\mu(Z+(2B-1)u)} .
~~~

This is one plus the base-two log posterior probability of the actual bit given the enlarged sum and labels. Its upper bound is one. The chance of posterior probability below $z$ for the actual bit is at most $2z$ by conditioning on the observation. Thus absolute moments of every fixed order are bounded uniformly, including at any fixed counts. For fresh weights of type $i$ write $`T_i`$ for the increment and $`U_i(W)=\mathbb E[T_i\mid W]`$. Their mean at fixed counts is $`J_i(k,l)`$.

We first prove that at the Poisson counts in (1),

~~~math
    \mathbb E\left[
      \mathop{\mathrm{Var}}(T_1\mid W)+\mathop{\mathrm{Var}}(T_2\mid W)
       +(U_1-U_2)^2+\mathop{\mathrm{dist}}(U_1,\{0,1\})^2\right]\to0 .   \tag{4}
~~~

Test two fresh ordinary weights $u,v$ with bits $`B_1,B_2`$. Given the enlarged sum and the labels let $p$ be the posterior of the pair of bits. Put $`P=B_1\mathbin{\mathrm{xor}}B_2`$. Write $D$ for the mean mutual information of $`B_1,B_2`$ under $p$ and $Q$ for the mean of the two mutual informations of $P$ with each bit. The [parity identity](the-first-drop-after-replacing-single-powers-by-signed-pairs.md#a-derivative-with-a-nonnegative-correction) gives

~~~math
           j_2-j_1=Q-D,\qquad 0\le D\ll a^{-1/2}.
~~~

The last estimate holds for any independent pair background since $D$ is the change of expected ordinary information on shifting the ordinary Poisson count by one. Thus $Q+D\to0$. The only distributions where the three signs of $`B_1,B_2,P`$ are pairwise independent are the uniform law on the four outcomes and the point masses. Indeed the mean of each sign is the product of the other two, forcing all three means zero or all of modulus one. Compactness and continuity show that $p$ approaches this finite set in probability.

Under this coupling, observe three surprise increments against the **same** original noise.

* The two ordinary increments use the actual posteriors of each bit given the other and the enlarged sum.
* The pair increment uses the posterior of $`B_1`$ given $P$ and the enlarged sum. At $P=0$ its weight is $u+v$. At $P=1$ subtract $v$ and use $u-v$. Thus its conditional law given $W$ is the required one, since $P$ is fair independently of $`B_1`$.

All three increments approach the same binary decision in mean square. Near the uniform posterior the conditional probabilities approach $1/2$. Near a point mass, the actual pair is the dominant outcome with probability tending to one and all three probabilities approach one there. The uniform moment bounds allow passage to mean square. The two ordinary increments are independent given $W$, so their squared difference controls the first conditional variance. Comparing the pair increment with their common conditional mean now gives (4).

## Removing fluctuations at fixed counts

For $R>0$ fixed put

~~~math
             B_R=\{(k,l):|k-a|\le R\sqrt N,\ |l-b|\le R\sqrt N\}.
~~~

Use $`\mathbb E_R`$ for the uniform average on this box, including the sampling at the chosen counts. By Stirling, every count pair in the box has Poisson probability at least $`c_R/N`$, with the constant also depending on the lower bounds on the proportions. Hence (4) holds under $`\mathbb E_R`$ for every fixed $R$.

First we have

~~~math
          \mathbb E_R(C-G(k,l))^2=o(N).                              \tag{5}
~~~

In fact, at fixed counts the inputs consisting of one label and its bit per slot are independent. Resampling one input changes $C$ by the difference of two conditionally independent increments on the list omitting that input. The variance inequality for independent replacements therefore gives

~~~math
    \mathop{\mathrm{Var}}(C\mid k,l)
       \le k\,\mathbb E_{k-1,l}\mathop{\mathrm{Var}}(T_1\mid W)
             +l\,\mathbb E_{k,l-1}\mathop{\mathrm{Var}}(T_2\mid W).
~~~

Here two subscripts on an expectation denote prescribed counts. Averaging, the shifted boxes are covered by $`B_{R+1}`$, so (4) proves (5).

We next prove

~~~math
         \mathbb E_R(U_1(W)-J_1(k,l))^2=o(1).                        \tag{6}
~~~

A small derivative of a fluctuating function need not follow from (5) alone. We use that the posteriors at two sample sizes can be compared by adding independent noise.

Fix $`0<\delta<1`$ and let $h=\lfloor\delta\sqrt N\rfloor$. Starting in the box add $h$ independent ordinary weights and bits. Denote the state and surprise after $r$ additions by $`W_r,C_r`$. Test one common fresh ordinary bit on $`W_0`$ and $`W_r`$. At fixed lists the second observation is the first plus independent noise. The expected divergence in bits of the earlier binary posterior from the later one equals the loss of information. Hence averaged over the box this expected divergence is

~~~math
       \mathbb E_R[J_1(k,l)-J_1(k+r,l)]\ll_R\delta
                          \qquad (0\le r\le h).
~~~

The bound follows by telescoping in $k$ at each $l$, since $`J_1`$ is nonincreasing and bounded by one. By Pinsker the mean squared difference of the two posterior probabilities is $`O_R(\delta)`$. The same bound holds for the probabilities assigned to the actual bit. Truncate the logarithm at $-A$ for a fixed large $A$, where the truncated function is Lipschitz on $[0,1]$. The two discarded tails have uniformly small second moments as $A\to\infty$ by the posterior tail estimate. Thus, by averaging the common test given both states,

~~~math
       \sup_{0\le r\le h}\mathbb E_R|U_1(W_r)-U_1(W_0)|^2
                                            \le \omega_R(\delta),
             \qquad \omega_R(\delta)\to0\quad(\delta\downarrow0).
~~~

On the other hand $`(C_h-C_0)/h`$ differs from the average of $`U_1(W_r)`$ over $`0\le r<h`$ by an error of mean square $O(1/h)$, since the centered increments are martingale differences with bounded second moments. By (5) on $`B_{R+1}`$ the same secant differs from $(G(k+h,l)-G(k,l))/h$ by $o(1)$ in mean square at fixed $\delta$. The best mean square approximation of $`U_1(W_0)`$ knowing the counts alone is $`J_1(k,l)`$. Now let $\delta$ decrease to zero to get (6).

Together (4) and (6) imply

~~~math
      \mathbb E_R\left[\mathop{\mathrm{dist}}(J_1(k,l),\{0,1\})^2
                             +|J_1(k,l)-J_2(k,l)|^2\right]\to0.     \tag{7}
~~~

Thus the binary decision is already visible in the two counts, on average over every fixed box.

## Why only the total matters

Pass to a subsequence on which $a/N\to\alpha$ and $b/N\to1-\alpha$, with $`0<\alpha<1`$. View $`J_i`$ as step functions in coordinates

~~~math
                  u=(k-a)/\sqrt N,\qquad v=(l-b)/\sqrt N
~~~

by extending from each grid point to the cell above and to the right. On every compact rectangle the two functions are bounded and nonincreasing in each variable. They admit a further subsequence converging in local $L^1$. For example approximate by their averages on a fixed mesh. The upper and lower sums on a square differ by $`O_R(\text{mesh size})`$ by telescoping first in one direction and then the other. Extract on successively finer meshes and larger squares. By (7) the two limits coincide and their common value $f$ is binary almost everywhere.

The identity of mixed differences is exact,

~~~math
             J_1(k,l+1)-J_1(k,l)=J_2(k+1,l)-J_2(k,l).
~~~

Multiply by a smooth compactly supported test function on the grid and sum by parts, dividing each difference by the mesh size and weighting by cell area. The limiting distributional equality is $`\partial_v f=\partial_u f`$. Thus $f$ depends only on $u+v$. For example, smooth by convolution with a nonnegative smooth approximate identity. Each smoothing has derivative zero along $(1,-1)$ and is nonincreasing in each coordinate. Passing to the limit, $f$ is almost everywhere a nonincreasing function of the sum. Since it is binary it equals $`1_{\{u+v<c\}}`$ almost everywhere for some possibly infinite $c$.

Off the separating line convergence holds at **every** approaching sequence of grid points, uniformly on compact sets separated from the line. Indeed sandwich by averages on small boxes diagonally above and below, using monotonicity. The joint Poisson central limit theorem gives independent normal limits of variances $\alpha$ and $1-\alpha$ for the two scaled counts. Their sum has variance one, so (1) gives $\Phi(c)=1/2$. This forces $c=0$ on every subsequence, proving (2). The information density assertion follows as well. When $`J_i\to1`$ the increment is at most one with mean tending to one. When $`J_i\to0`$ the tested posterior converges to the fair law in probability by Pinsker and the uniform moment bound applies.

Shifting the two means by $s\sqrt N,t\sqrt N$ shifts the normal sum by $s+t$, giving the first limit in (3). For the derivative in $a$, Poisson differentiation gives

~~~math
        \sqrt N\,\partial_a j_i
                 =\mathbb E\left[\frac{\sqrt N(K-a)}a J_i(K,L)\right].
~~~

The prefactor has bounded second moment. For the limiting independent normals $U,V$ the limit is $`\mathbb E[U1_{\{U+V<0\}}]/\alpha=-1/\sqrt{2\pi}`$ by conditioning on their sum. The other derivative follows in the same way.

## A direct test with subset counts

At fixed $k,l$ form the average $A$ of the capped ratios $`\min(1,\mu(Z+y_i)/\mu(Z))`$ over the original positions. Its expectation is the overlap of a fresh ordinary translate with the noise law, averaged over lists and positions. It is also the expectation of twice the smaller posterior probability in the single-bit test. By (2) this gives

~~~math
                A=1_{\{k+l>N\}}+o(1)
                       \quad\text{in mean absolute deviation}       \tag{8}
~~~

on the same separated count pairs. Indeed binary entropy is at least twice the smaller probability, and entropy tending to one forces both probabilities towards $1/2$. Equivalently, in the Poisson experiment $A$ differs in mean absolute deviation by $o(1)$ from $`1_{\{K+L>N\}}`$, since a shrinking strip around the line has arbitrarily small limiting mass.
