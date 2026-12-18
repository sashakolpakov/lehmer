# One lattice drop bounds every earlier ordinary binary carry

At an arbitrary multiplier, form the least lattice costs at two successive dyadic widths. Their drop controls the expectation of the number of guesses needed to recover a half sum from the total. The same drop controls **all earlier ordinary collision carries**, despite their [failure of approximate monotonicity](one-current-binary-cut-after-removing-a-vanishing-fraction-of-words.md#an-ordinary-binary-counterexample). The leading coefficient in both upper bounds tends to one as the ordinary growth rate tends to zero. At a second fixed threshold the upper bounds have coefficient **exactly one** once the first threshold sees any relation.

## Statement in the original prime cycle

Let $p$ be an odd prime, $x\ne0$ modulo $p$, and $2m\le\lceil\log_2p\rceil$. Put $t=\ln\sqrt2$. For $w\le 2m$ let
~~~math
   \Lambda_w=\{v\in\mathbb Z^w:\ \sum_{i\lt w}v_ix^i=0\bmod p\},\qquad
   B(w)=\min_{M\subseteq\Lambda_w}
            ((w-\mathop{\mathrm{rank}}M)t+\ln\det M),
   \qquad B(0)=0.
~~~
Use Euclidean covolume and $\det 0=1$. Choose the largest-rank minimizer $M_w$. Define
~~~math
      b=B(m)/m,\qquad k=m-\mathop{\mathrm{rank}}M_m,\qquad
                     \Delta=2B(m)-B(2m).
~~~
These are finite data. For example $\exp(2B(w))$ is the minimum of $2^{w-r}\det(AA^{\mathsf T})$ over $r$ independent rows from $\Lambda_w$, and the [bounded-minors procedure](counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md) applies. By the [binary comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), $b$ is small precisely when log ordinary support per site is small.

For $1\le h\le m$ let $A,B$ denote the independent fair binary sums on the first $h$ powers, $Z=A+x^h B$, and let $c(h)$ be the probability of equality of independent copies of $A$. Put
~~~math
       C(h)=\ln\frac{c(2h)}{c(h)^2}.
~~~
Given $Z$, rank the possible values of $A$ in decreasing order of conditional probability, starting at one. Let $R_h$ be the rank of the actual value, breaking ties arbitrarily. Thus the best list of $s$ guesses succeeds with probability $\Pr(R_h\le s)$.

**Theorem.** With absolute constants, at every such prime and multiplier,
~~~math
 \boxed{\displaystyle
    \max_{1\le h\le m}
          \max\{C(h),\ \ln\mathbb E R_h,\ H(A\mid Z)\}
                      \le\Delta+O(k),\qquad
       \Delta\ge\tfrac12 k\ln(1/b)-O(k).}                              \tag{1}
~~~
The entropy uses natural logarithms. In particular for all sufficiently small $b$, the three quantities are simultaneously at most
~~~math
                       \left(1+\frac{C}{\ln(1/b)}\right)\Delta .        \tag{2}
~~~
For the [single-cut list size](one-current-binary-cut-after-removing-a-vanishing-fraction-of-words.md#an-exactly-monotone-list-size-from-the-unrestricted-words) at success probability $1/2$, the same bound applies to its logarithm with at most an additive $\ln2$. In fact for any $0<\epsilon<1$ one may achieve success at least $1-\epsilon$ with log list size at most the right side of (2) plus $\ln(1/\epsilon)$, by Markov and rounding the list size down. No comparison of two separately approximated endpoint entropies is needed. That comparison could leave an error comparable to the full endpoint cost even when the drop is small.

There is no order restriction in (1). All the upper bounds also hold for independent fair bits on **any two masks** in the two consecutive length-$`m`$ blocks, using their own sum, list and conditional entropy. In the collision ratio the denominator then uses the product of the two individual collision probabilities.

## The projected lattice for the cut

We recall the [variational properties](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Each minimizer is primitive in its kernel lattice. Every rank-$`r`$ orthogonal quotient of it has determinant at most $e^{rt}$ by comparison with the quotient's kernel. Every positive rank-$`r`$ sublattice in the orthogonal projection of the relation lattice off a greatest-rank minimizer has determinant strictly above $e^{rt}$, by lifting and the tie rule. Thus any isometric copy of a minimizer in another kernel is in that kernel's largest-rank minimizer. Otherwise projection would contract a quotient of the first lattice to a sublattice of too large a determinant. This proves uniqueness and applies to padding at either end. Moreover $B(w)\le wt\le 2mt<\ln p$. The index of $M_w$ in its saturation in $\mathbb Z^w$ is one or $p$ by primitivity in the kernel, so the determinant bound forces saturation.

In $\mathbb R^{2m}$ write $M=M_m\oplus M_m$, and let $\pi$ project orthogonally off its span. The two half kernels have the same relation lattice since $x^m$ is a unit. We have
~~~math
       M\subseteq M_{2m},\qquad
       \Gamma=\pi\Lambda_{2m},\qquad
       \Gamma_0=\pi M_{2m}\subseteq\Gamma .
~~~
These projected groups are lattices by rationality of the subspace. Write $`r=\mathop{\mathrm{rank}}\Gamma_0`$. The rank of $\Gamma$ is $2k$, and splitting the covolumes at $M$ gives
~~~math
           \ln\det\Gamma_0=rt-\Delta .                                 \tag{3}
~~~
Indeed $\det M=(\det M_m)^2$ and the intersection of its span with $\mathbb Z^{2m}$ is $M$ by saturation.

Write $`\Theta_L(s)=\sum_{y\in L}\exp(-\|y\|^2/(2s^2))`$. We claim
~~~math
                           \ln\Theta_\Gamma(1)\le\Delta+O(k).          \tag{4}
~~~
Project $\Gamma$ off $\Gamma_0$ to obtain $\Gamma_1$. This is the projection of the original kernel off $M_{2m}$. Also $\Gamma_0$ is primitive in $\Gamma$ and each orthogonal quotient of $\Gamma_0$ is an orthogonal quotient of $M_{2m}$. Thus $e^{-t}\Gamma_1$ and $`e^t\Gamma_0^*`$ are weakly stable, meaning every sublattice has determinant at least one. For the dual assertion take duals of the quotient lattices. The [stable Gaussian bound (2) and translate inequality (3)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) give
~~~math
   \Theta_\Gamma(1)\le\Theta_{\Gamma_0}(1)\Theta_{\Gamma_1}(1),
   \quad
   \ln\Theta_{\Gamma_1}(1)+\ln\Theta_{\Gamma_0^*}(1/(2\pi))\ll k
~~~
since the threshold is fixed. Poisson summation gives
~~~math
      \Theta_{\Gamma_0}(1)=
            (2\pi)^{r/2}\Theta_{\Gamma_0^*}(1/(2\pi))/\det\Gamma_0.
~~~
Using (3) proves (4).

## One decoder for every mask at the same cut

Choose arbitrary masks in the two halves of $[0,2m)$. Put independent fair bits on their union and zero elsewhere, giving a vector $U$. Let $Y=\pi U$ and $Z$ be the modular total. The value of $Y$ determines each half sum, since two integer words with the same projection differ by an element of $M$. Also $Z$ determines the coset $Y+\Gamma$ since equal totals give a difference in $\Lambda_{2m}$. To treat two contiguous blocks of length $h$ use the last $h$ sites of the first half and the first $h$ of the second, undoing the common dilation $x^{m-h}$.

Center the projection by its unconditional mean $\bar y$. Given the total, rank the points in the known coset by decreasing weight
~~~math
                            w(y)=e^{-\|y-\bar y\|^2}.
~~~
At the sampled $Y$ its rank is at most
~~~math
      T(Y)=\sum_{\gamma\in\Gamma}\frac{w(Y+\gamma)}{w(Y)}
           =\sum_{\gamma\in\Gamma}
              e^{-\|\gamma\|^2-2\langle Y-\bar y,\gamma\rangle}.
~~~
For every vector $v$ the centered fair bits and the contraction property give
$`\mathbb E\exp\langle v,Y-\bar y\rangle\le\exp(\|v\|^2/8)`$ by the hyperbolic cosine bound. Therefore
~~~math
                  \mathbb E T(Y)\le\Theta_\Gamma(1).                   \tag{5}
~~~
Skip unrealizable projections and repeated first-half values when guessing. This only decreases rank, and the optimal conditional ranking does at least as well in expectation. The conditional entropy of $Y$ is at most $\mathbb E\ln T(Y)$ by comparison with the normalized weights in its coset, hence at most $\ln\Theta_\Gamma(1)$. The entropy of the first half sum given the total is no larger. This uses the [coset entropy estimate](../../research/lehmer-mahler-measure/frobenius-reserves-and-a-contiguous-menu-on-the-surviving-power-lane.md#the-last-lane-and-its-reduction-to-the-prime-field) with the same weights controlling the expectation of the rank.

For the collision ratio use two independent words $U,U'$. The [translated binary endpoint inequality (3)](the-gaussian-bound-for-fair-binary-carries-between-consecutive-blocks.md#a-translated-endpoint-bound) gives
~~~math
      \Pr(\pi(U-U')=\gamma)
          \le\Pr(\pi(U-U')=0)e^{-\|\gamma\|^2/2}
                   \quad(\gamma\in\Gamma).
~~~
Indeed take the linear functional given by $\gamma$ and use that the sum of the squared coefficients on the mask is at most $`\|\gamma\|^2`$. A total collision requires $\pi(U-U')\in\Gamma$, while projection equality implies agreement on both halves. Summing gives the ratio at most $\Theta_\Gamma(1)$. This proves the upper half of (1).

## The drop pays for the rank

Concavity of $B(w)$ follows by placing $M_w$ on two length-$`w`$ intervals offset by one. Their intersection is admissible at width $w-1$ and their sum at $w+1$. Ranks add, and the product of the two new covolumes is at most that for the two original lattices, by projecting off the common span. Also $B$ is nondecreasing by intersecting a minimizer with the hyperplane deleting the last site. Any rank loss is one and the corresponding orthogonal quotient has length at least one by integrality of the deleted coordinate. In particular $\Delta\ge0$, and for any $1\le w\le m$,
~~~math
                          \Delta\ge B(w)-wb .                          \tag{6}
~~~
Indeed subtract the last $m$ increments through width $2m$ from the first $m$ in order. Retain just the first $w$ nonnegative differences and bound each of the subtracted increments by $b$.

We can take $b$ sufficiently small. Saturation gives $k\ge1$, and $k\le mb/t$ by integrality of the determinant. Set
~~~math
                   w=\left\lfloor\frac{tk}{4b}\right\rfloor,
                \qquad s=w-\mathop{\mathrm{rank}} M_w .
~~~
Then $w\le m/4$ and $w/k\gg1/b$. We prove
~~~math
                            B(w)\ge \tfrac k2\ln(w/k)-O(k).             \tag{7}
~~~
If $M_w=0$, then $B(w)=tw$ suffices. Otherwise the codimensions of the minimizers are nonincreasing from width $w$ onwards. Indeed the span at each later width contains both paddings of the preceding span and a nonzero finite polynomial space gains at least one dimension when joined with its shift.

Within $s$ increases in width there is a $v$ with $w\le v\le w+s$ at which the codimensions for $v,v+1$ agree. By the [consecutive shifts lemma](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), the span of $M_v$ consists of all multiples fitting width $v$ of a polynomial $P$ with $P(0)\ne0$ and degree equal to that common codimension. Since $v+1\le2w+1\le m$ its degree is at least $k$. Thus no $k$ consecutive projected coordinate vectors in the projection $\pi_w$ off $M_w$ are dependent. Such a dependence would give a nonzero polynomial in the padded span of $M_w$ of the form $T^i F$ with $\deg F<k$, impossible by divisibility by $P$.

The squared lengths of the $w$ projected coordinate vectors sum to $s$. One of the $\lfloor w/k\rfloor$ disjoint blocks of $k$ consecutive vectors therefore has sum of squared lengths at most $2ks/w$. The product of its lengths is at most $(2s/w)^{k/2}$. Extend this block to a basis of the real projected space using other projected coordinate vectors, of lengths at most one. Its volume is at least the covolume of $\pi_w\mathbb Z^w$, which is $1/\det M_w$ by saturation. Hadamard's inequality gives
~~~math
       B(w)\ge ts+\tfrac k2\ln(w/(2s))
                 \ge\tfrac k2\ln(w/k)-O(k)
~~~
since $ty-\frac12\ln(2y)$ is bounded below for $y=s/k>0$. This proves (7). Combining it with (6) and $wb\le tk/4$ proves (1) and then (2).

## Exact domination by a second fixed threshold

Write $B_a(w),M_{w,a},k_a,\Delta_a$ for the same quantities with parameter $a$ in place of $t=\ln\sqrt2$. Let $X$ be the maximum of the three carry quantities in (1), also allowing all masks at the cut. Then
~~~math
      M_{m,t}\ne0\quad\Longrightarrow\quad
                        X\le \Delta_{\ln32}.                           \tag{8}
~~~
This applies in particular whenever $b<t$. There is no error term, and (8) works for arbitrary $m$, even beyond the bit length. At the new threshold the exponential of twice each cost is again an integer obtainable by the same bounded-minors procedure, with $1024$ replacing $2$.

Put $a=\ln32$. If $B_a(m)=\ln p$, monotonicity in width and the full kernel as a competitor give $B_a(2m)=\ln p$, so $\Delta_a=\ln p$. There are at most $p$ guesses. For collisions the total match probability is at most either half match probability by convolution, and each half match probability is at least $1/p$, proving (8) in this case.

Otherwise the half minimizer at $a$ is saturated. Use $M=M_{m,a}\oplus M_{m,a}$, its projection $\pi$, and $\Gamma,\Gamma_0,\Gamma_1$ as before at threshold $a$. Only saturation of the half minimizer is needed for (3) and the decoder. In particular $X\le\ln\Theta_\Gamma(1)$. Set
~~~math
     D=\mathop{\mathrm{span}}(\pi M_{2m,t})\cap\Gamma,
                  \qquad E=\Gamma_0/D
~~~
with the orthogonal quotient metric. By inclusion of minimizers at increasing thresholds and primitivity of $\Gamma_0$, we have $D\subseteq\Gamma_0$.

The key point is that $`\mathop{\mathrm{rank}}D\ge k_a`$. Take a polynomial $F$ in $M_{m,t}$ with nonzero constant term. It exists by the [end-coordinate property](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). The $m$ copies $T^i F$ for $0\le i<m$ all lie in $M_{2m,t}$ by padding. Their first halves form a triangular matrix with nonzero diagonal, so their projections onto the first half of the projected space span that entire $k_a$-dimensional space.

Every rank-$`j`$ orthogonal quotient of $D$ has determinant at most $e^{tj}$. Indeed the corresponding projection of $M_{2m,t}$ has full rank in that quotient and factors through a contraction on an orthogonal quotient of $M_{2m,t}$. Passage to a larger lattice only decreases covolume. For $E$ the analogous bound is $e^{aj}$ by (3)'s quotient argument.

For clarity, if all rank-$`j`$ orthogonal quotients of a lattice $L$ have determinant at most $e^{sj}$ with $s\ge t$, then
~~~math
   \ln\Theta_L(1)\le -\ln\det L+
         (f+s-t)\mathop{\mathrm{rank}}L,\qquad
   f=\tfrac12\ln(2\pi)-\ln(1-e^{-\pi/(2e)})<1.8 .
~~~
Indeed $`e^s L^*`$ is weakly stable. Apply Poisson summation to $L$, then use that $`\Theta_{e^s L^*}(v)/v^{\mathop{\mathrm{rank}}L}`$ is nonincreasing in $v$ by Poisson summation. This bounds its value at $v=e^s/(2\pi)$ by that at $v=e^t/(2\pi)$. The stable Gaussian estimate at the latter parameter gives the displayed constant. For $\Gamma_1$, weak stability after division by $e^a$ gives
~~~math
       \ln\Theta_{\Gamma_1}(1)\le
          -\mathop{\mathrm{rank}}(\Gamma_1)\ln(1-e^{-1024/(4\pi e)})
               \le (f-t)\mathop{\mathrm{rank}}(\Gamma_1).
~~~

Bound the Gaussian sum by the product for $D,E,\Gamma_1$. Their ranks add to $2k_a$, and $`\ln\det D+\ln\det E=a\mathop{\mathrm{rank}}\Gamma_0-\Delta_a`$. Consequently
~~~math
  \ln\Theta_\Gamma(1)
       \le\Delta_a+(f-a)\mathop{\mathrm{rank}}D
             +(f-t)(2k_a-\mathop{\mathrm{rank}}D)
       \le \Delta_a+(2f-a-t)k_a\le\Delta_a,
~~~
as claimed. Also $\Delta_a\le\Delta+2(a-t)k$ by using the original minimizer as competitor on each half and monotonicity in the threshold at full width. Thus the exact upper bound in (8) retains the relative precision of (2).

## What the estimate controls

The estimate compares the ordinary carries to the drop itself. Even an asymptotic estimate for the entropy at each separate width would generally incur errors proportional to the endpoint cost $B(m)$, which can be much larger than $\Delta$. Here the error before absorption is proportional to the codimension and the denominator in the relative error comes from the short block in (7).

For the [ordinary carry criterion](one-ordinary-binary-carry-at-each-scale-of-the-original-prime-cycle.md) at $2^i=2m$ the numerator $M_i(x)$ is at most the left side of (1). The minimum cost $B$ is concave in width, so $2B(m)-B(2m)$ is itself nondecreasing. Thus a bound on this single increasing quantity gives a simultaneous upper estimate at every earlier cut. The argument does not prove the uniform summability of the normalized drops.
