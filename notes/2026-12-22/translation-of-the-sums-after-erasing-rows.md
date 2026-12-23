# Translation of the sums after erasing rows

Consider the [conditional row experiment](high-moments-of-rows-at-the-binary-collision-transition.md#a-narrow-transition-for-one-sum-in-the-prime-cycle). Draw the row mask, then **discard the words**. Even using fresh unconditioned bits on that mask, a change in the original row probability of order $1/L$ can change the fraction of words matchable across one translation from nearly zero to nearly one. The row of the translating position can be erased before matching.

We also prove a result for ordinary independent masks. One may prescribe a gap of order $L\ln L$ consecutive rows, or a much larger set occupying at most half the classes of one stride. The proof uses the high moments on a reserved set of classes, together with the entropy cost of deleting disjoint translates of a pattern.

## Setup and results

Let $N=qL\le n$, with $p$ an $n$-bit prime. Use powers of $`x\in\mathbb F_p^\times`$ and rows $`R_a=a+q[0,L)`$ for $`0\le a<q`$. For $A\subseteq[0,q)$ let $`\mu_A`$ be the law of the ordinary fair binary sum on those rows, and write $`c(A)=\sum_y\mu_A(y)^2`$. Use two laws of $A$,

~~~math
 \pi_z(A)=z^{|A|}(1-z)^{q-|A|},\qquad
 \nu_z(A)=\frac{c(A)\pi_z(A)}{\mathbb E_{\pi_z}c(A)},\qquad
 b=\frac1q\mathbb E_{\nu_z}|A|,\qquad
 t=\frac z{1-z},\quad \tau=-\ln(1-z).
~~~

Thus $`\nu_z`$ is the mask law conditional on a collision and $b=b(t)$ in the linked note. For a translation $y$ write

~~~math
 d_y(\mu)=\tfrac12\sum_v|\mu(v)-\mu(v-y)|,\qquad
 D_i(A)=d_{x^i}(\mu_{A\setminus\{i\bmod q\}}).
~~~

The matching fraction is $`1-d_y(\mu)`$. For a uniform binary word it is the maximum fraction pairable injectively with other words giving the prescribed change in sum. This follows by pairing the smaller of the two fibers at each output.

Assume the binary equality partition on the whole rectangle agrees with that at a nontorsion algebraic unit $\alpha$ of degree $d$ and log Mahler measure $H$. Use

~~~math
 \tfrac12\le\theta=LH\le 1,\qquad
 \frac{d\ln(6qL)}q\le e^{-L^2},\qquad
 h=\lceil B/H\rceil,\qquad h\mid q,\qquad
 \mathbb Q(\alpha^h)=\mathbb Q(\alpha),                              \tag{1}
~~~

for a sufficiently large absolute constant $B$. Take $L$ sufficiently large. Whenever the second stride is used we also require

~~~math
 h_1=\lceil (2/5)\ln L/H\rceil,\qquad
 h_1\mid q,\qquad \mathbb Q(\alpha^{h_1})=\mathbb Q(\alpha).
~~~

Under failure of uniform growth these assumptions are available at every sufficiently large bit length, with $L\to\infty$, $qL\sim n$ and order greater than $p^{1/3}$. Use the [long reductions](high-moments-of-rows-at-the-binary-collision-transition.md#the-inputs-and-the-mean) there with reduced units, rounding $q$ down to a multiple of both strides. At each fixed unit both strides are fixed before increasing the starting bit length.

**Conditional masks.** Uniformly for $1/4\le z\le 3/4$, with absolute $c,C>0$,

~~~math
 \boxed{\begin{aligned}
    \frac1q\sum_{a\lt q}\mathbb E_{\nu_z}\max_{i\in R_a}D_i(A)^2
                &\le C(z-b+e^{-cL}),
    \\ \frac1N\sum_{i\lt N}\mathbb E_{\nu_z}(1-D_i(A))
                &\le C L\ln(2L)\, b .
 \end{aligned}}                                                       \tag{2}
~~~

In particular at $\tau=\theta-4/L$ the mean matching fraction tends to zero. At $`\tau=\theta+w/h_1`$ for **any** $w\to\infty$, $`w=o(h_1)`$, it tends to one, even taking the worst site of each row. These conclusions use the second stride. At $\tau\ge\theta+\epsilon$ for fixed $\epsilon>0$, the first bound is exponentially small in $L$, with constants allowed to depend on $\epsilon$.

**Independent masks.** Use either of the pairs

~~~math
              (g,R)=(h,L)\quad\text{or}\quad
              (g,R)=(h_1,L^{1/5}\ln L).
~~~

Assume the second stride hypotheses for the second choice. Fix $`0<\eta<1/2`$. Take $z\in[1/4,3/4]$ and prescribe a set $E$ of rows with

~~~math
                   |E\bmod g|\le g/2,\qquad |E|\le e^{c_0 R}.          \tag{3}
~~~

For every prescribed set $J\subseteq[\eta q,N-\eta q)$ of at most $`e^{c_0 R}`$ positions, with probability at least $`1-e^{-c_0 R}`$ under $`\pi_z`$,

~~~math
 \boxed{\displaystyle
  \sup_{\substack{u\in\mathbb Z^J\\ \|u\|_1\le e^{c_0 R}}}
            d_{\sum_{i\in J}u_i x^i}(\mu_{A\setminus E})
                              \le e^{-c_0 R}.}                      \tag{4}
~~~

Here $`c_0>0`$ is absolute and the starting length may depend on $\eta$. The same $A\setminus E$ serves all the translations. The matching can depend on the translation. This works on **both** sides of the conditional transition. For example take $E$ to be $\lfloor g/2\rfloor$ consecutive rows and prescribe all their positions except those in the two end margins.

## The disagreement patterns before discarding the words

There is an exact companion to (2) for the two original words $X,X'$ sampled conditionally on agreement of the sums. For $I\subseteq A$, let $`w_I(A)`$ be the maximum absolute deviation from one of the probability density of their coordinatewise exclusive-or on the rows of $I$, relative to the uniform binary law on those $`L|I|`$ sites. For every integer $j\ge1$,

~~~math
 \mathbb E_{\nu_z}\sum_{I\subseteq A,\ |I|=j}w_I(A)
      =t^j\mathbb E_{\nu_z}\binom{q-|A|}{j}
                         -\mathbb E_{\nu_z}\binom{|A|}{j}.
~~~

Indeed the two original words are independent and identically distributed given their common sum and $A$. The expectation of every parity of the exclusive-or is therefore a mean of squares. By Walsh inversion the maximum deviation is attained at the zero pattern, giving $`w_I(A)=c(A\setminus I)/c(A)-1`$. Sum over $A,I$ and delete $I$ in the first term to obtain the identity.

In particular the **sum of the expected deviations divided by $q$** is exactly $(1+t)(z-b)$ for $j=1$. Let $M$ be the Hamming distance of the two words. The single-site parity expectations are nonnegative and their sum on each selected row is bounded by the sum over all nonempty parities. Consequently

~~~math
               0\le Lb-2\mathbb E[M]/q\le (1+t)(z-b).
~~~

Thus the conditional mean distance divided by $qL$ follows $b/2$ to error $O(1/L)$ throughout the transition. Neither identity needs the lift.

There is a variance consequence for the **actual distance**. Put $v=\ln t$. On any interval of length $a$ with $1/4\le z\le3/4$ suppose $b$ increases by $\Delta>0$. The endpoints then differ in mean distance by at least $q(L\Delta/2-2)$. Differentiating the mean gives $`\mathop{\mathrm{Cov}}(M,|A|)`$ since the law at fixed mask is independent of $v$. Also $`\int\mathop{\mathrm{Var}}(|A|)\,dv=q\Delta`$. Hence Cauchy–Schwarz gives

~~~math
                \max_v\mathop{\mathrm{Var}}(M)
                        \ge \frac{q(L\Delta/2-2)_+^2}{a\Delta}.
~~~

In particular on the [two-evaluation interval (7)](high-moments-of-rows-at-the-binary-collision-transition.md#two-evaluations-determined-by-the-full-count) under failure, $a=16/(L\ln L)$ and $\Delta>1/4$. Somewhere on that same interval the variance of the Hamming distance is at least $(1/256-o(1))qL^3\ln L$.

## Reserving a set of classes

A window consists of $m$ consecutive columns, with all $q$ rows and the original spacing $q$. Let $`c_m(A)`$ be the collision probability in a window and $`Y_m(A)`$ its random sum. A starting column only rescales the sum. Take $D$ to be the union of $l$ whole classes of rows modulo $g$, $g/3\le l\le g$, and assume

~~~math
                       l\tau/g\ge mH+\epsilon,\qquad 1\le m\le L
~~~

for a fixed positive margin $\epsilon$. We claim for some $`b_0>0`$ depending on the margin,

~~~math
                  \ln\mathbb E_{\pi_z}c_m(A\cap D)
                             \le -qmH+qe^{-b_0 R}.                   \tag{5}
~~~

Use the character torus at $\alpha$, which gives the same binary collisions after fixing the mask. Put $`u_i`$ equal to the product of the $m$ cosine squares of the phases in row $i$, as in the [moment bound (5)](high-moments-of-rows-at-the-binary-collision-transition.md#bounding-the-row-polynomial). For each of the $l$ classes $G$ use Hölder with exponent $l$ on the corresponding product of $`1-z+zu_i`$. Within the class all exponents lie in one progression of stride $g$. Since the degree is preserved, we can apply the [unequal moment estimate (3)](high-moments-of-rows-at-the-binary-collision-transition.md#comparing-unequal-fourier-moments) there with $B'=gH$. Expanding each factor to the $l$-th power gives

~~~math
      \mathbb E_{\pi_z}c_m(A\cap D)
           \le \left(\mathbb E\,M_{B'}(J_0)^m\right)^{q/g},
               \qquad J_0\sim\mathop{\mathrm{Bin}}(l,z).                \tag{6}
~~~

Here set $`M_{B'}(0)=1`$ and cap all the other moment bounds by one. Indeed we may omit any factors whose bounds exceed one before applying the estimate, by pointwise domination. Each of the $l$ classes contains $q/g$ rows.

Choose a sufficiently small constant $a>0$ depending on the margin. The contribution from $`J_0\le al`$ is at most $\exp(-l\tau+\epsilon g/2)$ by summing the binomial coefficients there with weights $(z/(1-z))^j\le 3^j$. For $`J_0>al`$ the second bound in the cited estimate gives

~~~math
 M_{B'}(J_0)\le e^{-B'}\exp\big(O(\exp(-c J_0 e^{-2B'}))\big).
~~~

Indeed $`J_0 e^{-2B'}\gg R`$ in each of the two choices, with constants depending on $a$ and the fixed $B$. For $`g=h_1`$ we use $B'=(2/5)\ln L+O(H)$. Since $g\ge R$, $m\le L$ and $l\tau\ge mB'+\epsilon g$, (6) proves (5).

For $g=l=h$, $m=L$ this gives exponential precision on the dense side at fixed margin. More explicitly if $\tau\ge\theta+\epsilon$, then for the pressure $P(t)$ of the linked note,

~~~math
              \tau-\theta-e^{-L^2}\le P(t)\le\tau-\theta+e^{-b_0 L}.
                                                                         \tag{7}
~~~

The lower bound uses the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) and Cauchy–Schwarz on each mask. A left secant in $\ln t$ of length $`e^{-b_1 L}`$ for small enough $`b_1>0`$, using margin $\epsilon/2$, now gives $`z-b\ll_\epsilon e^{-b_1 L}`$. Formula (5) and its proof apply on a slightly enlarged compact range of $z$ to allow this secant.

## The cost of a disjoint family of erasures

Write $`f(A)=\mathsf H(Y_m(A))`$ in nats, and take $m=\lfloor L/16\rfloor$ henceforth. Now $l\tau/g-mH\ge (\ln(4/3))/3-1/16>0$ so (5) has absolute constants. Let $\lambda$ be either $`\pi_z`$ or $`\nu_z`$ and put $`b_\lambda=\mathbb E_\lambda|A|/q`$. For **any** disjoint sets $`E_j`$ outside $D$ we have

~~~math
 \sum_j\mathbb E_\lambda\big(f(A)-f(A\setminus E_j)\big)
                  \ll q\left(z-b_\lambda+e^{-b_0 R}\right),          \tag{8}
~~~

with $`b_0`$ decreased if necessary.

In fact the left side is bounded by $`\mathbb E_\lambda(f(A)-f(A\cap D))`$. Adding independent summands increases entropy, and the increase for any given set of new rows decreases when other independent rows have already been added. The increase is the mutual information between the new summand and the enlarged sum, so this follows by data processing. Delete the sets successively.

For the first entropy use the deterministic upper bound $qmH+d\ln(6qL)$ by counting the distinct sums in the window. For the second use $`f(A\cap D)\ge-\ln c_m(A\cap D)`$ and

~~~math
       \mathbb E_\lambda\ln c_m(A\cap D)
       \le \ln\mathbb E_{\pi_z} c_m(A\cap D)
                       +\mathrm{KL}(\lambda\Vert\pi_z)
~~~

by Jensen after changing measure. The relative entropy satisfies

~~~math
         \mathrm{KL}(\lambda\Vert\pi_z)
                      \le (\tau/z)q(z-b_\lambda).                   \tag{9}
~~~

Indeed the conditional probability of retaining any row given all others is at most $z$, since convolution decreases the collision probability. The same holds when conditioning only on earlier rows. Use the chain rule and the chord bound $`\mathrm{KL}(\mathop{\mathrm{Ber}}(y)\Vert\mathop{\mathrm{Ber}}(z))\le(1-y/z)\tau`$ for $0\le y\le z$. Together with (5) this proves (8).

For $`a_j\in E_j`$ let $`T_j`$ be the maximum of $`d_{x^i}`$ on the law of $`Y_m(A\setminus E_j)`$ over positions $i$ of row $`a_j`$ in the window. On $`a_j\in A`$ the entropy drop in (8) is at least $`T_j^2/2`$. Indeed just add the single bit at a maximizing site. The increase is the mean relative entropy of two translates from their mixture and Pinsker gives the bound. Since $`T_j`$ ignores membership of $`a_j`$, conditioning on the other rows gives

~~~math
 z\mathbb E_\lambda T_j^2
        \le \mathbb E_\lambda\mathbf1_{\{a_j\in A\}}T_j^2
                          +z-\Pr_\lambda(a_j\in A).
~~~

The distinguished rows are distinct, so summing yields

~~~math
           \sum_j\mathbb E_\lambda T_j^2
                     \ll q\left(z-b_\lambda+e^{-b_0 R}\right).        \tag{10}
~~~

## Matching at a single site

Split the classes modulo $h$ into two nearly equal groups. In (10) reserve the first group as $D$ and use every row in the second group as a singleton erasure, then interchange the groups. Cover the $L$ columns by a bounded number of windows of length $m$. Adding the other columns on the available rows can only decrease total variation, by convolution. This proves the first bound of (2).

For the reverse estimate take a set $K$ of positions in $[0,N)$ with distinct binary sums and $`|K|\gg q/\ln(2L)`$. Such a set exists by the [binary Sauer bound](../2026-12-19/one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#from-the-independent-set-to-the-full-support). Indeed the [ordinary count (8)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) at $\alpha$ gives at least $e^{NH}$ sums, and the maximum independent size $r$ therefore satisfies $r\ln(eN/r)\ge NH\ge q/2$.

For any probability law $\mu$ on the cycle, and any translate $K+j$ of the indices, add independent fair bits of weights $x^i$ at these indices to an independent variable of law $\mu$. The resulting entropy is at least $`|K|\ln 2`$ by conditioning on that variable. The increase at a bit is at most $`d_{x^i}(\mu)\ln2`$. The two laws given that bit have a common mass of at least $`1-d_{x^i}(\mu)`$ by contraction under earlier convolutions. In a mixture description one can use that common part independently of the bit and disclose the bit on the remaining mass. Hence

~~~math
       \sum_{i\in K+j}(1-d_{x^i}(\mu))\le\mathsf H(\mu)/\ln2.
~~~

Sum over $`1-N\le j<N`$, allowing negative powers. Each original position occurs $`|K|`$ times. Use $`\mu=\mu_A`$ and $`\mathsf H(\mu_A)\le L|A|\ln2`$. Deleting the row only decreases the matching fraction. Taking expectations proves the second bound of (2).

For the stated limiting conclusions at $`\tau=\theta+w/h_1`$ use the [right side of the transition](high-moments-of-rows-at-the-binary-collision-transition.md#the-inputs-and-the-mean), which gives $z-b=o(1)$. At $\tau=\theta-4/L$ use instead a right secant of length $`1/h_1`$ in $\ln t$. Since $d\tau/d\ln t=z\le1$, the [upper bound (1)](high-moments-of-rows-at-the-binary-collision-transition.md#a-narrow-transition-for-one-sum-in-the-prime-cycle) there and $P(t)\ge0$ give

~~~math
               b\ll h_1 2^{-L}+e^{-4h_1/L}
                 \ll h_1 2^{-L}+L^{-8/5}.
~~~

This is $o(1/(L\ln(2L)))$, as required.

## Prescribed gaps on an independent mask

Fix $i\in J$ and enlarge $E$ by its row to obtain $`E^*`$. Consider the length $qm$ segments $[s,s+qm)$ containing $i$ inside $[0,N)$, with $s$ a multiple of $g$. Their possible starts before the divisibility restriction form an interval of at least $\eta q-1$ integers. Keep a subinterval of length at most $q$ giving $`\gg_\eta q/g`$ distinct offsets modulo $q$. For each such start consider the erasure $`E_s=E^*-s`$ on the cyclic group of offsets and the position $`i_s=i-s`$ in the initial window. All the erasures avoid the same union $D$ of whole classes modulo $g$ of size at least $q/3$, by (3) and $g\mid q$.

Greedily retain $`\gg_\eta q/(g|E^*|^2)`$ disjoint erasures, since an intersection requires a difference of offsets in $`E^*-E^*`$. Use (10) on these sets with distinguished positions $`i_s`$ and $`\lambda=\pi_z`$. At some deterministic start $s$,

~~~math
          \mathbb E_{\pi_z}
                d_{x^{i_s}}(\mathcal L(Y_m(A\setminus E_s)))^2
                         \ll_\eta g |E^*|^2 e^{-b_0 R}.              \tag{11}
~~~

Here $\mathcal L$ means the sum law at the given mask. Translate the entire window forward by $s$, multiplying all sums by $x^s$. Each window row moves into a single original row and the permutation of row offsets preserves the independent mask law. The omitted rows now include $E$ and the target row. Adding all remaining available bits decreases total variation. Thus (11) bounds $`\mathbb E_{\pi_z} d_{x^i}(\mu_{A\setminus E})^2`$ as well. The existence of a suitable window may be proved separately for every $i$.

Choose $`c_0>0`$ sufficiently small compared with $`b_0`$, for instance $`b_0/20`$. By (3), Markov's inequality and the union bound, with probability at least $`1-e^{-c_0 R}`$ every one of the $`|J|`$ distances is at most $`e^{-2c_0 R}`$. The triangle inequality and translation invariance give (4), including arbitrary signs and repetitions.

Thus the ordinary matching estimate continues to hold when the collision-conditioned masks at the same input have almost no matching. It remains open to exclude this change of behavior uniformly in the powers. The estimates above do not establish the required upper bound on the conditional variance.
