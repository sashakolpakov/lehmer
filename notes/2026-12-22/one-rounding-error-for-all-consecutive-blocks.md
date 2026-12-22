# One rounding error for all consecutive blocks

## Growth from a prescribed last block

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, with conjugates $`z_i`$, log Mahler measure $h$ and $`u_i=|\ln|z_i||`$. Let $T$ denote multiplication by $\alpha$ in the real embedding space, with each complex pair represented by one plane. Put $`v_i=T^i1`$ and

~~~math
 W_m=\sum_{i=0}^{m-1}\{0,\alpha^i\},\qquad
 S_m=\ln|W_m|,\qquad Z_m=\sum_{i=0}^{m-1}[-v_i,v_i].
~~~

Our only smallness hypothesis is on one real linear prediction at width $n\ge d$,

~~~math
      q=\min\left\{\sum_{i=1}^n c_i^2:
                    v_0=\sum_{i=1}^n c_i v_i,\quad c_i\in\mathbb R\right\}.
~~~

**Theorem.** For $q$ sufficiently small, every integer $k\ge2$ and every nonempty subset $`B\subseteq W_n`$ satisfy

~~~math
 \boxed{\begin{aligned}
 \ln \frac{|W_{(k-1)n}+\alpha^{(k-1)n}B|}{|B|}
    &\ge F_k(n)-O(d q^{1/6}),
 \\ F_k(n)&=(k-1)nh+
    \sum_{i=1}^d \ln\frac{1-e^{-knu_i}}{1-e^{-nu_i}} .
 \end{aligned}}                                                       \tag{1}
~~~

The ratio at $`u_i=0`$ is $k$. For $`B=W_n`$ the left side is $`S_{kn}-S_n`$. In particular each neutral conjugate contributes $\ln k$ to the lower bound. The error is absolute and **independent of $k$**, even for a subset with one element. At $k=2$ this extends the [single shifted sum bound](rounding-a-shifted-sum-at-every-relative-width.md#the-full-volume-factor). Below we obtain a further positive term from the entropy of a smoothed count.

For every integer $N>n$, including widths between successive multiples, one also has

~~~math
     \boxed{\displaystyle
       \ln\frac{|W_{N-n}+\alpha^{N-n}B|}{|B|}
           \ge \ln\frac{\mathrm{vol}(Z_N)}{\mathrm{vol}(Z_n)}
                        -d\ln2-O(dq^{1/6}).}                          \tag{2}
~~~

This comparison retains the angles of the conjugates. In particular, at $N=kn$ the excess of the log volume ratio above $`F_k(n)+d\ln2`$ gives an additional gain up to the same error. Neither bound provides an absolute positive lower bound for $h$.

## When the prediction is small

Let $P$ be the minimal polynomial of $\alpha$, $f(j)$ the log volume of the first $j$ coefficient shifts of $P$ with $f(0)=0$, and $E(j)=f(j)-jh$. Put $b=n+1-d$. Orthogonalizing the first shift against the other $b-1$ shifts gives exactly

~~~math
                 \tfrac12\ln(1+q)=f(b)-f(b-1).                        \tag{3}
~~~

Indeed the fitted polynomials of degree at most $n$ vanishing at all conjugates form precisely the real span of the shifts. The constant term is fixed up to sign by $`|P(0)|=1`$. Taking the squared norm of the orthogonal residual gives (3).

Here are sufficient hypotheses for $q\to0$, with no fixed-degree assumption.

* If $`S_n/n\to0`$, then $`q\ll S_n/n`$. Apply the [single-logarithm collision theorem (1)](../2026-12-21/the-collision-bound-with-a-single-logarithm.md#ordinary-collision-cost-at-the-short-length) at $n$. The negative log collision probability is at most $`S_n`$. The resulting monic multiple $G$ of $P$ has unit constant term, degree $D=o(n)$ and log volume $`O(S_n)`$ for its first $n-D$ shifts. Its increments are nonincreasing by shifting an earlier approximation. The last increment is therefore $`O(S_n/n)`$. The orthogonal residual for the first shift of $G$ gives a trial in the definition of $q$.
* More generally, if $`\lambda=m^{-1}\ln(|W_n+\alpha^m W_n|/|W_n|)\to0`$ for some $1\le m\le n$, the [short recurrence (2)](rounding-a-shifted-sum-at-every-relative-width.md#a-short-recurrence-in-both-directions) gives $q\ll\lambda+(s+\lambda)/\ln(\ln(1/\lambda)/(s+\lambda))$ with $`s=S_n/n`$.
* In terms of the polynomial alone, $h\to0$ and $n\ln(n/d)/(d\ln(2n))\to\infty$ suffice. Indeed $n/d\to\infty$. The [evaluation row bound (6)](../2026-12-19/a-quadratic-angular-bound-at-distinct-prime-ratios.md#the-angular-pairing-of-the-two-lists) and the nonzero integral discriminant give $E(b)\ll d\ln(2n)$ for $h\le1$. With $l=\lfloor b/2\rfloor$, the [additive width comparison (7)–(8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) bounds $E(b)-E(l)$ by $O(d+(E(b)+d)/\ln(b/d))$. By concavity the final increment of $E$ is at most this bound divided by $b-l$. Now use (3).

## Rounding an arbitrary prefix into the last block

Write $a=N-n$, $`A_a=\sum_{i=0}^{a-1}\{-v_i,v_i\}`$, $`Y=T^a Z_n`$ and $`\epsilon=C_0 q^{1/6}`$ with a sufficiently large absolute $`C_0`$. Take $q$ small enough that $`0<\epsilon<1/4`$. We need only

~~~math
                     (1-\epsilon)Z_a\subseteq A_a+\epsilon^2Y .        \tag{4}
~~~

In particular, the auxiliary interval has length $n$ throughout. In $\mathbb R^{a+n}$ let $`e_i`$ be the coordinate vectors and send $`e_i`$ to $`v_i`$. Use the coefficients attaining $q$ to define the kernel columns

~~~math
                   b_i=e_i-\sum_{j=1}^n c_j e_{i+j}
                                 \quad(0\le i\lt a).
~~~

All positions fit, including $i=a-1$, and the columns together with $`e_a,\ldots,e_{a+n-1}`$ form a triangular basis.

For completeness use the [rounding step (3)](rounding-a-shifted-sum-at-every-relative-width.md#rounding-up-to-the-edge-of-the-cube) with its notation for admissible matrices. Start with the open box in this basis, with radii $\epsilon^{-2}$ on the kernel columns and $\epsilon^2$ on the last $n$ columns. Its image lies in $\epsilon^2Y$. Product cosines admit the matrix

~~~math
      P_a=\frac{4}{\pi^2}\left(\epsilon^{-4}\sum_{i\lt a} b_i b_i^{\mathsf T}
                            +\epsilon^4\sum_{j\ge a}e_j e_j^{\mathsf T}\right).
~~~

Process the directions $`e_i`$ for $i=a-1,\ldots,0$. Before step $i$ the matrix is $`P_{i+1}=P_a+c_*\epsilon\sum_{i<j<a}e_j e_j^{\mathsf T}`$ for the absolute $`c_*>0`$ of that step. The formula for $`b_i`$ gives

~~~math
       e_i^{\mathsf T}P_{i+1}^{-1}e_i
             \le \frac{\pi^2}4\epsilon^4
                 +\frac{q}{c_*\epsilon}+\frac{\pi^2 q}{4\epsilon^4}.
~~~

Indeed the right side bounds the squared coefficient cost of expressing $`e_i`$ in the displayed columns scaled by the square roots of their weights. Since $`q=\epsilon^6/C_0^6`$, this is at most the required small absolute multiple of $\epsilon^2$. The final centrally symmetric open set contains zero. Inserting the reserved intervals in forward order and taking images gives (4).

## Superlevel sets of the count

Change bits to signs by putting $`B'=2\cdot B-\sum_{j<n}v_j`$ and $D=T^a B'$, where $2\cdot B$ denotes scalar multiplication. Thus $D\subseteq Y$, $`|D|=|B|`$ and $`|A_a+D|=|W_a+\alpha^a B|`$. For integers $t\ge1$ put

~~~math
 \begin{aligned}
 U_t&=\left\{x:\sum_{b\in D} 1_{\epsilon Y}(x-b)\ge t\right\},
 \\ V_t&=\left\{x:\sum_{b\in A_a+D}
                1_{(\epsilon+\epsilon^2)Y}(x-b)\ge t\right\}.
 \end{aligned}
~~~

These are finite unions of compact polytopes. For a given $`z\in(1-\epsilon)Z_a`$ choose one rounded value using (4). Adding it to the $t$ different witnesses at $`x\in U_t`$ gives $t$ different witnesses at $x+z$. Hence

~~~math
           U_t\subseteq(1+\epsilon)Y,\qquad
           V_t\supseteq U_t+(1-\epsilon)Z_a.                          \tag{5}
~~~

Write $`w_t=\mathrm{vol}(U_t)/\sum_l\mathrm{vol}(U_l)`$, ignoring zero weights. Integrating the counts gives

~~~math
     \frac{|W_a+\alpha^a B|}{|B|}
      \ge (1+\epsilon)^{-d}
            \sum_t w_t\frac{\mathrm{vol}(V_t)}{\mathrm{vol}(U_t)}.      \tag{6}
~~~

The inequality allows levels of $`V_t`$ beyond the last positive-volume level of $`U_t`$.

For (2) take $`C=(1-\epsilon)Z_a`$. The volume inequality

~~~math
       \mathrm{vol}(C+Y)\,\mathrm{vol}(U_t)
               \le\mathrm{vol}(C+U_t)\,\mathrm{vol}(Y-U_t)
~~~

follows by integrating the convolution of the indicators on the right. At any point $c+y$ of $C+Y$, all of $`c+U_t`$ contributes to that convolution. Since $`Y-U_t\subseteq(2+\epsilon)Y`$ and $`C+Y\supseteq(1-\epsilon)Z_N`$, (5)–(6) give (2), with exact logarithmic cost $d\ln((2+\epsilon)(1+\epsilon)/(1-\epsilon))$.

## Integer multiples and an extra entropy term

Now $N=kn$. Write $\rho=(1-\epsilon)/(1+\epsilon)$. For each level let $`Q_t`$ be the uniform law on $`U_t`$ and let $`Q=\sum_t w_t Q_t`$. The support of $Q$ lies in $(1+\epsilon)Y$. Since $`Z_a=\sum_{j=1}^{k-1}T^{-jn}Y`$, the second inclusion in (5) allows one summand of law $`Q_t`$ and further summands of laws $\rho T^{-jn}Q$, $`1\le j<k`$. Any coupling of these variables has its sum in $`V_t`$.

Order embedding blocks by increasing conjugate modulus $`r_l`$, let $`d_l`$ be their real dimensions and write $`H_l`$ for the differential entropy of block $l$ given all earlier blocks. Set

~~~math
          g_l=\rho\sum_{j=1}^{k-1}r_l^{-jn},\qquad
          p_l=\frac{g_l}{1+g_l}.
~~~

The [common-quantile argument (5)](the-volume-gain-in-a-single-shifted-sum.md#a-comparison-in-ordered-embedding-coordinates) gives

~~~math
      \ln\mathrm{vol}(V_t)\ge
          \sum_l d_l\ln\left(
             e^{H_l(Q_t)/d_l}+g_l e^{H_l(Q)/d_l}\right).
~~~

Indeed generate the summands together, using a common fresh uniform variable for all their conditional quantiles at each real coordinate. Conditional on all earlier coordinates the entropy of the sum in the next coordinate is the integral of the log of the sum of the quantile derivatives. The densities here are finite mixtures of uniform polytope laws. Their conditional quantiles are piecewise smooth with positive derivatives almost everywhere, and jumps leave gaps in the image. All prefix densities are bounded on bounded sets, giving finite log-density integrals. Conditioning on the past of the sum alone can only raise entropy. Jensen for the convex log of a sum of exponentials, first over the quantile variable and pasts, then over the coordinates in each block, proves the inequality. A scaled rotation in block $l$ for the $`j`$th additional summand adds $`d_l\ln(\rho r_l^{-jn})`$ to $`H_l(Q)`$.

The tangent inequality at equal input entropies yields

~~~math
 \ln\frac{\mathrm{vol}(V_t)}{\mathrm{vol}(U_t)}
       \ge \sum_l d_l\ln(1+g_l)
                    +\sum_l p_l\big(H_l(Q)-H_l(Q_t)\big).
~~~

Choose a discrete level $J$ of law $`w_t`$ and conditionally on $J=t$ take $X$ of law $`Q_t`$. Thus $X$ has law $Q$, or equivalently the law of a uniform element of $D$ plus independent uniform noise in $\epsilon Y$. Averaging the last display and using Jensen in (6) gives the more precise bound

~~~math
   \boxed{\displaystyle
    \ln\frac{|W_a+\alpha^a B|}{|B|}
       \ge \sum_l d_l\ln(1+g_l)-d\ln(1+\epsilon)
                    +\sum_l p_l I(J;X_l\mid X_{\lt l}).}                \tag{7}
~~~

All information terms are nonnegative. Each block of modulus at most one has $`p_l\ge\rho(k-1)/(1+\rho(k-1))`$. Thus the extra gain is at least this factor times the mutual information between the level and the projection of $X$ to all nonexpanding blocks.

Finally $`1+g_l\ge\rho\sum_{j=0}^{k-1} r_l^{-jn}`$. The product of the unscaled geometric sums over all conjugates is $`\exp F_k(n)`$, using $`\sum_{|z_i|<1}\ln(1/|z_i|)=h`$. The loss in (7) is therefore at most $d\ln((1+\epsilon)^2/(1-\epsilon))$, proving (1). In particular if the left side in (1) equals $`F_k(n)+o(d)`$ along a sequence with $q\to0$, the projection information just described is $o(d)$ uniformly in $k$.

## A volume cost on the neutral coordinates

Let $r$ count conjugates **off** the unit circle and assume $r\le d/2$. Write $`\pi_0`$ for projection onto all $d-r$ neutral coordinates, $U=(1+\epsilon)Y$, and $\mathsf h$ for differential entropy. Put

~~~math
          D_0=\ln\mathrm{vol}(\pi_0 U)-\mathsf h(\pi_0 X)\ge0,
           \qquad p_0=\frac{\rho(k-1)}{1+\rho(k-1)} .
~~~

In (7) one may **add** the term

~~~math
                     \max\left(0,p_0 D_0-2\ln\binom dr\right).         \tag{8}
~~~

Thus if $r=o(d)$ and $q\to0$, equality to within $o(d)$ of the lower bound $`F_k(n)`$ forces $`D_0=o(d)`$. For example, if a fixed positive fraction of the smoothed mass on the neutral coordinates lies in a set occupying at most $e^{-cd}$ of the projected volume, then $`D_0\gg d`$. Indeed, for mass $b$ on that set, conditioning on membership gives $`D_0\ge bcd-\ln2`$. This forces an additional gain of order $d$ when $r=o(d)$.

To prove (8), replace $Q$ in the $k-1$ additional summands of the quantile comparison by $`Q^*`$ uniform on $U$. This is allowed by (5) and adds

~~~math
          \sum_l p_l\big(H_l(Q^*)-H_l(Q)\big)
              =\sum_l (p_l-p_{l+1})
                   \big(\mathsf h(\pi_l X^*)-\mathsf h(\pi_l X)\big)  \tag{9}
~~~

to the right of (7). Here $`X^*`$ has law $`Q^*`$, $`\pi_l`$ projects onto the first $l$ blocks for $l\ge1$, and the weight after the last block is zero. The weights $`p_l`$ are nonincreasing, constant throughout the neutral blocks.

For a convex body $C$ in dimension $b$ and projection $\pi$ to $j$ coordinates, every fiber has volume at most

~~~math
                   \binom bj\frac{\mathrm{vol}(C)}
                                    {\mathrm{vol}(\pi C)} .
~~~

Indeed, from a fiber over $`x_0`$ of volume $V$, convexity gives fibers of volume at least $(1-t)^{b-j}V$ over $`x_0+t(\pi C-x_0)`$. Integrating in the radial parameter costs the factor $`j\int_0^1 t^{j-1}(1-t)^{b-j}\,dt=1/\binom bj`$ for $j\ge1$. The case $j=0$ is immediate.

At a nonzero coefficient $`p_l-p_{l+1}`$ the dimension $j$ of $`\pi_l`$ is at most $r$ or at least $d-r$. The fiber bound gives

~~~math
       \mathsf h(\pi_l X^*)\ge\ln\mathrm{vol}(\pi_l U)-\ln\binom dr
~~~

by bounding the marginal density from above. Always $`\mathsf h(\pi_l X)\le\ln\mathrm{vol}(\pi_l U)`$. If the projection includes all neutral coordinates, apply the fiber bound again, this time projecting $`\pi_l U`$ onto $`\pi_0 U`$. The conditional entropy of the remaining coordinates is at most the log of the largest fiber volume. Hence

~~~math
       \mathsf h(\pi_l X)\le
             \ln\mathrm{vol}(\pi_l U)-D_0+\ln\binom dr ,
~~~

since $\binom{j}{d-r}\le\binom{d}{d-r}$. The coefficients in (9) sum to at most one and those starting at the last neutral block sum to $`p_0`$. This proves the claimed gain by taking the better of the two comparisons.
