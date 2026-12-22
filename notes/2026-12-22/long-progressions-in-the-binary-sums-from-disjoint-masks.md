# Long progressions in the binary sums from disjoint masks

## A common set of differences

For an $n$-bit prime $p$ take $x$ of order at least $n$. Put

~~~math
       Y=\sum_{i=0}^{n-1}\{0,x^i\},\qquad
       S=\ln|Y|,\quad s=S/n,\quad T=\ln(1/s).
~~~

Let $`h_n`$ be the least positive log Mahler measure of an algebraic unit of degree at most $n$. Define

~~~math
       K_0=\min\{(T^9/s)^{1/11},(h_n/s^2)^{1/4}\},\qquad K=\max\{T,K_0\}.
~~~

Let $`a_1=a_2=1`$ and $`a_i=a_{i-1}+a_{i-2}`$ for $i\ge3$. Scalar multiples of sets below are dilates.

**Theorem.** There are absolute $c,c'>0$ such that at every input of sufficiently small $s$, for $k=\lfloor cK\rfloor$, one can find $`b\in\mathbb F_p`$ and $`V\subseteq\mathbb F_p`$ satisfying

~~~math
       \boxed{\displaystyle
          b+\sum_{i=1}^k a_i V\subseteq Y,\qquad \ln|V|\ge c'S .}      \tag{1}
~~~

For every $v,w\in V$ the **same** two values can be used at each of the $k$ positions. Since the subset sums of the weights fill $`[0,a_{k+2}-1]`$ by induction, $Y$ contains

~~~math
       b+(a_{k+2}-1)w+j(v-w),\qquad 0\le j\lt a_{k+2}.
~~~

There are at least $`|V|-1`$ distinct nonzero steps. These progressions have length at least $\exp(c''K)$ for an absolute $c''>0$. They have distinct terms at a nonzero step, since $s\ge (\ln 2)/n$ gives $k=o(n)$. In particular, for $`\delta=a_{k+2}-1`$,

~~~math
       [1,\delta]\,(V-V)\subseteq Y-Y,\qquad
       \{a/b': 1\le a,b'\le\delta\}
                    \subseteq (Y-Y)^\times/(Y-Y)^\times ,             \tag{2}
~~~

where $`D^\times=D\setminus\{0\}`$. In fact $Y$ contains a translate of $jV$ for each such $j$, by using a fixed $w$ for the other weights.

Thus the [rational slopes](one-rational-slope-below-the-square-root.md#a-single-finite-field-question) include a whole initial range with common witnesses. For example, if $`h_n\ge s^{9/5}`$ this range reaches $\exp(c''s^{-1/20})$ after decreasing the constant. At inputs with $`s\le(1+\eta)h_n`$, for small fixed absolute $\eta$, the range reaches $\exp(c''T s^{-1/3})$. A stronger assertion for actual minima is proved below. None of these bounds establishes uniform exponential growth.

## The recurrence on disjoint sets of positions

For $0\le q\le1$ let $F(q)$ be the expected Shannon entropy in nats of the sum of fair bits on a random mask of the sites of density $q$. Include each site independently. The mask is known when computing entropy.

For any integer $k\ge3$ and $`0<q\le1/k`$ there is a set and translate as in (1) with

~~~math
          \ln|V|\ge F(q)-(k-1)\big(F(3q)-F(q)\big).                  \tag{3}
~~~

This is true in every abelian group and for arbitrary weights on the original sites. Independently give each site one of $k$ colors with probability $q$ each, otherwise leaving it unused. Given the coloring, use independent fair bits, and let $`X_i`$ be the sum on color $i$. The joint conditional entropy given the coloring is $kF(q)$. Record

~~~math
                 X_2-X_1,\qquad X_i-X_{i-1}-X_{i-2}\quad(3\le i\le k).
~~~

Each record has conditional entropy at most $F(3q)$, since complementing the bits on negative terms only translates the law on the union of the corresponding colors. The first record uses $F(2q)\le F(3q)$ by adding independent bits. Conditional entropy of the tuple given the coloring and all records is therefore at least the right side of (3).

Fix a coloring and record values whose conditional support has at least the exponential of this lower bound in size. Every tuple there has the form $`X_i=b_i+a_i v`$ with $`v=X_1`$, by solving forwards. Take the set $V$ of first coordinates. At color $i$ one can now realize $`b_i+a_i v_i`$ for **any** $`v_i\in V`$. Since the colors are disjoint, these choices may be made independently. Summing with $`b=\sum_i b_i`$ proves (3).

## A bound without a degree cutoff

We first obtain (1) with $T$ in place of $K$. For each position $i$ keep it, retain every other site independently with probability $z$, and let $`t_i(z)`$ be the mean square conditional prediction of its fair sign given the sum and mask. The [comparison at two densities (2)](../2026-12-21/comparing-one-bit-predictions-at-two-densities.md#a-comparison-for-arbitrary-weights) and the [endpoint bound (4)](../2026-12-21/deletions-and-disjoint-windows.md#information-from-one-color) give

~~~math
         2 F(z)\ge z\sum_i \frac{t_i(z)\ln(1/t_i(z))}{1-t_i(z)},
                \qquad z t_i(z)\le4s .
~~~

Indeed the endpoint argument on the longer interval ending or starting at the site bounds its conditional mutual information by $2s/z$, and this dominates $`t_i(z)/2`$. The derivative $F'(z)$ sums those mutual informations, each at most $`t_i(z)`$ by the relative entropy bound by chi-square divergence. Consequently

~~~math
            0\le z F'(z)\le 4S/T
                      \qquad (s^{1/4}\le z\le1)
~~~

for small $s$. By the [binary atom estimate (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), $F(1)\ge S/96$. Take $k=\lfloor cT\rfloor$ and $q=1/k$. Then $F(q)\ge S/96-O(S(\ln T)/T)$ and $F(3q)-F(q)\le4S(\ln3)/T$. This proves the assertion for small enough $c$.

## A short recurrence for the entropy increment

It remains to handle $`K_0\ge T`$. In this section take $`3\le k\le c K_0`$, with the absolute $c$ sufficiently small, and $q=1/k$. Thus $q\ge s^{1/10}$ for small $s$. Define

~~~math
            \epsilon=\max\left\{\frac{s^{1/10} k^{1/10}}{T^{9/10}},
                                        \frac{k s}{\sqrt{h_n}}\right\}.
~~~

Since $`k\le c K_0`$, we have $`\epsilon\le c^{1/10}/K_0`$. We will obtain

~~~math
       F(3q)-F(q)\ll S\epsilon,\qquad
               S-F(q)\ll S T\epsilon.                        \tag{4}
~~~

The point of comparing two thinnings is to avoid multiplying the first error by $T$.

For width $j$ let $`\Lambda_j`$ be the kernel on $\mathbb Z^j$ of evaluation at $x$. Write $`M_j(\lambda)`$ for the greatest rank minimizer of

~~~math
           \ln\det M+\lambda(j-\mathop{\mathrm{rank}}M),
                                  \qquad M\subseteq\Lambda_j,
~~~

where the determinants are covolumes in the spans. Set $u=\ln\sqrt2$. The minimum at $n,u$ is at most $48S$ by the binary atom estimate. The [exact lift (2)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) gives a nontorsion unit with the same minimizing lattices through width $n$ at all thresholds in $[0,u]$. Its native log count at $n$ is at most $96S$ by the same atom estimate. Thus at every $j\le n$ its log count $`S'_j`$ is at most $96S$.

For a sufficiently large absolute constant $A$ put

~~~math
              m_0=\lfloor qn/(A T)\rfloor,\qquad
                          \lambda=10^7 S/m_0 .
~~~

We have $`m_0\to\infty`$, $\lambda\ll sT/q=o(q/T)$ and $`\lambda<u`$. For $`m_0\le j\le 2m_0`$ the codimension of $`M_j(\lambda)`$ is at most

~~~math
                           C S\epsilon.                            \tag{5}
~~~

Indeed, apply the [lattice cost theorem (1)](../2026-12-21/the-lattice-cost-of-ordinary-sums-below-the-square-root-of-the-degree-bound.md#a-comparison-at-the-original-width) at the lifted unit. With $`s'_j=S'_j/j`$ we have $`10^4s'_j\le\lambda`$, $`\ln(1/s'_j)\gg T`$ and

~~~math
        \min\{(s'_j)^{-1/5},h_j/(s'_j)^2\}
            \gg_A \min\left\{\left(\frac q{sT}\right)^{1/5},
                                  \frac{h_n q^2}{s^2T^2}\right\}
            =\frac1{(T\epsilon)^2}
~~~

by $`h_j\ge h_n`$. Take the integer parameter of that theorem to be the floor of a sufficiently small multiple of $(T\epsilon)^{-2}$ depending only on $A$. It is above the required constant threshold by choosing $c$ small after $A$, since $T\epsilon\le c^{1/10}$. Bound the excess there by $96S$. This gives (5) with constants independent of $c$.

The bound (5) is $`o(m_0)`$ since $s T\epsilon/q\le s/q$. The codimension is nonincreasing here by padding and shifting, and it is positive since full rank costs at least $\ln p>48S$. Thus it takes the same value $d$ at some consecutive $m,m+1$ in this interval. By the [consecutive-width argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), $`M_m(\lambda)`$ consists of all fitting multiples of a primitive integral polynomial $Q$ of degree $d$, nonzero constant term and $Q(x)=0$. The saturation needed there follows from the cost bound $`48S<\ln p`$, using monotonicity in width and threshold. The shift determinant has logarithm at least $(m-d)\ln M(Q)$ by Jensen applied after orthogonalization, and at most $48S$. Thus $Q$ is monic up to sign with unit constant term for small $s$.

Write $`T_j`$ for the lattice of fitting multiples of $Q$ at each width $j\ge m$. At width $m$ every orthogonal quotient of $`T_m`$ of rank $r$ has determinant at most $e^{\lambda r}$ by testing its kernel in the minimization. In particular, projecting the shift with last entry one off the other shifts leaves that entry one with the remaining squared length at most $e^{2\lambda}-1$. The analogous assertion holds at the first entry. At width $n$ let $P$ be orthogonal projection onto $`D=(\mathop{\mathrm{span}}T_n)^\perp`$. By placing an interval of length $m$ with the given site as an endpoint, we obtain

~~~math
                   \|P e_i\|^2\le e^{2\lambda}-1\ll\lambda
                                      \qquad(0\le i\lt n).              \tag{6}
~~~

## Entropy after projection to a quotient lattice

Use the full lattices in the $d$-dimensional space $D$ given by

~~~math
          L=P\mathbb Z^n,\qquad J=P\Lambda_n,\qquad
          \Theta_B(w)=\sum_{v\in B}\exp(-\|v\|^2/(2w^2)).
~~~

Since $`T_n`$ is saturated and contained in $`\Lambda_n`$, a reading is equivalent to the projected word modulo $J$, and $`\det L=1/\det T_n`$ by basis completion.

For $w\ge\sqrt q$,

~~~math
                    \ln\Theta_L(w)\le
                       \ln\det T_n + d\ln w+O(d).                    \tag{7}
~~~

Indeed $L^\vee=D\cap\mathbb Z^n$. Each rank-$`r`$ sublattice of this dual has determinant at least $(C\lambda)^{-r/2}$. Choose $r$ coordinates giving a nonsingular minor of an integral basis matrix of the sublattice. That minor has absolute value at least one, and the coordinate map on its real span has volume factor at most $(C\lambda)^{r/2}$ by (6) and Hadamard. Thus $`\sqrt{C\lambda}\,L^\vee`$ is weakly stable, meaning each sublattice has determinant at least one. By Poisson summation

~~~math
          \Theta_L(w)=(\sqrt{2\pi}w)^d(\det T_n)
                                  \Theta_{L^\vee}(1/(2\pi w)).
~~~

The last factor has log at most $O(d)$ by the [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice), since $\lambda/w^2=o(1)$.

For the shortest norm $`|y|_J`$ in a class $y$ of $L/J$,

~~~math
            \sum_{y\in L/J}e^{-|y|_J^2/(2w^2)}
                        \le \Theta_L(w)/\Theta_J(w).
~~~

This follows by summing the Gaussian on each class from a shortest representative and pairing opposite vectors of $J$. The same bound holds for classes in any translate of $L$ modulo $J$, since the Gaussian sum over the translate is at most the centered sum by Poisson summation.

For $z=q,3q$ project the masked word after centering each active bit at $1/2$, obtaining $U$. Given the mask, $U$ belongs to a translate of $L$, and $U\bmod J$ is equivalent to the observed sum. Averaged over the mask we have $`\mathbb E\|U\|^2=zd/4`$. The entropy bound by comparison with a Gaussian on the classes at $w=\sqrt q$ gives

~~~math
      F(z)\le \ln\det T_n+\tfrac d2\ln q-\ln\Theta_J(\sqrt q)+O(d).   \tag{8}
~~~

Indeed the expected squared shortest norm divided by $2q$ is $O(d)$. The conditional entropy of $U$ given the mask and class is at most $`\ln\Theta_J(\sqrt q)+O(d)`$ by the same argument on translates of $J$. Both uses of the entropy bound follow by nonnegativity of relative entropy.

For the full support, each occupied class of $L/J$ has a representative of norm at most $\sqrt n$. Taking $w=\sqrt{n/d}$ in the class bound gives

~~~math
            S\le \ln\det T_n+\tfrac d2\ln(n/d)
                               -\ln\Theta_J(\sqrt q)+O(d),           \tag{9}
~~~

since $`\Theta_J`$ is increasing.

## The matching entropy lower bound

We prove at density $q$ that the conditional entropy of $U$ given the mask is at least

~~~math
                       \ln\det T_n+\tfrac d2\ln q-O(d+ns^3).         \tag{10}
~~~

The entropy reduction on passing to the class, just bounded after (8), then gives the reverse bound in (8) at $q$ with the additional $O(ns^3)$ error.

The negative logarithm of the collision probability averaged over masks is a lower bound for this conditional entropy by Jensen. In the torus $D/(D\cap\mathbb Z^n)$ the averaged collision is the Haar integral of

~~~math
          \prod_i(1-q\sin^2(\pi y_i))
          \le \exp\left(-4q\sum_i \mathop{\mathrm{dist}}(y_i,\mathbb Z)^2\right).
~~~

Indeed this torus is the character group of $L$, the centering cancels in a difference, and the mask choices are independent.

Choose an interval $I$ of $m$ consecutive sites uniformly, and take weights $`w_i=R=A T/(8q)`$ there and $1$ elsewhere. Each site has $`\mathbb E_I w_i\le2`$, since $m\le2qn/(A T)$ and its chance of belonging to $I$ is at most $m/(n-m+1)$. Jensen bounds the integral in question by the average of integrals with factors

~~~math
 \begin{cases}
    \sum_{l\in\mathbb Z}e^{-2qR(y_i-l)^2} & i\in I,
    \\ e^{-2q\mathop{\mathrm{dist}}(y_i,\mathbb Z)^2} & i\notin I .
 \end{cases}
~~~

In fact one can use the nearest term inside $I$ for Jensen and only then enlarge to the sum.

Start with $I$, append the sites to its right in order, then those to its left in decreasing order. At each width $j$ use the subspace $`D_j`$ perpendicular to the fitting shifts $`T_j`$ on the current interval. Compare the integral of the factors over $`D_j/(D_j\cap\mathbb Z^j)`$ with the ordinary Gaussian integral over $`D_j`$ of $`\exp(-2q\sum_i w_i y_i^2)`$. In this ratio use Euclidean volume on both spaces, without Haar normalization. This is the [normalized integral for successive insertions](../2026-12-21/a-varying-gaussian-weight-for-the-error-at-the-square.md#inserting-the-new-sites) with no extra constraints.

At $j=m$ unfolding the sums gives the ratio

~~~math
                  \sum_{\xi\in T_m^\vee}e^{-2qR\|\xi\|^2}.
~~~

Indeed the orthogonal projections of $\mathbb Z^m$ onto the span of $`T_m`$ give its dual by saturation, and the remaining translations unfold the period lattice in $`D_m`$. The quotient determinant bound at $m$ makes $`e^\lambda T_m^\vee`$ weakly stable by duality. The log ratio is therefore $`O(m e^{-c_1 qR})`$ with an absolute $`c_1>0`$ by the same Gaussian bound as in (7).

At an insertion the space and period lattice are graphs over the previous space and period lattice, since an end coefficient of $Q$ is a unit. The common graph Jacobian cancels. The new phase is a linear form on the old space with squared dual norm $`U_*\le e^{2\lambda}-1`$ in the metric $`\sum_i w_i y_i^2`$. This follows by the same projection on the nearest $m$ positions as in (6), since all old weights are at least one. The ordinary Gaussian integral gains the factor $`(1+U_*)^{-1/2}`$ after the Jacobian. For $`U_*>0`$ the factor for the period integral is at most

~~~math
     \frac{\int_{-1/2}^{1/2}e^{-2q(U_*^{-1}+1)y^2}\,dy}
          {\int_{-1/2}^{1/2}e^{-2q U_*^{-1}y^2}\,dy}
       \le (1+U_*)^{-1/2}\exp(O(e^{-c_2q/\lambda})).
~~~

The first bound is the [one-dimensional phase comparison](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#the-one-dimensional-comparison). In detail, disintegrate along the phase using a direction of phase one and least squared weighted norm $`1/U_*`$. The old phase density multiplied by $`e^{2q y^2/U_*}`$ is even and convex. For convexity the quadratic terms cancel, leaving sums and suprema of exponentials of affine functions along each fiber. Thus the density ratio to the displayed denominator law is increasing in $`|y|`$, whereas the new factor is decreasing. The second bound uses the Gaussian tail in the denominator. At $`U_*=0`$ both gains are one.

Consequently the final log ratio is at most

~~~math
            O(m e^{-c_1 qR}+n e^{-c_2 q/\lambda})=O(ns^3)
~~~

by choosing $A$ large, then $s$ small, as $q/\lambda\gg q^2/(s T)\gg T$ with $q^2/(sT^2)\to\infty$. We use an $O(ns^3)$ error even when it exceeds $d$. At the end the Gaussian integral is at most $(\pi/(2q))^{d/2}$ since $`w_i\ge1`$. The period lattice has covolume $`\det T_n`$ by complementary volumes. Dividing by this covolume bounds the averaged collision by

~~~math
                  (\pi/(2q))^{d/2}e^{O(ns^3)}/\det T_n .
~~~

This proves (10). Combining (8) and (9) with this lower bound and (5) gives

~~~math
 \begin{aligned}
           F(3q)-F(q)&\ll d+ns^3\ll S\epsilon,
                    \\ S-F(q)&\ll d\ln(en/(qd))+ns^3
                                    \ll ST\epsilon.
 \end{aligned}
~~~

For the last estimate use monotonicity in $d\le n$, $S=ns$ and $\ln(1/(q\epsilon))=O(T)$ from the first term in $\epsilon$. This proves (4). By (3) there is a set with $`\ln|V|\ge S-O(S(T+k)\epsilon)`$. At $`k=\lfloor c K_0\rfloor`$ the error is at most $S/2$ for small fixed $c$, since $(T+k)\epsilon\le2c^{1/10}$. This finishes (1).

## Longer progressions near a minimum

Assume $`s\le(1+\eta)h_n`$ for a sufficiently small fixed absolute $\eta$. Define

~~~math
                   W=(s-h_n+s^4)s^{1/3}/T .
~~~

For each $3\le k\le s^{-9/10}$ there is an inclusion as in (1) with

~~~math
               \boxed{\displaystyle
                 \ln|V|\ge S-O((k+T)nW).}                           \tag{11}
~~~

Indeed the [thinning theorem (1)](../2026-12-21/thinning-the-binary-word-measures-its-linear-rank.md#a-rank-estimate-from-two-entropies) gives a nontorsion unit reducing to $x$, of degree $d\ll nW$, such that

~~~math
           F(z)=D_n+\tfrac d2\ln z+O(nW)
                            \quad(s^{9/10}\le z\le1),
~~~

where $`D_n`$ is the logarithm of the covolume of the fitting multiples of its minimal polynomial. The error scale in that theorem is bounded by a constant times $W$ since the unit has log measure at least $`h_n`$ and the rate loss on lifting is $O(e^{-cT/s})$. Projecting off those multiples, the log support is at most

~~~math
                    S\le D_n+O(d\ln(en/d)).
~~~

For example, use the [projected cube bound (5)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) at the unit, then reduction. The volume of the projected cube is at most $\binom nd^{1/2}$ by Cauchy–Binet. Since $\ln(1/W)\ll T$, applying (3) with $q=1/k$ proves (11). Taking $k=\lfloor cT s^{-1/3}\rfloor$ gives $`\ln|V|\ge S/2`$ after decreasing $c$.

Here is the gain on the original minima. Suppose uniform exponential growth fails. For $n=2^j$ take **any** minimizing pair for $s$ and write $`s=s_j`$, $`T=T_j`$. For every positive $\omega(T)\to0$, outside a set of $j$ of density zero the inclusion of (1) holds with

~~~math
           k=\lfloor\omega(T)T^2 s^{-2/3}\rfloor,\qquad
                       \ln|V|\ge (1-o(1))S                           \tag{12}
~~~

whenever $k\ge3$. On a set of positive lower density one may take $k=\lfloor c T^2 s^{-2/3}\rfloor$ and $`\ln|V|\ge S/2`$.

To see this, on the [regular dyadic indices](../2026-12-21/a-larger-range-for-the-box-of-middle-powers.md#summing-at-the-original-minima), excluding a set of finite reciprocal sum, we can use minimizing units with identical binary partitions. There $`s_j=\sigma_j\to0`$ for the native nonincreasing minimum $`\sigma_j`$, and $`s_j\le(1+\eta)h_n`$. If $H$ is the log measure of such a unit,

~~~math
                      0\le s_j-H\ll\Delta_j=\sigma_j-\sigma_{j+1}.
~~~

Use the thinning theorem at that unit and its identical partition. This proves (11) with $W$ replaced by $`(\Delta_j+s_j^4)s_j^{1/3}/T_j`$ up to an absolute factor.

The quantities $`T_j s_j^{-4/3}\Delta_j`$ have bounded average on summing over regular indices through $J$ and dividing by $J$. Indeed on a group $`b\le T_j<b+1`$ the drops sum to at most $e^{-b}$, costing $O((b+1)e^{b/3})$ for the group. The [degree estimate (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md#the-degree-and-discriminant) gives $`s_j\gg(\ln j/j)^3`$, so the geometric sum through the highest group reached is $O(J)$. The sum with the extra weight $`\omega(T_j)`$ is $o(J)$ since $`T_j\to\infty`$. Discard on each dyadic block of indices the terms exceeding the square root of the block mean of the weighted quantities. This costs density zero, and (11) now gives (12) since $k\le s^{-9/10}$ eventually and $T n W=o(S)$. The positive lower density statement follows by discarding terms above a sufficiently large fixed constant in the unweighted average and choosing $c$ small.

This argument gives many directions for an entire integer interval, using one word and the same positions. The length guaranteed in (12) need not reach $n$ if $`s_j`$ decreases slowly. Neither (1) nor (12) puts a growing rational slope into the required range at every multiplier on arbitrarily large widths.
