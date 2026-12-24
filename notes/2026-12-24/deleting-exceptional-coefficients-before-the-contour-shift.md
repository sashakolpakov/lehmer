# Deleting exceptional coefficients before the contour shift

Let $\beta$ range over nontorsion algebraic units with $H=\ln M(\beta)\to0$, and put $T=\ln(1/H)$. Suppose one has a real additive functional $f$ on $\mathbb Z[\beta]$ with

~~~math
   v_j=f(\beta^j),\qquad v_0=1,\qquad H\sum_{j\ge1}v_j^2\le C .
~~~

The functional and all coefficients may vary with the unit. For each fixed $\epsilon>0$ assume

~~~math
          B(\epsilon)=H\#\{j\ge1:|v_j|>\epsilon/T\}=o(1/T).           \tag{1}
~~~

There is no bound on the maximum among the exceptional coefficients. For example, it suffices that $`H\sum_{j\ge1}v_j^4=o(T^{-5})`$. One can use the [normalized projection](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#projection-identities-at-arbitrary-multiplicity) of any conjugation-invariant selection of contracting roots carrying at least a constant fraction of the log measure. In that case the squared sum equals $1/(e^{2h}-1)$ with $h$ the selected log mass. Word reversal also allows expanding roots.

Let $I$ be a finite set of integer positions, $`F_I(t)`$ the Haar mean of $`\exp(t\sum_{j\in I}\cos\theta_j)`$ on the character torus, with $`\theta_j`$ the phase at $\beta^j$, and $`D_0(t)`$ the one-circle mean. Write $`Z_I(z)`$ for the sum of $`z^{|\mathrm{supp}\,w|}`$ over signed words in $`\{0,\pm1\}^I`$ with $`\sum w_j\beta^j=0`$.

**Theorem.** For fixed $`0<\delta<1`$ choose $\epsilon>0$ sufficiently small in terms of $\delta$ and put $B=B(\epsilon)$. Uniformly for $0\le t\le(1-\delta)H$,

~~~math
 \boxed{\begin{aligned}
 0&\le\ln F_I(t)-|I|\ln D_0(t)\ll |I|H^2(B+H),
 \\ 0&\le\ln Z_I(t/2)\ll |I|H^2(B+H).
 \end{aligned}}                                                       \tag{2}
~~~

In particular this gives the sharp quadratic term even if individual coefficients approach one. The [earlier contour estimate](../2026-12-19/arbitrary-powers-throughout-the-subcritical-interval.md#assumptions-and-conclusions) gives higher accuracy under stronger control of the exceptional coefficients.

## The cost of restoring a deleted site

Write $p(\lambda)=\mathcal P(\lambda H)/H$ for the limiting log exponential pressure per site divided by $H$, $`m(\lambda)=p'_+(\lambda)`$ and $`u(\lambda)=\ln D_0(\lambda H)/H`$. Put $q=p-u$. On $[0,1]$ we have $0\le q\le p\le1$ by Fourier positivity and the trivial upper bound. The [unconditional pressure theorem](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md) and convexity give $m(1-\delta/8)=o(1)$.

Use any finite mask $J$ of positive indices. Let $`Q_J(\xi)`$ be the mean of the cosine at label $\xi$ in the exponential tilt on $J$ with activity $t=\lambda H$. Every nonzero label satisfies $`0\le Q_J(\xi)\le m(\lambda)`$, also for any couplings in $[0,t]$, by [monotonicity and multiplication by the label](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character). Delete the exceptional sites to get $J'$. As a coupling at $j$ increases from zero to $t$, the derivative of the mean at label $1$ is

~~~math
      \frac{Q(1+\beta^j)+Q(1-\beta^j)}2-Q(1)Q(\beta^j)
                     \le m(\lambda).
~~~

Both neighbors are nonzero by nontorsion. Thus

~~~math
          Q_J(1)\le Q_{J'}(1)+ B m(\lambda).                           \tag{3}
~~~

With $a=\epsilon/T$ the [contour shift](../2026-12-19/arbitrary-powers-throughout-the-subcritical-interval.md#iterating-a-contour-shift) on the remaining sites gives for $s>0$ with $sa\le1$

~~~math
            Q_{J'}(1)\le
          \exp\{-s+C_1s^2 m(\lambda\cosh(sa))\}.                       \tag{4}
~~~

Indeed imaginary translation by $sf$ gives the factor $e^{-s}$, and taking absolute values raises each coupling by $`t(\cosh(sv_j)-1)`$. Their total increase is at most $`C_1s^2`$ by the squared sum assumption, and the log derivative at every intermediate stage is at most the displayed mean bound.

By the Fourier expansion of the inserted factor, its normalizing ratio after division by $`D_0(t)`$ is at most

~~~math
             1+2t Q_J(1)+C_2t^2m(\lambda).
~~~

Here the terms with harmonics of order at least two have total coefficient $O(t^2)$ and nonzero labels. Insert in decreasing order, translating the new site to zero. In particular, using an interval and passing to the limit gives from (3) and (4)

~~~math
   q(\lambda)\le 2e^{-s/2}+D m(\lambda),
   \qquad D=C_3(B+H),                                                 \tag{5}
~~~

whenever $m(\lambda\cosh(sa))\le\kappa/s$, with $\kappa>0$ small enough in terms of $`C_1`$.

## Iteration in the activity

Suppose $`m(\lambda_*)\le\kappa/s`$. Then (5) holds throughout $`0\le\lambda\le b=\lambda_*/\cosh(sa)`$. Using $0\le u'(\lambda)\ll H$, it reads

~~~math
                 q\le 2e^{-s/2}+C_4 D H+D q'
                       \quad\text{almost everywhere on }[0,b].
~~~

The functions are Lipschitz. Subtract the constant on the right and multiply by $e^{-\lambda/D}$ to obtain a nondecreasing function. Since $q(b)\le1$, at every $0\le\lambda\le b-Ds$ this gives

~~~math
                 q(\lambda)\le 3e^{-s/2}+C_4 D H .                    \tag{6}
~~~

Choose a large fixed $`s_0`$, and use successive $`s=2^js_0`$ until the first $s\ge8T$, inclusive. Start at $`\lambda_*=1-\delta/8`$, where the required bound holds eventually. After each nonfinal step replace $`\lambda_*`$ by $b-Ds-s^{-2}$. A forward secant of length $s^{-2}$ for $p$ gives at this new point

~~~math
                m\le s^2(3e^{-s/2}+C_4DH)+O(H)\le\kappa/(2s).
~~~

This uses $q\ge0$, the bound on $u'$ and $s\le16T$. The entire decrease of the endpoint, including the last step to $b-Ds$, is

~~~math
              O\left(\sum_s((sa)^2+Ds+s^{-2})\right)
                           =O(\epsilon^2+DT+s_0^{-2}).
~~~

The implied constant here is absolute. Choose $\epsilon$ small and $`s_0`$ large, then $H$ small by (1), so the last endpoint is at least $1-\delta/2$. Equation (6) yields $q(\lambda)\ll DH$ throughout this interval.

At a single insertion in any mask the log normalizing increment is at most $\mathcal P(t)$. Indeed, filling in all later sites can only increase the increment by monotonicity of the cosine mean as the new coupling is integrated. The full interval increments increase to $\mathcal P(t)$ by the same argument. This proves the first line of (2), even up to $(1-\delta/2)H$. For the signed series take $t'=t(1+t^2)$, which lies in that larger range. The coefficients at $\pm1$ of $`e^{t'\cos y}/D_0(t')`$ are at least $`t'/(2D_0(t'))\ge t/2`$ since $`D_0(t')=1+t'^2/4+O(t'^4)`$. All other coefficients are nonnegative and the constant equals one. Coefficient comparison gives the second line.

## A necessary concentration for failure

In particular, suppose the signed estimate $`\ln Z_I((1-\delta)H/2)=o(|I|H^2)`$ fails along a sequence, with the ratio bounded away from zero. For the above fixed $\epsilon$ and any fixed constant $C$, every allowed functional must eventually have

~~~math
   \#\{j\ge1: |v_j|>\epsilon/T\}\gg_{\delta,C} \frac1{HT}.
~~~

Indeed the only use of (1) is the endpoint loss in the iteration. The same proof gives (2) whenever $T(B+H)$ is bounded by a sufficiently small constant depending only on $\delta,C$, once the initial bound on $m$ holds. This would contradict the assumed lower bound for the ratio at all sufficiently late units. This applies simultaneously to all fixed positive mass fractions on each side of the circle, with the starting index depending on the fraction. The argument leaves open the case of many such coefficients.

## A shorter contour for intermediate scales

For any $R\to\infty$ with $R\le T$, put

~~~math
                 B_R=H\#\{j\ge1:|v_j|>\epsilon/R\}.
~~~

If $`R B_R=o(1)`$, uniformly for $0\le t\le (1-\delta)H$ one has

~~~math
 \begin{aligned}
   0\le\mathcal P(t)-\ln D_0(t)
       &\ll H^2(B_R+H)+H e^{-4R},
   \\ \ln Z_I(t/2)&\ll |I|\big(H^2(B_R+H)+H e^{-4R}\big).
 \end{aligned}                                                       \tag{7}
~~~

Indeed use $a=\epsilon/R$, $`D=C_3(B_R+H)`$ and stop at the first $s\ge8R$ in (6). Its other errors are unchanged since $R\le T$. In particular if $g/H\to0$ and $H^2=o(g)$, choosing $R=\ln(H/g)$ gives $\mathcal P((1-\delta)H)=o(g)$ whenever $`R B_R=o(1)`$. The sufficient fourth moment hypothesis for this conclusion is just $`R^5 H\sum_{j\ge1}v_j^4=o(1)`$.

## Restoring the intermediate coefficients in decreasing order

The count of exceptional coefficients can be too high when many of them are only just above $\epsilon/R$. For this range a first absolute moment above the cutoff suffices. Use $R\to\infty$ with $R\le T$, and choose $b>0$ with $b\ln R=o(1)$. Put

~~~math
 \begin{aligned}
      B_*&=H\#\{j\ge1:|v_j|>b\},
      \\ W&=H\sum_{\epsilon/R<|v_j|\le b}|v_j|.
 \end{aligned}
~~~

**Theorem.** For sufficiently small $\epsilon$ as in (7) there is a constant $`c_\epsilon>0`$ such that if $`R B_*=o(1)`$ and $`W\le c_\epsilon`$, the bounds (7) hold with $`B_R`$ replaced by $`B_*+R^{-3}`$. In particular, on taking $b=R^{-1/4}$, a sufficient condition is

~~~math
        \boxed{\displaystyle H\sum_{j\ge1}v_j^4\le c'_\epsilon R^{-3}.} \tag{8}
~~~

Indeed then $`B_*\le c'_\epsilon R^{-2}`$ and $`W\le c'_\epsilon/\epsilon^3`$. At $R=T$ this gives (2) with $B$ replaced in the error by $O(T^{-2})$. A fixed positive lower bound on $`\ln Z_I((1-\delta)H/2)/(|I|H^2)`$ therefore requires $`H\sum v_j^4\gg_\delta T^{-3}`$ for every admissible functional with common fixed squared sum bound $C$, at all sufficiently late units.

To prove the theorem, use the dyadic scales $s\le16R$ of the iteration for (7). Choose a cutoff $`d_s`$ at each scale, independent of the mask and activity. Let

~~~math
        N(y)=H\#\{j\ge1:y<|v_j|\le b\},\qquad
        d_s=\min\{y\ge\epsilon/R:N(y)\le s/16\}.
~~~

The minimum exists because only finitely many coefficients exceed $\epsilon/R$. Integrating the counting function gives

~~~math
  \sum_s s(d_s-\epsilon/R)
   =\int_{\epsilon/R}^\infty\sum_{s<16N(y)}s\,dy
   \le32\int_{\epsilon/R}^\infty N(y)\,dy\le32 W .
~~~

Consequently $`\sum_s (s d_s)^2\le(32\epsilon+32W)^2`$. This allows the same endpoint budget as before after choosing $`\epsilon,c_\epsilon`$ sufficiently small. In particular $`s d_s\le1`$ at each step.

Consider a step where $`m(\lambda\cosh(sd_s))\le\kappa/s`$. Decrease $\kappa$ so $`C_1\kappa\le1/16`$. Delete all sites with $`|v_j|>b`$, at cost $`B_*m(\lambda)`$ by (3). In the remaining positive mask, list the sites with $`|v_j|>d_s`$ in decreasing order of absolute coefficient, denoting their positions by $`j_i`$ and their absolute coefficients by $`a_i`$, for $1\le i\le N$. Thus $tN\le s/16$. Write $`J_0`$ for the mask after all these sites are removed.

In the numerator for the mean at label $1$, use the character $`e^{\mathrm i\theta_0}`$ in place of its cosine by reflection and expand the factors $`\exp(t\cos\theta_{j_i})`$ successively in that order. Normalize throughout by the integral after the initial deletion, before any Taylor expansions. Fix $K=16$. At step $i$, stop the expansion when the **total** number of cosine factors from all expanded sites reaches

~~~math
                     k_i=\lceil K(ti+\ln R)\rceil.
~~~

More explicitly, if the preceding sites contributed $p$ factors then $`p<k_i`$. Take the terms of orders $0$ through $`k_i-p-1`$ and the integral remainder of order $`k_i-p`$. A remainder ends its branch. Its coefficient is at most $`t^{k_i-p}/(k_i-p)!`$ in the sense that the remaining exponential is averaged at couplings between $0$ and $t$ with a probability weight. The factors of cosine are expanded into the average of the two characters with opposite signs.

For every branch, including the stopped ones, write $`r_i`$ for these Taylor orders and use zero for the sites beyond a stop. The partial sums satisfy $`\sum_{j\le i}r_j\le k_i`$. Summation by parts gives

~~~math
       \sum_i a_i r_i
           \le Kt\sum_i a_i+(K\ln R+1)b
           \le K W+o(1)\le 1/8                                      \tag{9}
~~~

for $`c_\epsilon`$ small enough. The label $\xi$ in every expanded term thus has $f(\xi)\ge7/8$, and in particular is nonzero.

For a branch stopped at total order $k$ the normalized integral left after extracting the powers and factorials is at most $m(\lambda)$ in absolute value. Indeed the couplings left are in $[0,t]$, the integral without the character is no larger than the original normalizer by Fourier positivity, and (9) allows the nonzero label bound. The total coefficient for such branches is at most

~~~math
             \frac{(t\lfloor k/(Kt)\rfloor)^k}{k!}
                   \le (e/K)^k .
~~~

Here $t>0$ may be assumed. The stopping site satisfies $i\le k/(Kt)$ and is the last positive Taylor order. Hence each order vector occurs at most once and the multinomial formula on this prefix applies. Summing over $k\ge K\ln R$ bounds all stopped contributions by $O(R^{-3})m(\lambda)$.

For branches reaching the end without a stop the total coefficient is at most $e^{tN}\le e^{s/16}$. The remaining tilt is on $`J_0`$. Apply the shift in (4) to $\xi$ in place of $1$, using (9) and the cutoff $`d_s`$. Each such normalized integral is at most

~~~math
                 \exp(-7s/8+C_1s^2\kappa/s)\le e^{-13s/16}.
~~~

This also covers $N=0$. Including the initial deletions, we have shown

~~~math
        Q_J(1)\le e^{-s/2}+(B_*+O(R^{-3}))m(\lambda).
~~~

Now (5) holds with $`D=C_5(B_*+R^{-3}+H)`$ and the endpoint divisor at each step is $`\cosh(sd_s)`$. As $DR=o(1)$ and the sum of the squared shift sizes is small, (6) and the rest of the proof of (7) apply unchanged.
