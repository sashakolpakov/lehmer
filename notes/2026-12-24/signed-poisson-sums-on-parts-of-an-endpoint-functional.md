# Signed Poisson sums on parts of an endpoint functional

## A weaker fourth moment hypothesis

Let $\beta$ run through nontorsion algebraic units with $H=\ln M(\beta)\to0$. Put $T=\ln(1/H)$. Take any real additive functional $f$ on $\mathbb Z[\beta]$ with

~~~math
     v_j=f(\beta^j),\qquad v_0=1,\qquad
               H\sum_{j\ge1}v_j^2\le C,\qquad
               R=H\sum_{j\ge1}v_j^4 .
~~~

For finite sets $I$ of integer positions let $`F_I(t)`$ be the Haar mean of $`\exp(t\sum_{j\in I}\Re\chi(\beta^j))`$ on the character group of $\mathbb Z[\beta]$, and $`D_0(t)`$ the one-circle mean of $\exp(t\cos y)$. For integer words on $I$ write $`|w|=\sum |w_j|`$.

**Theorem.** For fixed $C$ and $`0<\delta<1`$ there is a constant $c>0$ such that for all sufficiently small $H$ the condition

~~~math
                 \boxed{\displaystyle R\le\frac{c}{T(\ln T)^2}}       \tag{1}
~~~

implies, uniformly for $0\le t\le(1-\delta)H$ and all $I$,

~~~math
 \begin{aligned}
  0&\le \ln F_I(t)-|I|\ln D_0(t) \ll_{C,\delta}|I|H^2(R+H+T^{-20}),
  \\ 0&\le\ln\sum_{\substack{w\in\mathbb Z^I\\\sum_j w_j\beta^j=0}}
           \frac{(t/2)^{|w|}}{\prod_j |w_j|!}
                     \ll_{C,\delta}|I|H^2(R+H+T^{-20}).
 \end{aligned} \tag{2}
~~~

The second sum allows any multiplicity of one sign at a site. Restricting to $0,\pm1$ gives the signed series. The [previous fourth moment test (8)](deleting-exceptional-coefficients-before-the-contour-shift.md#restoring-the-intermediate-coefficients-in-decreasing-order) used $R\le c' T^{-3}$. Here we take exponential moments of **signed** contributions from parts of the functional. The normalization at the original coupling is important.

A possible functional is the [normalized endpoint projection](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#projection-identities-at-arbitrary-multiplicity) on any conjugation-invariant set of strictly contracting roots of total log mass $h\gg H$. Its squared sum on $j\ge1$ is $1/(e^{2h}-1)$ by the same projection formula restricted to those roots. Reversal of the exponents permits using expanding roots as well. No bound on the number of roots enters the proof.

## A positive measure on words with prescribed sum

Use the limiting pressure and its right derivative in the scaled variable,

~~~math
 \begin{aligned}
 p(\lambda)&=\lim_{n\to\infty}\frac{\ln F_{[0,n)}(\lambda H)}{nH},
      &m(\lambda)&=p'_+(\lambda),
 \\ u(\lambda)&=\frac{\ln D_0(\lambda H)}H,
      &q(\lambda)&=p(\lambda)-u(\lambda).
 \end{aligned}
~~~

On $[0,1]$ we have $0\le q\le p\le1$, $0\le u'\ll H$, and $m$ is increasing in the weak sense. The [limiting pressure theorem](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) and convexity imply $m(\lambda)=o(1)$ at each fixed $`\lambda<1`$.

Write $`\chi(\xi)=e^{\mathrm i y_\xi}`$. In the exponential tilt with couplings in $[0,\lambda H]$ on any finite mask, every nonzero label satisfies

~~~math
                0\le Q(\xi)=\mathbb E_{\rm tilt}\cos y_\xi
                              \le m(\lambda) .                        \tag{3}
~~~

See [monotonicity and multiplication by a label](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character). A common shift of the positions preserves the Haar integral because $\beta$ is a unit.

Let $J$ be any finite mask of positive indices with all couplings $t=\lambda H$. Use $`\mathbb E_t`$ for its tilted expectation. On nonnegative integer pairs $`(a_j,b_j)_{j\in J}`$ give mass

~~~math
 \frac1{F_J(t)}\prod_{j\in J}
               \frac{(t/2)^{a_j+b_j}}{a_j!b_j!}
     \quad\text{when}\quad \sum_{j\in J}(a_j-b_j)\beta^j=1,
~~~

and zero otherwise. The resulting measure $\nu$ has total mass $Q(1)$ by Fourier expansion.

For any subset $E\subseteq J$ and $s>0$ put

~~~math
 \begin{aligned}
 S_E&=\sum_{j\in E}v_j(a_j-b_j),
 \\ D_j&=t(\cosh(sv_j)-1)\quad(j\in E),\qquad D=\sum_{j\in E}D_j,
 \\ V&=\sum_{j\in E}D_j\cos y_{\beta^j},\qquad
 W=t\sum_{j\in E}\sinh(sv_j)\sin y_{\beta^j}.
 \end{aligned}
~~~

The Fourier expansion with the two opposite changes of weights gives

~~~math
 \begin{aligned}
 \int(\cosh(s S_E)-1)\,d\nu
  &=\mathbb E_t[\cos y_1(e^V\cos W-1)]
  \\ &\le\mathbb E_t[\cos y_1(e^V-1)]+\mathbb E_t(e^V-1).
 \end{aligned} \tag{4}
~~~

Indeed the term from $e^V(\cos W-1)$ costs at most $`\mathbb E_t[e^V(1-\cos W)]`$. The identity $`\mathbb E_t(e^V\cos W)=1`$ holds **if** $`S_E`$ vanishes on every word of total zero. For general $E$ one has $`\mathbb E_t(e^V\cos W)\ge1`$ instead, since the expansion at total zero multiplies each mass by $`\cosh(s S_E)\ge1`$. This suffices for (4).

We use two upper bounds for (4).

1. If $`t+D_j\le\lambda' H`$ at every changed site, (4) is at most $2(e^{D m(\lambda')}-1)$. To see this, replace $V$ by $rV$ with $0\le r\le1$. The log derivative of $`\mathbb E_t e^{rV}`$ is at most $D m(\lambda')$. The derivative of $`\mathbb E_t[\cos y_1 e^{rV}]`$ is at most $`D m(\lambda')\mathbb E_t e^{rV}`$ by the cosine product identity and (3), since $1\pm\beta^j\ne0$. Integrate both bounds.
2. Without changing the argument of $m$, (4) is at most
   ~~~math
           2(m(\lambda)+\max_{j\in E}D_j)(e^D-1).                    \tag{5}
   ~~~
   An empty $E$ costs zero. Expand $e^V-1$ by total degree $l\ge1$ and then each cosine using its two signs. For each of the two expectations on the right of (4), a nonzero resulting label contributes at most $m(\lambda)$ and the weights at degree $l$ sum to $D^l/l!$. For a zero label, after fixing the initial label and the first $l-1$ signed sites, at most one final signed site works, by nontorsion. Its weight is at most $`\max D_j`$, giving an exceptional contribution at most $`(\max D_j)D^{l-1}/l!`$. For $`D<1`$ this last estimate alone would lose a factor $1/D$. However the initial label is either zero or $\pm1$, so no exceptional choice occurs at degree one. For $l\ge2$, summing $D^{l-1}/l!$ gives at most $e^D-1$, as required.
## Four coefficient ranges
Put $S=256\ln T$, $b=1/S$, $d=\kappa/\sqrt{T\ln T}$ with $\kappa>0$ sufficiently small in terms of $\delta$. We use $`s_0\le s\le S`$, with $`s_0`$ a sufficiently large constant. Define $`\Delta_s=s^2 d^2`$. Suppose $`\lambda+\Delta_s\le1`$ and

~~~math
                      m(\lambda+\Delta_s)\le c_0/s                   \tag{6}
~~~

for a small $`c_0>0`$ depending only on $C$.

First remove all sites with $`|v_j|>1/100`$. The change in $Q(1)$ costs at most $10^8 R m(\lambda)$, by (3) and differentiation in each coupling. The derivative is the covariance of the two cosines and is at most $m(\lambda)$ by the same two nonzero neighbors as above. Work with the measure $\nu$ on the reduced mask.

The contributions $`S_E`$ from the three remaining classes sum to one on every word counted by $\nu$, by applying $f$. At least one has magnitude at least $1/3$.

* For $`b<|v_j|\le1/100`$, at least three occurrences are needed. The mass of this event is at most $`(t|E|)^3m(\lambda)/3!`$. Indeed mark three ordered distinct occurrences and remove them. The new target is nonzero because its functional value is at least $1-3/100$, and the factorial denominators give the stated estimate by (3). Since $`t|E|\le R S^4`$, the cost is $O(R m(\lambda))$ by (1).
* For $`d<|v_j|\le b`$, $`\max D_j\ll H`$ and
  ~~~math
       D\le s^2 H\sum_{j\in E}v_j^2\le s^2 R/d^2\le s/32.
  ~~~
  Here $`|sv_j|\le1`$ and the last inequality holds if $c$ in (1) is sufficiently small in terms of $\kappa$. Divide (5) by $\cosh(s/3)-1$ to obtain a cost $O(e^{-s/4}(m(\lambda)+H))$.
* For $`|v_j|\le d`$ we have $D\le Cs^2$ and $`t+D_j\le (\lambda+\Delta_s)H`$. Choose $`c_0`$ so that $`Cs^2 m(\lambda+\Delta_s)\le s/32`$. The first bound following (4), divided by $\cosh(s/3)-1$, now costs $`O(e^{-s/4}m(\lambda+\Delta_s))`$, absorbing the factor $s^2$ into the exponential slack.
The estimate on $Q(1)$ is uniform over the original positive masks. Insert the sites of an interval in decreasing order. After translating each new site to zero, the insertion ratio divided by $`D_0(t)`$ is at most

~~~math
             1+O(t Q(1)+t^2 m(\lambda)).
~~~

Indeed the normalized Fourier coefficients at $\pm1$ are $O(t)$, all higher nonconstant ones sum to $O(t^2)$ and (3) applies to all of them. Pass to the limit in the width. With $`A=C_1(R+H)`$ for a fixed sufficiently large constant, we have proved

~~~math
        q(\lambda)\le A m(\lambda)
               + C_1 e^{-s/4}\big(m(\lambda+\Delta_s)+H\big)          \tag{7}
~~~

whenever (6) holds. This argument only uses the total magnitude of a signed sum on the intermediate sites. Bounding the sum of the absolute contributions would require more control of their number.

## Reaching the quadratic scale

Start at $x=1-\delta/8$ where $m(x)=o(1)$. We first obtain $`m(x)\le c_0/S`$ at a point $x\ge1-\delta/4$. Use successive $`s=s_0,2s_0,4s_0,\dots`$, stopping at $S$ by shortening the last increase. Given $`m(x)\le c_0/s`$, set $`y=x-\Delta_s`$. The forward secant for $p$ on $[y-s^{-2},y]$ and $0\le u'\ll H$ give

~~~math
    m(y-s^{-2})\le O(H)+s^2 q(y)
       \le O(H)+s^2\left(A c_0/s+C_1 e^{-s/4}(c_0/s+H)\right)
       \le c_0/(2s).
~~~

The last inequality follows from $AS^2=o(1)$ and sufficiently large $`s_0`$. Replace $x$ by $y-s^{-2}$ for the next step. The total decrease is $`O(S^2d^2+s_0^{-2})`$, less than $\delta/8$ for the choices above.

Now fix $s=S$ and let $w=(\delta/64)(\ln T)/T$. Choose $\kappa$ so that $`\Delta_S\le w`$. For any current $x$ with $`m(x)\le c_0/S`$, apply (7) on $[x-2w,x-w]$, while $x\ge1-\delta/2$. Almost everywhere there,

~~~math
             q\le A q'+ C_2 A H+ T^{-60}(m(x)+H).
~~~

This uses $u'=O(H)$ and $e^{-S/4}=T^{-64}$. Subtract the two constant terms and multiply by $e^{-\lambda/A}$ to obtain a nondecreasing function. Since $q(x-w)\le p(x)\le m(x)$, integration gives

~~~math
       q(x-2w)\le C_2 A H+ T^{-60}(m(x)+H)+e^{-w/A}m(x).
~~~

By (1) we have $`w/A\gg_{C,\delta}(\ln T)^3`$. A forward secant on $[x-3w,x-2w]$ therefore gives

~~~math
                   m(x-3w)\le C_3 H+ T^{-50}m(x).                    \tag{8}
~~~

Use (8) exactly $\lceil T/\ln T\rceil$ times, replacing $x$ by $x-3w$ each time. The total decrease is less than $\delta/4$ and the hypothesis on $m(x)$ persists. Since $H=e^{-T}$, we obtain $m(1-\delta/2)=O(H)$. Now (7) gives $q(\lambda)\ll H(R+H+T^{-20})$ for $\lambda\le1-3\delta/4$.

For any mask each insertion ratio is at most $\exp(Hp(\lambda))$. Indeed adding all missing future sites can only increase the ratio by monotonicity of cosine means, and the interval ratios increase to that limit. This proves the first bound in (2) even in the slightly enlarged range. For the second bound take $t'=t(1+t^2)$, which still belongs to this range for small $H$. The Fourier coefficient at $k$ of $`\exp(t'\cos y)/D_0(t')`$ is at least $`(t/2)^{|k|}/|k|!`$ by the exponential expansion and $`D_0(t')\le1+t^2`$. Compare coefficients at a return.

## Consequence for balanced return counts

For clarity, take $r\sim K nH^2$, $K>0$ fixed, with $\deg(\beta)\ln(20n)=o(r)$. Count pairs of ordered lists of $r$ powers each from $[0,n)$ having equal sums at $\beta$. Weight a pair by $z^L$ where $z>0$ is fixed and $L$ is the maximum number of disjoint matches at identical positions across the lists. Write $`M_r(z)`$ for this weighted count. Under (1), putting $\mu=1/(4K)$,

~~~math
 \lim\frac1r\ln\frac{M_r(z)}{r!\,n^r}
        =\begin{cases}
             -\ln\mu-1+z\mu & z\mu\le1,
             \\ \ln z          & z\mu\ge1.
          \end{cases}                                                \tag{9}
~~~

Indeed, remove the maximum number of opposite pairs at each site. For nonnegative integers $a,b$, with $l=\min(a,b)$, we have $`a!b!\ge l!|a-b|!`$. The resulting integer word has total zero at $\beta$. Thus by (2), for $y$ fixed with $`0<y<\mu`$ and $u^2=yr/n$,

~~~math
               \frac{u^{2r}M_r(z)}{(r!)^2}
                        \le\exp(n z u^2+o(r)).
~~~

Here $`2u/H\to\sqrt{y/\mu}<1`$. Stirling gives the upper bound $-\ln y-1+zy$. Optimize by approaching $\min(1/z,\mu)$. The [matching lower bound](where-the-gaussian-moments-must-break-down.md#matching-the-upper-bound) uses only boxing, an interval for the unmatched part and matches elsewhere, so applies to these units without a root-share condition. In particular at unit weight $L/r$ tends in probability to $\min(1,\mu)$ by exponential Markov bounds with $z$ on either side of one. The same formula applies to reductions preserving equality of the lists.

This gives the transition for a further class of signatures. In general a failure of (2) at quadratic scale forces $`R\gg_{C,\delta}1/(T(\ln T)^2)`$ for **every** allowed functional, with the same lower bound after reversal. The argument does not rule out this concentration and leaves uniform exponential growth open.
