# How far a fixed share of the expanding roots controls signed returns

A [subsequent argument using two positive couplings](sharp-subcritical-pressure-with-one-root-of-positive-share.md) gives the full subcritical bound with one root of positive share. The direct argument here also gives an estimate for a sum over trees weighted by their number of internal vertices and by the sum of their height gaps.

## The exponent from a partial sum of log moduli

Let $H=\ln M(\beta)\to0$ for nontorsion algebraic units, $L=\ln(1/H)$. Suppose a bounded number of expanding roots have total log modulus at least $a H$ for some fixed $`0<a\le1`$. Use the [exponential integrals and pressure](a-power-saving-below-the-transition-from-random-blocks.md#one-expanding-root-carrying-a-positive-share) and set

~~~math
      D_0(t)=\frac1{2\pi}\int_0^{2\pi} e^{t\cos u}\,du,\qquad
      y(\lambda)=\frac{P(\lambda H)-\ln D_0(\lambda H)}H .
~~~

For fixed $`0<\lambda<1`$, define

~~~math
          b_a(\lambda)=
            \begin{cases}
              4& \lambda\le a,
              \\ \displaystyle\min\left(4,\ln
                    \frac{\ln(1/a)}{\ln(\lambda/a)}\right)&\lambda>a .
            \end{cases}
~~~

**Theorem.** For every $`0<b<b_a(\lambda)`$ we have $y(\lambda)=O(H^b)$ and, on every finite mask $I$,

~~~math
 \boxed{\begin{aligned}
  0\le\ln F_I(\lambda H)-|I|\ln D_0(\lambda H)&\ll |I|H^{1+b},
  \\ 0\le\ln Z_I(\lambda H/2)&\ll |I|H^{1+b}.
 \end{aligned}}                                                       \tag{1}
~~~

In particular for

~~~math
                         \boxed{\lambda\lt a^{1-1/e}}                     \tag{2}
~~~

we have $`\ln Z_I(\lambda H/2)=o(|I|H^2)`$. For example if $a=1/2$ this reaches $\lambda=0.64$. This extends the range $`\lambda<a`$ obtained by discarding the other roots. The proof uses all roots through the [full pressure limit](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement), and the selected roots to count blocks hit by a typical returning word.

## Charging almost a full logarithm per vertex

We first give a weighted version of the [several-root primitive count](primitive-returns-at-several-expanding-conjugates.md#the-count). Work on a subsequence as in that proof, closing the chosen roots under conjugation and discarding roots of vanishing relative weight. Write $h$ for the retained log mass, so $h\ge(a-o(1))H$ and $h\le H$. Recall that integer relations are unchanged when keeping any nonempty selection of conjugates. Write $`V,A_h(s),U_h,v`$ for the coordinates, flow, phase and unit step of that proof. The radial log derivative of $`A_h(s)`$ is between fixed $`c_0,C_0>0`$. A singleton at position $j$ has height $hj$.

Use the same decreasing height tree with stopping threshold **$`h`$**. Let $l$ be the number of internal vertices and $S$ the sum of successive child height gaps over all vertices. Use one tree for each signed primitive multiset, meaning a nonempty zero sum with no zero proper submultiset. For every fixed $\epsilon\in(0,1)$ and $\rho>2$ we claim that some $\gamma>0$ gives

~~~math
    \sum_{v'\ {\rm primitive},\ |v'|=k}
              \exp\big((1-\epsilon) L l+\gamma S\big)
           \le C H^{-k+1+\epsilon}(\rho H/h)^k .                       \tag{3}
~~~

Here the sum counts up to common translation. Constants may depend on the subsequence, $\rho$ and $\epsilon$. This causes no uniformity issue since one may extract inside a putative violating sequence.

### The estimate for a single step

For $`2<\rho_1<\rho`$ we need a positive function $f$ satisfying, for $`|x|>h`$,

~~~math
       h\sum_{\substack{j\ge0,\ \sigma=\pm1\\ |z|>h}}
           e^{\gamma hj} f(z)\le \rho_1 f(x),\qquad
                      z=U_h^j A_h(hj)x+\sigma v .                     \tag{4}
~~~

Start with the continuous function off zero from [the limiting operator](primitive-returns-at-several-expanding-conjugates.md#the-count), with constant strictly between $2$ and $`\rho_1`$, logarithmic growth near zero and decay asymptotic to a positive constant times $`|x|^{-M}`$ for a sufficiently large even $M$. Add a small positive multiple of a continuous radial function off zero equal to $`|x|^{-1/2}`$ on $`0<|x|\le1/4`$ and zero for $`|x|\ge1/2`$, with nonnegative interpolation. This preserves the limiting operator inequality with a constant strictly below $`\rho_1`$. Indeed, on the support of the added function in the image, $`|A(s)x|`$ lies between $1/2$ and $3/2$, and the singularity is bounded above by a constant times $`||A(s)x|-1|^{-1/2}`$. The radial derivative bound gives a bounded integral independent of $x$, vanishing for $`|x|>3/2`$. The original function is bounded below on $`0<|x|\le3/2`$.

For details of the discrete comparison, allow any unit vector $w$ in place of $\sigma v$, nonnegative gaps $s$ in a translate of $h\mathbb Z$ and any orthogonal rotations after $`A_h(s)`$. Write $z$ for the rotated image plus $w$. Uniformly for $`0\le\gamma\le c_0/4`$ we obtain the following bounds

~~~math
 \begin{aligned}
       h\sum_{|z|>h} e^{\gamma s} f(z)&\le C f(x),
           \\ \sum_{|z|\le h} e^{\gamma s}&\le C f(x).
 \end{aligned} \tag{5}
~~~

In the region $`1/2\le |A_h(s)x|\le2`$, each strip of radial width $h$ contains $O(1)$ gaps and $`e^{\gamma s}\ll\max(1,|x|^{-1/4})`$. Thus the first sum including its factor $h$, restricted to $`h<|z|\le u`$ for $h\le u\le1/4$, is $`O(\sqrt u\max(1,|x|^{-1/4}))`$ by summing the inverse square roots of the strip distances and using $h^{-1/2}$ at the central strips. The second sum is supported on $O(1)$ gaps. Below the region the first sum costs $`O((1+\ln^+(1/|x|))\max(1,|x|^{-1/4}))`$ by the time to reach radial size $1/2$. Above the region use geometric decay at rate $`M c_0-\gamma`$, starting at the first such gap.

These estimates make the ratio in (4) uniformly small near zero. At infinity its upper limit as $h\to0$ and $`|x|\to\infty`$ is at most $`2/(M c_0-\gamma)`$. On the remaining compact annulus we can first cut off the singularity and the far tail at arbitrarily small uniform cost, by these bounds and their integral versions. Then choose $\gamma>0$ small and use [phase averaging (3)](primitive-returns-at-several-expanding-conjugates.md#coordinates-for-simultaneous-evaluation) on this compact range. This proves (4).

### Summing the trees

Use (4) for each continuing step between successive leaves. A continuing step adjacent to an internal child uses the first line of (5), and a finishing step uses the second. There are $k-1$ gaps in all, $l$ finishing gaps and at most $2(l-1)$ gaps adjacent to internal children. The same sign and translation encoding as in the primitive count bounds the weighted sum per plane tree by

~~~math
            C^l \rho_1^k h^{-(k-1-l)}H^{-(1-\epsilon)l}
               \le \rho_1^k h^{-(k-1)}(C H^\epsilon)^l.
~~~

The estimates apply for arbitrary fixed child representatives, since their independent translations give the shifted gap grids and unit directions in (5). The plane tree count from that proof is at most $\binom{k+l-1}{l-1}\binom{k-2}{l-1}$. Summing gives an extra factor at most $C H^\epsilon(1+\sqrt{C H^\epsilon})^{3k}$ in front of $`\rho_1^k h^{-(k-1)}`$. Absorb the exponential into $\rho^k$ for sufficiently small $H$ to obtain (3).

## Taking out opposite pairs before counting hit blocks

Fix $`a_0<\min(a,\lambda)`$ positive and $`\lambda<\lambda_*<1`$. For this section $z$ varies over $`[\lambda,\lambda_*]`$ and $t=zH$. Normalize each cosine factor by its constant term $`D_0(t)`$. The coefficient at integer $j$, writing $`s=|j|`$, is

~~~math
       d_j(t)=D_0(t)^{-1}\frac{(t/2)^s}{s!}
                      \sum_{l\ge0}\frac{s!}{(s+l)!}\frac{(t/2)^{2l}}{l!}.
~~~

In particular $`d_0=1`$, and for every $s\ge1$,

~~~math
     e^{-Ct^2}\frac{(t/2)^s}{s!}\le d_j(t)\le \frac{(t/2)^s}{s!},
       \qquad t\,d'_j(t)/d_j(t)\ge s-Ct^2 .
~~~

For the upper bound compare the series with $`D_0(t)`$ termwise. For the derivative use the increasing numerator series and $`tD'_0(t)/D_0(t)=O(t^2)`$.

Expand $`G_n(t)=F_{[0,n)}(t)/D_0(t)^n`$ as the sum over integer returns $m$ with weights $`w_t(m)=\prod_i d_{m_i}(t)`$. Use the probability proportional to those weights, writing $`\mathbb E_t`$ for expectation and $`k=\sum |m_i|`$. There are no opposite pairs at one site in this encoding. For every differentiability point,

~~~math
         \limsup_{n\to\infty}\frac{\mathbb E_t k}{nH}
                         \le (1+O(H^2)) z y'(z).                    \tag{6}
~~~

Indeed apply the derivative estimate and take limits using convexity for the unnormalized log integral, subtracting the smooth constant term.

Decompose each return deterministically into primitive multisets of its signed occurrences. Every piece has at least five terms for $H$ small by the [short exclusions for multiplicities](primitive-returns-at-several-expanding-conjugates.md#the-first-correction-to-the-gaussian-moments). For a fixed large constant $`C_1`$ call pieces of size at most $`C_1 L`$ short. Charge a short piece of size $s$ the cost $s$, and each long one the cost $(1-\epsilon)Ll+\gamma S$ from (3). Write $D$ for total cost. Choose $\rho>2$ close enough to two that $`\rho a_0<2a`$. At parameter $`a_0H`$ we have

~~~math
                      \sum_m w_{a_0H}(m)e^{D}\le e^{O(nH^5)} .      \tag{7}
~~~

For the short pieces use the rank-one bound and sum $`n(Cs)^{Cs}(e a_0 H/2)^s`$ from five as in [the elementary cost estimate (5)](a-power-saving-below-the-transition-from-random-blocks.md#a-word-sampled-with-its-exponential-weight). For the long pieces use (3), multiply by $`n(a_0H/2)^s`$, and take $`C_1`$ large enough for the geometric tail. Passage to multisets of pieces uses the same factorial argument as there, after replacing the Bessel coefficients by the factorial upper bound.

Since $`G_n(t)\ge1`$, Jensen gives

~~~math
                 \mathbb E_t D\le O(nH^5)
                      +\big(\ln(z/a_0)+O(H^2)\big)\mathbb E_t k .     \tag{8}
~~~

Here we used the coefficient ratio at the two parameters. The expected number of occurrences on short pieces is itself $O(nH^5)$. To verify this, for any specified placed piece $v$ with consistent signs, count all binomial selections from $m$. The product of their binomial coefficients times $`w_t(m)`$ is at most

~~~math
              w_t(m-v)\prod_{i:v_i\ne0}
                        e^{Ct^2}\frac{(t/2)^{|v_i|}}{|v_i|!}.
~~~

Sum in $m$, using that $m-v$ is a return, and then over short pieces by the same rank-one estimate.

## A sharp differential comparison

Use blocks of width $B=\lfloor \epsilon/P(t)\rfloor$ with a uniform offset modulo $B$, cutting the endpoint blocks as needed. Let $`N_B`$ be the number hit by the signed occurrences and include the offset in the expectation. The sites of the immediate leaf children at one vertex have span bounded by the sum of the child gaps there divided by $h$. An interval of span $w$ hits on average $1+w/B$ blocks. Thus by (8)

~~~math
       \mathbb E_t N_B
       \le O(nH^5)+
          \left(\frac1{(1-\epsilon)L}+\frac1{\gamma hB}\right)
           \left[O(nH^5)+\big(\ln(z/a_0)+O(H^2)\big)\mathbb E_t k\right].
                                                                         \tag{9}
~~~

Only the long pieces need the vertex estimate.

Delete each block independently with probability $`\epsilon<1/4`$. The normalized integral on a mask $I$ is at most $`\exp(|I|H y(z))`$ by the insertion bound. Thus its log mean over the random masks is at most

~~~math
       n H y(z)\big(1-\epsilon(1-O(\epsilon))\big)
~~~

by applying $\ln(\epsilon+(1-\epsilon)e^u)\le u-\epsilon(1-e^{-u})$ for $0\le u\le\epsilon$. Expansion over $m$ and Jensen give the lower bound $`\ln G_n(t)+\ln(1-\epsilon)\mathbb E_t N_B`$ on the same log mean.

Divide the resulting comparison by $nH$ and let $n\to\infty$. Since $`1/(hB)=O_\epsilon(y(z)+H)`$, (6) and (9) give

~~~math
       y(z)\le C_\epsilon H^4+
           \left(\frac{1+O(\epsilon)}{L}+C_\epsilon y(z)\right)
                          \ln(z/a_0)\, z y'(z) .                     \tag{10}
~~~

Here the constant in $O(\epsilon)$ is absolute for sufficiently late units, and the other constants may depend on the fixed parameters and the extracted sequence. We used $`\ln(z/a_0)\ge\ln(\lambda/a_0)>0`$ to absorb the coefficient error.

For fixed $`b<4`$, suppose $y(\lambda)\ge H^b$. Monotonicity gives the same lower bound on the entire integration interval. Absorb the first term of (10) with relative error $o(1)$ and integrate. Using absolute continuity and $`y(\lambda_*)=o(1)`$ by the full pressure limit gives

~~~math
      \ln\frac{\ln(\lambda_*/a_0)}{\ln(\lambda/a_0)}
       \le \frac{1+O(\epsilon)}L\ln\frac{y(\lambda_*)}{y(\lambda)}
                     + C_\epsilon y(\lambda_*)+o(1)
       \le (1+O(\epsilon)) b+o(1).
~~~

For $`b<b_a(\lambda)`$ choose $`a_0`$ sufficiently close to $\min(a,\lambda)$ from below and $`\lambda_*`$ sufficiently close to one for the left side to exceed $b$. Choose $\epsilon$ small afterwards. This rules out even a subsequence with $y(\lambda)\ge H^b$ and proves the pressure estimate. Apply the insertion bound for the first line of (1). For the second, take a slightly larger fixed $\lambda'$ with $`b<b_a(\lambda')`$ and use $`d_1(\lambda'H)\ge\lambda H/2`$ eventually. All other coefficients are nonnegative.

## The collision threshold reached by this estimate

For $r\sim K nH^2$ with $\deg(\beta)\ln(20n)=o(r)$, let $`R_r`$ be the average size of the sum class of a uniform $r$-subset. If $4K\le a^{2-2/e}$ then

~~~math
                              \ln R_r=o(r).                           \tag{11}
~~~

Indeed the [disjoint difference estimate (3)](the-ranked-sizes-of-equal-sum-classes.md#upper-bounds-at-the-critical-order) gives

~~~math
      R_r\le Z_{[0,n)}(\lambda H/2)
                       \sum_{j=0}^r\left(\frac{4r}{n\lambda^2 H^2}\right)^j .
~~~

Use (2), then send $\lambda$ up to $a^{1-1/e}$. This applies unchanged in every prime reduction preserving the binary sum partition. The full lower transition above $K=1/4$ leaves an interval when $`a<1`$, and the uniform exponential growth conjecture remains open.
