# Matching a random binary sum to its translate by the next power

Let $p$ be an $n$-bit prime, with $x$ of order at least $n$ modulo $p$. For a mask $`I\subseteq\{0,\ldots,W-1\}`$ write $f_I(y)$ for the number of binary words on $I$ with sum $y=\sum_{i\in I}b_i x^i$. Put

~~~math
 m_I(v)=2^{-|I|}\sum_y\min(f_I(y),f_I(y+v)),\qquad
 v_s=x^{W+s},\qquad D_{I,s}=1-m_I(v_s).
~~~

The largest fraction of words admitting an injection into the same cube that adds $v$ to their sum is $m_I(v)$. Match the two fibers separately for each $y$. Thus $D_{I,s}$ is the total variation distance of the uniform word's sum from its translate by $v_s$.

For $1\le r\le W$ and $0<\eta<1$ let $K_{W,r}(\eta)$ be the maximum number of pairwise disjoint masks on each of which $D_{I,s}\le\eta$ for every $0\le s<r$. These injections may have different domains. We give a [common-domain construction](#one-domain-for-a-whole-box-of-translations) below.

## Disjoint masks

If $W\ge4096$, $n\ge W^2$ and some $m_I(v_0)>0$, then there is a nontorsion algebraic unit $\alpha$ of degree $d\le W$ reducing to $x$. Write $H=\ln M(\alpha)$ and $A=(e^{2H}-1)^{-1}$. For any pairwise disjoint masks,

~~~math
 \sum_I m_I(v_0)\le A,\qquad
 K_{W,r}(\eta)\le\left(\frac{\pi}{2}+o(1)\right)\eta^2 A
                      \quad(\eta\to0).                                 \tag{1}
~~~

The error is uniform. In particular $K$ successful disjoint masks with $K>0$ certify $H\le\frac12\ln(1+(\pi/2+o(1))\eta^2/K)$.

The small-error bound is sharp along any sequence of such lifts with $H\to0$ satisfying

~~~math
 \eta\to0,\qquad Q=\frac{\pi\eta^2}{4H}\to\infty,\qquad
 \frac{r(r-1)}Q+r(\eta^2+\varepsilon)\to0,\qquad
 \varepsilon=\frac{d\ln(3W)}{WH}.
~~~

In this range

~~~math
                  K_{W,r}(\eta)=(1+o(1))Q.                             \tag{2}
~~~

Both results also hold directly at a nontorsion algebraic unit with sums in its field, or given such a unit reducing to $x$ with

~~~math
                (W+r)H+d\ln(2W+2r)<\ln p.                             \tag{3}
~~~

In these versions there is no requirement $n\ge W^2$ or prior assumption of a successful match.

To see the lift assertion, a single matching pair gives a relation $X^W-\sum_{i<W}c_i X^i$ at $x$ with $`c_i\in\{-1,0,1\}`$. Remove factors $X$ and take a monic irreducible factor $P$ vanishing at $x$. Its constant term is a unit and $H\le\ln(W+1)$. A cyclotomic factor would have order at least $n$ and [too large a degree](a-degree-j-certificate-from-one-phase-ratio-with-exponentially-small-error.md#transfer-to-one-polynomial). Now (3) follows from the stated sizes. Under (3), equality of any two binary sums or a difference equal to $v_s$ for $s<r$ holds modulo $p$ exactly when it holds at $\alpha$. Indeed a nonzero algebraic difference after subtracting the requested translation, if any, has absolute norm at most $\exp((W+r)H)(2W+2r)^d<p$. Reduction to zero would force divisibility by $p$. This preserves the matching fractions.

## One linear functional for every mask

Write $`w_i=\mathop{\mathrm{col}}(\alpha^i)`$ in the power basis. There is a real linear functional $\ell$ on the real coordinate space with

~~~math
 \ell(1)=1,\qquad a_i=\ell(\alpha^{-i}),\qquad
 |a_i|\le1\quad(i\ge1),\qquad \sum_{i\ge1}a_i^2\le A.                 \tag{4}
~~~

Here and below we identify field elements with their columns. For $L\ge d$ put $G_L=\sum_{0\le i<L}w_iw_i^{\mathsf T}$ and $q_L=w_L^{\mathsf T}G_L^{-1}w_L$. By the [concavity and limiting slope of the Gaussian cost](the-cost-of-a-single-new-power-in-a-prime-cycle.md#matching-the-volume-and-the-slope),

~~~math
             1+q_L=\det G_{L+1}/\det G_L\longrightarrow e^{2H}.
~~~

Use $`\ell_L(z)=w_L^{\mathsf T}G_L^{-1}\mathop{\mathrm{col}}(\alpha^L z)/q_L`$, extended linearly. It takes value one on $1$, and summing the squared values on $\alpha^{-1},\ldots,\alpha^{-L}$ gives $1/q_L$. For fixed $i$ and $L\ge d+i$, Cauchy–Schwarz and $G_L\succeq G_{L-i}$ give $|\ell_L(\alpha^{-i})|^2\le q_{L-i}/q_L\to1$. The first $d$ negative powers form a basis, so a subsequence converges. Passing to the limit on every finite sum gives (4).

For each $I,s$ set $A_{I,s}=\sum_{i\in I}a_{W+s-i}^2$. Twice the centered binary sum, divided by $\alpha^{W+s}$ and tested with $\ell$, has the law of

~~~math
                  Z=\sum_{i\in I}a_{W+s-i}\xi_i
~~~

for independent fair signs $\xi_i$. Translation by $\alpha^{W+s}$ adds two. Testing total variation on half-lines shows every half-open interval of length two has mass at most $D_{I,s}$. Testing $[-1,1)$ gives

~~~math
              m_I(v_s)\le\Pr(|Z|\ge1)\le A_{I,s}.                     \tag{5}
~~~

In particular the first bound in (1) follows. For a random mask of site inclusion probabilities at most $\delta$ we also have $\mathbb E m_I(v_s)\le\delta A$.

As $D_{I,s}\to0$, necessarily $\sigma^2=A_{I,s}\to\infty$ by covering $[-2\sigma,2\sigma]$ and using Chebyshev's inequality. The bounded coefficients give $Z/\sigma\Rightarrow N(0,1)$ by the central limit theorem for bounded summands with diverging total variance. Cover $[-c\sigma,c\sigma)$ by at most $c\sigma+1$ intervals of length two. Taking the lower limit of $\sigma D_{I,s}$ and then $c\downarrow0$ gives at least $\sqrt{2/\pi}$. This holds along every sequence. Thus a successful mask requires $A_{I,0}\ge(2/\pi-o(1))/\eta^2$. Summing proves (1).

## The error on a random mask

Include sites independently with probability $\delta>0$ and put $V=\delta A$. We prove that for $V\ge1$, $\varepsilon\le1$ and $s\delta\le1/2$,

~~~math
       \mathbb E\left(\sqrt V D_{I,s}-\sqrt{2/\pi}\right)^2
                 \ll \varepsilon+s\delta+1/V .                         \tag{6}
~~~

Work in the field. For a fixed mask let $Y_I$ be its fair binary sum, and denote by $\mathcal J_I(v)$ the mutual information in nats about an independent fair bit $B$ from $Y_I+Bv$. For width $w$ let $F_w$ be the expected Shannon entropy of $Y_I$ given a Bernoulli mask on the first $w$ sites. The increments are $`\delta\,\mathbb E\mathcal J_I(\alpha^w)`$ and are nonincreasing. Indeed shifting the sites and target one place preserves information, and adding the random first site's digit given its inclusion status is independent additive noise. The [norm packing bound (8)](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent) gives $F_W\le WH+d\ln(3W)$. Bound the increment at $W+s$ by $F_W/W$ and retain the event that none of the intervening $s$ sites is included. For the original width-$`W`$ mask this gives

~~~math
       \mathbb E\mathcal J_I(\alpha^{W+s})
          \le \frac H\delta(1+\varepsilon)(1-\delta)^{-s}.              \tag{7}
~~~

The last factor is one at $s=0$, including when $\delta=1$.

Observe $I$ and $Y=Y_I+B\alpha^{W+s}$ and put $\beta=\mathbb E[2B-1\mid I,Y]$. Subtracting the two conditional mass functions gives $D_{I,s}=\mathbb E[|\beta|\mid I]$. The binary entropy inequality gives $\mathbb E[\beta^2\mid I]\le2\mathcal J_I(\alpha^{W+s})$ by the second derivative of relative entropy with respect to the fair law. The projected centered reading $Z'=Z+(2B-1)$ is measurable from $I,Y$. Therefore

~~~math
  \mathbb E\beta Z'=1,\qquad
  \mathbb E(Z')^2=1+\mathbb E A_{I,s}\le1+V,\qquad
  \mathbb E\beta^2\le\frac{1+O(\varepsilon+s\delta)}V,
~~~

using $2H/\delta\le1/V$ in (7). Expanding the square and using Cauchy–Schwarz respectively gives

~~~math
 \mathbb E\left(\beta-\frac{Z'}{1+V}\right)^2
        \ll \frac{\varepsilon+s\delta+1/V}{V},\qquad
 0\le V-\mathbb E A_{I,s}\le 1+O(V(\varepsilon+s\delta)).
~~~

Since $`\mathop{\mathrm{Var}}(A_{I,s})\le V`$ by independence and (4), dividing the squared deviation of $1+A_{I,s}$ from $V$ by $V$ yields

~~~math
        \mathbb E\left(\sqrt{1+A_{I,s}}-\sqrt V\right)^2
               \ll 1+V(\varepsilon+s\delta).
~~~

For completeness, a fair sign sum with coefficients $|b_i|\le1$ and variance $\sigma^2\ge1$ has expected absolute value $\sqrt{2/\pi}\sigma+O(1)$. Use the integral of $1-\prod_i\cos(b_i t)$ against $`2\,dt/(\pi t^2)`$ on the positive axis. For $0\le t\le1$, expansion of $\ln\cos$ bounds the difference of the product from $e^{-\sigma^2t^2/2}$ by $C\sigma^2t^4e^{-\sigma^2t^2/2}$. The integral of the error is bounded here and on the remaining tail. Apply this estimate to $Z'$ conditionally on $I$. By conditional Jensen the squared error in replacing $D_{I,s}$ by $\mathbb E[|Z'|\mid I]/(1+V)$ is bounded in mean by the squared error for $\beta$ above. The estimate for $\sqrt{1+A_{I,s}}$ now gives (6).

To prove (2), color the $W$ positions independently and uniformly with $k=\lfloor(1-\gamma)Q\rfloor$ colors, each giving a mask with $\delta=1/k$. Choose $\gamma\downarrow0$ slowly enough that $H+1/Q=o(\gamma)$ and $r\varepsilon+r(r-1)/k+rkH=o(\gamma^2)$. The sum of (6) over $s<r$ is then $o(\gamma^2)$. Since $\eta\sqrt{A/k}\ge\sqrt{2/\pi}+c\gamma$ for an absolute $c>0$, the expected fraction of colors failing any test tends to zero. This proves the lower bound, and (1) gives the upper bound.

## One domain for a whole box of translations

Suppose $j\to\infty$, $j^2\le n$ and the [fixed-weight increment](the-optimal-rate-from-one-new-power-on-an-arbitrarily-short-prefix.md#a-fixed-weight-and-an-exact-limit) $u=g_j(1)$ tends to zero. At the **same prime and multiplier**, take the longer prefix $W=\lfloor j^{3/2}\rfloor$. Let $L,r,R$ be positive integers with

~~~math
                         L\to\infty,\qquad R^2r^3Lu\to0.               \tag{8}
~~~

There exist $(1-o(1))L$ pairwise disjoint masks of size at most $2W/L$ with the following property. On each mask one domain of fraction $1-o(1)$ of all its binary words admits an injection for every one of the $(2R+1)^r$ distinct translations

~~~math
                    \sum_{s=0}^{r-1}c_s x^{W+s},\qquad
                          c_s\in\mathbb Z,\quad |c_s|\le R.             \tag{9}
~~~

Each injection stays inside that mask's cube. Images may be reused for different translations. Thus any source word in the domain gives signed representations of the entire box on this mask, with the signs at each site constrained by the same source bit. For fixed $R$ this works for every $r=o(u^{-1/3})$ by taking $L$ to grow sufficiently slowly.

Indeed the [local inverse bound (10)](a-degree-j-certificate-from-one-phase-ratio-with-exponentially-small-error.md#a-local-inverse-bound-at-weight-one) supplies a nontorsion unit of degree $d\le j$ reducing to $x$, with $H\ll u$. The [degree estimate used in (8) of the fixed-weight proof](the-optimal-rate-from-one-new-power-on-an-arbitrarily-short-prefix.md#keeping-the-weight-fixed) gives $u^{-1},H^{-1}\ll(\ln j)^3$ and $H^{-1}\ll(\ln d)^3$ as $d\to\infty$. Bounded degree is excluded by finiteness at bounded measure. Thus $\varepsilon=o(1)$, (3) holds and $r<d$ eventually. Different coefficient vectors in (9) give distinct sums at $\alpha$, since their difference after removing $\alpha^W$ has degree less than $d$. They stay distinct after reduction by the norm bound $(W+r)H+d\ln(2Rr)=o(n)$.

Color independently with $k=rL$ colors, grouped into $L$ groups of $r$ colors. Within each group assign mask $I_s$ to target $v_s$. Equation (7) and the posterior second moment give $\mathbb E D_{I_s,s}\ll\sqrt{k u}$ since $s/k\le1/L$. For one mask $I=I_s$ the largest common fraction of sources for all multiples $a v_s$ with $|a|\le R$ is

~~~math
          2^{-|I|}\sum_y\min_{|a|\le R} f_I(y+a v_s)
                           \ge1-2R D_{I,s}.
~~~

Choose this minimum number of sources in each fiber and inject them into each requested fiber separately. For the inequality, the drop to the minimum is bounded by the sum of positive drops over the $R$ successive steps in each direction. Each step summed over $y$ costs $2^{|I|}D_{I,s}$.

Use the product of these domains and injections on the union of the $r$ masks. The expected missing fraction is at most $O(Rr\sqrt{k u})=o(1)$ by (8). Each union has binomial size of mean $W/L\to\infty$, so its probability of exceeding twice that mean is $o(1)$. Markov's inequality and averaging give a coloring with the asserted disjoint unions.

At the same longer prefix, the sharper count (2) applies for example at $\eta=u^{1/4}$ and $r=o(u^{-1/4})$. It gives $K_{W,r}(\eta)\sim\pi\sqrt u/(4H)\gg u^{-1/2}$ for the separate-domain question.

## The remaining uniform bound

For any one fixed $0<\eta<1$, uniform exponential growth of ordinary binary sums is equivalent to boundedness of $K_{W,1}(\eta)$ over sufficiently large $W$, $n\ge W^2$ and eligible $p,x$. Indeed a positive infimum of $H$ bounds $K$ by $(1-\eta)K\le A$ whenever $K>0$. If the infimum is zero, take units with $H\to0$, set $\eta'=H^{1/4}$ and choose $W$ large enough at each unit that $\varepsilon\to0$. Take [eligible reductions at sufficiently large bit lengths](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent) with $n\ge W^2$ satisfying (3). Then (2) gives $K_{W,1}(\eta)\ge K_{W,1}(\eta')\to\infty$. The same reference gives the binary growth equivalence. A uniform bound on this disjoint packing remains open.
