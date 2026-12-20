# A Fourier cover for the transition in the pressure

The transition width in the [fixed-unit pressure bound](a-pressure-bound-for-spread-at-a-fixed-unit.md#how-narrow-the-pressure-transition-must-be) can be measured by the portion of the circle on which a step distribution has Fourier transform close to one. We allow a mixture of strides. This controls the slopes on both sides of **any interior slope** and gives a lower bound for the second derivative at that point whenever it exists.

## The frequency set

Let $\beta$ vary over nontorsion algebraic units of degree $d$ and log Mahler measure $H\to0$. Use the pressure in the logarithm of its argument,

~~~math
 p(x)=\lim_{n\to\infty}\frac1n\ln\int
       \exp\left(e^x\sum_{i=0}^{n-1}\Re\chi(\beta^i)\right)d\chi ,
~~~

with Haar probability on the characters of the additive group $\mathbb Z[\beta]$. For fixed $C>0$ take the positive integer strides $r$ with $rH\le C$ and $\mathbb Q(\beta^r)=\mathbb Q(\beta)$. For each such stride let $b_l$ be the $`l`$th coordinate of the projection of $e_0$ onto the real span of the real and imaginary parts of the sequences $(z^l)_{l\ge0}$ for the contracting conjugates $z$ of $\beta^r$. Use the probability on positive integers

~~~math
      \nu_r(rl)=\frac{b_l^2}{a_r(1-a_r)}
                  \quad(l\ge1),\qquad a_r=1-e^{-2rH},
~~~

zero off those multiples. Indeed the [projection identities (4)](the-shifts-of-the-aligned-phases-at-the-factorial-crossing.md#an-explicit-cost-for-missing-translates) give $b_0=\sum b_l^2=a_r$, $|b_l|\le a_r$ and $\sum l b_l^2\le d$.

Take any convex combination $\nu$ of these laws, giving stride one weight at least $1/2$. The choices may vary with the unit. Write $e(t)=\exp(2\pi\mathrm i t)$ and take normalized length on the circle $\mathbb T$. Set

~~~math
 \begin{aligned}
       \rho(\omega)&=\left(\sum_h\nu(h)|1-e(h\omega)|^2\right)^{1/2},
       &E_\eta&=\{\omega\in\mathbb T:\rho(\omega)\le\eta\},
       \\ W&=|E_\epsilon|,\qquad 0<\epsilon<1/2\ \text{fixed},
       &D&=W/H .
 \end{aligned}
~~~

**Theorem.** Take any $u>0$ with $2u/H\to\theta\in(0,1)$ and any $x$ such that $`p'_-(x)\le2u\le p'_+(x)`$. These points exist by [convexity and growth of the pressure](a-pressure-bound-for-spread-at-a-fixed-unit.md#conditioning-on-two-exact-lengths). Then $e^x\sim H$ and for each fixed $c>0$,

~~~math
       \boxed{\displaystyle
            p'_+(x-cD)=o(H),\qquad
            p'_-(x+cD)\ge(1-o(1))H .}                                \tag{1}
~~~

At any sequence of such points with $p$ twice differentiable,

~~~math
       \boxed{\displaystyle
                  \frac{p''(x)W}{H^2}\longrightarrow\infty.}            \tag{2}
~~~

We have $H/d\ll_{\epsilon,C} W\ll_\epsilon H$. In particular the interval of logarithmic arguments whose subgradients meet $[\delta H,(1-\delta)H]$ has diameter $o(D)$ for each fixed $0<\delta<1/2$. Apply (1) at the midpoint slope $H/2$ and use monotonicity. The conclusion about $e^x$ follows from the [limiting pressure](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement), since $p(\ln H+v)/H\to(e^v-1)_+$ and the one-sided slopes converge by convexity at every fixed $v\ne0$.

## Size of the frequency set

The first moment of each $\nu_r$ is $O_C(d/H)$ by the projection identities. Hence $`\rho(\omega)^2\ll_C\|\omega\|_{\mathbb T}d/H`$, using $|1-e(t)|^2\ll |t|$. This proves the lower bound for $W$. On $E_\epsilon$ we have $\Re\widehat\nu_1\ge1-\epsilon^2$ by the weight on stride one. Thus Parseval gives

~~~math
            W\le (1-\epsilon^2)^{-2}\sum_h\nu_1(h)^2
                   \le (1-\epsilon^2)^{-2}\|\nu_1\|_\infty
                   \ll H .
~~~

More generally for any fixed positive integer $k$,

~~~math
        W\le (1-\epsilon^2/2)^{-2k}\|\nu^{*k}\|_2^2 ,
~~~

since $\Re\widehat\nu=1-\rho^2/2$. Thus the scale also controls comparisons using any fixed convolution power. The width bound improves when the near-one frequencies take up a smaller share of the second moment.

We will need a further saving at a smaller fixed tolerance,

~~~math
                   |E_{\epsilon/k}|\le W/k .                          \tag{3}
~~~

Indeed $\rho$ is subadditive by the triangle inequality in $L^2(\nu)$. The $k$-fold sum of $E_{\epsilon/k}$ lies in $E_\epsilon$. Here is a direct circle measure argument. For $0<\eta<\epsilon/k$ cover $E_\eta$ by all grid intervals of length $1/q$ meeting it, with $q$ prime. For $q$ sufficiently large every sum of $k$ left endpoints, together with the interval of length $1/q$ starting there, lies in $E_\epsilon$ by continuity. By Cauchy–Davenport in $\mathbb Z/q\mathbb Z$ these intervals occupy measure at least $\min(1,k|E_\eta|-(k-1)/q)$. Let $q\to\infty$ and use $W<1$. To handle a closed sublevel set use the same argument with initial tolerance $\epsilon/k$ and final tolerance $\epsilon+\xi$, then let $\xi\downarrow0$ by continuity from above.

## The two lists and a bound for arbitrary site weights

At a fixed unit let $n\to\infty$, $j=\lceil un\rceil$. Choose two uniform ordered lists of length $j$ from $[0,n)$ with replacement, conditioned on equal sums of the corresponding powers of $\beta$. Let $Y$ be the common sum, $N_i,N_i'$ their multiplicities at position $i$ and $L_i=N_i+N_i'$. At this fixed unit for any real $v_i$ we have

~~~math
      \ln\mathbb E\exp\left(\sum_i v_iL_i\right)
          \le o(n)+\sum_i[p(x+v_i)-p(x)].                            \tag{4}
~~~

The error is uniform in the weights. In the [fixed-length calculation (5)–(7)](a-pressure-bound-for-spread-at-a-fixed-unit.md#conditioning-on-two-exact-lengths) the weight here is placed on **both** lists. The cosine coupling becomes exactly $e^{x+v_i}$. Dropping the two length conditions in the positive expansion gives the upper bound by [the pressure inequality for site weights](a-pressure-bound-for-spread-at-a-fixed-unit.md#a-pressure-inequality-with-arbitrary-site-weights). The original constrained normalizer has log $np(x)+o(n)$ as proved there.

We take widths arbitrarily large at each successive unit. In particular $d\ln(6n)=o(nH)$ and we can make the error in (4) be $o(nW)$ along the sequence. We can use the [conditional position theorem (5)](from-real-moments-to-the-positions-in-a-list.md#an-inverse-theorem-for-one-sum) at real order two and the [translate bound (11)](from-real-moments-to-the-positions-in-a-list.md#translation-estimates-for-the-predicted-set). Indeed $j/(nH)\to\theta/2$. To realize the same law at a prime, reduce at an arbitrarily large prime having a root of the minimal polynomial of $\beta$. Such primes exist by evaluating the polynomial at a sufficiently large multiple of all primes through a given bound and using the unit constant term. Choose the prime above $(6n)^d e^{nH}$, so every equality of the readings used here is preserved in both directions by the algebraic norm bound.

Consequently there is a set $T=T_Y$ of $\lfloor\theta n\rfloor$ positions such that, with $U_T$ uniform on $T$,

~~~math
 \begin{aligned}
     \mathbb E\left\|\frac{\mathbb E[L\mid Y]}{2j}
                           -U_T\right\|_{\rm TV}&=o(1),
     \\ \sum_h\nu(h)\,\mathbb E|T\triangle(T+h)|&=o(n).
 \end{aligned}                                                        \tag{5}
~~~

The first line uses the same conditional law for both lists. The second follows uniformly in the mixture, since $a_r(1-a_r)\gg_C rH$. We work on the cycle of positions modulo $n$, where the symmetric differences can only decrease relative to the integer shifts.

## A family of candidate sets with small log size

Write $P_\eta$ for the orthogonal projection onto the frequencies $l/n\in E_\eta$ on the cycle of $n$ positions. It preserves real vectors by symmetry. For $f=\mathbf1_T$, using counting measure for Euclidean norms,

~~~math
       \mathbb E\|(1-P_\eta)f\|_2^2
           \le \eta^{-2}\sum_h\nu(h)\,\mathbb E|T\triangle(T+h)|
                 =o(n)                                               \tag{6}
~~~

for each fixed $\eta>0$. This is Parseval applied to the shifted differences. Fix $k$ and take $\eta=\epsilon/k$. For each unit and all sufficiently large $n$, the real dimension of the projected space is at most $2nW/k$. Indeed grid proportions in a closed set have upper limit at most its measure, so use (3).

Fix $0<\delta<1$. Cover the ball of radius $\sqrt n$ in this space by balls of radius $\delta\sqrt n$ with centers in the space. By the volume bound from a maximal separated set, the number needed is at most $(1+2/\delta)^{2nW/k}$. Round each center to its nearest indicator of a set of size $\lfloor\theta n\rfloor$. This gives a deterministic family $\mathcal F$ in which we can choose $A=A_Y$ satisfying

~~~math
 \begin{aligned}
        \ln|\mathcal F|&\le \frac{2nW}{k}\ln(1+2/\delta),
        \\ \mathbb E|A\triangle T|&\le 4\delta^2 n+o(n),
        \\ \mathbb E L(A^c)&\le 2j\big(O_\theta(\delta^2)+o(1)\big),
          \qquad L(B)=\sum_{i\in B}L_i .
 \end{aligned}                                                        \tag{7}
~~~

Take a center covering $P_\eta f$. The squared distance from $f$ to this center is at most $`\delta^2 n+\|(1-P_\eta)f\|_2^2`$ by orthogonality, and rounding at most doubles the distance. This proves the second bound. The last uses (5) because $A$ is a function of the common sum.

## The pressure slopes

Take $\lambda=cW/H$ and $\theta_n=\lfloor\theta n\rfloor/n$. By Jensen, summing over the family in (7) and applying (4) with weight $\lambda$ on each candidate or $-\lambda$ on its complement, we have

~~~math
 \begin{aligned}
       \lambda\mathbb E L(A)&\le
          \ln|\mathcal F|+o(nW)+n\theta_n[p(x+\lambda)-p(x)],
       \\ -\lambda\mathbb E L(A^c)&\le
          \ln|\mathcal F|+o(nW)+n(1-\theta_n)[p(x-\lambda)-p(x)] .
 \end{aligned}
~~~

Divide by $n\lambda H=cnW$ and use (7) and $2j/(nH)\to\theta$. This gives

~~~math
 \begin{aligned}
       \frac{p(x+\lambda)-p(x)}{\lambda H}
         &\ge 1-O_{\theta,c}\left(\delta^2+
                          \frac{\ln(1+2/\delta)}k\right)-o(1),
       \\ \frac{p(x)-p(x-\lambda)}{\lambda H}
         &\le O_{\theta,c}\left(\delta^2+
                          \frac{\ln(1+2/\delta)}k\right)+o(1).
 \end{aligned}
~~~

The pressure secants do not depend on the chosen widths. Take the limit in the units, then $k\to\infty$ and $\delta\downarrow0$. Convexity and monotonicity give (1).

## A signed filter at a point of twice differentiability

Now assume $p''(x)$ exists. At each fixed unit $p'(x)=2u$. For a real filter $\mu\in\ell^1(\mathbb Z)$ use convolution on the position cycle after summing coefficients in each residue class. With $B_i=L_i-2j/n$, we claim

~~~math
      \limsup_{n\to\infty}
         \mathbb E\frac1n\sum_y |(\mu*B)_y|
                \le \sqrt{p''(x)}\,\|\mu\|_2 .                       \tag{8}
~~~

First suppose the support is finite. As in the [translated weights argument](a-pressure-bound-for-spread-at-a-fixed-unit.md#testing-many-translated-copies-of-one-weight), partition the output sites into a bounded number of classes so that within each class the translates of the reflected support are disjoint. The number of classes needed is at most one plus the square of the support size by greedy coloring. On a class $J$ take independent signs $\sigma_y$ and apply (4) to the exponent $`\lambda\sum_{y\in J}\sigma_y(\mu*B)_y`$. The centering subtracts the linear term up to $o(n)$ at fixed filter and $\lambda>0$. By disjointness, for each choice of signs the log moment is at most

~~~math
        o(n)+|J|\sum_i\max_{\pm}
          \left[p(x\pm\lambda\mu(i))-p(x)\mp2u\lambda\mu(i)\right] .
~~~

Averaging the exponential over signs produces a product of hyperbolic cosines. By Jensen the same log bound holds for the sum of the expected log hyperbolic cosines. Sum over the classes, divide by $n$ and apply Jensen to the even convex $\ln\cosh$ using absolute values of the filtered outputs. Thus with $A$ the left side of (8),

~~~math
        \ln\cosh(\lambda A)
          \le\sum_i\max_{\pm}
          \left[p(x\pm\lambda\mu(i))-p(x)\mp2u\lambda\mu(i)\right].
~~~

Let $\lambda\downarrow0$ to obtain (8). The extension to $\ell^1$ follows by truncation since $n^{-1}\sum_i|B_i|\le4j/n$. All constants for the support and truncation may depend on the fixed unit.

For a given $k$ choose a smooth real even function $g$ on the circle with $0\le g\le1$, equal to one on $E_{\epsilon/(2k)}$ and supported in $E_{\epsilon/k}$. This is possible by continuity of $\rho$ and compactness, for example by smoothing the indicator at an intermediate tolerance. Let $a$ be its Fourier coefficient sequence, so $a\in\ell^1$ and $a$ is real even. Use

~~~math
        \mu=a*\nu_1,\qquad
        \sum_i\mu(i)=1,\qquad
        \|\mu\|_2^2=\int_{\mathbb T} g^2|\widehat\nu_1|^2
                         \le W/k .                                   \tag{9}
~~~

For each unit take $n$ large enough also to meet (8) up to error $o(H)$ along the sequence. By (6),

~~~math
                  \mathbb E\|a*f-f\|_2^2=o(n).                       \tag{10}
~~~

The smoothing by $\nu_1$ will allow us to use this mean-square estimate against the sparse list. Specifically,

~~~math
                 \mathbb E\|\nu_1*L\|_2^2=O_\theta(nH^2).             \tag{11}
~~~

For one list the terms from the same slot contribute at most $j$ times the largest atom of the folded law of $\nu_1$, which is $O(H)$ for all sufficiently large $n$ at the fixed unit by the bound on the maximum atom and by truncation of its tail. For distinct slots the probability of any given difference modulo $n$ is $O_\theta(1/n)$. Indeed the [offset estimate (3)](the-sum-of-a-returning-list-and-a-set-of-positions.md#two-ways-to-hit-a-random-translate) gives at most $1/(nv_j)$ even using only the bound one for the modulus of the shifted average. Here $v_j$ is the ratio of successive return probabilities and $v_j\to\theta^2$ by the [return ratio limit (1)](the-conditional-law-of-a-fixed-number-of-slots-at-a-return.md#the-sampling-law). Each distinct pair therefore contributes at most $O_\theta(1/n)$, since the autocorrelation of the folded probability sums to one over the offsets. This gives (11) by the squared triangle inequality for the two lists.

By (5) applied to stride one, $`\mathbb E\langle f,\nu_1*L\rangle=2j(1-o(1))`$. Indeed a uniform point of $T$ followed by that step misses $T$ with probability $\sum_h\nu_1(h)|T\triangle(T+h)|/(2|T|)$, and the conditional one-slot error tends to zero. Since $a$ is even, Cauchy–Schwarz with (10) and (11) now gives

~~~math
       \mathbb E\langle f,\mu*L\rangle
          =\mathbb E\langle a*f,\nu_1*L\rangle=2j+o(nH).
~~~

Subtract the constant part of $L$ and apply (8) and (9). We obtain

~~~math
   (\theta(1-\theta)+o(1))H
        =\frac1n\mathbb E\langle f,\mu*B\rangle
        \le\sqrt{p''(x)W/k}+o(H).
~~~

Since $k$ is arbitrary, this proves (2). The estimates are necessary conditions along any sequence with vanishing log measure. A uniform bound on pressure curvature or a lower bound on transition width that excludes these conditions remains open.
