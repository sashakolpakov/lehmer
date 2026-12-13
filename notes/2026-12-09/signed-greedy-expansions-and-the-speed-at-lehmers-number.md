# Signed greedy expansions and the speed at Lehmer's number

For a Salem number $1<\beta<2$ put $H=\ln\beta$. Let $v(\beta)$ be the limiting expected distance per step of the lazy walk on the generators $1,\beta,\ldots,\beta^{n-1}$ after $n$ steps. The previous note proves that the limit exists and agrees with the limiting speed at the prime reductions of this same number when $n=\lfloor\log_2p\rfloor$. A signed expansion on the real line gives two quantitative bounds. At the real degree-ten Lehmer root $\tau$,

```math
                          0.030021\lt v(\tau)<0.07788 .
```

For all sufficiently small $H$, with $L=\ln(1/H)$ and absolute implied constants,

```math
       L+1+\ln 2-O(\sqrt H\,L)
        \ \le\ \frac{H}{v(\beta)}
        \ \le\ L+\ln L+1+\ln 2+O\!\left(\frac{\ln L}{L}\right).
```

The width tends to infinity at each fixed Salem number before $H$ varies. A uniform positive lower bound for $H$ remains open. [Definition of the walk, existence of the limit and prime transfer](the-leading-escape-speed-at-salem-numbers-near-one.md)

## A pressure bound at a fixed real source

Define the gap $s$ and the function $A_s(t)$ by

```math
    s=\left\lceil H^{-1}\ln\frac{1+\beta^{-1}}{\beta-1}\right\rceil,
    \qquad
    (1+e^{2t})e^{-sA_s(t)}=1-e^{-A_s(t)},\qquad t\ge0 .
```

There is one positive solution for each $t$. Write $I$ for any number such that every fixed-time endpoint has probability at most $\exp(-In+o(n))$. Then, for every $t>0$,

```math
        F^{-1}(I)\ \le\ v(\beta)\ \le\ \frac{A_s(t)-I}{t},
        \qquad F(u)=\mathop{\rm arsinh}(u)+u\mathop{\rm arsinh}(1/u),
        \quad F(0)=0 .
```

For the lower bound, the generating function of the absolute value of an arbitrary integer coefficient is $(1+z)/(1-z)$ for $0<z<1$. A ball of radius $un$ has at most $\exp(nF(u))$ words, by bounding its coefficient sum at $z=\exp(-\mathop{\rm arsinh}(1/u))$. Thus for each $F(u)<I$ the probability of distance at most $un$ tends to zero.

For the upper bound, write $B=(1+\beta)/2$. An integer multiple $q\beta^{n-1}$ first puts the expanding coordinate of the target in $[-B\beta^{n-1},B\beta^{n-1}]$. Nearest integer rounding gives $\mathbb E|q|=O_\beta(1)$ by the geometric sum of the expected absolute coefficients. The deterministic bound is $|q|=O_\beta(n)$. Descend through positions $j=n-1,\ldots,0$, maintaining $|x|\le B\beta^j$ for the current residual. If $|x|>B\beta^{j-1}$, subtract its sign times $\beta^j$. The new absolute residual is at most $(\beta-1)\beta^j/2\le B\beta^{j-1}$. If the position is skipped, the same invariant holds at the next position. The final residual is bounded by $B/\beta$. If a new nonzero is used at $k<j$ after one at $j$, then

```math
          \tfrac12(1+\beta^{-1})\beta^k
             < \tfrac12(\beta-1)\beta^j,
```

so consecutive nonzero digits are at least $s$ sites apart. Allowing equality in the definition of $s$ only enlarges the set of words counted below.

Let $U$ be the closed convex hull of the signed unit-circle embedding vectors of the nonnegative powers of $\beta$, and use its gauge on their real span. For a signed $s$-separated word $Y$, let $w(Y)$ count its nonzeros and $Y_c$ denote its unit-circle coordinates. Fix a real linear functional $\ell$ of dual norm at most one. A jump at site $j$ contributes the combined weight

```math
      e^t\left(e^{t\ell((\beta^j)_c)}
                    +e^{-t\ell((\beta^j)_c)}\right)\le 1+e^{2t}
```

to the sum of $\exp(t[w(Y)+\ell(Y_c)])$ over its two signs. The generating sum over all signed separated words is therefore at most $C_{\beta,t}\exp(nA_s(t))$. Indeed the upper comparison counts a last zero by the preceding length and a last jump of weight $1+e^{2t}$ by the length $n-s$; its positive exponential solution is exactly the displayed defining equation.

For $\eta>0$ take a finite net in the dual unit sphere such that the largest net evaluation at each vector is at least $(1-\eta)$ times its gauge. Consequently the number of candidate words with $`w(Y)+\|Y_c\|_U>an`$ is at most

```math
         C_{\beta,t,\eta}\exp\bigl(n[A_s(t)-t(1-\eta)a]\bigr).
```

For any one candidate and one allowed top correction $q$, the expanding coordinate of a walk endpoint represented to this accuracy lies in an interval of bounded length. Its other embedding coordinates have magnitude at most $n$. Lattice packing in the Minkowski embedding gives only $O_\beta((n+1)^d)$ possible native endpoints, where $d$ is the fixed degree. There are polynomially many $q$. Thus when $t(1-\eta)a>A_s(t)-I$, the probability of any such costly candidate shadowing the original walk tends to zero. At every target there is at least one candidate by the real expansion.

The unit-circle correction in the preceding speed proof can be made at cost $`(1+\eta)\|Y_c\|_U+o_\beta(n)`$ in expectation on the successful event. Here is the dependence needed for the coefficient one. Finite convex hulls of signed orbit vectors at indices beyond any fixed $J$ can contain $(1-\eta')U$ for arbitrarily small $\eta'>0$. Use such a hull, round coefficients at its finitely many sites, and take $J$ large enough that restoring the contracting coordinate via the fixed integral basis costs at most $\eta'$ times the correction length. Restoring the expanding coordinate by ordinary greedy subtraction costs $O_\beta(\ln n)$. Its effects on the remaining coordinates and the final rounding errors are $o_\beta(n)$. The original neutral displacement has expected gauge $O_\beta(\sqrt n)$, and the original contracting displacement, the signed greedy word's contracting coordinate, and the top correction have bounded expected absolute size. Choosing $\eta'$ sufficiently small gives the asserted coefficient. On the exceptional event the initial walk word already costs at most $n$. Letting $\eta$ decrease to zero gives the pressure upper bound. [Details of the finite-hull correction](the-leading-escape-speed-at-salem-numbers-near-one.md#correcting-the-approximation-in-the-order)

## Expansion near one

Put $h=A_s(0)$. Since $sH=L+\ln2+O(H)$ and

```math
        \frac{2\beta}{\beta+1}\le
        \frac{2e^{-sH}}{1-e^{-H}}
        \le \frac{2\beta^2}{\beta+1},
```

the increasing function $x\mapsto sx+\ln(1-e^{-x})$ has derivative at least $s$ and gives $0\le h-H=O(H/s)$. Differentiating the pressure identity yields

```math
       A_s'(0)=\frac1{s+1/(e^h-1)},\qquad
       \frac H{A_s'(0)}=L+\ln 2+1+O(H).
```

For $0\le t\le1$, $0<A_s'(t)\le2/s$ follows from the same identity. A second differentiation gives $|A_s''(t)|\ll1/s$, since $A_s(t)\ge H$ and $sH\to\infty$. Use $I=H(1-O(e^{-c/H}))$ from the native Fourier bound. With $t=\sqrt H$, Taylor's theorem in the pressure estimate gives $v(\beta)\le A_s'(0)+O(\sqrt H/s)$. On the other side, $F(u)=u\ln(2e/u)+O(u^3)$ as $u$ decreases to zero. Solving $F(u)=I$ gives $H/u=L+\ln L+1+\ln2+O(\ln L/L)$. These prove the asserted bounds. [Pointwise native probability estimate](the-leading-escape-speed-at-salem-numbers-near-one.md#concentration-at-a-single-native-endpoint)

## The degree-ten root

For the root of $T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$ in $[1.1762808182598,1.1762808182601]$, the unrounded gap lies in $[14.47999,14.48000]$. Hence $s=15$. At stride four the Gaussian return estimate supplies

```math
       I=\tfrac14\ln\frac{D_\sigma}{D_{\sigma/\beta^4}},
       \qquad \sigma=\sqrt8/\pi,\qquad
       D_a=\sum_{j\in\mathbb Z}\exp(-j^2/(2a^2)).
```

Interval evaluation gives $0.15608278090660<I<0.15608278090681$. For both sums $a<1$, so truncation to $|j|\le16$ loses less than $10^{-60}$ by a geometric tail starting at $17$. Direct substitution gives $F(0.030021)<0.15608160$. At $t=31/40$ and $`h_*=0.22339418`$ the quantity $`1-e^{-h_*}-(1+e^{2t})e^{-15h_*}`$ is larger than $4.18\cdot10^{-8}$. Thus $`A_{15}(31/40)<h_*`$ and $`(h_*-I)/(31/40)<0.086854`$. This uses a phase-independent bound on the signed-word weights.

The four actual unit-circle angles give the sharper upper endpoint. Their representatives $\zeta_1,\ldots,\zeta_4$, one in the upper half-plane for each pair, are multiplicatively independent modulo roots of unity. In a putative relation send any chosen $\zeta_j$ to $\tau$ by a splitting-field automorphism. None of the other three representatives maps to the reciprocal $\tau^{-1}$, so taking absolute values forces that exponent to vanish. The orbit of the four phases is therefore dense in the full product torus, and $U$ is the product of four unit disks. Its gauge is the largest absolute value of the four complex coordinates. Bounding real projections on each circle using arbitrarily fine finite nets suffices to bound the gauge.

Take $t=1$, an angle $\theta$ of a neutral conjugate and a starting phase $\phi$. The weight of a jump in the generating sum for projection on this phase is $b_j=2e\cosh(\cos(\phi+j\theta))$. For a block of $N$ sites, the generating sum obeys $Z_j=Z_{j-1}+b_{j-1}Z_{j-15}$ at lengths $1\le j\le N$, with $Z_i=1$ at $i\le0$. Forgetting the gap conditions across block edges bounds the full word pressure by $N^{-1}\sup_\phi\ln Z_N$. The remaining incomplete block has fixed length and contributes zero to the limiting rate.

The integer certificate below takes $N=8192$, $1024$ initial phases, and a table of weights on $8192$ equally spaced angles. The rational turns with numerators $174485970,297215614,381277082,446150494$ and denominator $10^9$ approximate the four conjugate angles within $10^{-9}$ turns each. To verify this, bracket the four distinct zeros of the trace polynomial $X^5+X^4-5X^3-5X^2+4X+3$ by evaluating it at twice the cosine at the endpoints of these angular intervals. The fifth root corresponds to the real conjugates.

Put $\lambda=1.2633$. For each sampled initial phase and angle the certificate rounds the weights up and bounds $Z_j/\lambda^j$ by a recurrence in integers scaled by $2^{36}$. It proves $Z_N<\lambda^N$ on all these discretized blocks. The logarithm of $2e\cosh(\cos u)$ is $1$-Lipschitz in radians. A word uses at most $\lceil N/15\rceil$ nonzeros, so moving to the nearest initial phase and table entry, including the error of the conjugate angle, costs per site at most

```math
   \frac{\lceil N/15\rceil}{N}
   \left(\frac{\pi}{1024}+\frac{\pi}{8192}+\frac{2\pi N}{10^9}\right)
       < 0.000234 .
```

Using this pressure in the same rare-word bound yields $v(\tau)\le\ln(1.2633)+0.000234-I<0.07788$. The transfer computation uses only integer and rational arithmetic. [Standalone block certificate](verify_lehmer_signed_word_pressure.py)
