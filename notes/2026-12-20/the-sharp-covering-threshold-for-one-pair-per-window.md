# The sharp covering threshold for one pair per window

The [one-interval criterion](one-pair-per-window-and-the-distribution-of-covered-positions.md#a-test-using-one-interval) asks for a positive constant lower bound. In fact a fixed improvement in the leading constant of a **vanishing** lower bound suffices. We determine the alternative to uniform growth at every large integer window length.

## The two alternatives

Take an $m$-bit prime $p$ and a nonzero residue $x$ of order at least $m$. On the cycle of $m$ positions take $j=\lceil m/b\rceil$ independent uniform starts $Y_i$ and windows of $b$ consecutive positions beginning at those starts. In each window draw two independent uniform positions $L_i,R_i$, independently between windows. Use representatives in $[0,m)$ for exponents. Write $\Psi$ for the expected fraction covered by the union of the windows, conditional on

~~~math
                    \sum_i x^{L_i}=\sum_i x^{R_i}\pmod p .
~~~

Put $c_b=\liminf_{m\to\infty}\inf_{p,x}\Psi(m,p,x,b)$ for integers $b\ge4$. Uniform growth means at least $e^{cm}$ distinct sums of subsets of $1,x,\ldots,x^{m-1}$ for some absolute $c>0$ at every sufficiently large eligible input.

**Theorem.** We have

~~~math
  \boxed{\begin{aligned}
    \inf_{b\ge4} c_b &>0 &&\text{if uniform growth holds},
    \\ \lim_{b\to\infty}\sqrt b\,c_b &=2 &&\text{if uniform growth fails}.
  \end{aligned}}                                                         \tag{1}
~~~

Thus it suffices to beat $2$ by a fixed positive amount for **any unbounded sequence** of $b$. Each such $b$ must work at all sufficiently large bit lengths, with the threshold allowed to depend on $b$. The [first-hit inequality](the-first-hit-and-the-cost-of-cancelled-pairs-in-windows.md) gives the unconditional lower limit $2$ or greater. The estimate in the other direction is the main step here.

Suppose $\beta$ runs through nontorsion algebraic units of degree $d$ with log Mahler measure $H\to0$. Use equality at $\beta$ in place of congruence and denote the expected coverage by $\Psi_\beta(m,b)$. For integer lengths with $bH^2\to\kappa\in(0,\infty)$ and $d\ln(3m)=O(jH^2)$ we prove

~~~math
         \boxed{\displaystyle
           \Psi_\beta(m,b)=(1+o(1))\left(\frac1{bH}+H\right).}          \tag{2}
~~~

In particular $m$ can be taken arbitrarily large at each unit. No restriction on the conjugates is needed. The two terms correspond to windows concentrated in a small part of the cycle and to windows whose two positions cancel exactly.

## A quadratic bound touching the pressure

For a Haar character $\chi$ of the additive group $\mathbb Z[\beta]$ let $z_i=\chi(\beta^i)$ and

~~~math
       P(s)=\lim_{n\to\infty}\frac1n\ln\mathbb E
            \exp\left(s\sum_{i=0}^{n-1}\Re z_i\right),\qquad s\ge0 .
~~~

This function is convex, nondecreasing and 1-Lipschitz. We need an inequality for arbitrary complex coefficients on finitely many sites,

~~~math
       \ln\mathbb E\exp\left(\Re\sum_i c_i z_i\right)
                               \le\sum_i P(|c_i|).                     \tag{3}
~~~

Indeed expansion of the exponentials and character orthogonality allow us to replace each $c_i$ by $|c_i|$ for an upper bound. Increase its magnitude from zero by the rule $\min(t,|c_i|)$. At almost every $t$ the derivative of the log integral is the sum of the tilted means of $\Re z_i$ over the sites with $|c_i|>t$. By [monotonicity and the bound for each character](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character), each such mean is at most the mean with all couplings raised to $t$, which is at most $P'_+(t)$. Integrating gives (3).

We use the [limiting pressure](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) and the [bound at small arguments](../2026-12-19/a-weighted-projection-and-the-inverse-cube-in-the-sparse-pressure.md#the-uniform-bound),

~~~math
 \begin{aligned}
     P(vH)/H&\longrightarrow(v-1)_+
                              &&\text{locally uniformly for }v\ge0,
     \\ P(vH)/H&\ll H v^2+e^{-c/v^3} &&(0\lt v\le1).
 \end{aligned}                                                          \tag{4}
~~~

In addition, for any fixed $\eta>0$,

~~~math
          P(s)\le s^2/4+O(s^3/H)\qquad(0\le s\le H^{1+\eta}).          \tag{5}
~~~

Indeed $P'_+(s)\le P(2s)/s\ll s$ in this range for $s>0$ by (4). In the [one-site increment after removing the constant Fourier coefficient](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#removing-the-diagonal-for-signed-returns) take $u=s$, $\lambda=s/(2H)$. Each ratio of successive integrals is at most

~~~math
       I_0(s)\big(1+O((s^2/H+s^2)P'_+(s))\big),\qquad
          I_0(s)=\sum_{k\ge0}\frac{(s^2/4)^k}{(k!)^2}\le e^{s^2/4}.
~~~

Multiplying the ratios and taking the limit proves (5).

Set

~~~math
                \frac1{4\tau}=\sup_{s>0}\frac{P(s)}{s^2}.
~~~

For small $H$ this supremum is attained at some $`s_*>0`$. Indeed $H P(vH)/(vH)^2$ is small for small $v$ by (4) and is at most $1/v$ for large $v$. On compact subintervals of $(0,\infty)$ it converges uniformly to $(v-1)_+/v^2$, with unique maximum $1/4$ at $v=2$. Thus $\tau\sim H$ and $`s_*\sim2H`$. Convexity and contact from below with the quadratic give differentiability there and

~~~math
        P(s)\le s^2/(4\tau),\qquad
        \mu=P'(s_*)=s_* /(2\tau)\to1,\qquad P(s_*)=\tau\mu^2 .           \tag{6}
~~~

For every fixed $0<\epsilon<1/4$, the same strict maximum and small-$`v`$ estimate give some $c_\epsilon>0$ such that for all sufficiently small $H$,

~~~math
           P(2\tau u)\le(1-4c_\epsilon)\tau u^2
                                \qquad(0\le u\le1-\epsilon/2).         \tag{7}
~~~

We will retain the exact value of $\tau$ until the end. Replacing it everywhere by $H$ would require a rate in the first limit in (4).

## A lower bound on the return probability

Write $F_n(s)$ for the integral in the definition of $P$ before taking logs. For $0\le s\le1$,

~~~math
             nP(s)-O(d\ln(3n))\le\ln F_n(s)\le nP(s).                 \tag{8}
~~~

The upper bound is (3). For the lower bound, expand $F_{2n}(s)$ as the weight of all zero sums of signed powers with each occurrence contributing $s/2$ and the factorial denominators from the exponentials. Terms with more than $10n$ occurrences have total weight at most $2^{-10n}e^{4n}<1$ by doubling $s$. In the rest, shift the reading of the first half by multiplying it by $\beta^{-n}$. This algebraic integer has modulus at most $10n$ in every embedding. Use the first half at expanding embeddings and the negative of the shifted second half at the others. Two different readings are separated by at least one in some embedding by the integer norm. Boxing the real coordinates and the real and imaginary parts of the complex coordinates with mesh $1/3$ gives at most $(C n)^d$ possibilities. Each half at any given reading has weight at most $F_n(s)$ by taking an absolute value in the Fourier integral. Hence $F_{2n}(s)\le 1+(Cn)^d F_n(s)^2$. Since $F_n(s)\ge1$, iteration at doubled lengths gives (8).

For the paired experiment write

~~~math
      C_y=b^{-1}\sum_{u=0}^{b-1} z_{(y+u)\bmod m},\quad x_y=|C_y|,
      \quad W=m^{-1}\sum_y x_y^2,\quad D_j=\mathbb E W^j,
      \qquad \theta=\frac{j}{m\tau}\sim\frac1{bH}.
~~~

Character orthogonality gives return probability $D_j$. We claim

~~~math
                \ln D_j\ge j(\ln\theta-1)-O(jH).                       \tag{9}
~~~

Let $n=\lfloor j/(\tau\mu^2)\rfloor$, which is less than $m$ since $n/m\sim\theta\to0$. Under density $`e^{ns_* X}/F_n(s_*)`$ for $X=n^{-1}\sum_{i<n}\Re z_i$, (6) and (8) give

~~~math
     \ln\mathbb E_{s_*}e^{nt(X-\mu)}
                \le nt^2/(4\tau)+O(d\ln(3m))
                           \qquad (0\le s_*+t\le1).
~~~

Taking $t=\pm2\tau\sqrt H$ shows that $|X-\mu|\le\sqrt H$ has tilted probability at least $1/2$ for small $H$. Indeed $n\tau H\asymp jH$ dominates $d\ln(3m)$ by hypothesis. Also $b/n=O(1/(jH))=O(H)$. By averaging over the starts whose windows lie in the first $n$ positions and using Jensen,

~~~math
           W\ge (n-b+1)m^{-1}\big(X-O(b/n)\big)^2
~~~

on this event. The mean real part over those starts differs from $X$ by $O(b/n)$ since only the endpoints have lost multiplicity. It follows there that

~~~math
       j\ln W-n s_* X+nP(s_*)
          \ge j\big(\ln\theta+2\ln(X/\mu)-2X/\mu+1\big)-O(jH)
          \ge j(\ln\theta-1)-O(jH).
~~~

The last inequality uses the zero derivative at $X/\mu=1$. Changing measure back with (8) proves (9).

## An exponential estimate separating three sizes of window mean

Keep $\epsilon$ fixed as in (7) and set

~~~math
        r=H^{1/8},\qquad \lambda=H^{-1/16},
        \qquad \delta=H\ln^2(1/H).
~~~

For $0\le u\le1$ put

~~~math
   f(u)=(1-\delta)u^2+\lambda u^2\mathbf1_{u\le2r}
                     +c_\epsilon u^2\mathbf1_{r\le u\le1-\epsilon/2}.
~~~

We will prove

~~~math
  \boxed{\displaystyle
        \ln\mathbb E\exp\left(\tau\sum_y f(x_y)\right)
                                \le(1+o(1))j\lambda\tau .}            \tag{10}
~~~

The constant one accounts for the small window means. We need both the additional term on the middle range and $\delta=o(\lambda\tau)$.

Put $K=\lfloor m/b\rfloor$ and $B=m/K$, so $B/b=1+O(1/j)=1+o(\delta)$. Use all rotations of the $K$ disjoint windows starting at $0,b,\ldots,(K-1)b$. The exponent in (10) is the average over rotations of the sums of $\tau B f(x_y)$ over just those $K$ starts. By Jensen it suffices to bound the exponential integral at each rotation.

For a window average $C$ and a complex number $s$ put

~~~math
         L_s(C)=\exp\left(b\Re(\bar s C)-bP(|s|)\right).
~~~

By (3) the expectation of a product of one such factor for each disjoint window, with any fixed choices of $s$, is at most one. Thus we need only bound $e^{\tau B f(|C|)}$ pointwise by a positive mixture of $L_s(C)$ of total mass at most $1+(1+o(1))\lambda\tau$. The product of these mixtures then costs at most the $K$-th power of this mass.

**Small means, $|C|\le2r$.** Put $A=\tau B(1+\lambda+c_\epsilon)$, $h=H^{1+1/32}$. The following integral dominates the desired exponential,

~~~math
       e^{A|C|^2}=\int_{\mathbb C}\frac{b^2}{4\pi A}
                \exp\left(-\frac{b^2|s|^2}{4A}+b\Re(\bar s C)\right)d^2s .
~~~

After completing the square the center is $2AC/b$ of magnitude $O(H\lambda r)=o(h)$. The relative mass lost by restricting to $|s|\le h$ is at most $\exp(-b^2 h^2/(16A))$, smaller than every fixed power of $H$ since $b^2h^2/A\asymp H^{-7/8}$. Compensate by multiplying by the reciprocal of one minus this bound. To write the restricted integral in terms of $L_s$ we include $e^{bP(|s|)}$ in the weight. By (5) and integration of a centered Gaussian, the resulting total mass is at most

~~~math
         \frac{1+o(H^2)}{1-(1+o(1))A/b}
                             =1+(1+o(1))\lambda\tau .
~~~

**Larger means.** For $u=|C|>2r$ first take $s=2\tau C$. By (7) for $u\le1-\epsilon/2$ and (6) otherwise,

~~~math
    b^{-1}\ln L_s(C)\ge
       \begin{cases}
          (1+4c_\epsilon)\tau u^2 & (2r\lt u\le1-\epsilon/2),
          \\ \tau u^2 & (u>1-\epsilon/2).
       \end{cases}
~~~

The excess over $\tau(B/b)f(u)$ is at least $2c_\epsilon\tau r^2$ in the first case and $\delta\tau/4$ in the second. Round $s$ to a fixed mesh of spacing $H^4$ in the unit disk. This loses $O(H^4)$ in the bound by the Lipschitz property. Summing $L_s(C)$ over this mesh with each weight $\exp(-b\delta\tau/8)$ therefore suffices for both ranges, since $\delta=o(r^2)$. The total mass is smaller than every power of $H$ by $b\delta\tau\sim\kappa\ln^2(1/H)$. Adding this mixture to the first one proves (10).

## From the exponential bound to the union of windows

Let $\nu$ have density $W^j/D_j$ relative to Haar measure. Denote the spatial averages of $x_y^2$ restricted to $x_y\le2r$ and to $r\le x_y\le1-\epsilon/2$ by $S$ and $T$ respectively, both with denominator $m$. For $v=(1-\delta)W/\theta$ the identity

~~~math
   W^j e^{-(1-\delta)\tau m W}
      =\left(\frac{\theta}{e(1-\delta)}\right)^j
                      \exp\big(j(\ln v+1-v)\big)
~~~

has last factor at most one. By (9), (10) and $\delta=o(\lambda\tau)$,

~~~math
      \ln\mathbb E_\nu e^{\tau m(\lambda S+c_\epsilon T)}
                                   \le(1+o(1))j\lambda\tau .          \tag{11}
~~~

Restricting instead to $|W/\theta-1|>\epsilon$ gains a factor $`e^{-c'_\epsilon j}`$ from the last exponential, so this event has probability at most $`e^{-c''_\epsilon j}`$ under $\nu$. In particular $\mathbb E_\nu W\sim\theta$. Jensen in (11) gives

~~~math
          \mathbb E_\nu S\le(1+o(1))j/m,\qquad
          \mathbb E_\nu T\ll_\epsilon\lambda j/m .                    \tag{12}
~~~

By the [sampling law](one-pair-per-window-and-the-distribution-of-covered-positions.md#an-exact-sampling-law-and-two-lower-bounds), given the character sampled from $\nu$ the starts are independent with probabilities $x_y^2/(mW)$. Thus the expected fraction covered by starts with $x_y\le2r$ is at most

~~~math
        \frac{jb}{m}\frac{\mathbb E_\nu S}{(1-\epsilon)\theta}
             +e^{-c''_\epsilon j}\le\frac{1+o(1)}{1-\epsilon}\tau .
~~~

For the other starts we can bound the union even if every possible start with $x_y>2r$ is used. A covered point either has $x_y>1-\epsilon$ itself, or is within distance $b$ of some $v$ with $2r\le x_v\le1-\epsilon$. This follows by following the window from its start, since $|x_{i+1}-x_i|\le2/b$. Each such $v$ has at least a constant times $rb$ neighbors within distance $rb/4$ on which $r\le x_i\le1-\epsilon/2$. Counting incidences with points within distance $2b$ shows that this union has fraction at most

~~~math
          \frac{W}{(1-\epsilon)^2}+O(T/r^3).
~~~

The error has expectation $O_\epsilon(\lambda/(br^3))=o(H)$ by (12). Adding the two bounds, then letting $\epsilon$ decrease to zero, gives the desired upper bound in (2). The [first-hit lower bound (3)](the-first-hit-and-the-cost-of-cancelled-pairs-in-windows.md#the-leading-lower-bound) with $a=\theta$ gives the reverse bound since $W/\theta\to1$ in probability.

## Tuning the measure and passing to primes

The first line of (1) follows from the [uniform lower bound (2) and the dissociation estimate](one-pair-per-window-and-the-distribution-of-covered-positions.md#an-exact-sampling-law-and-two-lower-bounds), valid for integer lengths. For the second, failure of uniform growth supplies nontorsion units of [arbitrarily small positive log measure](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#the-exact-limiting-target).

For every sufficiently small real $u>0$ choose such a unit with log measure at most $u^2$. If some positive power has smaller degree, replace the unit by its [relative norm down to the field of that power](../2026-12-18/power-bounds-for-the-rank-at-the-first-change-of-slope.md#how-many-parameters-a-small-slope-allows). This keeps it nontorsion and cannot increase the log measure. By descent we obtain a unit $\gamma$ of log measure $g\le u^2$ all of whose positive powers have the same degree. Hence $\gamma^a$ has log measure $ag$ for every positive integer $a$. Take $a$ nearest $u/g$ and $\beta=\gamma^a$. This gives $H=u+O(u^2)$.

Apply this construction for every $b$ with $u=1/\sqrt b$. At each such unit there are arbitrarily large primes where its minimal polynomial has a root $x$, by the [prime realization argument](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#the-exact-limiting-target). At all sufficiently large such primes of bit length $m$,

~~~math
                d\ln(3m)\le jH^2,\qquad d\ln(3m)+mH<\ln p .
~~~

The second inequality ensures that $x$ has order at least $m$ and that all return equations lift exactly. Indeed any nonzero difference of two sums here, or $\beta^i-1$ for $0<i<m$, has log absolute norm at most the left side, whereas vanishing modulo the root forces this norm to be divisible by $p$. Thus $\Psi=\Psi_\beta(m,b)$.

By (2) with $\kappa=1$ the resulting upper bound on $`\sqrt b\,c_b`$ is $2+o(1)$. The primes may be taken arbitrarily large for each $b$, as needed for the inner lower limit. The [unconditional lower bound (2)](the-first-hit-and-the-cost-of-cancelled-pairs-in-windows.md#the-leading-lower-bound) completes (1).
