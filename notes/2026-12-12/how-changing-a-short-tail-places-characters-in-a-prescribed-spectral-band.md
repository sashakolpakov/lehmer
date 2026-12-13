# How changing a short tail places characters in a prescribed spectral band

Let $y$ be any fixed nontorsion algebraic unit and let $m$ denote Haar probability on the character torus of $\mathbb Z[y]$. Use phases in radians, put $C_n(\chi)=n^{-1}\sum_{j<n}\cos(\chi(y^j))$, and write $I(s)$ for the exponential rate of $m(C_n\ge s)$ for $0<s<1$. For **every** fixed $s$ in this range and every $w_n\to0$,
```math
       \liminf_{n\to\infty}\frac{1}{n}
       \ln\frac{m\{|C_n-s|\le w_n\}}{w_n}\ \ge -I(s).                    \tag{1}
```
This statement on the torus has no lower cutoff on the width and applies in every conjugate signature. Its proof deforms only a short trailing portion of the orbit at exponential cost proportional to the length of that portion. The strict separation used to select suitable starting characters follows from the cosine pressure near its mean.

For $H=\ln M(y)<\ln2$ and $d=[\mathbb Q(y):\mathbb Q]$, let $n=\lfloor\log_2p\rfloor$ and use the uniform prime characters at any reducing root. Whenever the halfwidth exceeds the deterministic rounding error by a factor tending to infinity, (1) holds there as well. In particular the exponent of the fraction in the band equals $-I(s)$ for every $w_p$ with $\ln(1/w_p)=o(n)$. For $w_p=p^{-\tau}$ with $0<\tau<(1-H/\ln2)/d$, the count is at least $p^{1-I(s)/\ln2-\tau-o(1)}$ at every fixed level and has exactly this exponent at almost every fixed level. The underlying large-deviation theorem supplies the native rate, its convexity and continuity, and its strict positivity on $(0,1)$. [Fixed-unit rates and prime coupling](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md)

## A strict rate gap between the whole word and its prefix

The function $I(s)/s$ is strictly increasing on $(0,1)$. To see this, let $P(t)$ be the limit of $`n^{-1}\ln\int e^{tnC_n}\,dm`$ for $t\ge0$. The bounded large-deviation principle gives $P(t)=\sup_{0\le s\le1}(ts-I(s))$. The reverse convex duality formula holds at every interior $s$ since the tail rate is convex and nondecreasing. Every Fourier coefficient of $e^{t\cos\theta}$ is nonnegative, as follows by expanding $\exp(te^{i\theta}/2)\exp(te^{-i\theta}/2)$. In the product on the word, at least the product of the individual constant coefficients survives integration. Thus $P(t)\ge\ln b_0(t)$, where the individual constant coefficient satisfies $b_0(t)\ge1+t^2/4$. For $0\le t\le1$ this gives $P(t)\ge ct^2$. Convexity and $P(0)=0$ give $P(t)\ge ct$ for $t\ge1$. By convex duality $I(s)=O(s^2)$ as $s\downarrow0$. Since $I(0)=0$ and $I(s)>0$ for all $s>0$, equality of $I(s)/s$ at two distinct positive arguments would contradict this quadratic bound: convexity would force linearity from zero to the larger argument.

Fix any $0<a<1-s$, write $k=\lfloor(1-a)n\rfloor$, and choose a fixed $\delta>0$ so small that
```math
               (1-a)I\big((s-\delta)/(1-a)\big)>I(s).
```
This is possible by strict increase of the ratio and continuity. Remove from $C_n\ge s$ all characters for which the first $k$ cosines sum to more than $n(s-\delta)$. The removed mass is exponentially smaller by the cumulative rate at width $k$. The remaining starting characters still have mass $\exp[-nI(s)+o(n)]$.

## A continuous path through the specified level

Choose an expanding conjugate $\beta$ of modulus $R>1$ and put $`v_j=(\mathop{\mathrm{Re}}\beta^{j-k},\mathop{\mathrm{Im}}\beta^{j-k})`$. For $t$ uniform on $[-1,1]^2$, translate a starting character by the real linear form sending $y^j$ to $t\cdot v_j$. Its first $k$ cosines change by $O_y(1)$ in total, since $\sum_{j<k}|v_j|$ is bounded. At $j\ge k$ the absolute mean of $e^{it\cdot v_j}$ is at most $\min(1,\sqrt2/|v_j|)$, using the two sinc factors and the larger coordinate of $v_j$. Thus the means of the perturbed trailing cosines also sum to $O_y(1)$ in modulus. Each retained start therefore has expected final cosine average at most $s-\delta+O_y(1/n)$. A positive fraction depending on $\delta$ of all $t$ end below $s-\delta/2$, because the average always lies in $[-1,1]$.

For any such $t$, join the initial and final characters by replacing $t$ with $u t$ for $0\le u\le1$. The cosine average on this path is Lipschitz with constant at most $C_y R^{n-k}/n$. Since it goes from at least $s$ to below $s-\delta/2$, it spends at least $c_y w_n n R^{-(n-k)}$ of its time in the band, eventually. Indeed between its last visit to $s$ before the first visit to $s-w_n$ and that latter visit it stays inside the band. For each fixed pair $(u,t)$, translation preserves Haar measure. Integrating first over all retained starts and crossing paths proves
```math
        m\{|C_n-s|\le w_n\}/w_n
          \ge \exp[-nI(s)-a n\ln R+o_{y,s,a}(n)] .
```
Letting $a\downarrow0$ proves (1). The path-parameter argument supplies one full power of the halfwidth even at a complex expanding place.

## Reduction to the finite group

The total rounding error of all phases is $O_y((n^d e^{nH}/p)^{1/d})$. Apply (1) at half the desired halfwidth once the error in the average is smaller than that halfwidth. For a subexponential width the ordinary cumulative upper estimate gives the matching exponent by continuity. For $w_p=p^{-\tau}$, the same matched exponent holds almost everywhere by integrating the shell mass in $s$ over rational interior intervals and applying Borel–Cantelli at dyadic widths. This upper estimate only uses the cumulative rate and the rounding error. [Dyadic almost-everywhere bound](the-density-in-narrow-spectral-intervals-at-a-neutral-conjugate.md#reading-the-identity-at-the-prime)

At an individual level the relative boundary-strip inequality also gives $`m\{|C_n-s|\le w_n\}\le w_n^{c_y}\exp[-nI(s)+o(n)]`$ when $nw_n\le1$, with $c_y>0$. Apply it at total sine-squared energy $n(1-s)/2$ and strip radius $nw_n/2$. Together with (1), this bounds both sides throughout the exponential width range. At a neutral conjugate the gradient weight has an exact exponent for every level, and at a hyperbolic input a periodic-point argument gives more precise fixed-width asymptotics. [Boundary-strip estimate](counting-one-unit-interval-in-the-power-cayley-spectrum.md#controlling-both-endpoints-at-every-reducing-prime) · [Weighted count at a neutral conjugate](the-density-in-narrow-spectral-intervals-at-a-neutral-conjugate.md) · [Hyperbolic fixed-width estimates](which-entropy-counts-a-thin-spectral-band-at-a-hyperbolic-unit.md)
