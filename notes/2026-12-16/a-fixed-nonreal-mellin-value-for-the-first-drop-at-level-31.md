# A fixed nonreal Mellin value for the first drop at level 31

The Euler factor at 31 prescribes a single nonzero frequency
~~~math
        \tau=\frac{2\pi}{\log31},\qquad s_*=1+i\tau .
~~~
At this frequency the benchmark has Mellin value zero. A first drop at index $M$ gives normalized absolute value greater than $M/40$. This test applies both to the original parity selector and to any fixed candidate for a positive gap, at ordinary widths.

For a selection of indices $S$, put $c_m=\mathbf1_{m\in S}$ and
~~~math
 \begin{aligned}
 F_S(y)&=\sum_{m\ge1}\frac{m c_m}{e^{2\pi m y}-1},\qquad
 B_S(y)=F_S(y)-6F_S(2y)+8F_S(4y),\\
 C_*&=(2\pi)^{-s_*}\Gamma(s_*)\zeta(s_*)
                    (1-2^{1-s_*})(1-2^{2-s_*}),\\
 D(S)&=C_*^{-1}\int_0^\infty y^{i\tau}B_S(y)\,dy .
 \end{aligned}                                                          \tag{1}
~~~
The integral is absolutely convergent for every selector considered below. The fixed constant $C_*$ is nonzero. The gamma function has no zeros; the zeta function has no zeros on $\Re s=1$. The dilation by two retains the frequency because $2$ is not an integral power of 31. [Zero-free line for the Riemann zeta function](https://dlmf.nist.gov/25.10#i)

## The fixed-frequency separation

Write $S_0=\{m\ge1:31\nmid m\}$. Suppose either $S=S_0$, or $S\subset S_0$ has a first missing index $M\in S_0$, with $M\ge2$, and every member is less than $2M$. Then
~~~math
   D(S_0)=0,\qquad
   \Re\left(e^{-i\phi}M^{i\tau}D(S)\right)>M/40
       \quad\text{in the finite case},\qquad \phi=\arctan(1/4).         \tag{2}
~~~
Thus even the real projection in a direction determined by $M$ has a strict margin.

First, at $\Re s>2$ the Mellin transform of $F_S$ is
~~~math
        (2\pi)^{-s}\Gamma(s)\zeta(s) Z_S(s),\qquad
                 Z_S(s)=\sum_{m\in S}m^{1-s}.
~~~
This follows by expanding the geometric series and integrating absolutely. The Mellin transform of $B_S$ gains the two factors $(1-2^{1-s})(1-2^{2-s})$. For finite $S$, the expansion of $F_S$ at zero has a simple reciprocal term and then a bounded remainder. For $S_0$ one has $F_{S_0}(y)=F_{\rm all}(y)-31F_{\rm all}(31y)$, where $F_{\rm all}(y)=(1-E_2(iy))/24$. The transformation of $E_2$ gives a linear combination of $y^{-2},y^{-1},1$ and an exponentially small error times $y^{-2}$. The two dilations in $B_S$ cancel both negative powers. Both branches decay exponentially at infinity. Thus the Mellin transform of $B_S$ is holomorphic in $\Re s>0$ and its integral there equals the continued product of factors. In particular $D(S)=Z_S(s_*)$. For the full selector $Z_{S_0}(s)=(1-31^{1-s})\zeta(s-1)$, whose first factor vanishes at $s_*$. For the finite selector $D(S)=\sum_{m\in S}m^{-i\tau}$. [Level-31 Eisenstein series and its transformation](../2026-12-15/the-fricke-fixed-point-and-quasimodularity-of-the-first-drop-lambert-series.md#the-fricke-difference-at-every-height)

To estimate the finite sum, all the unknown terms $M<m<2M$ have positive projection in (2), since $\phi+\tau\log2<\pi/2$. The composite trapezoid rule for $f(x)=x^{-i\tau}$ on $[1,M]$ gives
~~~math
 \sum_{m=1}^M m^{-i\tau}=
 \frac{M^{1-i\tau}}{1-i\tau}+\frac{M^{-i\tau}}2+
      \left(\frac12-\frac1{1-i\tau}\right)+R_M,\qquad
 |R_M|\le\frac{\tau\sqrt{1+\tau^2}}8(1-1/M).
~~~
Indeed the absolute Peano kernel on each unit interval is at most $1/8$ and $|f''(x)|=\tau\sqrt{1+\tau^2}/x^2$. The quantity in parentheses has modulus $1/2$. Removing the term at $M$ and the multiples of 31 costs the endpoint correction and at most $\lfloor M/31\rfloor$ further units. Therefore the projected sum is at least
~~~math
       \frac{4+\tau}{\sqrt{17}(1+\tau^2)}M
       -\frac{\cos\phi}2-\frac12
       -\frac{\tau\sqrt{1+\tau^2}}8-\lfloor M/31\rfloor .              \tag{3}
~~~
Using $1.82<\tau<1.84$ and $0.24<\phi<0.25$, the coefficient exceeds $0.321$ and the three constant losses sum to less than $1.472$. Equation (3) exceeds $M/40$ for $M\ge6$, and for $M=5$ the floor vanishes. For clarity the short prefixes can be bounded without knowing any selected indices beyond $M$. At $M=2$, the sole prefix term has projection $\cos(\tau\log2-\phi)>0.49$. At $M=3$, the terms $1,2$ contribute more than $-0.23$ and $0.86$, respectively. At $M=4$, the terms $2,3$ contribute more than $0.49$ and $0.95$, and the term at $1$ is at least $-1$. These inequalities follow by bounding their angles by $1.05,1.80,0.52,1.05,0.30$ in absolute value, respectively. This proves (2).

## The two arithmetic applications

For the original selector take $c_m=(G_{64m^6}/1024)\bmod2$, where $G_j=\min_P 2^{\deg P}\|P^{[j]}\|_1$ over the minimal polynomials of nontorsion units and $P^{[j]}$ raises all roots to the $j$th power with multiplicity. At the benchmark $S=S_0$. After a first drop $c_1=1$, all multiples of 31 are absent, and the final supported index is less than $(17/6)^{1/6}M<2M$ for the first missing $M$ prime to 31. Hence (2) applies directly. [Parity selector and its finite transition](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

For the ordinary widths fix $1<t\le2$ and set $S=\{m:31\nmid m,\ G_m\ge t^m\}$. If every nontorsion unit has measure at least $t$, all eligible indices occur. Conversely a unit of measure below $t$ gives $G_m<t^m$ eventually by its upper score bound. Let $M$ be the first missing eligible index and let $P$ attain $G_M$, of degree $d$ and measure $\mu$. Since $2^d\mu^M\le G_M<t^M$, one has $M\log(t/\mu)>d\log2$. Every $j\ge2M$ satisfies $G_j\le 4^d\mu^j<t^j$ by the same polynomial. Also $1\in S$ by monicity and the unit constant term. Thus (2) holds at the same frequency and with the same normalization. In particular a bound $|D(S)|\le1/20$ for this selector at even one fixed $t>1$ in the indicated range would prove a positive uniform gap. The upper bound for the actual scores is open. [Score bounds and the comparison with Mahler measure](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#the-integer-minimum-and-its-binary-relation)

## Polynomial growth at thresholds approaching one would suffice

Put $t=e^\eta$ and denote the normalized integral for the ordinary-width selector by $D_\eta$. If there is no positive gap, then
~~~math
 \liminf_{\eta\downarrow0}
   \frac{\log |D_\eta|}{\eta^{-1/3}\log(1/\eta)}
       \ \ge\ (1/12)^{1/3}.
~~~
In particular a bound $|D_{\eta_j}|\le C\eta_j^{-A}$ for any fixed finite $A,C$ along even a single sequence $\eta_j\downarrow0$ would prove a positive gap. Conversely a positive gap makes $D_\eta$ vanish for all sufficiently small $\eta$. The arithmetic question is whether one can establish such a growth bound on the absolutely convergent integral (1).

Indeed in the gapless case there is a first missing $M=M(\eta)$ for every $0<\eta\le\log2$. Its winning polynomial has degree $d$ and log measure $H<\eta$. The degrees tend to infinity by height finiteness. The previous section gives $M>d\log2/\eta$ and (2) gives $|D_\eta|>M/40$. By Louboutin's estimate $H\ge(9/4-o(1))(\log\log d/\log d)^3$. Write $v=\log d$. First $v\gg\eta^{-1/3}$, and hence $\log v\ge\tfrac13\log(1/\eta)-O(1)$. Substituting this back into $v\ge ((9/4)^{1/3}-o(1))\eta^{-1/3}\log v$ gives the stated constant. [Smyth, §4.2, for Louboutin's asymptotic height bound](https://arxiv.org/pdf/math/0701397#page=5)

## The scale carrying the Mellin difference

There are absolute $0<u<v<\infty$ such that at every finite drop
~~~math
       \left|\int_{u/M}^{v/M} y^{i\tau}
                    (B_S(y)-B_{S_0}(y))\,dy\right|
                        > |C_*|M/80 .
~~~
To check the lower cutoff, the kernel in $B_S$ for one index $m$, divided by $m$, is
~~~math
            \frac{z^2-4z-3}{(z+1)(z^2+1)},\qquad z=e^{2\pi my}\ge1 .
~~~
Its absolute value is at most two, so $|B_S(y)|\le4M^2$ for $S\subset[1,2M)$. The function $B_{S_0}$ is bounded on the positive axis by the cusp expansion and the decay at infinity. The integral below $u/M$ is therefore $O(uM)$ uniformly. Above $v/M$ the two selectors agree at $m<M$, giving
~~~math
 \int_{v/M}^{\infty}|F_S(y)-F_{S_0}(y)|\,dy
    \le -\frac1{2\pi}\sum_{m\ge M}\log(1-e^{-2\pi m v/M})
    \ll M e^{-2\pi v}\qquad(v\ge1).
~~~
In the last bound sum the geometric series and use $(1-e^{-a})^{-1}\le1+1/a$. The same bound up to an absolute constant applies to $B_S-B_{S_0}$ by rescaling. Choose $u$ small and $v$ large, then use (1)–(2).

There is a second readout using only finite sums. At $N=31^j$, $j\ge1$, set $A(N)=\sum_{m\in S,\ m\le N}m^{-i\tau}$. Then
~~~math
                    D(S)=\lim_{j\to\infty}\frac{31A(N)-A(31N)}{30}.
~~~
In the finite case the expression is exactly $D(S)$ once $N\ge2M$. At the benchmark write $A(N)=U(N)-U(N/31)$ with $U(N)=\sum_{m\le N}m^{-i\tau}$. At powers of 31 the endpoint phases in the trapezoid formula are one, and its remainder has a limit with error $O(1/N)$ since $|f''|$ has an integrable tail of this size. Thus $A(N)=(30/31)N/(1-i\tau)+O(1/N)$ and the displayed finite difference is $O(1/N)$.

## One modulus counts the widths in the ordinary cyclic problem

Fix $0<\delta<1$. For a prime $p$ and nonzero multiplier $x$, write $Y_m$ for the number of subset sums on $1,x,\ldots,x^{m-1}$ in $\mathbb F_p$, and $w$ for the first width with $Y_w\ge p^\delta$. The set $S=\{m\ge1:31\nmid m,\ Y_m<p^\delta\}$ consists of the eligible indices through $N=w-1$. At every sufficiently large prime the nearest integer to
~~~math
                       \sqrt{1+\tau^2}\,|D(S)|
~~~
is **exactly** $N-\lfloor N/31\rfloor$. Thus the absolute value at the same fixed frequency counts the eligible widths, including at arbitrarily slow multipliers.

Indeed, write $N=31k+r$, $0\le r<31$, and $U(N)=\sum_{m\le N}m^{-i\tau}$. Then $D(S)=U(N)-U(k)$ because $31^{-i\tau}=1$. The trapezoid formula with integrable second derivative gives $U(N)=N^{1-i\tau}/(1-i\tau)+N^{-i\tau}/2+C_\tau+O(1/N)$, with one common constant. The endpoint terms in the difference cancel to $O(1/N)$ since $k^{-i\tau}=(N-r)^{-i\tau}$. Expanding $(N-r)^{1-i\tau}$ about $N$ gives
~~~math
 D(S)=\frac{30}{31}\frac{(N+r/30)^{1-i\tau}}{1-i\tau}+O(1/N).
~~~
Taking absolute values, the main term times $\sqrt{1+\tau^2}$ is exactly $(30N+r)/31=N-k$. The error tends to zero uniformly because $2^w\ge Y_w\ge p^\delta$. This proves the rounding assertion. The two adjacent widths separated only by an excluded multiple of 31 have the same count.

In particular the finite-group goal on any specified family is equivalent to $|D(S)|=O(\log p)$ there for some fixed $\delta>0$. Such a bound gives $w=O(\log p)$ by the formula, and cutting the width-$w$ word into blocks of $n=\lceil\log_2p\rceil$ gives $\delta\log p\le\lceil w/n\rceil\log Y_n$. Conversely a uniform exponential rate for $Y_n$ gives $w\le n$ at a sufficiently small fixed $\delta$. [Two Fricke-related heights for the same reaching width](the-best-relative-modular-approximation-at-two-fricke-related-heights.md#uniform-precision-for-a-first-reaching-width)
