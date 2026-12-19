# The next entropy drop and a zero count for the parity series

A small parity score compared with the entropy rate forces an immediate drop of nearly a factor of two in that rate. We use this to count the complex zeros of an entire function formed from parity scores. The [regularized integral (12)](#an-exact-regularized-integral) tests the required lower bound along the positive real axis. The count in **every sufficiently large disk** measures how many indices satisfy a threshold on the minimum entropy rate. In particular we obtain an unconditional lower bound on the fifth root scale, with a logarithmic gain. The target is the square root scale.

## The finite data

At $n=2^j$ take the [entropy minimizing pair](an-abel-test-counting-runs-of-missing-short-fibers.md#the-coefficient) with prime bit length $4n^2$ and multiplier of order at least $4n^2$. Use independent fair bits $B_i$ on the first $2n$ powers and write $Z$ for their sum with these weights in the prime cycle. Put

~~~math
             b_j=\frac{\mathsf H(Z)}{2n},\qquad t_j=2\lceil j/2\rceil .
~~~

Entropy is in nats. Draw $u$ uniformly on $[0,1]$, retain each site independently with probability $u$ and let $\mathcal O$ give $Z$, the retained set $M$ and every bit outside $M$. Draw a uniform $t_j$-subset $S$ of the left half independently of everything else. Use the [random parity coefficient](an-exact-radius-test-using-random-parities-on-unrevealed-sites.md)

~~~math
          A_j=\mathbb E\left[1_{\{S\subseteq M\}}
             \mathbb E\left[(-1)^{\sum_{i\in S} B_i}
                         \ \middle|\ \mathcal O,S\right]^2\right],
          \qquad d_j=A_j^{1/j}.
~~~

One can draw the mask by choosing its size uniformly, then a uniformly random set of that size. Write $\rho_j$ for the largest fraction of left sites on which all binary subset sums are distinct. We allow arbitrary choices at ties in the minimization. The coefficient $A_j$ is positive for $j\ge16$. For example use the mask $M=S$ and any one character of the prime cycle nontrivial on every step. The correlation of this character of the retained sum with the parity is a product of nonzero factors $(1-\chi(x^i))/2$.

The [minimum theorem](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence) gives, eventually,

~~~math
           b_j\downarrow b_\infty\ge0,\qquad
           b_j\gg(\ln j/j)^3 .
~~~

Uniform exponential growth is equivalent to $b_\infty>0$. It means at least $\exp(c m)$ ordinary binary subset sums of the first $m$ powers for every sufficiently large prime of bit length $m$ and each multiplier of order at least $m$, with an absolute $c>0$.

## A loss at a single index

**Theorem.** With absolute constants, for all sufficiently large $j$,

~~~math
  \boxed{\displaystyle
      0\le 2b_{j+1}-b_j\ll \rho_j\ll d_j\ll b_j .}                      \tag{1}
~~~

Consequently if $d_j=o(b_j)$ on any sequence, then $b_{j+1}/b_j\to1/2$ there. There is an absolute $c_0>0$ such that in **every** sufficiently late interval of indices $[I,J]$,

~~~math
    \#\{I\le j\le J:d_j\lt c_0 b_j\}
                \le \frac{\ln(b_I/b_{J+1})}{\ln(4/3)} .                \tag{2}
~~~

Thus there are only $O(\ln J)$ exceptions through $J$. This strengthens the [finite reciprocal sum estimate](an-exact-radius-test-using-random-parities-on-unrevealed-sites.md#a-linear-lower-bound-outside-a-set-with-finite-reciprocal-sum). The same assertions hold with the maximum one-bit score in place of $d_j$ by the [moment comparison and (3)](one-bit-prediction-determines-the-random-parity-series.md#application-to-ordinary-subset-sums).

**Proof.** Lift the chosen binary partition to a minimizing unit $\alpha$ at length $2n$ by the minimum theorem. Write $h_w$ for the entropy at this unit on the first $w$ powers. The decreasing increments $I_w=h_w-h_{w-1}$ satisfy

~~~math
                   n I_n\ll n\rho_j
~~~

by the [discrete Stam inequality, (8)](a-discrete-stam-inequality-for-one-bit-prediction.md#concentration-on-a-range-of-widths-suffices-for-ordinary-powers). Indeed thinning the length-$`n`$ word at probability $I_n$ keeps at least $nI_n/4$ nats in expectation. The binary Sauer bound on those same masks forces a set of order $nI_n$ with distinct sums. The left partition is preserved by fixing every right bit.

We have $h_{2n}=2nb_j$ and $h_{4n}\ge4nb_{j+1}$ by comparison with the minimum at the next length. Hence

~~~math
     2n(2b_{j+1}-b_j)\le h_{4n}-h_{2n}\le 2n I_n .
~~~

Conversely the minimizing unit at $4n$ gives at least $2nb_j$ nats on its first half. This proves the first two bounds. The [parity bounds (1)](an-exact-radius-test-using-random-parities-on-unrevealed-sites.md#the-radius-criterion) give the last two, since $\rho_j\gg b_j/(1+\ln(1/b_j))$, $b_j\gg(\ln j/j)^3$ and $t_j=j+O(1)$. In particular taking the $`j`$th root in place of the $`t_j`$th changes the estimate by a factor tending to one. Choose $c_0$ small enough that each exception gives $b_{j+1}\le3b_j/4$ and multiply the ratios. This proves (2).

## An entire function with a count at every radius

Take $d_j=1$ for $1\le j<16$. Define

~~~math
          F(z)=\sum_{j\ge0}\frac{z^j}{(j!)^2}\prod_{i=1}^j d_i ,
          \qquad N(r)=\#\{\zeta:F(\zeta)=0,\ |\zeta|\le r\}
~~~

with multiplicities. This uses successive products of the roots of the parity coefficients. The purpose of multiplying is to make the ratio of successive summands at positive $r$ exactly $r d_j/j^2$. The factorials ensure $|F(z)|\le F(|z|)\le\exp(2\sqrt{|z|})$ by comparison with the square of the exponential series.

**Zero count theorem.** For every sufficiently large $r$ put

~~~math
        m(r)=\max\{j\ge16:j^2\le r b_j\}.
~~~

Then with absolute constants,

~~~math
 \boxed{\displaystyle
                 N(r)\asymp m(r),\qquad
          r^{1/5}(\ln r)^{3/5}\ll N(r)\ll\sqrt r .}                   \tag{3}
~~~

For any $\eta>0$ there is a fixed $K>1$ such that $N(Kr)-N(r)\ge N(r)$ on a set of radii of lower logarithmic density at least $2/5-\eta$. For all sufficiently large fixed $K$, uniform exponential growth is equivalent to

~~~math
 \boxed{\displaystyle
             \limsup_{r\to\infty}
              \frac{N(Kr)-N(r)}{\sqrt r}>0 .}                          \tag{4}
~~~

In the positive case the numerator is comparable to $\sqrt{b_\infty r}$ for **every sufficiently large** $r$, with constants depending only on $K$. Under failure even $N(r)=o(\sqrt r)$.

There is also an Abel test using all zeros. For $1/5\le s\le3/4$,

~~~math
          \sum_\zeta |\zeta|^{-s}
                  \asymp \sum_{j\ge16}\left(\frac{b_j}{j^2}\right)^s .  \tag{5}
~~~

We allow infinity on both sides. In particular

~~~math
 \boxed{\displaystyle
   c\sqrt{b_\infty}\ \le
    \ \liminf_{s\downarrow1/2}(2s-1)\sum_\zeta |\zeta|^{-s}
     \ \le\ \limsup_{s\downarrow1/2}(2s-1)\sum_\zeta |\zeta|^{-s}
     \ \le\ C\sqrt{b_\infty}.}                                        \tag{6}
~~~

The lower bound in (3) gives divergence of $\sum_\zeta|\zeta|^{-1/5}$. The missing assertion is positivity of the normalized sum in the limit inferior in (6).

## The positive real axis

Write $m=m(r)$. For all sufficiently large $r$ the set defining it is a consecutive interval starting at 16, by eventual monotonicity and positivity. The same monotonicity gives

~~~math
       m(ar)\le \sqrt a\,(m(r)+1)\qquad(a\ge1).
~~~

Indeed if $j>m$ then $b_j\le b_{m+1}<(m+1)^2/r$. The lower bound on $b_j$ gives $m(r)\gg r^{1/5}(\ln r)^{3/5}$ by substitution of a sufficiently small constant times the right side, rounded down. Also $m(r)\le\sqrt r$.

Let $T_j$ be the summand of $F(r)$ at $j$ and consider the logarithmic derivative

~~~math
             \mu(r)=\frac{rF'(r)}{F(r)}
                          =\frac{\sum_j j T_j}{\sum_j T_j}.
~~~

We claim

~~~math
                          \mu(r)\asymp m(r).                            \tag{7}
~~~

Above $C_1m$, with $C_1$ sufficiently large, the ratios $T_j/T_{j-1}=r d_j/j^2$ are at most $1/2$ by (1) and the bound on $b_j$ past $m$. Summing the geometric tail gives the upper bound.

For the lower bound choose a small absolute $c_1>0$ and put $l=\lfloor c_1 m\rfloor$. Through $l$, outside the exceptions in (2) and finitely many initial indices,

~~~math
                  \frac{T_j}{T_{j-1}}\ge \frac{c_0 r b_m}{l^2}\ge4 .
~~~

At every remaining index through $l$ the ratio is at least $c/(1+\ln m)$ for all large $r$. Indeed the earlier lower bound $d_j\gg b_j/(1+\ln(1/b_j))$ suffices, and each fixed initial ratio grows linearly in $r$. There are only $O(\ln m)$ such indices. For $k\le l/2$ it follows that

~~~math
          \ln(T_l/T_k)\ge (l-k)\ln 4-O(\ln m\ln\ln m)\gg l .
~~~

Thus the total mass at $k\le l/2$ is negligible relative to $T_l$, proving (7). This argument is insensitive to how suddenly $b_j$ decreases.

## A Tauberian step for the zeros

Jensen's formula on the circle centered at the **positive point** $r$ of radius $4r$ gives

~~~math
        N(r)\ln 2\le \ln F(5r)-\ln F(r)
                     =\int_r^{5r}\mu(t)\frac{dt}t\ll m(r).            \tag{8}
~~~

Indeed all zeros of modulus at most $r$ lie within $2r$ of the center and the coefficients are positive. A limiting radius handles a zero on the circle. Centering at zero would give $\ln F(4r)$, which can include a large contribution from much earlier scales.

For the converse use the absolutely convergent product $F(z)=\prod_\zeta(1-z/\zeta)$. Here is one direct justification. The Taylor polynomials have constant term one, and their moduli on $|z|=R$ are bounded by $\exp(2\sqrt R)$ uniformly in the truncation. Jensen at zero with radius $2R$ bounds their zero counts through $R$ by $C\sqrt R$, also valid for $F$. Consequently the sum of $1/|\zeta|$ for moduli above $R$ is $O(1/\sqrt R)$ uniformly, by summing dyadic shells. Inside a fixed circle avoiding zeros of $F$, uniform convergence gives convergence of the zeros with multiplicity by Rouché's theorem on small disjoint circles and the fixed circle. Pass to the limit in the finite products and then let $R$ grow. This proves the asserted product without any undetermined exponential factor.

By (7),

~~~math
      m(r)\ll \int_1^2\ln\frac{F(2rx)}{F(rx)}\,dx
           =\sum_\zeta\int_1^2
                     \ln\left|\frac{\zeta/r-2x}{\zeta/r-x}\right|dx .   \tag{9}
~~~

The real interval is free of zeros. For any complex $w$ the integral on the right with $w=\zeta/r$ is bounded above by an absolute constant. For $|w|\le8$ the numerator is at most 12 and the positive part of $-\ln|x-\mathop{\rm Re} w|$ has integral at most two. For $|w|>8$ the absolute value of the logarithm is $O(1/|w|)$, also justifying termwise integration in the tail.

For $A>8$ the total absolute contribution of $|\zeta|>Ar$ is therefore at most

~~~math
      C\sum_{k\ge0}\frac{N(2^{k+1}Ar)}{2^k A}
                     \ll \frac{m(r)}{\sqrt A}
~~~

by (8) and the dilation bound on $m$. Take an absolute $A$ large enough to absorb this contribution in (9). We obtain $N(Ar)\gg m(r)$. Apply this at $r/A$ and use $m(r)\le\sqrt A(m(r/A)+1)$ to finish (3).

## Annuli and Abel sums

Let $t_0$ be large enough that $g(t)=\ln N(e^t)$ exists and (3) holds for $t\ge t_0$. Then for any fixed $L>0$,

~~~math
 \begin{aligned}
       0\le g(t+L)-g(t)&\le L/2+C,
      \\ \liminf_{T\to\infty}\frac1T\int_{t_0}^T
                (g(t+L)-g(t))\,dt&\ge L/5 .
 \end{aligned}
~~~

The first estimate is the dilation bound and (3). For the second the integral telescopes to the difference of two intervals of length $L$, and $g(T)\ge T/5-O(1)$. Thus the set where the difference is at least $\ln 2$ has lower density in $t$ at least $(L/5-\ln2)/(L/2+C)$ for sufficiently large $L$. This is lower logarithmic density in $r$, measured by integrating $dr/r$ through $R$ and dividing by $\ln R$. Take $K=e^L$ to prove the annulus claim.

When $b_\infty>0$, $m(r)/\sqrt r\to\sqrt{b_\infty}$ by comparing $b_j$ with its limit from both sides to any positive tolerance. When $b_\infty=0$, $m(r)/\sqrt r\le\sqrt{b_{m(r)}}\to0$. The two-sided bounds (3) therefore give (4) by choosing $\sqrt K$ larger than twice the ratio of the upper and lower constants.

Finally, by nonnegative integration,

~~~math
 \sum_\zeta|\zeta|^{-s}=s\int_0^\infty N(r)\frac{dr}{r^{1+s}},\qquad
 \sum_{j\ge16}(b_j/j^2)^s=s\int_0^\infty
             \#\{j\ge16:j^2\le rb_j\}\frac{dr}{r^{1+s}}.
~~~

The counts are comparable by (3) for all sufficiently large $r$. The finite initial intervals have bounded contributions uniformly for the stated $s$, since both counts vanish near zero. They are absorbed by the contributions of one fixed interval of large radii. This proves (5).

Multiply the second series by $2s-1$ and let $s$ decrease to $1/2$. The result tends to $\sqrt{b_\infty}$ since $(2s-1)\sum_{j\ge16}j^{-2s}\to1$ by integral comparison, every fixed prefix vanishes after normalization, and $b_j^s$ approaches $b_\infty^s$ uniformly in $s$ near $1/2$. Applying (5) proves (6).

The Abelian direction passes from a known limiting rate to the normalized series. The reverse estimate (9) is what permits recovery from the zeros despite possible cancellations. The function $F$ is built from the parity data. Its zeros have not been identified with eigenvalues of a graph.

## Restricting the angles

The count (3) survives the removal of an absolute sector about the positive real ray. In fact for $0<\delta\le1$, uniformly for large $r$,

~~~math
       \boxed{\displaystyle
       \#\{|\zeta|\le r:|\arg\zeta|\le\delta\}\ll\delta m(r).}          \tag{10}
~~~

Use principal arguments. To prove (10) put $T=\ln r$ and work on the cylinder with coordinates $(t,\theta)$, the second coordinate modulo $2\pi$. Define

~~~math
             v(t,\theta)=\ln F(e^t)-\ln|F(e^{t+i\theta})|\ge0 .
~~~

We have $v(t,0)=0$. We first check the uniform integral bound

~~~math
                   \int_T^{T+1} v(t,\theta)\,dt\ll m(r).              \tag{11}
~~~

By the product formula each zero with $|\zeta|\le 8r$ contributes at most a constant to this integral. Set $x=e^t/r$, so $1\le x\le\mathrm e$ and the logarithm compares $|\zeta/r-x|$ with $|e^{-i\theta}\zeta/r-x|$. Bound the numerator by 11 and integrate the positive part of the negative log of the denominator as in (9). The remaining zeros contribute $O(m(r))$ in total by the tail estimate there. This proves (11).

Take a smooth nonincreasing function $f(t)$ equal to one through $T$ and zero from $T+1$ onward, with first and second derivatives bounded absolutely. Put $\tau(\theta)=(2\delta-|\theta|)_+$ on $[-\pi,\pi]$, extended periodically. The planar Laplacian of a log modulus puts mass $2\pi$ at each zero with multiplicity, by factoring locally and integrating the normal derivative of $\ln|z|$ on a small circle. Applying this in the cylinder coordinates and integrating by parts gives

~~~math
 \begin{aligned}
  2\pi\sum_\zeta f(\ln|\zeta|)\tau(\arg\zeta)
    &=4\delta^2\int f(t)\frac{d}{dt}\mu(e^t)\,dt
    \\ &\quad-\iint f''(t)\tau(\theta)v(t,\theta)\,d\theta\,dt
    \\ &\quad-\int f(t)(v(t,2\delta)+v(t,-2\delta))\,dt .
 \end{aligned}
~~~

Here $\tau''$ has masses $1,-2,1$ at $-2\delta,0,2\delta$ and the middle value of $v$ vanishes. One may integrate on the linear pieces of $\tau$ or smooth it and pass to the limit, since a log singularity integrated over a finite radial interval depends continuously on the angle. At $t\to-\infty$ the boundary terms vanish by $F(0)=1$.

The first integral including its coefficient is $O(\delta^2m(r))$ by integrating by parts and using (7). The second has the same bound by (11) and $\int\tau=4\delta^2$. The last term is nonpositive. Each zero on the left being counted in (10) has weight at least $\delta$, proving (10).

Consequently for an absolute $\delta>0$ small enough one can restrict (3)–(6) throughout to zeros with $|\arg\zeta|>\delta$. The proofs after (3) need only the two-sided disk bound.

## An exact regularized integral

For $1/2<s<1$ one has

~~~math
  \boxed{\displaystyle
   \frac{\sin(\pi s)}{\pi}
       \int_0^\infty \frac{rF'(r)}{F(r)}\frac{dr}{r^{1+s}}
       =\sum_\zeta\frac{\cos(s(\pi-|\arg\zeta|))}{|\zeta|^s}.}         \tag{12}
~~~

In particular the left side multiplied by $2s-1$ satisfies the same bounds as (6), up to absolute factors, by (7) and the nonnegative integration used in (5). This gives a real integral test that avoids locating any complex zeros individually.

Indeed the product formula gives a sum of $\ln|1-r/\zeta|$ for $\ln F(r)$. The integral of the absolute value of each term against $dr/r^{1+s}$ is at most $C_s|\zeta|^{-s}$. After scaling by $|\zeta|$ use the integrable bounds from $\ln(1+x)$ and $|\ln|1-x||$ for the positive and negative parts. Thus (3) permits termwise integration. For $a$ off the nonpositive ray,

~~~math
        \int_0^\infty \ln(1+a r)\frac{dr}{r^{1+s}}
                =\frac{\pi a^s}{s\sin(\pi s)}
~~~

with principal branches. At $a>0$ integrate by parts and use the beta integral, then continue analytically on the slit plane by local uniform convergence. Take real parts at $a=-1/\zeta$, sum, and integrate $\ln F(r)$ by parts. The boundary terms vanish by the exponential bound at infinity and the expansion at zero. This gives (12).

The angular restriction in the absolute sum can be made quite large for the purpose of the gap test. Fix any $\theta_0<\pi/2$ with $\theta_0>0$. Because $|F(-r)|\le F(r)$, the same integral calculation gives

~~~math
    \sum_\zeta |\zeta|^{-s}
        \big(\cos(s(\pi-|\arg\zeta|))-\cos(s|\arg\zeta|)\big)\ge0 .
~~~

The second integral uses the boundary value of the log modulus formula on the slit, justified by the same integrable bounds. The difference of cosines is bounded above by a strictly negative constant depending only on $\theta_0$ for $|\arg\zeta|\le\theta_0$ and $1/2<s\le3/4$. Everywhere it is at most two. Thus a fixed positive fraction of the mass in (6) lies at $|\arg\zeta|>\theta_0$. Establishing that the normalized total stays positive is still open.
