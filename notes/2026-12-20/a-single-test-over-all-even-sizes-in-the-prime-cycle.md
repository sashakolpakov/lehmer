# A single test over all even sizes in the prime cycle

Let $p\ge11$ be prime, $n=\lceil\log_2 p\rceil$ and $x$ have order at least $n$ in the multiplicative group. Use positions $0,\ldots,n-1$. For a subset $K$ count

~~~math
    T(K)=\#\left\{\sigma\in\{-1,1\}^K:
              \sum_{i\in K}\sigma_i=0,\qquad
              \sum_{i\in K}\sigma_i x^i=0\bmod p\right\}.
~~~

The first equation is over the integers. For each even $2\le k\le n$ put

~~~math
 \begin{aligned}
    C_k&=\binom nk,\qquad \delta_k=\min(k,n-k)/n,
    \\ U_k&=\frac{1+\#\{K:|K|=k,\ T(K)>0\}}{1+C_k},
    & V_k&=\frac{1+\sum_{|K|=k}T(K)}{1+2^k C_k},
    & b_k&=-\frac{\ln V_k}{n}.
 \end{aligned}
~~~

Adding one success and one trial makes both fractions positive even at an empty coefficient. Balance ensures $V_k<1$. Define

~~~math
 \boxed{\displaystyle
     J(p,x)=\max_{\substack{2\le k\le n\\ k\ {\rm even}}}
       \left(\frac{-\ln U_k}{n}\right)
                  \exp\left(\frac{\gamma(\delta_k)}{b_k}\right),
     \qquad \gamma(u)=\frac{-3\ln(1-u)-4\ln(1-u/2)}8.}               \tag{1}
~~~

This compares the number of successful sets with the number of successful signings. **Any even size can witness the lower bound**, chosen separately for each prime and multiplier. There is no sampling fraction to specify.

## A uniform comparison

Write $a$ for the natural log of the number of ordinary binary sums divided by $n$. Define the absolute constants

~~~math
     C_*=\max_{0\lt v\le1}
             v(1-\ln(2v))\exp\left(\frac{5}{8(1-\ln v)}\right),
      \qquad v_*=\mathop{\rm argmax}_{0\lt v\le1}
             v(1-\ln(2v))\exp\left(\frac{5}{8(1-\ln v)}\right).
~~~

The maximizer is unique as proved below. Numerically $`C_*\approx0.742797`$ and $`v_*\approx0.625983`$.

**Theorem.** If uniform exponential growth of the ordinary binary sums fails, there are eligible inputs with $a\to0$ on which

~~~math
               \boxed{\displaystyle
                    \frac{J(p,x)}a\to C_*,
                     \qquad\frac{k_*}{na}\to v_* .}                  \tag{2}
~~~

Here $`k_*`$ is any maximizing size, or any size whose value in (1) differs from the maximum by $o(a)$. Thus to prove growth it would suffice to obtain $`J(p,x)\ge(C_*+\epsilon)a`$ at every sufficiently large eligible input with $a$ sufficiently small, for any fixed $\epsilon>0$. One can replace $a$ in this criterion by $B/n$ from the [return polynomial](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#two-polynomials), since $B\sim na$ on this same sequence.

We prove (2) by excluding the two ends even after exponential weighting, then evaluating the remaining maximum. The statistic has a [positive lower bound at every prime](#a-lower-bound-at-every-prime) in terms of the largest dissociated set.

## Estimates uniform to the endpoints

Suppose growth fails. Use the [arbitrarily long reductions](an-exponential-upper-bound-on-the-cost-of-finding-a-common-signing.md#returning-to-the-single-experiment) of nontorsion units $\beta$ of degree $d$ and log measure $H\to0$. They preserve every ordinary binary equality, hence every signed return. Take the lengths so large that

~~~math
          \frac{d\ln^2(6n)}n\le e^{-4/H},
                       \qquad a=H+o(H^2).
~~~

We can thus work at the unit. Suppress the subscript $k$ on $\delta,b,U,V$ and write $y=\delta/H$, $L=\ln(1/H)$ and $j=n\delta$. For all sizes the added trial gives

~~~math
              -\frac1n\ln U\le\frac{\ln(1+C_k)}n
                              \ll\delta\ln(e/\delta).                 \tag{3}
~~~

For bounded $y\le Y$ we claim $b\gg_Y\delta$. For $y$ above an absolute constant we will have

~~~math
                         \frac{\gamma(\delta)}b
                           \le\frac{\gamma(\delta)}H+O(1).            \tag{4}
~~~

To prove both statements, let $V^0$ be the unadjusted fraction $\mathbb E_k[2^{-k}T(K)]$. Binomial sampling at density $q=k/n$ has mass at least $c/\sqrt{1+j}$ at its mode $k$. Indeed the variance is at most $j$, so Chebyshev puts at least three quarters of the mass in at most $4\sqrt j+3$ consecutive integers. On dropping balance the single-site Fourier factor at turn $t$ has modulus

~~~math
     |1-q+q\cos(2\pi t)|\le 1-\delta+\delta\cos(2\pi t)
                               \le e^{-8\delta\|t\|^2}.
~~~

The [Gaussian bound (1)](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) and the log Gram increment lower bound $H$ give

~~~math
         V\le V^0+2^{-k}/C_k
                   \le C\sqrt{1+j}\,e^{-n\Phi_{8\delta}(H)}
                                  +e^{-j\ln2}.                       \tag{5}
~~~

When $y\le Y$, write $r=8\delta/(e^{2H}-1)\le4Y$. Then $\Phi_{8\delta}(H)$ is the negative log mean of $e^{-8\delta t^2}$ on $[-1/2,1/2]$ under a density proportional to $e^{-rt^2}$. This is at least $c_Y\delta$ by restricting $1-e^{-8\delta t^2}$ to $|t|\ge1/4$. For $j$ larger than a constant depending on $Y$, (5) gives the claim. For bounded $j$, balance alone gives $V^0\le1/2$ and $V\le 3/5$, which suffices.

For $y$ sufficiently large the [Gaussian error integral (3)](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs) gives

~~~math
         \Phi_{8\delta}(H)\ge H-O(H\sqrt y\,e^{-y}).
~~~

Hence $`b\ge H-O(H\sqrt y\,e^{-y}+\ln(6n)/n)`$ by (5). This is at least $H/2$ for large $y$. Since $\gamma(\delta)\ll\delta$, the excess of $\gamma(\delta)/b$ over $\gamma(\delta)/H$ is at most $O(y^{3/2}e^{-y}+y\ln(6n)/(nH))=O(1)$. This proves (4).

One consequence suffices at each extreme. If $k/(nH)\to0$, the [shorter-block argument (5)](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#the-two-escaping-ranges) gives $-\ln U=o(nH)$. If $1-k/n\le H^2$, equation (3) gives the same conclusion. In both cases $y$ is bounded so the exponential in (1) is bounded as well. Hence in either case

~~~math
                 \frac{-\ln U}{nH}\exp(\gamma(\delta)/b)=o(1).       \tag{6}
~~~

## Using three frequencies

For $0<u\le1/2$ let $f(t)=-\ln(1-u\sin^2(\pi t))$, $f_j=f(2^{-j})$ and $z=(2-\sqrt2)/4$. Define

~~~math
             \Gamma(u)=\frac{3f_1+3f_2+4f_3}{8}.
~~~

We use the following strengthening of the [two-frequency estimate (6)](signing-an-exact-number-of-positions-with-an-exponential-error.md#from-a-signed-count-to-a-count-of-sets),

~~~math
     f(t)\ge 4f_1\|t\|^2+(4f_2-f_1)\|2t\|^2
                               +(4f_3-f_2)\|4t\|^2.                   \tag{7}
~~~

All three coefficients are nonnegative. In particular $4f_3-f_2\ge(4z-2\ln(4/3))u>0$, using the chord upper bound for $-\ln(1-u/2)$ on $[0,1/2]$. In the variable $`x=\|t\|^2`$ the left side is concave by the cited calculation. The right side is convex between successive nodes $`\|t\|=0,1/8,1/4,3/8,1/2`$ because each term there is a nonnegative multiple of $(a\sqrt x-b)^2$ with $a,b\ge0$. At every node except $3/8$ there is equality. At $3/8$ the right side is $f_1/2+f_3$, and the desired comparison follows from

~~~math
       (1-u)(1-zu)^2-(1-(1-z)u)^2
            =u\left((1-4z)(1-u)-z^2u^2\right)\ge0 .
~~~

The coefficients sum to $8\Gamma(u)$. Thus in the notation of the [Gaussian estimate (3)](signing-an-exact-number-of-positions-with-an-exponential-error.md#a-first-moment-at-independent-densities), Hölder and invariance of Haar measure under doubling and quadrupling bound the integral of the product of $1-u\sin^2(\pi t_i)$ over $m$ powers by $Z_m(8\Gamma(u))$. We use both consequences

~~~math
        \Gamma(u)-\gamma(u)=(4f_3-f_2)/8\gg u,
           \qquad \Gamma(u)\ge\Gamma'(0)u=A u/2 .                    \tag{8}
~~~

The latter follows by convexity in $u$, with $A=(13-2\sqrt2)/8$.

## Excluding all larger sizes

Take $k/(nH)\to\infty$ and pass to a subsequence on which $q=k/n$ has a limit. When $q\to1$ with $\delta\ge H^2$, the [complex disk estimate](a-complex-disk-for-balanced-signings-near-the-full-size.md) gives $-\ln U/n\le e^{-c/H}$ for an absolute $c>0$. This gives (6) since $\gamma(\delta)=o(1)$ and the exponential in (1) is either bounded or controlled by (4).

For the other limits $y\to\infty$. Write $w(K)=2^{-|K|}T(K)$, $D=d\ln(6n)$ and $W=d\ln^2(6n)/(n\delta^2)$. In the [second moment proof](signing-an-exact-number-of-positions-with-an-exponential-error.md#from-a-signed-count-to-a-count-of-sets) use (7) on each of the factors at $u=\delta$. Its Gaussian parameter becomes $8\Gamma(\delta)$, giving

~~~math
          \frac1n\ln\mathbb E_k w^2
             \le -2H+O\left(\frac{\ln(6n)}n+
                            \sqrt{\delta H}\,e^{-\Gamma(\delta)/H}\right).
~~~

If $q\to0$, the balanced packing argument in the [two escaping ranges](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#the-two-escaping-ranges) gives
$\mathbb E_k w\ge e^{-nH-O(D)}$. Indeed the log support is at most $nH+O(D)$ by norm packing and the subtraction $(38q)^{k/2}$ is negligible.

For a limit strictly between zero and one, keep the sharper first moment error in the [coefficient inversion](signing-an-exact-number-of-positions-with-an-exponential-error.md#recovering-the-coefficient-by-correcting-the-size). At the comparison density $0.9\delta$ the Gaussian error per site is $O(\sqrt{\delta H}\exp(-0.9\delta/H))$. Since $\delta$ stays bounded below, the two-correlation comparison costs a bounded factor. Thus the independent first moment bound there holds with $E'_m=D/(m\delta)+F_0$ where $F_0=\sqrt{\delta H}\exp(-0.9\delta/H)$. In that proof use $B_m=\sqrt{mD+m^2\delta F_0}$ on every block. Since $F_0=o(H)$, the discrepancy bound, the allowed interval of densities and the reserved block are unchanged. Summing the costs gives $\ln\mathbb E_k w\ge -nH-O(n(W+F_0))$. Constants here may depend on the limiting fraction.

Consequently, using $F_0=0$ in the case $q\to0$, Cauchy–Schwarz gives

~~~math
       -\frac1n\ln U\ll W+F_0+\sqrt{\delta H}\,e^{-\Gamma(\delta)/H}.
~~~

Multiply by $\exp(\gamma(\delta)/b)/H$. By (4) we can use $\exp(\gamma(\delta)/H)/H$ up to a bounded factor. The width term vanishes by the choice of $n$. The other two terms are $`O(\sqrt y\,e^{-cy})`$ for some absolute $c>0$, by (8) and $\gamma(\delta)/\delta\le2\gamma(1/2)<0.81$. This proves (6) throughout this range.

## Evaluating the maximum

It remains to take $k/(nH)\to v\in(0,\infty)$. The [first and second moments at this scale](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#sizes-comparable-with-the-log-count) give $b/H\to v(1-\ln v)$ for $v\le1$ and $b/H\to1$ for $v\ge1$. The added trial in $V$ has negligible effect since $\ln C_k/k\to\infty$ and $\ln V^0=O(k)$. Here $\gamma(\delta)/H\to5v/8$. Put $J_k=(-\ln U_k/n)\exp(\gamma(\delta_k)/b_k)$. By the same moment bounds,

~~~math
 \begin{aligned}
    J_k/H&\longrightarrow v(1-\ln(2v))e^{5/(8(1-\ln v))}
                                           &&(0\lt v\le1),
   \\ \limsup J_k/H&\le(2+v(\ln(v/2)-1))e^{5v/8}
                                           &&(1\le v\le2),
   \\ J_k/H&\longrightarrow 0             &&(v\ge2).
 \end{aligned}                                                       \tag{9}
~~~

The second function decreases on $[1,2]$. Its first factor is $`\int_v^2\ln(2/t)\,dt\le(2-v)\ln(2/v)`$, which gives the derivative sign. At one it agrees with the first function. For that first function set $s=1-\ln v\ge1$. The logarithmic derivative with respect to $s$ is

~~~math
                 \frac1{s-\ln2}-1-\frac5{8s^2}.
~~~

It decreases strictly from a positive value to $-1$ since $5(s-\ln2)^2<4s^3$ for $s\ge1$. For $s\ge5/4$ use $s-\ln2<s$, and on the remaining interval use $s-\ln2<0.6$. Hence there is exactly one maximum and it is interior.

Choose an even size nearest $`v_* nH`$ for the lower bound. From any sequence of near maximizers take a subsequence on which $k/(nH)$ has a limit in $[0,\infty]$. Equations (6) and (9) force this limit to be $`v_*`$, proving (2) since $a\sim H$.

## A lower bound at every prime

Let $r$ be the maximum number of positions on which all binary sums are distinct. At every sufficiently large eligible input we have

~~~math
   \boxed{\displaystyle
      J(p,x)\gg\frac rn
          \gg\max\left\{\frac{a}{\ln(e/a)},
               \ \frac{n}{\mathop{\rm ord}_p(x)},
               \ \left(\frac{\ln\ln n}{\ln n}\right)^3\right\}.}         \tag{10}
~~~

The [binary Sauer bound](../2026-12-19/one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#from-the-independent-set-to-the-full-support) gives $na\le r\ln(en/r)$, implying the first term by inversion. The last two terms are the [all-prime dissociation bound (2)](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle). In particular $r\to\infty$.

Take the largest even $k\le r/32$ and put $q=k/n$. In the series of all signed returns with weight $q$ per site, every successful set contributes at least $q^k$. Including the added trial costs just one more such term. The [translated dissociated set estimate (8)](../2026-12-18/what-survives-independent-hints-about-every-binary-position.md#sparse-samples-and-all-signed-relations) gives

~~~math
            U_k\le\frac{2\exp(4k^2/r)}{C_k q^k}
                 \ll\sqrt{k}\exp(k/8)(1-q)^{n-k}.
~~~

The last inequality uses the mass of the binomial mode as in (5). Since $q\le1/32$, the right hand side is at most $e^{-k/2}$ for large $k$. This proves (10).

On the chosen reductions (2) gives the stronger order $a$ and the limiting constant. The required uniform separation from that constant is still open.
