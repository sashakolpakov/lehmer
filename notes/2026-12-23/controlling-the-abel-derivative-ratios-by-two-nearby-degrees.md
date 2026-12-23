# Controlling the Abel derivative ratios by two nearby degrees

At a positive integer $m$ take $`q=\lceil\log_2(2m)\rceil^4`$ and $n=mq$. Use all $n$-bit primes $p$, all multipliers of order in $(\sqrt p,(p-1)/2]$, and all symmetric $`C\subseteq\mathbb F_p`$ containing zero with $`|C|\le2^m`$. For these inputs put

~~~math
  J_m(C)=\{z\ne0:x^i z\in C\ (0\le i\le m)\},\qquad
  a_m=\max\frac{|J_m(C)|}{|(m+3)C|}.
~~~

Here $rC$ denotes a sum of $r$ copies. Use zero for an empty maximum and $`a_0=1`$. The [Abel derivatives of the orbit count](one-orbit-intersection-versus-one-repeated-sumset.md#abel-derivatives-and-a-finite-test-of-the-same-alternative) are

~~~math
   G(z)=\sum_{m\ge0}a_m z^m,\qquad
   D_j=\frac{G^{(j)}(1^-)}{j!}=\sum_{m\ge j}\binom mj a_m,\qquad
   r_j=\frac{D_{j+1}}{D_j}.
~~~

The question is whether the $`r_j`$ stay bounded. By the cited argument this is equivalent to a fixed positive exponential rate for ordinary binary sums at all sufficiently large primes with multiplier order at least the bit length. Under failure of that growth bound we have $`r_j\to\infty`$. We give two controls on how the divergence could occur.

## Bounds and inputs

Write

~~~math
     \phi(j)=\left(\frac{\ln\ln j}{\ln j}\right)^3,\qquad
                    I(t)=t-1-\ln t\quad(t>0).
~~~

**An unconditional frequency bound.** For every fixed $A>1$ put $L=\max(\ln A,\sqrt{\ln A})$. Then

~~~math
 \boxed{\displaystyle
    \liminf_{J\to\infty}\frac1{\ln J}
        \sum_{\substack{3\le j\le J\\r_j\le 4A/(9\phi(j))}}\frac1j
                     \ge\frac{L}{1+L}.}                               \tag{1}
~~~

In particular a large excess over the scale $4/(9\phi(j))$ cannot persist on almost all logarithmic scales. This uses only the upper bound for the coefficients, their derivative ratio dichotomy and positivity.

**A comparison of degrees.** For $N\ge2$ let $`H_N`$ be the least log Mahler measure of a nontorsion algebraic unit of degree at most $N$. These minima exist by finiteness at bounded degree and bounded measure. Write

~~~math
      u_j=H_{\lfloor j/(\ln j)^2\rfloor},\qquad
      v_j=H_{\lceil j(\ln j)^{10}\rceil}.
~~~

Assume failure of uniform growth. We use as an explicit input for the comparison the zero-free half-plane for Dedekind zeta functions reported in [Cureton and Thorner, Theorem 1.1](https://hexagonmath.org/pdf/2610.00200v2). The precise input and a version using older results alone are given [below](#degree-one-prime-ideals-and-orders). Then

~~~math
 \boxed{\begin{aligned}
    I\big((e^{v_j}-1)r_j\big)
        &\le (1+o(1))\ln(u_j/v_j)+O(1/\ln j),
    \\ \sum_{j_0\le j\le J}\frac{I((e^{v_j}-1)r_j)}j
        &\ll (\ln\ln J)^2 .
 \end{aligned}}                                                       \tag{2}
~~~

Here $`j_0`$ is sufficiently large. In particular $`r_j\ll (1+\ln(u_j/v_j))/v_j`$ at every such index. Outside a set of indices with sum of reciprocals through $J$ at most $O((\ln\ln J)^3)$, we have

~~~math
       \boxed{\displaystyle
            r_j\sim D_j^{1/j}\sim\frac{j}{-\ln a_j}\sim\frac1{H_j},
            \qquad
            r_j\le\frac{4/9+o(1)}{\phi(j)}.}                           \tag{3}
~~~

Thus in (2) a substantial relative discrepancy in one derivative ratio requires a definite relative drop in the minimum measure in a specified interval of degrees. A slow divergence of the ratios throughout the regular indices remains possible. Neither result proves a uniform gap.

## The scale from the coefficients

The [orbit inequality (2)–(3)](one-orbit-intersection-versus-one-repeated-sumset.md#iterating-a-covering) gives

~~~math
               a_m\le \exp(-(9/4-o(1))m\phi(m)).                     \tag{4}
~~~

This ensures absolute convergence of every derivative at one. The [fixed-unit construction (4)](one-orbit-intersection-versus-one-repeated-sumset.md#a-box-that-works-at-every-sufficiently-large-width) at the golden ratio gives $`a_j\ge e^{-j}`$ for large $j$.

Set $`M_j=\lfloor j(\ln j)^5\rfloor`$. The tail $`m>M_j`$ in $`D_j`$, even multiplied by $1+m$, is $`O(\exp(-c_1 j(\ln j)^2))`$ for some absolute $`c_1>0`$. Indeed $\binom mj\le(em/j)^j$ and $m/(\ln m)^3$ dominates $j\ln(em/j)$ uniformly there. At the lower cutoff their ratio tends to infinity and thereafter increases, as is seen by differentiating its logarithm. Absorb the polynomial weight and split the exponential decay into two halves, using one at $`M_j`$ and summing the other.

On $`j\le m\le M_j`$ we have $\phi(m)\sim\phi(j)$ uniformly. The comparison sum for any $h>0$ is

~~~math
      Z_j(h)=\sum_{m\ge j}\binom mj e^{-mh}
              =\frac{e^{-jh}}{(1-e^{-h})^{j+1}} .                     \tag{5}
~~~

Thus for every fixed $c>4/9$ we have eventually

~~~math
                 \frac{\ln D_j}{j}\le g_j:=\ln(c/\phi(j)).
~~~

Indeed use (5) with $h=c'\phi(j)$ for $`1/c<c'<9/4`$. In particular the geometric mean of the first $J$ ratios is at most $(4/9+o(1))/\phi(J)$ by telescoping.

## How often a large ratio can occur

The mean of $m$ under the law with weights $`\binom mj a_m`$ is

~~~math
                    \mu_j=j+(j+1)r_j .
~~~

These means are nondecreasing, since increasing $j$ by one tilts by $(m-j)/(j+1)$ and the variance is nonnegative.

It suffices to prove (1) under failure of uniform growth, since bounded ratios satisfy it directly. Thus $`r_j\to\infty`$. Fix $`4/9<c<4A/9`$, let $\delta=\ln(4A/(9c))$ and call an index high when $`\ln r_j>g_j+\delta`$. Take $`0<a<\delta`$ and set

~~~math
                  W_j=a+g_j-\frac{\ln D_j}{j}\ge a
~~~

at all sufficiently large indices. The exact recurrence is

~~~math
       (j+1)W_{j+1}=j W_j+a+g_j-\ln r_j+(j+1)(g_{j+1}-g_j).
~~~

Since $`(j+1)(g_{j+1}-g_j)=o(1)`$, at a high index the potential $`\ln W_j`$ decreases by at least $\ln((j+1)/j)$.

Consider a run $i+1,\ldots,k$ of indices below or at the threshold, following a high $i$. We allow truncation of the run at its right end. Monotonicity of $`\mu_j`$ gives

~~~math
  \ln r_j\ge\ln r_i-\ln\frac{j+1}{i+1}-\ln(1+1/r_j)
               \qquad(i\lt j\le k).
~~~

The last logarithm tends to zero uniformly as $i$ increases. Moreover $`g_j-g_i\le o(1)\ln((j+1)/(i+1))`$ by the increment estimate for $g$. Absorbing the terms tending to zero into $\delta-a$ in the recurrence gives

~~~math
       (j+1)W_{j+1}\le j W_j+(1+o(1))\ln\frac{j+1}{i+1}.
~~~

Put $b=\ln((k+1)/(i+1))$. Summing the recurrence and using $(k-i)/(k+1)=1-e^{-b}\le\min(1,b)$ yields

~~~math
       W_{k+1}\le W_{i+1}+(1+o(1))\min(b,b^2).
~~~

Thus the increase of $\ln W$ on that run is at most
$(1+o(1))\min(1/a,1/\sqrt a)b$. Here we used both $\ln(1+t)\le t$ and $\ln(1+t^2)\le t$ for $t\ge0$.

If there are only finitely many high indices, (1) follows. Otherwise start at an arbitrarily late high index, sum the changes through $J$ and use $\ln W\ge\ln a$. The weight $\ln((j+1)/j)$ differs from $1/j$ by a summable error. Hence the total logarithmic weight of the high indices is bounded by $(1+o(1))\min(1/a,1/\sqrt a)$ times that of the others, up to an additive constant depending on the starting index. Let the start tend to infinity, then take $a\uparrow\delta$ and $c\downarrow4/9$. This proves (1).

## Degree-one prime ideals and orders

We record precisely the analytic input in (2). It suffices that the real zeros below one of the Dedekind zeta functions of the fields $E=\mathbb Q(\sqrt\alpha)$ used below stay a fixed distance from one. [Cureton and Thorner, version 2, Theorem 1.1](https://hexagonmath.org/pdf/2610.00200v2#page=3) report the zero-free region $`\mathop{\mathrm{Re}}s>31/32`$ for every number field. Their [Lean project](https://github.com/AxiomMath/DedekindZetaZeroFree) gives the formal statement and verification instructions. We take the stated result as an external input to the large-degree comparison. The verification of that project has not been repeated here.

Let $\alpha$ be any nontorsion algebraic unit of degree $d$ and log measure $H\le1/100$, with $d\ln(2d)=o(n)$. We claim under this input that there is an $n$-bit prime with a reduction of $\alpha$ of order in $(\sqrt p,(p-1)/2]$, uniformly as $n$ tends to infinity.

Put $X=2^n$, $D=[E:\mathbb Q]\le2d$ and let $\Delta$ be the absolute discriminant of $E$. The log measure of $\sqrt\alpha$ is at most $H$, since its minimal polynomial divides the polynomial of $\alpha$ evaluated at $T^2$. Hadamard on its power basis gives

~~~math
                   \ln\Delta\le D\ln D+2(D-1)H.
~~~

Indeed each embedding row has norm at most $\sqrt D$ times the maximum of one and the modulus of its last entry. The square of the absolute determinant is an integer multiple of $\Delta$.

Apply [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/1803.02823#page=2) to the identity extension $E/E$ at $X$ and $X/2$. Here $D\ge2$, and $\ln X/\ln(\Delta D^D)\to\infty$. This meets the size condition and makes the two relative errors tend to zero. Any real zero term allowed by that theorem is negligible by the stated input. Thus the number of prime ideals in the norm interval is $(1/2+o(1))X/\ln X$. The ideals of higher residue degree number at most $D\sqrt X$, so the same asymptotic holds for degree one.

Among these degree-one ideals, each at which the reduction has order at most $\sqrt p$ divides one of the principal ideals $(\alpha^r-1)$ with $1\le r\le\sqrt X$. The sum of the logarithms of their norms, counting each exceptional prime ideal just once, is at most

~~~math
     \sum_{1\le r\le\sqrt X}\ln|N_{E/\mathbb Q}(\alpha^r-1)|
           \le\sum_{1\le r\le\sqrt X}(D\ln 2+2rH)
           \le (H+o(1))X .
~~~

We used $[E:\mathbb Q(\alpha)]\le2$. Each discarded prime ideal costs at least $\ln(X/2)$. Therefore at least $(1/2-H-o(1))X/\ln X$ degree-one ideals remain. Counting ideals on both sides avoids losing a factor $d$ from counting reductions above the same prime. At each remaining ideal $\alpha$ reduces to a nonzero square, which proves the claim.

**A smaller degree range using classical estimates alone.** If
$d\le(\ln n)/(8\ln\ln n)$, the same conclusion follows without the zero-free input. Indeed the [Stark bound quoted as (1.4) by Thorner and Zaman](https://arxiv.org/pdf/1803.02823#page=1) gives for any exceptional zero $\beta$

~~~math
     (1-\beta)^{-1}\ll D^D\ln\Delta+\Delta^{1/D}
                       \le n^{1/4+o(1)} .
~~~

This makes the exceptional term negligible at both endpoints. Thus the first line of (2) also holds by the classical estimates if $`u_j`$ is replaced there by
$`H_{\lfloor(\ln j)/(8\ln\ln j)\rfloor}`$. That larger interval of degrees gives a weaker pointwise estimate. The proof of the logarithmic average in (2) uses the shorter interval specified there.

## The same algebraic unit at many widths

Under failure, $`H_N\to0`$ by the [all-prime bound (1)](../2026-12-19/the-full-small-measure-constant-for-binary-sums-at-every-prime.md). In particular $`v_j\le u_j\to0`$. The [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives

~~~math
                      v_j\ge(9/4-o(1))\phi(j).
~~~

Indeed the degree cutoff has logarithm asymptotic to $\ln j$ and the minimizing degrees tend to infinity.

There is an absolute $`C_0>0`$ such that, with $`h_j=v_j-C_0/(\ln j)^4>0`$, we have simultaneously for $`j\le m\le M_j`$

~~~math
 \boxed{\displaystyle
              e^{-m u_j-O(j/\ln j)}\le a_m\le e^{-m h_j}.}           \tag{6}
~~~

For the upper bound $n=mq\le j(\ln j)^{10}$ eventually. At each eligible prime the ordinary log count divided by $n$ is at least $`v_j`$ by the all-prime bound, since $`v_j`$ tends to zero and $\sqrt p\ge n$ eventually. The loss from the [covering (2)](one-orbit-intersection-versus-one-repeated-sumset.md#iterating-a-covering) divided by $m$ is at most $(\ln2)/q\ll(\ln j)^{-4}$.

For the other bound take a unit $\alpha$ attaining $`u_j`$. Its degree $d$ satisfies $d\le j/(\ln j)^2$, so the prime ideal argument applies to each required bit length $n$. We supply the uniform constants in the [embedding box construction](one-orbit-intersection-versus-one-repeated-sumset.md#a-box-that-works-at-every-sufficiently-large-width), since the unit is now changing with $j$.

Use one line per real embedding and one plane per complex pair, with ordinary modulus. For each coordinate $\sigma$ set $`b_\sigma=\max(1,|\sigma\alpha|)`$. Put

~~~math
       R=\frac1{20}\exp\left(\frac{m(\ln2-u_j)}d-u_j\right),\qquad
       C_0'=\{y\in\mathbb Z[\alpha]:|\sigma y|\le R b_\sigma^{m+d}
                                         \text{ for all }\sigma\}.
~~~

Write $V$ for the product of the unit ball volumes, and $B$ for the covolume of the embedded order. The power basis and its discriminant give

~~~math
          1\le V\le 2^d,\qquad
          2^{-d/2}\le B\le d^{d/2}e^{d u_j}.
~~~

The power basis cell centered at a lattice point extends by at most $`d b_\sigma^d`$ in each coordinate, by summing the moduli of the powers through $d-1$. This explains the extra $d$ in the exponent in $`C_0'`$. Since $m/d\ge(\ln j)^2$, eventually $R\ge 10d$ uniformly. Enclosing the fundamental cells in the box with all radii doubled gives

~~~math
          |C_0'|\le (V/B)(2R)^d e^{(m+d)u_j}\le 2^m .
~~~

The absolute norm of a nonzero difference is at most $`(2R)^d e^{(m+d)u_j}<p`$, so the reduction is injective on $`C_0'`$. Use its image as $C$. Every nonzero point of the inner box with radii $`(R/2)b_\sigma^d`$ supplies a different member of $`J_m(C)`$. The number of these points is at least

~~~math
                   (V/B)(R/3)^d e^{d u_j}-1 .
~~~

Indeed the cells centered in the inner box cover the one with $R/2$ replaced by $R/3$. The count before subtraction tends to infinity uniformly by the bounds on $B$ and $R$. On the other hand, multiplying the original radii by $m+3$ and allowing for the cell extent gives

~~~math
                  |(m+3)C|\le (V/B)((m+4)R)^d e^{(m+d)u_j}.
~~~

The resulting ratio is at least $`e^{-m u_j}/(2(3(m+4))^d)`$, proving (6) since $d\ln m=O(j/\ln j)$. The same construction applies to the smaller degree cutoff above, since $n\ge j$.

## Relative entropy of the tilted index

Let $Q$ be the probability law on $m\ge j$ with weights $`\binom mj a_m`$, and $`P_h`$ the law with weights $\binom mj e^{-mh}$ for $h>0$. Its normalizing constant is (5). Under $`P_h`$ the variable $m-j$ is a sum of $j+1$ independent geometric variables on $0,1,\ldots$, each of mean $`t_h=1/(e^h-1)`$. Under $Q$ its mean is $`(j+1)r_j`$.

Use $`h=h_j`$ in (6). Both $h$ and $`u_j`$ are at least a fixed positive multiple of $\phi(j)$, so the tail estimate after (4) applies to both geometric sums as well. Consequently $`D_j\ge e^{-O(j/\ln j)} Z_j(u_j)`$. By relative entropy we have

~~~math
 \begin{aligned}
   D_{\rm KL}(Q\Vert P_h)
     &=\ln(Z_j(h)/D_j)+\mathbb E_Q[\ln a_m+mh]
     \\ &\le\ln(Z_j(h)/Z_j(u_j))+O(j/\ln j).
 \end{aligned}                                                        \tag{7}
~~~

Indeed the expectation on $`m\le M_j`$ is nonpositive by (6), and its upper bound on the tail is negligible by $`a_m\le1`$, the first-moment tail estimate and $`D_j\ge e^{-j}`$. From (5),

~~~math
    \frac{\ln(Z_j(h)/Z_j(u_j))}{j+1}
        \le\ln\frac{e^{u_j}-1}{e^h-1}
        \le (1+o(1))\ln(u_j/v_j)+O(1/\ln j).
~~~

For the last step the derivative of $\ln(e^t-1)$ with respect to $\ln t$ is $1+O(t)$ as $t\to0$. Also $`\ln(v_j/h)=O(1/\ln j)`$ by the lower bound for $`v_j`$.

Choose $h'>0$ with $`t_{h'}=r_j`$. The log likelihood ratio of $`P_{h'}`$ and $`P_h`$ is affine in $m$, so its expectations under $Q$ and $`P_{h'}`$ agree. Subtract the nonnegative $`D_{\rm KL}(Q\Vert P_{h'})`$ from the left side in (7). The difference, divided by $j+1$, is

~~~math
   \frac{D_{\rm KL}(P_{h'}\Vert P_h)}{j+1}
        =r_j\ln\frac{r_j}{t_h}
                 -(1+r_j)\ln\frac{1+r_j}{1+t_h}.
~~~

This identity also follows directly from (5). As a function of $`r_j`$ the right side vanishes with its first derivative at $`t_h`$ and has second derivative $`1/(r_j(1+r_j))`$. Both $`r_j`$ and $`t_h`$ tend to infinity, so on the whole intervening interval this second derivative is at least $`(1-o(1))/r_j^2`$ with $`r_j`$ denoting the running variable. Comparison with the second derivative of $`I(r_j/t_h)`$ gives

~~~math
               I((e^h-1)r_j)
                  \le (1+o(1))\ln(u_j/v_j)+O(1/\ln j).
~~~

Finally $`(e^{v_j}-1)/(e^h-1)=1+O(1/\ln j)`$. For $t>0$ and $c\ge1$ one has $I(ct)\le I(t)+(c-1)t$ and $t\ll I(t)+1$. This proves the first line of (2).

## Summing the drops of the degree minimum

Write $`B_N=-\ln H_N`$, a nondecreasing sequence with $`B_N\le 3\ln\ln N+O(1)`$ for large $N$ by the degree bound. Then $`\ln(u_j/v_j)`$ is the sum of the increments of $`B_N`$ over

~~~math
             \lfloor j/(\ln j)^2\rfloor\lt N\le\lceil j(\ln j)^{10}\rceil .
~~~

For fixed $N$ and $j\le J$ this forces
$`(N-1)/(\ln J)^{10}<j<N(\ln J)^2`$,
an interval with sum of reciprocals $O(1+\ln\ln J)$ for $N\ge2$. Thus

~~~math
      \sum_{j_0\le j\le J}\frac{\ln(u_j/v_j)}j
                       \ll (1+\ln\ln J)^2 .
~~~

This proves the second line of (2) since $`\sum_{3\le j\le J}1/(j\ln j)=O(1+\ln\ln J)`$. To compare with the individual coefficient as well, use the slightly wider interval with
$`u_j'=H_{\lfloor j/(\ln j)^5\rfloor}`$. The identical summation with exponent five in place of two gives the same bound for $`\ln(u_j'/v_j)`$. Omit those $j$ with $`\ln(u_j'/v_j)>1/\ln\ln j`$. Their total logarithmic weight through $J$ is $O((1+\ln\ln J)^3)$.

On the remaining indices $`v_j\le H_j\le u_j\le u_j'`$, $`u_j'/v_j\to1`$, and the first line of (2) forces $`(e^{v_j}-1)r_j\to1`$ since $I$ has its unique minimum at one and tends to infinity at both ends. The two bounds in (6) and the negligible tails give $`D_j^{1/j}\sim 1/H_j`$ by (5). With the smaller degree cutoff for $`u_j'`$, the box construction has error $O(d\ln m)=O(j/(\ln j)^4)$. Thus uniformly on $`j\le m\le M_j`$,

~~~math
       v_j-O((\ln j)^{-4})\le\frac{-\ln a_m}{m}
                                \le u_j'+O((\ln j)^{-4}).
~~~

The two sides are asymptotic to $`H_j`$. Taking $m=j$ completes (3).
