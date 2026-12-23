# Exact retention from the contracting conjugates

## A full Mahler term on a short progression

Let $\alpha$ be a nontorsion algebraic unit with log Mahler measure $H$. Let $\beta_1,\ldots,\beta_r$ be **all** its conjugates in the open unit disk, counting both members of a nonreal pair. Thus

~~~math
           H=-\sum_{i=1}^r\ln|\beta_i|>0.
~~~

Take any prime $q\ge n$, a uniform nonzero $a\bmod q$, and $1\le t\le q$. For $u\bmod q$ let

~~~math
   P(u,t)=\{0\le i\lt n:i\bmod q\in u+a[0,t)\bmod q\},
   \qquad \theta=t/q,\qquad D=H+24r^2/n .
~~~

Use $S_I(z)$ for the natural logarithm of the number of distinct binary sums of the powers $z^i$ at positions $i\in I$, in the ring containing $z$.

**Theorem.** If $\theta\ge200D$, then outside a set of steps of probability $O(r^2D/\theta)$, simultaneously for **every** translate $u$ and every $t'\ge t$ through $q$,

~~~math
                    \boxed{S_{P(u,t')}(\alpha)\ge nH.}                \tag{1}
~~~

The constant in the probability estimate is absolute. The length of the original word is $n$ even when $q>n$. No assumption on separation of the conjugates, including after taking powers, is needed.

For bounded $r$, $H\to0$ and $nH\to\infty$, one can take $\theta$ of order $H$ with any prescribed fixed success probability less than one, by taking the constant sufficiently large. All Salem numbers have $r=1$. We give a separate estimate below for that case. Alongside the [all-mask estimate](retention-at-a-constant-times-the-log-count.md#what-a-short-progression-must-retain), (1) gives the full Mahler term for the ordinary support on the whole progression. Its dependence on $r$ limits its use for unboundedly many contracting conjugates.

We prove the result by expressing each retained contracting column in terms of the next $n-1$ positions in the periodically repeated mask. The required coefficients have small squared sum. A rational function with at most $r^2$ poles gives a single estimate valid for all columns and all translates.

## A finite block of exponential sequences

For an arbitrary complex sequence $f_j=\sum_i c_i\beta_i^j$ on $j\ge0$, put

~~~math
     \lambda_i=e^{-24r/n}\beta_i,\qquad
     g_j=e^{-24rj/n}f_j,\qquad
     \|g\|^2=\sum_{j\ge0}|g_j|^2.
~~~

Then

~~~math
      \sup_{j\ge0}|g_j|^2\le2D\|g\|^2,\qquad
      \sum_{j\ge n}|g_j|^2\le\tfrac1{16}\|g\|^2.                    \tag{2}
~~~

For the first bound form the finite Blaschke product $B$ with zeros $\overline{\lambda_i}$. The function $\sum_j g_j z^j$ is orthogonal to $B$ on the unit circle by geometric summation. Pairing it with $1-\overline{B(0)}B$ bounds $|g_0|^2$ by $`(1-e^{-2D})\|g\|^2`$. All forward shifts use the same roots and have no larger norm.

For the second, $n\ge4r$ by the hypothesis on $\theta$. Put $l=\lfloor n/(4r)\rfloor\ge n/(8r)$. In any one class $0\le h\lt l$ write $u_k=g_{h+kl}$. Its generating function has the form $N(z)/Q(z)$ with

~~~math
     Q(z)=\prod_i(1-\lambda_i^l z),\qquad \deg N\lt r,
                \qquad |\lambda_i|^l\le e^{-3}\lt1/8.
~~~

On $|z|=2$ we have $(3/4)^r\le|Q|\le(5/4)^r$. The numerator is the truncation below degree $r$ of $Q(z)\sum_{k\lt r}u_k z^k$. Truncation contracts the mean square norm on this circle. Thus Parseval gives

~~~math
       \sum_{k\ge4r}|u_k|^2
          \le 2^{-8r}\sum_k 4^k|u_k|^2
          \le 2^{-8r}(5/3)^{2r} 4^r\sum_{k\lt r}|u_k|^2
          \le \tfrac1{16}\sum_{k\lt r}|u_k|^2 .
~~~

Every index $h+kl\ge n$ has $k\ge4r$. Sum over $h$ to obtain (2).

## A common bound for all quadratic readings

For $`\|g\|\le1`$ define

~~~math
    A_g(z)=\sum_{j\ge0}|g_j|^2 z^j,\qquad
    \delta=128D,\qquad
    W(\xi)=\sup_{\|g\|\le1}|A_g(\xi)-A_g(e^{-\delta}\xi)|
                            \quad (|\xi|=1),
~~~

where the supremum uses the span of the $\lambda_i^j$. All these functions $A_g$ have absolute value at most one in the closed disk and common denominator $\prod_{i,k}(1-\lambda_i\overline{\lambda_k}z)$ with numerator of degree less than $R=r^2$.

With $e(y)=\exp(2\pi i y)$ and $b$ uniform nonzero modulo $q$ we claim, at every $k\ne0\bmod q$,

~~~math
              \mathbb E_b W(e(kb/q))\ll R(\delta+1/q).                 \tag{3}
~~~

Here is a proof controlling the supremum before averaging. For $0<s\le1$ set $h(z)=A_g(sz)$ and let $B_s$ be the Blaschke product with the scaled denominator and zeros $s\overline{\lambda_i}\lambda_k$. At every unit $\xi$,

~~~math
                           |h'(\xi)|\le |B_s'(\xi)| .
~~~

In fact with normalized measure on the unit circle,

~~~math
     h'(\xi)=\int h(u)\bar u
         \left(\frac{1-B_s(\xi)\overline{B_s(u)}}{1-\xi\bar u}\right)^2 du .
~~~

First take $|\xi|\lt1$. The constant term in the squared numerator gives Cauchy's formula, and the other terms integrate to zero since $h(u)\overline{B_s(u)}$ has only strictly negative frequencies. Indeed on the circle it is a proper fraction with all poles inside. The identity extends to the boundary by cancellation at $u=\xi$. The integral of the squared modulus of the fraction is $(1-|B_s(\xi)|^2)/(1-|\xi|^2)$ inside the disk by the Poisson formula. At the boundary this becomes $|B_s'(\xi)|$, proving the bound.

The mean of $|B_s'|$ on the circle is $R$ by the winding number, since each factor has positive angular derivative. Integrating the derivative bound along radii therefore gives $\int W\le R\delta$, using $ds/s$ from $e^{-\delta}$ to one. Along any arc the change of $W$ is bounded by the integral in arc length of $|B_1'|+|B_{e^{-\delta}}'|$, so its total variation is at most $4\pi R$. The mean on the full $q$-grid differs from the integral by at most $4\pi R/q$. Multiplication by $k$ permutes the nonzero residues, proving (3).

## A lower bound after cutting and wrapping

Put $b=a^{-1}\bmod q$. On the cyclic group take the ordinary convolution of two indicators of $[0,m)$, divided by $m$, with $m=\lceil t/2\rceil$. The resulting function $K$ takes values in $[0,1]$, is supported on $[0,t)$, and with Fourier coefficients normalized by $q$ has

~~~math
        \widehat K(0)=m/q\ge\theta/2,\qquad
                      \sum_k|\widehat K(k)|=1
~~~

by Parseval. Set $Z_b=\sum_{k\ne0}|\widehat K(k)|W(e(kb/q))$. By (3) and Markov's inequality, except with probability $O(r^2D/\theta)$ we have $Z_b\le\theta/64$. Fix such a step.

For each integer $L\ge0$ put $p_L(j)=1-e^{-\delta(j-L)}$ for $j\ge L$, and zero otherwise. For $`\|g\|=1`$, Fourier expansion gives, for every $v\bmod q$,

~~~math
  \left|\sum_{j\ge0}|g_j|^2 p_L(j)
           \big(K(bj+v)-m/q\big)\right|\le Z_b .                     \tag{4}
~~~

Indeed the shifted sequence $g_{j+L}$ remains in the same span with norm at most one. The nonzero frequency sums have modulus at most the corresponding $W$.

On an integer interval $[L,U)$ inside $[0,n)$ we need a weight supported entirely in this interval. Put $M=\lceil1/\delta\rceil$. Use weight zero for length at most $M$. Otherwise use

~~~math
       w=p_L-cp_{U-M}+(c-1)p_U,\qquad
                 c=\frac{1-e^{-\delta(U-L)}}{1-e^{-\delta M}}\lt2 .
~~~

This is zero outside $[L,U)$, agrees with $p_L$ up to $U-M$ and decreases to zero thereafter until $U$. Thus $0\le w\le1$. The loss against $|g_j|^2$ compared with the indicator of this interval is at most

~~~math
           2D\big((1-e^{-\delta})^{-1}+M\big)\le8D/\delta=1/16
~~~

by (2) and $\delta\le1$. The error in (4) for $w$ is at most $4Z_b$.

For any $0\le i\lt n$ set $r_j=(i+j)\bmod n$ in $[0,n)$. Split $[0,n)$ in the variable $j$ at $n-i$. On each piece the test $r_j\in P(u,t)$ is $bj+v\in[0,t)\bmod q$ with its own constant $v$. Use the two weights just constructed. Their total mass against $|g_j|^2$ is at least $13/16$ by (2). Both vanish at $j=0$. Minorizing by the shifted copies of $K$ and using (4) yields

~~~math
       \sum_{1\le j\lt n,\ r_j\in P(u,t)} |g_j|^2
                    \ge (13/16)\theta/2-8 Z_b\ge\theta/4 .
~~~

Undo normalization and damping. Since $g_0=f_0$, for **every** $f$ from the contracting conjugates we get

~~~math
      \sum_{1\le j\lt n,\ r_j\in P(u,t)} |f_j|^2
                   \ge \frac\theta4\|g\|^2
                   \ge \frac{\theta}{8D}|f_0|^2 .                    \tag{5}
~~~

## Turning the estimates into binary sums

Use the real space of conjugation-compatible vectors on the contracting conjugates. Let $T$ act diagonally by the $\beta_i$ and $v$ be the vector of ones. The first inequality in (5) at $i=0$ implies that the columns $T^j v$ on $P(u,t)$ span this space, since a nonzero functional gives a nonzero sequence by Vandermonde.

Repeat $P(u,t)$ periodically with period $n$ on the nonnegative integers, obtaining $I$. For every $i\in I$, (5) gives real coefficients with

~~~math
         T^i v=\sum_{1\le j\lt n,\ i+j\in I} c_{i,j}T^{i+j}v,
                   \qquad \sum_j c_{i,j}^2\le 8D/\theta\le1/25 .
~~~

Indeed on the space of sampled real sequences the functional $f\mapsto f_0$ has norm at most $\sqrt{8D/\theta}$. Represent it by a vector of that norm and multiply the resulting column identity by $T^i$.

On the ordered set $I$ take the lower triangular matrix whose column at $i$ has one at $i$ and $-c_{i,j}$ at $i+j$, with remaining entries zero. The [triangular rounding theorem (1)](../2026-12-20/a-larger-determinant-range-for-triangular-rounding.md) applies since its squared tail threshold exceeds $1/25$. For arbitrary inputs $|y_i|\le1/500$ it gives signs $s_i$ such that $s-y$ is a linear combination of the columns with coefficients bounded by $300$. Apply the finite theorem on leading sections and pass to a diagonal subsequence, since each row has finite support. All columns annihilate the contracting readings. The bounded coefficients, fixed finite bandwidth and geometric decay justify summation. Hence

~~~math
             \sum_{i\in I}s_i T^i v=\sum_{i\in I}y_i T^i v.
~~~

The compact set of sign readings has positive volume by the spanning property. Its tails after $n$ positions are its image under $T^n$, of relative volume $e^{-nH}$. The translates by the distinct prefixes cover the set, so at least $e^{nH}$ such prefixes occur. Equal sign sums at $\alpha$ give equal readings at all conjugates. Converting signs to bits proves (1) at $t$, and padding proves it at every larger length.

## A direct test for Salem numbers

For $r=1$ the contracting conjugate is real and has modulus $e^{-H}$. A nonempty mask on $[0,n)$ gives the full lower bound $nH$ whenever its largest cyclic gap $G$ satisfies $GH\le\ln 2$. Indeed in the periodic list the successive absolute weights decrease by ratios at least $1/2$. Each weight is at most the sum of all subsequent weights, so the infinite sign readings fill an interval. To see this, at each step the two translated tail intervals cover the current interval and their lengths tend to zero. The same volume argument gives the count. The range $H\le\ln 2$ is necessary even on the whole word.

For $0<H\le\ln 2$ put

~~~math
    M=\min\left(n,\left\lfloor\frac{\lfloor(\ln2)/H\rfloor+1}{2}
                                    \right\rfloor\right).
~~~

When $\theta\ge4/M$, the fraction of steps for which any translate fails the gap test is at most $8q/((q-1)M\theta)$. Indeed, pigeonholing the first $M+1$ multiples of $b/q$ gives a reduced fraction $c/l$ with $1\le l\le M$ and $|b/q-c/l|\le1/(lM)$. If $l\ge4/\theta$, the first $l$ multiples of $b/q$ are within $1/M$ of the corresponding points of a whole $l$-grid. Their largest circular gap is at most $1/l+2/M\le3\theta/4$. Every interval of $M$ consecutive positions in the word therefore hits every translate. The largest gap including the wrap is at most $2M-1$, as required. Otherwise some $1\le l\lt4/\theta\le M\le q$ has $lb/q$ within $1/M$ of an integer. Each such $l$ has probability at most $2q/((q-1)M)$, proving the claim by summation.

## Reduction to a finite prime

Suppose $\alpha$ reduces to $x\bmod p$ and let $d=\deg\alpha$. An explicit sufficient condition for (1) to hold unchanged at $x$ is

~~~math
                        d\ln n+nH\lt\ln p .
~~~

Indeed a nonzero difference of two binary words at $\alpha$ has nonzero integral norm of absolute value at most $n^d e^{nH}$ by evaluation at all conjugates. A collision on reduction would make this norm divisible by $p$.

There is also a version for minimizing inputs without this norm condition. Take $n=2^j$ and a minimizing $n$-bit prime and multiplier as in the [constant scale estimate](retention-at-a-constant-times-the-log-count.md#what-a-short-progression-must-retain). Write $S_j=ns_j$ for the minimum log count. Under failure of uniform exponential growth, on the density-one indices there we have $s_j\sim h(n)\to0$, where $h(n)$ is the least positive log measure for units through degree $n$. Choose the unit $\alpha$ supplied by the [full-width lift (1)](../2026-12-19/lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) with $k=\lfloor(\ln2)/(2s_j)\rfloor$. It has degree at most $n$ and

~~~math
     h(n)\le H\le s_j,\qquad
     0\le S_J(\alpha)-S_J(x)=o(S_j)\qquad(J\subseteq[0,n)).
~~~

Indeed its minimal polynomial divides the monic gcd in that lift, whose log measure is at most $s_j$. The uniform error is $O(f U e^{-2U})$ there, with $f\ll S_j$ and $U\to\infty$. Also $nH\to\infty$ by the [degree bound](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime).

On any such indices where the lifted units have at most a fixed $r_0$ contracting conjugates, take $q$ to be the first prime above $n$. For every fixed sufficiently large $C$ take $t=\lceil C q s_j\rceil$. Outside a fraction $O(r_0^2/C)$ of steps, all translates at every length from $t$ through $q$ then satisfy

~~~math
                   (1-o(1)) S_j\le S_{P(u,t')}(x)\le S_j .
~~~

In particular the relative error tends to zero at a **fixed** multiple of the critical scale, with a separately controlled exceptional fraction. This argument does not show that the exceptional fraction vanishes at a fixed multiple, or that the contracting count is bounded for general minimizing units.
