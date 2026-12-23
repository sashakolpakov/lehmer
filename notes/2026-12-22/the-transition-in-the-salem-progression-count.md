# The transition in the Salem progression count

Fix a Salem number $`1<\beta<\sqrt2`$ of degree $d$ and put $H=\ln\beta$, $\nu=d-2$. For a nonempty finite set $I$ of nonnegative integers write

~~~math
     S_\beta(I)=\ln\left|\left\{\sum_{i\in I}b_i\beta^i:
                                 b_i\in\{0,1\}\right\}\right| .
~~~

The [fixed-number interval estimate (2)](binary-sums-in-every-neutral-direction.md) gives

~~~math
       S_\beta([0,m))=mH+\nu\ln m+O_\beta(1).
~~~

The [real separation and long run proofs](the-least-slow-span-at-a-salem-number.md#separation-on-real-powers) use the interval estimate on a longest run and constants that may depend on $\beta$. Each nonempty gap still costs at least $H$ since $\ln 2-H\ge H$. Thus the gap bounds and the least span formula in that note hold with $`O_\beta(1)`$ errors.

Call $I$ slow if $`S_\beta(I)\le w|I|`$, where $w=H+\epsilon$. Put $A=\ln(1/\epsilon)$ and let $L$ be the least span $\max I-\min I$ of a slow set. By [the least span estimate (3)](the-least-slow-span-at-a-salem-number.md#approaching-the-limiting-rate),

~~~math
           \epsilon L=\nu(A+\ln A+O_\beta(1)).
~~~

Take $\epsilon\downarrow0$, $L=o(n)$ and a prime $`n<q<2n`$. Write $`N_q(t,w)`$ for the number of nonzero steps $a\bmod q$ for which some translate of $a[0,t)$ modulo $q$ contains a slow set $I\subseteq[0,n)$. In this note the missing fraction of the cycle is comparable with $\epsilon$. More precisely, take integers $t$ with

~~~math
           \delta=1-t/q,\qquad \delta/\epsilon\longrightarrow c>0,
                  \qquad \gamma=cH.
~~~

## The count

For $\gamma>1$ and $x>0$ put

~~~math
    F_\gamma(x)=(1-\{x\})
              \left(1-\gamma\frac{\lfloor x\rfloor}{x}\right)_+ ,
         \qquad F_\gamma(0)=1,
         \qquad \mathcal I(\gamma)=\int_0^\infty F_\gamma(x)\,dx .
~~~

Here braces mean fractional part and $`z_+=\max(z,0)`$.

**Theorem.** If $\gamma>1$ then

~~~math
    \boxed{\displaystyle
           N_q(t,w)\sim\frac{12}{\pi^2}\frac{q}{\delta L}
                                        \mathcal I(\gamma).}          \tag{1}
~~~

For $`\gamma<1`$ every step works for all sufficiently small $\epsilon$. For $\gamma=1$,

~~~math
              \frac{\delta L}{q}N_q(t,w)\longrightarrow\infty .
                                                                      \tag{2}
~~~

The integral in (1) is a finite sum. On $`0\le x<1`$ the graph is $1-x$. In each further unit interval $[j,j+1)$ it contributes only on $`\gamma j<x<j+1`$. Thus $\mathcal I(\gamma)=1/2$ for $\gamma\ge2$. As $\gamma$ decreases below two the extra intervals count steps whose slow sets can tolerate forced omissions. In fact

~~~math
        \mathcal I(1+h)=\frac16\ln(1/h)+O(1)
                              \qquad (h\downarrow0).                  \tag{3}
~~~

Indeed, writing $x=j+u$ for $j\ge1$, the integral on that unit interval is

~~~math
         \int_0^1\frac{(1-u)(u-hj)_+}{j+u}\,du
             =\frac{(1-hj)_+^3}{6j}+O(j^{-2}).
~~~

Summation to $j\le1/h$ gives (3). With (1) proved, (2) follows by monotonicity in $t$. Compare with $t'=\lfloor q(1-(1+h)\epsilon/H)\rfloor$ for any fixed $h>0$, obtaining a lower limit at least $12\mathcal I(1+h)/(\pi^2(1+h))$, and then let $h$ decrease. The [last section](#a-logarithmic-asymptotic-as-the-mean-tends-to-zero) proves an asymptotic equivalent at $\gamma=1$ under additional scale assumptions.

For $`\gamma<1`$ average over translations for each fixed step. Some translate contains at least $(1-\delta)n$ positions in $[0,n)$. The [interval count](the-least-slow-span-at-a-salem-number.md#binary-sums-on-an-arbitrary-finite-set) gives

~~~math
       S_\beta([0,n))\le nH+\nu\ln n+O_\beta(1)
                           \le (H+\epsilon)(1-\delta)n ,
~~~

since $\ln n=o(\epsilon n)$ by $n/L\to\infty$ and $\ln L\sim A$. All the contained positions together are slow.

We next prove (1), assuming $\gamma>1$.

## A necessary inequality on one interval

Write $b=a^{-1}\bmod q$. A translate of the progression corresponds to a choice of integer $v$. Its available positions $i$ are those with $v+bi\bmod q$ in $[0,t)$. Call each unavailable position a hole. We first reduce a slow set of arbitrary size to a single interval where the number of holes is constrained.

Take $`G=\lceil C_\beta A\rceil`$, with $`C_\beta H>2d`$, and $P=\lceil A^3/\epsilon\rceil$. Discard steps for which two holes at distance at most $G$ are possible for some $v$. For these steps $`\|hb/q\|\le\delta`$ for some $1\le h\le G$, where the norm is distance to the nearest integer. Since $q$ is prime, this costs at most

~~~math
             O(G(\delta q+1))=o\left(\frac{q}{\delta L}\right)
~~~

steps, using $`G\delta^2 L=O_{\beta,c}(\epsilon A^2)`$ with $c$ fixed and $\delta q\to\infty$.

Take a slow set for a remaining step. Delete its positions in $G$ consecutive residue classes modulo $P$, choosing a cyclic shift that deletes a fraction at most $G/P$ by averaging. Cut the remaining set at every gap of at least $G$ missing positions, including the gaps created by the deletion. Each piece lies in an interval of length at most $P$. Distinct sums on each piece combine injectively. In units of its lowest occupied power, a nonzero difference on the highest differing piece has magnitude at least $P^{-(d-1)}$, by the integral norm and the bound $P$ at every other conjugate. All lower pieces together can change this difference by at most $\beta^{-G}/(1-\beta^{-1})$, which is smaller since $\ln P\sim A$.

The sum of the log counts on the pieces is therefore at most the original log count. Some nonempty piece $J$ of size $m$ satisfies

~~~math
      S_\beta(J)\le (H+\epsilon')m,\qquad
      \epsilon'=\frac{H+\epsilon}{1-G/P}-H
                         =\epsilon+O_\beta(\epsilon/A^2).
~~~

Let $`[i_0,i_0+R)`$ be the shortest integer interval containing $J$. Write $Z$ for the number of holes there and $g$ for the number of gaps between consecutive runs of $J$. The [gap estimates (1)](the-least-slow-span-at-a-salem-number.md#binary-sums-on-an-arbitrary-finite-set) give

~~~math
     \epsilon'm\ge W(J)\ge Hg,\qquad
     \epsilon'm\ge W(J)+\nu\ln\frac{m}{g+1}-O_\beta(1),
~~~

where a gap of $r$ missing positions contributes $\min(rH,\ln2-H)$ to $W$. As in the [lower bound for the least span](the-least-slow-span-at-a-salem-number.md#approaching-the-limiting-rate), every such piece has $\epsilon'm\to\infty$. In detail, the integer count is at least $\lceil\beta^m\rceil>\beta^m$ since $\beta^m$ is a unit greater than one. This excludes bounded sizes, and the bound $`\epsilon'm\ge\nu\ln m-O_\beta(1)`$ gives the claim. Thus $`g+1=O_\beta(\epsilon m)`$.

Each gap has fewer than $G$ missing positions and contains at most one hole. Its cost is at least $H$ if it contains a hole. Hence $W(J)\ge HZ$, and $m\le R-Z$ yields the necessary inequality

~~~math
      \boxed{\displaystyle
             \epsilon'R-(H+\epsilon')Z\ge\nu A-O_\beta(1).}         \tag{4}
~~~

## Counting holes along an approximate rational direction

Let $K=A^{1/4}$ and $`B=\lfloor K/\delta\rfloor<q`$. Circular pigeonholing among $0,b,\ldots,Bb$ modulo $q$ gives, after reversing the progression if needed and dividing out a common factor,

~~~math
         kb=u q+s,\qquad 1\le k\le B,\qquad
         0\lt s\le q/(B+1),\qquad (u,k)=(s,k)=1 .
~~~

The last coprimality uses primality of $q$. A translate of a progression is also a translate of the progression with the opposite step. We use the corresponding choice of $v$ after reversal. Set

~~~math
           D=q/s,\quad x=k\delta,\quad j=\lfloor x\rfloor,\quad
           \lambda=1-\{x\},\quad
           f(z)=j+\mathbf1_{\{\{kv/q+z/D\}\ge\lambda\}} .
~~~

Here $k/D\le1$. For any interval of integer positions $`[i_0,i_0+R)`$ the hole count satisfies

~~~math
      \boxed{\displaystyle
         Z=\frac1k\int_{i_0}^{i_0+R}f(z)\,dz
                        +O(1+k\delta+R/D).}                         \tag{5}
~~~

To prove this, at each real $z$ take the grid of $k$ points

~~~math
          \frac vq+\frac{u h}{k}+\frac{z}{kD}\pmod1,
                       \qquad 0\le h\lt k .
~~~

The hole arc is $E=[1-\delta,1)$. The grid, sorted around the circle starting at zero, has points $`(h+\{kv/q+z/D\})/k`$. Exactly $f(z)$ of them are in $E$.

Split the interval into blocks of $k$ consecutive integers followed by a possible shorter block. At each $z$ in a full block, match the point indexed by $h$ in the original grid to the actual time at the position $i\equiv h\bmod k$ in that block. Their distance around the circle is at most $1/D$. The error between the block count and $f(z)$ is bounded by the grid count in the $1/D$ neighborhoods of the two endpoints of $E$. Average this inequality over each full block. The boundary count is periodic in $z$ with period $D$ and its mean is at most $4k/D$, since over a period the grid slides by one grid spacing. By nonnegativity the integrated error over all full blocks, divided by $k$, is $O(1+R/D)$. The last block costs $O(1+k\delta)$ for both counts, by comparison with the grid on the enlarged arc and $k/D\le1$. This proves (5) for any such representation with $k/D\le1$.

## Optimizing over the interval

In (4) use (5), weaken the coefficient of $Z$ to $H$, and use $k\delta\le K=o(A)$ and $1/D\le\delta/K=o(\epsilon)$. With $`\epsilon_*=\epsilon'+C\delta/K\sim\epsilon`$ for a sufficiently large fixed $C$, this gives

~~~math
            \int_{i_0}^{i_0+R}
                      \left(\epsilon_*-\frac Hk f(z)\right)dz
                            \ge \nu A-o(A).                         \tag{6}
~~~

The integrand has period $D$ and negative mean $`\epsilon_*-H\delta`$. Put $`\gamma_*=H\delta/\epsilon_*`$, which tends to $\gamma>1$. On the part of a period of length $(1-\lambda)D$ with $f=j+1$ the integrand is negative. On the remaining part its value is $`\epsilon_*(1-\gamma_*j/x)`$. Removing full periods can only increase the integral. In the remaining interval of length below $D$ at most $\lambda D$ can contribute positively. Thus (6) forces

~~~math
           \epsilon_* D F_{\gamma_*}(x)\ge\nu A-o(A).
~~~

In particular $x$ stays bounded because $`F_{\gamma_*}(x)>0`$ requires $`j<1/(\gamma_*-1)`$. Since $`|F_{\gamma_*}(x)-F_\gamma(x)|\le|\gamma_*-\gamma|`$ and $\epsilon L\sim\nu A$, every counted step outside the discarded set is of the form

~~~math
        a=\pm k/s\bmod q,\qquad (k,s)=1,\qquad
        x=k\delta=O_{\beta,c}(1),\qquad
        y=\frac{sL}{q}\le F_\gamma(x)+o(1).                          \tag{7}
~~~

All error terms here are uniform in the step and the translate.

## Realizing the interior and counting the steps

Fix $`0<\eta<1`$ and take any coprime positive integers $k,s$ with

~~~math
              y=sL/q\le F_\gamma(k\delta)-\eta .
~~~

Take $a=k/s\bmod q$, so $kb=uq+s$ for some integer $u$ coprime to $k$. We have $`x=k\delta=O_{\beta,c}(1)`$ and $D=q/s\ge L$, hence $k/D=o(1)$. With $j,\lambda$ as before let

~~~math
      \alpha=1-\gamma j/x,\qquad
      R=\left\lceil\frac{(1+\eta/2)L}{\alpha}\right\rceil .
~~~

Here $`\lambda\alpha=F_\gamma(x)\ge\eta`$ and $\alpha\ge\eta$. In particular $`R=O_\eta(L)<n`$. Also $R\le\lambda D$ for small $\epsilon$, since

~~~math
         (1+\eta/2)y\le(1+\eta/2)(F_\gamma(x)-\eta)
                                         \le F_\gamma(x)-\eta/2 .
~~~

Choose $v=0$. On $[0,R)$ the function $f$ equals $j$ throughout. By (5), $`Z=jR/k+O_{\beta,c}(1)`$. Therefore

~~~math
     \epsilon R-(H+\epsilon)Z
       =\epsilon R(\alpha+o(1))+O_{\beta,c}(1)
       =(1+\eta/2+o(1))\nu A .
~~~

This exceeds $`\nu\ln R+O_\beta(1)`$ because $`\ln R=A+O_{\beta,\eta}(\ln A)`$. The log count on all $R-Z$ available positions is bounded above by the full interval count $`HR+\nu\ln R+O_\beta(1)`$, so these positions form a nonempty slow set. Reversal realizes the negative step as well.

The signed reduced fractions in these bounded $x,y$ ranges are distinct modulo $q$. The sum of any two cross products is $`O_{\beta,c}(q/(\delta L))=o(q)`$, so congruence implies equality over the rationals. In the rescaled coordinates $(k\delta,sL/q)$ the number of coprime positive pairs in a fixed bounded region of the positive quadrant with boundary of area zero is

~~~math
           \frac{q}{\delta L}
                     \left(\frac6{\pi^2}\mathop{\mathrm{area}}+o(1)\right).
~~~

Indeed both mesh sizes tend to zero. For each fixed common divisor $r$ the count of pairs divisible by $r$ is given by the Riemann sum on the grid with both mesh sizes multiplied by $r$. In Möbius inversion the tail beyond $M$ costs $`O(\sum_{r>M}r^{-2})`$ after normalization by $q/(\delta L)$, by bounding with a rectangle from the origin.

Apply this count to the lower region $`0<y\le F_\gamma(x)-\eta`$ and to the upper region $`0<y\le F_\gamma(x)+\eta`$ inside a fixed rectangle containing (7) and the support of $`F_\gamma`$ along the horizontal axis. Double for the signs, include the negligible discarded steps and let $\eta$ decrease to zero. This proves (1).

## A logarithmic asymptotic as the mean tends to zero

The divergence in (2) can be quantified over a range that includes rounding the threshold to the nearest whole position. Suppose $\gamma=1$. Use the actual missing fraction to set

~~~math
       T=q/L,\qquad h=\frac{H\delta}{\epsilon}-1,\qquad
       X=\min(T,1/h_+),\qquad h_-=\max(-h,0)
~~~

with $1/0=\infty$. Here $h\to0$ and $X\to\infty$. If $X=o(A)$ and $`Th_-\to0`$, then

~~~math
     \boxed{\displaystyle
          N_q(t,w)\sim\frac{2}{\pi^2}\frac{q}{\delta L}\ln X .}       \tag{8}
~~~

In particular, for $t$ the nearest integer to $q(1-\epsilon/H)$ and $T=o(A)$, one has $`T|h|=O(1/A)`$ and $X=T$. The count then involves $\ln(q/L)$.

To prove (8), keep $x=k\delta$, $y=s/T$ and use the same definition of $`F_1`$ as for $`F_\gamma`$ with $\gamma=1$. We bound the counted fractions between two regions of the form

~~~math
         0\lt x\le3X,\qquad \frac{b_0}{X}\le y\le a_0 F_1(x)
                                                                  \tag{9}
~~~

with fixed $`a_0>0`$ and $`b_0\ge0`$.

For necessity we may discard the same negligible set of steps as in (4). Take $K=\sqrt{AX}$ in the rational approximation. Then $X=o(K)$, $K=o(A)$ and $K/\delta=o(q)$. We again have (6), with $`\epsilon_*/\epsilon=1+O_\beta(1/K)`$.

If $X=T$, replacing $`\epsilon_*`$ by $H\delta$ in (6) costs at most

~~~math
           O_\beta\big(\epsilon q(1/K+h_-)\big)=o(A)
~~~

because $R\le q$ and $\epsilon L\sim\nu A$. The new integrand has mean zero, so removing whole periods leaves its integral unchanged. The remaining integral is at most $`H\delta D F_1(x)`$. Consequently $`y\le(1+o(1))F_1(x)`$. Since $y\ge 1/T$ and $`F_1(x)\le 1/x`$, this implies $x\le3X$.

If $`X<T`$, we have $h=1/X$ and $`\gamma_*=H\delta/\epsilon_*\ge1+1/(2X)`$. The negative mean argument following (6) gives $x\le 2X+1$ and $`y\le(1+o(1))F_{\gamma_*}(x)\le(1+o(1))F_1(x)`$. Thus for every fixed $`0<\eta<1`$ the upper region in (9) can use $`a_0=1+\eta`$, $`b_0=0`$.

For sufficiency use $`a_0=1-\eta`$, $`b_0=10/\eta`$. Any coprime pair here has $`D=L/y\le XL/2\le q/2<n`$ and $k/D=xy/(\delta L)=o(1)$. Use $v=0$ and $R=\lfloor\lambda D\rfloor$. Since $`\lambda\ge F_1(x)\ge y`$, we have $R\ge L-1$. Equation (5) gives $Z=jR/k+O(1+X)$. The resulting surplus satisfies

~~~math
 \begin{aligned}
        \epsilon R-(H+\epsilon)Z
          &=\epsilon D\left(F_1(x)-\lambda(h+\delta)j/x\right)
                                        +O_\beta(1+X)
          \\ &\ge \epsilon L\left(\frac1{1-\eta}-\frac{\eta}{5}\right)
                                                -o(A).
 \end{aligned}
~~~

Indeed $h+\delta\le 2/X$ for small $\epsilon$, and $y\ge10/(\eta X)$. Also $`\ln R=A+O_\beta(\ln A)`$ since $R\le XL$. The surplus exceeds the required $`\nu\ln R+O_\beta(1)`$, proving sufficiency. The fractions in the upper region remain distinct with both signs, because every cross product is $O(Xq/(\delta L))=o(q)$.

Finally we count primitive pairs in (9) even when $T$ grows much faster than $X$. Put $`U(x)=(a_0 F_1(x)-b_0/X)_+`$. Then

~~~math
       \int_0^{3X}U(x)\,dx=\frac{a_0}{6}\ln X+O_{a_0,b_0}(1).
~~~

The subtraction changes the integral by at most $`3b_0`$, and the unit interval calculation for (3) applies at $h=0$. The total variation of $U$ here is $`O_{a_0}(1+\ln X)`$, since on $x=j+u$ with $j\ge1$ the function $`F_1(x)=u(1-u)/(j+u)`$ has derivative $O(1/j)$ and vanishes at both ends.

For a fixed integer $r\ge1$, count pairs whose coordinates $k,s$ are both divisible by $r$. At each positive multiple $x$ of $r\delta$ up to $3X$ the number of allowed $s$ is $TU(x)/r+O(1)$. The sum of the rounding errors is $O(X/(r\delta))$, and the error in replacing the sum of $U$ by its integral divided by $r\delta$ is $`O_{a_0}(1+\ln X)`$ by the variation bound. Since $X\le T$, the count is asymptotic to

~~~math
                  \frac{a_0 T}{6r^2\delta}\ln X .
~~~

Uniformly for all $r$, an upper bound follows from $`F_1(x)\le\min(1,1/x)`$. It is

~~~math
       \frac{a_0 T}{r}
          \sum_{1\le l\le 3X/(r\delta)}
                        \min\left(1,\frac1{lr\delta}\right)
         \ll_{a_0} \frac{T(1+\ln X)}{r^2\delta}.
~~~

This follows by summing separately below and above $1/(r\delta)$. Möbius inversion now gives the factor $6/\pi^2$ for coprimality. Doubling for signs and sending $\eta$ to zero proves (8).

As in [the least span result](the-least-slow-span-at-a-salem-number.md#the-profile-at-every-fixed-fraction), the count transfers unchanged to a root of the minimal polynomial modulo a prime $p$ with $`d\ln n+nH<\ln p`$. Every signed binary difference on the first $n$ powers nonzero at $\beta$ has nonzero absolute norm less than $p$. The fixed-number estimates leave a uniform positive lower bound for $H$ open.
