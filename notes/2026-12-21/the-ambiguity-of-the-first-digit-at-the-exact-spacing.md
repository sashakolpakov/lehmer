# The ambiguity of the first digit at the exact spacing

Use the [ordinary doubling experiment](from-two-disjoint-binary-shifts-to-the-first-repeated-sum.md). At bit length $n=2^j$ take an $n$-bit prime $p$ and a multiplier $x$ of order at least $n$ minimizing the size of

~~~math
   Y=\sum_{i=0}^{n-1}\{0,x^i\},\qquad
   S=\ln|Y|,\qquad s=S/n,\qquad
   \lambda=\ln p,\qquad K=\lambda/S .
~~~

Let $a$ be the first $1\le t\le n$ with $`|Y+2^t Y|=|Y|^2`$. When this spacing exists, put $q=2^a$. For independent uniform $`U_i`$ in the **distinct values** of $Y$ let

~~~math
 W_i=\sum_{h=0}^{i-1}q^h U_h,\qquad
 c_i=H(U_0\mid W_{i+1})/S,\qquad
 A(r)=(1-r)\sum_{i\ge0}c_i r^i\qquad(0\lt r<1).
~~~

Here $H(\cdot)$ is Shannon entropy in nats. We will estimate the uncertainty in the whole first digit, even for the most ambiguous observed sum.

## A summable bound before the transition

Suppose uniform exponential growth fails. Outside a set $\mathcal E$ of dyadic indices with $`\sum_{j\in\mathcal E}1/j<\infty`$, all minimizing pairs have a successful spacing $a$ and $K\to\infty$. Fix $`0<\epsilon<1`$. Put

~~~math
 D_j(\epsilon)=\max\frac{\ln\#\{u_0\in Y:
                   y=\sum_{h=0}^{k-1}2^{t_h}u_h
                   \ \text{for some }u_1,\ldots,u_{k-1}\in Y\}}{S},
~~~

where the maximum is over all minimizing pairs, all represented $y$, and all integer shifts with

~~~math
     0=t_0\lt t_1<\cdots\lt t_{k-1},\qquad
     t_{h+1}-t_h\ge a,\qquad t_{k-1}\le(1-\epsilon)Ka .
~~~

The one-digit list is allowed. Let $`\sigma_j`$ be the least native rate, the minimum of $`n^{-1}\ln|Y|`$ using nontorsion algebraic units in characteristic zero. For all sufficiently large $J$ we have

~~~math
 \boxed{\displaystyle
    \sum_{j\ge J,\ j\notin\mathcal E} D_j(\epsilon)
                  \ll \frac{\sigma_J^{1/3}}{\ln(1/\sigma_J)}.}         \tag{1}
~~~

In particular $`c_{\lfloor(1-\epsilon)K\rfloor}\le D_j(\epsilon)`$. The same bound holds for

~~~math
    \sup_{0\lt r<1}
       \left(A(r)-r^{\lfloor(1-\epsilon)K\rfloor+1}\right)_+ ,
~~~

by bounding the early coefficients by $`D_j(\epsilon)`$ and the rest by one. These estimates use the first successful spacing itself, without enlarging the gaps. They allow a small nonzero ambiguity at that spacing.

## Volume at the minimizing unit

Write $T=\ln(1/s)$. By the [degree estimates at the original minima](products-of-consecutive-binary-sums-up-to-the-prime-size.md#degree-estimates-on-the-original-minimizing-pairs) we may discard indices of finite reciprocal sum so that $`s=\sigma_j\to0`$ and every minimizing pair lifts to a nontorsion unit $\beta$ reducing to $x$, with minimal polynomial $P$, degree $d$ and log measure $h=\ln M(P)$ satisfying

~~~math
   h\sim s,\quad h\le s,\quad d\ln n=o(S),\quad
   K\ll(\ln n)^3,\quad
   d\ll n(\sigma_j-\sigma_{j+A_0})s^{1/3}/T                         \tag{2}
~~~

for an absolute integer $`A_0`$. Its native binary sums $`B_n`$ at width $n$ have the same labeled partition. By [regularity of the rates](a-larger-range-for-the-box-of-middle-powers.md#summing-at-the-original-minima) we can also assume $`s\le(1+\eta)h_n`$ for an arbitrarily small fixed $\eta>0$, where $`h_n`$ is the least log measure of a nontorsion unit of degree at most $n$. This costs another set of finite reciprocal sum.

Put $X=S-nh$. Use $`E_P(w)`$ for the log covolume of the first $w$ fitting shifts of $P$ less $wh$. By [the short-excess estimates (6)](a-larger-range-for-the-box-of-middle-powers.md#fitting-this-width-inside-a-word-of-small-excess),

~~~math
 E_P(n)\ll X,\qquad
 d\ll Xs^{1/3}/T,\qquad
 X\ll n(\sigma_j-\sigma_{j+1}).                                      \tag{3}
~~~

The last inequality uses the lower bound $`2n\sigma_{j+1}`$ for the log count at width $2n$ at this same unit. The constants here are uniform as $\eta$ decreases.

Let $`Z_m`$ denote the volume of $`\sum_{i<m}[0,1]\beta^i`$ in the power basis of $O=\mathbb Z[\beta]$. We need

~~~math
       d+\left|\ln Z_m-\ln|B_m|\right|\ll E,\qquad
       E=Xs^{1/3}/T,\qquad m=n,n+d .                               \tag{4}
~~~

Apply the [determinant comparison (3)–(4)](the-binary-support-at-the-width-of-the-determinant-excess.md#an-estimate-using-the-actual-determinant) with $u=h$ and $B=C X/d$ for a large fixed absolute $C$. We check the hypotheses, since an additive error independent of the decrease would cause a problem in (1). Write $`J_h=\ln(1/h)\sim T`$. Then $B\gg T s^{-1/3}$ by (3), so $`B\ge J_h\ln J_h`$ and $`J_h\le\kappa/h`$ for small $h$. Since $X\le\eta n h$, choose $\eta$ small after $C$ so that even the required fixed multiple of $dB/h$ is at most $n$. By monotonicity and (3),

~~~math
        E_P(\lfloor dB/h\rfloor)\le E_P(n)\le2dB.
~~~

The degree cutoff $`\max(d,\lceil C_2 dB h^{1/3}/J_h\rceil)`$ is at most $n$, so the least log measure through this cutoff is at least $`h_n\ge h/2`$. The comparison applies also to pure substitutions and costs

~~~math
       O\big(d+Xh+\sqrt{dXhJ_h}\big)=O(E)
~~~

by (3). This proves (4).

## One ideal recovers the whole first digit up to a short list

The [spacing estimates (3)–(4)](from-two-disjoint-binary-shifts-to-the-first-repeated-sum.md#where-the-first-successful-shift-lies) give existence of $a$ and $da\ln2=S+O(d\ln n)$. We improve the lower side to

~~~math
                    da\ln2\ge S-O(E).                               \tag{5}
~~~

Indeed the native set $`B_n+q B_n`$ has size at least $e^{2S}$ by directness after reduction. The zonotope at width $n$ contains the half-open unit cell in the power basis, since its generators include the first $d$ powers. The translates of this cell by the different native values are disjoint and lie in the dilation of that zonotope by $q+2$. Thus

~~~math
          2S\le\ln Z_n+d\ln(q+2)\le S+da\ln2+O(E)
~~~

by (4).

Consider any list in (1). The log norm bound for a nonzero native difference of the two weighted sums is

~~~math
       nh+d\ln n+d\ln k+d t_{k-1}\ln2
                  \le(1-\epsilon+o(1))\lambda
~~~

by (2), $k\le 1+K$ and $da\ln2\sim S$. Thus every equality lifts. In the lifted equality the difference of the first digits belongs to $q O$. Apply [the all-ideal estimate (1)](the-distribution-of-binary-sums-in-every-ideal-at-the-determinant-crossing.md#a-finite-estimate) with this one ideal, of log index $da\ln2$. In the notation there $`b_n=d+(\ln Z_{n+d}-\ln|B_{n+d}|)_+=O(E)`$ by (4). Every list of compatible first digits has log size at most

~~~math
                       (S-da\ln 2)_++O(E)\ll E .
~~~

It follows from (3) that

~~~math
  D_j(\epsilon)\ll
        (\sigma_j-\sigma_{j+1})\frac{\sigma_j^{-2/3}}{\ln(1/\sigma_j)} .
~~~

The function $v^{-2/3}/\ln(1/v)$ is decreasing in $v$ near zero. The native rates are eventually nonincreasing. Integrating over the intervals $`[\sigma_{j+1},\sigma_j]`$ gives (1).

## The entire Abel curve at the original spacing

Let $N$ have distribution function $`\Pr(N\le i)=c_i`$, and let $`N_0`$ take the adjacent integers $\lfloor K\rfloor,\lceil K\rceil$ with mean $K$. Recall the [exact identity (6)](from-two-disjoint-binary-shifts-to-the-first-repeated-sum.md#an-exact-abel-identity), which gives $\mathbb E N=K$ and $A(r)=\mathbb E r^N$. For the same good indices,

~~~math
 \boxed{\displaystyle
   \frac{W_1(N,N_0)}{K}+\sup_{0\lt r<1}|A(r)-\mathbb E r^{N_0}|
                 \ll \frac{d\ln n}{S}.}                            \tag{6}
~~~

Here $`W_1`$ is the infimum of the expected absolute difference over couplings. Thus the right side is $o(1)$, and even its maximum over all minimizing pairs has a finite sum with weights $1/j$. More precisely the weighted tail from $J$ is $`O(\sigma_J^{1/3}/\ln(1/\sigma_J))`$ by (2), since $\ln n=j\ln2$ and each interval of integration is used at most $`A_0`$ times.

To verify (6) let $i$ be either neighboring integer of $K$. The prime-field law of $`W_i`$ has entropy at least

~~~math
           H(W_i)\ge\min(iS,\lambda)-O(id\ln n).                     \tag{7}
~~~

In fact every native value allows at most $\exp(O(d\ln n))$ choices of the first digit by the first-digit ideal argument, since $E\le X\ll d\ln n$ by packing the native sums in the box with radii $`n\max(1,|\sigma\beta|^{n-1})`$. Subtract and divide by $q$ to repeat. Distinct native values above one residue number at most

~~~math
    C_0^d\max\{1,\exp(nh+d\ln n+d\ln i+(i-1)da\ln2)/p\}
~~~

by [ideal box packing](the-height-and-distribution-of-all-projection-slopes.md#two-volume-bounds). Indeed the differences belong to a prime above $p$ and the weighted sums have the indicated radii by geometric summation. Dividing the resulting multiplicity bound by $e^{iS}$ gives (7) from the largest atom.

The entropy increments give $`H(W_i)/S=\mathbb E\min(N,i)`$. Put $l=\lfloor K\rfloor$, $v=\lceil K\rceil$. Then

~~~math
   \mathbb E(l-N)_++\mathbb E(N-v)_+\ll Kd\ln n/S .
~~~

Clipping $N$ to $[l,v]$ costs this expected distance. Its clipped law differs from that of $`N_0`$ by a transportation cost equal to the absolute difference of their means, bounded by the same error. Thus the first bound in (6) follows with no rounding error. For the second use this coupling. The event $`N<K/2`$ has probability $O(d\ln n/S)$ since $`N_0\ge K-1`$. On $[K/2,\infty)$ the derivative of $r^x$ is bounded by $2/(eK)$ uniformly in $`0<r<1`$. This proves (6).

## A criterion with no exceptional indices to specify

For an absolute positive integer $l$, use at each minimizing pair the quantity

~~~math
     b_l=\max_y \frac{\ln\#\{u\in Y:y-u\in q Y_l(q)\}}{S},
      \qquad Y_l(q)=Y+qY+\cdots+q^{l-1}Y ,
~~~

where the maximum is over represented $y$. Assign one to both $`b_l`$ and $`c_l`$ if no spacing succeeds. Take the minimum over minimizing pairs and denote it by $`b_{l,j}`$. At each block $`2^h\le j<2^{h+1}`$ sum the smallest half of its $`b_{l,j}`$, with $h\ge1$.

**Uniform exponential growth holds if and only if these block sums have divergent total for some fixed $l$.** The same criterion holds using $`c_l`$ instead of $`b_l`$. Under growth $K$ is bounded, and $`1-c_l\le K/(l+1)`$ by monotonicity and the exact identity. Thus $`b_l\ge c_l\ge1/2`$ for a sufficiently large fixed $l$. Under failure each fixed $l$ is below $K/2$ eventually at every retained pair, so both quantities are bounded by $`D_j(1/2)`$. Since $\mathcal E$ has finite reciprocal sum, it occupies less than half of each sufficiently late block. The sum of the smallest half therefore costs at most the sum over retained indices, finite by (1).

This leaves open whether such ambiguity must occur. The estimate concerns the list of possible values, and does not show that the list eventually has size one.
