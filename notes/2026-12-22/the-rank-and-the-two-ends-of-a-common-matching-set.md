# The rank and the two ends of a common matching set

## A finite rank obstruction

Take nonzero elements $`v_i`$ of an abelian group indexed by a finite nonempty set $F$. For $M\subseteq F$ and target $i\in F$, retain each position of $`M\setminus\{i\}`$ independently with probability $1/q$, $q\ge1$. Write $A$ for the resulting mask, $`\mu_A`$ for the law of the sum of fair bits on it, and

```math
       \delta_i=\mathbb E_A\|\mu_A-\mu_A(\cdot-v_i)\|_{\rm TV},
                      \qquad \delta=\max_{i\in F}\delta_i.
```

These are the [mean unmatched fractions](a-common-set-of-positions-for-matching-every-power.md#the-finite-matching-experiment), with one choice of $M$ for all targets.

On a set $I$ let $`W_I`$ be the space of real vectors $w$ such that the reading $`\sum_{j\in I}w_j B_j`$ on binary words is determined by their group sum. Thus $`R_I=\dim W_I`$ is the codimension of the real span of the binary collisions. It can be computed from the partition alone.

**Theorem.** If $`0<\delta<1`$ then

```math
       R_F\le R_M,\qquad
       |M|\ge R_M\left(1+\frac q3(\delta^{-2}-1)\right).
                                                                    \tag{1}
```

If $\delta=0$ then $`R_F=R_M=0`$, as follows from (4) below. As $\delta\to0$ through positive values one has the sharper estimate

```math
       \boxed{\displaystyle |M|\ge
              (2/\pi-o(1))\,q R_M/\delta^2 .}                        \tag{2}
```

More generally, for **every** $`w\in W_F`$ one has

```math
       \boxed{\displaystyle
        \sum_{j\in M} w_j^2\ge
           (2/\pi-o(1))\,q\delta^{-2}\max_{i\in F}w_i^2 .}           \tag{3}
```

The errors are uniform. The constant in (2) and (3) is sharp even in cyclic groups. Take $n$ identical steps of order greater than $n$, $M=F$, $q=1$. The rank is one, the constant vector is a reading, and the unmatched fraction is the largest atom of the binomial law with $n-1$ trials, asymptotic to $\sqrt{2/(\pi n)}$.

### A real observation of an arbitrary target

For each $i\notin M$ at least one mask has a matched pair, since $`\delta_i<1`$. Hence every $`w\in W_F`$ has $`w_i`$ equal to a fixed signed combination of its entries in $M$. Restriction to $M$ is injective and takes values in $`W_M`$, proving the first inequality of (1).

Take $`w\in W_F`$ with $`\max_i|w_i|=w_i=1`$ at a chosen maximizing site $i$, changing sign and scale if needed. The same argument works for $`w\in W_M`$ if the maximizing site is taken in $M$. With the mask known, the real sum $`X=\sum_{j\in A}w_j B_j`$ and its translate by one are images of the two group laws under the **same** map. Indeed the two laws use binary words with the target bit fixed to zero or one. Thus their total variation is a lower bound on the group distance.

For any real random variable $X$ with variance $V$, the distance $d$ to its translate by one is at least the mass of any half-open interval of length one, by testing a half-line. Adding an independent uniform variable on $[-1/2,1/2]$ gives density at most $d$ and variance $V+1/12$. A density bounded by $d$ has variance at least $1/(12d^2)$, by filling the interval of length $1/d$ closest to its mean. Apply this conditionally on $A$ and use Jensen. Writing $`L=\sum_{j\in M\setminus\{i\}} w_j^2`$, we get

```math
                   \delta_i\ge(1+3L/q)^{-1/2}.                       \tag{4}
```

If $\delta\to0$ then $L/q\to\infty$. Under the joint mask and bit law the centered sum

```math
       Z=\frac{2X-\sum_{j\in A}w_j}{\sqrt{L/q}}
```

converges in distribution to a standard normal. Its independent summands have total variance one and are bounded by $1/\sqrt{L/q}$. For a smooth nondecreasing function $g$ taking values in $[0,1]$ with compactly supported derivative, use $g(Z)$ as test, including the mask in the observation. Translation by one adds $2/\sqrt{L/q}$ to $Z$. Thus

```math
       \liminf \delta_i\sqrt{L/q}\ge 2\mathbb E g'(G),
                       \qquad G\sim N(0,1).
```

Taking derivatives of integral one supported arbitrarily close to zero proves $`\delta_i\sqrt{L/q}\ge\sqrt{2/\pi}-o(1)`$. This proves (3) by normalization. The argument holds along every sequence of choices of maximizing vectors and indices.

For (1) and (2), let $P$ be projection onto $`W_M`$, take $i$ with maximal diagonal $`\ell=P_{ii}`$ and $`w=Pe_i/\ell`$. If $`R_M=0`$ there is nothing to prove. Otherwise $`\ell\ge R_M/|M|`$, $`w_i=1`$, and $`|w_j|\le1`$ by Cauchy–Schwarz for the projection. Now $L=1/\ell-1$. Use (4) and its asymptotic improvement.

## Implications at the endpoints of a slow word

Take $F=[0,n)\cap\mathbb Z$, an $n$-bit prime $p$, and $`v_i=x^i`$ with $x$ of order at least $n$. Let $Y$ be the binary sums on $F$, $`s=(\ln|Y|)/n`$, and $`h_n`$ the least positive log Mahler measure of an algebraic unit of degree at most $n$. Assume

```math
           s\to0,\qquad s/h_n\to1,\qquad qs\to0 .
```

The [sharp endpoint theorem (1)–(2)](the-sharp-unmatched-fraction-at-an-endpoint.md#matching-one-step-or-a-whole-interval) identifies the optimal maximum error as $(2/\sqrt\pi+o(1))\sqrt{qs}$. Suppose $M$ attains this to first order. Then (2)–(3) give

```math
       |M|\ge (1-o(1))\frac{R_F}{2s},\qquad
        \sum_{j\in M}|w_j|^2\ge (1-o(1))\frac{\|w\|_\infty^2}{2s}
                                  \qquad (w\in W_F).                 \tag{5}
```

Whenever every binary collision in the prime field lifts to equality at an algebraic unit $\alpha$, any real linear functional on the embedding space evaluated at the powers of $\alpha$ lies in $`W_F`$. In particular, if its degree $d$ is at most $n$, then $`R_F\ge d`$ and the powers in $M$ span the field over $\mathbb Q$, by the restriction argument in (1). This applies at the [regular original dyadic minima](../2026-12-21/a-larger-range-for-the-box-of-middle-powers.md#summing-at-the-original-minima) under failure of uniform growth. Merely reducing a root to $x$ does not justify this use of the rank.

### The energy that must be retained at both ends

For the following assertion an exact lift of the partition is unnecessary. Use the [unit and weights in (4) of the endpoint proof](the-sharp-unmatched-fraction-at-an-endpoint.md#a-linear-observation-of-the-endpoint-sign). Count positions $j$ from the left for that lifted unit $\alpha$ and from the right for $\alpha^{-1}$. For each choice let $M'$ be the offsets of $M$ in this ordering. With $H\sim s$ the log measure, put

```math
     \rho=1-e^{-2H},\qquad d_j=\rho w_j^2\quad(j\ge0),\qquad
                 e_M=\sum_{j\in M',\ j>0} d_j .
```

Here $`w_0=1`$, $`|w_j|\le1`$ and $`\sum_{j\ge0}d_j=1`$. Each distribution has mass $1-o(1)$ before any fixed positive fraction of $n$. Indeed the variance calculation before (5) of the endpoint proof at length $m=\lfloor c n\rfloor$ gives $`2qs(1+q^{-1}\sum_{1\le j<m} w_j^2)\to1`$.

For an arbitrary $M$, along every subsequence on which $`e_M\to e`$ one has

```math
        \liminf\frac{\delta_{\rm end}}{2\sqrt{qs/\pi}}
                      \ge \frac1{\sqrt e},                           \tag{6}
```

interpreting the right side as infinity for $e=0$. Consequently every asymptotically optimal $M$ satisfies $`e_M\to1`$ at **both** ends, with the two required energies lying in disjoint end windows up to $o(1)$.

Here are details for (6), since the native real reading need not be determined by the prime sum. Divide by the endpoint weight and, in the chosen order, let $A$ be the retained mask on $`M'\setminus\{0\}`$. Independently sample the remaining positive offsets with the same retention probability to obtain $B$. Write $`Y_A,Y_B`$ for the independent native sums conditional on the masks, $\pi$ for reduction, and $\lambda=\sqrt{2qs}$. For a mask $C$ define

```math
          a_C(y)=\lambda\left(2L(y)-\sum_{j\in C} w_j\right),
```

where $L$ is the real linear functional from the endpoint proof. For $C=A\cup B$, the [prime statistic in (6) of that proof](the-sharp-unmatched-fraction-at-an-endpoint.md#from-the-sign-to-the-interval-of-translates) approximates $`a_C(Y_A+Y_B)`$ in probability from $C$ and $`\pi(Y_A+Y_B)`$.

The same approximation holds when the argument $`Y_A+Y_B`$ is translated by an integer $k$ with $k\lambda\to t>0$ fixed. To see this, the translated joint law of mask and native sum gives probability $o(1)$ to every event of probability $o(1)$ under the original law. On $`|a_C(y)|\le R`$ this follows from (7) there, since the exponential factor is bounded for fixed $R,t$ and the summed error is $o(1)$. Outside this region the translated probability can be made arbitrarily small by increasing $R$, by the second moment bound and $`a_C(y+k)=a_C(y)+2k\lambda`$.

When testing the prime laws for the pair of shifts $0,k$, we may supply the same independent auxiliary observation $`(B,Y_B)`$ to both. Compute the full-mask prime statistic after adding $`\pi Y_B`$, and subtract $`a_B(Y_B)`$. Under the two laws the results are within $`o_{\Pr}(1)`$ of $`a_A(Y_A)`$ and $`a_A(Y_A)+2k\lambda`$ respectively. The first of these native variables converges to $N(0,e)$, by its variance $`2s\sum_{j\in M',j>0}w_j^2\to e`$ and independent summands bounded by $\lambda$. For $e=0$ it converges to zero.

Writing $\Phi$ for the standard normal distribution function, a half-line test at $t$ gives a limiting lower bound $2\Phi(t/\sqrt e)-1$ on the mean pair distance, or one for $e=0$. The triangle inequality bounds that distance above by $`k\delta_{\rm end}`$. Divide by $k$ and let $t\downarrow0$ after taking the limit to prove (6).

## Where the retained positions must lie

The distributions $`d_j`$ have a useful one-sided bound. Set $`t_j=\sum_{l\ge j}d_l`$. Then

```math
             d_j\le \rho t_j,\qquad
             \sum_{j\in E}d_j\le 1-e^{-2H|E|}                        \tag{7}
```

for any finite set $E$ of offsets. Indeed let $`u_j`$ be the column of contracting conjugates to power $j$, $`R=\sum_{j\ge0}u_j u_j^*`$ and $`b_j=R^{-1/2}u_j`$. The endpoint proof gives $`\|b_0\|^2=\rho`$, $`w_j=b_0^*b_j/\rho`$. Also $`\sum_l b_l b_l^*=I`$. To compute $`t_j`$, write $`b_{j+1}=C b_j`$ so $`CC^*=I-b_0b_0^*`$. Then

```math
 t_j=\rho^{-1}\sum_{l\ge j}|b_0^*b_l|^2
          =\rho^{-1}\|(C^*)^j b_0\|^2 .
```

Since $`|b_0^*b_j|=|b_0^*(C^*)^j b_0|`$, Cauchy–Schwarz gives the first bound. In the increasing order of $E$ each added mass is at most $\rho$ times the unselected mass so far, proving the second. Thus even inside **each** fixed positive end fraction the number of selected positions times $s$ must tend to infinity for an optimal $M$.

### Many offsets with an exact lift

Assume now the binary collisions lift exactly at the unit used above, and that $M$ attains the optimal maximum error to first order. Extend the indicator of $M'$ by zero to all nonnegative integers. Put $`p_j=\|b_j\|^2/\rho`$, so $`p_0=1`$ and $`p_j`$ is nonincreasing. For every $1\le r\le n$ satisfying $`p_{r-1}=1-o(1)`$,

```math
        \boxed{\displaystyle
          \sum_{l\ge0}d_l\,
             \frac{|M'\cap[l,l+r)|}{r}\longrightarrow1 .}             \tag{8}
```

Thus an interval beginning at a random offset of law $`d_l`$ must have density tending to one in probability. This holds at both ends and includes every $r=o(1/s)$ since the smallest squared singular value of $C$ is $1-\rho$.

To prove it, for $`0\le j<r`$ the sequence $`g_l=\boldsymbol 1_{l\ge j}w_{l-j}`$ on the nonnegative integers has squared norm $1/\rho$. Its orthogonal projection on the space of contracting sequences $`l\mapsto c^*b_l`$ is

```math
                 f_l=\rho^{-1} b_0^*(C^*)^j b_l
```

because $`\sum_{l\ge j} b_l b_{l-j}^*=C^j`$. Its squared norm is $`\rho^{-2}\|C^j b_0\|^2=p_j/\rho`$ and $`f_j=\rho^{-1}\|C^j b_0\|^2=p_j`$. The values are real by conjugate pairing. Their restriction to the word belongs to $`W_F`$ by the exact lift, also in the reversed ordering after rescaling. Thus (5) implies

```math
         \rho\sum_{l\in M'} |f_l|^2
               \ge (1-o(1))\frac{\rho}{2s}p_j^2=1-o(1).
```

Since $`\rho\|f-g\|_2^2=1-p_j=o(1)`$, the same lower bound holds with $g$ in place of $f$. Equivalently $`\sum_{l\ge0} d_l\boldsymbol 1_{M'}(l+j)=1-o(1)`$ uniformly over $`j<r`$. Average over these offsets to get (8).

### Substitutions and separated residue classes

Suppose the minimal polynomial is $`P_0(T^a)`$. For each contracting root $\gamma$ of $`P_0`$ the lifted conjugates are the $a$ roots of $z^a=\gamma$. Their sequences span, by finite Fourier inversion, the sequences supported on a single residue class $j$ modulo $a$ with entries $\gamma^k$ at $j+ka$, $`0\le j<a`$. Thus the space of contracting sequences is the orthogonal direct sum of $a$ copies of the corresponding space for $`P_0`$. The log measure of $`P_0`$ is also $H$. As $`\|b_j\|^2`$ is the diagonal of this projection and $`\rho w_l`$ its first row, we have $`p_j=1`$ for $`0\le j<a`$, and $`d_l=0`$ unless $a\mid l$. In particular $r=a$ is available in (8).

In fact the estimate before averaging in the proof of (8) shows that **every** residue class must receive unboundedly many multiples of $1/s$ positions, uniformly in the class, inside either end fraction. For each $`0\le j<a`$ one has $`\sum_k d_{ka}\boldsymbol 1_{M'}(ka+j)=1-o(1)`$ uniformly. Concentration and $`d_0=\rho=o(1)`$ force $a=o(n)$, so restricting $ka+j$ to a fixed positive end fraction still leaves mass $1-o(1)$. Now apply (7) to the retained multiples $ka$. In particular
```math
                            s|M|/a\longrightarrow\infty .
```

If $`P_0`$ has just one contracting root $\gamma$, then $`|\gamma|=e^{-H}`$ and projection on the single sequence $`(\gamma^k)_{k\ge0}`$ gives $`d_{ka}=\rho e^{-2Hk}`$. For every fixed $B>0$ the masses at $ka$ for $0\le k\le B/H$ are at least $\rho e^{-2B}$. Hence **each of the two end intervals of length $\lfloor Ba/H\rfloor$ has density $1-o(1)$ in $M$**, when the same one-root assumption holds in both directions. These lengths are $o(n)$ by the preceding concentration of $`d_l`$ before every positive fraction of $n$. The conclusion includes the case of a Salem unit with $a=1$.

The rank and energy conditions restrict how a common set can achieve the sharp error. They leave open the uniform exponential lower bound for ordinary binary sums.
