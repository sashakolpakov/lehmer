# A circle of zeros from two values of the energy polynomial

A single doubling ratio has an elementary upper bound with constant $4e$. We prove that the supremum in the sparse limit is either zero or exactly $4e$. The same dichotomy holds for the number of zeros in a disk. A strict saving in either bound would prove uniform exponential growth. No minimizing layer occurs in the tests.

## Two tests in the prime cycle

Take an odd prime $p$, $n=\lceil\log_2p\rceil$ and a multiplier $x$ of order at least $n$. Call a set of sites in $[0,n)$ successful if it can be split into two halves of equal cardinality having equal sums of powers of $x$ modulo $p$. For each even $l$ count ordered quadruples of successful $l$-sets satisfying

~~~math
       \mathbf1_A+\mathbf1_B=\mathbf1_C+\mathbf1_D
                              \quad\text{in }\mathbb Z^n .
~~~

Denote the count by $E_l$ and include $E_0=1$. Form

~~~math
  Z(z)=\sum_{l\ {\rm even}} E_l z^{2l},\qquad
  N(r)=\#\{\zeta:Z(\zeta)=0,\ |\zeta|\le r\}
~~~

with multiplicities. Use positive integers $j$ and define

~~~math
     B_j=\frac1j\log_2\frac{Z(2j/n)}{Z(j/n)},\qquad
     C_j=\frac{N(j/n)}{j}.
~~~

**Theorem.** Both quantities are at most $4e$ at every input. Take upper limits over eligible inputs with $j\to\infty$ and $j/n\to0$. Then

~~~math
       \boxed{\displaystyle
       \limsup B_j=\limsup C_j=
         \begin{cases}
          0,&\text{under uniform exponential growth},
          \\ 4e,&\text{if uniform exponential growth fails}.
         \end{cases}}                                                \tag{1}
~~~

Here growth means an absolute positive lower bound on $n^{-1}$ times the natural log of the number of distinct subset sums of the first $n$ powers, at every sufficiently large eligible input.

In particular it suffices to prove either of the following bounds throughout $j_0\le j\le\rho n$ for some fixed $j_0$ and $\rho>0$ at all sufficiently large eligible inputs,

~~~math
       \boxed{Z(2j/n)\le 1024^j Z(j/n)}
                  \qquad\text{or}\qquad
       \boxed{N(j/n)\le 10j}.                                         \tag{2}
~~~

The first inequality uses only integers after multiplication by $n^{2n}$. The two bounds remain open.

## Why the same constant occurs twice

Each sum vector fixes the doubled sites in both sets and has at most $4^l$ ordered representations. Thus $E_l\le4^l\binom nl^2$, and at $r>0$,

~~~math
       1\le Z(r)\le (1+2r)^{2n}\le e^{4nr}.
~~~

Write $T=4enr$, $b=\ln2$ and $h(s)=T^{-1}\ln Z(re^s)$. The function $h$ is convex by Hölder, $h(0)\ge0$ and $h(1)\le1$. Hence

~~~math
    h(b)-h(0)\le b(1-h(0))\le b.
~~~

For the zeros use the circular mean

~~~math
    J(s)=\frac1{2\pi T}\int_{-\pi}^{\pi}
              \ln|Z(re^{s+\mathrm i\theta})|\,d\theta
       =\frac1T\sum_\zeta\big(s-\ln(|\zeta|/r)\big)_+.                \tag{3}
~~~

The equality follows by factoring the polynomial with constant term one and taking the log mean of each linear factor. Thus $N(r)/T\le J(1)\le h(1)\le1$. This proves both upper bounds.

## Summing the individual layers

Write $\gamma$ for the [local cutoff at the prime](a-sharp-upper-bound-for-layer-energy-on-every-set-of-powers.md#an-estimate-at-every-prime). First suppose $\gamma$ stays bounded below. For every $r\to0$ with $nr\to\infty$,

~~~math
                         \ln Z(r)=o(nr).                             \tag{4}
~~~

Indeed for $K=2l>0$ we have

~~~math
      E_l r^K\le(4enr/K)^K.
~~~

At a maximizing summand one may assume $K\le4enr$ since the empty term is one. When $K/(nr)\to0$, this bound has log $o(nr)$. When $K/(nr)$ tends to a positive finite limit the [all-prime layer estimate (2)](a-sharp-upper-bound-for-layer-energy-on-every-set-of-powers.md#an-estimate-at-every-prime) gives $(E_l/\binom nl^2)^{1/K}\to0$, so the term tends to zero. There are only $O(1+nr)$ terms through $K\le8enr$ and the rest sum to at most a geometric tail with ratio $1/2$. This proves (4). The same argument works whenever $r/\gamma\to0$.

Under uniform growth $\gamma$ is bounded below. Indeed any sequence of units with log measure tending to zero would give [long reductions with vanishing growth rate](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#the-value-at-one-half). Now apply (4) at $2j/n$ and $ej/n$ to get the first line of (1).

For failure take those long prime reductions with log measure $H\to0$, $M=nH\to\infty$. Put

~~~math
               r_0=\frac{H}{2e\ln2},\qquad T_0=4enr_0=\frac{2M}{\ln2}.
~~~

We have the following Abelian estimate for each fixed real $s$, also for any argument tending to $s$,

~~~math
     \boxed{\displaystyle
       \lim\frac{\ln Z(r_0 e^s)}{T_0}
            =\begin{cases}
                0,&s\le0,
                \\ s,&0\le s\le1,
                \\ e^{s-1},&s\ge1 .
              \end{cases}}                                          \tag{5}
~~~

In fact when $K/T_0\to v\in(0,\infty)$ the [matching layer estimate](a-sharp-upper-bound-for-layer-energy-on-every-set-of-powers.md#a-matching-construction-for-every-limiting-size) gives

~~~math
      (E_l/\tbinom nl^2)^{1/K}\longrightarrow 2\min(1,v).
~~~

Thus the log summand divided by $T_0$ tends by Stirling to $v(s-\ln\max(1,v))$. Taking the maximum with zero and over $v>0$ gives (5), using the small and large tail arguments for (4). All fixed $v>0$ can be approximated with $K$ a multiple of four. In particular the maximum for $0<s<1$ occurs at $v=1$ throughout the interval. With $j$ nearest $nr_0$, equation (5) gives $B_j\to4e$.

At arbitrary primes (5) also holds as an **upper** bound with $H$ replaced by any $0<\sigma\le\gamma$ tending to zero with $n\sigma\to\infty$. This follows by the upper half of the same layer estimate. For example the doubling bound in (2) holds eventually along any sequence with $j\to\infty$, $j/n\to0$ and

~~~math
                     \frac{j}{n}\le\frac{\gamma}{4e\ln2},
~~~

since here one may take $\sigma=4e(\ln2)j/n$ and use (5) at $s=0$ to get $B_j\to0$.

## A finite converse from two positive values

For any $r>0$ define the deficit

~~~math
           \delta=1-\frac{\ln Z(2r)-\ln Z(r)}{T\ln2}\ge0 .
~~~

The following estimates hold with absolute implied constants. For $0<a<1$,

~~~math
    \boxed{\displaystyle
        \frac{N(re^{-a})}{T}\le\frac{\delta}{a},\qquad
        1-O(\delta/a)\le\frac{N(re^a)}{T}
                           \le1+O(\delta/(1-a)).}                    \tag{6}
~~~

There is an angular version. For every twice continuously differentiable function $\varphi$ compactly supported in $|z|<e$,

~~~math
   \boxed{\displaystyle
     \left|\frac1T\sum_\zeta\varphi(\zeta/r)
        -\frac1{2\pi}\int_{-\pi}^{\pi}\varphi(e^{\mathrm i\theta})\,d\theta\right|
                            \ll\delta\|\Delta\varphi\|_\infty .}       \tag{7}
~~~

Thus a small deficit forces a whole circle of zeros in the limit, with uniform angular measure. The proof only needs a polynomial with nonnegative coefficients, constant term one and $\ln Z(er)\le T$.

Put $U(z)=T^{-1}\ln|Z(rz)|$. Convexity gave $h(0)\le\delta$ and gives $h(s)\le s+\delta$ throughout $[0,1]$. On the strip $0<\Re w<1$ consider

~~~math
             V(w)=\delta+\Re w-U(e^w).
~~~

It is nonnegative and superharmonic. The definition of $\delta$ gives $V(b)\le(1+b)\delta$. This one interior estimate implies

~~~math
                 \int_{1/3}^{2/3}\int_{-\pi}^\pi
                         V(s+\mathrm i\theta)\,d\theta\,ds
                                       \ll\delta .                   \tag{8}
~~~

Here are details for the absolute constant. The mean inequality bounds the integral on the disk of radius $1/10$ about $b$ by its area times $V(b)$. Cover the rectangle in (8) by finitely many disks of radius $1/10$, joining their centers to $b$ by chains of steps at most $1/40$ in $1/3\le\Re w\le b$. If the integral on one disk is $O(\delta)$, some point within $1/40$ of the next center has value $O(\delta)$ by averaging. Its disk of radius $1/5$ lies in the strip and covers the next disk. Apply the mean inequality again. The number of steps and disks is absolute, proving (8).

The circular average $\delta+s-J(s)$ of $V$ is nonnegative and concave on $[0,1]$ by (3). Throughout the middle third it is at least one third of its maximum by comparison with the chords from a maximizer to the endpoints. Hence (8) yields

~~~math
                  |J(s)-s|\ll\delta\qquad(0\le s\le1).              \tag{9}
~~~

Since $J(0)\le\delta$, every zero of modulus at most $re^{-a}$ contributes at least $a/T$ to this mean. At $a$ the right derivative of $J$ equals $N(re^a)/T$. Bound it between the slopes from zero to $a$ and from $a$ to one. This proves (6).

For $s\le0$ we have $U(e^{s+\mathrm i\theta})\le\delta$ and $J(s)\ge0$. For $0\le s\le1$ the corresponding upper bound is $s+\delta$ and (9) controls the mean. In both ranges the angular mean absolute difference of $U(e^{s+\mathrm i\theta})$ from $\max(0,s)$ is $O(\delta)$. Integrating in the radius gives

~~~math
        \int_{|z|\lt e}|U(z)-\ln^+|z||\,d{\rm area}(z)\ll\delta .
~~~

For the distributional Laplacian divided by $2\pi$, each log factor gives one unit mass at its zero, and $\ln^+|z|$ gives uniform probability on the unit circle by the unit jump of the radial derivative there. Testing the difference against $\varphi$ proves (7).

## Back to integer radii

Along the reductions in (5) take $r=r_0$. Then $\delta\to0$. For each fixed $0<a<1$, (6) gives $N(r_0 e^a)/T_0\to1$. Take $j=\lceil nr_0e^a\rceil$. Monotonicity gives $`\liminf C_j\ge4e\,e^{-a}`$. Let $a$ decrease to zero to finish (1).

In particular the missing estimate in (2) can also be sought on an angular sector. For any fixed arc of positive normalized length $\alpha$, count only the zeros in $|z|\le j/n$ with arguments in the arc. Along the same sequence with fixed $a$, this count divided by $T_0$ tends to $\alpha$ by (7), approximating the sector by smooth bounds since its boundary has zero limiting measure. The rounding of $j$ is harmless by squeezing between two fixed positive values of $a$ on opposite sides. A bound of $10\alpha j$ in just that sector, uniformly in the range of (2), would therefore suffice. The argument supplies the necessary concentration and leaves the exclusion of that concentration open.
