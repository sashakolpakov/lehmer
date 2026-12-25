# The prime square term in the ordinary binary count

## A bound for the whole word

Let $p$ be an odd prime, $1\le n\le\lceil\log_2p\rceil$ and $x$ have multiplicative order at least $n$ modulo $p$. Use natural logarithms and write

~~~math
 g=\frac1n\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,\qquad
 t=\ln n,\quad Z=\frac{t}{\ln t},\quad L=\ln Z,\quad
 W=Z^{-3},\quad Y=\frac43 Z^2 L,\quad \rho_*=\frac{4t}{27W}.
~~~

Use the same two [finite maxima over primes](../2026-12-24/the-degree-correction-in-the-finite-prime-bound.md#a-lower-bound-at-every-multiplier) as before. Give index one weight $u_1=1$ and each prime $q\le2Y$ a weight $u_q\ge0$. With $j$ running over these indices put

~~~math
 \begin{aligned}
 B&=\sum_j u_j,\qquad V=\sum_j j u_j,\qquad S=\sum_j u_j^2,
 \qquad \rho=2BV/S,\qquad c=\tfrac32-\ln4,
 \\ \lambda&=\frac{2\sum_q u_q\ln q+\sum_j u_j^2\ln(u_j/B)}{S}-c,
 \qquad
 F_i(t)=\max_u\frac{\lambda-t+i(\ln(\rho t/2)+1)}{\rho}
 \quad(i=0,1).
 \end{aligned}
~~~

Zero weights contribute zero. Write $F=F_1$ and $C_{\rm tr}=\ln(4\pi)+\gamma+1$, where $\gamma$ is Euler's constant.

**Theorem.** For some absolute $\delta>0$, uniformly as $n\to\infty$,

~~~math
 \boxed{\displaystyle
    \rho_*(g-F(t))\ \ge
           \ \frac8{135}\sqrt{L}+C_{\rm tr}+\delta-o(1).}                \tag{1}
~~~

This includes the log support on **all** $n$ positions. It also holds for minus the log largest atom divided by $n$ and every Rényi entropy of nonnegative order per bit for independent fair digits. A nontorsion algebraic unit may replace $x$, with the sum taken in its number field.

For any nontorsion algebraic unit of degree $d$ and log Mahler measure $H$, take $t=\ln d$ instead and form all parameters at this $t$. Then

~~~math
 \boxed{\displaystyle
    \rho_*(H-F_0(t))\ \ge
            \ \frac8{135}\sqrt{L}+C_{\rm tr}+\delta-o(1).}              \tag{2}
~~~

In particular the bounded scaled difference considered in the [previous strict improvement](../2026-12-24/a-strict-loss-in-the-confluent-vandermonde-bound.md#a-positive-distance-from-the-trace-field-bound) cannot occur along an unbounded sequence. Both maxima are asymptotic to $9W/4$. The new term grows without bound after scaling by $`\rho_*`$, while the resulting lower bounds for $g,H$ still go to zero.

The extra lists are the powers $q^2$ for primes $q$ of order $Z\sqrt L$. Frobenius at these indices also occurs in the [optimization over rational powers and rotations](../2026-12-23/the-limit-of-frobenius-weights-on-powers-and-rotations.md#the-congruences-counted). That calculation determines the leading term. Here we compute the extra term from these lists to additive error $o(1)$ on the scale of (1).

## Precision of the maximizing weights

Take any maximizer for either $F_i$. Set $\varepsilon=(\ln L)/L$ and

~~~math
   a=B/Z,\qquad b=V/(YZ),\qquad h=F_i/W,\qquad Q=S-1 .
~~~

We will use

~~~math
 \boxed{\displaystyle
   (a,b,Q,h,\rho/\rho_*)=(1/2,1/6,1/2,9/4,1)+O(\varepsilon).}        \tag{3}
~~~

The [limiting moments (5)–(6)](../2026-12-24/the-degree-correction-in-the-finite-prime-bound.md#the-optimal-slope-of-the-two-finite-maxima) give these limits with error $o(1)$ and existence for large $t$. At such a maximizer the following function of the weights, with $F_i$ held fixed, has maximum zero,

~~~math
 2\sum_q u_q\ln q+\sum_j u_j^2\ln(u_j/B)
       -(t+c)S+iS(\ln(\rho t/2)+1)-2F_i BV .
~~~

At a positive coordinate differentiation gives

~~~math
 u_q\left(t+c-\tfrac12-i\ln(\rho t/2)+\ln(B/u_q)\right)
  =\left[\ln q-F_i(V+qB)
          -(1-i)\frac S{2B}+i\frac{Sq}{2V}\right]_+ .                \tag{4}
~~~

Here $[v]_+=\max(v,0)$. At a zero coordinate the right derivative gives the same equation by continuity. The bracket multiplying $u_q$ is at least $t-O(L)$, so $u_q=O(1/Z)$ uniformly. In particular $u_q\ln(B/u_q)=O(L/Z)$ even at very small positive weights, by monotonicity on this range.

Let $x_q=q/Y$, $\mu=Z^{-2}\sum_{q\le2Y}\delta_{x_q}$ on the primes, $f(x_q)=Zu_q$, and $k=4h/3$. Then

~~~math
           f(x_q)= [2-k(b+a x_q)]_++O(\varepsilon)
                         \qquad (x_q\ge L^{-2}).
~~~

Indeed $t/Z=\ln t=L+O(\ln L)$, $\ln q=2L+O(\ln L)$ there, and $F_i(V+qB)=k L(b+a x_q)$. The omitted region has $\mu$-mass $O(L^{-2})$ and $f$ is bounded everywhere. On $[L^{-2},2]$, replacing $\mu$ by $`(2/3)\,dx`$ in an integral costs $O(\varepsilon)$ for functions of uniformly bounded sup norm and total variation. This follows by partial summation from the [prime number estimate used in (7)](../2026-12-22/the-next-term-in-the-prime-cycle-growth-bound.md#from-prime-weights-to-the-implicit-bound), since $Y/(Z^2\ln(Yx))=2/3+O(\varepsilon)$ there. The omitted mass estimate follows from the same prime number estimate.

Put $u=2-kb$, $v=ka$. Their limits are both $3/2$. Integrating the positive part, its first moment and its square gives

~~~math
      a=\frac{u^2}{3v}+O(\varepsilon),\qquad
      b=\frac{u^3}{9v^2}+O(\varepsilon),\qquad
      Q=ua-vb+O(\varepsilon).
~~~

The index one changes the first two moments by $O(1/Z)$. The value equation for $F_i$ gives

~~~math
                       4a-1-Q-2kab=O(\varepsilon).
~~~

Indeed $2\sum_q u_q\ln q/t=4a+O(\varepsilon)$ by the same split, the log weight sum is $O(L)$ by the bound following (4), and $2F_i BV/t=2kab+O(\varepsilon)$. Substituting $Q=2a-2kab+O(\varepsilon)$ gives $a=1/2+O(\varepsilon)$. The first two moments give $ua=3vb+O(\varepsilon)$, hence $kb=1/2+O(\varepsilon)$. Now $u=3/2+O(\varepsilon)$ and the equation for $a$ gives $v=3/2+O(\varepsilon)$. This proves (3).

## The new powers in the determinant

It suffices for each assertion to consider sequences with

~~~math
             \rho_*(r-F_i(t))\le \frac8{135}\sqrt L+O(1),
 \qquad (r,i)=(g,1)\ \text{or}\ (H,0).                               \tag{5}
~~~

In the binary case $g\le(9/4+o(1))W$. By the [degree argument through (7)](../2026-12-24/the-degree-correction-in-the-finite-prime-bound.md#the-degree-cost-in-a-single-binary-word), which through that step only uses this leading bound, take an algebraic unit of degree $d$ and log measure $H$ with

~~~math
                  g=H+(1+o(1))dt/(2n).
~~~

For the prime case the lift agrees on the entire binary partition. In (2) take the given unit. In both cases take the product of the conjugates differing from the unit by roots of unity, including itself, and call its minimal polynomial $P$, of degree $d_0$. Its log measure is $H$, since the classes have equal sizes and equal moduli within each class. The products from distinct classes have nontorsion quotients. We have $\ln d_0\le t$ in both cases.

The [original determinant estimate (4)](../2026-12-24/the-degree-correction-in-the-finite-prime-bound.md#the-determinant-with-real-weights) gives $\ln d_0\ge\lambda-\rho H$. In view of (3), (5) and $H\le r$, this implies

~~~math
    \ln d_0=t-O(L),\qquad H=F_i+O(L/\rho_*),
                    \qquad H=(9/4+O(\varepsilon))W.                 \tag{6}
~~~

In fact $\rho(F_i-H)\le i(\ln(\rho t/2)+1)$, and (5) bounds the other direction. Here and below $F_i$ denotes the value at $t$.

Let $R=Z\sqrt L$. For every prime $q\le R$ introduce a new weight at **index $q^2$**,

~~~math
      A_q=[\ln q-H(V+Bq^2)]_+,\qquad w_q=A_q/t.
~~~

Use $P_j$ for the monic polynomial on the $`j`$th powers of the roots of $P$. Every $P_j$ is irreducible and has degree $d_0$ by distinctness of the powered roots. They are disjoint for distinct $j$ by their different log measures $jH$. Each power order is contained in the original order, so its discriminant in absolute value is at least $`\Delta=|\mathop{\mathrm{disc}}P|`$. For each prime $q$ the congruence

~~~math
                    P_{q^2}\equiv P_q\equiv P\pmod q
~~~

follows by Frobenius on the elementary symmetric functions. In particular $`|\mathop{\mathrm{Res}}(P,P_{q^2})|\ge q^{d_0}`$ by taking the norm of the value at one root of $P$. This uses the prime $q$ once. We need no extra divisibility between the two powered lists.

Write $b'=\sum w_q$, $v'=\sum q^2w_q$, $s'=\sum w_q^2$. Since there are $O(Z/\sqrt L)$ new indices and $w_q\ll1/Z$,

~~~math
 b'\ll1/\sqrt L,\qquad v'\ll Z^2\sqrt L,\qquad
 s'\ll1/(Z\sqrt L),\qquad H b'v'=o(1).                              \tag{7}
~~~

Let $\mathcal U=\sum_j u_j^2\ln(u_j/B)$. Recomputing this for the combined lists changes it by $o(1)$. The old terms change by $-S\ln(1+b'/B)$, and each new term has magnitude $O(L/Z^2)$, including weights arbitrarily close to zero.

Set $D=\ln d_0-(\ln\Delta)/d_0$ and let $\eta$ be the proportion of roots of $P$ off the unit circle. Apply the same weighted determinant proof to all lists, with the [strict Taylor row saving (4)](../2026-12-24/a-strict-loss-in-the-confluent-vandermonde-bound.md#passing-to-the-prime-weights). It gives

~~~math
 \begin{aligned}
 (S+s')D\ \ge\ &
    2\sum_q u_q\ln q+2\sum_{q\le R}w_q\ln q
       -2H(B+b')(V+v')+\mathcal U-c(S+s')
   \\ &+\eta\ln_+\frac{e^{-c}\eta}{(B+b')H}
           +(S+s')\delta-o(1) .
 \end{aligned} \tag{8}
~~~

All $q$ sums here are over primes. Write $\ln_+ y=\max(0,\ln y)$. To see why the savings persist, the discriminants give $(S+s')\ln\Delta$ in the lower log determinant and the two Frobenius terms above are the only cross resultants retained, after division by $d_0$. The circle upper estimate uses total weight $d_0(B+b')$. The [reciprocal pairs argument](../2026-12-24/the-unit-circle-at-the-finite-prime-bound.md#reciprocal-pairs-and-the-trace-field) applies to the original list since $H\to0$ and $P$ is eventually reciprocal. For primes in $[Y/4,Y/2]$, equations (3) and (4) give $Zu_q\ge 3/4-o(1)$ for either maximum. Thus at least $d_0Z^2/7$ nodes from these lists have weight at least $1/(2Z)$ by the prime number theorem. Their weights are unchanged when pairing original roots. Also $B+b'\sim Z/2$. Thus after folding, the same arc pairing of these nodes gives a saving of at least a fixed positive constant times $d_0$, uniformly in the representatives of the original pairs. Since $S+s'\to3/2$, this gives an absolute $\delta>0$ in (8).

Subtract the original expression $S(\lambda-\rho H)$ from the right of (8). Moving $s'D$ to that side costs at most $ts'$ by $\Delta\ge1$. The square terms including this cost give

~~~math
 2\sum_{q\le R} w_q\big(\ln q-H(V+Bq^2)\big)-t s'
                   =\frac1t\sum_{q\le R} A_q^2 .
~~~

The remaining quadratic cost $2Hb'v'$ is $o(1)$ by (7). Consequently

~~~math
 D\ \ge\ \lambda-\rho H+
    \frac1{St}\sum_{q\le R}A_q^2+
    \frac{\eta}{S}\ln_+\frac{e^{-c}\eta}{(B+b')H}
       +\delta-o(1).                                                 \tag{9}
~~~

## Evaluating the gain

For $x=q/R$ in $[L^{-2},1]$, equations (3) and (6) give

~~~math
 \frac{\ln q}{L}=1+O(\varepsilon),\qquad
 \frac{HV}{L}=\frac12+O(\varepsilon),\qquad
 \frac{HBq^2}{L}=\frac98x^2+O(\varepsilon).
~~~

The normalized prime measure $(\sqrt L/Z)\sum_{q\le R}\delta_{q/R}$ integrates any fixed Lipschitz function on $[0,1]$ to its ordinary integral with error $O(\varepsilon)$. Indeed its mass through $L^{-2}$ is $O(L^{-2})$ by the prime number theorem. On the rest use the same partial summation as for (3), now with density $L/\ln(Rx)=1+O(\varepsilon)$. Since $A_q/L$ is uniformly bounded, we obtain

~~~math
 \begin{aligned}
 \frac1{St}\sum_{q\le R} A_q^2
     &=\frac{Z L^{3/2}}{St}
         \left(\int_0^{2/3}\left(\tfrac12-\tfrac98x^2\right)^2dx
                          +O(\varepsilon)\right)
     \\ &=\frac23\sqrt L\left(\frac4{45}+O(\varepsilon)\right)
       =\frac8{135}\sqrt L+o(1).
 \end{aligned} \tag{10}
~~~

The cutoff $2/3$ is the positive zero of the expression before squaring. The constant term can be kept because $\varepsilon\sqrt L\to0$.

## Returning to the original count

In (2) we have $t-\ln d_0=\ln(d/d_0)\ge0$. In the binary case set $z=\rho dt/(2n)$, so

~~~math
  \rho(g-H)+t-\ln d_0-\ln(\rho t/2)-1
       =(1+o(1))z-\ln z-1+\ln(d/d_0)\ge-o(1).
~~~

Indeed the minimum of $az-\ln z-1$ over $z>0$ is $\ln a$ for $a>0$. This works even if $z$ is unbounded. Using the definition of $F_i$ in (9) and (10), in both cases we have

~~~math
 \rho(r-F_i)\ge\frac8{135}\sqrt L+
      \frac{\ln\Delta}{d_0}
       +\frac{\eta}{S}\ln_+\frac{e^{-c}\eta}{(B+b')H}
       +\delta-o(1).
~~~

This lower bound and (5) give $`|\rho_*(r-F_i)|=O(\sqrt L)`$. By (3) we can replace $\rho$ here by $`\rho_*`$ at cost $o(1)$. As $\Delta\ge1$, the term containing $\eta$ is bounded. For $\eta\ge1/Z$ its logarithm is at least $L-O(1)$ by (6). Thus $\eta=O(1/L)$. Finally the [trace field discriminant estimate (6)](../2026-12-24/the-unit-circle-at-the-finite-prime-bound.md#reciprocal-pairs-and-the-trace-field) gives

~~~math
                     \frac{\ln\Delta}{d_0}
                          \ge C_{\rm tr}-\eta-o(1)
                          =C_{\rm tr}-o(1).
~~~

This proves (1) and (2), since any violation by a fixed amount on the displayed scales would satisfy (5).
