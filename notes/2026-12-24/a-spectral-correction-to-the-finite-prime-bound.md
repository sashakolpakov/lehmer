# A spectral correction to the finite prime bound

## A lower bound from simultaneous power sums

Let $p$ be an odd prime, $`1\le n\le\lceil\log_2p\rceil`$ and $`x\in\mathbb F_p^\times`$ of order at least $n$. Put

~~~math
    g=\frac1n\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,\qquad
    t=\ln n,\quad Z=t/\ln t,\quad W=Z^{-3},\quad \rho_*=\frac{4t}{27W}.
~~~

All limits are as $n\to\infty$. Use any maximizing weights for the finite maximum $F(t)$ in [equation (1)](the-degree-correction-in-the-finite-prime-bound.md#a-lower-bound-at-every-multiplier). Thus $`u_1=1`$, the other indices are primes $q\le 8Z^2\ln Z/3$ with positive weights $`u_q`$, and

~~~math
 \begin{aligned}
   B&=\sum_j u_j,\qquad V=\sum_j j u_j,\qquad S=\sum_j u_j^2,
           \qquad \rho=2BV/S,\qquad c=3/2-\ln4,
   \\ \lambda&=\frac{2\sum_q u_q\ln q+\sum_j u_j^2\ln(u_j/B)}{S}-c,
         \qquad \rho F(t)=\lambda-t+\ln(\rho t/2)+1 .
 \end{aligned}
~~~

We have $B\sim Z/2$, $S\sim3/2$, $`\rho\sim\rho_*`$, $\lambda\sim4t/3$ and $F(t)\sim(9/4)W$ by the [weight estimates (5)–(6)](the-degree-correction-in-the-finite-prime-bound.md#the-optimal-slope-of-the-two-finite-maxima).

Consider the range $g\le3W$. Take a fitted unit $\alpha$ as below and let $P$ be the minimal polynomial of the product of the conjugates of $\alpha$ having root-of-unity quotient with $\alpha$, including $\alpha$ itself. Write $d=\deg P$ and $H=\ln M(P)=\ln M(\alpha)$. This $d$ is called $`d_0`$ in the degree estimate. For integers $k\ge1$ and real $y$ put

~~~math
 A(k,y)=\sum_{P(z)=0}\exp\big(ik(\arg z+y\ln|z|)\big),\qquad
 \|f\|^2=\int_{\mathbb R}|f(y)|^2\frac{dy}{\pi(1+y^2)} .
~~~

For any fixed $C>0$ put $N=dB$, $K=\lfloor CN/\sqrt{\ln d}\rfloor$ and

~~~math
 \mathcal D_K=\sum_{1\le k\le K}
         \frac1k\left\| A(k,\cdot)+\sum_q u_q A(qk,\cdot)\right\|^2 .
~~~

**Theorem.** Uniformly in the indicated range,

~~~math
     \boxed{\displaystyle
        \frac{g}{W}\ge\frac94+\frac92\frac{\mathcal D_K}{dt}-o_C(1).} \tag{1}
~~~

In particular any fixed positive lower bound on the normalized energy gives a gain in the leading coefficient. A [second estimate](#a-correction-preserving-the-strict-constant) adds a nonnegative spectral term to the earlier strict lower bound on the smaller scale $`1/\rho_*`$.

If $`\rho_*(g-F(t))`$ is bounded above, then for every fixed $C\ge1$,

~~~math
 \boxed{\begin{aligned}
    \mathcal D_K&=O_C(d),
    \\ \sum_{1\le k\le K}\frac{\|A(k,\cdot)\|^2}{k}
       &\ge (1-O(C^{-2})-o_C(1))d\ln d .
 \end{aligned}}                                                       \tag{2}
~~~

The constants here can depend on the upper bound on the scaled difference. Thus for a sufficiently large fixed $C$ the prime powers must cancel the original sum to relative norm $O(1/\sqrt{\ln d})$ in this range of frequencies. The lower line rules out a small original signal as an explanation of the upper line.

The same conclusions hold for a fair binary reading with $g$ any Rényi entropy per site of order in $[0,\infty]$, or at a nontorsion algebraic unit in lieu of the prime multiplier.

## The lift and the determinant

We recall the [degree-cost argument through (7)](the-degree-correction-in-the-finite-prime-bound.md#the-degree-cost-in-a-single-binary-word). Its initial construction needs only $g=O(W)$. Indeed the ordinary collision and peak estimate there gives a unit polynomial $G$ with $\deg G\ll nW$ and $`\ln M(G)\le g+o(1/\rho_*)`$ by nonnegativity of the excess and the exponentially small error. In the prime case take $\alpha$ a root of any irreducible factor of $G$ vanishing at $x$. Cyclotomic factors of this degree cannot vanish there, and the binary partition agrees by the norm bound in that proof. In the unit case take the original unit. Write $`d_\alpha=\deg\alpha`$. Then

~~~math
             d\le d_\alpha\ll nW,\qquad
                 H\le g+o(1/\rho_*).
~~~

By the [original determinant bound (4)](the-degree-correction-in-the-finite-prime-bound.md#the-determinant-with-real-weights),
$\ln d\ge\lambda-\rho H\ge(8/9-o(1))t$ for $g\le3W$. If $g\le(9/4+o(1))W$ then $\ln d\sim t$, $H\sim(9/4)W$ and

~~~math
                    g=H+(1+o(1))d_\alpha t/(2n).                     \tag{3}
~~~

Take as nodes $`z_i`$ all the $`j`$th powers of roots of $P$, with weights $`w_i=u_j`$ on list $j$. They are distinct by the class product construction. Write $`s_i=\ln|z_i|`$, $`\theta_i=\arg z_i`$,

~~~math
 D_{ih}=\left|1-e^{-|s_i-s_h|+\mathrm i(\theta_i-\theta_h)}\right|,
       \qquad L=\sum_{i\ne h}w_iw_h\ln D_{ih},
       \qquad
       L_0=\sum_i w_i^2(\ln(N/w_i)+c).
~~~

If $`\Delta=|\mathop{\mathrm{disc}}P|`$, the lower determinant estimate and radial bound from the same proof give

~~~math
   L\ge S\ln\Delta+2d\sum_q u_q\ln q-2dHBV.
~~~

Consequently any saving $`L\le L_0-dS R`$, including a signed one, gives

~~~math
  \ln d-\frac{\ln\Delta}{d}\ge\lambda-\rho H+R,\qquad
  \rho(g-F(t))\ge R+\frac{\ln\Delta}{d}-O(\ln t).                     \tag{4}
~~~

For the second inequality use the lift and $d\le n$. In the narrower range of (3) this improves to

~~~math
                \rho(g-F(t))\ge R+\frac{\ln\Delta}{d}-o(1).           \tag{5}
~~~

Indeed the remaining terms are $`(1+o(1))a-1-\ln a+\ln(d_\alpha/d)`$ for $`a=\rho d_\alpha t/(2n)`$. Their lower bound is $-o(1)$ by minimization over $a>0$.

## Smoothing each node at its own scale

For each pair of distinct nodes put $`b=|s_i-s_h|`$, $`\theta=\theta_i-\theta_h`$ and

~~~math
  Q_{ih}(v)=\frac12\ln\frac{\cosh(b+v)-\cos\theta}{\cosh b-\cos\theta}
                 \qquad(v\ge0).
~~~

This is nonnegative. Put

~~~math
 \begin{aligned}
  \mathcal Q&=\sum_{i\ne h} w_iw_h Q_{ih}((w_i+w_h)/N),
  \\ \mathcal E&=\sum_{k\ge1}\frac1k
        \left\|\sum_j u_j e^{-k u_j/N} A(jk,\cdot)\right\|^2 .
 \end{aligned}
~~~

Then (4) and (5) hold with

~~~math
      \boxed{\displaystyle
          R=\frac{\mathcal E+\mathcal Q}{dS}-(\ln2-1/2).}             \tag{6}
~~~

Indeed the characteristic function of the Cauchy density in the norm is $`e^{-|v|}`$, by the simple pole at $\mathrm i$ for $v>0$ and symmetry. Expand the squared norm and sum the absolutely convergent logarithm series. This gives

~~~math
  -\mathcal E=\sum_{i,h} w_iw_h
       \ln\left|1-e^{-(w_i+w_h)/N-|s_i-s_h|+\mathrm i(\theta_i-\theta_h)}\right|.
~~~

The off-diagonal logarithm is $`\ln D_{ih}-(w_i+w_h)/(2N)+Q_{ih}((w_i+w_h)/N)`$. Collecting the diagonal and the linear term therefore gives the exact identity

~~~math
        L=\sum_i w_i^2(1-\ln(2\sinh(w_i/N)))
                                     -\mathcal E-\mathcal Q .         \tag{7}
~~~

Use $\sinh v\ge v$ and $`\sum_i w_i^2=dS`$ to obtain (6).

For a single list $j$ and $v>0$ write

~~~math
       E_j(v)=\sum_{k\ge1}e^{-2kv}\|A(jk,\cdot)\|^2/k .
~~~

The same identity with all node widths equal to $v$ and unit weights gives

~~~math
 \begin{aligned}
    E_j(v)&=-L_j+d^2 v-d\ln(2\sinh v)
                    -\sum_{i\ne h\ {\rm in\ list}\ j} Q_{ih}(2v),
 \end{aligned}                                                       \tag{8}
~~~

where $`L_j`$ uses just that list with unit weights. The discriminant of the powered polynomial is a nonzero integer, so $`L_j\ge-2djH`$. Since $jH=o(1)$, (8) gives

~~~math
        \sum_j u_j^2 E_j(u_j/N)\le (1+o(1))dS\ln d .                \tag{9}
~~~

In detail $`u_j\le\sqrt S`$, $`d u_j/N=O(1)`$, and
$`\sum_j u_j^2\ln(N/u_j)=S\ln d+O(\ln Z)`$ by the entropy bound for the distribution $`u_j^2/S`$ on polynomially many indices in $Z$.

In the norm defining $`\mathcal D_K`$, the cost in norm of replacing the damping factors by one is bounded by

~~~math
 \frac K N e^{K\sqrt S/N}
        \sqrt{S\sum_j u_j^2 E_j(u_j/N)}
                       \le (1+o_C(1))CS\sqrt d .
~~~

Use $e^a-1\le a e^a$ and Cauchy–Schwarz over $j$ at each frequency, then (9). Thus

~~~math
          \sqrt{\mathcal D_K}\le\sqrt{\mathcal E}
                                      +(1+o_C(1))CS\sqrt d .         \tag{10}
~~~

By (4) and (6), $\mathcal E=O(dt)$. Using (10) in (4) therefore gives
$`\rho(g-F(t))\ge\mathcal D_K/(dS)-o_C(t)`$. Since $\rho W\sim4t/27$ and $S\to3/2$, this proves (1).

## Why the original signal is large

Assume now that $`\rho_*(g-F(t))`$ is bounded above. By (5) and (6) we have $\ln\Delta=O(d)$ and $\mathcal E+\mathcal Q=O(d)$, proving the first line of (2) by (10). In particular $`L_1\le\ln\Delta=O(d)`$, since removing the larger radius in each pair subtracts a nonnegative total by the unit norm.

At $v=1/N$ the last term of (8) for list one costs at most $\mathcal Q=O(d)$. Hence

~~~math
                       E_1(1/N)=d\ln N+O(d).
~~~

To control its tail put $a=\sqrt{\ln d}/C$, eventually at least one. For $b\ge0$, $u>0$ and $au\le1$ we have

~~~math
        \cosh(b+au)-\cosh b\ll a^2(\cosh(b+u)-\cosh b).
~~~

Expand the difference using $\sinh b$ and $\cosh b$ and compare both nonnegative terms. Thus $`Q_{ih}(au)\ll a^2 Q_{ih}(u)`$ by concavity of $\ln(1+x)$. Subtract (8) at $v=a/N$ from its value at $1/N$. The linear term in this difference is nonpositive, the log term is $O(d\ln(2a))$ and the change in the last sum is $O(a^2d)$. Therefore

~~~math
                  E_1(1/N)-E_1(a/N)\ll a^2d .
~~~

For $k>K$ the relative loss of the exponential factor is $1-\exp(-2k(a-1)/N)$, bounded below by a positive constant for large $n$ since $K=\lfloor N/a\rfloor$ and $a\to\infty$. This bounds the original damped tail by $O(a^2d)$, proving the second line of (2) after removing damping in the retained modes.

## A correction preserving the strict constant

Here is a complementary estimate using the angular Fourier coefficients of the nodes at a chosen log radius $h\in\mathbb R$. Write

~~~math
     M_k(h)=\sum_i w_i e^{-k|s_i-h|}e^{\mathrm i k\theta_i},\qquad
     E_K(h)=\sum_{k=1}^K |M_k(h)|^2/k .
~~~

In this section $K$ can be any positive integer. For $0\le a\le1$ require

~~~math
       b=2a\sum_{k=1}^K|M_k(h)|\le N/2 .
~~~

Take $\mathcal G$ to be the supremum, over $h,K,a$ satisfying these conditions, of

~~~math
      \frac{(2a-a^2) E_K(h)}{dS}
                       -(1+\eta/S)\ln(1+b/N),                        \tag{11}
~~~

where $\eta$ is the fraction of roots of $P$ off the circle. In particular $\mathcal G\ge0$. In the range $g\le(9/4+o(1))W$ we have, with $\gamma$ Euler's constant,

~~~math
 \boxed{\displaystyle
  \rho(g-F(t))\ge\ln(4\pi)+\gamma+1+\delta_0+\mathcal G-o(1),}         \tag{12}
~~~

with the same $`\delta_0>0`$ as in the [strict determinant estimate (4)](a-strict-loss-in-the-confluent-vandermonde-bound.md#passing-to-the-prime-weights).

To see this, use the [reciprocal pairs](the-unit-circle-at-the-finite-prime-bound.md#reciprocal-pairs-and-the-trace-field) among the original nodes. Combine each chosen pair into one representative of weight two as there, whenever this gives positive saving at total weight $N$. The representative is chosen with equal probability from its pair, independently for different pairs. Comparing the expected off-diagonal sum with the original sum gives the total saving at least

~~~math
                \eta d\ln_+\frac{e^{-c}\eta}{BH}
~~~

relative to $`L_0`$, where $`\ln_+ v=\max(0,\ln v)`$. This uses only the original within-pair terms. The sum of squared weights after combining is at most $d(S+\eta)$.

Add a measure on the circle of radius $e^h$ with density

~~~math
             b-2a\Re\sum_{k=1}^K M_k(h)e^{-\mathrm i k\theta}
~~~

relative to uniform angular probability. It is nonnegative and of mass $b$. Its interaction with the old nodes, counting both orders and averaging the choices of representatives, adds $`2a E_K(h)`$ to the normalized log energy. Its interaction with itself adds $`-a^2 E_K(h)`$. Both identities follow by integrating the Fourier series of $`\ln|1-r e^{\mathrm i\theta}|`$ against the trigonometric polynomial, using radial limits at $r=1$.

For the upper bound one can add $m$ independent points of this measure normalized to probability, each with weight $b/m$, and then take expectations and let $m\to\infty$. For $b=0$ add nothing. Logarithms on the same circle are integrable and the added diagonal allowance $`m L_{N+b}(b/m)`$ tends to zero, with $`L_R(w)=w^2(\ln(R/w)+c)`$. The strict determinant saving persists uniformly. Indeed the proof of the [block-pair estimate](a-strict-loss-in-the-confluent-vandermonde-bound.md#passing-to-the-prime-weights) uses at least $dZ^2/7$ unchanged prime-list nodes of weight at least $1/(2Z)$. In the multiplicity limit the ratio of total multiplicity to threshold multiplicity is now $2Z(N+b)\le 3ZdB\sim(3/2)dZ^2$, still below $2dZ^2$. Thus the same lower bound on the number of disjoint pairs and the same saving constant apply after folding, regardless of the locations of the added points.

Replacing $N$ by $N+b$ increases the allowance on the combined nodes by at most $d(S+\eta)\ln(1+b/N)$. Rearranging the expected bound consequently permits

~~~math
              R=\delta_0+\frac{\eta}{S}\ln_+
                      \frac{e^{-c}\eta}{BH}+\mathcal G
~~~

in (5). The [trace field estimate (6)](the-unit-circle-at-the-finite-prime-bound.md#reciprocal-pairs-and-the-trace-field) gives $\ln\Delta/d\ge\ln(4\pi)+\gamma+1-\eta-o(1)$. The pair term absorbs $\eta$ up to $o(1)$, by splitting at $\eta=\sqrt{BH}$ and using $BH\to0$. This proves (12).

The lower bounds permit the cancellation in (2). They leave open a uniform positive lower bound for $g$.
