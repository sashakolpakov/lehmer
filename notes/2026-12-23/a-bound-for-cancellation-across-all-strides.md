# A bound for cancellation across all strides

In the [fixed-cutoff binary test](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input), the stride $i$ imposes divisibility by $P(X^i)$. The number of constraints grows quadratically in the last stride. Their angular energies can have negative cross terms. We bound the total cancellation and determine the energy to leading order at the critical degree bound.

## Statement

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit, of degree $d$, with no quotient of two distinct roots a root of unity. Write

~~~math
 \begin{aligned}
    H&=\ln M(P),\quad Z=(9/(4H))^{1/3},\quad L=\ln Z,\quad W=ZL,
       \quad U=dL/H,
    \\ Q_t(X)&=\prod_{i=1}^t P(X^i),\qquad N_t=t(t+1)/2.
 \end{aligned}
~~~

For a squarefree monic polynomial $F$ of degree $r$ and $V>0$, set

~~~math
 \begin{aligned}
   x_z&=z/\max(1,|z|)^2,\qquad s_n(F)=\sum_{F(z)=0}x_z^n,
   \\ \mathcal E(F,V)&=\sum_{n\ge1}e^{-n/V}\frac{|s_n(F)|^2}{rn},
       \qquad D(F)=\ln r-\frac{\ln|\mathop{\mathrm{disc}} F|}{r}.
 \end{aligned}
~~~

The normalization in each expression is by the **actual degree**. In particular $`\deg Q_t=dN_t`$, since distinct substitutions have disjoint root sets by absolute height.

Take $H\to0$, $t\to\infty$ with $tH=O(1)$. Write $E=\mathcal E(P,U)$ and $D=D(P)$. Then

~~~math
 \boxed{\begin{aligned}
       (1-o(1))W&\le E\le D+O(L),
       \\ \mathcal E(Q_t,tU)&\ge (1-1/\sqrt8-o(1)) E,
       \\ D(Q_t)&\ge D-(1/\sqrt8+o(1)) E .
 \end{aligned}}                                                       \tag{1}
~~~

In the critical case $E\sim W$, the two losses $1/\sqrt8$ in (1) can both be replaced by zero. In particular if $D\sim W$ then

~~~math
               \mathcal E(Q_t,tU)\sim D(Q_t)\sim W.                   \tag{2}
~~~

The hypotheses on $t,H$ cover every growing sequence of successes with this root condition, since the finite test gives $`tH<(\ln2)/150`$. In unnormalized units (2) is an energy of $`(1+o(1))dN_t W`$.

We prove a stronger estimate describing where any loss comes from. The small ratios are controlled by a sum over a finite multiplicative box. A different weighted sum controls **all** the ratios beyond that box at once.

## Vectors of powers and substitutions

Work with real sequences indexed by positive integers. Let $`v_n=e^{-n/(2U)}s_n(P)/\sqrt{dn}`$. These numbers are real by conjugation symmetry. Let $`S_a`$ be the isometry taking the basis vector at $n$ to that at $an$. Use

~~~math
     v_a^\sharp=\sqrt a\, S_a^*v,\qquad
     M_{ab}=\langle v_a^\sharp,v_b^\sharp\rangle,\qquad
     h=H+d/(4U).
~~~

Thus $`M_{11}=E`$. For $a\ne b$ let $`P_a`$ denote the minimal polynomial of the $`a`$th power of a root of $P$, and set $`\Omega_{ab}=d^{-1}\ln|\mathop{\mathrm{Res}}(P_a,P_b)|`$. We use

~~~math
 \begin{aligned}
    M_{ab}&\le(a+b)h-\Omega_{ab}\qquad(a\ne b),
    \\ M_{aa}&\le E+2(a-1)h,\qquad
                   E\le D+\ln(U/d)+2h .
 \end{aligned}                                                       \tag{3}
~~~

Here is a verification. The $`a`$th power list has degree $d$ by the root hypothesis and its log measure is $aH$. For $`|w|\le1`$ and $q>0$,

~~~math
       -\ln|1-e^{-q}w|\le-\ln|1-w|+q/2
~~~

by the disk identity in the [damped discriminant estimate](../2026-12-22/the-cost-of-close-pairs-in-the-degree-bound.md). With $`w=\overline{x_z}^a x_y^b`$ and $q=(a+b)/(2U)$, sum over roots $z,y$ of $P$. Folding gives $`|1-w|\ge |z^a-y^b|/(\max(1,|z|)^a\max(1,|y|)^b)`$. This proves the first bound. The same argument at $a=b=1$ on distinct roots, bounding each diagonal logarithm by $\ln U+1/(2U)$ using $1-e^{-1/U}\ge e^{-1/(2U)}/U$, gives the last one.

For the middle bound write

~~~math
       M_{aa}=a\sum_{a\mid n}|v_n|^2
             =E+\sum_{j=1}^{a-1}\sum_{n\ge1}|v_n|^2 e^{2\pi i jn/a}.
~~~

For each nontrivial rotation its list and the original list are disjoint. Apply the same estimate to the real parts and sum over all the rotations. Their product of resultants with $P$ is a nonzero algebraic integer fixed by Galois, hence has absolute value at least one. This proves (3).

## The lower bound for one vector

For primes $p$ we have $`\Omega_{1p}\ge\ln p`$ since $`P_p\equiv P\bmod p`$ and the norm of $`P_p`$ at a root of $P$ is a nonzero multiple of $p^d$. Use $Y=(4/3)Z^2L$, $`u_p=(1-p/Y)_+/Z`$ and $`V=\sum_p u_p v_p^\sharp`$. The [prime sums](the-divisibility-law-at-a-small-angular-energy.md#a-prime-average-and-the-part-left-over) give

~~~math
  \sum_p u_p\sim Z/3,\qquad \sum_p p u_p\sim (4/27)Z^3L,\qquad
  \sum_p u_p^2\sim2/9,\qquad\sum_p u_p\ln p\sim 2W/3.
~~~

Consequently (3) gives

~~~math
  \langle v,V\rangle\le -(2/3-o(1))W,\qquad
  \|V\|^2\le (2/9+o(1))(E+W).                                       \tag{4}
~~~

The contribution from the product of the first two prime sums is $`2h\sum_p u_p\sum_p p u_p\sim 2W/9`$. Expanding the square of $v+(3/2)V$ proves $E\ge (1-o(1))W$. If $E\sim W$, then $`\|v+(3/2)V\|=o(\sqrt E)`$.

In this equality case $`M_{ab}=o(E)`$ for any fixed $a\ne b$. Indeed $`M_{ab}=\langle v,\sqrt a S_a v_b^\sharp\rangle`$, and the testing vector has norm $`O_{a,b}(\sqrt E)`$. Its pairing with $V$ is $`\sum_p u_p M_{ap,b}`$. The possible term with $ap=b$ is $`O_{a,b}(E/Z)`$ by (3). The remaining sum is bounded above by $`\sum_p u_p(ap+b)h=O_{a,b}(L)`$. Thus $`M_{ab}\ge-o(E)`$, and the opposite bound follows from (3).

## A sum over reduced fractions

For a positive integer $m$ put $`c_m=N_{\lfloor t/m\rfloor}/N_t`$. For $a\ne b$ write $`B_{ab}=(-M_{ab})_+`$. Use ordered pairs throughout. We claim

~~~math
 \boxed{\displaystyle
  C_t=\sum_{\substack{a,b\le t,\ a\ne b\\(a,b)=1}}
                 c_{\max(a,b)} B_{ab}
         \le (1/\sqrt8+o(1))E .}                                     \tag{5}
~~~

If $E\sim W$ then $`C_t=o(E)`$.

First fix an integer $2\le R\le t$. For the tail $\max(a,b)\ge R$, use $`w_j=\sqrt2/\max(j,R)`$ through $t$. Then $`w_a w_b\ge 2/\max(a,b)^2\ge c_{\max(a,b)}`$. Since $`\|\sum_j w_j v_j^\sharp\|^2\ge0`$, (3) gives

~~~math
 \begin{aligned}
    \sum_{a\ne b} w_a w_b B_{ab}
      &\le E\sum_j w_j^2+2h\left(\sum_j w_j\right)\left(\sum_j j w_j\right)
      \\ &\ll E/R+ht\big(1+\ln(t/R)\big).
 \end{aligned}                                                       \tag{6}
~~~

The second error is $o(E)$ since $tH=O(1)$ and $E\gg W$. Thus only the finitely many pairs below $R$ need be considered before letting $R$ grow. The conclusion for $E\sim W$ follows immediately.

For a fixed $R$ take the integers $j$ composed of primes through $R$ with each exponent between zero and $k$ inclusive. Write $\mathcal B$ for this finite box. For $i,j\in\mathcal B$ reduce $i/j=a/b$. Directly from the supports of the isometries,

~~~math
     \langle S_i v,S_j v\rangle=
        \sum_{n\ge1} v_{bn}v_{an}=M_{ab}/\sqrt{ab}.
~~~

For fixed $R,k$ all positive off-diagonal terms are $`O_{R,k}(h)`$. Expand $`\|\sum_{j\in\mathcal B} S_j v\|^2\ge0`$, keep the negative terms for $`a,b<R`$ and divide by $`|\mathcal B|`$. This gives

~~~math
 \sum_{\substack{a,b\lt R,\ a\ne b\\(a,b)=1}}
   \left(\prod_{p\le R}\left(1-\frac{|v_p(a)-v_p(b)|}{k+1}\right)_+\right)
                  \frac{B_{ab}}{\sqrt{ab}}\le E+O_{R,k}(h),            \tag{7}
~~~

where $p$ runs over primes and $`v_p(j)`$ here denotes the prime valuation. The product is the fraction of the box remaining after translation by the exponent vector of $a/b$. First let $H\to0$ and then $k\to\infty$. The upper limit of this fixed sum without the product, divided by $E$, is at most one.

For $a>b$ the limiting weight ratio is
$`\lim_{t\to\infty} c_a\sqrt{ab}=\sqrt b/a^{3/2}\le1/\sqrt8`$, with equality only for $(a,b)=(2,1)$. Combine (6) and (7), then let $R\to\infty$. This proves (5). In particular the same bound applies if $`B_{ab}`$ is replaced throughout (5) by $`\Omega_{ab}`$. Indeed (3) only adds at most

~~~math
                 h\sum_{a\ne b\le t} c_{\max(a,b)}(a+b)\ll ht=o(E)
~~~

where the sum is over positive indices at most $t$.

## Transferring the estimate to the product

For $i=ga,j=gb$ with $(a,b)=1$ and $i\ne j$, the absolute resultant of $P(X^i)$ and $P(X^j)$ is $`|\mathop{\mathrm{Res}}(P_a,P_b)|^g`$. For one pair of roots this follows by eliminating $X$ between $X^i-z$ and $X^j-y$, and then taking the product. Also $`|\mathop{\mathrm{disc}}P(X^i)|=i^{di}|\mathop{\mathrm{disc}}P|^i`$ by the derivative formula since the roots are units. Thus

~~~math
  D(Q_t)=D+\ln N_t-\frac{\sum_{i\le t} i\ln i}{N_t}
           -\sum_{\substack{a,b\le t,\ a\ne b\\(a,b)=1}}
                    c_{\max(a,b)}\Omega_{ab}.                         \tag{8}
~~~

Here $`\sum_{g\le t/\max(a,b)}g=N_t c_{\max(a,b)}`$. The middle difference is nonnegative and $O(\ln t)=o(E)$. This proves the discriminant estimate.

For the angular estimate, damp the $`i`$th list initially at width $iU$. Its vector in the normalization by $d$ is exactly $`\sqrt i S_i v`$, since the folded sum for the substitution vanishes away from multiples of $i$ and at $in$ is $`i s_n(P)`$. Thus

~~~math
 \frac1{N_t}\left\|\sum_{i\le t}\sqrt i S_i v\right\|^2
     =E+\sum_{\substack{a,b\le t,\ a\ne b\\(a,b)=1}}
                       c_{\max(a,b)} M_{ab}\ge E-C_t .                \tag{9}
~~~

To change all widths to $tU$, use that for $`|w|\le1`$ the function
$`-\ln|1-e^{-q}w|-q/2`$ decreases for $q>0$. This follows by differentiating $`e^q|1-e^{-q}w|^2=e^q-2\Re w+e^{-q}|w|^2`$. Thus replacing $q=(1/i+1/j)/(2U)$ by $1/(tU)$ decreases each logarithmic pairing by at most $q/2$. There are $d^2ij$ pairs of roots for these two lists. Dividing the total by $`d N_t`$, the loss is at most $dt/(2U)=o(E)$. This proves the second line of (1).

The diagonal bound of (3), applied directly to $`Q_t`$ of log measure $tH$, gives
$`\mathcal E(Q_t,tU)\le D(Q_t)+\ln(tU/(d N_t))+2tH+d N_t/(2tU)\le D(Q_t)+O(L)`$. No power condition is needed for that diagonal bound. Thus (8) gives (2).

The estimates control the mandatory factors of every common collision in the stated range. A collision may contain additional factors. The [first-success estimate](the-cost-of-all-substitutions-at-a-first-success.md) tracks the cost of such a remainder. Neither result excludes arbitrarily late first successes.
