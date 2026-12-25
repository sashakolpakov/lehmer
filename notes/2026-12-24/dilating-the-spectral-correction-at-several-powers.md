# Dilating the spectral correction at several powers

## Arithmetic tests for the finite prime bound

Use the [finite prime setting and maximizing weights](a-spectral-correction-to-the-finite-prime-bound.md#a-lower-bound-from-simultaneous-power-sums). In particular $p$ is prime, $`1\le n\le\lceil\log_2p\rceil`$, $x$ has order at least $n$ in $`\mathbb F_p^\times`$, and

~~~math
  g=\frac1n\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,\qquad
  t=\ln n,\qquad Z=t/\ln t,\qquad W=Z^{-3}.
~~~

Assume $g\le3W$. Use the [fitted polynomial](a-spectral-correction-to-the-finite-prime-bound.md#the-lift-and-the-determinant) $P$ of degree $d$ and logarithmic Mahler measure $H$, with roots $`z_i`$. Write $`P_r`$ for the monic polynomial on their $`r`$th powers. The roots are nontorsion units with no root-of-unity quotient between distinct roots. In particular each $`P_r`$ has degree $d$ and distinct roots. Use the weights $`u_j`$ on $j=1$ and the selected primes $q$, with $`u_1=1`$, and write

~~~math
 B=\sum_j u_j\sim Z/2,\quad V=\sum_j j u_j,\quad
 S=\sum_j u_j^2\sim3/2,\qquad \rho=2BV/S\sim 4t/(27W).
~~~

The finite maximum is $F(t)\sim (9/4)W$. We have $\ln d\le t$ and $(9/4-o(1))W\le H\le3W+o(W)$ by $\ln d\ge\lambda-\rho H$ with $\lambda\sim4t/3$ and the lift. The arguments below apply also to the entropy rates and algebraic units covered by the same lift.

For positive integers $a$ set

~~~math
 \psi(a)=\frac{\ln|\mathop{\mathrm{disc}}P_a|}{d},\qquad
 \chi(a)=\frac1d\sum_q u_q\ln
             \frac{|\mathop{\mathrm{Res}}(P_a,P_{aq})|}{q^d}.
~~~

Both are nonnegative. For the second, $`P_{aq}\equiv P_a\pmod q`$ by Frobenius, so the resultant has a factor $q^d$ by evaluation at the roots of $`P_a`$. Write $E=\mathcal E/d$ for the [full damped spectral energy](a-spectral-correction-to-the-finite-prime-bound.md#smoothing-each-node-at-its-own-scale) per root. We shall prove a simultaneous lower bound on $E$ using only products of algebraic integers.

For $r\ge1$, $a\ge2$ let

~~~math
 D_{r,a}=\frac1d\sum_j u_j\ln\left|
     \prod_{\mathop{\mathrm{ord}}(\zeta)=a}\prod_{i,h=1}^d
                      (\zeta z_i^r-z_h^j)\right|,\qquad
 C_r=(rB+V)H+\frac{BH+S/B}{2}.
~~~

Here the outer product is over primitive complex $`a`$th roots of unity. Every such product for a fixed $j$ is a nonzero integer. Indeed it is an algebraic integer fixed by Galois. An equality $`z_i^{ra}=z_h^{ja}`$ with $r\ne j$ would, by iterating an automorphism of finite order $l$ taking $`z_i`$ to $`z_h`$, give $`z_i^{a(r^l-j^l)}=1`$. For equal powers the quotient condition excludes any nontrivial twist.

**Theorem.** For any finite set $I$ of distinct pairs $(r,a)$ in this range put

~~~math
 M_0=\sum_I\varphi(a),\qquad M_2=\sum_I(r+1/2)^2\varphi(a).
~~~

With $`v_+=\max(0,v)`$, uniformly for all such sets,

~~~math
 \boxed{\displaystyle
 E\ \ge\ \frac{\displaystyle\sum_I
       (D_{r,a}-\varphi(a)C_r)_+^2/\varphi(a)}
      {\ln(d/(2H))+2H\sqrt{M_0M_2}}.}                              \tag{1}
~~~

In particular any lower bound from (1) feeds into

~~~math
 \boxed{\displaystyle
 \frac gW\ge\frac94+\frac9{2t}
              (E+2\chi(1)+S\psi(1))-o(1).}                        \tag{2}
~~~

For (2), restore the excess cross resultants between the original list and each prime list in the [lower determinant estimate](a-spectral-correction-to-the-finite-prime-bound.md#the-lift-and-the-determinant). This adds $2d\chi(1)$ to its lower bound on $L$. Equations (4)–(6) there now give

~~~math
 \rho(g-F(t))\ge \frac{E+2\chi(1)}{S}+\psi(1)
                      -(\ln2-1/2)-O(\ln t),                        \tag{3}
~~~

where the final error improves to $o(1)$ if $g\le(9/4+o(1))W$. In particular the nonnegative terms are $O(t)$, so using the weight asymptotics gives (2).

## Bounding inner products after primitive rotations

Use the real inner product

~~~math
 \langle f,h\rangle=\Re\sum_{k\ge1}\frac1k
       \int_{\mathbb R} f(k,y)\overline{h(k,y)}
                                      \frac{dy}{\pi(1+y^2)} .
~~~

With $`s_i=\ln|z_i|`$ put

~~~math
 \begin{aligned}
 A(k,y)&=\sum_i\exp\big(\mathrm i k(\arg z_i+y s_i)\big),
 \\ f_{r,v}(k,y)&=e^{-kv}A(rk,y),\qquad
 G=\sum_j u_j f_{j,u_j/(dB)},\qquad
 (T_\zeta f)(k,y)=\zeta^k f(k,y).
 \end{aligned}
~~~

Then $`\|G\|^2=dE`$. The probes will use width $H/d$. For $v,w>0$, $`|\zeta|=1`$ and no coincident nodes one has

~~~math
 \frac1d\langle T_\zeta f_{r,v},f_{j,w}\rangle
 \le -\frac1d\ln\left|\prod_{i,h}(\zeta z_i^r-z_h^j)\right|
                       +(r+j)H+\frac{d(v+w)}2 .                    \tag{4}
~~~

Indeed the Cauchy integral and the logarithm series give the negative log distance after removing the larger radius and damping the radius ratio by $e^{-(v+w)}$. By the [nonnegative smoothing term](a-spectral-correction-to-the-finite-prime-bound.md#smoothing-each-node-at-its-own-scale), damping increases the negative logarithm by at most $(v+w)/2$. The sum of the removed log radii is at most $`\sum_{i,h}(r(s_i)_++j(s_h)_+)=d(r+j)H`$. For the identical list at the same rotation, [equation (8)](a-spectral-correction-to-the-finite-prime-bound.md#smoothing-each-node-at-its-own-scale) instead gives

~~~math
 \|f_{r,H/d}\|^2/d\le \ln(d/(2H))+(2r+1)H                          \tag{5}
~~~

by the nonzero integral discriminant of $`P_r`$ and $\sinh v\ge v$.

Let $`Y_{r,a}=-\sum_{\mathop{\mathrm{ord}}(\zeta)=a}T_\zeta f_{r,H/d}`$. Summing (4) gives

~~~math
    \langle Y_{r,a},G\rangle/d\ge D_{r,a}-\varphi(a)C_r .
~~~

For the inner product of $`Y_{r,a}`$ with $`Y_{s,b}`$ the relative twists are $\zeta/\xi$ with $\zeta,\xi$ independently primitive of orders $a,b$. The only identical lists occur for $r=s$, $a=b$, $\zeta=\xi$. Apply (5) to these terms. For all remaining terms together, the multiset of relative twists is Galois stable, including multiplicities. Thus the product in (4) over these terms is again a nonzero integer, and its negative logarithm is nonpositive. This works also for unequal orders having common factors. It follows that

~~~math
 \frac{\langle Y_{r,a},Y_{s,b}\rangle}{d}
 \le {\bf1}_{(r,a)=(s,b)}\varphi(a)\ln(d/(2H))
                 +H(r+s+1)\varphi(a)\varphi(b).
~~~

For nonnegative coefficients $`x_{r,a}`$, put $`T=\sum_I x_{r,a}^2\varphi(a)`$. The squared norm of their linear combination divided by $d$ is at most

~~~math
 \ln(d/(2H))T+
     2H\left(\sum_I x_{r,a}\varphi(a)\right)
       \left(\sum_I(r+1/2)x_{r,a}\varphi(a)\right)
 \le \big(\ln(d/(2H))+2H\sqrt{M_0M_2}\big)T.
~~~

Use $`x_{r,a}=(D_{r,a}-\varphi(a)C_r)_+/\varphi(a)`$ and apply Cauchy–Schwarz against $G$. The pairing divided by $d$ is at least $T$, which proves (1).

## Consequences for the powers of a single unit

Put $`D_a=D_{1,a}`$ and $`C=C_1=O(\ln t)`$ by the weight estimates. For all $a\ge2$,

~~~math
 \sum_{b\mid a,\ b>1}D_b
      =\ln a+\psi(a)-\psi(1)+\chi(a)-\chi(1).                      \tag{6}
~~~

In fact the product over all nonidentity $`a`$th roots gives a difference of $`a`$th powers divided by the original difference, in absolute value. On the original diagonal it gives $`a|z_i|^{a-1}`$, contributing $\ln a$ by the unit norm. The off-diagonal product gives the discriminant ratio and each prime list gives the corresponding resultant ratio. Both ratios in absolute value are positive integers by the same Galois argument applied to the separate products. Thus both differences on the right are nonnegative.

Taking all pairs $(1,b)$ with $b\mid a$, $b>1$ in (1) gives by Cauchy–Schwarz

~~~math
 \ln a+\psi(a)-\psi(1)+\chi(a)-\chi(1)
 \le (a-1)C+\sqrt{(a-1)E\big(\ln(d/(2H))+3H(a-1)\big)}.             \tag{7}
~~~

There is also a simultaneous restriction. For any $A\ge2$,

~~~math
 \sum_{2\le a\le A}\frac{(D_a-\varphi(a)C)_+^2}{\varphi(a)}
                 \le E\left(\ln(d/(2H))+3H\sum_{2\le a\le A}\varphi(a)\right).
                                                                         \tag{8}
~~~

The factor multiplying $E$ is $O(t)$ all the way to $A=\sqrt{t/H}$. At $A=\sqrt t/\ln t$ even the uncorrected products satisfy

~~~math
                 \sum_{2\le a\le A}\frac{D_a^2}{\varphi(a)}
                                      \ll t(1+E),                   \tag{9}
~~~

since $`C^2\sum_{a\le A}\varphi(a)=O(t)`$. On primes $a$ the summand uses the entire expression in (6). Consequently if $\rho(g-F(t))$ stays bounded above, then

~~~math
 \boxed{\displaystyle
 \sum_{a\le \sqrt t/\ln t,\ a\ {\rm prime}}
          \frac{(\psi(a)+\chi(a))^2}{a}\ll t .}                     \tag{10}
~~~

Indeed $E+\psi(1)+\chi(1)=O(1)$ by (3) in its smaller error range. Also (7) gives $\psi(a)+\chi(a)\ll a\ln t+\sqrt{at}$ for every integer $1\le a\le t$. In particular, uniformly for integers $a=o(t/(\ln t)^2)$,

~~~math
      \frac1{B-1}\sum_q u_q
      \left(\frac{\ln|\mathop{\mathrm{Res}}(P_a,P_{aq})|}{d}-\ln q\right)
                        =o(1).
~~~

Even if only $g\le(9/4+o(1))W$, we have $E+\psi(1)+\chi(1)=o(t)$. With the same $A=\sqrt t/\ln t$ the weighted mean

~~~math
 \frac{\sum_{a\le A,\ a\ {\rm prime}} (\psi(a)+\chi(a))^2/a}
      {\sum_{a\le A,\ a\ {\rm prime}}1/a}=o(t^2)
~~~

follows from (6) and (9). These restrictions come from one residual shared by every dilation. The argument gives no uniform positive lower bound on $g$ when all the primitive twist products are small.
