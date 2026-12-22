# The count when the width exponent tends to one

## A shrinking interval

Use the [Abel measurement and binary counts](the-binary-count-between-the-first-and-second-powers-of-the-angular-scale.md#closing-the-interval-above-one) for a nontorsion algebraic unit of degree $d$, log Mahler measure $H\to0$ and minimal polynomial $P$. Thus

~~~math
  Z=(9/(4H))^{1/3},\quad L=\ln Z,\quad X=dZL,\quad
  \gamma=4^{-1/3},\quad \mathcal A\longrightarrow\ln2 .
~~~

Write $N$ for the number of consecutive positions starting with exponent zero and let

~~~math
      R=\ln(N/(dZ)),\qquad R=o(L).
~~~

The width exponent $\ln(N/d)/L$ now tends to one. We prove the following for **both** the log support and collision entropy $`W_N`$, at any complex root and every reduction at a prime of bit length at least $N$.

There exists an absolute $\kappa>0$ such that

~~~math
       \boxed{\displaystyle
              R\ge L^{1-\kappa}\quad\Longrightarrow\quad
                      W_N=(\gamma/2+o(1))X .}                         \tag{1}
~~~

In particular this works for $N=\lceil dZ\exp(L/(\ln L)^a)\rceil$ with any fixed $a>0$. This does not follow by taking a limit in the formula for fixed exponents above one. The argument still requires $N/X\to\infty$ at a specified speed and does not cover $N\asymp X$.

## A quantitative substitute for the first slope

Assume $R\ge L^{99/100}$ for the estimates below. We choose $`\kappa<1/100`$ at the end. For a monic unit polynomial $F$ denote its degree by $`d_F`$, log measure by $`H_F`$ and excess over $`vH_F`$ of the log volume of the first $v$ shifts by $`E_F(v)`$. Put $`E_F=E_F(N)`$. By monotonicity and the [calculation of the determinant at every fixed exponent](the-binary-count-across-an-interval-of-widths.md#equality-throughout-the-interval),

~~~math
                  E_P\le(\gamma/2+o(1))X .
~~~

Indeed first use $dZ^{1+\epsilon}$ rounded up, and then take $\epsilon\downarrow0$. Thus the projected cube estimate gives the upper bound $(\gamma/2+o(1))X$ for both counts since $NH+dL=o(X)$.

Write $u$ for the collision entropy. Set $t=X/N=L e^{-R}$ and $\ell=\ln(1/t)\sim R$. Apply the [single logarithm collision bound (1)](../2026-12-21/the-collision-bound-with-a-single-logarithm.md#ordinary-collision-cost-at-the-short-length), using $u/N=O(t)$. At a prime the order is at least $N$ since $`2^d e^{NH}<p`$ bounds the absolute nonzero resultants with $T^i-1$ for $1\le i\le N$. The resulting monic unit polynomial $G$ with $D=\deg G$ satisfies

~~~math
   D\ll X/\ell,\qquad H_G\ll t,\qquad E_G\ll X,\qquad
                  u=NH_G+E_G+O(X/\ell).                              \tag{2}
~~~

Here $Ne^{-c'/\sqrt{t}}=o(X/\ell)$ for every fixed $c'>0$, and replacing $N-D$ by $N$ shifts costs $O(DX/(N-D))$ by concavity. At a prime, $P\mid G$ by the [shift index argument](the-binary-count-across-an-interval-of-widths.md#identifying-a-polynomial-at-the-shorter-width) since the two log volumes are $O(X)=o(N)$. In this case the [projected entropy estimate (11)](recovering-the-ordinary-binary-count-from-the-angular-sum.md#a-consequence-with-no-degree-record-assumption) gives complex collision entropy at most $`NH_G+E_G+O(D)\le u+O(X/\ell)`$. It suffices to prove (1) at a complex root. Remove a maximal pure substitution as in [the last section of the powers of three argument](the-binary-count-between-the-first-and-second-powers-of-the-angular-scale.md#recovering-the-count). Rounding changes $R$ by $o(1)$ and the Abel limit is preserved. Take (2) afresh at this complex reading.

For every divisor $F\mid G$ containing $P$ we have the useful uniform bound

~~~math
             E_F\ge E_G-O(X/\ell).                                    \tag{3}
~~~

Indeed the same projected entropy argument gives $`u\le NH_F+E_F+O(D)`$ and $`H_F\le H_G`$. This provides a numerical error for the comparison needed at each cut.

## Decay of the total cost above a rank

We show that for some absolute $\delta>0$, whenever $L^{99/100}\le R=o(L)$,

~~~math
                         D\ll\frac{X}{\ell^{1+\delta}}.               \tag{4}
~~~

Set

~~~math
   m=\lfloor\ell/(10\ln3)\rfloor,\quad q_i=3^i\quad(m\le i\le2m),
        \quad Q=3^{2m}\le t^{-1/5}.
~~~

Here $L/\ell\ll m^{1/80}$ and $m\asymp\ell$. The minimal polynomials $`P_i`$ of $`\alpha^{q_i}`$ are again distinct and of degree at least $d/2$ by the [powers of three calculation](the-binary-count-between-the-first-and-second-powers-of-the-angular-scale.md#the-first-slope-at-this-width). For any divisor $F\mid G$, the [block and width estimates (5)–(6)](../2026-12-21/removing-dense-fibers-at-one-prime-without-a-degree-cutoff.md#width-bounds) give

~~~math
 d_F\ell\ll E_F,\qquad
 E_F-E_F(\lfloor N/2\rfloor)\ll E_F/\ell,\qquad
 E_F(\lceil8N/t\rceil)\ll E_F .
~~~

They use only $`H_F\ll t`$ and $\ln(N/D)\gg\ell$. The repeated blocks of length $`d_F`$ fit since $D\ll Nt/\ell$.

For $A$ of degree $b=O(mX/\ell)$ containing $r$ of the $`P_i`$ the [angular estimate (3)](the-binary-count-between-the-first-and-second-powers-of-the-angular-scale.md#a-positive-cost-for-each-marked-image) becomes

~~~math
                        E_A+b\gg rX\ell/L .                           \tag{5}
~~~

Indeed $\ln(N/b)\gg\ell$ and $b=O(dZL)$. The width comparison up to $W=\lceil dZ^6\rceil$ therefore costs $O(L/\ell)$. At $W$ the lower bound $`E_A(W)+b\gg rX`$ is unchanged. If this quantity is at most $mX$ the smoothing error is still $o(d)$ and $b^2=o(dZ^{3/2}rdZ)$ in the Fejér estimate. If larger, the lower bound already holds.

We need two cuts, one at a single stride and one at the other $m$ strides together. Here is an estimate for both. Use any $s$ of our strides with index set $I$, and at each take the same input polynomial $B\mid G$ containing $P$, with

~~~math
                  E_B\le E_G+\xi X,\qquad 0\le\xi\le1 .
~~~

For any family $`F_i\mid G`$ indexed by $I$, sort all its powered layers together at the respective strides $`q_i`$. Use $`V_a(F)`$ for the output at rank $a$. Write $w=2sN$, $\Gamma=sX$. By [sorting and interleaving (5)](one-sorted-list-for-all-the-prime-powers-of-a-collision-polynomial.md#a-single-list-of-all-incoming-powers),

~~~math
 \sum_a(E_{V_a(F)}(w)+d_{V_a(F)})
        \ll \sum_{i\in I}E_{F_i}+\Gamma/\ell .                        \tag{6}
~~~

Indeed the proof uses only integer strides, $8Qw\le8N/t$, $sD\ll\Gamma/\ell$ and $s^2DQt\ll\Gamma/\ell$.

Use $`V_a=V_a(B)`$ for our repeated input, with

~~~math
             W_a=E_{V_a}(w)+d_{V_a},\qquad
             T_j=\sum_{a\ge j} W_a,\qquad T_1\ll\Gamma .
~~~

For $m^{1/20}\le j\le m^{1/3}$ choose $`A=V_j`$ and form

~~~math
      R_i=\gcd(B,A(T^{q_i})),\qquad S_i=B/R_i\qquad(i\in I).
~~~

We retain **all** strides in the estimates. At each image the multiplicities in the sorted list of the $`R_i`$ are the original ones capped at the $`j`$th value. Therefore their output list is $j$ copies of $A$ followed by $`V_{j+1},V_{j+2},\ldots`$. By (6),

~~~math
                T_j\ll\sum_i E_{R_i}+\Gamma/\ell .                   \tag{7}
~~~

### The interaction at one rank

Put $`Z_0=\sum_i E_{S_i}`$ and $`P^*_j=\sum_{a\le j}\sqrt{W_a}`$. We show

~~~math
 \boxed{\displaystyle
    \sum_i E_{R_i}\ll
       (\xi+m^{-1/40})\Gamma+jW_j+
                       \sqrt{W_j}\,P^*_j+\sqrt{\Gamma W_j}.}           \tag{8}
~~~

By (5) at most $`O(W_j L/(X\ell))`$ strides have $`A(\alpha^{q_i})=0`$. For the others $`P\mid S_i`$, so (3) and $`E_G=O(X)`$ yield

~~~math
                  Z_0\ge sE_G-O(\Gamma/\ell+jW_j).                   \tag{9}
~~~

Here we used $L/\ell\ll j$.

Use the [circle estimates (9)](one-sorted-list-for-all-the-prime-powers-of-a-collision-polynomial.md#splitting-at-the-common-rank) with logarithmic kernel $V$, pairing $\mathcal B$, energy $\mathcal E$ and folded root measures $`\mu_F`$. Take optimizers $`\nu_i`$ for $`S_i`$ at $\lfloor N/2\rfloor$, with potential errors $`\delta_i\ll E_{S_i}/N`$. Write $\rho$ for the sum of their pushforwards by $`q_i`$. It has mass at most $sD$ and density bounded by $sN$. Write $U=\sqrt{\mathcal E(\rho)}$.

The sorted outputs from $`S_i`$ are **exactly** $`V_a/A`$ for $`a<j`$ and ones thereafter. This follows by subtracting the $`j`$th multiplicity with a floor at zero. Thus the pushed potential inequality gives

~~~math
       V*\rho\le \sum_{a\lt j}V*\mu_{V_a}-(j-1)V*\mu_A
                                   +\sum_i q_i\delta_i .
~~~

Integrate against $\rho$ and apply the upper and lower potential pairing bounds at $w$ to the positive and negative terms respectively. The sum of upper density errors is $`O(sN T_1/w)=O(\Gamma)`$, and the negative terms cost $`O(jsD W_j/w)=O(jW_j)`$. Consequently

~~~math
     U^2\ll U(P^*_j+j\sqrt{W_j})+\Gamma+jW_j+
                                    (sDQ/N)Z_0 .
~~~

Taking square roots after absorption and using $sDQ/N\ll1/\ell$, we obtain

~~~math
     \mathcal B(\rho,\mu_A)
          \ge -O\left(\sqrt{W_j}\,P^*_j+jW_j+
                              \sqrt{\Gamma W_j}+Z_0/\ell\right).
~~~

Indeed the last mixed term is bounded by a constant times $`W_j+(sDQ/N)Z_0`$. The identity on the left is $`\mathcal B(\rho,\mu_A)=\sum_i\mathcal B(\nu_i,\mu_{A(T^{q_i})})`$ by substitution.

As in [the proof of (10)](one-sorted-list-for-all-the-prime-powers-of-a-collision-polynomial.md#splitting-at-the-common-rank), each $`A(T^{q_i})/R_i`$ is coprime to $`S_i`$. By integrality and the potential errors their total pairing with the $`\nu_i`$ is bounded above by $`O(s^2DQt+sDQ Z_0/N)=O((\Gamma+Z_0)/\ell)`$, using $`d_A\le sD`$ and $`H_A\ll sQt`$. Subtract and add to each $`\nu_i`$ the optimizer for $`R_i`$ at the complementary shift count. The cap and mass constraints add, the other cross terms lose at most $`D\sum_i\delta_i`$ and the width changes cost a relative $O(1/\ell)$. Therefore

~~~math
 (1-O(1/\ell))\left(Z_0+\sum_i E_{R_i}\right)
       \le sE_B+O(\Gamma/\ell+jW_j+\sqrt{W_j}\,P^*_j+\sqrt{\Gamma W_j}).
~~~

Substitute (9) on the left to get (8). The improvement here comes from retaining $`P^*_j`$ in place of its upper bound $`\sqrt{jT_1}`$.

### Geometric decay on successive dyadic intervals

Put $\theta=2^{-1/2}$ and

~~~math
    M_b=\sum_{2^b\le a<2^{b+1}} W_a,\qquad
    C_b=\sum_{h=0}^b\theta^{b-h}M_h,\qquad
    A_b=T_{2^{b+1}} .
~~~

For each dyadic interval entirely inside the permitted ranks choose $j$ in that interval with $`W_j\le 2^{-b}M_b`$. Cauchy–Schwarz separately on the preceding intervals gives

~~~math
     \sqrt{W_j}P^*_j
        \le\sum_{h=0}^b\theta^{b-h}\sqrt{M_b M_h}\ll C_b .
~~~

Also $`jW_j\le2M_b`$ and $`\sqrt{\Gamma W_j}\ll m^{-1/40}\Gamma`$. Thus (7)–(8) give, with $\epsilon=\xi+m^{-1/40}$,

~~~math
         A_b\le T_j\ll\epsilon\Gamma+C_b,\qquad
                       \sum_i E_{R_i}\ll\epsilon\Gamma+C_b .          \tag{10}
~~~

Since $`A_{b-1}-A_b=M_b`$ and $`C_b=\theta C_{b-1}+M_b`$, the nonnegative quantity $`U_b=A_b+C_b/2`$ satisfies

~~~math
       U_{b-1}-U_b=\tfrac12M_b+\tfrac{1-\theta}{2}C_{b-1}
                        \gg C_b .
~~~

Consequently $`U_b\le C(\epsilon\Gamma+U_{b-1}-U_b)`$ for an absolute $C$. Rearranging yields

~~~math
             U_b\le\theta' U_{b-1}+O(\epsilon\Gamma)
                                  \quad(0<\theta'<1)
~~~

for an absolute $\theta'$. The initial $`U_{b-1}`$ is $O(\Gamma)$. After any fixed positive multiple of $\ln m$ consecutive intervals, $`C_b\le2U_b\ll(\xi+m^{-\delta_0})\Gamma`$ for some absolute $`\delta_0>0`$ depending only on that multiple. Thus (10) bounds the sum of discarded excesses by the same order at the chosen rank. This deduction only uses the inequalities on the selected consecutive intervals.

## Applying the decay twice

First take $B=G$, $\xi=0$ and just the stride $`q_m`$. Use the intervals inside $[m^{1/20},m^{1/10}]$. At the last selected rank $a$ the single removed divisor $`R_m`$ has excess $`O(m^{-\delta_0} X)`$, and $`S_m`$ has fewer than $a$ preimages of each point under $`q_m`$ among its distinct roots. It retains $P$, since $`W_a\ll X/a`$ whereas a layer containing $`P_m`$ costs $\gg X\ell/L$ by (5). Write $`B=S_m`$ for the new input. The [last displayed inequality in the interaction calculation](#the-interaction-at-one-rank), using the same dyadic estimates as in (10), gives after decreasing $`\delta_0`$ if necessary

~~~math
         E_B\le E_G+O(m^{-\delta_0} X),\qquad
         D-d_B\ll m^{-\delta_0} X/\ell.                              \tag{11}
~~~

Here the second estimate uses the degree lower bound on $`E_{R_m}`$.

For the remaining $m$ strides, [the congruence and lcm calculation (6)–(8)](the-binary-count-between-the-first-and-second-powers-of-the-angular-scale.md#congruences-along-one-sequence-of-powers) gives

~~~math
     \deg\mathop{\mathrm{lcm}}_{m\lt i\le 2m} B_i\ll\sqrt{ma}\,X/\ell ,
~~~

where $`B_i`$ denotes the first powered layer of $B$ at $`q_i`$. The modulus still contributes $m\ln3\asymp\ell$. At width $\lfloor N/Q\rfloor$ we have $(m+\lceil\sqrt{m/a}\rceil)D=o(N/Q)$ and the layer log volumes sum at each stride to $O(X)$ by (11), interleaving and $`NH_B\ll X`$. These are all the size inputs of that calculation.

Now take all these strides together, with $`\xi=O(m^{-\delta_0})`$ as in (11). Use the dyadic intervals inside $[m^{1/5},m^{1/3}]$. At the last selected rank $j$, (10) gives $`\sum_i E_{R_i}\ll m^{1-\delta_1}X`$ for some absolute $`\delta_1>0`$. There are fewer than $j$ nonconstant outputs from sorting the layers of the $`S_i`$, and each divides the lcm just bounded. Thus

~~~math
       m d_B=\sum_i(d_{R_i}+d_{S_i})
            \ll \frac{X}{\ell}\left(m^{1-\delta_1}+j\sqrt{ma}\right).
~~~

Since $`1/3+1/2+1/20<1`$, this and (11) prove (4).

## Using the degree bound directly

Choose an absolute $`0<\kappa<\min(1/100,\delta/(1+\delta))`$. Under (1) we have $\ell\sim R\ge L^{1-\kappa}$, so (4) gives $D=o(dZ)$. Let $b>0$ be fixed. Use the [powered optimizers and weights (17)–(19)](recovering-the-ordinary-binary-count-from-the-angular-sum.md#the-powered-polynomials-at-their-own-widths) with cutoff $T=\lceil dZ\rceil$ and upper prime limit $bZ^2L$. Take the vector $y$ of the optimizer for $G$ at $N$ with coordinates given by its positive Fourier coefficients times $`\sqrt{w_j(T)/(dj)}`$. Then

~~~math
               \|y\|^2\le(2E_G+D)/d.
~~~

For each prime $q$ let $`u_q`$ be the corresponding vector of the normalized powered list in (17) at the link. Omit primes below $Z^2\sqrt L$ and any prime for which $G$ shares a factor of degree $d$ with that list. The latter omission costs at most $D/d=O(Z)$ primes by disjointness. Neither omission affects the leading prime sums. With

~~~math
     \eta_q=Z^{-1}(1-q/(bZ^2L))_+,\qquad v=\sum_q\eta_q u_q ,
~~~

the diagonal estimate, pairwise upper bounds and [prime sums at the two widths](a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#arithmetic-input-at-two-widths) give

~~~math
      \|v\|^2\le\left(\frac{4\gamma b}{6}
                         +\frac{3b^3}{32}+o(1)\right)ZL .            \tag{12}
~~~

Here the long determinant parameter $`2E_P(\lceil dZ^4 L^2\rceil)/X\to4\gamma`$ by the Abel limit.

Pairing against the whole $G$ gives

~~~math
       \langle y,u_q\rangle\le -\ln q+(D/d)qH+o(L).                  \tag{13}
~~~

Indeed use the [factorwise resultant argument (7)–(8)](almost-full-entropy-on-every-mask-up-to-the-square-root-logarithm.md#the-correlation-with-the-powered-lists). The optimizer has energy $O(X)$, cap $O(N)$ and potential error $O(X/N)$ by (2). Here $`P_q`$ denotes the minimal polynomial of $\alpha^q$ for a prime exponent $q$. When $`e=d/\deg P_q>1`$ a shared factor of degree $d/e$ costs $O(X/\sqrt e+X/e)$ before normalization, since $`e E_{P_q}(N)\ll X`$ by interleaving at $2N$ and $2qN\le dZ^4L^2$. After division by $dq/e$ this is $O(ZL/\sqrt q)=o(L)$ in the retained range. Removing it loses at most $(\ln q)/q$ in the required resultant per unit of mass. All other errors in the linked calculation are $O(1+D/T+D/(dZL^2)+t)=o(L)$.

The degree term in (13) is $o(L)$ for every fixed $b$. Hence $-\langle y,v\rangle\ge(b/2-o(1)) ZL$. Setting $b=4\sqrt{4\gamma}/3$ in (12) yields

~~~math
         \frac{2E_G}X\ge
            \frac{b^2/4}{4\gamma b/6+3b^3/32}-o(1)
            =\frac1{\sqrt{4\gamma}}-o(1)=\gamma-o(1).
~~~

Now (2) gives the claimed collision lower bound. The support and prime comparisons at the start of the proof complete (1).
