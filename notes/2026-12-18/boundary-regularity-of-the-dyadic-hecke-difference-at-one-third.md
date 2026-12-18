# Boundary regularity of the dyadic Hecke difference at one third

The logarithms of the actual minimum scores give a Lambert series with a level-two Eisenstein comparison. Its failure to satisfy the doubling equation has a continuous Fourier series on the circle after taking a primitive of its dyadic terms. Positive Hölder regularity of this boundary function at **any one real point** would prove a positive Mahler gap. At the rational point $1/3$, two sequences of increments distinguish the question of a degree-ten first drop from the weaker question of a positive gap.

## The level-two equation and its dyadic coefficients

For a minimal polynomial $P$ of a nontorsion algebraic unit, write $P^{[m]}$ for the monic polynomial on the $`m`$th powers of its roots, retaining multiplicities. Define the log score $`g_m=\ln\min_P 2^{\deg P}\|P^{[m]}\|_1`$, with the sum of absolute coefficients as norm. Put $h=\inf_P\ln M(P)$. For $q=e^{2\pi iz}$ form

~~~math
 L(q)=\sum_{m\ge1}g_m\frac{q^m}{1+q^m},\qquad
 E(z)=\frac{2E_2(2z)-E_2(z)}{24}
     =\frac1{24}+\sum_{m\ge1}m\frac{q^m}{1+q^m}.
~~~

The weight-two Eisenstein series on $\Gamma_0(2)$ satisfies $U_2 E=E$, where $U_2$ takes the coefficient at $2n$ to index $n$. The actual series is unconditionally close in one sense. Uniformly on $|q|=e^{-t}$ the difference $L-h(E-1/24)$ is $o(t^{-2})$ as $t\downarrow0$. Indeed $g_m-mh=o(m)$, and the absolute error is bounded by $\sum_m |g_m-mh|/(e^{mt}-1)$. After any fixed prefix the sum with weights $m$ is $O(t^{-2})$ by comparison with the integral of $v/(e^v-1)$. The prefix costs $O(t^{-1})$. This estimate allows $h=0$. [Eisenstein series](https://wstein.org/books/modform/modform/eisenstein.html) · [Score bounds and convergence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

Set $m_j=64\cdot 2^j$, $a_j=g_{m_j}/m_j$, $\mu_j=a_j-a_{j+1}$, and let $d_j$ be the least winning degree at $m_j$. Root squaring and testing the winner at the next width give

~~~math
  \frac{d_j\ln 2}{2}\le m_j\mu_j\le\frac{3d_{j+1}\ln 2}{2},
  \qquad a_j\downarrow h.
~~~

Expanding the Lambert kernel at powers of two gives $`[q^{m_j}]\,(I-U_2)L=2g_{m_j}-g_{2m_j}=2m_j\mu_j`$. Thus the following function is determined by coefficients of the actual Hecke difference. Its series converges uniformly because $\sum_j\mu_j=a_0-h$.

~~~math
 B(x)=\sum_{j\ge0}\mu_j\cos(2\pi m_jx).
~~~

## How regularity at one point controls the degrees

Write $\beta=\limsup_j \ln d_j/\ln m_j$. Then $0\le\beta\le1$, since the degree penalty bounds $d_j=O(m_j)$. At **every** real $x$, the supremum of the exponents $0\le s\le1$ for which $|B(x+t)-B(x)|=O_x(|t|^s)$ is exactly $1-\beta$.

The two degree bounds above give $\limsup_j\ln(m_j\mu_j)/\ln m_j=\beta$. For $0<s<1-\beta$ one has $\mu_j=O(m_j^{-s})$. Splitting the series at $m_j=1/|t|$ and using $|\cos(u+v)-\cos u|\le\min(2,|v|)$ gives a uniform $O(|t|^s)$ bound. Conversely choose a Schwartz function $\psi$ whose Fourier transform, in the convention with exponent $-2\pi i x\xi$, is smooth, supported in $(3/4,5/4)$ and equals one at 1. Then

~~~math
 \int_{\mathbb R}\psi(u)\big[B(x-u/m_j)-B(x)\big]\,du
      =\tfrac12\mu_j e^{2\pi i m_jx}.
~~~

The frequency window selects exactly one positive frequency after dilation. A pointwise bound of order $s$ makes the integral $O_x(m_j^{-s})$. Use the bound where $|u|/m_j$ is small and rapid decay with boundedness of $B$ on the complement. This proves the exponent formula, including both endpoint values as suprema. [Johnsen's frequency localization for lacunary series](https://arxiv.org/abs/1610.06354)

In particular any positive exponent at one point gives $a_j-h=\sum_{k\ge j}\mu_k=O(m_j^{-s})$ for some $s>0$. A zero infimum would instead give $a_j\ge(9/4-o(1))(\ln\ln m_j/\ln m_j)^3$ by Louboutin's degree-height bound. Indeed a minimizing degree is $O(m_j)$ and must tend to infinity if $h=0$, by bounded-degree finiteness. The function $\ln\ln d/\ln d$ is decreasing for sufficiently large $d$. If the increment is even $O_x(|t|)$ at one point, the integral gives $m_j\mu_j=O(1)$, so the winning degrees are bounded and a unit attains the infimum. [Louboutin's asymptotic constant as recorded by Voutier](https://arxiv.org/pdf/1211.3110#page=2)

## Two increments at the cusp

Put $D(t)=B(1/3+t)+B(1/3-t)-2B(1/3)$. Every $m_j$ is prime to three, so $\cos(2\pi m_j/3)=-1/2$ and

~~~math
                 D(t)=\sum_{l\ge0}\mu_l(1-\cos(2\pi m_l t))\ge0.
~~~

At $t=1/(2m_j)$, **every width after $m_j$ disappears exactly**. Set $w_k=2^k(1-\cos(\pi/2^k))$ and $W_j=\sum_{k=0}^j w_k$. The normalized increment is

~~~math
 A_j=\frac{m_jD(1/(2m_j))}{W_j}
     =\frac{1}{W_j}\sum_{k=0}^j w_k\,m_{j-k}\mu_{j-k}.
~~~

Under persistence of the degree-ten benchmark, $A_j<(23/2)\ln 2$ for every $j$. This uses the coefficient bound $2g_m-g_{2m}<23\ln 2$ when the benchmark wins at both widths. Even the elementary bounds $10\ln 2\le g_m-m\ln M(P_0)\le20\ln 2$ give $A_j\le15\ln 2$. After a first strict drop every subsequent winning degree is at least 56, hence $\liminf A_j\ge28\ln 2$. Indeed $w_k=O(2^{-k})$, so the total normalized weight on any fixed initial segment of widths tends to zero. A strict upper bound below $28\ln 2$ along an unbounded sequence would therefore prove sharp benchmark persistence. More generally $\liminf A_j<\infty$ is equivalent to attainment. If no unit attains $h$ then $d_j\to\infty$ by bounded-degree finiteness and the term $k=0$ forces $A_j\to\infty$. An attaining unit of degree $d$ gives $0\le g_m-mh\le2d\ln 2$ at every width and hence a bounded sequence $A_j$. [Two-width benchmark bound](a-positive-theta-kernel-for-the-dyadic-winning-degrees.md#a-coefficient-bound-when-the-benchmark-wins-twice) · [Degree threshold and persistence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

At $t=1/(3m_j)$, **every width from $m_j$ onward has exactly the same weight**. The contribution of the preceding widths is nonnegative, so

~~~math
   D(1/(3m_j))\ge\tfrac32(a_j-h).
~~~

The factor $3/2$ is optimal even if one averages the increment over a probability distribution of steps at this center. Writing $K(x)=1-\cos(2\pi x)$, one has $(2K(x)+K(2x))/3=3/2-(2/3)(\cos(2\pi x)+1/2)^2$. The first two expected future weights therefore cannot both exceed $3/2$, and the specified step attains it at every future width. Applying the preceding degree-height bound proves

~~~math
  h=0\quad\Longrightarrow\quad
  \liminf_{j\to\infty}
  \frac{D(1/(3m_j))}{(\ln\ln m_j/\ln m_j)^3}\ge\frac{27}{8}.
~~~

Thus a strict upper estimate below $27/8$ along one sequence would already prove a positive gap. This permits much slower decay than any positive Hölder power. The Eisenstein series supplies the exact doubling equation for comparison. Estimating the actual increments with either of the required upper bounds remains open.
