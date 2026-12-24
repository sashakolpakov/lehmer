# The degree correction in the finite prime bound

## A lower bound at every multiplier

Take any odd prime $p$, an integer $`n\le\lceil\log_2 p\rceil`$ and $`x\in\mathbb F_p^\times`$ of order at least $n$. Put

~~~math
   g=\frac1n\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,\qquad
   t=\ln n,\quad Z=\frac t{\ln t},\quad W=Z^{-3},\quad
   Y=\tfrac43 Z^2\ln Z,\qquad \rho_*=\frac{4t}{27W}.
~~~

The same bounds hold for minus the log largest probability divided by $n$, or for any Rényi entropy of nonnegative order divided by $n$, using independent fair bits. They also apply with $x$ any nontorsion algebraic unit, taking the reading in its number field. All logs are natural and all limits let $n\to\infty$.

Use indices $j=1$ and the primes $q\le 2Y$. Give index one weight $`u_1=1`$ and the primes arbitrary real weights $`u_q\ge0`$. Define

~~~math
 \begin{aligned}
   B&=\sum_j u_j,\qquad V=\sum_j j u_j,\qquad S=\sum_j u_j^2,
                 \qquad \rho=\frac{2BV}{S},
   \\ \lambda&=\frac{2\sum_q u_q\ln q+\sum_j u_j^2\ln(u_j/B)}{S}
                        -\left(\tfrac32-\ln4\right),
   \\ F_0(t)&=\max_u\frac{\lambda-t}{\rho},\qquad
   F(t)=\max_u\frac{\lambda-t+\ln(\rho t/2)+1}{\rho}.
 \end{aligned}                                                        \tag{1}
~~~

Omit zero terms. Both maxima exist for large $t$. The first uses the degree bound $d\le n$ alone in the determinant estimate below. The second includes the cost of a degree $d$ in the original binary reading.

**Theorem.** Uniformly over the inputs,

~~~math
 \boxed{\begin{aligned}
 g &\ge F(t)+\frac{2+\ln(\pi/4)-o(1)}{\rho_*},
 \\ F(t)-F_0(t)&\sim\frac{5\ln t}{\rho_*},
                   \qquad F_0(t)\sim\tfrac94 W .
 \end{aligned}}                                                       \tag{2}
~~~

The exact maxima avoid an asymptotic error in the prime sums larger than the correction. The improvement $`5\ln t/\rho_*`$ compares **the same** prime tests before and after accounting for the degree. It is smaller than any fixed order in $1/\ln t$ relative to the leading rate. We compare with the [earlier expansion](../2026-12-22/the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime) below.

Suppose the scaled difference $`\rho_*(g-F(t))`$ stays bounded above. In the prime case there is a nontorsion algebraic unit $\alpha$ reducing to $x$, with the same entire binary partition. In the number field case take $\alpha=x$. Write $d=\deg\alpha$. Multiply all conjugates of $\alpha$ differing from it by roots of unity, including $\alpha$ itself. Write $P$ for the minimal polynomial of that product, $`d_0=\deg P`$, and set

~~~math
      d_*=\frac{2n}{t\rho_*}=\frac{27}{2}\frac{nW}{t^2},
          \qquad \Psi(a)=a-1-\ln a \quad(a>0).
~~~

Then

~~~math
  \boxed{\displaystyle
    \rho_*(g-F(t))\ge \Psi(d/d_*)+\ln(d/d_0)
                 +\frac{\ln|\mathop{\mathrm{disc}}P|}{d_0}-o(1).}       \tag{3}
~~~

In particular $`d\asymp d_*`$ and the polynomial root discriminant is bounded. For an eventual upper bound $C$ on the left, every limit point of $`d/d_*`$ belongs to the compact set where $\Psi\le C-2-\ln(\pi/4)$. If the left side minus the discriminant term tends to zero, then $`d/d_*\to1`$ and eventually $`d=d_0`$. Thus the [degree scale at changes of algebraic lines](the-critical-degree-on-changing-algebraic-lines.md#a-threshold-at-entries-alone) occurs also in a bound at one width with no assumption on the other widths.

## The determinant with real weights

The class product used above has log Mahler measure $H=\ln M(\alpha)$ and no two distinct conjugates have torsion quotient. Indeed the classes all have the same size by transitivity. Their products differ from the corresponding powers of representatives only by roots of unity, so products from different classes have nontorsion quotient. The products form a single orbit, and the moduli in each class agree. Thus $`d/d_0`$ is the class size.

For **any** finite list of prime indices and weights as above we have

~~~math
      \boxed{\displaystyle
      \ln d_0-\frac{\ln|\mathop{\mathrm{disc}}P|}{d_0}
                                   \ge\lambda-\rho H.}               \tag{4}
~~~

We give the argument since ordinary row norm estimates for integer multiplicities need a rounding step that costs logarithms on this scale.

For positive integral multiplicities $`m_j`$ at the retained indices let $`N=d_0\sum_j m_j`$. Use each root of the polynomial $`P_j`$ on the $`j`$th powers of the roots of $P$ with multiplicity $`m_j`$. Each list has $`d_0`$ distinct members, so the power order is a full rank suborder of the original order and $`|\mathop{\mathrm{disc}}P_j|\ge|\mathop{\mathrm{disc}}P|`$. The lists are disjoint by their distinct log measures $jH$ and irreducibility. Also $`P_q\equiv P\bmod q`$ by Frobenius. Evaluating at a root of $P$ and taking its norm gives $`|\mathop{\mathrm{Res}}(P,P_q)|\ge q^{d_0}`$.

Let $\mathcal V$ be the squared absolute confluent Vandermonde determinant with normalized Taylor rows at these nodes. The discriminant and resultant estimates give

~~~math
       \ln\mathcal V\ge
        \sum_j m_j^2\ln|\mathop{\mathrm{disc}}P|
                              +2d_0m_1\sum_q m_q\ln q .
~~~

As in the [folded determinant argument](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution), an upper bound on the log squared determinant for nodes on the unit circle applies here with added cost at most $`2d_0H(\sum m_j)(\sum j m_j)`$. Indeed in the product of differences divide each difference by its larger node in modulus. Ordering by modulus makes the remaining product up to phase a polynomial in adjacent ratios. Its maximum is attained with all those ratios on the unit circle. The cost from each larger node is bounded using its positive log modulus and at most $N$ other nodes counted with multiplicities.

At a unit node $z$, the row of order $a$ has entries $\binom{k}{a}z^{k-a}$ for $`0\le k<N`$. By adding lower rows at the same node we may replace the binomial by **any** polynomial in $k$ with leading term $k^a/a!$. For $a>0$ choose

~~~math
        \frac{2(N/4)^a}{a!}T_a(2k/N-1),
                 \qquad T_a(\cos v)=\cos(av).
~~~

It has the required leading term and the row norm is at most $2\sqrt N(N/4)^a/a!$. The norm for $a=0$ is $\sqrt N$. By Hadamard, one node of multiplicity $m$ therefore contributes to the upper bound at most

~~~math
 \begin{aligned}
     m^2\ln N-m(m-1)\ln4-2\sum_{a=1}^{m-1}\ln(a!)+O(m)
         &=m^2\big(\ln(N/m)+\tfrac32-\ln4\big)+O(m\ln(2m)).
 \end{aligned}
~~~

Here $`\sum_{a<m}\ln(a!)=\sum_{k<m}(m-k)\ln k=\tfrac12m^2\ln m-\tfrac34m^2+O(m\ln(2m))`$. Take $`m_j=\lfloor L u_j\rfloor`$ and let $L\to\infty$ at fixed polynomial and weights. Divide both bounds by $`d_0L^2S`$ before taking the limit. Since $`N/m_j\to d_0B/u_j`$ for each positive weight, comparison proves (4).

## The optimal slope of the two finite maxima

For either objective in (1), maximizing weights satisfy

~~~math
             \rho\sim\rho_*,\qquad \lambda\sim4t/3 .                 \tag{5}
~~~

To see this, let $`\mu=Z^{-2}\sum_q\delta_{q/Y}`$, with $q\le2Y$ prime. It converges weakly to $`(2/3)\,dx`$ on $[0,2]$ by the prime number theorem. Write $`f(q/Y)=Zu_q`$ and put

~~~math
   a=\int f\,d\mu,\qquad b=\int x f(x)\,d\mu(x),\qquad
   Q=\int f^2\,d\mu=\sum_q u_q^2 .
~~~

We have $B=1+Za$, $V=1+YZb$ and $S=1+Q$. Uniformly for $Q=O(1)$,

~~~math
         \frac{\lambda}t=\frac{4a}{1+Q}+o(1),\qquad
         \frac{\rho W}t=\frac{8ab}{3(1+Q)}+o(1).                    \tag{6}
~~~

Indeed $\ln q/\ln Z\to2$ in squared mean under $\mu$, by boundedness and uniform convergence away from zero, so Cauchy–Schwarz applies. The log weight term is $O(\ln t)$ since the weights are bounded above, $1\le B=O(Z)$ and $`u^2|\ln u|\ll Z^{-3}`$ for $`0<u\le Z^{-2}`$.

The choice $`f(x)=\frac32(1-x)_+`$ gives $(a,b,Q)\to(1/2,1/6,1/2)$ and both objectives are then asymptotic to $(9/4)W$. At any weights, $2\le\rho\ll Y Z^2$ by Cauchy–Schwarz and the number of indices. The log weight term in $\lambda$ is nonpositive. Consequently a nonnegative objective requires

~~~math
         t-O(\ln t)\le\lambda\le
              \frac{2\ln(2Y)Za}{1+Q}
                          \ll\frac{t\sqrt Q}{1+Q}.
~~~

Thus $Q$ is bounded, $a$ is bounded below, and so is $b$ by Cauchy–Schwarz on a sufficiently small fixed neighborhood of zero. These compactness bounds and continuity, with $u^2\ln u=0$ at zero, prove existence of the maxima.

Pass to a subsequence on which $a,b,Q$ converge to $`a_0,b_0,Q_0`$. For fixed $c>0$, Cauchy–Schwarz applied to $`(1-x/c)_+`$ gives

~~~math
      (a_0-b_0/c)_+^2\le Q_0\frac23\int_0^\infty(1-x/c)_+^2dx
                                       =2cQ_0/9 .
~~~

Take $`c=3b_0/a_0`$. Then

~~~math
        Q_0\ge\frac{2a_0^3}{3b_0},\qquad
        Q_0+6a_0b_0\ge4a_0^2\ge4a_0-1 .
~~~

Consequently the limit of either nonnegative objective divided by $W$, namely $`(4a_0-1-Q_0)/((8/3)a_0b_0)`$, is at most $9/4$. For maximizers there must be equality throughout, forcing $`(a_0,b_0,Q_0)=(1/2,1/6,1/2)`$. This proves (5) and the leading asymptotics. Evaluate the difference of the objectives at the two choices of maximizers to bound $`F-F_0`$ on both sides. By (5) both evaluations are asymptotic to $`5\ln t/\rho_*`$, proving the second line of (2).

The earlier [four scalar equations (3)–(5)](../2026-12-22/the-next-term-in-the-prime-cycle-growth-bound.md#a-lower-bound-given-by-four-scalar-equations) are also available as trial weights. To make the comparison precise, in the notation of that calculation choose $H$ on its small branch with $`Z'R C_*(1/R)=t`$, denoting its $Z$ by $Z'$. Thus $H\sim(9/4)W$, $R\sim2\ln Z$, $`Z'\sim\sqrt{2/3}\,Z`$ and $X=(Z')^2R\sim Y$. The trial weights from its [prime sums (7)](../2026-12-22/the-next-term-in-the-prime-cycle-growth-bound.md#from-prime-weights-to-the-implicit-bound) are supported below $(1+o(1))X$ and satisfy $Q=O(1)$ and $\rho\asymp t/W$. The identity there gives

~~~math
          \lambda-\rho H=t+O(t e^{-c\sqrt{\ln t}}),
~~~

for some $c>0$, since the log weight term just bounded fits the error. Thus $`F_0(t)\ge H-O(W e^{-c\sqrt{\ln t}})`$, preserving every fixed order of that lower expansion. We make no assertion comparing the small correction in (2) to the sign of the error in this approximation.

## The degree cost in a single binary word

It suffices to work along sequences with $`\rho_*(g-F(t))`$ bounded above. In particular $g\le(9/4+o(1))W$. For a fair binary sum of length $n$, write $A$ for minus the log largest probability, $b$ for minus the log collision probability and $`S_n`$ for the log support. The [binary atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $`A\le ng\le S_n\le96A`$ and $`b\le S_n`$. Hence $b/n=O(W)$.

Use the [ordinary collision and peak formula (1)](../2026-12-21/a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#the-ordinary-cost-and-the-cost-of-higher-derivatives) in the prime or polynomial model. It gives a monic integral unit polynomial $G$ vanishing at $x$, with $`H_G=\ln M(G)\ll W`$ and an excess $E$ satisfying

~~~math
       (\deg G)\ln(n/b)\ll E,\qquad
       A=nH_G+(1+o(1))E+O(nH_G e^{-c/H_G}).
~~~

Thus $\deg G\ll nW$ and $`H_G\le(1+o(1))g`$. In the prime case every cyclotomic factor vanishing at $x$ would have order index $k\ge n$, hence degree at least $`n/(1+\log_2 n)`$ for large $n$. Indeed $k/\varphi(k)$ is at most the product of $(i+1)/i$ over the first $\omega(k)$ indices, and $`\omega(k)\le\log_2 k`$. This contradicts the degree bound. Take a root $\alpha$ of any irreducible factor vanishing at $x$, which reduces to $x$ by the evaluation homomorphism. In the number field case the minimal polynomial of $\alpha=x$ divides $G$ already. In either case

~~~math
       d\ll nW,\qquad H=\ln M(\alpha)\le H_G\le(9/4+o(1))W.
~~~

In the prime case the binary partitions agree. A word difference nonzero at $\alpha$ would have nonzero absolute norm at most $`n^d e^{nH}=\exp(o(n))<p`$, so cannot vanish at $x$.

Apply (4) to the class product of $\alpha$, taking any maximizing weights for $F(t)$. Since $`d_0\le d\le n`$ and the discriminant is a nonzero integer, (5) gives

~~~math
           H\ge(\lambda-t)/\rho\sim(9/4)W,\qquad
           \ln d_0\ge\lambda-\rho H\ge (1-o(1))t.
~~~

Thus $H\sim(9/4)W$, $\ln d\sim t$, and $n/(dt)\gg1/(Wt)$ grows faster than $(\ln t/\ln\ln t)^3$. The [full leading excess (1)](the-full-leading-excess-at-the-cubic-threshold.md#binary-readings-at-bounded-powers) with just one unit, power one and multiplicity one now gives, at both endpoints $`A,S_n`$ and so for every intervening reading,

~~~math
                       ng=nH+(1+o(1))dt/2 .                          \tag{7}
~~~

Put $z=\rho dt/(2n)$. Subtract $\rho F(t)$ using (1), (4) and (7). The result is

~~~math
     \rho(g-F(t))\ge (1+o(1))z-1-\ln z
                       +\ln(d/d_0)+\frac{\ln|\mathop{\mathrm{disc}}P|}{d_0}.
~~~

The last two terms are nonnegative, so $z$ stays bounded above and away from zero. The scaled difference on the left is now bounded on both sides. We may replace $\rho$ by $`\rho_*`$ there and in $z$ at cost $o(1)$ by (5). This proves (3). The minimum of $\Psi$ is zero, attained only at one. Since $`d/d_0`$ is a positive integer, the stated equality consequence follows.

For completeness, the root discriminant term has lower bound $2+\ln(\pi/4)-o(1)$. In the embedding space of the power basis of a root of $P$, use one real coordinate for each real place and the real and imaginary parts for each of the $`r_2`$ complex pairs. The covolume is $`2^{-r_2}\sqrt{|\mathop{\mathrm{disc}}P|}`$ by the Vandermonde determinant. The region where the sum of the absolute values over all embeddings is less than $`d_0`$ contains no nonzero lattice point by the integral norm and the arithmetic-geometric mean inequality. Its volume is $`2^{d_0}(\pi/8)^{r_2}d_0^{d_0}/d_0!`$ by polar integration in each complex coordinate. Comparing the half-sized region with the covolume gives

~~~math
      \sqrt{|\mathop{\mathrm{disc}}P|}\ge
                         (\pi/4)^{r_2}d_0^{d_0}/d_0!.
~~~

Use $`r_2\le d_0/2`$, $`d_0\to\infty`$ and Stirling's estimate. This proves the first line of (2) since any violation by a fixed amount on the scale $`1/\rho_*`$ would be among the sequences just considered.

## Further restrictions at bounded scaled difference

Under the hypothesis of (3) write $`v_i`$ for the log moduli of the roots of $P$ and put

~~~math
     \beta=\frac{\sum_{v_i v_j>0}\min(|v_i|,|v_j|)}{2d_0 H}.
~~~

Then $\beta=O(1/t)$. Also there is a set $\mathcal Q$ of all but $o(Z^2)$ primes in $[Y/4,Y/2]$ such that, writing $\mathbb E$ for uniform averaging in that set, with ordered distinct pairs for the last estimate,

~~~math
 \begin{aligned}
    \mathbb E_q\frac{\ln|\mathop{\mathrm{disc}}P_q|}{d_0}&=O(1),
    \\ \mathbb E_q\left(\frac{\ln|\mathop{\mathrm{Res}}(P,P_q)|}{d_0}-\ln q\right)
                         &=O(1/Z),
    \\ \mathbb E_{q\ne r}\frac{\ln|\mathop{\mathrm{Res}}(P_q,P_r)|}{d_0}
                         &=O(1/Z^2).
 \end{aligned}                                                        \tag{8}
~~~

Indeed the following nonnegative terms may be added on the right in (4).

~~~math
 \begin{aligned}
 &\frac{2H\beta}{S}\sum_{j,k}u_j u_k\min(j,k)
      +\frac1{d_0 S}\sum_q u_q^2\ln
                 \frac{|\mathop{\mathrm{disc}}P_q|}{|\mathop{\mathrm{disc}}P|}
 \\ &\quad+\frac2{d_0 S}\left(
       \sum_q u_q\ln\frac{|\mathop{\mathrm{Res}}(P,P_q)|}{q^{d_0}}
            +\sum_{q\lt r}u_q u_r\ln|\mathop{\mathrm{Res}}(P_q,P_r)|\right).
 \end{aligned}
~~~

The discriminant and resultant terms restore the omitted factors in the lower bound for $\mathcal V$. For the first term the [radial identity (3)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) saves the ordered sum of same-sign minima in the upper bound, using $`\min(j|v_i|,k|v_l|)\ge\min(j,k)\min(|v_i|,|v_l|)`$. This leaves the Chebyshev row estimate unchanged.

By the proof of (3) these terms are bounded for weights maximizing $F$. In the notation of (6) we have $`\int|f-f_*|^2d\mu=o(1)`$ with $`f_*(x)=\tfrac32(1-x)_+`$. Indeed both squared norms tend to $1/2$ and $`\int ff_*\,d\mu\ge\tfrac32(a-b)\to1/2`$. Thus we can take $\mathcal Q$ to consist of primes of the indicated interval with $`u_q\ge 1/(2Z)`$. This gives (8) since $`|\mathcal Q|\asymp Z^2`$, $S\asymp1$ and $`\ln|\mathop{\mathrm{disc}}P|/d_0`$ is bounded. Restrict the first sum to $j,k\in\mathcal Q$ to see that its contribution is $\gg H\beta Z^2Y\gg t\beta$, proving the bound on $\beta$.

## Interpolation and the degree at a change

The result holds also for real $n=e^t$ with $g$ the interpolated entropy at a unit $\alpha$. Specifically, put $m=\lfloor n\rfloor$ and take

~~~math
          g=\frac{(m+1-n)h_m(\alpha)+(n-m)h_{m+1}(\alpha)}n
~~~

using Shannon entropies of the fair binary readings. Use the weights at $t$ throughout. The numerator differs from $`h_m`$ by at most $\ln2$, so the bounds on $d,H$ above follow by applying the polynomial argument at $m$. The leading excess applies at $m,m+1$, giving (7) by interpolation. This proves (2)–(3) without regularity assumptions on the maximizing weights as $t$ varies.

In particular, for the [minimum](the-critical-degree-on-changing-algebraic-lines.md#a-threshold-at-entries-alone) $s(t)$ the bound on the degrees applies to **every** active unit, including ties. If $`\rho_*(s(t)-F(t))`$ is bounded above just at entries into different algebraic lines, the upper endpoint in (3) bounds the limsup of the incoming degrees divided by $`d_*`$. The estimate does not establish such an upper bound on the entropy difference. The lower bound in (2) still tends to zero, so uniform exponential growth remains open.

## A sharper necessary degree at a change of line

There is also a consequence under failure of uniform growth **alone**. For all sufficiently large $t$ the maximizer of $`F_0(t)`$ is unique. Write $`\rho_0(t)`$ for its value of $\rho$ and put

~~~math
               D_0(t)=\frac{2e^t}{t\rho_0(t)}
                            \sim \frac{27}{2}\frac{e^t W}{t^2}.
~~~

Follow any choice of minimizing units for $s(t)$ as in the [entry theorem (1)](the-critical-degree-on-changing-algebraic-lines.md#a-threshold-at-entries-alone), recording the reduced degree $`d_0(t)`$ of the incoming line at a change. If uniform growth fails, then

~~~math
     \boxed{\displaystyle
       \limsup_{t\to\infty\ \mathrm{at\ line\ entries}}
           \frac t{\ln t}\left(\frac{d_0(t)}{D_0(t)}-1\right)
                                      \ge20 .}                        \tag{9}
~~~

The centering uses the **actual** prime weights of $`F_0`$. Substituting the leading equivalent for $`D_0`$ would lose the precision needed for (9).

### Control of the optimizing weights

For a fixed $t$, write $`c_0=3/2-\ln4`$ and work with

~~~math
     G_t(u)=2\sum_q u_q\ln q+\sum_j u_j^2\ln(u_j/B)
                             -(t+c_0)S-2F_0(t)BV .
~~~

It is nonpositive on the orthant, with maximum zero at the maximizers of $`F_0(t)`$. Every such maximizer vanishes on $5Y/4\le q\le 2Y$. Indeed at a positive coordinate the derivative of $`G_t`$ must vanish. It is

~~~math
     2\ln q-2F_0(t)(V+qB)
        +2u_q\ln(u_q/B)+(1-2t-2c_0)u_q-S/B .
~~~

The first two terms together are $(3-3q/Y+o(1))\ln Z$ uniformly there by the moment limits in (6). All remaining terms are nonpositive.

Fix large $r$ and let $r\le t\le r+1$. Throughout this interval we can therefore maximize on the **same** finite set of primes $q\le 3Y(r)/2$. On this set $`F_0`$ is the supremum of affine functions of $t$. Using an optimizer at each of two arguments as a competitor at the other gives a bound on the absolute difference quotient by the larger of the two corresponding values of $1/\rho$. In particular it is $`O(1/\rho_*(r))`$ by (5).

On every segment between two such optimizers, possibly for different arguments, the Hessian of $`G_t`$ in the prime coordinates is at most $-r I$ as a quadratic form for large $r$. To verify this, write $\mathbf q$ for the column of primes and $\mathbf1$ for the column of ones. The contribution from the last two terms of $`G_t`$ is

~~~math
      -2(t+c_0)I-2F_0(t)(\mathbf1\mathbf q^{\mathsf T}
                                          +\mathbf q\mathbf1^{\mathsf T}).
~~~

With $N$ the number of retained primes, the least eigenvalue of the matrix in parentheses is $\sum q-\sqrt{N\sum q^2}$ by restriction to the span of the two columns. Here and in the rest of this paragraph take $Y,Z$ at $r$. By the prime number theorem $N\sim Z^2$, $\sum q\sim3YZ^2/4$ and $\sum q^2\sim 3Y^2 Z^2/4$. Consequently

~~~math
  \frac{F_0(t)}r\left(\sqrt{N\sum q^2}-\sum q\right)
            \longrightarrow 3\left(\frac{\sqrt3}2-\frac34\right)<1/2 .
~~~

For the log terms let $w$ be the column of prime weights. Their Hessian is

~~~math
   \mathop{\mathrm{diag}}(2\ln(u_q/B)+3)
       -2(w\mathbf1^{\mathsf T}+\mathbf1 w^{\mathsf T})/B
       +S\mathbf1\mathbf1^{\mathsf T}/B^2 .
~~~

It is bounded above by $O(1)I$ since $S=O(1)$ and $B\asymp Z$ throughout the segment by (6). For zero coordinates take the open segment and omit identically zero coordinates. The gradient extends continuously to both endpoints, so the Hessian bound gives strong concavity along the segment. In particular two different maximizers at one argument are impossible.

For optimizers $u,v$ at $t,l\in[r,r+1]$ respectively, the first-order inequalities on the orthant and this concavity give

~~~math
      r\|u-v\|_2^2\le
            \langle\nabla G_t(v)-\nabla G_l(v),u-v\rangle .
~~~

At $v$ the gradient difference has norm at most

~~~math
     2|t-l|\|w\|_2+
      2|F_0(t)-F_0(l)|\,\|V\mathbf1+B\mathbf q\|_2\ll |t-l|,
~~~

since $`YZ^2\asymp\rho_*(r)`$. This proves $`\|u-v\|_2\ll |t-l|/r`$. The linear forms $B,V$ have coefficient norms $O(Z),O(YZ)$ and respective values $\asymp Z,\asymp YZ$. The form $S$ has bounded gradient on this segment. It follows that

~~~math
       |\ln\rho_0(t)-\ln\rho_0(l)|\ll |t-l|/r,\qquad
                       -F_0'(t)=1/\rho_0(t).
~~~

The derivative follows by squeezing between the affine slopes at the two arguments. In particular $`D_0(t)(1+a\ln t/t)`$ is eventually increasing for any fixed real $a$, since the log change on an interval of length $h\le1$ is $`h+O_a(h/r)`$.

### Propagation between entries

If (9) fails, fix $`0<a<20`$ such that every sufficiently late entry has $`d_0(t)\le D_0(t)(1+a\ln t/t)`$. The same upper bound holds for the selected line at every sufficiently late time by monotonicity and constancy of the reduced degree on that line. The [critical degree theorem (2)](the-critical-degree-on-changing-algebraic-lines.md#a-threshold-at-entries-alone) gives $s(t)=O(W)$. At regular arguments we use its [derivative bound (7)](the-critical-degree-on-changing-algebraic-lines.md#integrating-the-derivative-twice) before replacing the entropy error by little-oh. Namely, with $H$ the log measure of the active unit,

~~~math
   -s'(t)\le\tfrac12 d_0(t)e^{-t}(t+O(1))+O(H e^{-c/H}).
~~~

Indeed the active entropy increment is at least the entropy rate, at least $H-O(H e^{-c/H})$. Testing the class product bounds $s(t)$ above by $`H+\tfrac12d_0 e^{-t}(t+O(1))`$. Since $H=O(W)$ the exponential error is $`o(1/(t\rho_*(t)))`$. The derivative estimate therefore gives

~~~math
        -s'(t)\le -F_0'(t)\left(1+a\frac{\ln t}t+O(1/t)\right).
~~~

Integrate to infinity, using local piecewise smoothness and the vanishing of both limits. By (5),

~~~math
     \int_t^\infty\frac{\ln v}{v\rho_0(v)}\,dv
       \sim\frac{27}4\int_t^\infty\frac{(\ln v)^4}{v^5}\,dv
       \sim\frac{\ln t}{4\rho_*(t)} .
~~~

The term with $1/v$ in place of $\ln v/v$ costs $`O(1/\rho_*(t))`$. Thus $`s(t)-F_0(t)\le(a/4+o(1))\ln t/\rho_*(t)`$, contradicting (2) since $`a/4<5`$. This proves (9). The required upper bound on the entering degrees remains open.
