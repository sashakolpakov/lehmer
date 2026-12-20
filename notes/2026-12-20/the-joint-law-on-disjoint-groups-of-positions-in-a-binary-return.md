# The joint law on disjoint groups of positions in a binary return

The [omitted residue class bound](../2026-12-19/what-remains-independent-after-conditioning-on-a-signed-return.md#stationary-limits-at-a-fixed-unit) allows arbitrary dependence on the positions outside one progression. Here the groups can use **all** residue classes. We obtain an exponential bound even when the group size grows faster than the reciprocal of the log measure.

## A finite inequality

Fix a nontorsion algebraic unit $\beta$ of degree $d$, with $0<H=\ln M(\beta)\le 1/10$. Write $I=[0,n)\cap\mathbb Z$ and take $n\ge d$. Use one of two letter laws $\pi_0$ and associated integer digits $D_i$.

* A letter is a pair of independent fair bits, with $D_i$ their difference.
* A letter is an integer $D_i$ with mass proportional to $2^{-D_i^2}$.

Let $C_A$ be the probability of $\sum_{i\in A}D_i\beta^i=0$ under independent letters, and $\nu$ the joint law of the letters on $I$ conditional on this return on $I$. In the binary case it keeps **both** bits at every position. For any probability law $\mu$ supported on that event, use relative entropy in nats and set

~~~math
 \begin{aligned}
       E_J(\mu)&=D_{\rm KL}(\mu_J\Vert\pi_0^J),
       \qquad \tau=\frac{d\ln(6n)+D_{\rm KL}(\mu\Vert\nu)}n ,
       \\ \delta&=e^{-2kH},\qquad
       B=k\tau+(\tau/\delta)^{1/4}+\exp(-c\delta/H).
 \end{aligned}
~~~

**Theorem.** For every $k\ge1$ and every disjoint family $\mathcal J$ of subsets of $I$ of size at most $k$,

~~~math
        \boxed{\displaystyle \frac1n\sum_{J\in\mathcal J}E_J(\mu)
                                                       \ll B.}       \tag{1}
~~~

The constants, including $c>0$, are absolute. For the integer Gaussian law we also have

~~~math
      \boxed{\displaystyle
        \frac1n\sum_{J\in\mathcal J}\ln\frac{C_{I\setminus J}}{C_I}
                 \ll B\qquad(\mu=\nu).}                             \tag{2}
~~~

Thus at a fixed unit, for $\mu=\nu$ and $n\to\infty$, the upper limit in (1) is $O(\exp(-c e^{-2kH}/H))$ even after optimizing the groups. With $0<\epsilon<1/2$ and

~~~math
              k=\left\lfloor (1/2-\epsilon)\ln(1/H)/H\right\rfloor
~~~

this is $O(\exp(-cH^{-2\epsilon}))$. Yet the divergence per site of the **whole** conditioned word is at least $H-O(e^{-c'/H})$, as seen below. Hence along a hypothetical sequence with $H\to0$, even the best such disjoint groups capture a vanishing fraction of the total divergence, provided the widths are taken sufficiently large at each unit.

## The cost of deleting groups

The characteristic function $\phi(t)=\mathbb E e^{2\pi\mathrm i tD_i}$ satisfies $`0\le\phi(t)\le e^{-b\|t\|^2}`$ with an absolute $b>0$, where $`\|t\|`$ denotes distance to the integers. Indeed the binary difference gives $\cos^2(\pi t)$. The Gaussian gives a positive function by Poisson summation, and the mass at $\pm1$ bounds $1-\phi(t)$ below by a constant times $`\|t\|^2`$. Thus zero is the likeliest sum on any mask by Fourier inversion.

We have

~~~math
                         -\ln C_I\le nH+O(d\ln(6n)).                \tag{3}
~~~

In the binary case use the [embedding count and Cauchy–Schwarz](opposite-roots-of-one-random-polynomial-and-a-consecutive-ratio.md#why-the-strict-inequality-is-the-growth-question). In the Gaussian case the words of digits of absolute value at most $n$ have probability bounded below absolutely by the Gaussian tail bound and independence. Their number of distinct readings is at most $e^{nH}(C n^2)^d$ by the same embedding count. In each real embedding, or each real and imaginary component of a complex embedding, the values lie in an interval of radius $n^2\max(1,|\sigma\beta|)^n$. Partition into intervals of length at most $1/2$. Two readings in the same cells have difference of norm less than one and must coincide. Now use maximality at zero.

For $S\subseteq I$ put $g_I(S)=\ln(C_{I\setminus S}/C_I)$. The conditional density of $\nu_S$ relative to the independent letters is at most $\exp(g_I(S))$ since the other positions must hit one target. Thus by data processing,

~~~math
  E_S(\mu)\le D_{\rm KL}(\mu\Vert\nu)+g_I(S),\qquad
              0\le g_I(S)\le C |S|.                                 \tag{4}
~~~

The last bound follows by requiring zero digits on $S$. Also, relative to a product law the divergence on a union of disjoint sets is at least the sum of their marginal divergences, by the chain rule.

For Gaussian digits the gain $g_I(S)$ is superadditive on disjoint sets. Indeed $\ln C_A$ is supermodular in $A$ by the [sum and difference proof for lattice Gaussian sums](an-ordinary-collision-bound-on-every-complex-cycle.md#passing-from-a-subset-to-a-cycle). Use the integer kernel of evaluation at $\beta$ in place of the cycle kernel. The proof requires only that the two coordinate sections intersect in the section on their common coordinates, and the normalization in $C_A$ subtracts a modular function. In particular $g_I(S)$ decreases weakly as $I$ increases with $S$ held fixed.

## Determinant costs of individual groups

Let $a_i$ be the power-basis column of $\beta^i$. For $i\ge d$ put

~~~math
 A_i=\sum_{j\lt i}a_j a_j^{\mathsf T},\qquad
 \lambda_i=\tfrac12\ln\frac{\det A_{i+1}}{\det A_i}
                =\tfrac12\ln(1+a_i^{\mathsf T}A_i^{-1}a_i).
~~~

Each $\lambda_i\ge H$ by the [monic multiple bound](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber). In fact,

~~~math
               X=\sum_{d\le i\lt n}(\lambda_i-H)\ll d\ln(6n).            \tag{5}
~~~

We have $A_d=I_d$. On mapping all columns into the complex embeddings, the factor in row volume is the absolute Vandermonde determinant, at least one by the discriminant. The embedding rows have lengths at most $\sqrt n\max(1,|\sigma\beta|)^n$. Hadamard gives (5).

Omit groups meeting $[0,d)$ or having sum of $\lambda_i-H$ greater than $1/2$. At most $d+2X$ groups are omitted. Their total contribution to either (1) or (2) before division by $n$ is $O(nk\tau)$ by (4) on their union and the disjoint-set inequalities above.

For each fixed $i\ge d$, write $h_j=A_i^{-1/2}a_j$ and, for each remaining group, put

~~~math
                 Q_J=\sum_{j\in J,\ j\lt i} h_j h_j^{\mathsf T}.
~~~

By disjointness $\sum_J Q_J\preceq I_d$. Here and below $\preceq$ is positive semidefinite order. Moreover,

~~~math
               I_d-Q_J\succeq\Delta I_d,\qquad \Delta=e^{-1}\delta.    \tag{6}
~~~

Indeed $\det(I_d-Q_J)$ is the determinant ratio of the prefix without $J$ to the full prefix. It starts at one at $d$. At a retained position the ratio increases weakly, because the smaller Gram matrix has the larger inverse. At a deleted position $j$ it is multiplied by $e^{-2\lambda_j}$. Thus it ends at least $\exp(-2kH-1)$. Each eigenvalue is at most one, proving (6).

## A bound for the inverse after random deletions

Select each remaining group independently with probability $\rho$, with selection indicators $X_J$. Write $S$ for their union. The following estimate at a fixed prefix holds for any deterministic unit vector $u$ and $0<\eta<1$. Put

~~~math
 \begin{aligned}
         B_J&=(1-\eta)Q_J,\qquad B_*=\sum_J X_J B_J,
              \qquad R=(I_d-B_*)^{-1},\qquad r=u^{\mathsf T}Ru .
 \end{aligned}
~~~

Then

~~~math
       \boxed{\displaystyle
         \mathbb E\left[r\,\mathbf1_{r>3/\Delta}\right]
                         \le\frac{12\rho^2}{\eta^2\Delta}.}            \tag{7}
~~~

An individual group may nearly exhaust one direction. We account for its full inverse before bounding the effect of pairs.

Set $Y_J=(I_d-B_J)^{-1}-I_d$, $Y=\sum_J X_JY_J$, and $Y_{-J}=Y-X_JY_J$. By (6), $0\preceq Y_J\preceq B_J/\Delta$, so $\sum_J Y_J\preceq I_d/\Delta$. Multiplication by $`I_d-B_*`$ gives the identity

~~~math
            R-I_d-Y=R\sum_J X_JB_JY_{-J}.
~~~

Since $`\|R\|\le1/\eta`$ and the block row of the matrices $B_J^{1/2}$ is a contraction, independence gives

~~~math
 \begin{aligned}
 \mathbb E\|(R-I_d-Y)u\|^2
   &\le\frac{\rho}{\eta^2}\sum_J\mathbb E\|B_J^{1/2}Y_{-J}u\|^2
    \\ &\le \frac{2\rho}{\eta^2}
      \left(\mathbb E\|Yu\|^2+\rho\sum_J\|Y_Ju\|^2\right)
       \le \frac{4\rho^2}{\eta^2\Delta^2}.
 \end{aligned}
~~~

Here $Y^2\preceq Y/\Delta$, $\mathbb E Y\preceq\rho I_d/\Delta$ and $\sum_J Y_J^2\preceq I_d/\Delta^2$. Now $u^{\mathsf T}(I_d+Y)u\le 2/\Delta$. For $r>3/\Delta$ we have $r\le3\Delta(r-2/\Delta)^2$, which proves (7).

## The weighted phase estimate

We may assume $H/\Delta$ is smaller than a sufficiently small absolute constant. Otherwise the exponential term in $B$ is bounded below absolutely and the theorem follows by (4) on the whole set.

Let $w_i=\eta$ on $S$ and $w_i=1$ elsewhere, and put

~~~math
    A_i^w=\sum_{j\lt i} w_j a_j a_j^{\mathsf T},\qquad
    \lambda_i^w=\tfrac12\ln(1+w_i a_i^{\mathsf T}(A_i^w)^{-1}a_i)
                                                      \qquad(i\ge d).
~~~

As $A_d^w=I_d$ and $A_n^w\succeq\eta A_n$,

~~~math
           \sum_{d\le i\lt n}\lambda_i^w
                      \ge (n-d)H-\tfrac d2\ln(1/\eta).                \tag{8}
~~~

Use $`J(s)=\int_{-1/2}^{1/2} e^{-s t^2}\,dt`$ and $\Phi_c(v)=\ln(J(s)/J(s+c))$ with $s=c/(e^{2v}-1)$. Fourier inversion on the character torus and the [one-dimensional comparison](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#the-one-dimensional-comparison) give

~~~math
       \ln C_{I\setminus S}
          \le b\eta |S|/4-\sum_{d\le i\lt n}\Phi_{b w_i}(\lambda_i^w).
                                                                         \tag{9}
~~~

Indeed majorize the retained factors by $`e^{-b\|a_i^{\mathsf T}y\|^2}`$ and insert $`e^{-b\eta\|a_i^{\mathsf T}y\|^2}`$ at each deleted position at cost at most $e^{b\eta/4}$. In the comparison, along a direction $v$ with $a_i^{\mathsf T}v=1$, the earlier quadratic coefficient is $b v^{\mathsf T}A_i^w v$. Its minimum is $b/(a_i^{\mathsf T}(A_i^w)^{-1}a_i)=bw_i/(\exp(2\lambda_i^w)-1)$. Thus the same convexity proof uses this minimum for $s$ and $bw_i$ for the new coefficient. We discard the nonnegative costs of the first $d$ insertions. In the unweighted case, keeping those first $d$ costs as well gives $-\ln C_I\ge n\Phi_b(H)$ since their cost is $-\ln J(b)$. This proves the lower bound on the divergence of the full return by the [truncation estimate](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs).

At step $i$ use (7) with $`u=h_i/\|h_i\|`$. Then

~~~math
       \lambda_i^w=\tfrac12\ln(1+w_i r(e^{2\lambda_i}-1))
                        \le r\lambda_i ,
~~~

where $r\ge1$ and the inequality is by convexity of the exponential. On $r>3/\Delta$ the expected loss $\lambda_i^w-\Phi_{bw_i}(\lambda_i^w)$ restricted to this event is at most $12\rho^2\lambda_i/(\eta^2\Delta)$. On the other event we use the following two bounds.

* If $\lambda_i>2H$, then $\lambda_i^w\le 3\lambda_i/\Delta\le 6(\lambda_i-H)/\Delta$.
* If $\lambda_i\le2H$, then $\lambda_i^w\ll w_i H/\Delta$. For retained sites the loss is $O(\exp(-c_0\Delta/H))$ by the truncation estimate at fixed $b$. For deleted sites it is at most $O(\eta)$, and the probability of deletion is at most $\rho$.

Take $\rho=\eta^3$. Summing the losses and using (5), (8), (9) and $\mathbb E|S|\le n\rho$ gives

~~~math
 \begin{aligned}
       \mathbb E\,g_I(S)
       &\ll \frac{d\ln(6n)}{\Delta}+d\ln(1/\eta)
            + n\left(e^{-c_0\Delta/H}+\eta^4\right).
 \end{aligned}                                                        \tag{10}
~~~

Indeed the sum from the event in (7) is $O(\eta^4(nH+X)/\Delta)$ and (3) bounds $-\ln C_I$.

By (4) and disjointness, the expected sum of $E_J(\mu)$ over selected groups is bounded by $`D_{\rm KL}(\mu\Vert\nu)+\mathbb E\,g_I(S)`$. Likewise in the Gaussian case the expected sum of the individual gains is at most $`\mathbb E\,g_I(S)`$. Each expectation of a sum is $\rho$ times the full sum over the remaining family. Choose

~~~math
             \eta=\left(\tau/\Delta+e^{-c_0\Delta/H}\right)^{1/4}.
~~~

If $\eta\ge1/2$, use the trivial bounds from (4). Otherwise $\ln(1/\eta)\ll\ln(6n)$ since $\tau\ge1/n$. Divide (10) and the extra divergence by $n\rho$, then restore the omitted groups. This proves (1) and (2), with a smaller absolute $c$.

## All translates and pointwise Gaussian probabilities

Take any finite $J\subset\mathbb Z$ with $1\le |J|\le k$. The translates within $I$ can be colored with $k^2$ colors so that sets of one color are disjoint. Indeed every overlap has displacement in $J-J$, giving at most $k^2-1$ neighbors. Thus

~~~math
            \frac1n\sum_{s:\,s+J\subseteq I} E_{s+J}(\mu)
                                          \ll k^2 B.                 \tag{11}
~~~

At fixed $\beta$, let $\omega$ be any stationary subsequential limit of $\nu$ seen from a uniformly random position as $n\to\infty$. Extend outside $I$ by zero letters. Convexity and lower semicontinuity of divergence, with only a vanishing fraction of translates using the extension, give

~~~math
            \boxed{\displaystyle
            D_{\rm KL}(\omega_J\Vert\pi_0^J)
                        \ll k^2\exp(-c e^{-2kH}/H).}                  \tag{12}
~~~

For Gaussian digits we can also keep the actual group at a specified location. Suppose $J\subseteq I$ has at least $s$ sites before it and at least $s$ after it, with $n\ge2d$. Write $W$ for the interval obtained by dropping $\lfloor s/2\rfloor$ sites from each end of $I$. For every integer $|t|\le\lfloor s/2\rfloor$,

~~~math
                 g_I(J)=g_{I+t}(J+t)\le g_W(J+t).
~~~

Indeed translation preserves all returns, $J+t\subset W\subset I+t$, and supermodularity gives the inequality. Applying (2) on $W$ color by color with $\mu$ the corresponding conditional law yields

~~~math
               g_I(J)\ll \frac{n}{s+1}k^2 B \qquad(\mu=\nu).          \tag{13}
~~~

Here $|W|\ge n/2$, so changing the width in the definition of $B$ costs at most an absolute factor. The lower and upper bounds for **every prescribed integer vector** $v$ on $J$ are

~~~math
      e^{g_I(J)}(1-C\|v\|_1^2g_I(J))
           \le \frac{\nu_J(v)}{\pi_0^J(v)}\le e^{g_I(J)}.              \tag{14}
~~~

To see this, give $y$ in the character torus density $f$ proportional to $\prod_{i\in I\setminus J}\phi(a_i^{\mathsf T}y)$ relative to Haar measure. With $t_i=a_i^{\mathsf T}y$ in turns, $\mathbb E_f\prod_{j\in J}\phi(t_j)=e^{-g_I(J)}$. Hence $`\mathbb E_f\|t_j\|^2\ll g_I(J)`$ for each $j\in J$, since $0\le\phi\le1$ and $`1-\phi(t)\gg\|t\|^2`$. The density ratio in (14) is $e^{g_I(J)}\mathbb E_f\cos(2\pi\sum_{j\in J} v_j t_j)$ by Fourier inversion. The triangle inequality in second norm proves (14).

There is also a deterministic consequence for an arbitrary character $z$ on the same torus. Put $u_i=a_i^{\mathsf T}z$ in turns. Then

~~~math
      \max_{j\in J}\|u_j\|^2
        \ll \sqrt{g_I(J)}\,\exp\!\left(C\sum_{i\in I\setminus J}
                                                    \|u_i\|^2\right).
                                                                         \tag{15}
~~~

Indeed the positive smooth periodic function $\phi$ has bounded second log derivative. Taking second differences along $z$ gives

~~~math
   f(y-z)^2\le f(y-2z)f(y)
               \exp\left(C\sum_{i\in I\setminus J}\|u_i\|^2\right).
~~~

Cauchy–Schwarz therefore bounds $`\int\|t_j\|^2 f(y-z)\,dy`$ by the right side of (15), using $`\mathbb E_f\|t_j\|^4\ll g_I(J)`$. This integral equals $`\mathbb E_f\|t_j+u_j\|^2`$. The triangle inequality gives (15), using the trivial bound when $g_I(J)\ge1$.

For example take any fixed interior fraction $s/n\ge a>0$ and the group size from the introduction. Along units with $H\to0$, choose $n$ sufficiently large at each unit. Then a character with $`\max_{j\in J}\|u_j\|\ge 1/10`$ must retain energy $\gg H^{-2\epsilon}$ outside $J$, uniformly over the choice of that group. The polynomial factor in $k$ is absorbed by the exponential in (13). For $k=O(1/H)$ this gives energy $\gg1/H$, with the implied constant allowed to depend on the bound on $kH$.

## At the original prime width

For binary digits and a fixed unit as above at each sufficiently large bit length $n$ take [reductions of order at least the bit length](opposite-roots-of-one-random-polynomial-and-a-consecutive-ratio.md#why-the-strict-inequality-is-the-growth-question). All signed returns of length $n$ transfer exactly. A nonzero reading divisible at the chosen prime would have integer norm of magnitude at most $n^d e^{nH}<p$. Thus (1) and (11) apply to ordinary binary collisions there. Neither the two-word experiment nor the choice of groups needs any extra copies of the sum.

In particular failure of the uniform gap would provide inputs at arbitrarily large widths at which the total divergence of the returning pairs is asymptotic to $nH$ by (3) and (9), while every disjoint family at the indicated logarithmically enlarged group size has summed divergence $O(n e^{-c H^{-2\epsilon}})$. Ruling out this simultaneous behavior is open.
