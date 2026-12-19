# Transferring angular energy to a prescribed positive log measure

If there are nontorsion units of log measure tending to zero, then there must be large families of units of a common degree whose log measures approach **any prescribed positive value** from above, with diverging angular energy per degree. The divergence is quantitative in the distance to that value. Even an adaptively chosen subspace of growing dimension can capture only a small average fraction of the energy.

The proof uses two consecutive choices of exponent, with the same capped density for both steps. Its power images obey a useful inequality whenever two exponents have a large common factor. At an intermediate step the argument also shortens the angular arc needed for a sufficient test of the gap.

## At a fixed positive value

For a monic polynomial $P$ with log Mahler measure $h(P)=\ln M(P)$ write

~~~math
 E_P(n)=\tfrac12\ln\det A_n(P)-n h(P)
~~~

where $A_n$ is the coefficient Gram matrix of its first $n$ shifts. Write $B(P)=E_P(d)/d$ for degree $d$. Fix any $t>0$.

**Theorem.** If the positive gap fails, there are arbitrarily small $\Delta>0$ and degrees $d$ for which a family of size

~~~math
                  s\gg_t \frac{\Delta^{-2}}{\ln^4(1/\Delta)}
~~~

consists of distinct minimal polynomials $P$ of nontorsion algebraic units of degree $d$ with no torsion ratios between distinct conjugates. All satisfy

~~~math
 \boxed{\begin{aligned}
  t+\Delta&\le h(P)\le t+6\Delta,
  \\ B(P)&\gg_t\frac{1}{\Delta\ln(1/\Delta)},\qquad
  \frac1d E_P(\lceil d/\Delta\rceil)\gg_t \frac1\Delta .
 \end{aligned}}                                                        \tag{1}
~~~

The units can all be taken in one cyclic subgroup of one number field, and each generates that field. The same claims hold approaching $t$ from below, with $[t-6\Delta,t-\Delta]$ in place of the displayed interval.

In particular, to prove the gap it would suffice at **one** $t>0$ to establish

~~~math
       B(P)=o\!\left(\frac1{(h(P)-t)\ln(1/(h(P)-t))}\right)
                         \qquad(h(P)\downarrow t)
~~~

uniformly over the indicated class. A bounded upper estimate there would more than suffice. These are sufficient conditions only. We do not establish that upper estimate.

## One density and its images at powers

It suffices to start with the minimal polynomial $Q$ of a nontorsion unit $\alpha$ of small positive $H=\ln M(Q)$ and degree $d$, with no torsion ratios between distinct conjugates, by [taking the product within each torsion class](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices). Put

~~~math
 U=H^{-1/3},\quad L=\ln(1/H),\quad W=UL,\qquad
 n_0=\lfloor c_0 d U^4 L\rfloor,\quad b_0=n_0+d .
~~~

Here $c_0>0$ is a sufficiently small absolute constant. Write $P_m$ for the minimal polynomial of $\alpha^m$ for integers $m\ge1$. Its roots are the distinct $`m`$th powers of the original conjugates, so $\deg P_m=d$, $\mathbb Q(\alpha^m)=\mathbb Q(\alpha)$ and $h(P_m)=mH$. The property of having no torsion ratios persists.

Use the circle of length one and $V(x)=-\ln|2\sin\pi x|$. For a polynomial let its folded measure be the sum over its roots $z$ of the Poisson probability measure at the direction of $z$ with radius $\exp(-|\ln|z||)$, using an atom at radius one. Write $\mu$ for that of $Q$. As in [the capped-density estimates (1)](using-powers-and-rotations-together-at-the-capped-density.md#the-hypotheses-and-the-new-upper-bounds), there is a density $0\le\nu\le b_0$ of mass $d$ satisfying

~~~math
 \begin{aligned}
   V*(\mu-\nu)&\ge-\bar h,\qquad \bar h\ge0,
   \\ A=\mathcal E(\nu)&=\sum_{l\ge1}|\widehat\nu_l|^2/l
             \asymp E_Q(n_0)\gg d W,
   \qquad
   \delta=2d(H+\bar h)\ll A/(U^4 L).
 \end{aligned}                                                        \tag{2}
~~~

Indeed $E_Q(n_0)\gg dW$ by the [fourth-root estimate at this width](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#a-necessary-signal-below-the-degree), and $n_0\bar h\ll A/\ln(n_0/d)$.

Let $\sigma_m$ mean the push of a measure $\sigma$ by multiplication by $m$ modulo one. Then $\mu_m$ is the folded measure of $P_m$, and $\nu_m$ has mass $d$ and still has density at most $b_0$, since its density is the average over the $m$ inverse images. Define

~~~math
                   F_m=\mathcal E(\nu_m)
                     =\sum_{l\ge1}|\widehat\nu_{ml}|^2/l .
~~~

We claim the following two inequalities for all positive $g,i,j$ with $(i,j)=1$,

~~~math
 \boxed{\begin{aligned}
 F_{gi}+F_{gj}&\ge F_g+F_{gij}-\delta g(i-1)(j-1),
 \\ F_m&\le A+\delta(m-1)\qquad(m\ge1).
 \end{aligned}}                                                        \tag{3}
~~~

To see this let $c_q(l)$ be the Ramanujan sum at $l$ and put

~~~math
            D_q=\delta\phi(q)-
                 \sum_{l\ge1}\frac{|\widehat\nu_l|^2}{l}c_q(l)
                        \qquad(q>1).
~~~

All $D_q$ are nonnegative by the [rotated self-resultant inequality (3)](removing-the-largest-spacing-ranks-by-rotating-the-capped-density.md#resultants-after-imposing-the-density-bound). Using $\sum_{q\mid m}c_q(l)=m1_{m\mid l}$ gives

~~~math
              A-F_m+\delta(m-1)=\sum_{\substack{q\mid m\\q>1}}D_q .
~~~

The intersection of the two divisor lists for $gi,gj$ is the list for $g$, while the union lies in the list for $gij$. Adding the nonnegative terms proves (3). In particular the cost in the first line contains just **one** factor $g$.

Whenever $m\ll_t U^3$ and $F_m\gg A$, we get the genuine polynomial bounds

~~~math
 \boxed{\displaystyle E_{P_m}(n)\gg_t
                 A\,\frac{\ln(n/d)}{L}
               \quad(C_0d\le n\le n_0),\qquad E_{P_m}(d)\gg_t A/L .} \tag{4}
~~~

Indeed summing the potential inequality in (2) over inverse images gives $`V*(\mu_m-\nu_m)\ge-m\bar h`$. This is the [push identity used in (4)](using-powers-and-rotations-together-at-the-capped-density.md#one-inequality-for-the-two-indices). Testing the cap $b_0$ with $\nu_m$ gives

~~~math
  E_{P_m}(n_0)+d/2
      \ge \int(V*\mu_m)\nu_m-\tfrac12\mathcal E(\nu_m)
      \ge F_m/2-dm\bar h\gg A
~~~

by (2), since $m\delta=o(A)$. The [comparison of widths (8)](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) now gives
$E_{P_m}(n)+d\gg A\ln(n/d)/L$ for $C_0$ sufficiently large. The $d$ is absorbed using (2). Finally $E_{P_m}(d)\ge E_{P_m}(C_0d)/C_0$ by subadditivity of the log shift volumes, with $C_0$ taken integral.

## Choosing the two factors

Let $`P_*=\lceil C_t U^2/L\rceil`$, with $C_t$ a sufficiently large fixed constant. Take any prime $p$ in $`[P_*,4P_*]`$. All but at most one such prime satisfy $F_p\ge A/3$. Indeed if two fail, (3) at $g=1$ gives a contradiction since $`\delta(4P_*)^2=o(A)`$. There are $\gg_t U^2/L^2$ good primes by the [elementary prime bounds](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides).

For each good $p$ take

~~~math
        a=\left\lfloor\frac{t}{pH}\right\rfloor+2,\qquad
                   q\in\{a,a+1\}.
~~~

For small $H$ these choices are of order $UL$, with constants depending on $t,C_t$. In (3) use $g=p$, $i=a$, $j=a+1$. Uniformly in the prime,

~~~math
        \delta p\,a(a-1)\ll \frac{A}{U^4L}\frac{t^2}{pH^2}
                     \ll \frac{t^2}{C_t}A\le A/12
~~~

on choosing $C_t$ sufficiently large. Consequently at least one of the two choices gives $F_{pq}\ge A/8$. Its exponent $m=pq$ satisfies

~~~math
                  pH\le mH-t\le3pH,\qquad m\ll_t U^3 .
~~~

The selected exponents are distinct, since $q<p$ for small $H$ and $p$ is the largest prime factor. So are their minimal polynomials by their distinct log measures.

To fit all exponents in the factor-six window in (1), partition the good primes between $`[P_*,2P_*]`$ and $`(2P_*,4P_*]`$, and use the more numerous half. Let $P_0$ be its lower endpoint and take $\Delta=P_0H\asymp_t1/(UL)$. Then

~~~math
  \Delta^{-2}/\ln^4(1/\Delta)\asymp_t U^2/L^2,\qquad
     1/(\Delta\ln(1/\Delta))\asymp_t U .
~~~

Applying (4) at $d$ and at $\lceil d/\Delta\rceil$ proves (1). For approach from below take $q$ equal to $\lceil t/(pH)\rceil-2$ or one less. These are positive consecutive integers for small $H$ and the same argument applies.

## An upper bound on common angular approximations

Consider the family just constructed, with $s\gg_t U^2/L^2$ members. At the common width $`n_*=\lceil d/\Delta\rceil`$ use the optimizing densities $\xi_m$ for $P_m$ itself. Let $v_m$ have coordinates $\widehat\xi_m(l)/\sqrt l$ for $l\ge1$. Give the sequence space the real inner product obtained by taking the real part of the complex inner product. For every orthogonal projection $\Pi$ of finite real rank $r$,

~~~math
       \boxed{\displaystyle
       \frac1s\sum_m \frac{\|\Pi v_m\|^2}{\|v_m\|^2}
                                      \ll_t r\,\Delta .}               \tag{5}
~~~

The subspace may be chosen after seeing all of the polynomials. In particular no common space of dimension $o(1/\Delta)$ can capture a fixed positive proportion on average.

For the proof the lower bound $\mathcal E(\xi_m)\gg_t A$ follows from (4) and the optimizing inequalities. We also have

~~~math
 E_{P_m}(n_*)\le D_{P_m}(n_*)\le D_Q(m(n_*+d))\ll_t A ,
~~~

where $D_F$ denotes the log shift volume. The second inequality is [coordinate restriction (6)](a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#the-polynomials-for-a-single-prime). The final width is at most a constant depending on $t$ times $n_0$, so subadditivity and $n_0 H\ll A$ prove the last bound. Thus $`\|v_m\|^2\asymp_t A`$ and the mean potential errors for these densities satisfy

~~~math
                  d\bar h_m\ll_t A\Delta/\ln(1/\Delta).
~~~

For two distinct exponents $m,m'$ the resultant of $P_m,P_{m'}$ is a nonzero integer. The folded pairing inequality and the two potential errors therefore give

~~~math
     \langle v_m,v_{m'}\rangle
        \le d\big(h(P_m)+h(P_{m'})+\bar h_m+\bar h_{m'}\big)
        \ll_t A\Delta ,
~~~

since $A\Delta\gg_t d$. This is the same calculation as for [two different powers in (4)](using-powers-and-rotations-together-at-the-capped-density.md#one-inequality-for-the-two-indices), now imposing the cap separately on each polynomial. For the normalized vectors $`w_m=v_m/\|v_m\|`$ it follows that

~~~math
      \left\|\sum_m c_m w_m\right\|^2
                           \ll_t(1+s\Delta)\sum_m c_m^2 .
~~~

First use nonnegative coefficients and Cauchy–Schwarz, then split signs. By duality and summing over an orthonormal basis of the projected space we obtain (5) since $1/s=o(\Delta)$.

## A shorter arc at the powered unit's own height

There is a second choice of exponent that keeps the output log measure tending to zero. Write $M=\lfloor c_2 U^2\sqrt L\rfloor$ with $c_2>0$ a sufficiently small absolute constant. Within $[M,2M]$, **at least one exponent in every consecutive pair** gives $F_m\ge A/3$, by (3) and $\delta(2M)^2\le A/4$. Write

~~~math
     h=h(P_m)=mH,\qquad L_h=\ln(1/h),\qquad
     V_h=\frac{\sqrt{L_h}}h,\qquad
     \lambda_h=\frac{h^2}{L_h^{3/2}} .
~~~

For all these exponents $h\asymp\sqrt L/U$, $L_h\asymp L$, $V_h\asymp U$ and $\lambda_h\asymp 1/M$. At the common width $n=dM$, (4) gives $E_{P_m}(n)\gg A\gg d V_h L_h$. With $A'$ the energy of the optimizer there and $\bar h'$ its mean potential error,

~~~math
       A'\asymp E_{P_m}(n),\qquad
       \frac{2d(h+\bar h')}{A'}
           \ll \frac h{V_hL_h}+\frac{d}{n\ln(n/d)}
           \ll \lambda_h .
~~~

Hence the [large-rank estimate (5)](using-powers-and-rotations-together-at-the-capped-density.md#the-contribution-of-large-spacing-ranks) applies with parameter $\lambda_h$.

In detail let $Cd/V_h\le N\le d$, and choose one representative $t_i$ per equal rank block of the directions of $P_m$ as in the [spacing theorem](the-abel-sum-of-spacings-at-dyadic-ranks.md#a-test-with-square-roots), extending by $t_{i+N}=t_i+1$. For $K$ the largest power of two at most $C_1N\lambda_h$, some run starting at $a$ has

~~~math
 \boxed{\displaystyle
 \frac{1}{4K}
 \sum_{\substack{k=2^j\\cNV_h/d\le k\le K}}
 k\sum_{i=a}^{a+4K-2k}
 \left(\frac{t_{i+2k}-2t_{i+k}+t_i}{t_{i+2k}-t_i}\right)^2
                                     \gg NV_h/d .}                     \tag{6}
~~~

Set ratios with zero denominator to zero. Indeed the [proof of the local estimate (7)](using-powers-and-rotations-together-at-the-capped-density.md#the-arc-length-and-the-abel-criterion) needs only the displayed bounds for $A'$ and the potential error, $\ln(1+n/d)\asymp L_h$, and $\ln(1/\lambda_h)=o(\ln d)$. The latter follows from $\ln d\gg UL$ by the [degree bound (9)](two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-forced-correlations). The sampling and diagonal errors are $O(d^2 L_h/N)$ and are absorbed by increasing $C$. The omitted low ranks cost $O(c d V_h L_h)$, and the ranks above $K$ cost an arbitrarily small fraction by increasing $C_1$. The displacement estimate there gives arc length $(1+o(1))4K/N\asymp\lambda_h$.

Thus for a **sufficient test** of the gap at the full list $N=d$, it is enough to prove an $o(\sqrt{L_h}/h)$ upper bound on the left of (6) for all these short arcs of length comparable to $h^2/L_h^{3/2}$ and all sufficiently small $h$ in the no-torsion-ratio class. Failure of the gap forces a sequence violating that bound by (6). This strengthened lower estimate was obtained for selected powers. It is not asserted for every small unit.
