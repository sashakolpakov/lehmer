# Linear patterns in the spectrum of a band

## The sets and their rates

Fix a nontorsion algebraic unit $\theta$ with $0<H=\ln M(\theta)<\ln 2$. Take primes $p$ at which its minimal polynomial has a root $x$, and use any such root. For $n=\lceil\log_2p\rceil$ and fixed $0<s<\beta<1$ put

~~~math
  A=\left\{a\bmod p:sn\le
    \left|\sum_{i=0}^{n-1}e^{2\pi\mathrm i a x^i/p}\right|\le\beta n\right\},
  \qquad w_v=\left|\frac1{|A|}\sum_{a\in A}e^{2\pi\mathrm i av/p}\right|^2.
~~~

Write $M=p/|A|$, $z_v=-n^{-1}\ln w_v$ with $z_v=+\infty$ at zero eigenvalues, and $`\Gamma_y=\{v:z_v\le y\}`$. We use the [fixed-band limits](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#the-finite-sets-and-their-limiting-rates)

~~~math
     I=\lim_{p\to\infty} n^{-1}\ln M,\qquad
     \Delta=sH-I>0,\qquad \Delta=o(H).
~~~

Take the prime limit first at every fixed unit. Estimates as $H\to0$ describe what would have to happen along any such sequence of units. Existence of the sequence is open.

Take any list $U=(u_1,\ldots,u_q)$ of nonzero integer vectors spanning $\mathbb Q^r$. Allow proportional and repeated vectors. Define

~~~math
    N_U(E)=\#\{t\in\mathbb F_p^r:u_i\cdot t\in E\text{ for every }i\}.
~~~

At every sufficiently small $H$ we have

~~~math
 \boxed{\displaystyle
      \liminf_p n^{-1}\ln N_U(\Gamma_y)
         \ge rI-(4q-r)\Delta\qquad (y>(4q-r)\Delta).}               \tag{1}
~~~

The trivial upper bound is $r(I+y)$ in the limit, by reading $r$ independent forms and using $\sum_v w_v=M$. In particular at $y=\sqrt{H\Delta}=o(H)$ every prescribed fixed pattern has the full leading term $rsH$. For additive quadruples the coefficient $4q-r=13$ in (1) can be replaced by $5$ in both places.

## Narrow intervals at a real conjugate

Now assume $\theta$ has a real conjugate of modulus $e^H$, as for a Salem number. Define

~~~math
  h=\frac{1-s}{8}H^2,\qquad
  \gamma=\max_{\varnothing\ne L\subseteq\{1,\ldots,q\}}
             \frac{|L|+1}{\mathop{\mathrm{rank}}(u_i:i\in L)}.
~~~

Fix $0<u\le\gamma^{-2}$ and $0<\kappa<1$. Use the interval

~~~math
        E=\{v:(1-\kappa)uh\le z_v\le uh\},\qquad
        R(u)=I-2h+2h\sqrt u .
~~~

For either $B=E$ or $B=\Gamma_{uh}$,

~~~math
 \boxed{\begin{aligned}
   \liminf_p n^{-1}\ln N_U(B)&\ge rR(u)-o(h),
   \\ \limsup_p n^{-1}\ln N_U(B)&\le rR(u)+r h\min_{j\ge2}
                            \frac{u(j-1/\sqrt u)^2}{j}+o(h).
 \end{aligned}}                                                       \tag{2}
~~~

The minimum is over integers and is at most $u^{3/2}/4$. At $u=1/j^2$ for any fixed integer $j\ge\gamma$ the two rates agree up to $o(h)$, even in the narrow interval. The relative width $\kappa$ can be arbitrarily small but is fixed before taking the limits. The case of one form sharpens the [square-root count](an-abel-limit-and-a-square-root-law-for-the-spectrum-of-a-band.md#the-square-root-term-in-the-cumulative-count).

For example the forms $a,b,c,a+b-c$ have $\gamma=2$. Thus at **every integer $j\ge2$** we have

~~~math
     n^{-1}\ln |B|=R(1/j^2)+o(h),\qquad
     n^{-1}\ln \mathcal E(B)=3R(1/j^2)+o(h)                           \tag{3}
~~~

in the successive limits, where $\mathcal E$ counts additive quadruples. Another example uses any $q$ fixed nonzero integer multiples of the same variable, for which $\gamma=q+1$. The intersection of their inverse images of $E$ then has the same log size as $E$ up to $o(nh)$ at every fixed $j\ge q+1$.

## A finite identity and the estimate for all units

For nonnegative integer powers $j_i$ with $J=\sum_i j_i$, take the matrix $W$ whose columns are the $u_i$ repeated $2j_i$ times. Assume $W$ has rank $r$. Put $m=2J$ and $D=m-r$. Choose an integer matrix with $D$ columns giving a rational basis of $\ker W$, and call its $m$ rows $V=(v_a)_{a=1}^m$. All ranks and this parametrization of the kernel persist for large primes. By orthogonality and $A=-A$,

~~~math
       C(\mathbf j)=\sum_{t\in\mathbb F_p^r}
                     \prod_{i:j_i>0} w_{u_i\cdot t}^{j_i}
              =\frac{p^r}{|A|^m}N_V(A).                              \tag{4}
~~~

Indeed expansion assigns a variable in $A$ to each column, absorbing minus signs by symmetry. Summing over $t$ enforces membership in the kernel. No row of $V$ is zero since each column of $W$ has a second copy.

For any fixed such matrix the simultaneous band count satisfies

~~~math
      \liminf_p n^{-1}\ln(N_V(A)/p^D)\ge-DsH                          \tag{5}
~~~

for sufficiently small $H$. Here are details without any balance hypothesis. On $D$ independent character tori impose the real-part lower threshold $s$ on every form. The [joining and grid argument](the-leading-term-of-band-energy-at-a-salem-unit.md#from-joint-moments-to-simultaneous-bands) gives a convex cost for the common threshold. This part uses only a fixed list of forms and $H<\ln2$. Repetitions and proportional forms cause no change, since one joins the free characters and then applies the fixed linear maps. The cost at any negative threshold is zero by the second moment, since each nonzero form gives a Haar character. The cost at each threshold below one is at most $DH$ by making all free characters close enough to one throughout the interval. Interpolating gives cost at most $DsH$.

If one output exceeds the upper modulus cutoff, include that row in a basis of $D$ outputs. They are independent uniform points under the prime law. The offending case has cost at least $I(\beta)+(D-1)I(s)=(\beta+(D-1)s+o(1))H$, using the scalar tails. This is strictly above $DsH$ for sufficiently small $H$. Removing all such cases proves (5).

Taking every $j_i=2$ in (4) gives a lower log rate $rI-(4q-r)\Delta$ for $C$. Terms with $z_{u_i\cdot t}>y$ contribute at most $e^{-ny}M^r$ for that $i$. Remove one power of $w$ at that site and keep only a basis of the remaining factors, then use Parseval. This proves (1). For $a,b,c,a+b-c$ take every $j_i=1$ instead. Any three remaining factors are a basis, so the same argument gives $D=8-3=5$.

## Moments from the complementary system

For the rest of the proof assume the real conjugate hypothesis. Suppose $J>r$ and each nonempty selection of columns of $W$ of rank $b<r$ has cardinality strictly less than $mb/r$. The dual list $V$ then satisfies the [linear pattern theorem](the-leading-term-of-band-energy-at-a-salem-unit.md#linear-patterns-in-the-band).

Indeed for a nonempty proper set $L$ of row indices,

~~~math
      \mathop{\mathrm{rank}} V_L=|L|-r+\mathop{\mathrm{rank}} W_{L^c}
                              > |L|D/m.
~~~

The equality follows by projecting the kernel to $L$. The inequality also holds if the complement has full rank. Since $D/m>1/2$, no two rows are proportional. The pattern theorem and (4) therefore give, for fixed $0<\epsilon<1/4$,

~~~math
   \lim_p n^{-1}\ln C(\mathbf j)
       =rI-2hrD/m+O(H^{3-\epsilon})
       =r(I-2h)+\frac{r^2h}{J}+O(H^{3-\epsilon}).                    \tag{6}
~~~

Constants may depend on the fixed matrices, band and $\epsilon$.

For the upper bound in (2) use just one form with moment $j\ge2$ in (6), giving

~~~math
     \limsup_p n^{-1}\ln |\Gamma_{uh}|
          \le I-2h+h(1/j+ju)+O(H^{3-\epsilon}).
~~~

Read $r$ independent forms. For $a=1/\sqrt u\ge2$ choose $j$ with $j(j-1)\le a^2\le j(j+1)$. Then $|j-a|\le j/(j+a)$, giving $a(j-a)^2/j\le1/4$. This proves the upper estimate.

## Copies with extra forms

For the lower bound the integer spacing of adjacent moments would leave a loss at the desired precision. Take $t$ disjoint copies of the target system in dimension $d=tr$, and add extra integer forms until the total number of forms is

~~~math
                          J=\lceil d/\sqrt u\rceil+3 .
~~~

There are at least four extra forms since $\gamma\ge(q+1)/r$. Choose them successively outside every proper span of previously available forms, including the original copies. This is possible by avoiding finitely many proper rational subspaces. Thus a selection of target rank $b$ and $c$ extra forms has rank $\min(d,b+c)$.

Give each form moment one. Formula (6) applies with $r$ replaced by $d$, both for this list and after increasing or decreasing any one moment by one. For a decrease erase that form. The remaining forms still span, since deleting a target can lower the target rank by at most one and an extra form supplies the missing dimension. For the balance check take a nonempty selection of rank $b+c<d$. The number of different target indices selected is at most $\gamma b-1$ if $b>0$, by summing the definition of $\gamma$ over the copies involved. Even allowing one increased moment the sum of selected moments is at most $\gamma(b+c)$, including $b=0$ since $\gamma\ge2$. This is strictly less than $(J-1)(b+c)/d$. Each moment accounts for two repeated columns, and taking only some copies can only decrease the count.

Use the terms of $C(\mathbf1)$ as weights. Put

~~~math
      l=h(d/J)^2(1-2/J),\qquad v=h(d/J)^2(1+2/J).
~~~

At any form the contribution of $z<l$ is at most $e^{nl}C(\mathbf1+e_i)$, and that of $z>v$ is at most $e^{-nv}C(\mathbf1-e_i)$. By (6) the gaps in the log rates before these exponential factors are respectively

~~~math
       \frac{d^2h}{J(J+1)}+O(H^{3-\epsilon}),\qquad
       \frac{d^2h}{J(J-1)}+O(H^{3-\epsilon}).
~~~

The first is strictly larger than $l$ and the second strictly smaller than $v$ for small enough $H$ at fixed $t$. Hence all but an exponentially small fraction of the weight has **every** reading in $[l,v]$. This interval lies within $[(1-\kappa)uh,uh]$ for all sufficiently large fixed $t$, using the upward slack of three in $J$.

Each retained term weighs at most $e^{-nJl}$. Discarding the constraints on the extra forms leaves at most $N_U(E)^t$ possibilities. Consequently

~~~math
       t\liminf_p n^{-1}\ln N_U(E)
       \ge d(I-2h)+\frac{2d^2h}{J}(1-1/J)-O_t(H^{3-\epsilon}).
~~~

Divide by $t$, subtract $r(I-2h)$ and divide by $h$. First let $H\to0$ at fixed $t$ and then let $t\to\infty$. The lower bound tends to $2r\sqrt u$, proving (2).

## A large subset with small doubling

For nonempty $B$ put $K=|B|^3/\mathcal E(B)$. There is also a finite estimate that requires only a nonempty $A\subseteq\mathbb F_p$. Set $S_2=\sum_v w_v^2$, $F=M/S_2\ge1$. For $B=\Gamma_y$ with $ny\ge\ln(2F)$,

~~~math
       |B|\ge M/(2F),\qquad K\le 2F e^{2ny}.
~~~

Indeed $S_2\le |B|+M e^{-ny}$. Choose phases $c_v$ of modulus one so that the average over $a\in A$ of $P(a)=\sum_{v\in B}c_ve^{2\pi\mathrm i av/p}$ equals $\sum_{v\in B}\sqrt{w_v}$. Jensen and orthogonality give

~~~math
      |B|^4 e^{-2ny}/M\le p^{-1}\sum_a |P(a)|^4\le\mathcal E(B).
~~~

At $ny=\ln(2F)$ this yields $K\le8F^3$ for the [finite spectral test](an-abel-limit-and-a-square-root-law-for-the-spectrum-of-a-band.md#a-finite-test-on-the-second-fourier-transform).

The [Reiher–Schoen form of Balog–Szemerédi–Gowers](https://arxiv.org/abs/2308.10245) gives $B'\subseteq B$ with

~~~math
    |B'|\ge |B|/(2\sqrt K),\qquad |B'-B'|\ll K^4 |B'|,
    \qquad |B'+B'|\ll K^8 |B'|.
~~~

The last inequality follows by [Plünnecke's inequality](https://arxiv.org/abs/1101.3507) with summand $-B'$. For arbitrary units the [fixed-band energy bound](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#the-finite-sets-and-their-limiting-rates) gives $\lim_p n^{-1}\ln F\le3\Delta$. Thus at $ny=\ln(2F)$ the log doubling and log loss in size are $O(n\Delta)=o(nH)$ in the successive limits.

With the real conjugate hypothesis, (3) gives $\limsup_p n^{-1}\ln K=o(h)$ for both choices of $B$, including the thin interval. Thus the subset loses $o(nH^2)$ in log size and has log doubling $o(nH^2)$ in the successive limits. The result supplies no fixed bound on its doubling constant and leaves the uniform exponential growth question open.

## A different power shift for each form

The conclusions (1) and (2) also hold for

~~~math
       N_{U,a}(B)=\#\{t\in\mathbb F_p^r:
                         x^{a_i}u_i\cdot t\in B\quad(1\le i\le q)\}
~~~

when the integers $a_i$ may vary with the prime and satisfy

~~~math
           \limsup_p\frac{\max_i a_i-\min_i a_i}{n}\le1-s .
~~~

For example, in (3) one can ask for $a,b,c$ in the thin interval and $x^{\lfloor(1-s)n\rfloor}(a+b-c)$ in that same interval. The number of triples still has log rate $3R(1/j^2)+o(h)$ at every fixed integer $j\ge2$.

Here are details for the mixed moments required in the proof. Absorb each shift into the variable from $A$ in (4). This gives the same matrix $V$, now with the row corresponding to a copy of column $i$ read on $[-a_i,n-a_i)$. Pass to a subsequence with all relative shift fractions convergent, first subtracting the least shift by a common scaling. The common interval has limiting fraction $c\ge s$. Cut at all endpoints and use the [interval coupling and grid comparison](the-overlap-law-for-shifted-band-moments.md#cutting-a-zero-sum-constraint-into-intervals) for the $D$ free variables. The grid condition holds at small $H$ since the span is at most $2n+o(n)$. On each piece the active rows now need not be independent.

For (5) impose real means at least $s/c$ on the common part and zero elsewhere, interpreting endpoints and the final threshold by continuity. Indeed one can perturb these requirements toward a common value strictly between $s$ and one before applying the coupling. The cost bound on the common part is $D(s/c)H$ per site and the cost elsewhere is zero. In this argument real mean requirements on active rows use the convex tail costs in the [simultaneous band proof](the-leading-term-of-band-energy-at-a-salem-unit.md#from-joint-moments-to-simultaneous-bands). The total cost per $n$ is at most $DsH$. The discarded upper-cutoff events retain their earlier bound since different nonzero row scalings preserve the rank of a basis.

For (6) take $`z_*>0`$ solving $`z_*-B_0(z_*)=(D/m)H`$, with $B_0$ the log of the modified Bessel function of order zero. On any set of active rows the log integral at tilt $`z_*`$ per site exceeds the sum of the individual constant-term logarithms by at most $O(H^{3-\epsilon})$. Indeed after dividing every factor by its constant Fourier coefficient, adding the missing rows can only increase the full integral by Fourier positivity. Use the [joint pressure estimate (2)](the-leading-term-of-band-energy-at-a-salem-unit.md#the-joint-exponential-integral) for the full list. Markov and phase removal now give a cost of at least $`m(sz_*-B_0(z_*))-O(H^{3-\epsilon})`$ per $n$.

For the other direction take $`u_*=B_0'(z_*)<s`$ as the real mean threshold on every row outside the common part, and $`v_*=(s-(1-c)u_*)/c`$ on the common part. Then $`u_*\le v_*\le1`$. For an active list of $l$ rows the cost of threshold $`u_*`$ is at most $`l(u_*z_*-B_0(z_*))`$ by keeping the constant coefficients at arbitrary nonnegative tilts and using the simultaneous tail transform. On the full list also use the small boxes at cost $DH$. At mean tilt $w$ the pressure is at least $\max(m B_0(w),mw-DH)$, so the cost there is at most $`m(v_*z_*-B_0(z_*))`$. Summing with the interval lengths gives exactly $`m(sz_*-B_0(z_*))`$ per $n$. Use strict margins as above and remove upper-cutoff violations by the basis bound. This proves (6) with the shifts.

For the extra forms use the same shifts in each disjoint copy and put every new shift at the least original one. Deleting a form does not increase the span. The neighboring moments therefore obey the same estimates, so the proof of (2) applies without a change of constants in its leading terms.
