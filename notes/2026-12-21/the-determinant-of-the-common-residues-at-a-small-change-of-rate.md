# The determinant of the common residues at a small change of rate

## Counting the common values

Use the [two consecutive halves](the-common-residues-of-two-consecutive-halves.md#two-counts-in-the-same-cyclic-group) and their choices at ties. In particular $M$ is the selected relation lattice at width $2n$ for the threshold $u=\ln\sqrt2$, $N$ consists of the integer $a$ with $(a,0),(0,a)\in M$, and $P$ projects off the span of $N$. With $`s=\mathop{\mathrm{rank}}P`$, put

~~~math
 \begin{aligned}
       T&=\{[a]:a\in[-63,63]^n\cap\mathbb Z^n,\quad
                                  \|Pa\|\le40000\sqrt s\},
       \\ U&=T+x^nT,\qquad I=|T\cap x^nT|.
 \end{aligned}
~~~

Write $t_m$ for the [fitting minimum](a-cube-root-bound-for-the-degree-of-a-near-minimizer.md#a-bound-with-the-actual-error-in-the-minimum). Use the parameters

~~~math
        t=t_{2n},\qquad L=\ln(1/t),\qquad Z=n(t_{2n}-t_{4n}).
~~~

**Theorem.** There are absolute constants $\delta>0$, $\eta>0$ such that whenever $t$ is sufficiently small and $Z\le\delta nt$,

~~~math
 \boxed{\begin{aligned}
       \ln|T|&=\ln\det N+O(t^\eta Z),
       \\ \ln I&=2\ln\det N-\ln\det M+O(t^\eta Z).
 \end{aligned}}                                                       \tag{1}
~~~

One may take $\eta=1/128$. The estimates are uniform even when the change in rate is arbitrarily small compared with $t$. The intersection counts actual residues, with all word multiplicities removed.

For dyadic $n$ the absolute errors in (1) divided by $\ln|U|$ are summable on the indicated widths. Indeed $\ln|U|\asymp nt$ by [the full set estimate (5)](the-common-residues-of-two-consecutive-halves.md#what-is-lost-on-joining-the-two-halves), and

~~~math
         t^\eta Z/(nt)\le
                   (t_{2n}^\eta-t_{4n}^\eta)/\eta .
~~~

The restriction on $Z$ will ensure a substantial height and rule out a change of nontorsion factors. We give the more general condition below.

## Fitting polynomials on the two sides of the cut

Write $C_j$ for the cost at $u$ at the selected modular multiplier on $j$ consecutive positions, and $M_j$ for its greatest-rank minimizer, so $M_{2n}=M$. Let $D$ be the degree of a fitting minimizer at $2n$. By [the cost and dimension bounds](the-common-residues-of-two-consecutive-halves.md#cost-and-dimension-at-the-chosen-input) and the [dyadic degree estimate (9) with the cube root improvement](a-finite-count-of-distinct-sums-with-a-bound-in-every-direction.md#transfer-of-the-series-on-dyadic-scales),

~~~math
      C_{2n}=2nt+O(D),\qquad
      k=2n-\mathop{\mathrm{rank}}M\le D,\qquad
      D\ll t^{1/3} Z/L.                                                \tag{2}
~~~

In the last bound use $t_{2n}/t_{4n}=O(1)$. For a polynomial $B$ let $b_B$ be its degree, $H_B=\ln M(B)$ its log measure, $\Lambda_j^B$ its lattice of fitting multiples, and

~~~math
       \ell_B(j)=\ln\det\Lambda_j^B
                =(j-b_B)H_B+E_B(j-b_B),
~~~

where $E_B(v)$ is the excess of the log volume of the first $v$ shifts above $vH_B$. We use monic integral polynomials with unit constant coefficient.

We apply the [equal codimension argument](the-full-fitting-lattice-at-twice-the-minimum.md#widths-with-equal-codimension). Through width $3n$ all chosen lattices are saturated in the ambient integer lattice since $e^{3nu}<p$. They are nested under shifting and under padding. Their codimensions decrease weakly after the lattice becomes nonzero. At the upper width of an equal pair the lattice consists of all fitting shifts of a primitive polynomial with degree the codimension. Its log measure is at most $u$ by comparison with zero and Jensen, so its extreme coefficients have magnitude one. It vanishes at $x$. A cyclotomic polynomial vanishing there would have index equal to the order of $x$, since degrees below $3n$ exclude indices divisible by $p$. This is impossible since $\varphi(r)\ge r/(1+\log_2 r)>3n$ for $r\ge(2n)^2$ and large $n$.

Take the first equal pair after width $2n$, allowing the pair starting at $2n$. Its upper width $w$ satisfies $2n<w\le2n+k+1$. Write $G$ for its polynomial and $d=b_G\le k$. Then

~~~math
                M\subseteq\Lambda_{2n}^G,\qquad
             (2n-d)t\le\ell_G(2n)\le 2nt+O(D).                        \tag{3}
~~~

Indeed padding gives $C_w\le C_{2n}+u(w-2n)$ and log volume increases with the number of shifts. Put $h=H_G$ and $Y=E_G(2n)$. We have

~~~math
       Y=2n(t-h)+O(D),\qquad Y\ll Z.                                   \tag{4}
~~~

For the first estimate use concavity from $2n-d$ to $2n$. The [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $E_G(4n)\le Y+O(d+Y/L)$ since $d/n\ll t$. Inserting $G$ at width $4n$ yields $4nt_{4n}\le4nh+Y+O(D+Y/L)$, proving the second estimate by absorption.

At width $n$ use the **last** equal pair through $n$, writing $v\le n$ for its upper width and $F$ for its polynomial of degree $f$. Such a pair exists above $n/2$ since $C_j\le C_{2n}=o(n)$ there as $t\to0$, whereas the zero lattice costs $ju$ and every codimension is at most $C_j/u$. Strict decreases after the last pair give $n-v\le f$. Nesting gives

~~~math
             G\mid F,\qquad
        \Lambda_n^F\subseteq N,\qquad
        \Lambda_{2n}^F\subseteq M .
~~~

Indeed all the shifts fitting at a later width are obtained by translating the shifts at $v$. Put $R=Y+D$. We claim

~~~math
       fL\ll R,\qquad E_F(n)+n(H_F-h)\ll R,\qquad
                    C_n\ge nh+E_F(n)-O(f).                           \tag{5}
~~~

For $j\le 2n$ all $M_j$ consist of multiples of $G$, so $C_j-jh$ increases weakly by restriction at the last coordinate and Jensen, as in [the width argument](the-full-fitting-lattice-at-twice-the-minimum.md#widths-with-equal-codimension). Thus

~~~math
      (v-f)(H_F-h)+E_F(v-f)+(u-h)f
          =C_v-vh\le C_{2n}-2nh=O(R).
~~~

This gives $f=O(R)=O(nt)$ and the excess bound by concavity. The last estimate of (5) follows by the same comparison up to $n$, since changing the shift count from $v-f$ to $n$ costs $O(f)$ in the excess. For the logarithmic saving take $\lfloor t^{-1/2}\rfloor$ consecutive blocks of length $f$. They fit within $n$. The [disjoint basis bound (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) gives log volume at least $\frac f2\ln\lfloor t^{-1/2}\rfloor$ for the fitting shifts there, whereas the linear term is $O(f\sqrt t)$ since $H_F=O(t)$.

## The only change of factors we exclude

Write $K=F/G$. Then $H_K\ll R/n$ and $E_K(n)\ll R$. Indeed the centered log modulus of $K$ is the difference of the two others. The [signed sum estimate after (4)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) applied at $n$ gives the excess bound by (4) and (5). If $K$ has any nontorsion root, testing it in the global minimum gives

~~~math
        (2n-b_K)t\le 2nH_K+E_K(2n)\ll R\ll Z
~~~

by subadditivity of the excess. This is impossible for sufficiently small absolute $\delta$ in the theorem. By (4) we also have $h\ge t/2$ on decreasing $\delta$. In what follows we require only $h\ge t/2$ and that $K$ be cyclotomic, allowing the constant one. Thus (1) holds under these two conditions without the restriction on $Z$.

Write $S$ for the common noncyclotomic part of $F$ and $G$, retaining multiplicities. Both polynomials have log measure $h$. We have $S(x)=0$ by the order condition. The comparison needed below is

~~~math
               f+\big(\ell_G(n)-C_n\big)_+\ll t^\eta Z .              \tag{6}
~~~

If $Y\le t^{1/64} Z$, this follows immediately from (2), (4) and (5). For the rest assume $Y>t^{1/64} Z$. Then $D=o(Y)$, and the polynomial $G$ in (3) has error $O(D)$ in total log volume at width $2n$. We next control the cost of its cyclotomic factors and those of $F$.

## Keeping the same nontorsion factors in the shorter window

We give the details of this step because $F$ need not be near a global minimum at $n$. All the primes for the argument are obtained from $G$ at $2n$.

In the [prime selection for a near minimizer](a-cube-root-bound-for-the-degree-of-a-near-minimizer.md#parameters-for-the-proof), the rate for $G$ is $t+O(D/n)$, the excess parameter there is $Y+O(D)$, the error in the minimum is $O(D)=o(Y)$ and the scale $\sigma$ is comparable to $t$ since $h\ge t/2$. Thus the range in (4) there satisfies

~~~math
             t^{-1/2}\ll Q\ll L t^{-2/3}.
~~~

The [rotation estimate with the height term (5)](the-squared-multiplicities-at-a-minimum-shift-volume.md#the-cuts-with-squared-multiplicities) excludes collisions of distinct nontorsion roots on powering by any of these primes. Indeed such a collision would give $nh\ll D+Y/\sqrt Q=o(Y)$, whereas $Y=O(nt)$ and $h\ge t/2$. By the [bounded overlap conclusion following (11)](a-cube-root-bound-for-the-degree-of-a-near-minimizer.md#extracting-the-nontorsion-part), choose

~~~math
             m=\lceil t^{-1/12}\rceil
~~~

of the retained primes in $[Q,4Q]$. This is possible since there are $\gg Q/\ln Q$ retained primes. Any root occurs in the powered copies of $S$ at only a bounded number of these primes.

We use $(B,V)=(F,n)$ and $(G,2n)$. Write $B=SA$, $A$ cyclotomic, $b=b_B$. We have $bL\ll Y$ by (5) and $E_B(V)\ll Y$. Also $E_S(V)\gg Y$ by testing $S$ at $2n$, since $S$ has log measure $h$, and then using concavity. We claim, for an absolute $c>0$,

~~~math
       E_S(V)+c E_A(V)\le E_B(V)+O(b+t^{1/24}Y).                      \tag{7}
~~~

Here is a way to perform the cut with **one** common auxiliary polynomial even when the cyclotomic orders have prime divisors in the selected list. For each retained prime $q$ let $J_q$ be the second layer of $B$ under powering by $q$. That is, at any output take the second largest multiplicity among the $q$ preimages. It is purely cyclotomic by injectivity on $S$. At a root of unity with order divisible by $q$, all its preimages have the same order. At any other root of unity all but one have the same order. Consequently layers $2,\ldots,q-1$ agree. By [interleaving (5)](controlling-the-cyclotomic-degree-by-sorted-layers.md#two-operations-on-lists-of-polynomials),

~~~math
            b_{J_q}\ll b/q,\qquad E_{J_q}(V)\ll Y/q .
~~~

Indeed $E_B(2qV)\ll Y$ by the width comparison since $\ln(V/b)\gg L$ and $\ln q=O(L)$, and the correction $bqh$ is $O(Y)$.

Put $J=A\prod_q J_q$. Then $b_J\le 2b$, and $A\mid J(X^q)$ for every retained prime. At orders prime to $q$ the multiplicity in $A$ is preserved on powering. At other orders the multiplicity at the output in $J_q$ is at least the one needed, since at least $q-1$ preimages have the original order. Also $S$ is coprime to $J(X^q)$.

We record the excess estimate needed for this product,

~~~math
                        E_J(V)\ll E_A(V)+Y .                         \tag{8}
~~~

In the [circle variational formula (2)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials), write $\mu_R$ for the sum of the folded root measures, $\nu_R$ for the optimizing density of mass $b_R$ at shift count $V$, and $`\langle\, ,\,\rangle`$ for the circle pairing with kernel $-\ln |2\sin\pi x|$. Use $`\|\cdot\|`$ for the corresponding energy seminorm. For $W_R=E_R(V)+b_R$, we have
$`\|\nu_R\|\ll\sqrt{W_R}`$, and the potential of $\mu_R-\nu_R$ is a nonnegative function less its mean $\delta_R\le W_R/V$. Hence for any nonnegative density $\nu$ of height at most $2V$,

~~~math
                 \langle\nu,\mu_R\rangle
                          \ll \|\nu\|\sqrt{W_R}+W_R .
~~~

Apply this with $\nu=\nu_J$ to $A$ and the $J_q$, noting $\sum_q\sqrt{W_{J_q}}\ll m\sqrt{Y/Q}\ll\sqrt Y$. Subtracting $`\|\nu_J\|^2/2`$ and completing the square proves (8).

Now apply the [interaction bound (9)](a-power-saving-in-the-degree-at-the-minimum-shift-volume.md#a-common-estimate-for-the-cuts) with the same cut $B=S A$ for every prime, common polynomial $J$, and $\epsilon=t^{1/8}$. We spell out the parameters since that proof initially selects a different prime scale. Here $mQ t=o(1)$, $mQ b/V\ll t^{1/4}$ and $b\le\epsilon V$. The excess of $A$ at $\lfloor\epsilon V\rfloor$ retains an absolute fraction of the excess at $V$ by the width comparison, using the disjoint basis lower bound to absorb the degree term. The same argument bounds $E_S(4qm V)\ll E_S(V)$ since $\ln(qm)=O(L)$. In the estimate for the sum of pushed densities the sorting correction $O(m^2 bQh+mb)$ is $O(mb)$, absorbed by $m E_S(V)$, and the overlap bound is absolute. The resultant correction uses $H_J=0$ and $b_J\le2b$. These are the size and lower bounds used in the proof of (9) there. No global minimality of $B$ is required. Dividing that inequality by $m$ gives

~~~math
 \begin{aligned}
  (1-O(t^{1/8})) E_S(V)+c E_A(V)
   \le E_B(V)+O\left(
       b+\sqrt{\frac{E_S(V)(E_A(V)+Y)}m}
                       +\frac bV(E_A(V)+Y)\right).
 \end{aligned}
~~~

By absorption $E_S(V)+E_A(V)\ll Y$. Reinsert this and use $m^{-1/2}\le t^{1/24}$ to obtain (7).

## From the cut to the two half lattices

For $B=G$ the inequality $E_S(2n)\ge Y-O(D)$ follows by testing $S$ at $2n$. Thus (7) bounds $E_{G/S}(2n)$ by $O(D+t^{1/24}Y)$. At the shorter width this implies

~~~math
                 E_G(n)\le E_S(n)+O(t^{1/48}Y).                      \tag{9}
~~~

Indeed use the optimizing density $\nu_G$ at $n$ against $\mu_G=\mu_S+\mu_{G/S}$. For the second term the bound used in (8) gives an error $O(\sqrt{Y(D+t^{1/24}Y)}+D+t^{1/24}Y)$, sufficient since $D/Y\ll t^{1/3-1/64}$. For the first, subtract $`\|\nu_G\|^2/2`$ and complete the square against $\nu_S$. The potential error integrates to at most $(n+d)\delta_S$, so the contribution is at most
$`\|\nu_S\|^2/2+n\delta_S+d\delta_S\le E_S(n)+O(D)`$.

For $B=F$ we can test the fitting shifts of $S$ itself in the **same modular kernel** at $n$, giving $C_n\le nh+E_S(n)+O(D)$. Thus (5) gives $E_F(n)\le E_S(n)+O(f+D)$. Applying (7) to $F$ yields

~~~math
            E_{F/S}(n)\ll f+D+t^{1/24}Y,\qquad
           E_F(n)\ge E_S(n)-O(f+t^{1/24}Y).
~~~

The disjoint basis lower bound on $F/S$ gives $(f-b_S)L\ll E_{F/S}(n)$, since the polynomial is cyclotomic and $f\ll nt$. As $b_S\le D$, we can absorb the $O(f)$ term to obtain $f\ll D+t^{1/24}Y$. Together with (5), (9) and $Y\ll Z$ this proves (6).

Write $N_l,N_r$ for the separate restrictions of $M$ to its left and right halves, with the zero half omitted. Both contain $\Lambda_n^F$ and $N=N_l\cap N_r$. Put $W=t^\eta Z$, so $D+f=O(W)$. Each of $N_l,N_r,N,N_l+N_r$ is in the modular kernel at $n$ and has codimension at most $f$. Its log determinant is at least $C_n-uf$. For the reverse bound on $N_l$ apply the determinant inequality for sum and intersection to $M$ and $\Lambda_n^G$ on the left half. Their sum is exactly $\Lambda_{2n}^G$. Indeed $M$ contains $\Lambda_{2n}^F$, which maps onto all integer vectors on the right half by monic division since $f<n$. Subtract a lift of the right half to leave an integral multiple of $G$ on the left. The same assertion in reverse uses the unit constant coefficient. Consequently

~~~math
       \ln\det N_l\le\ell_G(n)+\ln\det M-\ell_G(2n)
                              \le \ell_G(n)+O(D),
~~~

and similarly for $N_r$. Applying the determinant inequality once more, now to $N_l,N_r$, and using the lower bound on their sum gives

~~~math
                   \ln\det N=C_n+O(W)=\ell_G(n)+O(W).                 \tag{10}
~~~

For the last equality also use $C_n\le\ell_G(n)+ud$.

## Passing from lattices to actual residues

The [simultaneous matrix construction (5)–(7)](a-finite-count-of-distinct-sums-with-a-bound-in-every-direction.md#distinct-representatives-with-a-simultaneous-matrix-bound) gives at least $e^{C_n-O(1)}$ different readings with representatives in $[-32,31]^n$ satisfying its average matrix bound. Indeed before using the global lower bound, that proof gives at least $0.99 J$ readings with $\ln J\ge C_n$. Taking the trace against $P$ and using Markov gives a subset $T_0$ of at least half the readings with projection norm at most $20000\sqrt s$, so $T_0\subseteq T$ and $T_0-T_0\subseteq T$. We use the [projection count and two injections](the-common-residues-of-two-consecutive-halves.md#what-is-lost-on-joining-the-two-halves),

~~~math
       \ln|T+T|\le\ln\det N+O(D),\qquad
       |T_0|^2\le I|U|\le |T+T|^2,\qquad
       \ln |U|=\ln\det M+O(D).
~~~

Substitute (10) to prove (1).

There is also an estimate **without any small change assumption**. For all sufficiently small $t$,

~~~math
   \boxed{\displaystyle
       \ln I\le 2\ell_G(n)-\ell_G(2n)+O(D)
                         \le 4Z+O(D).}                               \tag{11}
~~~

Indeed $N\subseteq\Lambda_n^G$ by (3), so projection off the latter span contracts the projection used for $T$. We have $s\le 2k\le 2D$ and $d\le D$. The same ball count gives $\ln|T+T|\le\ell_G(n)+O(D)$ even if $d$ is smaller than $s$. To see the uniform error, the projected cell count costs the volume of a ball of radius $O(\sqrt D)$ in dimension $d$, at most $(C\sqrt{D/d})^d=\exp(O(D))$. Now use $\ln|U|=\ell_G(2n)+O(D)$ from (2)–(3). By concavity of log volume,

~~~math
       2\ell_G(n)-\ell_G(2n)\le 2\ell_G(2n)-\ell_G(4n),
~~~

and $\ell_G(4n)\ge(4n-d)t_{4n}$, proving (11).

Thus on the original dyadic grid the upper constant $3$ in [the interval and Abel estimates (7) and (9)](the-common-residues-of-two-consecutive-halves.md#a-lower-bound-on-each-interval-of-rates-if-the-gap-fails) can be replaced by $2$. In fact (11) replaces the upper side of (8) there by $2(1-t_{4n}/t_{2n})+O(D/(nt))$, with the same summable error. The telescoping arguments are unchanged.

## An exact interval law when all widths are used

Perform the same experiment for **every** large integer $n$, with the same prime bit length $(2n)^2$ and order condition. None of the individual bounds used above requires dyadic $n$. Write

~~~math
       q_n=t_{2n},\qquad v_n=\frac{\ln|U|}{2n},\qquad
       a_n=\frac{\ln I}{\ln|U|},\qquad
       F_b(y)=\sum_{y\lt v_n\le by}\frac{a_n}{n}\quad(b>1).
~~~

There is an absolute $\delta_0>0$ with the following property. If $q_n\to0$ and $\limsup a_n<\delta_0$, then for **every** fixed $b>1$,

~~~math
                     \boxed{\displaystyle
                        \lim_{y\downarrow0} F_b(y)=\ln b .}          \tag{12}
~~~

In particular, if $a_n\to0$, a strict deficit $\liminf_{y\downarrow0}F_b(y)<\ln b$ for even one fixed $b>1$ suffices for uniform exponential growth. With a positive gap, $v_n$ stays bounded away from zero and $a_n\to0$ by [the two-sided comparison (5)–(6)](the-common-residues-of-two-consecutive-halves.md#what-is-lost-on-joining-the-two-halves) and $D_n/n\to0$. For the latter fact let $p_n$ be the log of the next orthogonal length at the fitting minimizer, use $D_n/n\ll t_n-p_n$, and apply the [consecutive width comparison (3)](an-abel-series-for-the-last-coordinate-of-a-minimum-volume-word.md#the-cost-of-changing-the-minimizer), which gives $D_n/n\ll t_n-t_{2n}$ by iteration as in (9) of the dyadic estimates.

Suppose $q_n\to0$. The comparison (6) just cited at half length $2n$ gives

~~~math
                  a_{2n}\ge q_n/q_{2n}-1-o(1).
~~~

Here $q_n/q_{2n}=O(1)$ and $D_{4n}/(nt_{4n})=o(1)$ by (2). Take $\delta_0$ smaller than $\delta$ in (1). The hypothesis then ensures $Z\le\delta nt$ eventually. Put

~~~math
           b_n=\frac{Y}{2nq_n},\qquad
                 e_n=\frac{D}{nq_n},\qquad z_n=\ln(1/q_n).
~~~

We have $v_n/q_n=1+O(e_n)$, $e_n\to0$, and
$\sum_n e_n/n<\infty$ by [the summable dimension estimate (2)](an-abel-series-for-the-last-coordinate-of-a-minimum-volume-word.md#summable-dimension-terms). The width comparison gives $E_G(n)=Y+O(Y/L+D)$, so (1), (10) and (3) give

~~~math
         a_n=b_n+O\left(\frac{b_n}{L}
                       +q_n^\eta(1-q_{2n}/q_n)+e_n\right).          \tag{13}
~~~

The last two error terms are summable with weight $1/n$. For the middle one use
$q_n^\eta(1-q_{2n}/q_n)\le(q_n^\eta-q_{2n}^\eta)/\eta$ and expand the differences into consecutive decreases. Each decrease has total harmonic weight $O(1)$.

Fix $0<\epsilon<1/4$, and put $n_-=\lfloor(1-\epsilon)n\rfloor$, $n_+=\lceil(1+\epsilon)n\rceil$. Testing $G$ at widths $2n_\pm$ gives

~~~math
 \begin{aligned}
   \frac{1-\epsilon}{\epsilon}(z_n-z_{n_-})
                   &\le b_n+O_\epsilon(e_n),
   \\ (1-O_\epsilon(1/L))b_n
                   &\le \frac{1+\epsilon}{\epsilon}(z_{n_+}-z_n)
                                    +O_\epsilon(e_n).
 \end{aligned}                                                       \tag{14}
~~~

Indeed at the smaller width the excess is at most $Y$, and at the larger width at most $Y+O(Y/L+D)$. Thus $q_{n_-}\le h+Y/(2n_-)+O(D/n)$ and $q_{n_+}\le h+Y/(2n_+)+O((D+Y/L)/n)$. Use (4), $q_{n_-}/q_n-1\ge z_n-z_{n_-}$ and $1-q_{n_+}/q_n\le z_{n_+}-z_n$. The rounding errors are $O(1/n)=O(e_n)$ in the normalized bounds.

For completeness, sum (14) on a block $A\le n\le B$ where $z_n$ is in a specified interval of fixed length $l>0$ moving to infinity, taking all indices in the interval. Since $z_{n+1}-z_n=O(1/n)$ by the consecutive width estimate, the block exists, $A\to\infty$ and $z_B-z_A=l+o(1)$. We have

~~~math
 \begin{aligned}
 \sum_{n=A}^B\frac{z_n-z_{n_-}}n
             &=(-\ln(1-\epsilon))(l+O(\epsilon))+o(1),
 \\ \sum_{n=A}^B\frac{z_{n_+}-z_n}n
             &=(\ln(1+\epsilon))(l+O(\epsilon))+o(1).
 \end{aligned}
~~~

Expand into consecutive increases. In the first sum an increase from $j$ to $j+1$ has full weight on the integers $j<n<(j+1)/(1-\epsilon)$, and in the second on $j/(1+\epsilon)<n\le j$. Each full weight is the indicated logarithm plus $O(1/j)$. Clipping these ranges to $[A,B]$ affects only increases within relative distance $O(\epsilon)+O(1/A)$ of the endpoints, with total increase $O(\epsilon)+o(1)$ by the increment bound. This proves the displays, with absolute constants in $O(\epsilon)$.

In particular (14) bounds the harmonic sum of $b_n$ on such blocks for fixed $\epsilon$. Thus the first error of (13) has vanishing harmonic sum there too. Letting the interval move to infinity and then $\epsilon\downarrow0$ shows that the harmonic sum of $a_n$ tends to $l$. Finally $\ln(1/v_n)=z_n+o(1)$. Enlarge and shrink the interval of length $\ln b$ by an arbitrary fixed amount at each endpoint and use $a_n\ge0$. This proves (12).

## The upper bound and the Abel limit

Even without a bound on $\limsup a_n$, if $q_n\to0$ then

~~~math
            \limsup_{y\downarrow0} F_b(y)\le\ln b \qquad(b>1).
~~~

Indeed (11) and monotonicity of the excess give $a_n\le b_n+O(e_n)$, and (14) uses only (2)–(4). Apply the upper half of the preceding argument.

Fix any sufficiently large starting width $n_0$. For $0<r<1$ form

~~~math
                 \mathcal A(r)
                    =r\sum_{n\ge n_0}\frac{a_n}{n}v_n^r .
~~~

If $q_n\to0$ the series is finite and $\limsup_{r\downarrow0}\mathcal A(r)\le1$. If also $\limsup a_n<\delta_0$, then $\lim_{r\downarrow0}\mathcal A(r)=1$. Indeed group the terms on $e^{-j-1}<v_n\le e^{-j}$. The total weights $a_n/n$ on each such interval have limsup at most one, and under (12) converge to one. On that interval $v_n^r$ lies between $e^{-r(j+1)}$ and $e^{-rj}$. Use $r/(1-e^{-r})\to1$ and discard the finite initial segment.

If the gap is positive then $\mathcal A(r)\to0$. In this case $\sum_n a_n/n<\infty$ by [the upper bound (6)](the-common-residues-of-two-consecutive-halves.md#what-is-lost-on-joining-the-two-halves), since $\sum_n (t_{2n}-t_{4n})/n<\infty$ by expanding into consecutive decreases, and $\sum_n D_{2n}/n^2<\infty$. The $v_n$ are bounded by the fixed digit range.

The argument leaves open how to force a deficit in (12) or to exclude large drops in the rate.
