# The cyclotomic excess at a slow binary minimum

At an ordinary binary minimum with small relative loss, the roots of unity in the minimizing gcd contribute a vanishing fraction of the determinant excess. The bound below also controls the **whole codimension** of the minimizing lattice. It gives a range of growing digit sets for which the increase in log support is negligible on the scale of the excess.

The argument uses the second powered layer from [the small-degree relation](removing-cyclotomic-factors-by-iterating-the-cheapest-interior-layer.md) and the idea of comparing many prime strides with a cyclotomic polynomial from [the simultaneous resultant bound](the-size-of-many-cyclotomic-resultants-at-one-small-binary-count.md). Here the quantity that needs a lower bound is an interaction with a *bounded density*. We keep the same density through all the prime strides.

## Statement

Take the [ordinary minimum](one-representative-per-power-fiber-at-a-binary-minimum.md#statement) at width $n=2^j$. Let $\alpha$ be any minimizing nontorsion algebraic unit. Write $S_b$ for the natural log of the number of readings of the first $n$ powers of $\alpha$, starting at power zero, with digits in $`\{0,\ldots,b-1\}`$. Put $S=S_2$, $s=S/n$. For width $w$ use the relation lattice $\Lambda_w$ at $\alpha$ and the cost

~~~math
 B(w)=\min_{M\subseteq\Lambda_w}
         ((w-\mathrm{rank}\,M)u+\ln\det M),\qquad u=\ln\sqrt2 ,
~~~

using Euclidean covolumes in the spans. Let $M_w$ be the minimizer of greatest rank, $`k_w=w-\mathrm{rank}\,M_w`$. Let $F$ be the monic gcd of the rows of $M_n$ and write

~~~math
  F=P C,\qquad C\text{ the entire cyclotomic part},\qquad d=\deg P,
  \qquad H=\ln M(P),\qquad X=S-nH,\qquad a=X/S.
~~~

All factors are retained with multiplicities, and $M(P)$ denotes Mahler measure. For a monic polynomial $A$ use $d_A=\deg A$, $H_A=\ln M(A)$ and let $E_A(v)$ be the log volume of its first $v$ coefficient shifts minus $vH_A$. These quantities vanish for $A=1$.

Assume $s,a$ sufficiently small. Put

~~~math
  L=\ln(1/s),\qquad Q=c\min\{1/a,\ s^{-2/3}L\},
  \qquad \mathcal Q=\{q\in[Q,4Q]:q\text{ prime}\},\qquad t=|\mathcal Q|
                          \asymp Q/\ln Q
~~~

with $c$ sufficiently small and absolute. Then

~~~math
  \boxed{\begin{aligned}
    d &\ll X/(L+\sqrt t\ln Q),
    \\ E_C(n)+|E_F(n)-E_P(n)| &\ll d+X/t,
    \\ 0\le k_n-d &\ll (d+X/t)/L .
  \end{aligned}}                                                     \tag{1}
~~~

In particular $k_n\ll X/(L+\sqrt t\ln Q)$ even when the least log measure through degree $n$ is much smaller than $s$. Uniformly over all integers $b\ge2$,

~~~math
        \boxed{\displaystyle S_b\le S+d\ln b+o(X)}                    \tag{2}
~~~

as $s,a\to0$. In particular $S_b=S+o(X)$ when $\ln b=o(L+\sqrt t\ln Q)$. These bounds hold at every tie, and (2) also holds for the actual sums at any reduction of $\alpha$ preserving the original binary partition. The reduction can only identify more of the larger-digit readings. The [previous coefficient in (25)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-coefficient-one-for-all-the-overlaps) was $\deg F$.

## Powers at prime strides with disjoint root sets

The bound for $d$ and the coprimality below are [the degree and disjointness bounds (12)–(14)](one-representative-per-power-fiber-at-a-binary-minimum.md#distinct-powers-and-the-degree-with-multiplicities). We recall the argument using the union degree estimate so the dependence on the stride range is explicit.

We first record the facts about the minimizing polynomial used in the proof. By the [full gcd comparison (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) and [removal of cyclotomic factors (2)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#removing-the-cyclotomic-factors),

~~~math
  0\lt H\le s,\quad X>0,\quad k_n L\ll X,\quad
  B(n)-nH\asymp E_F(n)\asymp X,\qquad E_P(n)+E_C(n)\ll X .             \tag{3}
~~~

The gcd is monic integral with unit constant coefficient and vanishes at $\alpha$. The removal argument uses small $a$ and (3) for $F$, as noted in [the single representative estimate (4)](one-representative-per-power-fiber-at-a-binary-minimum.md#statement). In particular, for any monic integral $A$ with unit constant term, a nontorsion root, $d_A\le n$ and $H_A\le1$,

~~~math
                   S\le nH_A+O(d_A+E_A(n)) .                         \tag{4}
~~~

Excesses are nondecreasing and concave in the number of shifts, starting at zero. Indeed the next squared orthogonal length is a minimum over monic multipliers of the corresponding degree, decreases weakly by shifting the previous trial, and is at least $e^{2H_A}$ by Jensen.

For $q\in\mathcal Q$ let $P_q$ have the $`q`$th powers of the roots of $P$ with their multiplicities. These polynomials are monic integral by Galois invariance. The power maps are injective on the distinct roots by [the odd exponent test (2)](composite-powers-at-a-minimizing-multiplier.md#result), since $qa\le4c$. Thus $P_q$ is precisely the first powered layer, the only nonconstant one. By [interleaving and comparing the widths (8)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#all-the-layers-of-a-powered-polynomial) and $q s=o(1)$,

~~~math
                d_{P_q}=d,\quad H_{P_q}=qH,\quad E_{P_q}(n)\ll X .
~~~

In fact $P_q,P_r$ are coprime when $q\ne r$. Otherwise $P$ and $P_r(T^q)$ have a common root. Here $T$ is the polynomial variable. The latter polynomial has degree $qd\le n$, log measure $rH\le1$, and excess at most $q E_{P_r}(n)$ by separating the shifts modulo $q$. Hence for $J=\gcd(P,P_r(T^q))$ the [quotient comparison (7)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#estimates-for-taking-a-quotient) gives

~~~math
                     E_J(n)+E_{P/J}(n)\ll qX .
~~~

If $J\ne P$, apply (4) to both factors to get $2S\le nH+O(qX)$, impossible for small $c$. Thus $P_q$ divides $P_r$, by injectivity and the simple local substitution at nonzero roots. Equality of degrees forces equality of the polynomials, contradicting $qH\ne rH$.

Take $N=\lceil X/s\rceil\le n$. The log volume of the first $N$ shifts of $P$ is $O(X)$ by (3). The [union degree estimate (2)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) therefore gives

~~~math
          \min(N/Q,td)\ll\sqrt t\,(d+X/\ln Q).
~~~

The first entry exceeds the upper bound for small enough $c$, since $d\ll X/L$, $\ln Q\ll L$ and

~~~math
           \frac{s Q\sqrt t}{\ln Q}
                       \ll s (Q/\ln Q)^{3/2}\ll c^{3/2}.
~~~

Here we used monotonicity in $Q$ up to $cs^{-2/3}L$, and then took $s$ small with $c$ fixed. This proves the degree estimate in (1). In particular

~~~math
                              t d Q s\ll X .                           \tag{5}
~~~

## A density shared by all the prime strides

For finite real measures on the unit circle in turns use the kernel $V(x)=-\ln|2\sin\pi x|$ and write

~~~math
      \mathcal B(\rho,\sigma)=\int(V*\rho)\,d\sigma,\qquad
           \mathcal E(\rho)=\mathcal B(\rho,\rho)
                   =\sum_{l\ge1}|\widehat\rho_l|^2/l
~~~

when finite. For a polynomial $A$ let $\mu_A$ be the sum of the Poisson probabilities of its roots, each centered at its angle with radius $\exp(-|\ln|z||)$, using point masses for roots on the circle. For $v/d_A$ sufficiently large use the [bounded-density formula (2)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials)

~~~math
 \begin{aligned}
  \mathcal L_A(v)&=\max_{0\le\nu\le v+d_A,\ \int\nu=d_A}
        \left(\mathcal B(\mu_A,\nu)-\tfrac12\mathcal E(\nu)\right)
                                      \in[E_A(v),E_A(v)+d_A/2],
  \\ V*\nu_A&\le V*\mu_A+\delta_A,\qquad
             \mathcal L_A(v)=v\delta_A+\tfrac12\mathcal E(\nu_A)
 \end{aligned}                                                       \tag{6}
~~~

for an optimizer $\nu_A$ and $\delta_A\ge0$. The pointwise inequality includes roots on the circle by the weak limit there and continuity away from singularities. We use zero for the constant polynomial. For coprime monic integral polynomials the [folded resultant comparison](../2026-12-18/negative-moments-with-an-arbitrary-integral-numerator.md#the-arithmetic-estimate-at-the-optimizing-density) gives

~~~math
                   \mathcal B(\mu_A,\mu_B)\le d_A H_B+d_B H_A .       \tag{7}
~~~

Take the optimizer $\nu=\nu_P$ at any shift count $v\in[n/4,n]$, so $\delta_P\ll X/n\le s$ up to an absolute factor. Let $\rho_q$ be its pushforward by multiplication by $q$ on the circle. The density remains bounded by $v+d$ because it is an average over the preimages. The corresponding pushforward of $\mu_P$ is $\mu_{P_q}$. Summing the potential comparison over the $q$ preimages gives

~~~math
                 V*\rho_q\le V*\mu_{P_q}+q\delta_P
~~~

by $`\sum_{j=0}^{q-1}V((x+j)/q)=V(x)`$. Testing (6) for $P_q$ with $\rho_q$ yields

~~~math
    \mathcal E(\rho_q)\le \mathcal B(\mu_{P_q},\rho_q)+dq\delta_P
             \le \mathcal L_{P_q}(v)+\tfrac12\mathcal E(\rho_q)
                                                   +dq\delta_P ,
~~~

so $\mathcal E(\rho_q)\ll X$. For distinct primes use the two pointwise bounds, coprimality and (7). This gives

~~~math
     \mathcal B(\rho_q,\rho_r)\le
            \mathcal B(\mu_{P_q},\mu_{P_r})+d(q+r)\delta_P\ll dQs .
~~~

By (5) we have proved

~~~math
                \boxed{\displaystyle
                  \mathcal E\left(\sum_{q\in\mathcal Q}\rho_q\right)
                                      \ll tX .}                        \tag{8}
~~~

## Testing an arbitrary cyclotomic part

Let $A$ be any monic cyclotomic product of degree $h\ll X$ and put $Y=E_A(n)$. We may assume $h>0$. The [disjoint block estimate](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#a-multiple-with-one-prescribed-factor) gives $Y\gg h L$. For an auxiliary shift count $b$ with $n/(10t)\le b\le n$,

~~~math
                  E_A(b)\asymp Y,\qquad h=o(Y) .
~~~

Indeed $n/h\gg 1/s$ and $t\ll s^{-2/3}$, so $\ln(b/h)\gg\ln(n/h)$, and we can use the [angular width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error).

Write $m_l$ for the multiplicity of $\Phi_l$ in $A$, and define $`A'_q=\prod_{l\ge1}\Phi_l^{m_{ql}}`$. The second through the penultimate powered layers of $A$ all equal $`A'_q`$. Indeed over a primitive root of order $l$ all but at most one preimage have order $ql$. Thus

~~~math
        A(T)\mid A(T^q) A'_q(T^q),\qquad
            d_{A'_q}\le h/(q-1),\qquad E_{A'_q}(n)\ll Y/q .
~~~

For divisibility use $A(T^q)$ at roots of order coprime to $q$, and $`A'_q(T^q)`$ at the other roots. For the excess use [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at width $2n$ and the same angular comparison, giving $`(q-2)E_{A'_q}(n)\le E_A(2qn)\ll Y`$. All log measures here vanish.

Apply (6) for $P$ and (7) to the cyclotomic quotient $`A(T^q)A'_q(T^q)/A(T)`$, of degree at most $2qh$. Its pairing with $\nu$ is at most $2qh(H+\delta_P)$. Since the potential for $A(T^q)$ is the potential for $A$ evaluated at the multiplied angle, we obtain

~~~math
        \mathcal B(\nu,\mu_A)\ \ge
           \ \mathcal B(\rho_q,\mu_A)+\mathcal B(\rho_q,\mu_{A'_q})
                                            -O(Qhs) .
~~~

In both pairings on the right replace the root measures by the optimizers from (6) at width $n$. The lower bound loses at most $`d(\delta_A+\delta_{A'_q})\ll dY/n`$. For the first optimizer use (8) and Cauchy–Schwarz in the Fourier energy after averaging over $q$. For the second use the individual bound $\mathcal E(\rho_q)\ll X$ and $`\mathcal E(\nu_{A'_q})\ll Y/q`$. Since $t\ll Q$, this proves

~~~math
  \boxed{\displaystyle
            \mathcal B(\nu,\mu_A)
                 \ge -O\left(\sqrt{XY/t}+Qhs+dY/n\right).}            \tag{9}
~~~

The interior layers account for all orders divisible by $q$. There is no bound here on the number of such orders or their multiplicities.

## Comparing the two determinants at the same width

For $w\in[n/2,n]$ put $D_w(R)=E_R(w-d_R)+(w-d_R)H_R$ whenever $d_R\le w$. With $A,h,Y$ as above there are absolute constants $c_1,C_1>0$ such that

~~~math
               D_w(PA)\ge D_w(P)+c_1 Y-C_1(d+X/t).                  \tag{10}
~~~

It suffices that the implicit constant in $h\ll X$ be fixed in advance, as it will be below. Take $m=w-d-h$, $b=\lfloor m/t\rfloor$, $v=m-b$, so $v\in[n/4,n]$ and $n/(10t)\le b\le n$ eventually. In particular $n/t$ tends to infinity since $t\ll s^{-2/3}$ and $S=ns\ge\ln 2$. Test (6) for $PA$ at shift count $m$ with the sum of $\nu$ at $v$ and the optimizer $\eta$ for $A$ at $b$. The mass and cap constraints add exactly. Consequently

~~~math
 \begin{aligned}
   E_{PA}(m)+(d+h)/2
      &\ge \mathcal L_P(v)+\mathcal L_A(b)
               +\mathcal B(\nu,\mu_A)+\mathcal B(\mu_P-\nu,\eta)
      \\ &\ge E_P(v)+E_A(b)+\mathcal B(\nu,\mu_A)-h\delta_P .
 \end{aligned}
~~~

Since $E_A(b)\gg Y$, (9) and the elementary inequality $\sqrt{XY/t}\le\epsilon Y+X/(4\epsilon t)$ leave a fixed multiple of $Y$ on the right, at cost $O(X/t)$. Here $Qhs+h+dY/n=o(Y)$ by the disjoint block bound and $Qs=o(1)$. By concavity and (3),

~~~math
        E_P(w-d)-E_P(v)\le \frac{h+b}{v}\,E_P(v)
                               \ll hs+X/t .
~~~

The linear terms in the log volumes differ by $hH\le hs=o(Y)$. This proves (10), including trivially $A=1$.

## Controlling the codimension before returning to the gcd

The codimension $k_n$ can be larger than $\deg F$. We first apply (10) at an earlier width where the minimizing lattice consists of consecutive shifts.

The function $B(w)-wH$ is nondecreasing up to $n$ by the [orthogonal quotient argument](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#choosing-the-two-widths). To recall why, the rows of $M_w$ are divisible by $F$ by nesting. On deleting the last coordinate, an active rank-one quotient has length at least $e^H$ by Jensen on its orthogonal residual, with nonzero integral leading coefficient. For an unused coordinate the gain is $u\ge H$. Thus

~~~math
                        B(w)-wH\le B(n)-nH\ll X .
~~~

For $w\ge n/2$ the minimizers are nonzero since $B(w)\le B(n)=O(S)=o(n)$. Their codimensions decrease weakly by nesting both translates at the next width and using the leading degree. Also $k_{n/2}\le B(n)/u=o(n)$. Hence for some $n/2\le w\lt n$ one has $k_w=k_{w+1}$. At such a width the [consecutive shifts argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) gives a primitive polynomial $G$ of degree $k_w$ with

~~~math
               F\mid G,\qquad B(w)=u k_w+D_w(G).
~~~

Indeed the lattice is saturated since the image group is torsion free. Both endpoints are used by minimality of the threshold cost and padding. Jensen gives $H_G\le B(w)/(w-k_w)=O(s)$ with the leading coefficient included in the measure. Hence after sign normalization the polynomial is monic with unit constant coefficient. From $H_G\ge H$ we obtain

~~~math
      (u-H) k_w+(w-k_w)(H_G-H)+E_G(w-k_w)\ll X .
~~~

Therefore $k_w+E_G(n)\ll X$ by subadditivity. Also $n(H_G-H)\ll X$. Applying the [quotient comparison (7)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#estimates-for-taking-a-quotient) to $G,F$ gives $E_{G/F}(n)\ll X$. If $G/F$ has a nontorsion root then (4) gives $S\ll X$, impossible for small $a$. Thus $G=PA$ with $A$ cyclotomic.

The fitting multiples of $P$ are a trial at width $w$. Therefore

~~~math
              D_w(PA)+u k_w=B(w)\le D_w(P)+ud .
~~~

By (10) this gives $E_A(n)\ll d+X/t$, hence

~~~math
       0\le k_n-d\le k_w-d=\deg A\ll (d+X/t)/L .
~~~

At width $n$ the [full gcd estimate (14)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#passing-to-the-later-polynomial) and the same trial give

~~~math
                  D_n(F)\le B(n)+u k_n\le D_n(P)+O(d+X/t) .
~~~

Now (10) with $A=C$ proves $E_C(n)+|D_n(P)-D_n(F)|\ll d+X/t$. To replace both volumes by excesses at shift count $n$, the linear terms differ by at most $H\deg C$. For either polynomial $R=P,F$ the omitted excess is at most $d_R E_R(n)/(n-d_R)$ by concavity. By (3) these errors are $O(k_n)$, completing (1).

## Allowing a larger digit set

We give details of the comparison in (2) because the log support can include a volume term in addition to the log determinant. For $R=P,F$ let $\Pi_R$ be orthogonal projection off the span of the fitting multiples $T_R$ of $R$ at width $n$. Put

~~~math
      Z_R=\Pi_R[-1/2,1/2]^n,\qquad J_R=\Pi_R\Lambda_n,\qquad
                V_R=\mathop{\mathrm{vol}}(Z_R\bmod J_R),
~~~

using quotient volume on a fundamental domain, including when the lattice has smaller rank. By [the projected volume formula (4) and the cell bound (5)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept),

~~~math
          S=D_n(F)+\ln V_F+o(X),\qquad
          S_b\le D_n(P)+\ln V_P+d\ln b .
~~~

For the second inequality translate the digit readings by the projected fundamental cell from the first $d$ columns. They fit up to translation inside $bZ_P$ modulo $J_P$.

Set $\Delta=d+X/t=o(X)$. Since $P\mid F$, projection from the space of $\Pi_F$ to the space of $\Pi_P$ maps $Z_F$ onto $Z_P$ and $J_F$ onto $J_P$. Write $W$ for its kernel in the first space and $K=J_F\cap W=\Pi_F T_P$. Then $\ln\det K=D_n(P)-D_n(F)$. For every sublattice $K_0\subseteq K$ lift a basis along $T_F$ to obtain a trial at $u$. This gives

~~~math
       \ln\det K_0\ge B(n)-D_n(F)-u\deg F
                                  \ge \ln\det K-O(\Delta) .
~~~

The second inequality follows from $D_n(P)\le D_n(F)+O(\Delta)\le B(n)+O(\Delta)$ and $k_n=O(\Delta)$.

Now use the [fiber argument proving (15)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#passing-to-the-later-polynomial). More explicitly, the last sublattice bound and the Gaussian estimate there show that any coset of $K$ has at most $e^{O(\Delta)}/\det K$ points in a ball of radius $\sqrt{\deg F}$. The central section in $W$ of $\tfrac12 Z_F$ inside this ball has volume at least $e^{-O(\deg F)}$ by the cube section estimate there. Add this section to a chosen lift in $\tfrac12 Z_F$ of each point of $\tfrac12 Z_P\bmod J_P$. The sums remain in $Z_F$ and the volume in each fiber modulo $K$ is at least $e^{-O(\Delta)}\det K$. Integration and the volume cost $2^d$ of doubling in the base give

~~~math
                       V_F\ge e^{-O(\Delta)}(\det K)V_P .
~~~

This proves (2). The proof controls the increase in the actual finite log count. It still allows a sequence of vanishing rates with divergent total relative decreases.

## A matching lower bound through an exponential range

There is a range in which the coefficient $d$ is attained even if $P$ has several irreducible factors. Suppose in addition the binary reading at the **same unit** at width $2n$ has log support $S^{(2)}$ satisfying

~~~math
                       S^{(2)}\ge 2(1-\epsilon)S                       \tag{11}
~~~

for a sufficiently small absolute $\epsilon>0$. In particular this holds if the ordinary minimum rate at $2n$ is at least $(1-\epsilon)s$. Then

~~~math
   \boxed{\displaystyle S_b=S+d\ln b+o(X)
             \qquad\left(2\le b,\quad \ln b\le\epsilon S/d\right).}    \tag{12}
~~~

The error is uniform as $s,a\to0$. This time the assertion is for native readings. As usual it transfers to reductions preserving the partition for the tested digits.

We increase the threshold in the [higher-threshold argument (6)–(9)](the-same-excess-at-the-previous-width-and-the-cost-of-changing-minimizers.md#the-higher-threshold-preserves-all-nontorsion-factors) to

~~~math
                      \tau=u+\ln b+\tfrac12\ln(n/d) .
~~~

Let $B_\tau$ be the minimum at width $n$ with $\tau$ in place of $u$, and let $M'$ be the minimizer of greatest rank, with codimension $k$. Taking $M'$ as a trial at $u$ and the fitting multiples of $P$ as a trial at $\tau$ gives

~~~math
       k(\tau-u)\le B_\tau-B(n)\le d\tau+O(\Delta).                   \tag{13}
~~~

In the second inequality we used $D_n(P)\le B(n)+O(\Delta)$ above. By $d\ll X/L$ and monotonicity of $z\ln(n/z)$ for small $z/n$,

~~~math
            d\ln(n/d)\ll X(1+\ln(1/a)/L)=o(S) .
~~~

Thus $k\le k_n=o(X)$ by nesting, and $k\tau\ll(\epsilon+o(1))S$ by (13). Let $G$ denote the monic gcd of $M'$. It divides $F$ by nesting, has degree $g\le k$, and vanishes at $\alpha$. By the same shift extension as in (14) of the two-block argument, now starting at $M'$,

~~~math
               D_n(G)\le B_\tau+k\tau\le S+O((\epsilon+o(1))S) .
~~~

Indeed within at most $k$ shifts the saturation consists of fitting multiples of $G$. The total rank added is at most $2k$ and costs at most $\tau$ per rank. This uses the *new* codimension $k$ throughout.

Put $h=H_G\le H$. Then $E_G(n-g)=O(S)$, and the [additive angular width bound (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $E_G(2n)-E_G(n-g)=o(S)$. Counting remainders modulo $G$ by the projected cube gives

~~~math
        S^{(2)}\le D_{2n}(G)+g\ln2+\tfrac12\ln\binom{2n}{g}
              \le D_n(G)+nh+O((\epsilon+o(1))S).
~~~

Here $g\ln(2n/g)\ll k\tau+d\ln(2n/d)$ by separating $g\ge d$ and $g\lt d$. The binomial bound follows from Cauchy–Schwarz on the maximal minors of the orthogonal projection in orthonormal coordinates. By (11) we obtain $nh\ge S-O((\epsilon+o(1))S)$, hence $E_G(n)\ll(\epsilon+o(1))S$. The quotient estimate used above gives the same bound on $E_{F/G}(n)$. A nontorsion root of $F/G$ would now contradict (4) since $n(H-h)\ll(\epsilon+o(1))S$. Consequently $P\mid G$.

Let $S_b[P]$ count log support in the free abelian group $\mathbb Z[T]/(P)$. We have

~~~math
                     S_b[P]\le S_b+O(k+d).
~~~

Indeed project off $M'$ orthogonally. Inputs of one given reading at $\alpha$ project into one coset of the projected relation lattice, inside a ball of radius $b\sqrt n$. Its rescaling by $e^{-\tau}$ has radius at most $\sqrt d$. Every sublattice of the rescaled lattice has determinant at least one by optimality at $\tau$. The [Gaussian bound (4)](guessing-the-block-readings-from-their-total.md#a-gaussian-bound-controlled-by-a-single-threshold) and centering by Poisson summation bound the count by $e^{O(k+d)}$. Equal projections imply equal remainders modulo $P$, since all rows of $M'$ are divisible by $P$.

Finally take $l=\lfloor b/2\rfloor$. Multiply every binary input by $l$ and insert arbitrary digits in $`\{0,\ldots,l-1\}`$ at the first $d$ positions by addition. The resulting digits are at most $2l-1$. Reduction of the remainder modulo $l$ recovers these inserted digits in the power basis, and division by $l$ then recovers the original binary remainder. Therefore

~~~math
              S_b[P]\ge S_2[P]+d\ln l\ge S+d\ln l .
~~~

Since $k+d=o(X)$ and $l\ge b/3$, (2) gives (12). For example, for each fixed $0\lt \lambda\le\epsilon$ the alphabet of size $\lfloor\exp(\lambda S/d)\rfloor$ increases the log support by $\lambda S+o(X)$. This does not exclude the possibility that $S/n$ tends to zero.

## The full fourth-root degree scale

Let $`H_n^*`$ be the least positive log measure of a nontorsion algebraic unit of degree at most $n$. Under either of the conditions

~~~math
    s^{-2/3}\ge C(10+\ln^+(1/H_n^*))
    \qquad\text{or}\qquad
    s^{-2/3}L\ge C(1+\ln\ln(3n))                                     \tag{14}
~~~

with a sufficiently large absolute $C$, the degree coefficient in (2) and (12) satisfies

~~~math
                 \boxed{\displaystyle d\ll Xs^{1/3}/L .}               \tag{15}
~~~

In particular $S_b=S+o(X)$ for $\ln b=o(s^{-1/3}L)$ as $a,s\to0$ in this range. There is no condition on the ratio of $a$ to $s$ in (15).

Use [the sorted degree estimate (6)](sorting-the-prime-strides-before-counting-their-common-targets.md#a-bound-on-factors-visible-at-many-primes) with its [alternative condition (10)](sorting-the-prime-strides-before-counting-their-common-targets.md#a-wider-range-using-the-abelian-subfields). In the notation there take $N=n$, $R=1/s$, the input polynomial $P$ and the width $w=\lceil X/s\rceil$. In fact

~~~math
     d\le X/s\le w\le n,\qquad
     d+E_P(w-d)+(w-d)H\ll X\le w/R .
~~~

The first inequality follows from $d\ll X/L$ at small $s$, and the upper bound survives rounding since $X/s=an$ with $0\lt a\lt 1$. Also $wH\le X+s=O(X)$ since $X\gg dL\ge L$.

Every root of $P$ qualifies for the set counted in that estimate. Indeed all its test primes $q\asymp s^{-2/3}L$ lie between $3$ and $1/s$ for small enough $s$. The [substitution bound (14)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#at-most-a-double-substitution-for-the-actual-gcd) excludes $P\in\mathbb Z[T^q]$. By the [partial fiber estimate (4)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#the-cost-of-a-partial-fiber) every nonempty fiber of the power map has at most $q(1/2+O(a))$ distinct roots. Here the estimate uses (3), minimality and small $a$ as in its proof. This is strictly less than $q$ for small $a$. If even a single irreducible factor were a polynomial in $T^q$, all $q$ rotations of each of its roots would occur. Thus no test prime divides the gcd of the positive exponents at any factor. The sorted estimate counts the entire degree with multiplicities and gives (15).

### When all digit sizes have the same coefficient

In addition to (14), suppose

~~~math
                           a\,s^{1/3}\ln(2n)\le c_2 L                \tag{16}
~~~

for a sufficiently small absolute $c_2$. Then $P$ is the minimal polynomial of $\alpha$, and

~~~math
                   S_b=S+d\ln b+o(X)\qquad(b\ge2)                      \tag{17}
~~~

uniformly with **no** upper bound on the native alphabet and without (11).

Indeed if $P$ has at least two irreducible factors counted with multiplicity, one of them, $J$, has $H_J\le H/2$. By minimality at a root of $J$ we have

~~~math
                  S\le nH_J+O(d_J\ln(2n)).
~~~

For this bound scale each conjugate coordinate at $z$ by $\max(1,|z|)^{-(n-1)}$. The readings lie in a box of radius $n$. Two distinct readings differ in some scaled coordinate by at least $\exp(-(n-1)H_J/d_J)$ by their nonzero integral norm. Packing real intervals and complex disks gives the bound. By (15)–(16) this would imply $S\le S/2+O(c_2 S)$, a contradiction. The remainder reading in the proof of (12) is now the actual native reading, so the insertion of $d$ digits gives $S_b\ge S+d\ln\lfloor b/2\rfloor$ directly. Apply (2) to conclude.

For example (14) and (16) both hold eventually if $s\ll(\ln\ln n/\ln n)^3$ and $a\to0$. Then $d\ln n\ll X$, so for each fixed $\lambda>0$ the native alphabet of size $\lceil n^\lambda\rceil$ gives an increase $\lambda d\ln n+o(X)$. Even this control of the degree and of the log counts for all alphabets leaves the uniform lower bound on $S/n$ open.
