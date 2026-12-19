# A uniform divisor law for growing lists of powers

At one prime and multiplier, read the same bits at many different powers. The coefficient beyond the linear measure term depends on how often particular pairs of exponents occur under simultaneous multiplication. The [fixed-list formula (7)](one-bound-for-divisor-and-ratio-losses-in-joint-binary-counts.md#the-form-of-the-total-loss) describes this for bounded exponents. We prove a uniform version on every interval whose endpoint is a subpower of the inverse rate. The list may contain all integers in the interval, including the even integers.

The new estimate controls the contribution of all large pairs at once. A multiplicative weighting of the angular Gram matrix gives extra weight to the more distant pairs. The allowed range depends on the largest exponent, even when the product of the exponents exceeds every fixed power of the inverse rate.

## Statement at the original prime

Assume uniform growth fails and take the [near-minimum at the same prime](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion). Here $S,\rho=S/n,Q$ denote the parameters of the original minimum, $n=2^j$, $T=\ln(1/\rho)$ and $y$ is the resulting near-minimizing multiplier. Its log count and two-block loss differ from $S,Q$ by $o(Q)$. Write

~~~math
    V_w(I)=\ln\#\left\{\left(\sum_{k=0}^{w-1}b_k y^{ik}\right)_{i\in I}
                                               :b_k\in\{0,1\}\right\},
      \qquad W(I)=\sum_{i\in I} i .
~~~

For $a\ge b\ge1$ let

~~~math
      N_{ab}(I)=\#\{t\in\mathbb Z_{\ge1}:ta,tb\in I\}.
~~~

We allow a common divisor of $a,b$. For $a=b$ the statistic counts multiples of $a$.

**Theorem 1.** After passage to a subsequence there are numbers $\lambda_{ab}\ge0$ for $a\ge2$, $1\le b\le a$, with $\sum_{a,b}\lambda_{ab}\le1$. For every integer sequence $m\ge1$ with $\ln(2m)=o(T)$, uniformly over **all** $I\subseteq[1,m]$,

~~~math
 \boxed{\displaystyle
 \frac{2V_n(I)-V_{2n}(I)}{Q}
       = |I|-\sum_{a\ge2,\ 1\le b\le a}\lambda_{ab} N_{ab}(I)+o(m).}    \tag{1}
~~~

There is a finite reading of the linear coefficient. Put $v=\lfloor \rho^{-1/2}\rfloor$ and $`L=V_n(\{v\})/v`$. For $w=n,2n$ on the same subsequence the right side of (1), with the same error scale, also equals

~~~math
                        \frac{V_w(I)-(w/n)L W(I)}Q .                   \tag{2}
~~~

In particular all parameters in (1)–(2) can be read in the prime field, including the limiting weights by the inversion below. The subsequence is chosen before $m$. For a sparse list the error is still $o(m)$ in units of $Q$.

For $I=[1,m]$ the main term in (1) is at least $\lceil m/2\rceil$. Thus, uniformly on the original selected sequence without passing to a subsequence,

~~~math
     \lceil m/2\rceil-o(m)\le\frac{2V_n([1,m])-V_{2n}([1,m])}{Q}
                                               \le m+o(m).            \tag{3}
~~~

Indeed any persistent violation would admit a further subsequence satisfying (1). For fixed $m$ this includes the rounding in the lower bound. For $m\to\infty$ the extracted subsequence has a common limiting slope throughout the range.

## The joint support at a moving width

Use $P$ for the minimal polynomial of the [lift in (5)](all-short-strides-at-one-near-minimum-in-the-original-prime.md#removing-the-collisions) of $y$, $d=\deg P$, $H=\ln M(P)$, and $P_i$ for the minimal polynomial of its $`i`$th power. Write $E_F(u)$ for the log volume of the first $u$ coefficient shifts of $F$ minus $u\ln M(F)$. Set

~~~math
     U=\frac12\sum_{P(z)=0}\ln^+\frac{\min(n,1/|\ln|z||)}{d}
~~~

with $1/0=\infty$. The cited selection and its proof give

~~~math
 \begin{gathered}
     S=nH+Q+o(Q),\qquad E_P(n)+U=Q+o(Q),\qquad
     Q\ll S/j,\qquad d\ll Q\rho^{1/3}/T,
     \qquad \rho\gg(\ln j/j)^3,
     \\ \deg P_i=d,\qquad \ln M(P_i)=iH
                         \qquad(1\le i\le \rho^{-1}).
 \end{gathered}                                                       \tag{4}
~~~

All these polynomials are pairwise coprime by their log measures. In particular $m=j^{o(1)}$ in our range, and any fixed power of $m$ times a fixed positive power of $\rho$ tends to zero. For $w\le 2n$ and $i\le m$ all binary equalities lift by the norm bound $d\ln(2n)+2niH=o(n)$ on the logarithm of any nonzero norm. This works also at $i=v$. The estimate for a single stride in the [last step of the near-minimum argument](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-same-bits-at-every-stride) gives

~~~math
           0\le L-nH\ll Q/v,\qquad m/v\to0 .                          \tag{5}
~~~

For a nonempty list put $s=|I|$, $A=\prod_{i\in I}P_i$ and $H_A=HW(I)$. The joint reading is exactly the remainder reading modulo $A$. We claim, uniformly,

~~~math
             V_w(I)= wH_A+E_A(n)+s U+o(sQ)
                                  \qquad(w=n,2n).                     \tag{6}
~~~

### The extra factors at the joint reading

Each $E_{P_i}(2n)\ll Q$ by [interleaving (8)–(9)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) and (4). Hence $E_A(2n)\ll sQ$ by [adjoining coprime factors at common width (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations). Take ambient width $2n+sd$, so each input uses at most $3n$ shifts and the linear correction is at most $sd H_A$. Summing the [single-coordinate count upper bound (8)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) also gives $V_w(I)\le wH_A+O(sQ)$.

Apply the [full gcd and volume estimates (3)–(5)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) in width $w$ to this remainder reading, as in the [proof for a joint kernel](the-two-block-loss-on-all-consecutive-powers-by-counting-shared-rows.md#the-integer-kernel-and-its-extra-factors). The target is free abelian and shifting acts invertibly. Its log rate is $O(\rho m^2+sQ/n)=o(1)$. Let $F$ be the full monic gcd at threshold $\ln\sqrt 2$, and $D'$ the codimension of the optimizing lattice. Then $F=AC$ with

~~~math
     0\lt X'=V_w(I)-w\ln M(F)\ll sQ,\qquad
     D'=o(sQ),\qquad \deg F\le D',\qquad E_F(w)\ll sQ .
~~~

Also $\ln M(C)\ll sQ/n$, and $E_C(w)\ll sQ$ by [the quotient estimate (7)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#estimates-for-taking-a-quotient) on $F,A$. If $C$ had any nontorsion root its log support at width $n$ would be $O(sQ)$ by the same remainder upper bound applied to $C$. This contradicts native minimality since $sQ/S\ll m/j=o(1)$. Thus $C$ is cyclotomic, including the option $C=1$.

### Making the cyclotomic error uniform

We detail the estimate because the number of factors of $A$ can grow. Use the circle kernel $-\ln|2\sin\pi x|$ on the circle of length one. Denote its real pairing by $\langle\ ,\ \rangle$ and the corresponding squared energy by $`\|\cdot\|^2`$ (the sum of squared Fourier coefficients at positive frequencies divided by frequency). Let $\mu_D$ denote the folded measure for a polynomial $D$, the sum of Poisson probabilities centered at the arguments of its roots $z$ with radii $\exp(-|\ln|z||)$, including atoms at radius one.

At $b=\lfloor w/2\rfloor$, let $\nu$ be the optimizing density for $A$ in the [variational formula (6)](the-cyclotomic-excess-at-a-slow-binary-minimum.md#a-density-shared-by-all-the-prime-strides), of mass $sd$ and cap $b+sd$. Its potential is at most that of $\mu_A$ plus $\delta_A\ll sQ/n$. We prove

~~~math
                            \langle\nu,\mu_C\rangle\ge-o(sQ).         \tag{7}
~~~

Put $R=\lceil e^{\sqrt T}(m+1)^2\rceil$. Take the $t$ primes in $[R,4R]$, so $t\to\infty$. Write $\sigma_p$ for pushforward by multiplication by $p$ in turns. The powers of $A$ have root polynomials $A_p=\prod_{i\in I}P_{ip}$ since $4Rm\le \rho^{-1}$. They are pairwise coprime, as $ip=i'p'$ would imply $p\mid i'$ for distinct primes. Moreover $E_{A_p}(w)\ll sQ$ by the preceding individual and common-width bounds, valid with $m$ replaced by $4Rm$ since $\ln(4Rm)=o(T)$.

The potential of $\sigma_p\nu$ is bounded by that of $\mu_{A_p}$ plus $p\delta_A$ by the kernel product formula. These densities still have mass $sd$ and cap at most $b+sd$. Testing the variational formula for $A_p$ and using the [folded resultant inequality (7)](the-cyclotomic-excess-at-a-slow-binary-minimum.md#a-density-shared-by-all-the-prime-strides) for distinct $A_p,A_l$ gives

~~~math
   \|\sigma_p\nu\|^2\ll sQ+sd R\delta_A\ll sQ,\qquad
   \langle\sigma_p\nu,\sigma_l\nu\rangle
                         \ll sd R(H_A+\delta_A) \quad(p\ne l).
~~~

Since $tR(H_A+\delta_A)=o(1)$, the squared norm of the sum is $O(tsQ)$.

When $C=1$ the claim (7) is immediate. Otherwise let $h=\deg C$ and $Y=E_C(w)$. As in the [cyclotomic test (9)](the-cyclotomic-excess-at-a-slow-binary-minimum.md#testing-an-arbitrary-cyclotomic-part), define $`C'_p`$ by giving $\Phi_l$ the multiplicity of $\Phi_{pl}$ in $C$. Then $C$ divides $`C(T^p)C'_p(T^p)`$, the quotient has degree $O(ph)$ and $`E_{C'_p}(w)\ll Y/p`$. The last bound follows by interleaving, since the middle $p-2$ layers equal $`C'_p`$, and $E_C(2pw)\ll Y$ by the [width estimate (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error), using $\ln p=o(T)$ and $\ln(w/h)\ge (1-o(1))T$ if $h>0$. Here $Y\gg h\ln(w/h)$ by the disjoint block bound for a cyclotomic product.

Pair $\nu$ with that quotient, which is coprime to $A$. The potential bound and integrality give

~~~math
 \langle\nu,\mu_C\rangle
   \ge\langle\sigma_p\nu,\mu_C+\mu_{C'_p}\rangle
                                      -O(R h(H_A+\delta_A)).
~~~

Replace the two measures on the right by their optimizers at $w$, losing at most $O(sd Y/w)$ by their potential bounds. Average over $p$. Cauchy–Schwarz for the common optimizer gives cost $O(\sqrt{sQY/t})$, and for the other optimizers individually $O(\sqrt{sQY/R})$. All four errors are $o(sQ)$, proving (7).

Test the variational formula for $F$ at $w$ with $\nu$ plus the optimizer for $C$ at $w-b$. The caps and masses add. The mixed terms are $\langle\nu,\mu_C\rangle$ and the pairing of $\mu_A-\nu$ with that second optimizer, at least $-h\delta_A$. Thus

~~~math
              E_F(w)\ge E_A(b)+E_C(w-b)-o(sQ).
~~~

The width estimate changes $E_A(b)$ to $E_A(w)$ with error $o(sQ)$ since $sd=o(sQ)$ and $w/(sd)\to\infty$. The fitting multiples of $A$ give a trial for the optimizing lattice, so $E_F(w)\le E_A(w)+o(sQ)$ by the [cost identity following (18)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-full-coefficient-for-the-peak-and-shannon-entropy). Consequently

~~~math
                  E_F(w)=E_A(n)+o(sQ),\qquad
                  Y=o(sQ),\qquad h\ln(w/h)=o(sQ),
~~~

by subadditivity, with zero understood at $h=0$.

To finish (6), use the [projected volume argument following (14)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#computing-the-projected-volume-and-the-joint-excess). The remaining projected lattice has rank $h$, since the original relation kernel consists of the fitting multiples of $A$. Every sublattice of this projection has log determinant at least $-O(D')$ by lifting a basis and adjoining the fitting multiples of $F$, whose own cost differs from the optimum by $O(D')$. Thus reducing the projected cube by that lattice costs $O(D'+h+h\ln(w/h))=o(sQ)$ in log volume by the projected lattice Gaussian estimate there. The unreduced volume has logarithm given by the radial sum for $F$ up to

~~~math
    O\big(\deg F\,(1+\ln(1+O(sQ)/\deg F))\big)=o(sQ)
~~~

by [the ordinary volume bounds (23)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width). The $h$ roots from $C$ cost $o(sQ)$. For the others replacing the denominator $\deg F$ by $d$ costs $O(sd\ln s+h)$, replacing $w$ by $n$ costs $O(sd)$ and undoing the powers in the radial distances costs $O(sd\ln(2m))$. All are $o(sQ)$ by (4). Thus the radial term is $sU+o(sQ)$. The shift term is $wH_A+E_A(n)+o(sQ)$ by the width comparison and $\deg F=o(sQ)$. This proves (6).

## Two caps for the same list

We now estimate $E_A(n)$ without summing the separate approximation errors of $s^2$ scalar products. Take the two shift counts

~~~math
    b_-=\lfloor n/(2m)\rfloor,\qquad
    b_+=\lceil n (2m)^4\rceil .
~~~

For either choice $b$ let $v_b$ be the optimizing density for $P$ at $b$, of mass $d$ bounded by $b+d$. Write $Z_i=\sigma_i v_b$. By [the potential and interval estimates (2)](../2026-12-18/removing-the-largest-spacing-ranks-by-rotating-the-capped-density.md#resultants-after-imposing-the-density-bound) and the width comparison,

~~~math
 \tfrac12\|v_b\|^2=E_P(n)+o(Q),\qquad
 V*(\mu_P-v_b)=h_b-\bar h_b,\qquad
 h_b\ge0,\qquad \bar h_b\ll Q/(bT),                                  \tag{8}
~~~

where $V$ is the circle kernel and $\bar h_b$ the mean. Indeed $\ln(n/d)\ge T$ eventually and $|\ln(b/n)|=o(T)$. For the pushforward the difference of potentials is a nonnegative function minus $i\bar h_b$, by summing over the $i$ inverse images.

At $b_-$ the sum $Z=\sum_{i\in I}Z_i$ is admissible at width $n$ for $A$. At $b_+$ use the upper bound on its log symbol, or maximize the variational objective after completing the square. More explicitly, for any admissible $u$ the objective equals

~~~math
      \tfrac12\|Z\|^2-\tfrac12\|u-Z\|^2+\langle\mu_A-Z,u\rangle.
~~~

At the lower cap use $u=Z$ and bound the last term below by $-sd W(I)\bar h_{b_-}$. At the upper cap the last term is at most $(n+sd)W(I)\bar h_{b_+}$ since the nonnegative part of the potential representation has integral $W(I)\bar h_{b_+}$. Both errors are $o(sQ)$ by (4) and (8). We get

~~~math
    \tfrac12\left\|\sum_{i\in I}\sigma_i v_{b_-}\right\|^2-o(sQ)
     \le E_A(n)\le
    \tfrac12\left\|\sum_{i\in I}\sigma_i v_{b_+}\right\|^2+o(sQ).       \tag{9}
~~~

## Nonnegative coefficients at finite width

Include the reference cap given by $b=n$ as well. Write $K=\lfloor\rho^{-1/4}\rfloor$, $\Delta=d(H+\bar h_b)$ and $`F_b=\|v_b\|^2`$. Take $a\ge b'\ge1$ with $2\le a\le K$, put $q=\gcd(a,b')$, $u=a/q$, $u'=b'/q$ and let $c_q$ be the Ramanujan sum. Define

~~~math
 \begin{aligned}
 C_{u u'}(q)&=\sum_{l\ge1}\frac{c_q(l)}{l}
                \mathop{\rm Re}(\widehat v_b(ul)\overline{\widehat v_b(u'l)}),

 \\ B_{ab'}&=\frac{\Delta(u+u')\varphi(q)-C_{u u'}(q)}{2Q}.
 \end{aligned}                                                         \tag{10}
~~~

Extend $B$ by symmetry and set $B_{11}=0$. These coefficients depend on the cap and the index of the selected sequence.

All $B_{ab'}$ are nonnegative. Indeed the [powered and rotated resultant inequality (4)](../2026-12-18/using-powers-and-rotations-together-at-the-capped-density.md#one-inequality-for-the-two-indices) applies. For distinct $u,u'$ the powered conjugates have different heights. For $u=u'=1$ the order $q$ exceeds one and (4) of the present note ensures no collision through $K$. These are the only disjointness conditions in that argument.

For all $i,j\le K$ the identity $`\sum_{q\mid g}c_q(l)=g\,1_{g\mid l}`$ with $g=\gcd(i,j)$ yields exactly

~~~math
 \langle Z_i,Z_j\rangle
      =(F_b-2\Delta)1_{i=j}+\Delta(i+j)
                -2Q\sum_{t\mid\gcd(i,j)} B_{i/t,j/t}.                 \tag{11}
~~~

In particular for arbitrary nonnegative weights $w_i$ through $K$, extended by zero, positivity of the squared norm gives

~~~math
 \boxed{\displaystyle
   \sum_{a,b'\le K} B_{ab'}\sum_{t\ge1}w_{ta}w_{tb'}
       \le \left(\frac{F_b}{2Q}+o(1)\right)\sum_{i\le K} w_i^2 .}      \tag{12}
~~~

Indeed the $\Delta$ term divided by $2Q$ costs at most $O(K^2\Delta/Q)$ times the squared norm of the weights, and this factor tends to zero by (4), (8) and $\ln(2m)=o(T)$. There is no factor depending on the number of pairs in the error in (12).

For a fixed pair, the three choices of cap give values of $B_{ab'}$ differing by $o(1)$. To see this, optimize at the largest cap and test with the optimizer at a smaller one. The difference of the two maximum values is $o(Q)$ by the width comparison. Concavity of the linear objective minus half the squared norm bounds the squared norm of the difference of optimizers by twice this difference, using the segment towards the smaller optimizer. Fixed pushforwards have operator norm at most the square root of the index by Fourier coefficients. Now use (11) recursively on divisors starting from the fixed reference cap.

Pass to a subsequence on which $F_n/(2Q)\to e$ and each fixed entry at that reference cap converges to $\beta_{ab'}$. Here $0\le e\le1$ by (4), and each entry is bounded by (12) with weights on its two indices. This choice is independent of $m$.

## A weight that controls all large pairs

Fix constants $R>1$ and $0<\eta<1/4$. Use a completely multiplicative function $f$ with $f(1)=1$ and

~~~math
   f(p)=
      \begin{cases}
        \min\{p^{-\eta},R/\sqrt p\},&p\le m,
        \\ 0,&p>m
      \end{cases}
~~~

on primes. Take $w_i=f(i)$ through $K$. On the positive integers use the probability proportional to $f(i)^2$, whose total before normalization is finite by the finite Euler product. The mean log index is

~~~math
    \sum_{p\le m}\frac{f(p)^2\ln p}{1-f(p)^2}
                      \ll_{R,\eta}\ln(2m).
~~~

Indeed all but boundedly many primes contribute $O_R((\ln p)/p)$, and the sum has this bound by dyadic summation of the [elementary prime count](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). Markov's inequality on the log index shows that the mass through $K/m$ is $1-o(1)$ for these fixed parameters. Thus for all $a,b'\le m$,

~~~math
      \sum_t w_{ta}w_{tb'}
             \ge (1-o(1))f(a)f(b')\sum_i w_i^2 .
~~~

For each $a\le m$ the product over its prime factors with multiplicities gives

~~~math
              \sqrt a\, f(a)\ge \min(a^{1/2-\eta},R).
~~~

This uses $\min(x,R)\min(y,R)\ge\min(xy,R)$ for $x,y\ge1$. In particular for $a\ge b'$ the decreasing lower envelope $\min(x^{-\eta},R/\sqrt{x})$ for both inputs yields

~~~math
               a f(a)f(b')\ge\min(a^{1-2\eta},R^2).
~~~

Write $`B^+_{ab'}=(2-1_{a=b'})B_{ab'}`$ for $a\ge b'$. Substituting into (12) proves

~~~math
 \boxed{\displaystyle
     \sum_{2\le a\le m}\sum_{1\le b'\le a}
             \frac{B^+_{ab'}}a\min(a^{1-2\eta},R^2)\le e+o(1).}       \tag{13}
~~~

First take $m$ fixed at the reference cap, choose $R\ge\sqrt m$ and pass to the limit, then let $\eta\downarrow0$. It follows that the numbers

~~~math
              \lambda_{ab'}=(2-1_{a=b'})\beta_{ab'}\qquad(a\ge2,\ 1\le b'\le a)
~~~

sum to at most $e$ by taking arbitrarily large fixed $m$. Second, fix $D\ge2$ and take $R=\sqrt{D+1}$. Along indices where $m>D$, keep the exact weights of the first $D$ rows of (13). The other rows have the factor at least $(D+1)^{1-2\eta}$ in the minimum. Take the limit superior first, then let $\eta\downarrow0$. Along indices with $m\le D$ the tail is empty. Thus at both caps

~~~math
       \limsup\sum_{D\lt a\le m}\sum_{1\le b'\le a}
              \frac{B^+_{ab'}}a
                  \le\frac{e-\sum_{2\le a\le D,\ b'\le a}\lambda_{ab'}}{D+1}.
                                                                         \tag{14}
~~~

This tail estimate is what allows a moving interval in (1).

## Returning to finite counts

For the indicator of $I$, (11) now gives

~~~math
    \frac1{2Q}\left\|\sum_{i\in I} Z_i\right\|^2
       =s\,e-\sum_{a=2}^m\sum_{b'=1}^a B^+_{ab'} N_{ab'}(I)+o(m)
       =s\,e-\sum_{a,b'}\lambda_{ab'}N_{ab'}(I)+o(m).
~~~

The last sum uses the lower triangle $a\ge2$, $1\le b'\le a$. For the second equality use convergence on the finite set $a\le D$ and $N_{ab'}(I)\le m/a$ on the remaining pairs, then (14) and $\sum\lambda_{ab'}\le1$. All bounds are uniform in $I$. The two caps give the same answer. By (9) this is $E_A(n)/Q$ up to $o(m)$. Since $U/Q\to1-e$, (6) proves (1), and (5) gives (2) because $W(I)\le m^2$.

Finally the weights are intrinsic to the limiting prime counts. Write $g(I)$ for the limit on the left in (1) at a fixed list. Then

~~~math
 \begin{aligned}
    1-g(\{i\})&=\sum_{a\mid i,\ a>1}\lambda_{aa},
    \\ g(\{i\})+g(\{j\})-g(\{i,j\})
          &=\sum_{t\mid\gcd(i,j)}\lambda_{i/t,j/t}\qquad(i>j).
 \end{aligned}
~~~

Subtracting the proper-divisor contributions successively recovers all weights. The theorem allows nonzero mass at small pairs as well as total mass strictly below one. It does not exclude the vanishing-rate hypothesis.

## Sparse lists of pairwise coprime strides

**Theorem 2.** On the original selected sequence let $I$ be any list of distinct pairwise coprime positive integers, with $m=\max I$, $\ln(2m)=o(T)$ and $s=|I|\to\infty$. Then

~~~math
 \boxed{\begin{aligned}
          2V_n(I)-V_{2n}(I)&=sQ+o(sQ),
          \\ V_w(I)&=(w/n)L W(I)+sQ+o(sQ) \qquad(w=n,2n).
 \end{aligned}}                                                       \tag{15}
~~~

In particular this applies to any growing selection of primes, however sparse within the interval. There is no assumption on the product of the strides. The error in Theorem 1 alone could exceed the entire term $sQ$.

Take $`J=I\setminus\{1\}`$, $r=|J|$, and let

~~~math
      k=\min\left(\lfloor r/2\rfloor,
                         \left\lfloor\frac{\ln K}{\ln m}\right\rfloor\right).
~~~

We have $k\to\infty$. In (12) use the indicator of all products of $k$ distinct members of $J$. These products are distinct by coprimality, and at most $K$. For every divisor $a>1$ of any $i\in J$ the fraction of the products divisible by $a$ is at least $k/r$. Such a divisor belongs to just one member of $J$. For distinct $i,j\in J$, the only way to write $i=ta,j=tb'$ with integer $t\ge1$ is $t=1$. Moreover

~~~math
             \frac{\sum_t w_{ti} w_{tj}}{\sum_t w_t^2}
              \ge \frac{\binom{r-2}{k-1}}{\binom r k}
               =\frac{k(r-k)}{r(r-1)}\ge\frac{k}{2r}
~~~

by taking $t$ to be a product of $k-1$ other members. Thus at either cap (12) bounds the whole nonnegative sum in (11) for $J$, after division by $2Q$, by $O(r/k)=o(r)$. In particular

~~~math
               \frac1{2Q}\left\|\sum_{i\in J} Z_i\right\|^2
                           =r\,\frac{F_b}{2Q}+o(r).
~~~

Adding index one if necessary costs $O(\sqrt r+1)$ by Cauchy–Schwarz. At both caps $F_b/(2Q)+U/Q=1+o(1)$ by (4) and (8). Now (9), (6) and (5) prove (15) without passage to any subsequence.

There is also a conclusion for bounded $s$ with arbitrarily moving pairwise coprime strides in the same range. Both normalized quantities (1) and (2) are then between $s-1-o(1)$ and $s+o(1)$. For nonempty $J$ use the indicator of all products of the elements of $J$ with each exponent from zero to $\lfloor\ln K/(r\ln m)\rfloor$. The upper limit tends to infinity. Now the overlap fractions above tend to one, also for pairs involving index one. Each needed diagonal term and each distinct pair occurs once in the lower triangle. Thus the total subtracted in (11) after normalization is at most $F_b/(2Q)+o(1)\le1+o(1)$. If $J$ is empty the claim follows directly from the one-stride estimate at index one.

Finally for the growing lists of (15) we have

~~~math
                0\le\sum_{i\in I}V_w(\{i\})-V_w(I)=o(sQ).
~~~

Indeed (11) on a single index, (9) and (6) bound each singleton above by $(w/n)L i+Q+o(Q)$ uniformly. Thus sharing the bits among all these readings costs a vanishing fraction even of their total second term.
