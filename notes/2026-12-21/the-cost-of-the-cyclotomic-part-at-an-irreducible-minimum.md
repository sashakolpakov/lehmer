# The cost of the cyclotomic part at an irreducible minimum

## Deleting the cyclotomic factors

At a width $n$ take any monic integral polynomial $G$ of degree $D<n$, unit constant term and at least one nontorsion root which minimizes

~~~math
              t=t_n=\frac{\ln T_G(n-D)}{n-D},
~~~

where $T_F(v)$ is the volume of the first $v$ coefficient shifts of $F$. Write $H_F=\ln M(F)$ and $E_F(v)=\ln T_F(v)-vH_F$, $E_F=E_F(n)$. Set

~~~math
       h=H_G,\qquad Y=n(t-h),\qquad
       \Lambda=\ln(n/D),\qquad \sigma=h+(t-h)/\Lambda,\qquad
       L=\ln(1/\sigma).
~~~

Suppose $G=P C$ where $P$ is **irreducible and noncyclotomic**, of degree $d$, and $C$ is an arbitrary cyclotomic product, with repetitions allowed. This hypothesis holds for every minimizer outside a single exceptional set of finite $1/(n\ln n)$ weight by the [bound on the number of factors](the-squared-multiplicities-at-a-minimum-shift-volume.md#how-often-several-noncyclotomic-factors-are-possible) if $t_n\to0$.

**Theorem.** For sufficiently small $t$, with absolute constants,

~~~math
 \boxed{\displaystyle
       E_C+|E_P-Y|\ll D+\sigma L Y .}                                  \tag{1}
~~~

In particular, writing $R(C)$ for the sum of the squares of the multiplicities of the distinct complex roots of $C$,

~~~math
       R(C)\ll \frac{D+\sigma LY}{\Lambda}
             \ll \frac{\sigma^{1/3}Y}{L\Lambda} .                       \tag{2}
~~~

The estimate allows arbitrary degree loss under powering the roots of $P$. When there are many collisions, their individual contributions to the comparison get smaller. This will follow from the optimality of $G$ applied to the centers of the colliding fibers.

Two consequences are proved below. The cyclotomic part makes a summable contribution at the power $4/3$ without any logarithmic correction. Also, whenever $Y\le Kd/(\sigma L)$ for a fixed $K$, any first collision at an exponent $q$ with fiber size $r$ must satisfy

~~~math
                        q/r\gg_K 1/\sigma.                            \tag{3}
~~~

The latter conclusion applies, in particular, if $t_n\ln(1/t_n)\ln n$ stays bounded.

## A small excess at every prime that loses degree

We work along $t\to0$. The [cube root degree bound](a-cube-root-bound-for-the-degree-of-a-near-minimizer.md#a-bound-with-the-actual-error-in-the-minimum) and the [preliminary deletion estimate (2)](the-squared-multiplicities-at-a-minimum-shift-volume.md#a-bound-for-every-factor-at-once) give

~~~math
           DL\ll \sigma^{1/3}Y,\qquad
           \delta:=\frac{D+|E_P-Y|}{Y}\ll\sigma^\kappa                 \tag{4}
~~~

for some absolute $\kappa>0$. In particular $\delta L=o(1)$. The bounds $Y\le nt$ and $t\le\sigma\Lambda$ imply

~~~math
                  \Lambda\ge \tfrac43 L+\ln L-\ln\Lambda-O(1),
                  \qquad L\le(3/4+o(1))\Lambda .                      \tag{5}
~~~

Use all $m\asymp 1/(\sigma L)$ primes in $[Q,4Q]$ with $Q=1/\sigma$. We have $\ln(n/(4QD))\gg\Lambda$ by (5). In particular the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) permits a change between $n$ and $O(Qn)$ with at most a constant factor in $E_F+\deg F$ for any divisor $F$ of $G$.

For a prime $q$ in this list let $P_q$ be the minimal polynomial of $\alpha^q$ for a root $\alpha$ of $P$. Each occupied fiber has the same size $r=r_q$ by conjugacy, so $d_{P_q}=d/r$ and $H_{P_q}=qh/r$. The first $r$ powered layers are $P_q$ and the rest are constant. By [interleaving (5)](controlling-the-cyclotomic-degree-by-sorted-layers.md#two-operations-on-lists-of-polynomials),

~~~math
           rE_{P_q}\le E_P(2qn)+dqh\ll Y .
~~~

Testing $P_q$ in the fitting minimum gives $r(nt-dt)-nqh\ll Y$. If $r=q$, then $q(Y-dt)\ll Y$, impossible since $dt=o(Y)$ and $Q\to\infty$. Therefore $r<q$.

When $r\ge2$, $q$ is a first collision, meaning powering is injective for all proper divisors of $q$. The [first collision comparison (1)](../2026-12-19/splitting-a-single-density-to-contract-colliding-powers.md#a-quantitative-comparison) applies by (5). Its centered polynomial $B$ has degree $d/r$ and $H_B=h/r$ since $r<q$. Consequently

~~~math
 \begin{aligned}
       Y+nh/2-dt+\frac{r-1}{4}E_{P_q}(\lfloor n/q\rfloor)
           &\le E_B+\frac{r-1}{4}E_{P_q}(\lfloor n/q\rfloor)
           \\ &\le E_P+O\big(d(1+qh/r)\big) .
 \end{aligned}
~~~

Here the lower bound is simply the trial $B$ in the minimum. By (5) the width comparison from $\lfloor n/q\rfloor$ to $n$ for $P_q$ costs at most a constant factor on $E_{P_q}(\lfloor n/q\rfloor)+d/r$. Thus

~~~math
        r\ge2 \quad\Longrightarrow\quad
          nh+r E_{P_q}\ll\delta Y,\qquad r\ll 1+Q\delta .             \tag{6}
~~~

For the last bound use $r(nt-dt)-nqh\ll Y$ and $Y\le nt$. Both conclusions concern precisely the primes with collisions.

## Averaging the same density over all these primes

Use the circle kernel $V(x)=-\ln|2\sin\pi x|$, the pairing $`\mathcal B(\rho,\mu)=\int(V*\rho)\,d\mu`$ and $\mathcal E(\rho)=\mathcal B(\rho,\rho)$. Let $\mu_F$ sum the Poisson probabilities of the roots $z$ of $F$ at their arguments with radii $\exp(-|\ln |z||)$, allowing point masses. The [density and resultant estimates (6)–(7)](../2026-12-19/the-cyclotomic-excess-at-a-slow-binary-minimum.md#a-density-shared-by-all-the-prime-strides) give, for $w$ large compared with $d_F=\deg F$,

~~~math
 \begin{aligned}
 \mathcal L_F(w)
   &=\max_{0\le\nu\le w+d_F,\ \int\nu=d_F}
       \big(\mathcal B(\nu,\mu_F)-\tfrac12\mathcal E(\nu)\big)
                         \ \in [E_F(w),E_F(w)+d_F/2],
 \\ V*\nu_F&\le V*\mu_F+\epsilon_F,\qquad
 \tfrac12\mathcal E(\nu_F)+w\epsilon_F=\mathcal L_F(w)
 \end{aligned}
~~~

for the optimizer and $\epsilon_F\ge0$. For coprime monic integer polynomials $F,H$ we have $\mathcal B(\mu_F,\mu_H)\le d_F H_H+d_H H_F$.

Set $b=\lfloor n\sigma\rfloor$, $v=n-b$ and use the optimizer $\nu$ for $P$ at $v$. By the [saturated interval bound (2)](a-cube-root-bound-for-the-degree-of-a-near-minimizer.md#parameters-for-the-proof) its error is $\epsilon_P\ll Y/(n\Lambda)\le\sigma$ up to a constant factor. Write $\rho_q$ for the pushforward of $\nu$ by multiplication by $q$. The cap remains at most $v+d$, and the potential inequality summed over preimages gives

~~~math
                  V*\rho_q\le r_q V*\mu_{P_q}+q\epsilon_P.
~~~

The multiplicity $r_q$ matters here. In the variational bound for $P_q$ at $n$ test with $\rho_q/r_q$, of the right mass and cap. Integrating the potential bound against $\rho_q$ gives

~~~math
      \tfrac12\mathcal E(\rho_q)\le
         r_q^2\mathcal L_{P_q}(n)+d q\epsilon_P .
~~~

For $r_q=1$ this is $O(Y)$. Otherwise (6) and $d\le\delta Y$ give $O(r_q\delta Y+d)=O((1+Q\delta^2)Y)$. For distinct primes $q,l$ the polynomials $P_q,P_l$ are coprime, since the maximum root modulus strictly increases with the exponent. By the two potential bounds and the resultant estimate,

~~~math
   \mathcal B(\rho_q,\rho_l)
     \le r_q r_l\mathcal B(\mu_{P_q},\mu_{P_l})
                            +d(q+l)\epsilon_P
     \le d(q+l)(h+\epsilon_P)\ll d .
~~~

The two degree losses cancel in this last estimate. Thus with $\rho=m^{-1}\sum_q\rho_q$,

~~~math
     \mathcal E(\rho)\ll d+Y(\sigma L+L\delta^2),\qquad
     \frac{\mathcal E(\rho_q)}{q}\ll Y(\sigma+\delta^2).               \tag{7}
~~~

## Testing the whole cyclotomic part

Put $Z=E_C$, $c=\deg C$. For $C=1$ the result follows directly by concavity, so suppose $c>0$. We have $Z\gg R(C)\Lambda$ by the [quadratic multiplicity estimate (6)](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots) and $H_C=0$. By (5), $E_C(b)\gg Z$ by the width comparison. Write $m_l$ for the multiplicity of $\Phi_l$ in $C$, and put $`C'_q=\prod_l\Phi_l^{m_{ql}}`$. As in [the test with an arbitrary cyclotomic product](../2026-12-19/the-cyclotomic-excess-at-a-slow-binary-minimum.md#testing-an-arbitrary-cyclotomic-part),

~~~math
    C(X)\mid C(X^q)C'_q(X^q),\qquad d_{C'_q}\le c/(q-1),
                    \qquad E_{C'_q}\ll Z/q .
~~~

Indeed the middle $q-2$ powered layers of $C$ equal $`C'_q`$, so the last bound follows by interleaving and the width comparison. The quotient by $C$ in this divisibility is cyclotomic of degree at most $2qc$. Thus its pairing against $\nu$ is at most $2qc(h+\epsilon_P)\ll c$. Using the potential identity for substitution and averaging gives

~~~math
     \mathcal B(\nu,\mu_C)\ge
          \mathcal B(\rho,\mu_C)
            +\frac1m\sum_q\mathcal B(\rho_q,\mu_{C'_q})-O(c).
~~~

In these last pairings replace the root measures by optimizers at $n$. The potential inequality costs $O(dZ/n)$, and Cauchy in the energy with (7) gives

~~~math
           \mathcal B(\nu,\mu_C)
              \ge -O\left(\sqrt{Z\big(d+Y(\sigma L+L\delta^2)\big)}
                                       +c+dZ/n\right).
~~~

Now test $\mathcal L_G(n)$ with $\nu$ plus the optimizer for $C$ at $b$. This adds the masses and caps exactly. The other interaction is at least $-c\epsilon_P$, so

~~~math
    Y+D/2\ \ge\ E_G+D/2
       \ \ge\ E_P(v)+E_C(b)+\mathcal B(\nu,\mu_C)-c\epsilon_P .
~~~

Here $E_G\le Y$ by concavity, which also gives $E_P(v)\ge E_P-O(\sigma Y)$. Absorb $dZ/n$ and the square root into a sufficiently small fixed multiple of $Z$ and the remaining errors. Since $E_P\ge Y-dt$ by the trial $P$, we get

~~~math
                Z+|E_P-Y|\ll D+Y(\sigma L+L\delta^2).
~~~

By (4) the last error $YL\delta^2=(D+|E_P-Y|)L\delta$ can be absorbed, proving (1). The lower bound on $Z$ and (4) now give (2), using $\sigma L^2=o(\sigma^{1/3})$.

## Collisions and summability

Suppose $Y\le Kd/(\sigma L)$, with $K$ fixed. Equations (1)–(2) imply $D=d+O_K(D/\Lambda)$, hence $E_P\le Y+O_K(d)$. For any first collision $q$, including a composite exponent, let $r$ be the common number of conjugates in each occupied fiber and put $a=q/r$. Suppose along a sequence $a\sigma\to0$. Then $n/(ad)\to\infty$ by (5), so the first collision comparison applies again with a centered polynomial of degree $d/r$ and height at most $h$. It gives

~~~math
         (r-1) E_{P_q}(\lfloor n/q\rfloor)
                        \ll_K d(1+ah)\ll_K d.                         \tag{8}
~~~

Here $P_q$ denotes the minimal polynomial of $\alpha^q$ also for composite $q$. Yet its height is $ah=o(1)$ and the number of available shifts divided by its degree tends to infinity. Take $\lfloor B d/r\rfloor$ shifts for $`B=\min\{\sqrt{n/(ad)},(ah)^{-1/2}\}`$. They fit and their linear term is $o(d/r)$. The [disjoint block bound](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#a-multiple-with-one-prescribed-factor) gives an excess $\gg (d/r)\ln B$, contradicting (8). This proves (3). To see the stated sufficient condition on $t_n$, the [embedding determinant bound](entropy-above-the-limiting-rate-and-a-stationary-carry.md#a-comparison-at-two-finite-lengths) gives $Y\le d(t+\tfrac12\ln n)$ by the trial $P$. Also $\sigma L\le t\ln(1/t)$ for sufficiently small $t$.

Finally let $\mathcal I$ consist of all widths where the selected minimizer satisfies the factorization hypothesis. If $t_n\to0$, then

~~~math
              \sum_{n\in\mathcal I}
                   \frac{R(C_n)}{n^2 t_n^{4/3}}<\infty .              \tag{9}
~~~

Indeed set $l_n=\ln(1/t_n)$. By (2), (5) and the [last shift comparison (3)–(5)](an-abel-series-for-the-last-coordinate-of-a-minimum-volume-word.md#the-cost-of-changing-the-minimizer), the summand is $O((l_{n+1}-l_n)/l_n^2)$ at all sufficiently large indices of $\mathcal I$. This is summable since the increments are nonnegative and $O(1/n)$. The argument controls only the cyclotomic part. It gives no summable upper bound for $Y/(n^2t_n)$.

## The endpoint for the cyclotomic part at every width

In fact (9) holds **summed over all widths**. Now use $G=S C$ with $S$ the whole noncyclotomic part, of degree $d$, allowing arbitrary factors and repetitions. We show for small $t$ that

~~~math
                  R(C)\ll \frac{\sigma^{1/3}Y}{L^{3/2}} .            \tag{10}
~~~

Use the [adaptive prime interval (4)](a-cube-root-bound-for-the-degree-of-a-near-minimizer.md#parameters-for-the-proof), which now has $Q\asymp L\sigma^{-2/3}$ by the proved degree bound $DL/Y\ll \sigma^{1/3}$. Its parameters satisfy $m\asymp\sigma^{-2/3}$ and $mQD\sigma\ll Y$.

If there is any collision on the distinct nontorsion roots at one of those primes, the [squared rotation estimate (5)](the-squared-multiplicities-at-a-minimum-shift-volume.md#the-cuts-with-squared-multiplicities) gives

~~~math
               R(G)L\ll D+Y/\sqrt Q .
~~~

Since $D\le R(G)$, absorption proves (10) in this case, even with $G$ in place of $C$.

Otherwise the [two cuts](a-cube-root-bound-for-the-degree-of-a-near-minimizer.md#extracting-the-nontorsion-part) supply a sublist of $M\ge3m/4$ primes for which the powered copies of $S$ have overlap bounded by an absolute constant at every root. Use the optimizer for $S$ at $v=n-\lfloor n\sigma\rfloor$ as above, with $E_S\ll Y$ by the preliminary deletion estimate. We claim that the pushed densities on the sublist satisfy

~~~math
     \mathcal E(\rho_q)\ll Y,\qquad
      \mathcal E\left(M^{-1}\sum_q\rho_q\right)\ll Y/M .              \tag{11}
~~~

The first bound follows by testing with $\rho_q$ as before, since powering is injective and $E_{S^{[q]}}\ll Y$ by interleaving, where $S^{[q]}$ retains all multiplicities. For the second bound use [the pushed density argument](the-global-binary-minima-agree-to-first-order.md#the-sum-of-the-pushed-densities). We spell out the width and error estimates. Put $w=Mn$ and sort the $S^{[q]}$ by multiplicity into polynomials $U_i$. The total degree is at most $MD$, and only boundedly many $U_i$ are nonconstant. Interleaving gives $E_{S^{[q]}}(2w)\le E_S(4qw)+Dqh\ll Y$ by (5) and the width comparison. Sorting at total width $2w$ with correction $O(M^2QDh)=O(MY)$ now gives $\sum_i\mathcal L_{U_i}(w)\ll MY$.

Write $\tau=\sum_q\rho_q$. Its mass is at most $MD$ and its density at most $w$ since $D\le\lfloor n\sigma\rfloor$ by (5). The pushed potential errors integrated against $\tau$ cost $O(M^2 DQ\sigma)=O(MY)$. Also the potential of each $\mu_{U_i}$ equals that of its optimizer plus a nonnegative term minus its mean, the mean being at most $\mathcal L_{U_i}(w)/w$ by the [potential identity (7)](removing-dense-fibers-at-one-prime-without-a-degree-cutoff.md#the-interaction-across-the-cut). The nonnegative terms therefore contribute at most $O(MY)$ against $\tau$. Cauchy on the bounded number of optimizer pairings gives

~~~math
                \mathcal E(\tau)\ll
                      \sqrt{MY\mathcal E(\tau)}+MY ,
~~~

proving (11). This avoids requiring coprimality between different powered copies.

The test with $C$ and the $`C'_q`$ above now gives

~~~math
      \mathcal B(\nu,\mu_C)
                 \ge-O\left(\sqrt{ZY/M}+c+dZ/n\right)
~~~

since $Q\gg M$, $Q\sigma=O(1)$ and $Z=E_C$. In this section $\nu$ optimizes for $S$ and $c=\deg C$. The same final variational comparison and the trial $S$ give

~~~math
          R(C)\Lambda\ll Z\ll D+Y/M+\sigma Y
                            \ll \sigma^{1/3}Y/L ,
~~~

which implies (10). If $t_n\to0$, sum as in (9) using $l_n^{-3/2}$ instead of $l_n^{-2}$.

For completeness, suppose the limit $`t_*`$ of the fitting minima is positive. Write $p_n$ for the next log orthogonal length at the chosen minimizer, as in the [last shift comparison](an-abel-series-for-the-last-coordinate-of-a-minimum-volume-word.md#summable-dimension-terms). We have $`t_*\le h\le p_n\le t_n`$ by the characterization of the limit and Jensen, and $D/n\ll t_n-p_n$, so $D=o(n)$. The first $D$ shifts give $E_G(D)\ge D((\ln2)/2-h)\gg D$ since $t_n\le0.31$ eventually. The quadratic multiplicity estimate at total width $2D$ now gives $R(G)\ll E_G(D)+Dh\ll Y$. Comparing the excess from $\lfloor(n-D)/2\rfloor$ to $n-D$ and using concavity gives $p_n-h\ll(D+Y/\Lambda)/n$. Hence $Y\ll n(t_n-p_n)$ since $D\ll n(t_n-p_n)$ and $\Lambda\to\infty$. The last shift comparison gives $\sum_n(t_n-p_n)/n<\infty$, proving convergence also in this case. Thus without a restriction on the limit or the minimizing factors,

~~~math
      \boxed{\displaystyle
             \sum_{n\ge3}\frac{R(C_n)}{n^2 t_n^{4/3}}<\infty .}
~~~

The estimate leaves the contribution of the noncyclotomic part at this endpoint unresolved.
