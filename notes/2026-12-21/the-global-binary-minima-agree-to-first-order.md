# The global binary minima agree to first order

## The comparison

For each nontorsion algebraic unit $\alpha$ use the powers $1,\alpha,\ldots,\alpha^{n-1}$. Let $t(\alpha)$ be the least log covolume per rank of a nonzero sublattice of their integer relations, with value $+\infty$ if none exist. For independent uniform binary words $B,B'$ put

~~~math
 \begin{aligned}
   V_\alpha(B)&=\sum_{i=0}^{n-1} B_i\alpha^i,
   \\ a(\alpha)&=-n^{-1}\ln\Pr(V_\alpha(B)=V_\alpha(B')),
   \\ s(\alpha)&=n^{-1}\ln\#\{V_\alpha(B):B\in\{0,1\}^n\}.
 \end{aligned}
~~~

Let $`t_*,a_*,s_*`$ be their separate minima, as in the [global minimum problem](the-global-minimum-and-collisions-at-small-primes.md#a-bound-at-the-minimizing-width).

**Theorem.** As $`t_*\to0`$, without a condition on its rate,

~~~math
                 \boxed{\displaystyle s_*\sim a_*\sim t_* .}         \tag{1}
~~~

At every unit with $`t(\alpha)=(1+o(1))t_*`$, both binary statistics are $`(1+o(1))t_*`$. This includes minimizers of either binary statistic and their relative near minimizers. Both binary minima in (1) can also be taken on the first $n$ powers at primes of bit length $n^2$ with multiplier order at least $n^2$.

Here is the stronger degree conclusion used in the proof. Write $t=t(\alpha)\to0$, $L=\ln(1/t)$ and take the primitive positive-leading gcd $G$ of the greatest-rank minimizing lattice at the first slope. Set

~~~math
               D=\deg G,\qquad h=\ln M(G),\qquad Y=n(t-h).
~~~

Then

~~~math
 \boxed{\displaystyle
        n(t-t_*)=o(Y)\quad\Longrightarrow\quad LD=o(Y).}               \tag{2}
~~~

In particular (2) applies at every exact minimum, even when $Y=o(nt)$. The [earlier estimate (1)](the-global-minimum-and-collisions-at-small-primes.md#a-bound-at-the-minimizing-width) allowed a loss depending on the least log measure through degree $D$. The step eliminating it is to cut the list of powered polynomials at one common multiplicity rank. Every prime has a nontorsion output that occurs at that prime alone. Global minimality makes even that one output sufficient to charge the entire original excess to the sparse side.

## Injectivity at the selected primes

Let $d_P=\deg P$, $H_P=\ln M(P)$ and $E_P(v)$ be the log volume of the first $v$ coefficient shifts minus $vH_P$ for monic integral $P$ with unit constant term. Write $E_P=E_P(n)$ and use zero for $P=1$. The [interval theorem](the-first-slope-on-an-arbitrary-set-of-active-positions.md#the-interval-theorem) and [width estimates](controlling-the-cyclotomic-degree-by-sorted-layers.md#two-operations-on-lists-of-polynomials) give $G$ monic with unit constant term, $0<h<t$, and

~~~math
 \begin{aligned}
  DL&\ll Y\le nt,\qquad E_G=Y+o(Y),
  \\ d_P L&\ll E_P,\qquad
  E_P(\lfloor n/2\rfloor)\ge (1-O(1/L))E_P,\qquad
  E_P(8n/t)\ll E_P\quad(P\mid G).
 \end{aligned}                                                       \tag{3}
~~~

Round large widths up. In fact the [width comparison (7)–(8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $E_P(nL^C)\le(1+o(1))E_P$ for $P\mid G$ and any fixed $C>0$, since $\ln(n/D)\ge L-O(1)$.

Assume the hypothesis of (2). At any polynomial $P$ of degree at most $D$ with a nontorsion root, the global minimum applied to its fitting shifts gives

~~~math
        E_P\ge n(t_*-H_P)-Dt_*
                    \ge n(t-H_P)-o(Y).                               \tag{4}
~~~

In particular $E_P\ge Y-o(Y)$ whenever $H_P\le h$. This applies even if the chosen root differs from $\alpha$.

Suppose for a contradiction that $LD/Y\to\lambda>0$ on a subsequence. Put $Q=L^8$ and take all primes $q\in[Q,4Q]$, of number $m\asymp Q/\ln Q$ by the [elementary prime bounds](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). We first claim that all these powers are injective on the distinct nontorsion roots of $G$ for sufficiently small $t$.

For a given $q$ write $G_{q,i}$ for the polynomial with multiplicity at $y$ equal to the $`i`$th largest multiplicity in $G$ over the preimages under $z\mapsto z^q$, counting zeros. Let $r$ be the maximum number of distinct nontorsion roots in one fiber. The degrees sum to $D$ and the log measures sum to $qh$. By [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials),

~~~math
         \sum_i E_{G_{q,i}}(2qn)
                    \le E_G(4q^2 n)+Dqh\le Y+o(Y).                    \tag{5}
~~~

In particular $r=q$ is impossible. In that case the sum of (4) over the $q$ layers would give at least $q(Y-o(Y))$ on the left of (5).

Suppose $2\le r<q$. Pass to a further subsequence with $Y/(nt)$ convergent. We use the [centering construction and density comparison (7)–(11)](the-global-minimum-and-collisions-at-small-primes.md#centering-one-multiplicity-level). It constructs a monic integral $B$ of degree at most $D/r$, with a nontorsion root and $H_B\le h/r$, by selecting the mean position of the top $r$ preimages in each fiber with a strict multiplicity gap there.

**If $Y/(nt)$ is bounded away from zero**, summing (4) through $r$ gives $rnt\le nqh+O(Y)+o(qY)$, so $q-r\gg q$ along this subsequence. The layers $G_{q,r+1},\ldots,G_{q,q-1}$ are identical and purely cyclotomic by the preimage orders of roots of unity. Hence $E_{G_{q,r+1}}(2qn)\ll Y/q$ by (5). The [quadratic form comparison](the-global-minimum-and-collisions-at-small-primes.md#comparing-the-two-quadratic-forms) now gives

~~~math
           E_B+\sum_{i\ne r}E_{G_{q,i}}(\lfloor n/q\rfloor)
                                     \le E_G+o(Y).
~~~

The width error there is $O(Y(1+\ln q)/L)=o(Y)$. The disjoint block argument following (7) there gives $E_{G_{q,i}}(\lfloor n/q\rfloor)\gg d_{G_{q,i}}L$, since $q\sqrt t=o(1)$. As $d_{G_{q,r}}\le D/2$, the sum is $\gg DL$. This contradicts $E_B\ge Y-o(Y)$ from (4).

**If $Y=o(nt)$**, we need only $E_B=O(Y)$. In the same density comparison keep cap $q^2 n+D$ and use (5) on **both** layers $r,r+1$. The norms of the split densities $\omega_r,\omega_{r+1}$ there have squares $O(qY)$ by (9)–(10) there, since $d_{G_{q,i}(X^q)}\le qD$ and $n\bar h\ll Y/q$. Thus the quadratic expression

~~~math
        \frac{1}{2q}\left(\sum_i\|\omega_i\|_V^2
                           -\|\omega_r-\omega_{r+1}\|_V^2\right)
~~~

is bounded below by $-O(Y)$. The remaining errors are $O(Y/q+D+q^2Dt+qD\bar h)=o(Y)$ as in that comparison. This gives $E_B\le E_G(q^2n)+O(Y)=O(Y)$. But (4) gives $E_B\ge nt/2-o(Y)$, again impossible.

These arguments use global minimality only through (4). They prove the claimed injectivity uniformly, since any sequence of offending primes admits one of the two subsequences.

## One sparse output at every prime

For each selected prime first remove the repeated cyclotomic preimages. The interior layers $G_{q,2},\ldots,G_{q,q-1}$ are now identical cyclotomic polynomials, so $E_{G_{q,2}}+d_{G_{q,2}}\ll Y/q$ by (5) and the degree sum. Put

~~~math
              F_q=G/\gcd(G,G_{q,2}(X^q)).
~~~

The denominator is purely cyclotomic. The [one-prime comparison (3)](removing-dense-fibers-at-one-prime-without-a-degree-cutoff.md#the-two-divisors-at-one-cut) with cut at $2$, followed by (4) for $F_q$ and (3) for the denominator, gives

~~~math
              E_{F_q}=Y+o(Y),\qquad d_{F_q}=D-o(Y/L).                 \tag{6}
~~~

All errors are uniform in the selected primes. At any $y$ only a preimage of multiplicity strictly greater than the second largest can survive. Thus the power $q$ is injective on **all** distinct roots of $F_q$. Every nontorsion root of $G$ keeps its original multiplicity.

Let $P_q$ be the polynomial with the roots of $F_q$ raised to the $`q`$th power, retaining their multiplicities. For each $q$ there is a nontorsion root $y$ of $P_q$ belonging to no other $P_{q'}$. To see this, choose any nontorsion root $z_0$ of $G$. Write $\mathfrak h(z)$ for the absolute logarithmic height, so $\mathfrak h(z^a)=a\mathfrak h(z)$. Among the roots $z$ of $G$ for which $\mathfrak h(z)/\mathfrak h(z_0)$ is positive rational, choose one maximizing the $q$-adic valuation of that ratio. If $z^q=w^{q'}$ with $w$ a root of $G$ and $q'\ne q$ another selected prime, then

~~~math
       \frac{\mathfrak h(w)}{\mathfrak h(z_0)}
         =\frac q{q'}\frac{\mathfrak h(z)}{\mathfrak h(z_0)} .
~~~

This is in the chosen class with strictly larger valuation, a contradiction. Take $y=z^q$. The choice of $z$ may depend on $q$.

## A single rank across the different primes

Sort the list of $P_q$ by multiplicities in decreasing order, writing $J_i$ for the polynomial giving at each $y$ the $`i`$th largest of the $m$ multiplicities there. The list has total degree at most $mD=o(n)$ and total log measure at most $4mQt$. By interleaving applied to $F_q$, we have $E_{P_q}(2n)\le E_{F_q}(4qn)+Dqh\ll Y$. Thus the [sorting estimate (4)](controlling-the-cyclotomic-degree-by-sorted-layers.md#two-operations-on-lists-of-polynomials) at width $2n$ gives

~~~math
           \sum_i (E_{J_i}+d_{J_i})\ll mY ,
~~~

since the correction is at most $4m^2DQt=o(mY)$. By harmonic averaging choose an integer $m^{1/8}\le j\le m^{1/4}$ and put $J=J_j$, with

~~~math
                          j(E_J+d_J)\ll mY/\ln m .                    \tag{7}
~~~

For every $q$ use this same $J$ in the cut

~~~math
             A_q=J(X^q),\qquad R_q=\gcd(F_q,A_q),\qquad B_q=F_q/R_q .
~~~

The preimage $z$ of the preceding section survives in $B_q$, since the $`j`$th largest multiplicity at $z^q$ is zero. Thus $B_q$ has a nontorsion root, $H_{B_q}\le h$ and $E_{B_q}\ge Y-o(Y)$ by (4).

Write $W_q$ for the polynomial obtained by powering $B_q$ by $q$ with multiplicities retained. Since powering is injective on the distinct roots of $F_q$, at any $y$ we have

~~~math
   \mathop{\mathrm{mult}}_{W_q}(y)=
    \big(\mathop{\mathrm{mult}}_{P_q}(y)-\mathop{\mathrm{mult}}_J(y)\big)_+ . \tag{8}
~~~

In particular a fixed $y$ belongs to **fewer than $j$** of the $W_q$, counting distinct primes. Its original multiplicities need not be equal. The divisors $B_q$ and $R_q$ may share roots, but $B_q$ and $A_q/R_q$ are coprime by the definition of the gcd.

## Bounding the total interaction at the cut

We show

~~~math
              \sum_q(E_{B_q}+E_{R_q})\le mY+o(mY).                   \tag{9}
~~~

We include the bounds on the varying divisors and on the larger polynomial $J$, whose degree need not be at most $D$. On the normalized circle in turns put $V(x)=-\ln|2\sin\pi x|$, $`\mathcal B(\rho,\mu)=\int(V*\mu)\,d\rho`$, and $\mathcal E(\rho)=\mathcal B(\rho,\rho)$. Let $\mu_P$ sum the Poisson measures at the arguments of the roots $z$ with radii $\exp(-|\ln|z||)$, including point masses at radius one. Recall the [variational bounds (7)–(8)](removing-dense-fibers-at-one-prime-without-a-degree-cutoff.md#the-interaction-across-the-cut). When $v$ is large compared with $d_P$,

~~~math
 \begin{aligned}
 E_P(v)&\le\mathcal L_P(v)
   =\max_{0\le\nu\le v+d_P,\ \int\nu=d_P}
      \left(\mathcal B(\nu,\mu_P)-\tfrac12\mathcal E(\nu)\right)
                \le E_P(v)+d_P/2,
 \\ V*\nu_P&\le V*\mu_P+\delta_P,\qquad
              0\le\delta_P\le\mathcal L_P(v)/v ,
 \end{aligned}                                                       \tag{10}
~~~

with $\nu_P$ an optimizer. For a bounded nonnegative density $\rho$ of mass $b$,

~~~math
  -\sqrt{2\mathcal E(\rho)\mathcal L_P(v)}-b\delta_P
   \le\mathcal B(\rho,\mu_P)
   \le\sqrt{2\mathcal E(\rho)\mathcal L_P(v)}+\|\rho\|_\infty\delta_P. \tag{11}
~~~

Take $\nu_q$ optimizing for $B_q$ at $v=\lfloor n/2\rfloor$, with $\delta_q\ll E_{B_q}/n$ by (3). Put

~~~math
      Z=\sum_q E_{B_q}\ge m(Y-o(Y)),\qquad
      \rho=\sum_q \pi_q\nu_q ,
~~~

where $\pi_q$ pushes forward by multiplication by $q$. We do not assume an upper bound on $Z$.

### The sum of the pushed densities

We claim $\mathcal E(\rho)\ll j Z$. Sort the $W_q$ by decreasing multiplicity to get $U_i$. By (8) there are fewer than $j$ nonconstant $U_i$. The total degree is at most $mD$ and the total log measure at most $4mQt$. Put $w=mn$. Since $W_q$ is the first powered layer of $B_q$, interleaving gives

~~~math
      E_{W_q}(2w)\le E_{B_q}(4qw)+Dqt\ll E_{B_q}+Dqt .
~~~

Indeed $4qw\le8n/t$ eventually, so (3) applies. Sort at width $2w$ with correction at most $4m^2DQt=o(mY)$ and use (10) to get

~~~math
                     \sum_i\mathcal L_{U_i}(w)\ll Z .                \tag{12}
~~~

Here $d_{U_i}\le mD=o(w)$ and the sum of the degree errors is $o(mY)$.

The density $\rho$ has mass at most $mD$ and cap at most $m(v+D)\le w$, since each pushforward averages the preimage densities. The identity $\sum_{a=0}^{q-1}V((x+a)/q)=V(x)$ and (10) give

~~~math
                  V*\rho\le\sum_i V*\mu_{U_i}+\sum_q q\delta_q .
~~~

In fact pushing each Poisson measure forward raises its root to the $`q`$th power, and sorting preserves the product of the polynomials. Integrate against $\rho$, applying (11) at $w$ and Cauchy–Schwarz over the fewer than $j$ nonconstant layers. By (12),

~~~math
        \mathcal E(\rho)\ll
               \sqrt{jZ\mathcal E(\rho)}+Z+mDQ Z/n .
~~~

Since $mDQ/n\ll mQt/L=o(1)$, this proves the claim.

### Testing the common layer

By substitution and (11) at width $n$ for $J$, using $d_J\le mD=o(n)$,

~~~math
 \begin{aligned}
       \sum_q\mathcal B(\nu_q,\mu_{A_q})
          &=\mathcal B(\rho,\mu_J)
          \\ &\ge -O\left(\sqrt{j Z(E_J+d_J)}
                         +\frac{mD}{n}(E_J+d_J)\right)
           \ge -o(Z).
 \end{aligned}                                                       \tag{13}
~~~

The last bound uses (7) and $mY\ll Z$. Since $A_q/R_q$ is coprime to $B_q$, the [folded resultant estimate](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) gives

~~~math
 \begin{aligned}
  \mathcal B(\nu_q,\mu_{A_q/R_q})
      &\le d_{B_q}H_{A_q/R_q}+d_{A_q/R_q}(H_{B_q}+\delta_q)
      \\ &\le 4mQDt+4mQD(t+\delta_q).
 \end{aligned}
~~~

Indeed substitution preserves $H_J\le4mQt$ and $d_{A_q}=q d_J\le4mQD$. The upper bounds sum to $O(m^2QDt+mQD Z/n)=o(Z)$. Subtracting from (13) shows

~~~math
                  \sum_q\mathcal B(\nu_q,\mu_{R_q})\ge-o(Z).           \tag{14}
~~~

Test (10) for $F_q$ at $n$ with the sum of $\nu_q$ and the optimizer for $R_q$ at $n-v$. The caps and masses add correctly. The interaction other than the one in (14) costs at most $D\delta_q$ by the potential inequality in (10). Hence by (3),

~~~math
   E_{F_q}+D/2\ge(1-O(1/L))(E_{B_q}+E_{R_q})
                            +\mathcal B(\nu_q,\mu_{R_q})-D\delta_q .
~~~

Sum and use (6), (14) and $\sum_qD\delta_q\ll DZ/n=o(Z)$. First $Z=O(mY)$ by absorption, then (9) follows.

## Too many different powered roots

Since each $E_{B_q}\ge Y-o(Y)$, (9) gives $\sum_q E_{R_q}=o(mY)$. By (3), (6) and the assumption $LD/Y\to\lambda>0$,

~~~math
                    \sum_q d_{W_q}=\sum_q d_{B_q}
                          =mD-o(mY/L)\sim mD .
~~~

Thus by (8),

~~~math
         \deg\mathop{\mathrm{lcm}}_q W_q\ge (1-o(1))mD/j.                \tag{15}
~~~

Indeed at each root the sum of the multiplicities is at most $j$ times the maximum. Every $W_q$ divides the first powered layer $G_{q,1}$, since it comes from a divisor on which the power map is injective on distinct roots.

Take $N=\lceil Y/t\rceil\le n$. The log volume $Nh+E_G(N)$ is $O(Y)$ by (3). The [successive resultant inequality (2)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) gives

~~~math
        \min\{N/Q,\deg\mathop{\mathrm{lcm}}_q G_{q,1}\}
                     \ll\sqrt m\,(D+Y/\ln Q).
~~~

The first entry exceeds this upper bound since $N/Q\ge Y/(tQ)$ and $m,Q$ are bounded by fixed powers of $L$. The second entry exceeds it too, by (15) and

~~~math
         \frac{mD/j}{\sqrt m\,(D+Y/\ln Q)}
                   \gg_\lambda m^{1/4}\frac{\ln Q}{L}
                          \longrightarrow\infty .
~~~

Here we used $Q=L^8$, $m\asymp Q/\ln Q$ and $j\le m^{1/4}$. This contradiction proves (2).

## Binary readings and primes

For a relative near minimizer $`t=(1+o(1))t_*`$, we have $LD=o(nt)$. Otherwise along a subsequence $LD\gg nt$, whence $Y\gg nt$ by (3) and $`n(t-t_*)=o(Y)`$, contradicting (2). By the [projected cube bound (5)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) on fitting shifts of $G$, whose log covolume is $nt+o(Y)$,

~~~math
         ns(\alpha)\le nt+o(Y)+O(D\ln(en/D))=nt+o(nt).
~~~

The last equality uses monotonicity of $d\ln(en/d)$ and $D=o(nt/L)$. The [first-slope and collision comparison (2)–(3)](the-full-mask-transition-at-the-original-width.md#comparing-the-first-slope-with-the-collision-count) gives $a(\alpha)\sim t$ and $a(\alpha)\le s(\alpha)$, so both statistics are asymptotic to $`t_*`$ here. Conversely any unit satisfying $`a(\alpha)\le(1+o(1))t_*`$ has $a(\alpha)\to0$ and $t(\alpha)\sim a(\alpha)$ by the same comparison. Thus $`t(\alpha)\sim t_*`$ by global minimality. Applying these conclusions at the three minima and then at relative near minimizers proves (1) and its extension.

The [prime partition argument](the-global-minimum-and-collisions-at-small-primes.md#the-two-binary-minima) identifies $`a_*,s_*`$ with the corresponding minima at bit length $n^2$, using words of length $n$. It also gives the lower bound $`(1-o(1))t_*`$ for either normalized statistic at bit length $n$ itself for every multiplier of order at least $n$. Attainment at that latter bit length is not asserted.

The result concerns the comparison of the minima in the small-rate regime. It leaves open whether their common scale can tend to zero.
