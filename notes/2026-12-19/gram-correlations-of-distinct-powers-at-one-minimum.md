# Gram correlations of distinct powers at one minimum

The [trace inequality (14)](a-gaussian-integral-and-a-finite-ring-for-the-full-product-probability.md#which-part-of-the-spectral-bound-is-automatic) involves a loss from correlations between embeddings. We evaluate that loss up to $o(Q)$ for the Lewis metric of the selected polynomial. This identifies the remaining room in the trace inequality as a **sum over radial distances**. Across powers, the change in correlation and the change in the index of the order split the decrease of one shift determinant into two nonnegative parts.

A [second estimate](#many-powers-in-the-same-operator-bound) works on a growing list of powers with prime exponents. It charges an additional amount for roots that are close at infinity, even after the entire integral resultant has been counted. The estimate allows degree drops and does not truncate the resultants.

## Three quantities at the selected widths

Use the [irreducible selection](selecting-an-irreducible-polynomial-at-the-original-prime-width.md#the-conclusion-at-one-prime) under failure of uniform growth. Thus $n=2^j$ is the prime bit length, $S$ is the minimum log binary count there, $\rho=S/n\to0$, $T=\ln(1/\rho)$, and $Q$ is twice the log count minus the log count at double width. Fix any minimizing lift $\alpha$, with minimal polynomial $P$, degree $d$ and log measure $H$. We use

~~~math
  Q\ll S/j,\qquad H\le\rho,\qquad
  d\ll Q\rho^{1/3}/T,\qquad Q\ll d\ln n .
~~~

For a monic polynomial $D$, let $E_D(m)$ denote the log volume of the first $m$ coefficient shifts of $D$ minus $m\ln M(D)$. For a conjugate $z$ of $\alpha$ put $r_z=|\ln |z||$. Define

~~~math
 \begin{aligned}
   M_z&=\min(n,1/r_z),& U&=\tfrac12\sum_z\ln^+(M_z/d),
   \\ W&=d\ln(n/\sqrt d),& B&=\sum_z\ln^+(nr_z).
 \end{aligned}
~~~

We use $1/0=\infty$ and $\ln^+0=0$. By [the radial volume identity (4)](lifting-masks-at-the-actual-log-support.md#estimates-from-the-minimum) and the selection,

~~~math
                           E_P(n)+U=Q+o(Q).                            \tag{1}
~~~

For a positive definite matrix $J$ write $\mathcal A(J)=\ln(\prod_i J_{ii}/\det J)$. Write $P_k$ for the minimal polynomial of $\alpha^k$ and $`g_k=\tfrac12\ln|\mathop{\mathrm{disc}}P_k|`$. For each fixed $k$ preserving the degree, use the embedding matrix $`V_k=((z^k)^i)_{z,0\le i\lt n}`$ and the Lewis weights $\omega_{k,i}$ at width $n$ for $P_k$. Define

~~~math
 A_k=V_k\mathop{\mathrm{diag}}(1/\omega_{k,i})V_k^*,
 \qquad a_k=\tfrac12\mathcal A(A_k),\qquad e_k=E_{P_k}(n).
~~~

**Theorem 1.** The same $a_k$ up to $o(Q)$ results from using $`V_k V_k^*`$ instead. Uniformly on every fixed finite list of degree-preserving powers,

~~~math
 \boxed{\displaystyle
         a_k=\tfrac d2\ln d-g_k-e_k+U+o(Q),\qquad
         W-Q-g_1=a_1+B+o(Q).}                                       \tag{2}
~~~

In particular the input correlation in the trace inequality accounts for the whole discrepancy $W-Q-g_1$ up to $o(Q)$ whenever $d\ln j=o(Q)$. Indeed

~~~math
         B\le d\ln(1+2nH/d)\ll d\ln j+d\ln(1+Q/d)
~~~

by $\sum_z r_z=2H$ and $S\ll Qj(\ln j)^2$ from the selection. For example $d\ln j=o(Q)$ follows if $\rho^{1/3}\ln j=o(T)$. In general let $B_0$ be the output embedding Gram matrix at width $2n$, and $\chi$ the normalized trace in the linked inequality. Substituting (2) into that inequality gives

~~~math
         \tfrac12\big(\mathcal A(B_0^{-1})-\mathcal A(A_1)\big)_+
                      +\tfrac d2\ln(1/\chi)\le B+o(Q).                \tag{3}
~~~

### The order index and the angles between rotated row spaces

Fix $N$ such that raising to the $`N`$th power is injective on the conjugates. For example every fixed $N$ prime to six works eventually by the [first collision theorem](uniqueness-of-the-first-colliding-exponent.md#statement). For $r>1$ dividing $N$, put

~~~math
  D_r(Y)=\prod_{\mathop{\mathrm{ord}}\zeta=r}\zeta^d P(Y/\zeta),\qquad
  b_r=\tfrac12\ln\left|\prod_{\mathop{\mathrm{ord}}\zeta=r}
                       \prod_{z\ne w}(z-\zeta w)\right|.
~~~

In the product over $z,w$ the indices run over ordered pairs of conjugates. The product inside the logarithm is a nonzero rational algebraic integer by Galois invariance, so $b_r\ge0$. Let $C(D)$ be the unweighted row Gram on the first $n$ powers of the roots of $D$. Put

~~~math
          c_r=\frac14\ln
              \frac{\det C(P)\det C(D_r)}{\det C(PD_r)}\ge0.
~~~

All roots are distinct by injectivity and the number of rows is below $n$ eventually. The inequality follows by orthogonal projection, or the Schur complement. Equivalently $c_r$ is minus one half the sum of log sines of the principal angles between the two row spaces.

**Theorem 2.** Simultaneously for $k\mid N$,

~~~math
 \boxed{\begin{aligned}
       \ln[\mathbb Z[\alpha]:\mathbb Z[\alpha^k]]
                   &=g_k-g_1=\sum_{r\mid k,\ r>1} b_r,
       \\ a_k-a_1     &=\sum_{r\mid k,\ r>1} c_r+o(Q),
       \\ e_1-e_k     &=\sum_{r\mid k,\ r>1}(b_r+c_r)+o(Q).
 \end{aligned}}                                                       \tag{4}
~~~

For instance, over any fixed list of distinct primes at least five, the sum of the order indices in logarithms **plus** the increases of the half correlation costs is at most $Q-U+o(Q)$, by taking $N$ equal to their product. No bound on the discriminant of the field is needed.

To prove (4), factor the Vandermonde quotient into the factors of $z^k-w^k$ and use the discriminant-index formula. For the third line use the [positive divisor formula and its proof](additivity-at-every-power-after-a-first-collision.md#a-positive-divisor-formula) at this minimum. In the notation of the [angular scalar product (10)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#a-scalar-product-for-the-excess), it gives

~~~math
       2(e_k-e_1)=
          \sum_{r\mid k,\ r>1}\langle v_P,v_{D_r}\rangle+o(Q),
       \qquad
       \langle v_P,v_{D_r}\rangle
           =E_{PD_r}(n)-E_P(n)-E_{D_r}(n)+o(Q).
~~~

The hypotheses there hold since $Q=o(S)$, the nontorsion part is precisely $P$, and $N$ is fixed. In particular all the indicated excesses are $O_N(Q)$.

For any of the three polynomials $D$ in the second identity, writing $l=\deg D$, complementary minors give

~~~math
       \tfrac12\ln\det C(D)=
          \tfrac12\ln|\mathop{\mathrm{disc}}D|+(n-l)\ln M(D)+E_D(n-l).
                                                                         \tag{5}
~~~

Indeed the first $l$ columns in the power basis are the identity, and the change to all embedding rows has the Vandermonde determinant. Use [the remainder Gram identity (5)](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) before this change. By concavity the error in replacing $E_D(n-l)$ by $E_D(n)$ is at most $(l/n)E_D(n)=o(Q)$. The log measures are bounded and the degrees are $O_N(d)=o(Q)$. The discriminant of a product contains the squared resultant, and

~~~math
        \ln|\mathop{\mathrm{Res}}(P,D_r)|
                      =2b_r+d\ln|\Phi_r(1)|=2b_r+o(Q).
~~~

Here $\Phi_r$ is cyclotomic and the diagonal factors use the unit norm. Consequently $2c_r=-2b_r-\langle v_P,v_{D_r}\rangle+o(Q)$. This proves the third line of (4). The second follows by (2).

## The diagonal entries of the Lewis Gram matrix

We prove (2). For fixed $k$ as in Theorem 1 write $D=P_k$, temporarily use $z$ for its roots, and set

~~~math
    m_z=\min(n,1/|\ln|z||),\qquad h=\ln M(D)=kH.
~~~

We have $E_D(n)=O_k(Q)$ by [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) with width $n+d$ and the concavity of $E_P$. Moreover

~~~math
      \sum_z\ln(m_z/d)=2U+O_k(d).
~~~

Indeed powering reduces each effective length by at most a factor of $k$, and the total negative log contribution is at most $d\sum_z|\ln|z||=2dh$ when $n\ge d$. In particular $h\le1$ eventually. We will prove the estimate

~~~math
 \boxed{\displaystyle
   \sum_z\ln (A_k)_{zz}
      = 2(n-1)h+\sum_z\ln(m_z^2/d)
                 +O_k\big(d\ln(2+Q/d)\big).}                         \tag{6}
~~~

This error is $o(Q)$. For the unweighted Gram matrix the corresponding formula with $m_z$ in place of $m_z^2/d$ and error $O(d)$ is immediate by geometric summation.

### Concentration in angular intervals

We record details of the potential estimate used twice below. Contract the folded roots radially by a common factor tending to one and write $\mu$ for the sum of the resulting Poisson densities on the unit circle in turns. At any shift width $w\ge4d$ the [circle potential (3)–(7)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md#a-circle-potential) gives, with $b=w+d$, a density $0\le\nu\le b$ of mass $d$ and a nonnegative continuous function $h_0$ satisfying

~~~math
  2|\partial|h_0=\mu-\nu,\qquad
   \nu=b\ \text{on }\{h_0>0\},\qquad
  w\bar h_0+\tfrac12\mathcal E(\nu)\le E_D(w)+d/2 .                    \tag{7}
~~~

Here the Fourier multiplier of $|\partial|$ is $|l|$, $\bar h_0=\int h_0$ and $\mathcal E(\nu)=\sum_{l>0}|\widehat\nu_l|^2/l$. The excess on the right is for the smoothed symbol and tends to the stated one. The cited endpoint bound and the [gain on the open components (5)–(6)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#an-energy-gain-from-the-saturated-intervals) give

~~~math
       b^2\sum_I |I|^2\ll E_D(w)+d,\qquad
            w\bar h_0\ll (E_D(w)+d)/\ln(w/d),                         \tag{8}
~~~

where $I$ ranges over the connected components of $`\{h_0>0\}`$.

Use $w=n$. For any $1\le M\le n$ divide the circle into $\lceil M\rceil$ equal intervals $J$. Let $k_J$ count the roots with angle in $J$ and $|\ln|z||\le 2/M$. We claim

~~~math
                     \sum_J k_J^2\ll_k Q+d^2/M.                      \tag{9}
~~~

First, $\mu\le\nu$ almost everywhere on the zero set of $h_0$. Indeed $|\partial|h_0$ is the $L^2$ limit of $(h_0-P_t h_0)/t$ for the Poisson semigroup $P_t$, and these differences are nonpositive there. Also $\mu(I)\ll b|I|$ on each component. To see this test (7) by a smooth cutoff $\psi$ equal to one on $I$, supported on twice that interval, with values between zero and one. Its image under $|\partial|$ has supremum $O(1/|I|)$ by Fourier summation and is nonpositive outside the support by Poisson positivity. The [endpoint inequality (6)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md#controlling-the-intervals-where-the-density-vanishes) at one end of $I$ gives $`\int_{\mathop{\mathrm{supp}}\psi}h_0\ll b|I|^2`$. Thus $\int\psi\mu\le\int\psi\nu+2\int h_0|\partial|\psi\ll b|I|$.

Within any $J$, the zero set and the components of lengths at most $|J|$ contribute at most $C\nu(3J)$. At most two longer components meet its interior. Squaring and summing over $J$, their total squared contribution is at most $2\sum_I\mu(I)^2\ll_k Q$ by (8), since each component's pieces have nonnegative masses. Finally the Poisson kernel at time $1/M$ is $\gg M$ on distances at most $1/M$, so

~~~math
       \sum_J \nu(J)^2\ll M^{-1}\int\nu P_{1/M}\nu
                         \ll d^2/M+\mathcal E(\nu).
~~~

The last step uses $e^{-l/M}/M\ll1/l$ for $l>0$. Each root counted by $k_J$ contributes a constant mass to $3J$ for sufficiently small radial contraction, by the Poisson kernel formula. The bounded overlap of the enlarged intervals and passage to the limit prove (9).

### One separated set controls the weights

Group the roots with $|\ln|z||\le1/n$ together, taking $M=n$. For the others separate expansion from contraction, then group according to

~~~math
            1/M<|\ln|z||\le4/(3M),
         \qquad M=n(3/4)^l,\quad l=0,1,\ldots .
~~~

Boundary points have the indicated unique group. Only $M\ge1$ occurs for sufficiently small $h$. In any group of $a$ roots one can retain $u$ angles separated by at least $c/M$ with

~~~math
                  u\gg_k a^2/(Q+d^2/M).
~~~

Indeed Cauchy–Schwarz with (9) bounds the number of occupied intervals from below. Keep one root per selected interval after removing neighboring intervals greedily.

For an expanding group reverse the columns and divide each reversed row by $z^{n-1}$. This replaces the roots by reciprocals and reverses the Lewis weights. For a contracting group use the rows as given. Denote the resulting selected nodes by $y$ and the weights in the corresponding column order by $\omega_i$. For a contracting or reversed group set $\theta=3/4$. Then

~~~math
          \sum_y\left|\sum_i t_i y^i\right|^2
                       \ll M\sum_i |t_i|^2 e^{-2\theta i/M}.         \tag{10}
~~~

In fact disks of sufficiently small radius $c'/M$ around the nodes are disjoint and lie in an annulus of width $O(1/M)$ with outer radius at most $e^{-\theta/M}$. Integrate the squared absolute polynomial over these disks using the mean-value inequality, then bound the annulus integral by Parseval on concentric circles. For the group of length $n$ near the circle use $\theta=0$, allowing outer radius $e^{2/n}$ and absorbing $e^{4i/n}$ into a constant.

Let $b_0=\min_i \omega_i e^{2\theta i/M}$. For a specified column $j$ use any vector of coefficients $t$ reproducing that column on **all** rows. By (10),

~~~math
           u e^{-8j/(3M)}\ll (M/b_0)\sum_i\omega_i |t_i|^2
~~~

in the contracting case, and the left side can be replaced by $u$ up to an absolute factor in the near-circle group. The minimum of the sum on the right is $\omega_j^2$ by the [Lewis quotient formula](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word), since the embedding rows are an invertible change of basis. At the minimizing index for $b_0$ this implies $b_0\gg u/M$, using $4\theta\ge 8/3$ in the contracting case. Therefore each root in this entire group satisfies

~~~math
     c\, m_z^2/d
       \le \frac{(A_k)_{zz}}{\max(1,|z|)^{2(n-1)}}
       \le C\,m_z^2/u .
~~~

For the upper estimate sum the geometric series using $\omega_i\gg(u/M)e^{-2\theta i/M}$ and $2\theta<2$ in the contracting case. The lower estimate follows from Cauchy–Schwarz and $\sum_i\omega_i=d$.

The total logarithmic loss is at most $O(d)+\sum a\ln(d/u)$ over the groups. The bound on $u$ shows that this is at most

~~~math
        O_k\left(d\ln(2+Q/d)+\sum a\ln(d/a)
                                 +\sum a\ln^+(d/M)\right).
~~~

The final sum is $O(d)$ by the unit norm as above. The mean of $|\ln(M/d)|$ over the roots is $O(1+Q/d)$ by the radial sum and (1). Comparing the group masses $a/d$ by relative entropy with weights proportional to $\exp(-|\ln(M/d)|/(1+Q/d))$ gives $\sum a\ln(d/a)\ll d\ln(2+Q/d)$, since the scales form geometric lists. This proves (6).

### Finishing the correlation formula

By (5) the unweighted Gram has log determinant $2g_k+2(n-d)h+2e_k+o(Q)$. For the weighted Gram use the [Lewis comparison of volumes (5)](all-ideals-at-a-single-slow-binary-word.md#volume-after-identifying-native-readings) and the [projected cube bound (23)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width). In power coordinates the log volume of the remainder zonotope equals

~~~math
                (n-d)h+E_D(n-d)+U+o(Q).
~~~

Indeed the shift covolume is the Jacobian on the orthogonal complement of the fitting shifts, the projected radial term differs from $U$ by $O_k(d)$, and the error $O_k(d(1+\ln(1+Q/d)))$ is $o(Q)$. Hence the weighted log determinant exceeds the unweighted one by $2U+o(Q)$. The sum of the diagonal logs likewise increases by $2U+o(Q)$ by (6). Subtracting gives the first formula of (2), since $dh=o(Q)$. The second follows from (1) and $\sum_z\ln^+(nr_z)=d\ln(n/d)-2U+O(d)$ for the original roots.

## Many powers in the same operator bound

We give a complementary result with a growing number of exponents. Write

~~~math
    Y=\rho^{-2/3}T,\qquad
    m=\lceil d\rho^{-2/3}/T\rceil,\qquad
    \mathcal I=\{1\}\cup\{p\in[Y,4Y]:p\text{ prime}\}.
~~~

For two roots $z,u$ of **different** polynomials $P_i,P_l$ with $i,l\in\mathcal I$, let $x_z$ be $z$ for $|z|\le1$ and $1/\bar z$ otherwise, and likewise for $x_u$. Put

~~~math
 \begin{aligned}
     \delta(z,u)&=\frac{|z-u|}{\max(1,|z|)\max(1,|u|)},
     \\ D_m(z,u)&=\ln\frac{\max\{|1-\bar x_z x_u|,\,c/m\}}
                              {\delta(z,u)} .
 \end{aligned}
~~~

Use a sufficiently small absolute $c>0$. The same definitions apply to any two distinct nonzero algebraic numbers $z,u$. The ratio is at least one by the folded distance inequality and has positive denominator since the absolute logarithmic heights of the roots at different powers are different. Let $M$ be the symmetric matrix with diagonal zero and off-diagonal entries

~~~math
     M_{il}=\ln|\mathop{\mathrm{Res}}(P_i,P_l)|
                    +\sum_{P_i(z)=P_l(u)=0}D_m(z,u).
~~~

**Theorem 3.** Uniformly at the selected widths, including when some degrees decrease,

~~~math
                    \boxed{\|M\|_{2\to2}\ll Q.}                       \tag{11}
~~~

For example, if a fixed positive proportion of the pairs of distinct primes in this interval have $M_{il}\gg d$, then $Q\gg d\rho^{-2/3}$ by the constant unit vector. Since $Q\ll d\ln n$, this would give $\rho\gg(\ln n)^{-3/2}$ at those widths. No such density assumption is used to prove (11). The second term in $M_{il}$ includes every close pair at scale $1/m$, regardless of how small the nonzero resultant is.

### Splitting one optimizing density between individual roots

Apply (7) at width $w=m$ to a polynomial of degree $d'\le d$, using $b=m+d'$ in the cap. Work first with the smoothed densities. Write $\mu=\sum_z\mu_z$ as a sum of mass-one Poisson densities. For any $\epsilon>0$ there are nonnegative functions $h_z$ and nonnegative densities $\nu_z$ of mass one such that

~~~math
    \sum_z h_z=h_0+\epsilon,\qquad
    \sum_z\nu_z=\nu,\qquad
                     \mu_z-\nu_z=2|\partial|h_z.                     \tag{12}
~~~

To see this put $V=\nu/(h_0+\epsilon)$ and take $`a>\|V\|_\infty`$. For each $z$ solve

~~~math
      h_z=(2|\partial|+a)^{-1}(\mu_z+(a-V)h_z).
~~~

The inverse on the right is $`\int_0^\infty e^{-at}P_{2t}\,dt`$ by its Fourier multipliers. It preserves nonnegativity and sends $V$ to a function bounded below by a strictly positive constant, by integration over $1\le t\le2$ since $V$ has positive integral. The iteration therefore contracts in supremum norm, as the linear part is positive and sends one to $1-(2|\partial|+a)^{-1}V$. Iterating from zero gives $h_z\ge0$. Their sum is $h_0+\epsilon$ by (7) and uniqueness. Now take $\nu_z=Vh_z$. The equation and the zero Fourier coefficient give (12) and the mass claim. All the functions $h_z$ have one square-integrable derivative by the equation.

Write $\langle f,g\rangle$ for the real energy pairing with squared norm $\mathcal E$, or equivalently integration of one density against the potential of the other with kernel $-\ln|1-e^{2\pi it}|$. For $z,u$ in different polynomials use (12) separately in the two polynomials. The potential of $\mu_z-\nu_z$ is $h_z-\bar h_z$. Therefore

~~~math
       \langle\nu_z,\nu_u\rangle
           \le \langle\mu_z,\mu_u\rangle+\bar h_z+\bar h_u.
~~~

Indeed replace $\nu_z$ first, then $\nu_u$, using nonnegativity and the unit masses. If the radial smoothing factor is $s<1$, the first term on the right equals $-\ln|1-s^2\bar x_z x_u|$. Independently, $\langle\nu_z,\nu_u\rangle\le\ln m+O(1)$ since the densities have mass one and are bounded by $2m$. For this bound subtract $\ln m$ from the kernel and integrate the positive part against one density. The resulting integral is $O(1)$ by the logarithmic singularity on a region of length $O(1/m)$. Combining the two bounds gives

~~~math
       \langle\nu_z,\nu_u\rangle
         \le -\ln\max\{|1-s^2\bar x_z x_u|,c/m\}
                                  +\bar h_z+\bar h_u.                 \tag{13}
~~~

### Summing the charges

For $i\in\mathcal I$ write $\nu_i,h_i$ for the full optimizing density and potential in (7), $d_i=\deg P_i$ and $H_i=\ln M(P_i)\le iH$. All the unsmoothed excesses $E_{P_i}(m)$ are $O(Q)$. Indeed $P_i$ is the first powered layer in the [interleaving estimate (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials). Take width $m+d$, so

~~~math
     E_{P_i}(m)\le E_P(i(m+d))+dH_i .
~~~

Here $i(m+d)\ll d\rho^{-4/3}\ll Q/(\rho T)=o(n)$ and $H_i\ll\rho^{1/3}T$. Use (1) and monotonicity. Thus for smoothing sufficiently close to one, (7)–(8) give

~~~math
        \|\nu_i\|^2\ll Q,\qquad
                   \bar h_i\ll Q/(mT)
~~~

in energy norm, since $\ln(m/d)\asymp T$. The smoothing may be chosen for all entries of this finite matrix together.

Take $\epsilon$ to zero in the sum of (13) over all root pairs. Then as $s\uparrow1$ the sum of the log maxima tends to

~~~math
              M_{il}-d_i H_l-d_l H_i
~~~

by the root product formula. In particular, with errors vanishing at fixed $n$ as $s\uparrow1$,

~~~math
     M_{il}\le -\langle\nu_i,\nu_l\rangle
                   +O\big(d(Y\rho+Q/(mT))\big)+o_{s\uparrow1}(1).
~~~

For a nonnegative unit vector $t$, the contribution of the negative off-diagonal pairings to $t^{\mathsf T} M t$ is bounded by $`\sum_i t_i^2\|\nu_i\|^2\ll Q`$, after subtracting the nonnegative squared norm of the sum. All the other errors after removing smoothing are at most a constant times

~~~math
       |\mathcal I|d\left(Y\rho+\frac Q{mT}\right)
                       \ll d\rho^{-1/3}T+Q\ll Q.
~~~

We used $|\mathcal I|\asymp\rho^{-2/3}$ by the [elementary prime estimate](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). Since $M$ has nonnegative entries, taking componentwise absolute values bounds the absolute quadratic form of every real vector. This proves (11).

## The inverse Gram matrix and all subsets of embeddings

The splitting in (12) also gives a lower estimate for the **inverse** correlation cost in (3). Here we use just the original polynomial $P$. At either width $N=n,2n$ let $A$ be the embedding Gram in the Lewis metric and $C$ the unweighted embedding Gram. For any subset $J$ of the conjugates use square brackets for the principal submatrix. Put

~~~math
             \Delta=d\ln(2+Q/d)+Q/\ln(n/d)=o(Q).
~~~

**Theorem 4.** There are symmetric nonnegative numbers $\gamma_{zu}$ for distinct conjugates with $\gamma_{zu}\ge D_N(z,u)$ from Theorem 3, simultaneously satisfying

~~~math
 \boxed{\begin{aligned}
    \mathcal A(C[J])&=\sum_{z\ne u\in J}\gamma_{zu}+O(\Delta),
    \\ \mathcal A(A[J])&\le\sum_{z\ne u\in J}\gamma_{zu}+O(\Delta).
 \end{aligned}}                                                       \tag{14}
~~~

The sums are ordered, and equality up to $O(\Delta)$ holds in both lines for the full list. Further,

~~~math
 \boxed{\displaystyle
      \mathcal A(A^{-1})\ge\mathcal A(A)
                    -O\left(\sqrt{\Delta(\Delta+\mathcal A(A))}\right).} \tag{15}
~~~

The same holds for $C$. For example, if $B=o(Q)$ and $\mathcal A(A_1)=O(Q)$, then the two correlation costs in (3) agree up to $o(Q)$. Indeed $\mathcal A(B_0)=\mathcal A(A_1)+o(Q)$ by the proof of (2) at both widths, using the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) for $E_P$. Apply (15) at $2n$ and then (3).

### A common potential for every subset

Use (7) and (12) for $P$ with shift width $N-d$ and cap $N$. We have $E_P(N-d)=O(Q)$ by (1) and concavity. For $l=|J|$, write $P_J(Y)=\prod_{z\in J}(Y-z)$ and $\nu_J,h_J,\mu_J$ for the sums of the corresponding pieces in (12). The empty subset is immediate. For every nonempty $J$, at the same cap $N$,

~~~math
       2E_{P_J}(N-l)=\|\nu_J\|^2+O(\Delta) .                          \tag{16}
~~~

Here and below the identities involving smoothed data are taken as the smoothing factor tends to one and $\epsilon$ to zero. To verify (16), use the [variational formula preceding (7)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) for the subset with $N-l$ shifts. Its test densities $v$ have mass $l$ and lie between zero and $N$. The objective is

~~~math
       \tfrac12\|\nu_J\|^2-\tfrac12\|v-\nu_J\|^2
                             +\int v(h_J-\bar h_J).
~~~

The last term is bounded in absolute value by $2N(\bar h_0+\epsilon)$, and $\nu_J$ itself is admissible since $0\le\nu_J\le\nu$. Use (8) and the error at most $l/2$ in that formula. The determinant of the smoothed symbol converges to the required shift determinant even when $J$ is not invariant under conjugation.

Write $m_z=\min(N,1/r_z)$. We also have

~~~math
           \sum_z\left|\|\nu_z\|^2-\ln m_z\right|\ll\Delta .           \tag{17}
~~~

For the upper estimate use (13) for a single piece paired with itself. The cap and the log kernel give $`\|\nu_z\|^2\le \ln m_z+O(1)+2\bar h_z`$. For the lower one use $|\widehat\mu_z(t)-\widehat\nu_z(t)|\le2t\bar h_z$ from (12). Both Fourier coefficients have modulus at most one. Keeping frequencies $1\le t\le m_z$ in the energy gives

~~~math
       \|\nu_z\|^2\ge \sum_{1\le t\le m_z}\frac{s^{2t} e^{-2tr_z}}t
                                   -4m_z\bar h_z
                  \ge \ln m_z-O(1)-4N\bar h_z
~~~

in the limit, since $m_z r_z\le1$. Sum and use (8).

For each ordered pair of different roots take a common subsequential limit at fixed $N$ of

~~~math
        \gamma_{zu}^{(s,\epsilon)}
               =-\ln\delta(z,u)-\langle\nu_z,\nu_u\rangle
                                  +\bar h_z+\bar h_u .
~~~

Such limits exist since the energies are bounded at fixed $N$, and they satisfy $\gamma_{zu}\ge D_N(z,u)$ by (13). Formula (5) applies to $P_J$ with $N$ columns, using the absolute square of the complex Vandermonde. In detail the row Gram determinant in the remainder basis is the squared volume of the coefficient shifts by complementary minors, valid also over the complex numbers. On factoring the radial terms out of the Vandermonde, (16) gives

~~~math
     \ln\det C[J]= 2(N-1)\ln M(P_J)
                 +\sum_{z\ne u\in J}\ln\delta(z,u)+\|\nu_J\|^2
                 +O(\Delta).
~~~

The diagonal log sum is $2(N-1)\ln M(P_J)+\sum_{z\in J}\ln m_z+O(d)$. Subtract and use (17) and $d(\bar h_0+\epsilon)=O(\Delta)$ in the limit. This proves the first line of (14).

### Principal minors in the Lewis metric

Let $V_J$ be the $l$ by $N$ evaluation matrix on the subset and put $U_J=C[J]^{-1/2}V_J$, which has orthonormal rows. For column sets $I$ of size $l$, Cauchy–Schwarz and Cauchy–Binet give

~~~math
  \left(\sum_I|\det (U_J)_I|\right)^2
       \le \frac{\det A[J]}{\det C[J]}\sum_I\prod_{i\in I}\omega_i
       \le e^d\frac{\det A[J]}{\det C[J]} .
~~~

Here the full list of Lewis weights sums to $d$. We use the [projection estimate (10)–(11)](one-early-relation-and-the-entire-determinant-increase-at-all-later-widths.md#extending-the-projection-estimate) in its maximal-minor form,

~~~math
         2\ln\sum_I|\det (U_J)_I|
                          \ge \sum_{z\in J}\ln^+(m_z/l)-O(l).
~~~

For clarity the argument works directly for complex columns. Use the squared absolute minors as probabilities, with marginals $p_i$ the diagonal entries of $`U_J^*U_J`$. Jensen and Hadamard bound the left side below by $\sum_i p_i\ln(1/p_i)$. For $t\ge0$ restrict the row space to the $k_t$ nodes with $m_z\ge le^t$. Its projection has trace $k_t$ and diagonal dominated by $p_i$. At most $le^t$ indices have $p_i>e^{-t}$. Summing the cited diagonal bound (11) on those indices, using the largest terms near the ends, gives

~~~math
   \sum_{p_i\le e^{-t}}p_i
       \ge k_t-O\left(k_t\sqrt{le^t/N}
                      +le^t\sum_{z\in J,\ m_z\ge le^t} r_z\right).
~~~

Integrate over $t\ge0$. The errors integrate to $O(l)$ because $k_t=0$ past $\ln(N/l)$ and each $r_z m_z\le1$. This proves the required minor estimate without any real-subspace assumption.

Consequently $\ln\det A[J]-\ln\det C[J]\ge\sum_{z\in J}\ln(m_z/d)-O(d)$. By the individual diagonal bounds in the proof of (6), the diagonal log sum increases by $\sum_{z\in J}\ln(m_z/d)+O(\Delta)$, since even the sum of the absolute individual errors is $O(\Delta)$. This proves the second line of (14). For the full list the log determinant increase is $\sum_z\ln(m_z/d)+O(\Delta)$ by the projected volume bound used after (10), keeping $E_P(N-d)$ unchanged in both determinants. This gives the stated equality for the full list.

### Deleting one row

For $H=A$ or $C$ let $f(J)=\mathcal A(H[J])$. The increase on inserting a row is the log ratio of the squared row length to its squared distance from the span of the previous rows in a Gram representation. It is nondecreasing as the previous set grows. Thus for a random subset $J$ retaining each row independently with probability $p$, writing $F$ for the full set, we have

~~~math
     f(F)-\mathbb E f(J)
         \le (1-p)\sum_{z\in F}\big(f(F)-f(F\setminus\{z\})\big)
         =(1-p)\big(\mathcal A(H)+\mathcal A(H^{-1})\big).
~~~

The identity follows by writing each difference as $\ln(H_{zz}(H^{-1})_{zz})$ using the cofactor formula. By (14), $\mathbb E f(J)\le p^2 f(F)+O(\Delta)$. Comparing gives $`\mathcal A(H^{-1})\ge p\,\mathcal A(H)-O(\Delta/(1-p))`$. Take $1-p=\sqrt{\Delta/(\Delta+\mathcal A(H))}$ to obtain (15).

These comparisons constrain both metrics and the rotated conjugates at a single minimizing word. They leave open the needed lower bound on the average arithmetic or geometric interaction of different powers in (11), and therefore the uniform positive rate.
