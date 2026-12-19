# A radial cut for all singular values of a long shift

The [total expansion estimate (8)](reducing-the-common-signed-sums-at-the-size-of-the-excess.md#a-spectral-consequence) compares the positive logarithms of singular values and eigenvalue moduli at the unit circle. We now move the cutoff. The comparison is in the unweighted Gram metric. A disk and an annulus enter on opposite sides of the moving circle. This gives [a mixed sumset formula](reading-the-contracting-radii-with-four-digits.md) in the prime field.

## The estimate

Use the [near-minima at the original primes](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform exponential growth. Let $P$ be the minimal polynomial of the selected unit $\beta$ lifting the near-minimum, $d$ its degree and $H=\ln M(P)$. At that multiplier of bit length $n=2^j$ write $S$ for the natural log of the binary count and $Q$ for twice that log count minus the log count at twice the width. Put $\rho=S/n$, $T=\ln(1/\rho)$. We will use

~~~math
    H\sim\rho\to0,\qquad Q\ll S/j,\qquad d\ll Q\rho^{1/3}/T,
            \qquad E_P(2n)\ll Q .                                   \tag{1}
~~~

Here $E_P(w)$ is the log volume of the first $w$ coefficient shifts minus $wH$. The bounds follow from the selection and the [single-power excess bound](a-uniform-divisor-law-for-growing-lists-of-powers.md#the-extra-factors-at-the-joint-reading). In what follows the only arithmetic input is (1).

Index rows by the roots $z$ of $P$. Let

~~~math
 V=(z^i)_{z,\,0\le i\lt n},\qquad C=VV^*,\qquad
             Z=\mathop{\mathrm{diag}}(z),\qquad U=C^{-1/2} Z C^{1/2}.
~~~

Write $s_i(k)$ for the singular values of $U^k$. For $t\ge0$ put

~~~math
 \begin{aligned}
     F_k(t)&=\tfrac12\ln\det(I+e^{2t}U^k(U^k)^*)
                  =\tfrac12\sum_i\ln(1+e^{2t}s_i(k)^2),
     \\ L_k(t)&=\sum_z(t+k\ln|z|)_+,\qquad D_k(t)=F_k(t)-L_k(t).
 \end{aligned}
~~~

**Theorem.** For $1\le k\le n$, $t>0$, $dt/k\le\sqrt\rho$ and $0<\epsilon\le1/2$,

~~~math
 \boxed{\begin{aligned}
       &D_k(t)\ge0,\qquad
       \frac1{\epsilon t}\int_{(1-\epsilon)t}^t D_k(v)\,dv
                    \ll \frac QT\ln(2/\epsilon),
       \\ &D_k(t)\ll \frac QT\ln(2+dtT/Q).
 \end{aligned}}                                                      \tag{2}
~~~

At $t=0$ the pointwise bound still holds. The same bounds hold if $F_k(t)$ is replaced by $\sum_i(t+\ln s_i(k))_+$. Indeed the change is at most $d(\ln 2)/2$ and the latter sum dominates $L_k(t)$ by applying the spectral radius bound to each exterior power of $e^t U^k$, including the zeroth.

The second line follows from the first since both functions have increments between zero and $d$ times the change in $t$. Take $\epsilon=\min(1/2,Q/(dtT))$ and use continuity at zero. We prove the average bound.

## One estimate for pairs at different radial scales

Write $r_z=|\ln|z||$, $\theta_z=\arg z/(2\pi)$ in turns and $\ell_{zu}$ for circular distance. Use the circle pairing $\langle\ ,\ \rangle$ with kernel $V_0(x)=-\ln|1-e^{2\pi i x}|$ and energy norm $`\|\cdot\|`$. Write $\mathcal P_a$ for Poisson smoothing with multiplier $e^{-a|l|}$ at frequency $l$.

We recall the [splitting of the optimizing density (12)](gram-correlations-of-distinct-powers-at-one-minimum.md#splitting-one-optimizing-density-between-individual-roots) at cap $n$, thus with $n-d$ shifts. Smooth the folded measure by an extra radial parameter $\eta>0$, so $\mu_z=\mathcal P_{r_z+\eta}\delta_{\theta_z}$. For sufficiently small $\eta$, there are unit mass densities $\nu_z\ge0$ and nonnegative functions $h_z$ such that

~~~math
 \begin{aligned}
   \mu_z-\nu_z&=2|\partial|h_z,\qquad
      V_0*(\mu_z-\nu_z)=h_z-\bar h_z,\quad \bar h_z=\int h_z,
   \\ \nu=\sum_z\nu_z&\le n,\qquad \|\nu\|^2\ll Q,\qquad
     \sum_z h_z=h+\xi,\qquad n\int(h+\xi)\ll Q/T .
 \end{aligned}                                                       \tag{3}
~~~

Here $|\partial|$ has multiplier $|l|$, $h$ is the nonnegative potential in the [cap formula (7)](gram-correlations-of-distinct-powers-at-one-minimum.md#concentration-in-angular-intervals) and $\xi>0$ is arbitrarily small. The bounds follow from (1), $\ln(n/d)\gg T$ and [the energy gain (5)–(6)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#an-energy-gain-from-the-saturated-intervals). In particular, with $I$ running over the open components of $`\{h>0\}`$ and $l_I=|I|$,

~~~math
                 n^2\sum_I l_I^2\ll Q/T.                              \tag{4}
~~~

Put $\alpha=t/k$. We claim

~~~math
   \boxed{\displaystyle
     \sum_{z,u} W_{zu}\ll Q/T,\qquad
       W_{zu}=\frac{(r_z+r_u+\alpha)^2}
                    {(r_z+r_u+\alpha)^2+\ell_{zu}^2}.}               \tag{5}
~~~

Set $b_z=r_z+\eta+\bar h_z+\alpha+1/n$. Then $\sum b_z\ll\sqrt\rho$ for sufficiently small smoothing, since $\sum r_z=2H$. Every $\nu_z$ puts at least a fixed positive mass within $C_0 b_z$ of its center. Indeed for $a=C_0 b_z$, the test $a\mathcal P_a\delta_{\theta_z}$ has bounded supremum and integral against $\mu_z$ bounded below by an absolute constant. By (3) the change on replacing $\mu_z$ by $\nu_z$ is $O(\bar h_z/a)$, by summing $a|l|e^{-a|l|}$. Take $C_0$ large. The test is arbitrarily small outside a sufficiently large constant multiple of this radius by the Poisson kernel formula. Enlarge $C_0$ accordingly.

Now smooth each $\nu_z$ separately at time $R b_z$, $R=\rho^{-1/4}$. Subtract the squared energy of the resulting sum from that of $\nu$. For a pair the difference kernel with $a=R(b_z+b_u)$ is

~~~math
 V_0(x)-\mathcal P_a V_0(x)
     =\tfrac12\ln\left(1+\frac{\sinh^2(a/2)}{\sin^2(\pi x)}\right)-a/2 .
~~~

The negative constants sum to $O(dR\sum b_z)=O(d)$. On the two indicated neighborhoods the log term is at least a constant times

~~~math
       \ln\left(1+c R^2
            \frac{(b_z+b_u)^2}{(b_z+b_u)^2+\ell_{zu}^2}\right)
                             \gg T W_{zu}
~~~

by concavity in the fraction. Nonnegativity of the new squared energy proves (5). This charges all the radial scales together.

## Keeping the very thin clusters in one block

For a set $J$ of roots write $C_J(w)$ for their row Gram at width $w$, with $C_J=C_J(n)$, and let $\mu_J,\nu_J,h_J$ be sums of the corresponding pieces. Write $C_J(\infty)$ when all the roots in $J$ contract. The [subset identity (16) and complementary minors](gram-correlations-of-distinct-powers-at-one-minimum.md#a-common-potential-for-every-subset) give, simultaneously for all $J$,

~~~math
     \ln\det C_J(w)
        =2(w-1)\sum_{z\in J}\ln^+|z|
         +\sum_{\substack{z,u\in J\\ z\ne u}}\ln\delta(z,u)
         +\|\nu_J\|^2+O(Q/T),\qquad
          \delta(z,u)=\frac{|z-u|}{\max(1,|z|)\max(1,|u|)} .          \tag{6}
~~~

This holds for $n\le w\le 2n$ with the **same** pieces. Indeed at cap $w$ test the variational objective for the subset by $\nu_J$ and complete the square for the upper bound. The error from $h_J-\bar h_J$ is $O(n\int(h+\xi))$ in either direction. The determinant comparison costs at most $O(d)$ and the smoothing error tends to zero with $\eta$ at fixed $n$. We always take $\eta$ small enough for every subset, then pass to the limit.

For $z$ strictly inside the disk define

~~~math
        c_z=\sup_I\frac{l_I}{r_z+\mathop{\mathrm{dist}}(\theta_z,I)},
~~~

taking zero for the empty supremum. Choose $b$ uniformly in $[1,2]$. Call a contracting root regular if $c_z\le b$. Denote the other contracting roots by $J_0$. Uniformly,

~~~math
        n\sum_{z\in J_0}r_z\ll Q/T,\qquad
            \int (h+\xi)\sum_{z\ {\rm regular}}\mu_z\ll Q/T .        \tag{7}
~~~

To prove (7), the full $\mu=\sum\mu_z$ satisfies $\mu(5I)\ll n l_I$. Indeed use the [component estimate preceding (9)](gram-correlations-of-distinct-powers-at-one-minimum.md#concentration-in-angular-intervals) with a smooth cutoff equal to one on $5I$ and supported on $10I$. The [endpoint estimate (6)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md#controlling-the-intervals-where-the-density-vanishes) bounds the integral of $h$ there by $O(nl_I^2)$. A root in $J_0$ has $`r_z+\mathop{\mathrm{dist}}(\theta_z,I)<l_I`$ for some $I$, so it contributes a fixed positive mass to $5I$ for $\eta<\min_{r_z>0}r_z$. Use (4) to get the first inequality of (7). For regular roots the same sum of radius and distance is at least $l_I/2$ on every component. Each such Poisson density varies by at most a constant factor across $I$. Their sum there is $O(n)$ by the mass estimate. Use $h=0$ off the components and (3) to conclude.

Whenever $J$ consists of regular roots, for any set $J'$ including $J$ itself,

~~~math
                 \langle\nu_J,\nu_{J'}\rangle
                       =\langle\mu_J,\mu_{J'}\rangle+O(Q/T).          \tag{8}
~~~

First replace $\nu_J$ using the cap on $\nu_{J'}$, then replace $\nu_{J'}$ using (7). The subtracted means cost at most $O(d\int(h+\xi))$. Put $x_z=z$ for $|z|\le1$, $x_z=1/\bar z$ otherwise. In (8) the pairing on the right tends to the sum of $-\ln|1-x_z\bar x_u|$. In particular, for regular $J$, (6) and the Cauchy determinant give

~~~math
              \ln\det C_J(\infty)=\ln\det C_J+O(Q/T).                 \tag{9}
~~~

Indeed the infinite Gram has entries $(1-z\bar u)^{-1}$, with determinant $\prod_{z<u}|z-u|^2/\prod_{z,u}|1-z\bar u|$ for any fixed ordering of the roots. This identity follows by clearing denominators and factoring both alternating Vandermonde products, with constant one by taking residues.

### Two independent cuts

Choose $v$ uniformly on $[(1-\epsilon)t,t]$, independently of $b$, and put $\sigma=v/k$. Split the roots into three blocks. The first contains $J_0$ and all roots of modulus at least one. The other two consist of the regular roots with $r_z>\sigma$ and $r_z<\sigma$ respectively. Ignore ties of probability zero. For the resulting partition we have

~~~math
           \mathbb E\left[\sum_J\ln\det C_J-\ln\det C\right]
                              \ll (Q/T)\ln(2/\epsilon).               \tag{10}
~~~

In fact (6) and (8) express the bracket up to $O(Q/T)$ as the sum over ordered pairs in different blocks of

~~~math
                      \ln\frac{|1-x_z\bar x_u|}{\delta(z,u)} .
~~~

Every such pair contains a regular root. The summand vanishes if the other root has modulus at least one. For two contracting roots put $r=\max(r_z,r_u)$ and $l=|r_z-r_u|+\ell_{zu}$. Their summand is

~~~math
  \tfrac12\ln\left(1+
         \frac{(1-|z|^2)(1-|u|^2)}{|z-u|^2}\right)
                       \le\tfrac12\ln(1+C r^2/l^2).
~~~

For $l\ge r/4$ it is $O(W_{zu})$. Otherwise the probability the first cut distinguishes the pair is $O(l/r)$, since the denominators defining $c_z,c_u$ differ by at most $l$ and both are at least $3r/4$. Hence the two suprema differ by a relative $O(l/r)$, and to straddle $b$ one must be at most two. The second cut distinguishes them with probability at most $\min(1,C l/(\epsilon r))$, since straddling requires $\alpha\ge3r/4$. Multiplication by the log bound gives expectation $O(\ln(2/\epsilon))$ in this case, where $W_{zu}\gg1$. Sum by (5). The argument is uniform as $\eta,\xi$ decrease. The partition may depend on the smoothing since the quantity to be bounded in (2) does not.

## Bounding the determinant on each block

Set $`G=C+e^{2v}Z^k C(Z^k)^*`$. Its principal blocks are $G_J$. Since $\det G\le\prod_J\det G_J$, (10) reduces the average in (2) to upper bounds on

~~~math
        \tfrac12\ln(\det G_J/\det C_J)
                             -\sum_{z\in J}(v+k\ln|z|)_+ .           \tag{11}
~~~

In the first block $G_J\preceq2e^{2v}C_J(n+k)$ by summing the columns with multiplicities. By (6) the half log ratio is at most $|J|v+k\sum_{z\in J}\ln^+|z|+O(Q/T)$. The additional loss on $J_0$ is at most $k\sum_{z\in J_0}r_z\ll Q/T$ by (7).

For the two remaining blocks we use evaluation Grams on the disk and the annulus. The following averaging observation will be useful. For any fixed real number $b'$ and fixed constant $c>0$,

~~~math
        \mathbb E_v \ln^+\frac{c\alpha}{|\sigma-b'|}
                                       \ll_c\ln(2/\epsilon).          \tag{12}
~~~

Indeed the interval of integration has length $\epsilon\alpha$ and the integral is largest if centered on the singularity.

### The disk inside the cut

For $J$ with $r_z>\sigma$, set $w_z=e^\sigma z$. Then

~~~math
          G_J\preceq 2\,((1-w_z\bar w_u)^{-1})_{z,u\in J}.
~~~

Compare the coefficients on the nonnegative powers. In the first window their squared weights are one and in the shifted window they are $e^{2v}$, each at most $e^{2i\sigma}$ at index $i$. The sum in (11) is zero. Use (9) and compare Cauchy determinants. Put $p=r_z+r_u$, $a=2\pi(\theta_z-\theta_u)$. The excess of the log determinant of the new Cauchy matrix over that of $C_J(\infty)$ is

~~~math
       |J|(|J|-1)\sigma+
       \sum_{z,u\in J}\ln
                  \frac{|1-e^{-p+ia}|}{|1-e^{-(p-2\sigma)+ia}|}.     \tag{13}
~~~

The first term is at most $d^2\alpha=O(d)$. Use

~~~math
             |1-e^{-p+ia}|^2
                  =4e^{-p}\big(\sinh^2(p/2)+\sin^2(a/2)\big).
~~~

If $\ell_{zu}\ge p$ the log ratio is at most $C p^2/\ell_{zu}^2\ll W_{zu}$. If $\ell_{zu}<p$ then $W_{zu}\gg1$. For $p\ge4\alpha$ the ratio is bounded, and for $p<4\alpha$ its log is at most $C+\ln^+(C\alpha/|p-2\sigma|)$. These upper bounds can be averaged over all cuts, taking zero when either root is outside this block. Equations (5) and (12) give the required $O((Q/T)\ln(2/\epsilon))$.

### The annulus outside the cut

The remaining regular roots satisfy $e^{-\sigma}<|z|<1$. Write $R_0=e^{-\sigma}$. On factoring $e^v Z^k$ out of the rows on this block, and its adjoint out of the columns, the half log determinant drops by exactly $\sum_{z\in J}(v-k r_z)$, cancelling the sum in (11). The residual matrix is bounded above by twice the Gram with kernel

~~~math
    K_\sigma(z,u)=
       \sum_{i\ge0}(z\bar u)^i+\sum_{i<0}e^{2\sigma i}(z\bar u)^i .
~~~

Indeed the two windows now start at zero and $-k$, with squared weights one and $e^{-2v}$. At every negative position used by the latter, $e^{-2v}\le e^{2\sigma i}$.

We give the annular determinant bound explicitly. Use Laurent series $f(z)=\sum_i c_i z^i$ with squared norm

~~~math
                 \sum_{i\in\mathbb Z}(1+R_0^{2i})|c_i|^2 .
~~~

This is the sum of the mean square boundary values on both circles. The evaluation kernel $K'$ in this norm has coefficients $(1+R_0^{2i})^{-1}$, so $K_\sigma\preceq2K'$ by termwise comparison.

Order the points of $J$ arbitrarily. The successive Gram determinant ratios for $K'$ are the squared norms of evaluation at $z$ on functions vanishing at the preceding points $u$. Put

~~~math
          B_u(z)=\frac{z-u}{1-\bar u z},
                       \qquad u'=R_0^2/\bar u.
~~~

Divide such a function by the product of $B_u/B_{u'}$ over preceding points. The quotient is analytic in the annulus and has norm no larger. Each factor has modulus one on the outer circle and at least one on the inner circle. Indeed on $|z|=R_0$,

~~~math
       \frac{|z-u|}{|z-u'|}=\frac{|u|}{R_0},\qquad
       \frac{|1-\bar u z|}{|1-\bar u' z|}
          \le\frac{1+R_0|u|}{1+R_0|u'|}\le\frac{|u|}{R_0}.
~~~

The boundary calculation follows also by approaching the circles from within and using Parseval, since the dividing factors have no boundary zeros or poles. Thus the ratio at $z$ is at most $K_\sigma(z,z)\prod_{u\ {\rm earlier}}|B_u(z)/B_{u'}(z)|^2$. The corresponding disk ratio for $C_J(\infty)$ is exactly $(1-|z|^2)^{-1}\prod_{u\ {\rm earlier}}|B_u(z)|^2$ by the Cauchy determinant. Hence

~~~math
 \begin{aligned}
  \ln\frac{\det K_\sigma[J]}{\det C_J(\infty)}
       &\le |J|\ln 2
             +\sum_{z\in J}\ln\big((1-|z|^2)K_\sigma(z,z)\big)
             +2\sum_{u\ {\rm before}\ z} -\ln |B_{u'}(z)| .
 \end{aligned}                                                       \tag{14}
~~~

The reflected points are strictly inside the inner disk. In particular the separation of the original points no longer occurs in the denominator.

The diagonal log in (14) is bounded by $\ln(1+C r_z/(\sigma-r_z))$, by summing the two geometric series. Its expectation with the membership indicator is $O(\ln(2/\epsilon))$ by (12). For the last sum,

~~~math
        -2\ln|B_{u'}(z)|
            =\ln\left(1+
               \frac{(1-|z|^2)(1-|u'|^2)}{|z-u'|^2}\right)
            \le \ln\left(1+
               \frac{C\alpha^2}{(2\sigma-r_z-r_u)^2+\ell_{zu}^2}
                      \right) .
~~~

Here $|\ln|u'||=2\sigma-r_u$, and $0<r_z,r_u<\sigma$. For $\ell_{zu}\ge\alpha$ the right side is $O(W_{zu})$. Otherwise $W_{zu}\gg1$ and (12) bounds the expected contribution by $O(\ln(2/\epsilon))$. Using (5) and (9) proves the required estimate for (11) in this final block. Adding (10) completes (2).

The estimate controls threshold sums of the singular logarithms. It gives no absolute lower bound on $H$ by itself.
