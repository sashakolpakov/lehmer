# Ordinary constraints from all the intermediate collision orders

## One multiplier and one short length

Let $k$ be a sufficiently large integer, $N\ge1$, and let $p$ be a prime of bit length at least $kN$. Fix $x\in\mathbb F_p^\times$ of multiplicative order at least $kN$. For a binary word $f$ on positions starting at zero, write

~~~math
  J_j(f)=\sum_i\binom ij f_i x^{i-j},
  \qquad J_{\lt r}(f)=(J_0(f),\ldots,J_{r-1}(f)).
~~~

These are the first Taylor coefficients at $x$. Write $C_r(m)$ for the probability that two independent uniform length-$`m`$ words agree in $J_{<r}$. Use natural logarithms and set

~~~math
       u_r=-\ln C_r(rN),\qquad u=u_1,\qquad t=u/N .
~~~

Suppose the comparison with one fewer ordinary collision fails at this input,

~~~math
                      u_k>(k^2-1)u .                                  \tag{1}
~~~

By identical pairs, $t<k\ln 2/(k^2-1)<1/k$. The following conclusions are simultaneous at the **original prime and multiplier**. There is no exceptional set of primes.

**Theorem.** For an absolute $\eta>0$ put

~~~math
             R=\left\lfloor\min\left\{\frac k{100},
                                \frac{\eta}{t(\ln k)^2}\right\}\right\rfloor .
~~~

In particular $R\gg k/(\ln k)^2$. For every $1\le r\le R$,

~~~math
           \boxed{\displaystyle
                u_r=r^2 u+O(r^2 u/k^2).}                              \tag{2}
~~~

No divisibility of $k$ by $r$ is needed. At each such $r$ there is a monic integer polynomial $B_r$ of degree $b_r\ge1$ with unit constant coefficient, divisible by $(T-x)^r$ modulo $p$, with

~~~math
              b_r\ll r^2u/k^2,\qquad
              F_{B_r}(rN)\le r^2u+O(r^2u/k^2).                       \tag{3}
~~~

Here $F_D(n)$ is the log Euclidean volume of the coefficient vectors of all fitting shifts of $D$ in $n$ positions. Thus the lattice of order-$`r`$ relations in $rN$ positions contains a saturated lattice of codimension at most $O(r^2u/k^2)$ with the indicated volume bound. The recurrences can also be compared as integer polynomials. One monic irreducible factor vanishing at $x$ modulo $p$ divides every $B_r$. After cancelling the common factor of $B_r$ and $B_1^r$, the sum of the two remaining degrees is $O(r^2u/(k^2\ln(1/(rt))))$.

For $1\le s<r\le R$ consider the following two experiments at length $rN$.

* Require agreement of the first $s$ coefficients. The conditional probability that all $r$ coefficients agree is at most
  $\exp(-r(r-s)u+O(r^2u/k^2))$.
* On an unconditioned binary word, take **any** list of linear combinations of $J_{<r}$ which, together with $J_{<s}$, determines $J_{<r}$. The probability of agreement in the list alone is at most the same bound.

In particular every polynomial $D\in\mathbb F_p[T]$ of exact degree $r-1$, $2\le r\le R$, satisfies

~~~math
    \boxed{\displaystyle
       \left|\left\{\sum_{i\lt rN} f_i D(i)x^i:f_i\in\{0,1\}\right\}\right|
                   \ge \exp\big(ru-O(r^2u/k^2)\big).}                 \tag{4}
~~~

The inverse collision probability satisfies this lower bound too. At the short length $N$ itself the inverse collision probability for each weight $i-\tau$, $\tau\in\mathbb F_p$, is at least $\exp(u-O(u/k^2))$. The last section gives a version for more derivatives at the short length. These conclusions do not supply an absolute positive lower bound for $t$.

## Applying the signed estimate to a block of order $s$

Write $t_s=u_s/(sN)$ and $L_s=\ln(1/t_s)$. For $1\le s\le R$ we use the ordinary relation lattice in each width $j\le sN$ for the reading modulo $(T-x)^s$ over $\mathbb F_p$. This reading is additive on coefficient vectors and multiplication by $T$ is invertible.

We spell out the use of the [signed comparison, equations (3)–(7)](the-quadratic-collision-exponent-to-within-one-integer.md#two-thresholds-after-projection) here. For $t_s$ sufficiently small, its construction at width $sN$ gives two monic unit polynomials $B_s\mid A_s$ of degrees $1\le b_s\le a_s$, with $\ell_s=a_s-b_s$. Both are relations for this reading. With $\kappa=(\ln\pi)/2$, the estimates we need are

~~~math
 \begin{aligned}
        a_s L_s&\ll u_s,\qquad
        F_{A_s}(sN),F_{B_s}(sN)\ll u_s,
        \\ F_{A_s}(sN)-F_{B_s}(sN)
             &\le L_s\ell_s/4+O(a_s t_s),
        \\ F_{B_s}(sN)
             &\le u_s-(\kappa-0.001)b_s+
                 O\big(\ell_s+a_st_s+sN e^{-c/\sqrt{t_s}}\big).
 \end{aligned}                                                       \tag{5}
~~~

Indeed the lattice comparison used to find the first consecutive widths applies to lists in any abelian group. Both paddings preserve relations since the multiplier is invertible. For saturation, the ambient quotient by the relation lattice is now a subgroup of $\mathbb F_p[T]/((T-x)^s)$ and has exponent $p$. For a lattice primitive in the relations, its index in its absolute saturation is therefore a power of $p$, since the quotient injects into that ambient group. The determinants used to prove saturation are smaller than $p$. For the early minimizers their log determinants are at most $(\ln\sqrt2)sN$, and for the two final lifts they are $O(u_s)=o(sN)$ as $t_s\to0$. These bounds use $sN\le kN\le\lceil\log_2 p\rceil$. Thus saturation and the consecutive-shift argument work unchanged. The [Gaussian slice bound](a-gaussian-upper-bound-on-each-slice-of-the-collision-integral.md) keeps all projected relations and is independent of the target rank. No choice of a single irreducible factor is needed.

For preliminary uniform control, apply (5) at $s=1$. In particular $F_{B_1}(N)+b_1\ll u$. The product $B_1^s$ vanishes to order at least $s$ at $x$ modulo $p$. The [collision bound on fitting shifts](../2026-12-20/a-sharp-lattice-upper-bound-for-ordinary-binary-collision-entropy.md#any-list-in-an-abelian-group) and [power bound (5)](../2026-12-18/a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#raising-a-polynomial-and-changing-the-width) give, for all $s\ge1$,

~~~math
             u_s\le s^2\big(F_{B_1}(N)+b_1/2\big)+s b_1\ln2
                          \ll s^2 u .                                \tag{6}
~~~

Hence $t_s\ll st$ tends uniformly to zero through $R$. Choose $\eta$ sufficiently small in terms of the absolute constants in (5) and (6). Then throughout this range

~~~math
            \frac{sN e^{-c/\sqrt{t_s}}}{s^2}
                        \ll u k^{-4}.                                \tag{7}
~~~

In fact the quotient by $u$ is at most $(st)^{-1}e^{-c'/\sqrt{st}}$. It is increasing for sufficiently small $st$ and $st\le\eta/(\ln k)^2$. This controls the error even when $t$ is arbitrarily small.

## Combining different short lengths

Take a representation $k=\sum_s q_s s$ with $s\le R$, using only indices with $q_s\ge50$. Put $p_s=q_s s/k$, $i_s=\lfloor q_s/4\rfloor$ and $\theta_s=i_s/q_s\in[1/5,1/4]$. We claim that for some absolute $c_1>0$

~~~math
        \frac{u_k}{k^2}\le
           \sum_s p_s\left(\frac{u_s}{s^2}-
                     c_1\frac{b_s+L_s\ell_s}{s^2}\right)
                              +O(u k^{-4}).                           \tag{8}
~~~

Use the product

~~~math
             D=\prod_s A_s^{i_s} B_s^{q_s-i_s}.
~~~

It vanishes to order at least $k$ at $x$ modulo $p$. For each pair $(s,E)$ with $E=A_s$ or $B_s$ use weights $\omega=p_s\theta_s$ and $p_s(1-\theta_s)$ respectively. Denote the corresponding degree by $d_E$ and put $\bar d=\sum\omega d_E/s$, so $\deg D=k\bar d$. All the degree fractions $d_E/(sN)$ tend uniformly to zero by (5)–(6), as does $\bar d/N$.

We use the [density formulas (2) and separation (3)](a-saving-for-products-of-two-different-recurrences.md#comparing-the-two-optimizing-densities) at cap $sN$ for $E$, with folded root measure $\mu_E$, optimizing density $\nu_E$, and nonnegative potential correction $h_E$ of mean $\bar h_E$. Write $H_E=\ln M(E)$, and use the pairing $[\ ,\ ]$ and squared seminorm $`\|\ \|_V^2`$ there. By (5), $H_E,\bar h_E\ll t_s$. Let $v$ be the optimizer for $D$ at cap $kN$, divided by $k$. Its mass is $\bar d$ and its cap is $N$.

For clarity, testing each summand with $sv$ as in the [product calculation](a-saving-for-products-of-two-different-recurrences.md#testing-the-product) gives

~~~math
 \begin{aligned}
     \frac{F_D(kN)}{k^2}
      &\le\sum\omega\left(\frac{F_E(sN)+d_E/2}{s^2}
                  -\frac12\|v-\nu_E/s\|_V^2\right)
      \\ &\qquad +\sum\omega(d_E/s-\bar d)\frac{H_E+\bar h_E}{s}.
 \end{aligned}                                                       \tag{9}
~~~

Indeed $\mu_D/k=\sum\omega\mu_E/s$. In the density test the mass discrepancy contributes $(d_E-s\bar d)\bar h_E/s^2$, and the linear log measure term contributes the same expression with $H_E$. Since $t_s/s\ll t$, the last sum in (9) is $O(t\bar d)$. This is $o(\sum_s p_s a_s/s^2)$ uniformly by $Rt=o(1)$.

For each $s$ separately the weighted squared distances in (9) are at least

~~~math
           p_s\theta_s(1-\theta_s)
                        \|\nu_{A_s}-\nu_{B_s}\|_V^2/s^2
                 \ge p_s\theta_s(1-\theta_s)\ell_s(L_s-O(1))/s^2 .
~~~

The separation estimate applies by the first line of (5). Add $k\bar d\ln2$ to $F_D(kN)$ to bound $u_k$ by the collision bound on fitting shifts. In the resulting normalized bound the added cost per term inside $p_s/s^2$ is at most $(s/k)a_s\ln2$, with $s/k\le1/100$. The difference estimate in (5) costs at most $\theta_s L_s\ell_s/4+O(a_s t_s)$, while the squared distance saves at least $\theta_s(1-\theta_s)L_s\ell_s/2-O(\ell_s)$. Their net saving is at least $L_s\ell_s/40-O(\ell_s+a_s t_s)$. For $b_s$ the margin $\kappa-0.001-1/2-(\ln2)/100$ is positive. The last line of (5), (7), and uniform divergence of $L_s$ now give (8).

## Deducing the simultaneous bounds

Take $q_1=k$ in (8). By (1),

~~~math
                       b_1+L_1\ell_1\ll u/k^2 .
~~~

Thus $F_{B_1}(N)\le u+O(u/k^2)$ by (5), and (6) improves to $u_s/s^2\le u+O(u/k^2)$ for every $s\ge1$.

For any $2\le r\le R$ choose $q_r=\lfloor k/(2r)\rfloor$, $q_1=k-rq_r$. Both multiplicities are at least $50$ for large $k$, and $0.49\le p_r\le1/2$. Combining (1) and (8) first gives $u_r/r^2\ge u-O(u/k^2)$. Inserting the improved upper bound then gives

~~~math
                          b_r+L_r\ell_r\ll r^2u/k^2 .
~~~

This proves (2), and (5) proves (3).

## The common factor across orders

Keep the last choice of multiplicities in (9). All terms $F_E(sN)/s^2$ for $s=1,r$ are at most $u+O(u/k^2)$ by (3), (5) and $b_s+L_s\ell_s\ll s^2u/k^2$. The degree terms, the last sum in (9) and $\bar d(\ln2)/k$ are $O(u/k^2)$ by the same bounds. Consequently (1) and (9) force
$`\sum\omega\|v-\nu_E/s\|_V^2\ll u/k^2`$. Both $B_1$ and $B_r$ have weights bounded below by an absolute positive constant. Thus

~~~math
                \|\nu_{B_r}-r\nu_{B_1}\|_V^2\ll r^2u/k^2.
~~~

The optimizing density for $B_1^r$ at cap $rN$ can be taken to be $r\nu_{B_1}$ by scaling the density formula. Its potential correction is $r h_{B_1}$. Both polynomials $B_r,B_1^r$ therefore have log measure and mean potential correction $O(rt)$.

Cancel their monic gcd. Order the original polynomials as $D_1,D_2$ so the two remaining coprime factors $I_1,I_2$ have degrees $d_1\ge d_2$. Assume $d_1>0$. Take $v_0=\lceil d_1/(rt)\rceil$ shifts and use the density formula for $I_1$ at cap $v_0+d_1$, writing $\rho$ for the optimizer, $\delta$ for its mean potential correction and $\mathcal L$ for the optimized value. As in the [separation estimate](a-saving-for-products-of-two-different-recurrences.md#comparing-the-two-optimizing-densities), disjoint consecutive power bases and $H_{I_1}\ll rt$ give

~~~math
    \mathcal L\ge \tfrac12 d_1\ln(1/(rt))-O(d_1),\qquad
                   v_0\delta\le\mathcal L .
~~~

The [folded resultant inequality (4)](ordinary-binary-sums-at-the-scalar-maximum-without-a-next-degree-hypothesis.md#a-volume-estimate-with-all-the-extra-factors-present) and $`V*\rho\le V*\mu_{I_1}+\delta`$ give
$[\mu_{I_2},\rho]\le O(d_1 rt)+d_2\delta$, since the nonzero resultant has absolute value at least one. This includes $I_2=1$. On the other hand,
$\mu_{I_1}-\mu_{I_2}=\mu_{D_1}-\mu_{D_2}$. Testing the two original potentials against $\rho$ costs at most $(v_0+d_1)\bar h_{D_1}+d_1\bar h_{D_2}=O(d_1)$ from above. Hence

~~~math
 \begin{aligned}
     (1-O(rt))\mathcal L
       &\le [\mu_{I_1}-\mu_{I_2},\rho]-\tfrac12\|\rho\|_V^2+O(d_1)
       \\ &\le [\nu_{D_1}-\nu_{D_2},\rho]-\tfrac12\|\rho\|_V^2+O(d_1)
       \\ &\le \tfrac12\|\nu_{D_1}-\nu_{D_2}\|_V^2+O(d_1).
 \end{aligned}
~~~

Since $rt\le\eta/(\ln k)^2$, this proves the asserted bound on $d_1+d_2$. In particular $b_r\le r b_1+O(r^2u/(k^2\ln(1/(rt))))$.

## A single factor at the given multiplier

For any two indices $s,r\le R$ repeat the cancellation with $B_r^s,B_s^r$ at cap $rsN$. Their optimizing densities are $s\nu_{B_r},r\nu_{B_s}$, so the squared distance is $O(r^2s^2u/k^2)$ by the preceding comparison with $\nu_{B_1}$. Both mean potential corrections and log measures are $O(rs t)$. In the notation $D_1,D_2,I_1,I_2,d_1,d_2$ above,

~~~math
              d_2\le d_1\le s b_r+r b_s\ll rs(r+s)u/k^2.
~~~

If $d_1>0$, use $v_0=C d_1$ for a sufficiently large absolute integer $C$ in the density test for $I_1$. Now retain the term $`-\ln|\mathop{\mathrm{Res}}(I_1,I_2)|`$ in the folded resultant upper bound for $[\mu_{I_2},\rho]$. The test against the two original potentials costs $O(d_1 rs t)$, and $d_2\delta\le\mathcal L/C$. The same completion of squares gives

~~~math
 \begin{aligned}
     \ln|\mathop{\mathrm{Res}}(I_1,I_2)|+(1-1/C)\mathcal L
       &\le \tfrac12\|\nu_{D_1}-\nu_{D_2}\|_V^2+O(d_1 rs t)
       \\ &\ll r^2s^2 u/k^2=o(\ln p).
 \end{aligned}
~~~

Here $(r+s)t\le 2Rt=o(1)$ and $r^2s^2 u/(k^2\ln p)\ll (R/k)^3 Rt$. Thus $p$ cannot divide this nonzero resultant. In particular the two remaining factors cannot both vanish at $x$.

For each monic irreducible integer factor $P$ in the list with $P(x)=0$ modulo $p$, let $m_{P,r}$ be its multiplicity in $B_r$, using zero for absence. The vectors $(m_{P,r}/r)_P$ are totally ordered by coordinatewise comparison. Otherwise there would be a pair of indices for which after cancellation each polynomial retained a factor vanishing at $x$. The case $d_1=0$ gives identical vectors directly. Choose a least vector. It has a positive entry since the polynomial at that index vanishes at $x$. Its corresponding factor divides every $B_r$. It is nontorsion. Indeed if $P$ is cyclotomic of order $v$, then $v\ge kN$, since its order after reduction is at least $kN$. The [cyclotomic exclusion in the quadratic bound](a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#the-lattice-and-its-first-interval-of-shifts) uses a small log determinant for relations at the marked root. Here all fitting shifts of $B_1$ in width $N$ are relations at any complex root of $P$ and have log volume $O(u)=o(N)$. Their codimension is $b_1=o(N)$. Thus the [projected cube bound](../2026-12-18/the-size-of-the-binary-support-and-derivatives-at-proportional-widths.md#an-asymptotic-for-log-support) gives log binary support $o(N)$ there. For a primitive root of order $v\ge kN$ this contradicts the [finite root-of-unity estimate](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md).

## Agreement in polynomially weighted sums

Fix $1\le s<r\le R$. At the longer length $rN$, the same recurrence $B_s$ satisfies

~~~math
          F_{B_s}(rN)\le \frac{rN-b_s}{sN-b_s}F_{B_s}(sN)
                         \le rsu+O(rsu/k^2).                         \tag{10}
~~~

The first inequality uses nonincreasing log increments of the volume of consecutive shifts, by projection and shifting. For the second use (3) and $b_s/(sN)\ll st/k^2$.

For any integer random difference vector $Z$ of length $rN$ with covariance at most the identity, the Shannon entropy of $J_{<s}(Z)$ is at most $F_{B_s}(rN)+O(b_s)$. Indeed the integer remainder modulo $B_s$ determines these coefficients modulo $p$. The covariance of the remainder in the power basis is bounded by the frame matrix $W$ of the power vectors of $B_s$. It satisfies $W\succeq I$ and $\ln\det W=2F_{B_s}(rN)$ by [complementary minors](the-entropy-of-the-intermediate-sum-in-a-binary-collision.md#a-bound-at-any-cut). Add an independent uniform centered unit cube to the remainder vector. The differential entropy is the discrete entropy of that vector and is bounded by Gaussian entropy at covariance $W+I/12\preceq(13/12)W$. This proves the assertion.

Apply this first to $Z=f-g$. The probability that $J_{<s}(Z)=0$ is maximal by Cauchy–Schwarz on the reading distribution and a translate. It is at least $\exp(-rsu-O(rsu/k^2))$ by (10) and the entropy bound. Dividing $C_r(rN)$ by this lower bound proves the conditional assertion.

Now let $Y$ be the list of linear combinations in the unconditioned experiment. For $Z=f-g$ conditioned on $Y(f)=Y(g)$, the [conditional covariance estimate (3)](the-entropy-of-the-intermediate-sum-in-a-binary-collision.md#conditioning-the-two-words) gives $`\mathop{\mathrm{Cov}}(Z)\preceq I`$. Also $J_{<s}(Z)$ still has its largest mass at zero. Indeed after conditioning further on each common value of $Y$, this is the difference of two independent copies of the same distribution. The mixture preserves the inequality. Hence

~~~math
  C_r(rN)\ge\Pr(Y(f)=Y(g))\exp(-rsu-O(rsu/k^2)).
~~~

This and (2) prove the unconditioned assertion. For (4) use $Y=\sum_i f_iD(i)x^i$. Its component in $J_{r-1}$ is nonzero because $p>r$ and $x\ne0$. Together with $J_{<r-1}$ it determines $J_{<r}$. The inverse collision probability bounds the number of distinct values from below by Cauchy–Schwarz.

Finally, splitting into $r$ blocks of length $N$ gives $C_r(rN)\ge C_r(N)^r$. Thus $-\ln C_r(N)\ge ru-O(ru/k^2)$. Repeat the conditional covariance argument at length $N$, now with $s=1$ and (3) at the ordinary width. For any list $Y$ of linear combinations of $J_{<r}$ that together with $J_0$ determines all $r$ coordinates, this gives

~~~math
             -\ln\Pr(Y(f)=Y(g))\ge (r-1)u-O(ru/k^2).
~~~

At $r=2$ this includes every weight $i-\tau$, as claimed.
