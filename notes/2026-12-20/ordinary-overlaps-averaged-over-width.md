# Ordinary overlaps averaged over width

At a fixed small algebraic unit the relative overlap of the ordinary binary support with its shift by $m$ has a simple limit in mean over widths. The leading constant is one in every signature. This remains true if the shift is translated optimally. The result allows an arbitrarily small fixed positive power of the doubling ratio as a weight in the prime average, provided the cutoff on the original support is adjusted.

## The overlap law

Fix a nontorsion algebraic unit $\beta$ with $H=\ln M(\beta)<\tfrac12\ln(49/48)$. Write

~~~math
       A_n=\left\{\sum_{i=0}^{n-1}a_i\beta^i:a_i\in\{0,1\}\right\},
       \qquad s_n=|A_n|,\qquad q_n=s_n e^{-nH}n^{-b},
~~~

where $b$ is the number of conjugates on the unit circle, counting both in each complex pair. For $m\ge0$ define

~~~math
       t_{n,m}=\frac{|A_n\cap\beta^m A_n|}{s_n},\qquad
       \rho_{n,m}=\max_z\frac{|A_n\cap(z+\beta^m A_n)|}{s_n}.
~~~

Use intervals $I$ of positive integer widths, with no restriction on the starting point. All width limits below hold for every sequence of intervals with $|I|\to\infty$.

**Theorem.** For each fixed $m$,

~~~math
       \boxed{\displaystyle
       \lim_{|I|\to\infty}\frac1{|I|}\sum_{n\in I}
          \left(|t_{n,m}-e^{-mH}|+|\rho_{n,m}-e^{-mH}|
                           +|q_{n+m}-q_n|\right)=0 .}                 \tag{1}
~~~

In fact, for each $0\le a<H$,

~~~math
       \lim_{|I|\to\infty}\frac1{|I|}\sum_{n\in I}\sum_{m=0}^n e^{am}
                    \left(|t_{n,m}-e^{-mH}|+|\rho_{n,m}-e^{-mH}|\right)
                    =0 .                                               \tag{2}
~~~

The proof uses the distribution of the expanding endpoint. It does not require the existence of a limit of $q_n$. The constants in the width estimates can depend on $\beta$.

## The expanding endpoint

Let $V_+$ be the embedding space for the expanding conjugates with one real plane for each complex pair. Let $T$ be multiplication there by the vector $\beta_+^{-1}$ of their reciprocals and $e$ the vector of ones. Write $r=|\det T|=e^{-H}$,

~~~math
      E=\left\{\sum_{i\ge0}\epsilon_i T^i e:\epsilon_i\in\{0,1\}\right\},
             \qquad L_i(v)=Tv+ie\quad(i=0,1).
~~~

Thus $E=L_0(E)\cup L_1(E)$. The compact set $E$ has positive Lebesgue measure by the [self-affine interior theorem](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md), since $e$ is cyclic by Vandermonde. Use the measures

~~~math
               \mu_n=e^{-nH}n^{-b}\sum_{z\in A_n}
                                      \delta_{\beta_+^{1-n} z_+}
                                    \quad\text{on }E .
~~~

Here $z_+$ denotes the expanding coordinates of $z$. We need the following facts.

* There are constants $0<c<C$ with $c\le\mu_n(E)=q_n\le C$ at every width. This follows from [the prescribed-count estimate (3) and its box upper bound](a-power-saving-for-the-exceptional-geometric-lists.md#the-size-at-a-prescribed-count) at $\gamma=\beta$.
* Every weak subsequential limit of $\mu_n$ as $n\to\infty$ has a density bounded by a common constant with respect to Lebesgue measure on $E$. Indeed in the full embedding space scale the expanding coordinates by $\beta_+^{1-n}$ and the unit-circle coordinates by $1/n$, leaving the contracting coordinates unchanged. The scaled lattice $\mathbb Z[\beta]$ has covolume comparable to $e^{-nH}n^{-b}$ and covering radius tending to zero by the [norm and successive minima argument](the-archimedean-bound-on-the-critical-coefficient.md#denominators-and-lattice-cells). Each scaled reading lies in a fixed bounded box by geometric summation. Against any nonnegative continuous test function of the expanding coordinates, dominate the sum by the lattice sum with a compactly supported continuous cutoff in the other coordinates equal to one on their box. The cell Riemann sums give the density bound.
* For either $i=0,1$, appending the bit $i$ at the high end gives an injection $A_n\to A_{n+1}$ and hence

~~~math
                \mu_{n+1}\ge r\left(\frac n{n+1}\right)^b
                                    (L_i)_*\mu_n .                     \tag{3}
~~~

## Stationary sequences of endpoint measures

Take the space of sequences indexed by $\mathbb Z$ of positive measures on $E$ of mass at most $C$, with the product of the weak topologies. It is compact metrizable. Put $\mu_n=0$ at nonpositive indices. For a uniform $n\in I$ consider the law of the sequence $(\mu_{n+j})_{j\in\mathbb Z}$. Along any intervals of lengths tending to infinity take a weak limit of a subsequence of these laws. The limiting law is stationary, since a shift of the averaging interval changes only its ends. Denote a sample by $(\nu_j)_j$.

Almost surely every $\nu_j$ is a limit of measures at widths tending to infinity. Indeed any fixed initial segment has vanishing weight and the closure of each tail is compact. Thus the masses lie in $[c,C]$ and the measures have uniformly bounded densities $f_j$. We use jointly measurable versions, for instance by taking limits of ball averages where they exist and setting the result to zero elsewhere. Passing to the limit in (3) gives

~~~math
          \nu_{j+1}\ge r(L_i)_*\nu_j,\qquad
                  f_{j+1}(L_i v)\ge f_j(v)
                               \quad\text{for a.e. }v\in E.            \tag{4}
~~~

For the passage one can first replace $r$ by any smaller positive constant, giving a closed inequality at all sufficiently large widths. The determinant cancels the coefficient when passing to densities.

Let $f$ be the common mean density. Then $f(L_i v)\ge f(v)$ almost everywhere on $E$. **The mean density is constant.** To see this let $U\subset E$ be any superlevel set of $f$ with positive volume. Each cylinder map

~~~math
            v\longmapsto p+T^k v,\qquad
            p=\sum_{i=0}^{k-1}\epsilon_i T^i e
~~~

carries $U$ into $U$ up to a null set by (4). For $x\in F=E\setminus U$, write $x=p+T^k v$ with $v\in E$. Thus $x+T^k(U-v)$ misses $F$ up to a null set. For any fixed bounded ball $D$ containing $E-E$,

~~~math
             |F||U|\le\int_D |F\setminus(F-T^k h)|\,dh\to0
~~~

by translation continuity and $`\|T^k\|\to0`$. This proves the assertion by taking rational levels.

In particular the nonnegative density differences in (4) have zero expectation after integration on $E$. Equality therefore holds almost surely for both maps at all integer times. Iterating gives, for every prefix of length $k$,

~~~math
                         f_{j+k}(p+T^k v)=f_j(v)
                                \quad\text{for a.e. }v\in E .           \tag{5}
~~~

### Why equality forces each sample to be constant

Choose a maximal family of pairwise disjoint sets $p+T^k E$ among the prefixes of length $k$, with $M_k$ members. Enlarging each of them to $p+T^k(E-E+E)$ covers $E$. Indeed every other cylinder meets a selected one. Consequently

~~~math
                   M_k r^k\ge\frac{|E|}{|E-E+E|}>0 .                  \tag{6}
~~~

Extend all densities by zero to $V_+$. For each fixed $h\in V_+$, use (5) on these disjoint sets to get

~~~math
    M_k r^k\int_{E\cap(E-h)} |f_j(v+h)-f_j(v)|\,dv
       \le\int_{V_+}|f_{j+k}(w+T^k h)-f_{j+k}(w)|\,dw .
~~~

Upon taking expectations, stationarity lets us replace $f_{j+k}$ on the right by $f_j$. The right side then tends to zero by $L^1$ translation continuity and the uniform mass bound. By (6) the expected integral on the left without its prefactor is zero for each $h$. Integrate over $h$ to conclude

~~~math
                   \mathbb E\int_{E^2}|f_j(v)-f_j(w)|\,dv\,dw=0 .
~~~

Thus each $f_j$ is almost surely constant on $E$ up to null sets. Equation (5) makes the constant independent of $j$. Every limiting law is supported on sequences of the form

~~~math
                  \nu_j=q\,\frac{\mathbf1_E\,dv}{|E|}
                            \quad(j\in\mathbb Z),\qquad c\le q\le C .   \tag{7}
~~~

The scalar may depend on the sample. The use of disjoint cylinders in (6) avoids any estimate of the multiplicities of the original overlapping cylinders.

## Recovering the overlaps

By (7) the interval mean of $|q_{n+m}-q_n|$ tends to zero, since this is a bounded continuous test of two measures. The same holds with $n-m$ in place of $n+m$, ignoring the finitely many small widths.

Write $\bar\mu_n=\mu_n/q_n$. For a member $a\in A_n$ to have $z+\beta^m a\in A_n$, its normalized expanding coordinates must belong to a translate of $T^m E$. Hence

~~~math
        \rho_{n,m}\le \sup_{w\in V_+}\bar\mu_n(w+T^m E).
~~~

The right side is upper semicontinuous as a function of the probability measure. Only $w$ in the compact set $E-T^m E$ need be used. Along any convergent subsequence of the translations, the translated compact bodies eventually lie in any fixed closed neighborhood of the limiting translate. Apply the closed-set bound for weak convergence and then shrink the neighborhood. At the uniform probability on $E$ the supremum is exactly $r^m$ since $T^m E\subset E$ and its volume is $r^m|E|$. By (7) the mean of $(\rho_{n,m}-r^m)_+$ therefore tends to zero. These tests can be applied on the closed space where the time-zero mass is at least $c$.

The common positions give $\beta^m A_{n-m}\subset A_n\cap\beta^m A_n$ for $n>m$. Thus

~~~math
            r^m(1-m/n)^b q_{n-m}/q_n\le t_{n,m}\le\rho_{n,m}.
~~~

The lower estimate and the mean translation bound for $q_n$ prove (1). All subsequences of the interval laws gave the same conclusion.

For $0\le m\le n$ we also have $\rho_{n,m}\ll_\beta e^{-mH}$. Indeed the expanding coordinates of $a$ in the translated intersection test lie in a box of radii $O_\beta(|\sigma\beta|^{n-m})$. The contracting coordinates remain bounded and the neutral radii are $O_\beta(n)$. The product of radii is $O_\beta(e^{(n-m)H}n^b)$. Lattice packing by the nonzero norm bounds the number by $O_\beta(1+e^{(n-m)H}n^b)$. Division by $s_n$ proves the estimate. The summable geometric majorant gives (2).

For every reduction of this fixed unit at an $n$-bit prime the same overlaps are obtained for all $0\le m\le n$ at sufficiently large widths. A difference of two expressions $a-\beta^m a'$ from these sets has absolute norm at most $(4n)^d e^{2nH}<p$ when nonzero, where $d=\deg\beta$. Thus no new equality is introduced even in the maximum over translations. The same argument preserves the doubling count.

## A small positive power of the doubling ratio

Here is an application with an infinite degree tail. Fix $0<\theta\le1$ and an integer $R\ge\max(68,16/\theta)$. At every $n$-bit prime use the binary set $S=S_n(x)$ in the prime field and retain all $x$ of order at least $n$ with $|S|^R\le2^n$. Put $K_n(x)=|2S|/|S|$. Write $t_{n,m}(x)$ for the corresponding prime-field overlap. Form

~~~math
        B_{I,m}=\frac1{|I|}\sum_{n\in I}\mathbb E_p
                  \sum_{x\ {\rm retained}} K_n(x)^{-\theta}t_{n,m}(x),
~~~

using the uniform prime average at each bit length $n\ge2$. One can replace $t$ everywhere by the maximal translated overlap. Let $\mathcal P_R$ consist of the minimal polynomials of nontorsion units whose log measures are less than $(\ln2)/R$. For $P$ in this list write $H_P,d_P$ for the log measure and degree. Let $K_n(P)=|2A_n|/|A_n|$ at any root of $P$.

Along every sequence of intervals with lengths tending to infinity one can pass to a subsequence on which the width averages of $K_n(P)^{-\theta}$ converge simultaneously, say to $w_P$. On that subsequence, for every fixed $m$,

~~~math
            \boxed{\displaystyle
              B_{I,m}\longrightarrow\sum_{P\in\mathcal P_R}
                                   w_P e^{-mH_P}.}                     \tag{8}
~~~

At every prime the tail from degree witnesses $d\ge D$ is

~~~math
                       O(\theta^{-1}e^{-\theta D/32}),                 \tag{9}
~~~

uniformly in $m,R,\theta$. Indeed the [additive energy bound (1)](additive-energy-decays-in-the-degree-of-the-binary-remainder.md#uniform-bound-at-a-single-prime) supplies a witness with $H_P<(\ln2)/R$ and $\ln K_n(x)\ge d_P/16$.

For clarity, let $N_d(t)$ count the minimal polynomials of nontorsion units of degree $d$ with $H_P\le t$, including a factor $d$ to allow for the possible roots. At every sufficiently large $d$, uniformly for $0<t\le u=(\ln2)/68$ with $N_d(t)>0$,

~~~math
          t\ge(9/4-o(1))\left(\frac{\ln\ln d}{\ln d}\right)^3,\qquad
          N_d(t)\le\exp((1/2+o(1))dt).                                \tag{10}
~~~

The first bound is Dobrowolski–Louboutin. Hence $T=e^t$ is in the range of [Dubickas and Konyagin, Theorem (ii)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3), using any one fixed small positive slack in their lower cutoff. Their exponent is $1/2+16\ln\ln d/\ln d$, and $\ln d=o(dt)$ absorbs the factor for the roots. This is why the count can be used even when $t$ varies with $d$. It gives

~~~math
                 N_d((\ln2)/R)\le C e^{d/(2R)}
                                       \le C e^{\theta d/32}
~~~

with absolute $C$, using finiteness through every fixed degree. Summation with the weight bound $e^{-\theta d/16}$ proves (9).

All reductions from any fixed finite sublist are retained eventually, since $s_n\asymp_P e^{nH_P} n^b$ and the distinct powers remain distinct. Different polynomials in the sublist have disjoint reductions eventually by resultants. The mean number of roots tends to one by the [prime ideal argument](the-resolvent-of-two-repeated-subset-sums.md#passing-to-the-prime-average). The fixed-polynomial prime counts agree with the native counts for large widths, so (1) gives the factor $e^{-mH_P}$ even with the bounded weights depending on $n$. Taking a diagonal subsequence gives the $w_P$. To remove the degree cutoff first include all reductions of the finite sublist through degree $D-1$, and apply the uniform tail estimate to the remaining inputs. This proves (8).

In particular $0<w_P\le2^{-\theta d_P}$ by the fixed-unit embedding bounds and the [discrete doubling lower bound](../2026-12-14/the-sharp-degree-cutoff-for-bounded-two-row-growth.md). For all sufficiently small $H_P$, the [doubling bounds (4)](the-degree-cost-of-an-ordinary-binary-overlap.md#the-ordinary-doubling-constant-for-all-signatures) give

~~~math
             2^{-\theta d_P}e^{-C\theta d_P H_P^{1/3}}
                          \le w_P\le 2^{-\theta d_P}
~~~

with absolute $C$. Thus the error in the log of the weight also carries the small factor $\theta$. In (8) this power is fixed before the width limit.

## Letting the original support choose the power

Return to the full cutoff $|S|^{68}\le2^n$. Write $v_x=(\ln |S|)/n$, choose a fixed real $\lambda>8$, and use $K_n(x)^{-\lambda v_x}$ instead of $K_n(x)^{-\theta}$. Thus the power tends to zero along any sequence with subexponential binary support. For each retained $x$ choose one of the degree witnesses above and denote its degree by $d_x$. The choices can be arbitrary among witnesses obeying $H_P\le v_x$ and $\ln K_n(x)\ge d_x/16$.

**Uniform tail.** At every prime, as $D\to\infty$,

~~~math
        \boxed{\displaystyle
        \sum_{\substack{x\ {\rm retained}\\ d_x\ge D}}
                         K_n(x)^{-\lambda v_x}
          \le\exp\left[-\left(\frac94\left(\frac\lambda{16}-\frac12\right)
                              -o(1)\right)
                           D\left(\frac{\ln\ln D}{\ln D}\right)^3
                  \right].}                                          \tag{11}
~~~

This also bounds the tail after multiplying by any of the overlaps, with no restriction on the shift. There is no limit in width in (11).

Indeed put $a=\lambda/16>1/2$. The contribution at degree $d$ is bounded by the Stieltjes integral

~~~math
        \int_{(0,u]} e^{-adt}\,dN_d(t)
             =e^{-adu}N_d(u)+ad\int_0^u e^{-adt}N_d(t)\,dt .
~~~

The measure $dN_d$ counts the root allowances at their actual log measures, and $K_n(x)^{-\lambda v_x}\le e^{-adH_P}$. Fix any small $\epsilon>0$ with $a>1/2+\epsilon$. For large $d$ the count vanishes below $l_d=(9/4-\epsilon)(\ln\ln d/\ln d)^3$, and above it the integrand without $ad$ is at most $\exp(-(a-1/2-\epsilon)dt)$ by (10). Thus the degree contribution is

~~~math
                    O_{\lambda,\epsilon}
                       \left(e^{-(a-1/2-\epsilon)d l_d}\right).
~~~

To sum over $d\ge D$, reserve an arbitrarily small positive fraction of the exponent for summability and use eventual monotonicity of $d l_d$ on the rest. Let the reserved fraction and $\epsilon$ tend to zero. This proves (11).

The same subsequence argument as for (8) now gives the limit

~~~math
       \sum_{P\in\mathcal P_{68}} w_P(\lambda)e^{-mH_P},
           \qquad
       w_P(\lambda)=\lim_I\frac1{|I|}
                           \sum_{n\in I} K_n(P)^{-\lambda H_P} .        \tag{12}
~~~

For each fixed polynomial $v_x\to H_P$ at its reductions, and $K_n(P)$ stays bounded, so the substitution of $H_P$ in the power has vanishing cost. The full sum can be truncated uniformly by (11). In particular

~~~math
             -\ln w_P(\lambda)
               =\lambda d_P H_P\big(\ln2+O(H_P^{1/3})\big)
                       \qquad(H_P\to0)
~~~

by the same doubling estimates. The leading degree cost is proportional to $d_P H_P$.

The restriction on this argument comes from the competition between the count in (10) and the weight. Keeping the sharper constant $\kappa=\tfrac12\ln(8/7)-31/10000$ in the [energy estimate](additive-energy-decays-in-the-degree-of-the-binary-remainder.md#uniform-bound-at-a-single-prime) replaces $a$ by $\lambda\kappa$, so $\lambda>1/(2\kappa)$ suffices. With an exponent $o(v_x)$ the comparison at $v_x$ arbitrarily close to $H_P$ would only guarantee a cost $o(d_P H_P)$ from that doubling bound. Even the limiting doubling estimate for a fixed field gives only this order for such a smaller power, while the available upper count allows an exponent $(1/2+o(1))d_P H_P$. These estimates alone give no summable majorant by this comparison. They do not establish any necessity for the true count, or a uniform positive lower bound on $H_P$.
