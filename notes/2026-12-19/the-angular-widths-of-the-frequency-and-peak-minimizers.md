# The angular widths of the frequency and peak minimizers

The powers of a minimizing unit retain the entire degree in three finite experiments. The comparison uses the moduli of the conjugates and also restricts the norms to all subfields.

## Statement

Use the [finite experiment](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#four-finite-experiments) at $n=2^j$, $q=\lceil\sqrt n\rceil$, $v=\tfrac12\ln n$. Use either prime range and choose one of these statistics to minimize.

* $D$ is minus the log fraction of frequencies where the absolute exponential sum is at least $n-1$.
* $A$ is minus the log of the mean of $\exp(-nF)$ with $F$ the sum of squared sines there.
* $P$ is minus the log largest atom of the sum with independent uniform digits in $`\{0,\ldots,q-1\}`$.

For any minimizing pair take the [lift at the upper threshold](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#transporting-a-low-cost-to-the-next-prime-range) and denote it by $\alpha$. Use the following notation, with one term per conjugate $z$ and $1/0=\infty$,

~~~math
 \begin{aligned}
 d&=\deg\alpha,\qquad H=\ln M(\alpha),\qquad R=n/d,
 \\ U(\alpha)&=\sum_z\ln^+\left(\frac{\min(n,1/|\ln|z||)}{d}\right),
 \\ \Psi&=\min\{R^{1/4}(\ln R)^{3/4},\ H^{-1/3}\ln(1/H)\}.
 \end{aligned}
~~~

Write $U=U(\alpha)$. In $U(\beta)$ use the same $n$ but the degree and conjugates of $\beta$. Assume $n$ large and the selected minimum rate sufficiently small. By the [summable error theorem](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#the-tail-and-the-sign) this includes every sufficiently late index if the uniform gap fails.

**Theorem.** For $K=\mathbb Q(\alpha)$ we have

~~~math
              N_{K/E}(\alpha)\text{ is a root of unity}
                        \qquad\text{for every proper subfield }E.      \tag{1}
~~~

There are absolute $c,C>0$ such that every nontorsion algebraic unit $\beta$ of degree $e\le d/2$ and log measure $H_\beta\lt0.4$ satisfies

~~~math
 \boxed{\begin{aligned}
   n(H_\beta-H)&\ge (d-2e)v+c d\Psi
                                     &&(A,P),
   \\ n(H_\beta-H)&\ge
      \tfrac12(d-2e)\ln d+\max\{U/2,c d\Psi\}
                             -U(\beta)/2-Cd &&(D).
 \end{aligned}}                                                       \tag{2}
~~~

In all three cases, at every such winner and every positive integer $a$,

~~~math
                 \boxed{\deg(\alpha^a)=d,\qquad
                         \ln M(\alpha^a)=aH .}                        \tag{3}
~~~

For $A,P$ the bound against every half-degree competitor is independent of its angular widths. For $D$ we can offset the loss $U(\beta)/2$ in (2) when $\beta$ is a product over a class of conjugates. The proof also gives a lower bound for the **actual digit peak exponent** up to an error $O(d)$, including degrees much smaller than the square root of the width.

## A lower bound from two parts of the word

Use $B_t(w)$ for the minimum lattice cost, $M_t(w)$ for its greatest-rank minimizer and $k_t(w)$ for the codimension, in the notation of the cited lift. At the chosen pair we may take $H$ arbitrarily small by the [pointwise comparison (10)](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#keeping-the-intermediate-dimension-in-four-estimates) and $k_{v/2}(n)\le 2 B_v(n)/v$. In particular $d$ can be assumed sufficiently large by finiteness at bounded degree and measure. The costs and minimizing lattices at width $n$ are identical to the native ones for all $t\le v$. This holds at every shorter width as well. Each modular minimizer at a shorter width pads into the original one by nesting, and each native relation reduces. We have $H\le B_v(n)/n$, $R\gg\ln n$ and $d\le k_v(n)\le k_{v/2}(n)\le5d$ by [the dimension comparisons](one-sumset-doubling-at-the-near-maximal-minimum.md#the-dimension-at-the-selected-pair). In this section compute the costs for the native reading. Put $u=\ln\sqrt2$.

For $t\ge u$ the function $B_t(w)-wH$ is nondecreasing in $w$. Indeed intersect a minimizer with the hyperplane of vanishing final coordinate. If active, the orthogonal residual at that coordinate has nonzero integral leading coefficient and is divisible over the reals by the minimal polynomial. Jensen and Parseval give length at least $e^H$. Otherwise the increment is $t$. At every width the codimension is at least $d$ when the width is at least $d$. Therefore

~~~math
               B_t(n)\ge nH+td+c_0 d\Psi-O(d) .                       \tag{4}
~~~

To see this, take $m=\lfloor d\min(R,\delta H^{-4/3}\ln(1/H))\rfloor$ with a sufficiently small absolute $\delta>0$. The [fourth-root estimate (1)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) for the binary peak and the [projected cube comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube) give

~~~math
            B_u(m)\gg d(m/d)^{1/4}\ln^{3/4}(m/d) .
~~~

Indeed twice $B_u(m)$ bounds binary log support above. The ratio of $mH$ to the last expression is $H((m/d)/\ln(m/d))^{3/4}\ll\delta^{3/4}$. Subtract $mH$, use monotonicity through width $n$ and add $(t-u)d$.

### Triangularizing whole blocks

We will use $t=v$ and $t=\tfrac12\ln d$. In both cases

~~~math
                     B_t(n)\ge nH+td+U/2-O(d).                       \tag{5}
~~~

Here are the details ensuring the intermediate dimension is small even if $d$ is much smaller than $n$. For any $\tau\ge\tfrac14\ln d$ use $w_0=\lceil100d\ln(2d)\rceil$ or the width under consideration, whichever is smaller. At $w_0\ge d$,

~~~math
        w_0 H+(\tau-H)k_\tau(w_0)
              \le B_\tau(w_0)
              \le w_0 H+d(\tau+\tfrac12\ln w_0).
~~~

Use Jensen on pivots and the [Vandermonde trial (7)](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#transporting-a-low-cost-to-the-next-prime-range). Thus $k_\tau(w_0)\ll d$. When $w_0$ is shorter than the desired width its minimizing lattice is nonzero, so the codimension cannot increase thereafter by nesting both translates. For the fixed threshold $\tau=0.32$ the identical proof gives $k_\tau\ll d\ln(2d)$, since $H$ is sufficiently small.

Now the [Schur block proof of (6)](radial-widths-and-all-powers-of-a-minimizing-digit-set.md#a-uniform-estimate-at-the-determinant-threshold) applies at either indicated $t$. In detail, among the last $O(d)$ widths some consecutive codimensions agree, with first width $w=n-O(d)$ and common codimension $f\ll d$. By [consecutive shifts](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) the minimizing lattice consists of the fitting shifts of an integral polynomial $G$ of degree $f$, divisible by the minimal polynomial of $\alpha$. Both endpoints are used, and $\ln M(G)\le B_v(n)/(w-f)\lt0.3$ by Jensen, giving unit end coefficients. For $T$ multiplication by the variable in the power basis modulo $G$, the remainder map begins with the blocks $I,T^f,\ldots,T^{(l-1)f}$, $l=\lfloor w/f\rfloor$. Its row volume is the lattice determinant by unimodular completion. Triangularizing $T$ unitarily and retaining the diagonal contributions to the squared row volume gives

~~~math
        B_t(n)\ge ft+\tfrac12\sum_{G(z)=0}
                              \ln\sum_{i=0}^{l-1}|z|^{2fi}.
~~~

The largest geometric terms contribute $(l-1)f\ln M(G)\ge nH-O(d)$. The remaining gain from each conjugate $z$ of $\alpha$ is at least $\tfrac12\ln^+(\min(n,1/|\ln|z||)/d)-O(1)$ by counting the terms within a factor $\mathrm e$ of its largest term. This proves (5).

## Two direct Fourier comparisons

Write $\Lambda$ for the full modular relation lattice in the width used and $\Gamma=\Lambda^\vee$. We use $`\rho_s(\Gamma)=\sum_{x\in\Gamma}e^{-\pi\|x\|^2/s^2}`$. For $A$, the [dual Gaussian comparison (11)](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#keeping-the-intermediate-dimension-in-four-estimates) at $T=\sqrt n$ and $M_{v/2}(n)$ gives

~~~math
                     A\ge B_v(n)-O(d).                                \tag{6}
~~~

Indeed $`e^{-nF}\le e^{-4n\|y\|^2}`$ on the centered phase representative $y$. In the proof of that comparison we may use $T$ as above and threshold $\ln T=v$ directly. The dual factor from $M_{v/2}$ has log $O(n e^{-c\sqrt n})$ and the orthogonal quotient contributes at most $p\exp(-B_v(n)+O(k_{v/2}(n)))$.

### Removing the free direction before estimating the dimension

For $D$ put $m=n-1$, $b=\tfrac12\ln d$, $\tau=0.32\lt\ln\sqrt2$. At any counted frequency the sum of squared distances of the phases to a common point on the unit circle is at most two. Thus the sum of squared distances between successive phases is at most eight. By $`|1-e^{2\pi i t}|\ge4\|t\|_{\mathbb R/\mathbb Z}`$, the frequency $(x-1)\xi$ in width $m$ has a representative $y\in\Gamma$ with $`\|y\|^2\le1/2`$. The frequencies remain distinct.

The projection of $y$ onto the span of $M_\tau(m)$ belongs to its dual, whose nonzero vectors have length at least $e^{-\tau}>1/\sqrt2$ by the orthogonal quotient condition. Thus the projection vanishes. Put $M=M_{b/2}(m)$, $k=k_{b/2}(m)$ and let $J$ be the projection of $\Lambda$ off $M$. The width comparisons above give $k\ll d$ and $k_\tau(m)\ll d\ln(2d)$. Here we use the equality of the shorter modular and native minima established above.

In the Gaussian sum restricted to $M_\tau(m)^\perp$, split off $J^\vee=\Gamma\cap M^\perp$. The projected lattice in $`\mathrm{span}\,M`$ is contained in $M^\vee\cap M_\tau(m)^\perp$ of rank at most $k_\tau(m)$. Every sublattice of the latter after scaling by $e^{b/2}$ has determinant at least one. For $T=\sqrt d$ its Gaussian mass at scale $1/T$ has log at most $O(d\ln(2d)e^{-c\sqrt d})$ by the [stable bound (9)](../2026-12-18/a-pointwise-spectral-count-from-one-shift-determinant-at-the-original-multiplier.md#a-gaussian-estimate-using-the-intermediate-codimension). Center the translates of the first factor. By Poisson summation and the general bound (10) there,

~~~math
        \rho_{1/T}(J^\vee)\le
           \frac{p e^{-bk+Ck}}{\det M}
                  \max_{V\subseteq J}\frac{e^{b\,\mathrm{rank}\,V}}{\det V}
                         = p\exp(-B_b(m)+O(k)).
~~~

Here the equality of the minima uses nesting of $M$ in $M_b(m)$ and lifting the projected trials. Each counted representative contributes at least $e^{-\pi d/2}$. Since $B_b(n)\le B_b(m)+b$ by padding, this proves

~~~math
                         D\ge B_b(n)-O(d).                             \tag{7}
~~~


## A sharp lower bound on the uniform digit peak exponent

For the uniform digits we prove

~~~math
                        P\ge B_v(n)-O(d).                              \tag{8}
~~~

To absorb the error from a potentially much larger intermediate dimension, we keep the Gaussian scaling of the digits in every constraint until the last step. We use the [two-sided extension](averaging-the-start-of-a-gaussian-block-in-the-binary-word.md#the-extension-in-either-direction) and give the details of the changed calculation.

### The initial interval and the colors

In turns the absolute characteristic function of one digit satisfies

~~~math
 \phi(y)=\left|q^{-1}\sum_{h=0}^{q-1}e^{2\pi i hy}\right|
             \le (1+c q^2\|y\|_{\mathbb R/\mathbb Z}^2)^{-1/2}.
~~~

For distance at most $1/q$, expand $1-\phi^2$ using the pairs at distance between $q/4$ and $q/2$ in the digit interval. For larger distances use the sine ratio. Fourier inversion bounds the largest atom by the integral of $\prod_i\phi(y_i)$ over the characters of $\mathbb F_p$, with probability measure.

Fix $r=128$, $a=\lfloor n/(8r)\rfloor$ and a sufficiently small absolute $\lambda>0$ for this $r$. Require the selected rate sufficiently small that $B_\lambda(n)\le B_v(n)\le\lambda a/20$. The minimizer at width $\lfloor a/4\rfloor$ is nonzero. Hence the codimensions at threshold $\lambda$ on $[a,2a]$ are nonincreasing, and at most $a/20$ by the cost bound. As above, at some width $m\in[a,2a)$ with equal codimension one step later the minimizing lattice consists of the fitting shifts of a monic $Q$ of degree $f=k_\lambda(m)$ with unit constant term. Here the Jensen bound $\ln M(Q)\le B_\lambda(n)/(m-f)$ suffices.

Assign exponent $r/2$ on one interval of length $m$ and $1/2$ elsewhere. At each site the mean exponent over all starts is at most $1/2+rm/(2(n-m+1))\le1$. Since $\phi\le1$, Hölder bounds the original integral by the maximum integral with these exponents.

For any such interval start with its $m$ sites and enlarge at either end in any order up to the full word. In this order write $M_j=M_\lambda(j)$, let $T_j$ be the lattice of fitting shifts of $Q$ and take $L$ with orthonormal rows perpendicular to $T_n$, of size $f$ by $n$. Denote the columns by $v_i$ and the first $j$ columns by $L_j$. Define

~~~math
       G_j=L_jL_j^*,\qquad \Gamma_j=L_j M_j,\qquad
       W_j=(\mathrm{span}\,\Gamma_j)^\perp,\qquad J_0=L\Lambda .
~~~

We recall exactly the properties proved in the two-sided extension.

* $G_m$ is positive definite, $\Gamma_m=0$, and $\sqrt{\det G_m}=\det M_m/\det T_n$.
* The inclusions $\Gamma_{j-1}\subseteq\Gamma_j$ are primitive. Project the added lattice onto $W_{j-1}$ and apply the inverse square root of $G_{j-1}$ compressed to $W_{j-1}$. In the dual of this transformed lattice in its span, every rank-$`h`$ sublattice has determinant at least $e^{-2\lambda h}$. This follows by identifying the transformed lattice with the orthogonal quotient of $M_j\cap\mathbb Z^{j-1}$ by $M_{j-1}$.
* On $W_j$ we have $`v_jv_j^*\preceq3\lambda G_{j-1}`$. The [successive signing argument](the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#a-varying-number-of-colors) gives a partition of the sites outside the interval into $r$ colors. For every color $I$ and every $j\ge m$,

~~~math
           G_m+r\sum_{i\in I,\ i\le j}v_i v_i^*
                             \succeq G_j/2\quad\text{on }W_j.
~~~

Indeed the summed relative error is $O((r\lambda)^{1/4})$. A second Hölder bound reduces the integral to the maximum over colors $I$ of the integral of $\phi^{r/2}$ at each of the sites $i\le m$ or $i\in I$, with all other sites omitted.

### Random Gaussian scales

Put $K_z(y)=\sum_{l\in\mathbb Z}\exp(-2\pi^2 z(y-l)^2)$. For $A_i$ independent gamma variables of shape $r/4=32$ and rate one, put $z_i=c_2 q^2 A_i$ with $c_2=c/(2\pi^2)$. The nearest term and the gamma integral give

~~~math
                      \phi(y)^{r/2}\le\mathbb E K_{z_i}(y).
~~~

In the integral of the product we may assume $A_i\ge \xi=n^{-1/4}$ at a total cost $1+o(1)$. In fact the Fourier coefficients of $K_z$ are $(2\pi z)^{-1/2}e^{-h^2/(2z)}$ at $h\in\mathbb Z$. At $A_i=a'\lt\xi$ they are coefficientwise at most $\sqrt{\xi/a'}$ times those at $\xi$. Since the coefficients are nonnegative, the same comparison survives multiplication and integration over the characters. Move this part of each law to $\xi$ with this extra weight, then normalize. The cost is at most $(1+O(\xi^{32}))^n$ and the independent modified laws satisfy $\mathbb E\min(A_i,1)^{-1/2}\ll1$.

Fix these scales, all $z_i\gg n^{3/4}$. By Fourier inversion the integral is the mass of zero for independent integer variables with the finite measures given by the Fourier coefficients above. On the initial interval write $\Sigma=\mathrm{diag}(z_1,\ldots,z_m)$, $`G=L_m\Sigma L_m^*`$. The mass at any prescribed value $y$ under $L_m$ is at most

~~~math
         \frac{1+o(1)}{\det T_n}
         \frac{\exp(-y^*G^{-1}y/2)}{(2\pi)^{f/2}\sqrt{\det G}}.
~~~

Indeed each nonempty integer fiber is one translate of $M_m$. The continuous integral of the Gaussian over this section equals its projected density times $\sqrt{\det G_m}$ by coarea. Poisson summation in the section divides this by $\det M_m$ with a factor at most $1+o(1)$. The inverse of the restriction of $\Sigma^{-1}$ has all eigenvalues $\gg n^{3/4}$, and $e^\lambda M_m^\vee$ has all sublattice determinants at least one, giving log error $O(n e^{-c_3 n^{3/4}})$ by the stable bound. Now use the first determinant identity above.

For the zero event the value $y$ must be in the coset of $J_0$ prescribed by the outside variables. Sum the bound over this coset. Apart from $(1+o(1))/\det T_n$, we must bound the density at zero modulo $J_0$ of a continuous Gaussian with covariance $G$ convolved with the projected outside measures.


### Keeping the scales until the last quotient

As in [the ordered Fourier inversion](the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#fourier-inversion-with-the-congruences-imposed-in-order) sum on $\theta\in 2\pi J_0^\vee$ with weight $1/\det J_0$ and over integers $l_i$ for $i\in I$. The summands are exponentials of minus one half of

~~~math
                   \theta^*G\theta+
                       \sum_{i\in I} z_i(\theta^*v_i-2\pi l_i)^2 .
~~~

Impose the integer targets for $`\theta^*\Gamma_j/(2\pi)`$ in order, extending the basis each time, before inserting the term at $j$ if $j\in I$. Keep track of the increases of the quadratic minimum in the remaining real directions, as follows.

* Before imposing the constraints at $j$, the quadratic on $W_{j-1}$ dominates $c_4 n^{3/4} G_{j-1}$ there, by the color bound. In coordinates multiplied by the square root of that compressed $G_{j-1}$ and centered at the previous minimum, the new targets prescribe a component in a translate of $2\pi$ times the dual of the transformed lattice above. The increase is at least $c_4 n^{3/4}$ times the square of that component. Summing the exponentials of minus half the increases over the new targets of rank $h$ costs at most $\exp(O(h e^{-c_5 n^{3/4}}))$ by Poisson centering and the stable bound.
* The free space is now $W_j$. The inverse quadratic form there applied to the projection of $v_j$ has value $b_j\ll n^{-3/4}$ by the leverage bound. Completing the square for the added term gives coefficient $z_j/(1+z_j b_j)\gg n^{3/4}$ on the square of $`\theta_0^*v_j-2\pi l_j`$, where $\theta_0$ was the minimizer immediately before the term. Thus the exponential cost summed over $l_j$ is at most $1+O(e^{-c_6 n^{3/4}})$.

At the end impose **further** targets for $`\Gamma_*=L M_*`$ with $`M_*=M_{v/2}(n)`$. The inclusions $`\Gamma_n\subseteq\Gamma_*\subseteq J_0`$ are primitive since their preimages are primitive and contain $T_n$. In $W_n$ the quadratic matrix dominates $c_4 n^{3/4}I$. The projection of $`\Gamma_*`$ to this space is isometric to the orthogonal quotient of $`M_*`$ by $M_n$. Every rank-$`h`$ sublattice of the dual has determinant at least $e^{-vh/2}=n^{-h/4}$, by optimality of $`M_*`$. Hence this step costs at most $\exp(O(n e^{-c_7 n^{1/4}}))$ by the same calculation with the additional scaling $n^{1/4}$ on the dual. Summing all increases in reverse order these factors together cost $1+o(1)$, uniformly in the scales.

Write $`W_*=(\mathrm{span}\,\Gamma_*)^\perp`$, $`k=\dim W_*\le5d`$, and let $`J_*`$ be the projection of $J_0$ onto $`W_*`$. For fixed targets the remaining frequencies are a translate of $`2\pi J_*^\vee`$ on the free directions, by completing a primitive basis. Split the counting weight as $`1/(\det\Gamma_* \det J_*)`$. Write $u_i$ for the projection of $v_i$ onto $`W_*`$. The quadratic matrix on this space dominates

~~~math
     C'=c_2q^2\sum_{i\le m\ \mathrm{or}\ i\in I}
                \min(A_i,1)u_i u_i^* \preceq c_2 q^2 I .
~~~

By Poisson centering and inversion, the remaining sum of the centered quadratic exponential with weight $`1/\det J_*`$ is at most

~~~math
                  \frac{\rho_{C_8 q}(J_*)}
                       {(2\pi)^{k/2}\sqrt{\det C'}} .
~~~

Removing the weights $\min(A_i,1)$ in $C'/(c_2 q^2)$ gives a matrix at least $I/(2r)$ by the color inequality. By Cauchy–Binet the ratio of the weighted determinant to the unweighted one is a convex combination of products of $k$ distinct weights, with coefficients independent of the scales. Convexity of $x^{-1/2}$, independence and the bounded negative moment give

~~~math
                     \mathbb E(\det C')^{-1/2}\le(C_9/q)^k .
~~~

Since $`\det T_n\det\Gamma_*=\det M_*`$, the original integral is at most

~~~math
            \frac{e^{O(k+1)}\rho_{C_8q}(J_*)}{q^k\det M_*}
                       \le\exp(-B_v(n)+O(k+1)).
~~~

Here $`J_*`$ identifies with the projection of $\Lambda$ off $`M_*`$, so the general Gaussian bound (10) used in (7) applies with $q\asymp e^v$. This proves (8).


## Comparing to an arbitrary smaller degree

Let $\beta$ be as in (2). By [uniform prime reduction](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#transporting-a-low-cost-to-the-next-prime-range) take a pair in our experiment at which the minimal polynomial of $\beta$ vanishes. Its fitting shifts give a primitive trial of codimension $e$, by monic division. Let $V$ be their volume. The [entropy argument for the transform](a-tauberian-estimate-for-small-phase-balls-at-every-radius.md#slopes-and-the-upper-bound-on-the-transform) with this trial gives

~~~math
                      A,P\le\ln V+ve+O(e)
                                 \le nH_\beta+2ve+O(e).
~~~

Indeed use independent differences of Poisson variables of mean $n/4$ for $A$, and uniform digits for $P$. In both cases the covariance is bounded by $C n I$, and the negative log peak is at most the entropy of the projected sum. The last bound uses the Vandermonde trial.

For $D$ the [small ball estimate following (5)](the-same-exponent-for-near-maximal-frequencies-and-the-entire-digit-support.md#a-sharp-cutoff-with-a-free-common-phase) with the same trial gives

~~~math
                  D\le\ln V+\tfrac e2\ln e+O(e)
                            \le nH_\beta+e\ln e+U(\beta)/2+O(e).
~~~

For the last estimate use the complementary Vandermonde formula, dropping the denominator given by the square root of the absolute discriminant. For each conjugate $z$, the squared row length is at most

~~~math
                 C\max(1,|z|)^{2n}\min(n,1/|\ln|z||),
~~~

by the geometric series and $|\ln|z||\le H_\beta\lt0.4$. Replace the last minimum by its maximum with $e$ and multiply the row bounds.

Compare these trials with (6)–(8) and the lower bounds (4)–(5) at the selected pair. We may absorb $O(d)$ into an arbitrarily small fixed multiple of $d\Psi$ by taking the selected rate small enough and $n$ large enough. This proves (2).

For (1) suppose $\beta=N_{K/E}(\alpha)$ is nontorsion. Then $e\le d/2$ and $H_\beta\le H$. This immediately contradicts (2) for $A,P$. For $D$ use the [norm estimate (8)](radial-widths-and-all-powers-of-a-minimizing-digit-set.md#the-norm-to-every-proper-subfield),

~~~math
                U(\beta)\le(e/d)U+e\ln(d/e)+n(H-H_\beta).
~~~

Since $e\ln(d/e)\le d$ and $\max(U/2,c d\Psi)-U/4\ge c d\Psi/2$, we get $n(H_\beta-H)/2\ge c d\Psi/2-O(d)>0$, again impossible. This proves (1). For $E=\mathbb Q(\alpha^a)$ the norm satisfies $N_{K/E}(\alpha)^a=\alpha^{a[K:E]}$. Thus $E=K$, proving both assertions in (3).

## The third difference on the intermediate range

Allow switching among $D,A,P$. Call an index a record here if the selected lift satisfies $H_\beta>H$ for every nontorsion unit of degree at most $d/2$. Use the [doubling coefficients and tails](one-sumset-doubling-at-the-near-maximal-minimum.md#a-third-difference-of-an-absolutely-convergent-series) $c_j,T(j)$ at the selected pairs. By (4) there, $c_j\asymp jd/n$.

Suppose the gap fails. All late $A,P$ selections are records. At any late nonrecord use (2) with $U(\beta)\le e\ln(n/e)\le(d/2)\ln(2R)$ to get $\Psi\ll\ln R$. Since $R\to\infty$, the first term in the minimum defining $\Psi$ is too large. Consequently

~~~math
               c_j\ll j\exp(-c' H^{-1/3}\ln(1/H)).
~~~

In particular the nonrecords with $H\le\kappa(\ln\ln j/\ln j)^3$ have finite total third moment $\sum j^3 c_j$ for sufficiently small absolute $\kappa>0$, since their $c_j$ are $O(j^{-6})$.

More precisely, along **any** unbounded sequence of integers $N$ on which

~~~math
            \sum_{j\ge1}c_j\min(j,N)^3=O((\ln N)^4)
~~~

one necessarily has, still under failure,

~~~math
             \sum_{\substack{\sqrt N\le j\le N\\j\ \mathrm{record}}}
                              j^3c_j\gg(\ln N)^4 .
~~~

Indeed $T(j)\ll(\ln N)^4/j^3$ on this interval. By the tail comparison (7) there, the minimum rate $g_j$ is $O(T(j)+2^{-j/100})$, so $H\ll(\ln j)^4/j^3$ there by the pointwise comparison at the start of the proof. Thus nonrecords contribute $o(1)$ on this interval. On the other hand $T(i)\gg(\ln i/i)^3$ under failure. Sum $i^2(T(i)-T(N+1))$ from $\lceil\sqrt N\rceil$ to $\lfloor N^{3/4}\rfloor$. The first term gives $\gg(\ln N)^4$ and the subtracted term is $O(N^{9/4}T(N+1))=o(1)$. Interchanging the sums bounds the result by $\sum_{\sqrt N\le j\le N} j^3 c_j$.

This locates a contribution of the full critical order at the degrees of records whenever the normalized third difference stays bounded along a sequence. It does not give the required upper bound on that contribution.
