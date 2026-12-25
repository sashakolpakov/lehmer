# Full-length binary readings and reduction at every prime

## What transfers

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit of degree $d$. Let $H=\ln M(P)$ tend to zero. For a complex root $\alpha$ and a root $x$ modulo a prime $p$, compare the two readings of the **same** word of $m$ independent fair bits,

~~~math
            Y=\sum_{i=0}^{m-1}b_i\alpha^i,\qquad
            Z=\sum_{i=0}^{m-1}b_i x^i\ \bmod p .
~~~

Write $W$ for log support, Shannon entropy, collision entropy or negative log of the largest atom, using natural logs. We will choose one width $n$ from $P$ alone. All subsequent estimates hold at **every** $m\ge n$ and **every** prime $p>2^{m-1}$ with a root $x$ of $P$. This includes the full word $m=\lceil\log_2 p\rceil$ whenever $p>2^{n-1}$. The order of $x$ is automatically at least $m$.

Put $T=H^{-1/3}\ln(1/H)$. Fix $0<\theta<1$. The width below satisfies

~~~math
               dT/H\ll_\theta n\ll_\theta d\ln d/H .                 \tag{1}
~~~

In particular, $n/d\to\infty$. With constants allowed to depend on $\theta$,

~~~math
 \boxed{\begin{aligned}
    0\le W(Y)-W(Z)&\ll m(1+m/d)e^{-c m/d},
    \\ (1-o(1))mH\le W(Z)&\le W(Y)
              \le mH+\frac{nH}{2\theta}+o(mH).
 \end{aligned}}                                                     \tag{2}
~~~

For Shannon and collision entropy the first upper bound can be replaced by $O(d\exp(-c_0\exp(c m/d)))$ for absolute $c_0>0$. Thus $W(Z)\sim mH$ uniformly once $m/n\to\infty$. The comparison requires neither a minimizing multiplier nor a degree record. The maximum number of distinct values of $Y$ at a single value of $Z$ is bounded by the exponential of the first upper bound in (2).

There is also an exact coding statement at width $n$. Rounded evaluations in the **closed unit disk** recover the entire algebraic partition and hence the modular sum. This remains true after arbitrary deletion of a prescribed number of coordinates. For Salem polynomials one can discard both real roots. Conversely the residue alone recovers the same partition under the explicit test in (6) below. Outside that test, (2) bounds the information lost. This extends the [short binary readings](negative-weights-after-deleting-the-largest-terms.md#integer-readings-of-binary-words-that-survive-erasures) to lengths where distinct binary words can represent the same algebraic sum.

## A lattice comparison at a specified polynomial

This part works without a small measure assumption. Let $m\ge d$. For $j\ge0$ write $D(j)$ for the log volume of the coefficient vectors of $P,XP,\ldots,X^{j-1}P$, with $D(0)=0$. Set

~~~math
                      u=\frac{\ln p-D(m-1)}d .
~~~

For $u\ge1$ the following two bounds hold, even with an arbitrary subset of the bits fixed.

~~~math
   \ln\max_z \#\{Y:Z=z\}\ll m(1+u)e^{-2u},                         \tag{3}
~~~

~~~math
   0\le W(Y)-W(Z)\le -d\ln(1-\exp(-c_0 e^{2u}))
       \quad\text{for Shannon and collision entropy}.               \tag{4}
~~~

The first line counts different algebraic values, with no word multiplicities. It also bounds the loss for log support and negative log peak. The second line uses the [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice), with $c_0=1/(4\pi\mathrm e)$.

### The minimum volume per rank

Use the free abelian group $\mathcal R=\mathbb Z[X]/(P)$ of rank $d$, with the Euclidean quotient metric of coefficient space of width $w\ge d$. That is, project orthogonally off all fitting real multiples of $P$. This is a lattice since the projection kernel is rational. Its log covolume is $-D(w-d)$, by completing the basis of fitting shifts with the first $d$ coordinate vectors, a unimodular basis by monic division. The kernel $\Gamma$ in $\mathcal R$ of evaluation at $x$ has index $p$. Both zero paddings from width $w$ to $w+1$ induce contractions. They act on remainders by the identity and by multiplication by $X$. This uses the same two contractions as the [weighted projection method](../2026-12-19/lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#one-polynomial-at-consecutive-widths).

Here irreducibility allows a direct estimate. At width $m$ let $\mu$ be the minimum of log covolume divided by rank over nonzero sublattices of $\Gamma$. A minimum exists by discreteness in each exterior power. If $L$ attains it and has rank $k$, then

~~~math
             \boxed{\displaystyle
                d\mu\ge\ln p-D(m-k)\ge d u .}                         \tag{5}
~~~

Indeed the rational span of $L+XL+\cdots+X^iL$ grows strictly until full. A plateau would be a nonzero invariant subspace of the field $\mathbb Q[X]/(P)$ under $X$, hence the full field. Thus $i=d-k$ suffices. Use the metric of width $m+d-k$ throughout the target. Each map $X^i$ from the initial width to the target is a contraction by the two paddings.

When adjoining the next translate, let $B$ be the preimage in $L$ of the old real span. It is primitive. The orthogonal quotient of $L$ by $B$ has log covolume at most $`(k-\mathop{\mathrm{rank}} B)\mu`$ by minimality. Its image after projection off the old span therefore has at most this log volume. In the old span the enlarged lattice can only have smaller covolume. Adding over the successive rank gains gives an upper bound $d\mu$ for the log covolume of the final full-rank sublattice of $\Gamma$. The ambient log covolume is $\ln p-D(m-k)$. This proves (5), since $D$ is nondecreasing by the last coordinate of each new shift.

### Worst fibers and exact transfer

By (5), $e^{-u}\Gamma$ is weakly stable, meaning every sublattice has covolume at least one. Differences from one word in a fixed fiber give distinct lattice points for distinct algebraic readings, with norms at most $`\sqrt m\,e^{-u}`$ after scaling. Count these by the Gaussian bound with variance $c_0/(2u)$. The log count is at most $mu e^{-2u}/c_0-d\ln(1-e^{-2u})$, proving (3). Rank one in (5) already gives

~~~math
      \boxed{\displaystyle
       \ln p>D(m-1)+\tfrac d2\ln m
       \quad\Longrightarrow\quad
       [Z(b)=Z(b')]\ \Longleftrightarrow\ [Y(b)=Y(b')].}              \tag{6}
~~~

The exact implication uses the strict inequality even if $u<1$. Conversely equal algebraic readings always give equal residues by monic division.

### Shannon and collision entropy

Write $\pi$ for orthogonal projection to the remainder space, $v_i=\pi e_i$ for the coordinate projections and $\mu(y)$ for the probability of $Y=y$ in this Euclidean model. Equation (4) also holds for independent bits of arbitrary biases. For every real vector $a$ in this space,

~~~math
         \sum_i\langle a,v_i\rangle^2=\|a\|^2,\qquad
         \mathbb E\exp\langle a,Y-\mathbb EY\rangle
                                      \le e^{\|a\|^2/8}.
~~~

The second inequality follows by independence and the one-bit bound, obtained by integrating the second derivative of the log moment generating function, a variance at most $1/4$ for each bit. By Cauchy–Schwarz with opposite exponential tilts $a=2\gamma$ and $-a$,

~~~math
         \sum_y\sqrt{\mu(y)\mu(y+\gamma)}
                       \le e^{-\|\gamma\|^2/2}.
~~~

Indeed the bound before substitution is $`\exp(-\langle a,\gamma\rangle/2+\|a\|^2/8)`$. Within each residue the conditional Shannon entropy is at most twice the log sum of the square roots of its conditional probabilities, by Jensen. Average and apply Jensen again to bound the loss by

~~~math
   \ln\sum_z\left(\sum_{y\mapsto z}\sqrt{\mu(y)}\right)^2
       \le\ln\sum_{\gamma\in\Gamma} e^{-\|\gamma\|^2/2}.
~~~

In particular one can decode $Y$ by choosing the most probable value over the observed $Z$. Its error probability is at most the conditional entropy in nats, since in each class one minus the largest probability is at most its negative log, which is at most the entropy. Thus the error tends to zero if $c_0 e^{2u}-\ln d\to+\infty$. This only needs the scale $u=\frac12\ln\ln d+O(1)$ with a sufficiently large additive constant.

For collision entropy let $q(\gamma)=\Pr(Y-Y'=\gamma)$ with an independent copy $Y'$. We prove the relative bound $`q(\gamma)\le q(0)e^{-\|\gamma\|^2/2}`$. Write $a_i=2\Pr(b_i=1)\Pr(b_i=0)\le1/2$ and $s_i=\langle a,v_i\rangle$. Fourier inversion on the dual torus of the remainder lattice expresses $e^{\langle a,\gamma\rangle}q(\gamma)$ as a Fourier coefficient of the product of $1-a_i+a_i\cosh(s_i+it_i)$, where $t_i$ is the character angle at $v_i$. Each factor has modulus at most

~~~math
                   (1-a_i+a_i\cos t_i)+a_i(\cosh s_i-1).
~~~

Indeed write the factor as $1-2a_i+2a_i\cosh^2((s_i+it_i)/2)$ and take absolute values. Both terms of the bound are nonnegative. Omitting the untilted factors in a set $J$ increases the integral by at most a factor $\prod_{i\in J}(1-a_i)^{-1}$, since the omitted independent bit differences can all be zero. Expanding the product gives

~~~math
     \frac{e^{\langle a,\gamma\rangle}q(\gamma)}{q(0)}
        \le \prod_i\left(1+\frac{a_i}{1-a_i}(\cosh s_i-1)\right)
        \le\prod_i\cosh s_i\le e^{\|a\|^2/2}.
~~~

Take $a=\gamma$. The modular collision probability is $\sum_{\gamma\in\Gamma}q(\gamma)$, giving the same log Gaussian bound as for Shannon entropy. Applying the cited estimate to $e^{-u}\Gamma$ at scale $e^{-u}$ proves (4).

## Choosing the width and bounding the volume

For each root $z$ write $b_z=\max(1,|z|)$ and $a_z=\bar z/b_z^2$. For integers $v\ge1$ use the folded angular energy

~~~math
        r_v=e^{-1/v},\quad s_k=\sum_z a_z^k,\qquad
        F_v=\frac1d\sum_{k\ge1}\frac{r_v^k}{k}|s_k|^2
           =-\frac1d\sum_{z,w}\ln|1-r_v a_z\overline{a_w}|.
~~~

Define $n$ as the first integer $v\ge\lceil d/H\rceil$ with $vH\ge\theta d F_v$. We claim that $F=F_n$ satisfies

~~~math
        T\ll F\ll\ln d,\qquad
        0\le nH-\theta dF\lt H,\qquad
        \ln(n/d)=o(F).                                                \tag{7}
~~~

As in the [energy proof (3)–(4)](negative-weights-after-deleting-the-largest-terms.md#the-energy-used-in-the-proof), the discriminant gives $F_v\le\ln(2v)+2H+d/(2v)$. Also $T\ll\ln d$ and $F_{\lceil d/H\rceil}\gg T$. For the latter use the same [fine width bound (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md) at $N=\lceil dH^{-9}\rceil$, with $E_P(N)=D(N)-NH\gg dT$. In the [finite angular comparison (2)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#the-finite-test) use this $N$ as the large width and $k=K=\lceil d/H\rceil$. The ratio of the log widths relative to $d$ tends to nine. The quadratic maximum is bounded by $\tfrac12\sum_{j\le K}|s_j|^2/j\le \mathrm e dF_K/2$ and the other errors are $O(d)$. This gives the claimed lower bound.

The crossing therefore occurs strictly after the initial width, and by $d^2$ since $dH\gg\ln d$ follows from $T\ll\ln d$. Monotonicity of $F_v$ gives the error less than $H$. Finally $\ln(n/d)=\ln F+\ln(1/H)+O_\theta(1)=o(F)$, proving (7) and (1).

### One energy controls all later widths

For every $w\ge1$ we have

~~~math
               D(w)\le wH+\frac{dF}{2}+\frac{wd}{2n}.                \tag{8}
~~~

On the circle $|P(X)|=e^H\prod_z|1-a_zX|$. For $r=r_n$ use $|1-a_z X|\le r^{-1/2}|1-ra_z X|$. By Parseval the Gram matrix of the shifts is bounded above by the corresponding matrix for the contracted factors times $e^{2H}r^{-d}$. For clarity, the Gram determinant of $w$ shifts of $\prod_i(X-u_i)$, $|u_i|<1$, is at most $\prod_{i,j}|1-u_i\bar u_j|^{-1}$. Indeed for distinct nodes the rows of the evaluation matrix $(u_i^k)_{0\le k<w+d}$ annihilate the shifts. By complementary minors and Cauchy–Binet the Gram determinant of the shifts equals the Gram determinant of these rows divided by the squared Vandermonde of the nodes. The normalization follows from the monic triangular minor of the shifts. Extending the rows to infinitely many columns only increases their Gram determinant. The Cauchy determinant formula on $(1-u_i\bar u_j)^{-1}$ gives the stated bound. Repeated nodes follow by continuity. Taking $u_i=r\bar a_z$ gives log cost at most $dF$, proving (8).

### The full bit length

For $m\ge n$ we have $D(m)\ll_\theta mH$ by (7)–(8). Thus $u\gg m/d$ at every prime in the statement, and (3)–(4) give the first estimate in (2) and its refinement. If the order were $j<m$, the nonzero norm of $\alpha^j-1$ would be divisible by $p$ and at most $2^d e^{mH}<p$ for small $H$, impossible.

The [native binary atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) gives $W(Y)\ge (1-o(1))mH$ for fair bits since its function $I(H)$ is asymptotic to $H$. The losses above are $o(mH)$ since $m/d\ge n/d\gg_\theta T/H$. The [projection volume bound (9)](../2026-12-22/recovering-the-ordinary-binary-count-from-the-angular-sum.md#what-the-binary-collision-count-detects) gives

~~~math
       W(Y)\le D(m)+O(d\ln(2m/d)).
~~~

Here $d\ln(2m/d)=o(mH)$ uniformly by (7) and monotonicity of $\ln(2v)/v$ at large $v$. This proves (2).

## Erasures in the closed disk

Fix $0<\beta<1-\theta$. For any $m\ge n$ and word polynomial $B(X)=\sum_{i<m}b_iX^i$ use the readings

~~~math
     V_z(B)=
        \begin{cases}
             B(z),&|z|\le1,
             \\ z^{1-m}B(z),&|z|>1.
        \end{cases}
~~~

The second reading is the reversed word evaluated at $1/z$. In particular every reading has magnitude at most $m$. At $m=n$ quantize the real and imaginary parts separately on any translated grid of side

~~~math
              \lambda_z=\frac{e^{\beta F}|P'(z)|}
                                      {2d\, b_z^{d-1}} .             \tag{9}
~~~

Record the pair of integer cell indices using half-open intervals. An erasure deletes both parts at one root, counting conjugate roots separately.

**Theorem.** The retained cell indices give exactly the partition by $Y$ in either of the following cases, for sufficiently small $H$.

* Erase any $h\le c_{\theta,\beta}\sqrt{dF/\ln n}$ roots.
* Fix $0<\lambda<(1-\theta-\beta)/(3/2-\beta)$ and erase a uniformly random set of $h=\lfloor\lambda dF/\ln n\rfloor$ roots. The conclusion holds with probability at least $1-n^{-c_{\theta,\beta,\lambda}}$.

The event in the random case works simultaneously for all word pairs, all translations of the grids and all reductions. In particular the retained cell indices determine $Z$ and one value of $Z$ can arise from at most $\exp(O(n(1+n/d)e^{-cn/d}))$ vectors of indices by (3). In (6)'s range the partitions are identical. If one also records $Z$, the grid sides may be enlarged by $p^{1/(d-h)}$ while still recovering $Y$.

There is an extension to all $m\ge n$ on the same erasure event. Multiply (9) by

~~~math
    \exp\left(-\frac{(m-n)H+h\ln(m/n)}{d-h}\right).      \tag{10}
~~~

With these finer grids the same conclusions hold at length $m$, using the bound in (2) for that length. In particular at $m=\lceil\log_2p\rceil$ they apply to the full word. The additional precision in (10) matters when $m$ is much larger than $n$.

### A deterministic certificate

Write $r=r_n$ and define the real symmetric matrix and its row sums by

~~~math
       K_{zw}=-\ln|1-r a_z\overline{a_w}|,\qquad
       e_z=\sum_w K_{zw}.
~~~

It is positive semidefinite by the power series and $\sum_z e_z=dF$. The inequality $`b_z b_w|1-r a_z\overline{a_w}|\ge\sqrt r\,|z-w|`$ used in the energy proof, summed over $w\ne z$, gives

~~~math
   \ln\frac{d\, b_z^{d-1}}{|P'(z)|}
            \ge e_z-\ln(2n/d)-H-d/(2n).                              \tag{11}
~~~

Here $K_{zz}\le\ln(2n)$. For an erasure set $J$ of size $h<d$ put $L(0)=0$ and

~~~math
         L(h)=\frac h2\ln\frac{2\mathrm e^2 n(d^2+2ndF)}{h^2}
                   \quad(h>0).
~~~

It suffices for all the coding statements that

~~~math
  \boxed{\displaystyle
     \sum_{z\in J}e_z+L(h)+nH+
        (d-h)\big(\beta F+\ln(2n/d)+H+d/(2n)\big)\lt dF .}              \tag{12}
~~~

Indeed let $B$ now be a difference of two words with equal retained indices but distinct algebraic sums. Its norm satisfies

~~~math
    \nu\ln p\le\ln|\mathop{\mathrm{Res}}(P,B)|
                   =(m-1)H+\sum_{z}\ln|V_z(B)| ,
~~~

with $\nu=0$ in general and $\nu=1$ if their modular sums coincide. This uses the nonzero integral norm and divisibility by $p$ in the second case. On retained coordinates $|V_z(B)|$ is at most $\sqrt2$ times the grid side. Using (11), the total of the retained log terms is bounded by

~~~math
       -dF+\sum_{z\in J} e_z+
       (d-h)\big(\beta F+\ln(2n/d)+H+d/(2n)\big)
          -(m-n)H-h\ln(m/n)+\nu\ln p ,
~~~

where we allow the enlarged grids for $\nu=1$. On the deleted coordinates we claim

~~~math
             \sum_{z\in J}\ln |V_z(B)|
                 \le L(h)+h\ln(m/n) .                 \tag{13}
~~~

Together these contradict (12). Conversely, equality of algebraic readings implies the same cell at every root, and the same residue.

To prove (13) let $\rho_v$ be the sum of the Poisson densities of the points $r_v a_z$, $z\in J$, for normalized angular measure. Its integral is $h$. At $v=n$ use pointwise comparison with the full sum of these densities and Parseval to get

~~~math
       \int\rho_n^2\le d^2+2\sum_{k\ge1}r^{2k}|s_k|^2
                    \le d^2+2ndF .
~~~

Also $\int\rho_m^2\le(m/n)\int\rho_n^2$. Indeed each pair in the square integrates to the Poisson kernel with radius $r_v^2|a_z a_w|$ at the difference of the corresponding angles. For radii $e^{-x}\ge e^{-y}$ the ratio of the kernels is largest at angle zero, where it is $\coth(x/2)/\coth(y/2)\le y/x$ since $t\coth t$ increases. Here $x=2/m-\ln|a_z a_w|$ and $y=2/n-\ln|a_z a_w|$, so $y/x\le m/n$.

Put $\rho=\rho_m$. Write $`B^*(X)=X^{m-1}B(1/X)`$ and
$`G(\zeta)=|B(\zeta/r_m)|^2+|B^*(\zeta/r_m)|^2`$ on the unit circle. Parseval gives $\int G\le2m\mathrm e^2$. Subharmonicity of the log modulus and reality of the coefficients give $2\sum_J\ln |V_z(B)|\le\int\rho\ln G$. For $h>0$ apply Jensen separately to $G/(\rho/h)$ and $\rho/h$ under probability measure $\rho/h$ to get

~~~math
                 \int\rho\ln G\le h\ln\left(\int G\cdot
                                           \frac{\int\rho^2}{h^2}\right).
~~~

This proves (13). The use of the squared norm pays half the leading log cost of bounding each deleted evaluation separately.

### How many erasures pass the certificate

By positive semidefiniteness,

~~~math
    |e_z|\le\sqrt{K_{zz}dF}\le\sqrt{dF\ln(2n)}=o(d).
~~~

Consequently in the arbitrary case $\sum_J e_z\le O(c_{\theta,\beta})dF$ and $L(h)=O(h\ln n)=o(dF)$. Now (7) gives (12) upon taking $c_{\theta,\beta}$ small.

For random erasures, $K_{zw}\ge-\ln2$, so the absolute row sums are at most $e_z+2d\ln2=O(d)$. The operator norm is $O(d)$ and therefore $`\sum_z e_z^2\le\|K\|dF=O(d^2F)`$. For each sufficiently small fixed $\delta>0$,

~~~math
     \Pr\left(\sum_{z\in J}e_z> hF+\delta dF\right)
                             \le \exp(-c\delta^2 dF/h).               \tag{14}
~~~

Indeed put $v_z=e_z-F$. For $t=c'\delta/h$ we have $t\max |v_z|=o(1)$. The expectation of $\exp(t\sum_J v_z)$ is at most $(d^{-1}\sum_z\exp(tv_z))^h$ by the elementary symmetric mean inequality, which follows by averaging pairs of entries with their sum fixed. The last expression is at most $\exp(O(ht^2 dF))$ by the second moment bound. Markov's inequality gives (14) for small enough $c'$.

At this $h$ we have $\ln h\sim\ln d\sim\ln n$ by (7) and $L(h)=(h/2)\ln n+o(dF)$. On the complementary event in (14), the left side of (12) divided by $dF$ is at most

~~~math
       \theta+\beta+\delta+
             \lambda\left(\tfrac12+(1-\beta)F/\ln n\right)+o(1).
~~~

This is less than one for small enough $\delta$ by $F\le\ln n+O(1)$ and the stated range of $\lambda$. The failure probability is polynomially small in $n$.

## Scope of the transfer

At the chosen width the rounded vectors count the distinct algebraic sums, including all exact coincidences. The loss from that count to the ordinary prime count is $o(nH)$, and both log counts are of order $nH$. Thus erasure resistance alone does not give a uniform exponential rate. Such a proof would still need to exclude $H\to0$, or force growth of order $n$ from additional structure of the readings.
