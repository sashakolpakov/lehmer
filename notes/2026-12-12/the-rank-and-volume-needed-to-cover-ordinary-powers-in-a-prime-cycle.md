# The rank and volume needed to cover ordinary powers in a prime cycle

Fix a nontorsion algebraic unit $u$ of degree $d$ with $H=\log M(u)<2\log 2$. At a degree-one reduction $u\mapsto y\in\mathbb F_p$ let $m=\lfloor(\log_2p)/2\rfloor$, let $`W_m=\{1,y,\ldots,y^{m-1}\}`$, and let $S_m=A_m(y)$ consist of all its binary word sums. A translated generalized arithmetic progression of rank at most $r$ has the form $a+\sum_{j=1}^r[0,L_j-1]g_j$, where the intervals are integer intervals. Its presentation volume is $\prod_j L_j$. The minimum below is over presentations, including ones with coincident values. For $1\le r\le d$, write $V_r(E)$ for the smallest such volume containing $E$.

At every sufficiently large degree-one reduction of this fixed source,

```math
 \log V_r(W_m)=\log V_r(S_m)+O_u(\log(2m))
 =\left(1-\frac rd\right)\log p+\frac rd\,mH+O_u(\log(2m)).
```

The upper bound is achieved by a proper progression, meaning that its parameter tuples give distinct field elements. The constants and the onset of the bounds can depend on the source. For sources where every positive power of $u$ generates $\mathbb Q(u)$, there is a second conclusion. If a progression of rank $r<d$ contains even a fixed positive fraction $\delta$ of the generating positions, its volume is at least $c_{u,\delta}p^{1-r/d}$. Thus a bounded-rank inverse Littlewood–Offord statement with volume polynomial in $|S_m|$ cannot explain the small-measure families. The classical polynomial-concentration hypothesis and the exponential word sizes here are different quantitative regimes. [Nguyen and Vu, optimal inverse Littlewood–Offord theorems](https://doi.org/10.1016/j.aim.2011.01.005)

## A lower bound for covering the complete word

Use the order $O=\mathbb Z[u]$ with power basis $1,u,\ldots,u^{d-1}$. For each embedding $\sigma$ put $R_\sigma=m\max(1,|\sigma u|)^{m-1}$. Each real coordinate and each of the two coordinates at a complex place has this radius, giving product $V_0=m^d e^{(m-1)H}$. Put $\lambda=(p/V_0)^{1/d}$, which tends to infinity. At the given residue map a nonzero element of $O$ reducing to zero has absolute norm at least $p$.

There is a fixed integer $B$ depending only on $u$ such that the support with digits $0,\ldots,B$ has at least $\exp(mH-O_u(\log(2m)))$ distinct native values. Indeed the first and last $d$ power columns provide a real embedding box of radii bounded below by $c_u\max(1,|\sigma u|)^{m-d}$. Scale the allowable continuous coefficients by a sufficiently large fixed $B$. Rounding the quotient by the monic minimal polynomial realizes all order points in a smaller box, with bounded integer digits, and translates of a fixed fundamental cell cover its concentric half. This is the fixed-source lower volume estimate. [Power-basis boxes and rounding](a-fixed-power-expansion-test-on-macroscopic-subset-sums.md#volume-at-two-widths)

Take $h=\lfloor c_u\lambda\rfloor$ for a sufficiently small constant, also depending on $B$. Consider the native points

```math
 h s+\sum_{i=0}^{d-1}n_i u^i,\qquad s\in B A_m(u),\quad 0\le n_i\lt h.
```

They are distinct because the second terms give different classes modulo $hO$. The conjugate differences are bounded by $C_u hR_\sigma$, so all the points remain distinct modulo $p$ by the norm bound and the choice of $c_u$. If a progression of volume $V$ contains $S_m$, its difference progression is centered and still contains $S_m$ since $0\in S_m$. In particular every binary endpoint and each of the first $d$ powers has such a representation. The displayed points reduce into the difference progression with each side enlarged by $O_u(h)$, giving at most $O_u(h^r V)$ field values. Consequently

```math
 V\ \ge\ \lambda^{d-r}\exp(mH-O_u(\log(2m))).
```

If a translated progression contains only $W_m$, its differences contain $(y-1)y^i$ for every $0\le i<m-1$. For all sufficiently large primes $y\ne1$, since $u-1$ has fixed nonzero norm. Dividing the centered difference progression by $y-1$ and multiplying its side lengths by $m$ contains $S_{m-1}$ at a polynomial cost in volume. Applying the same argument at $m-1$ proves the lower bound for $W_m$.

## A proper progression of each rank

Scale the real embedding coordinates by $R_\sigma^{-1}$ and let $\Gamma$ be the resulting lattice of $O$. Its covolume is $c_u/V_0$. The reduction kernel $\Gamma_p$ has index $p$. Every nonzero kernel vector has Euclidean length at least $c_d\lambda$ by its norm. The corresponding lower bound for all nonzero vectors of $\Gamma$ is $c_d V_0^{-1/d}$. Minkowski's second theorem and the covolume of $\Gamma_p$ now give $d$ independent kernel vectors of length at most $C_u\lambda$.

Take the real span $E$ of the first $d-r$ such vectors, and write $L_0$ for their integer span. For $r=d$ use the zero subspace. The rank-$`(d-r)`$ lattice $\Gamma\cap E$ has covolume at least $c_d V_0^{-(d-r)/d}$ in $E$ by the shortest-vector bound. Hadamard's inequality gives $\det L_0\le C_u\lambda^{d-r}$. Therefore

```math
 [\Gamma\cap E:L_0]\le C_u p^{(d-r)/d}\lt p.
```

Since $L_0$ lies in the kernel, the image of $\Gamma\cap E$ in the group of order $p$ has order dividing this index. Thus the whole intersection lies in $\Gamma_p$. Orthogonal projection to $E^\perp$ gives a rank-$`r`$ lattice $\Gamma'$ through which reduction factors. Its covolume is $\det\Gamma/\det(\Gamma\cap E)$, so $1/\det\Gamma'\le C_u V_0\lambda^{d-r}$.

The normalized original power basis has lengths $O_u(1/m)$. Its projections generate $\Gamma'$, so this lattice has $r$ independent vectors of length $O_u(1/m)$. A lattice basis $b_1,\ldots,b_r$ adapted to the successive minima has each length $O_u(1/m)$ and $`\prod_i\|b_i\|\le C_r\det\Gamma'`$. For any lattice point in a fixed-radius ball, Cramer's rule bounds its $`i`$th integer basis coordinate by $`C_r/\|b_i\|`$. The resulting integer box contains the projected native endpoints, lies in a ball of bounded radius, and has volume $O_u(1/\det\Gamma')$ by Hadamard's inequality. [Tao and Vu, lattice bases and the discrete John theorem, Lemmas 3.35–3.36](https://math.bme.hu/~gabor/oktatas/SztoM/TaoVu.AddComb.pdf#page=161)

The projected kernel has covolume $\det\Gamma_p/\det(\Gamma\cap E)\ge c_u\lambda^r$ and has $r$ independent vectors of length at most $C_u\lambda$ from the original kernel vectors. Its first minimum is therefore at least $c_u'\lambda$, by completing a shortest vector to an independent tuple with those vectors and applying Hadamard's inequality. Since $\lambda\to\infty$, reduction is injective on the displayed basis box. This gives a proper progression of volume at most $C_u V_0\lambda^{d-r}$ and proves the asserted formula.

## Covering a positive fraction of the powers

Assume $\mathbb Q(u^q)=\mathbb Q(u)$ for every positive integer $q$ and fix $r<d$. Partition the exponent interval into blocks of a sufficiently large fixed length depending on $d,\delta$. Szemerédi's theorem shows that any subset of size at least $\delta m$ contains $d+1$ exponents $a,a+q,\ldots,a+dq$ with $q$ bounded in terms of $d,\delta$. Indeed one full block must have density at least $\delta/2$ for all large $m$. [Szemerédi’s arithmetic progression theorem](https://doi.org/10.4064/aa-27-1-199-245)

If the corresponding powers lie in a rank-$`r`$ progression, their $d$ consecutive differences are represented by vectors $z_0,\ldots,z_{d-1}\in\mathbb Z^r$ with coordinates of absolute value at most $L_j$. The differences equal $c(y^q)^i$ for $c=y^a(y^q-1)\ne0$. This last fact holds at all sufficiently large reductions since all relevant $q$ are bounded and $u^q-1$ has nonzero norm. Among the $(h+1)^d$ sums $\sum_i n_i z_i$ with $0\le n_i\le h$, there are at most $C_d h^r V$ different integer vectors. Taking $h=\lceil C_d' V^{1/(d-r)}\rceil$ gives a collision. Its coefficients yield a nonzero polynomial $Q$ of degree less than $d$, with coefficient bound $h$, satisfying $Q(y^q)=0$.

By the assumption on positive powers, $Q(u^q)\ne0$. Its norm is divisible by $p$ and has absolute value at most $(dh)^d e^{q(d-1)H}$. The bound on $q$ therefore gives $V\ge c_{u,\delta}p^{1-r/d}$, even for progressions chosen separately at each prime. In particular, if $V\le |S_m|^C$ along arbitrarily large reductions, the native embedding upper bound gives

```math
                          \frac rd\ge1-\frac{C H}{2\log 2}.
```

If the Mahler gap fails, primitive sources with the required field property can have arbitrarily small $H$ and unbounded $d$. Taking the prime limit for each fixed source first shows that a progression of volume polynomial in the binary support would have to use a fraction of the native degree tending to one, even to capture a fixed positive proportion of the generating positions. This identifies the rank obstruction in such an inverse argument. A degree-independent lower bound for $H$ is still missing. [Primitive sources generating their fields after every power](one-prescribed-power-of-a-slope-of-the-ordinary-subset-sum-grid.md#ordinary-witnesses-in-the-fixed-size-window)

## The shortest arithmetic progression at two widths

At rank one the constants can be made uniform in the native unit, even when its degree varies with the prime. Write $L_n=V_1(W_n)$. This is a finite cyclic statistic. Dilate the powers by each nonzero residue and take the shortest circular interval containing the resulting set, minimizing over the dilations. Suppose that $u$ has degree $d$, $n\ge2d+1$, $y\ne1$ and $\log p-(n-1)H>d\log(4d)+H$. Then

```math
 \log L_n=\left(1-\frac1d\right)\log p+\frac nd H
               +O\!\left(\sqrt d\,(\log(2d)+H)\right)
```

with an absolute implied constant. In particular, with the usual $m=\lfloor(\log_2p)/2\rfloor$ and $b=\lfloor\sqrt m\rfloor$, take any $y$ of order greater than $p^{1/3}$ with $|A_b(y)|\le e^{0.20 b}$. At every sufficiently large prime,

```math
   \frac{\log(L_{2m}/L_m)}{\log(p/L_m)}
        =(1+o(1))\frac{H}{2\log 2-H},
```

where $H$ is the log Mahler measure of the marked prefix factor and the error is uniform over these marks. Thus Lehmer's conjecture is equivalent to the existence of a fixed $\epsilon>0$ such that $L_{2m}/L_m\ge(p/L_m)^\epsilon$ for all sufficiently large primes and all these marks. The same equivalence holds if the test is required only on a density-one set of primes. Both interval lengths use only the powers themselves. A degree-independent positive exponent in this inequality remains unproved.

For the upper bound scale the real embedding coordinates of $O$ by the reciprocal of $R_\sigma=\max(1,|\sigma u|)^{n-1}$. The resulting order lattice $\Gamma$ has covolume $`2^{-r_2}\sqrt{|\mathop{\mathrm{disc}} P|}\,e^{-(n-1)H}`$, where $P$ is the monic minimal polynomial and $r_2$ is the number of complex places. The dual of its index-$`p`$ kernel $\Gamma_p$ has a nonzero vector $z$ of sup norm at most $\sqrt2(e^{(n-1)H}/p)^{1/d}$ by Minkowski's theorem applied to a cube. Pairing with any of the first $n$ powers gives absolute value at most $\sqrt2 d(e^{(n-1)H}/p)^{1/d}$. If the character defined by $z$ on $\Gamma/\Gamma_p$ were trivial, its pairings with the first $d$ powers would be integers of absolute value less than one. Their vanishing would force $z=0$. This nontrivial character therefore puts one dilation of $W_n$ in a circular interval of length at most $`1+2\sqrt2 d\,p^{1-1/d}e^{(n-1)H/d}`$.

For the reverse bound choose a minimizing affine change of coordinates, represented on the powers by integers $0\le a_j<L_n$ for $0\le j<n$. The $n-1$ differences $g_j=a_{j+1}-a_j$ satisfy $|g_j|<L_n$ and reduce to $cy^j$, with $c\ne0$ since $y\ne1$. Put $`U=\|P\|_1`$. If $UL_n\ge p$, then $\log L_n\ge\log p-\log U$, already at least the claimed main term up to $\log U$. Otherwise the recurrence given by $P$ modulo $p$ is an integer equality on every complete window of the differences. The integer-valued functional $\ell$ on the power basis given by $\ell(u^j)=g_j$ for $0\le j<d$ then has $\ell(u^j)=g_j$ for every $j<n-1$ and reduces on $O$ to $c$ times the marking.

Write $`\ell(x)=\mathop{\mathrm{Tr}}(t x)`$ for $t\in\mathbb Q(u)$. Given a conjugate $\theta$, write $P(T)/(T-\theta)=\sum_{j=0}^{d-1}c_j(\theta)T^j$, with $c_j(X)\in\mathbb Z[X]$ by synthetic division. For every window starting at $h$ one has

```math
        P'(\theta)t_\theta\theta^h
            =\sum_{j=0}^{d-1}c_j(\theta)g_{h+j}.
```

Indeed the polynomial on the left of the division vanishes at all conjugates other than $\theta$ after division, and its value at $\theta$ is $P'(\theta)$. At $h=0$ this gives $P'(u)t\in O$ for every functional integral on $O$. For $k$ in the reduction kernel, $`\mathop{\mathrm{Tr}}(tkO)\subset p\mathbb Z`$, so applying the same observation to $tk/p$ gives $P'(u)tk\in pO$. Multiplication by $P'(u)t$ modulo $p$ therefore has rank at most one. Its determinant is nonzero since $g_0$ reduces to $c\ne0$. The Smith normal form gives $p^{d-1}\mid |N(P'(u)t)|$.

Synthetic division from the leading term for $|\theta|\le1$ or from the constant term for $|\theta|\ge1$ gives $\sum_j|c_j(\theta)|\le dU$. Taking the first and last windows, at $h=0$ and $h=n-d-1$, gives

```math
      p^{d-1}e^{(n-d-1)H}
           \le |N(P'(u)t)|e^{(n-d-1)H}\le(dUL_n)^d .
```

To bound $U$, fix $|z|=1$, set $s=\lceil\sqrt d\rceil$ and $N=d+s$. Use the $d$ evaluation rows at the conjugates of $u$ on the monomials $1,T,\ldots,T^{N-1}$. Append evaluation at $z$ of the derivatives of orders $0$ through $s-1$, each divided by the factorial of its order. The confluent Vandermonde determinant has magnitude $`\sqrt{|\mathop{\mathrm{disc}}P|}\,|P(z)|^s`$, also when this vanishes. The conjugate rows have Euclidean lengths at most $\sqrt N\max(1,|\theta|)^{N-1}$ and the derivative row of order $j$ has length at most $\sqrt N N^j$. Hadamard's inequality and $`|\mathop{\mathrm{disc}}P|\ge1`$ give

```math
       s\log |P(z)|
           \le \tfrac12\bigl(N+s(s-1)\bigr)\log N+(N-1)H .
```

The coefficient bound $U\le(d+1)\sup_{|z|=1}|P(z)|$ now proves the stated error in both cases.

For the marked finite test, the prefix gives $d=O(\sqrt m)$, $0<H<0.204$ and $H\gg(\log(2m))^{-3}$. Thus $d^{3/2}(\log(2d)+H)=o(mH)$ uniformly. Applying the formula at $m$ and $2m$ and taking the ratio proves the estimate. Under failure of the conjecture one may fix a nontorsion unit of arbitrarily small positive $H$. At a positive proportion of primes in every sufficiently large dyad it has a high-order reduction, and the native embedding bound gives the prefix cap. The two interval estimates apply to that fixed unit directly, forcing the ratio below any prescribed positive constant. [Marked prefix, Dobrowolski bound and positive-proportion reductions](recovering-roots-in-a-number-field-from-two-ordinary-counts-at-one-prime.md#a-quantitative-finite-test-for-a-mahler-gap)
