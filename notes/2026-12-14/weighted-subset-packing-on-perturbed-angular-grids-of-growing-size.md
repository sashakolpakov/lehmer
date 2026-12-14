# Weighted subset packing on perturbed angular grids of growing size

Choose $s$ distinct expanding conjugates of one algebraic unit, allowing $s$ to grow. Suppose they can be ordered as

```math
 z_j=A\omega^j e^{\epsilon_j},\qquad \omega=e^{2\pi i/s},\quad
 0\le j\lt s,\qquad h=\ln|A|>0,\quad H_0=sh .
```

Write $\widehat\epsilon(k)=s^{-1}\sum_j\epsilon_j\omega^{-jk}$ and $\eta=\sum_k|\widehat\epsilon(k)|$. Along **any** sequence with $H_0\to0$ and $\eta/h\to0$, the limiting fraction of original positions on which all subset-sum fibers have total weight at most one satisfies

```math
                       \liminf\frac{\rho}{H_0}\ge\frac1{\ln(3/2)}.       \tag{1}
```

A subset has weight $2^{-|S|}$, including the empty subset. The mask is periodic on the original powers. The total log expansion of the chosen roots is $H_0(1+o(1))$ since $\max_j|\epsilon_j|\le\eta$. For example $\sqrt s\max_j|\epsilon_j|=o(h)$ suffices by Parseval and Cauchy–Schwarz. The Fourier condition also permits smooth angular and radial distortions of size $o(h)$ independently of $s$.

If $\eta\le\kappa h$ for some fixed $\kappa<1$ and $H_0\to0$, one obtains masks on which **all** ordinary binary sums are distinct, of density at least $(1-\kappa-o(1))H_0/\ln 2$. Both results hold without assumptions on the other conjugates or their number. They apply to an unbounded number of comparably expanding places even if each fixed collection accounts for a vanishing share of $H_0$. The unit's full logarithmic Mahler measure $H$ still bounds $\rho$ above by $H/\ln(3/2)$, from the total weight and the embedding-box count. [Fixed-dimensional packing and its volume upper bound](../2026-12-13/how-much-weighted-subset-growth-a-bounded-number-of-expanding-places-can-capture.md)

## A matrix criterion on the given powers

Let $B$ represent multiplication by $(z_j^s)_j$ in the basis consisting of the evaluation vectors of $1,T,\ldots,T^{s-1}$ at the chosen roots. It is invertible by Vandermonde independence. A block using sites $st+k$ with $0\le k<s$ is represented in this basis by $\sum_t B^t v_t$, with each $`v_t\in\{0,1\}^s`$. All norms below are the maximum norm and its induced matrix norm.

Choose integers $0\le t_1<\dots<t_m<b$ and positive integer weights $w_i$ such that each integer subset-sum fiber has total weight at most one. For a norm-one real projection $\ell:\mathbb C\to\mathbb R$, applied entrywise, put
```math
 E=\sum_i\|\ell(B^{t_i})-w_i I\|,\qquad U=\sum_i\|B^{t_i}\|,
 \qquad \theta=\|B^{-b}\|.
```
If $\theta<1$ and $E+U\theta/(1-\theta)<1/2$, the $sm$ chosen sites in each period of $sb$ form a passing mask. To see this, normalize the target by dividing by its latest period power. Earlier blocks now contribute at most $U\theta/(1-\theta)$. Thus in each of the $s$ coordinates the projected target determines the integer subtotal of the latest block by rounding. As the coordinate choices are disjoint, their total weight for the specified subtotals is at most the product of their scalar fiber masses, at most one. Condition on each individual current choice and continue with its exact residual target. This proves the full weighted bound at every finite width by induction, including masks restricted to parts of periods. Averaging translations places at least $\lceil am/b\rceil$ passing positions in each width $a$.

For the simpler dissociation test take just the full group of $s$ consecutive sites $0,\ldots,s-1$ per period $sb$. The sufficient condition is $`\|B^{-b}\|\le1/2`$. A nonzero difference in the latest differing group has maximum norm one, and the sum of earlier group differences has norm bounded by a *finite* geometric sum strictly below one.

## A dimension-independent estimate for the matrix

Transform evaluation vectors by the inverse discrete Fourier transform, so evaluation of $1$ is the first coordinate vector. Multiplication by $(z_j)_j$ now has matrix $AS e^G$, where $S$ is the cyclic shift by one coordinate and $G$ is convolution by $\widehat\epsilon$. The two matrices commute, $S^s=I$, and $`\|G\|\le\eta`$. Write $V$ for the column matrix of the first $s$ powers in these coordinates. Its column $k$ is $A^k e^{kG}e_k$. Consequently

```math
 V=(I+E_0)\mathop{\mathrm{diag}}(A^k),\qquad
 \|E_0\|\le e^{s\eta}-1=:\Delta .
```

Indeed the error applied to a vector is the sum over $l\ge1$ of $`G^l\mathop{\mathrm{diag}}(k^l)/l!`$ applied to that vector. This simultaneous column estimate removes a factor $s$ from the error bound. For $\Delta<1$ put $C=e^{H_0}(1+\Delta)/(1-\Delta)$. Then $`\|V\|\|V^{-1}\|\le C`$. Since $B=A^s V^{-1}e^{sG}V$, for all $t\ge0$,

```math
 \|B^t-A^{st}I\|\le C e^{tH_0}(e^{st\eta}-1),\qquad
 \|B^{-t}\|\le C e^{-st(h-\eta)}.                                     \tag{2}
```

In the case $\eta\le\kappa h$, one has $C=1+o(1)$. Taking $b=\lceil\ln(2C)/(s(h-\eta))\rceil$ in the consecutive group test gives the claimed dissociated density $1/b$.

For (1), fix a large $m$ and the finite integer packing with distinct weights $1\le w_i\le P$, where $\ln P=m\ln(3/2)+O(1)$. Take the central scalar radix $A^s$ of logarithmic modulus $H_0$. The single-radix sampling argument, with $m$ fixed and $H_0\to0$, supplies a norm-one projection $\ell$ and distinct exponents $t_i$ with $|A^{st_i}|\le3P$ and $|\ell(A^{st_i})-w_i|=o_m(1)$. Explicitly one can progress in steps of some $q\le\lceil H_0^{-1/2}\rceil$ with $|(A^s)^q-1|=O(\sqrt{H_0})$, rotate the last point of modulus at least $2P$ into the positive real axis and use the first crossings of the finitely many levels. Reindex the weights to sort the exponents. [Finite packing and the scalar projection](packing-weighted-subset-sums-at-the-counting-limit-for-small-radices.md#a-finite-packing-in-a-prime-cyclic-group)

Set $b=\lceil\ln(128mP)/H_0\rceil$. All samples lie below $b$. At fixed $m$, $t_iH_0\le\ln(3P)$, $s t_i\eta=o_m(1)$ and $C=1+o(1)$. By (2), $E=o_m(1)$, $U\le(3+o(1))mP$, and $\theta\le(1+o_m(1))/(128mP)$. These bounds give strict slack in the matrix criterion. The mask density is $m/b$, so the lower limit in (1) is at least $m/\ln(128mP)$. Letting $m\to\infty$ proves the assertion.

The same strict margin certifies a fixed positive observation radius in the selected evaluations for each fixed tuple. Omit finitely many initial periods so that the inverse power at every tested period sends that radius below the unused margin in the basis norm. This follows from $`\|B^{-b}\|<1`$; conversion between physical and basis coordinates costs a fixed factor for that tuple. The preceding induction then applies to all sums in one observation ball. If the grid is closed under complex conjugation, the endpoint box in the $s$ real coordinates can be covered by $O_z(\exp(a\sum_j\ln|z_j|))$ fixed-radius balls at width $a$. Hence for that observation problem (1) is sharp to first order even when the remaining conjugates carry additional expansion. At a prime whose complete signed partition at the original short prefix lifts to the native unit, every exact-mask certificate above transfers to the same original positions. [Every-prime short-prefix lifting](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

## An explicit perturbation threshold for weighted masks

If the selected grid is closed under conjugation, $\eta\le10^{-4}h$ and $H_0\to0$, then
```math
                    \liminf\frac{\rho}{H_0}\ge\frac{10}{\ln 640}>1.547 .
```
At any fixed positive observation radius the volume bound for pairwise separated binary sums on this grid gives a coefficient at most $(1+10^{-4})/\ln2$, strictly below this weighted coefficient. Closure under conjugation makes $\prod_jz_j$ real. Replacing $A$ by $`A\exp(i\mathop{\mathrm{Im}}\widehat\epsilon(0))`$ therefore makes $A^s$ real. The Fourier norm can only fall, as this removes the imaginary part of its mean coefficient.

Use the ten positive integer labels $1,2,3,5,8,13,21,34,55,89$. They satisfy the full weighted cap at every integer target. In the infinite Fibonacci list starting $1,2$, if $w_k\le y<w_{k+1}$, a representation of $y>0$ must use $w_k$ or $w_{k-1}$: the sum up to $k-2$ is $w_k-2$ for $k\ge2$. Split according to whether $w_k$ is present. Both branches require a site of weight $1/2$, and induction on the number of available sites gives total weight at most one, with the case $k=1$ immediate. This applies to any restriction of the list.

Choose $t_i$ to be the largest nonnegative even integer with $e^{t_iH_0}\le w_i$ and take $b=\lceil\ln(640)/H_0\rceil$. The exponents are distinct for small $H_0$. Their undeformed labels differ from $w_i$ by at most $w_i(1-e^{-2H_0})$. In the real projection the additional matrix error from (2) is at most $(1+o(1))w_i(89^{1/10000}-1)$. The weights sum to $231$, so $\limsup E<0.116$, $\limsup U<232$ and $\limsup\theta<1/639$; here $89^{1/10000}<1.0005$ and $640^{9999/10000}>639$. The matrix criterion applies since $0.116+232/638<1/2$. This permits a fixed relative perturbation at every growing dimension.

## A family with genuinely perturbed grids and no torsion ratios

For each $s\ge2$ and arbitrarily large positive integers $N$ one can take an irreducible specialization of the monic unit polynomial
```math
          F_{N,s}(T)=(T^s-1)^2+NT(T^s-1)-T .                            \tag{3}
```
As a polynomial in $N,T$ it is irreducible even over $\mathbb C$, being linear in $N$ with coprime coefficient polynomials in $T$. It is monic in $T$, so the integral form of Hilbert irreducibility gives the indicated positive specializations. For fixed $s$ discard finitely many further $N$. No two distinct roots then have torsion ratio. Indeed if their ratio is a root of unity $\zeta$, its degree is at most $(2s)^2$, so only finitely many $\zeta$ are candidates. The rational function
```math
                   N=\frac1{T^s-1}-\frac{T^s-1}{T}
```
has no nontrivial symmetry $T\mapsto\zeta T$. The nonzero finite poles force $\zeta^s=1$, and its second term then forces $\zeta=1$. For each $\zeta\ne1$ equality of the two rational functions at a common preimage gives only finitely many $T$ and hence $N$. [Quantitative Hilbert irreducibility for integer specializations](https://arxiv.org/abs/1602.00314)

For $N\ge8$, the $s$ selected roots in (3) have central radix $A=(1+1/N)^{1/s}$ and $\eta\le16/(sN^3)$, uniformly in $s$. To check this, set $u=\omega^{-j}$ and solve
```math
 y=\frac1N-\frac{u y^2}{N(1+y)^{1/s}},
 \qquad z_j=\omega^j(1+y)^{1/s}.
```
Use the principal branch in $|y-1/N|\le4/N^3$. On the boundary, uniformly for $|u|\le2$, the correction on the right has modulus below $4/N^3$, since $|1+y|\ge1$ and $|y|\le(1+4/N^2)/N$. Rouché gives a single simple root in the disk, depending holomorphically on $u$. The analytic function $f(u)=s^{-1}(\log(1+y(u))-\log(1+1/N))$ has absolute value at most $4/(sN^3)$ there by integration along a straight segment in the right half-plane $\Re(1+y)\ge1$. Its Taylor coefficients have sum of absolute values at most $8/(sN^3)$ by Cauchy's estimate at radius two. Sampling $f$ at the $s$ roots of unity only groups these coefficients by their indices modulo $s$. This proves the stated Fourier bound with room to spare. The roots are distinct because their argument errors are less than $4/(sN^3)$ and their central angles are separated by $2\pi/s$.

Thus $H_0=\ln(1+1/N)$ and $\eta/h=O(N^{-2})$ at arbitrary growing $s$. These conjugates are closed under conjugation. The sharp density from their fixed-radius observations alone is $(1+o(1))\ln(1+1/N)/\ln(3/2)$. The other roots of (3) are unrestricted by this example. In particular, it does not give a sequence with total Mahler measure tending to one.

For $s=5$, $N=24$, the following exact PARI/GP calculation checks irreducibility, absence of torsion ratios, and the dissociation criterion on five consecutive sites per 95 powers. Put $r=16/N^3$, so $s\eta\le r$. Then $C\le(25/24)/(1-2r)$ by $e^r\le1/(1-r)$, and (2) bounds $`\|B^{-19}\|`$ by $Q$ below.

```gp
s=5; N=24; F=(x^s-1)^2+N*x*(x^s-1)-x;
check(b)=if(!b,error("failed check"));
check(polisirreducible(F));
R=polresultant(F,subst(F,x,x*y),x)/(y-1)^(2*s);
check(poldegree(R)==90);
factors=Vec(factor(R)[,1]);
check(!sum(i=1,#factors,poliscyclo(factors[i])>0));
r=16/N^3; Q=(25/24)*(24/25)^19/((1-2*r)*(1-19*r));
check(Q==2604952689160711180564612251648/5299734766595065593719482421875);
check(2*Q<1);
```
