# The volume lost at the neutral boundary of binary sums

The outer part of the neutral projection is accessible to a binary word but has too few words to support a typical **distinct** reading. This difference forces a strict gain over the dimension term in the [two-row problem](two-adjacent-binary-rows-at-arbitrary-stride.md#lower-bounds-in-the-prime-cycle) when almost all conjugates are on the unit circle. For a rate bounded below and $r=o(d)$, where $r$ counts the conjugates off the circle, the gain is exponential in the degree. It also multiplies the full index of the sum of the two orders as additive lattices.

## The gain for two rows

Let $\theta$ be a nontorsion algebraic unit of degree $d$, with $b>0$ conjugates on the unit circle and $r=d-b$. Count both members of each conjugate pair. Put $F=\mathbb Q(\theta)$, $L=\mathbb Z[\theta]$ and

~~~math
     A_m=\sum_{j=0}^{m-1}\{0,\theta^j\},\qquad
     S_m=\ln |A_m|,\qquad \sigma=\lim_{m\to\infty} S_m/m .
~~~

The limit exists by subadditivity. Suppose $`0<\sigma\le1/50`$. For any $\beta\in F^\times$ with $`|\tau\beta|=1`$ whenever $`|\tau\theta|=1`$, write $`M_\beta=[L+\beta L:L]`$. No condition on quotients of conjugates is needed.

**Theorem.** With an absolute implicit constant,

~~~math
 \boxed{\begin{aligned}
    \liminf_{m\to\infty}\ln\frac{|A_m+\beta A_m|}{M_\beta|A_m|}
       &\ge b\ln\left(1+\frac1{1-3\sigma^2/\pi}\right)
                         -O\big(r\ln(ed/r)\big)
       \\ &\ge d\ln2+\frac{3}{2\pi}d\sigma^2-O\big(r\ln(ed/r)\big).
 \end{aligned}}                                                      \tag{1}
~~~

The estimate is uniform over $\beta$ for which the subgroup $L\cap\beta^{-1}L$ runs through a fixed finite list, with $\theta$ fixed. This includes **all integer shifts** $\beta=\alpha^j$ if $\alpha^Q=\theta$ for a unit $\alpha\in F$ and integer $Q\ge1$. In fact the subgroup then depends only on $j\bmod Q$.

For a Salem number $\theta$ with $H=\ln M(\theta)\le1/50$ we have $r=2$ and $\sigma=H$. The latter equality follows from the [all-width binary volume estimate (5)](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) and the embedding box upper bound $`S_m\le mH+d\ln(8m)`$ by norm packing. Consequently along any such sequence with $d\to\infty$,

~~~math
        \liminf_{m\to\infty}\ \inf_{j\in\mathbb Z}
                  \ln\frac{|A_m+\theta^j A_m|}{2^d |A_m|}
                      \ \ge\ \frac{3}{2\pi}dH^2-O(1).                 \tag{2}
~~~

Here $`M_{\theta^j}=1`$. The bounded error is proved below using independence of the neutral phases. We have $\ln d=o(dH^2)$ by the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution). The width limit comes first. This gives a lower term beyond the [leading degree estimate](../2026-12-20/the-degree-cost-of-an-ordinary-binary-overlap.md).

## An upper bound on the region containing almost all readings

Use real coordinates on the $b/2$ neutral planes, writing $`u_j`$ for the vector of the powers $(\tau\theta)^j$ on one member of each pair, with both real and imaginary parts multiplied by $\sqrt2$. Its length is $\sqrt b$. Use the corresponding linear projection divided by $m$, denoted by $`\pi_m`$. Write $`X_m(a)=\pi_m(a)-\sum_{j<m}u_j/(2m)`$ for the centered projection. All indices $`j<m`$ here start at zero.

The limiting law of the $`u_j`$ under ordinary averaging is denoted by $U$. This is the law given by Haar probability on the closure of the powers in the product of the circles, with the same real scaling. Indeed convergence on characters is geometric summation. The centered zonotopes $`m^{-1}\sum_{j<m}[-1/2,1/2]u_j`$ converge to the body $Z$ of support function

~~~math
               h_Z(v)=\tfrac12\mathbb E|\langle v,U\rangle|.
~~~

Convergence is uniform on the sphere by bounded Lipschitz constants. The covariance matrix is the identity by geometric summation at the distinct neutral conjugates. Thus $Z$ has interior.

Put $`\kappa_b=\mathop{\mathrm{vol}} B_2^b`$ for the unit ball volume and $`\mathop{\mathrm{vrad}}(K)=(\mathop{\mathrm{vol}}K/\kappa_b)^{1/b}`$. We show that for each sufficiently small $\epsilon>0$ there is a fixed centrally symmetric convex body $K$ with

~~~math
 \begin{aligned}
       &\#\{a\in A_m:X_m(a)\notin K\}\le |A_m|e^{-c_\epsilon m}
                             &&\text{for all large }m,
       \\ &\mathop{\mathrm{vrad}}(K)\le
           \frac1{\sqrt{2\pi}}\left(1-\frac{3\sigma^2}{\pi}
                          +O(1/b)\right)+\epsilon .
 \end{aligned}                                                       \tag{3}
~~~

The rate and starting length can depend on $\theta,\epsilon$. It suffices to work at $b\ge4$ since (1) at smaller $b$ follows after increasing its absolute constant, using at least one translate of $`A_m`$ in every coset for large $m$ as shown below.

For any $\lambda>0$ set $f(t)=\ln(2\cosh(t/2))$. For a unit vector $v$ there are at most

~~~math
        \exp\left(\sum_{j\lt m} f(\lambda\langle v,u_j\rangle)
                                            -m\lambda a\right)
~~~

binary words with centered scalar projection at least $a$. This is the exponential moment bound with **counting** measure on the words. The average of the sum converges uniformly in $v$ to $F(v)=\mathbb E f(\lambda\langle v,U\rangle)$. Every distinct reading has at least one word. Since $`S_m\ge m\sigma`$, we can take

~~~math
       K=\bigcap_{\|v\|=1}\left\{x:\langle v,x\rangle\le
                         \frac{F(v)-\sigma}{\lambda}+\epsilon\right\}.
~~~

This is symmetric and contains a ball since $f\ge\ln 2$. A fixed sufficiently fine net of directions with $\epsilon/2$ in the threshold proves the first line of (3) by the union bound, since $`\|X_m(a)\|\le\sqrt b/2`$ and $F$ is Lipschitz.

The volume radius is at most the spherical mean of the support function, by applying Brunn–Minkowski to averages of rotated copies and passing to the uniform rotation average. For a uniform $v$ on the sphere, conditional on $U$, the variable $t=\langle v,U\rangle$ has density

~~~math
       a_b(1-t^2/b)^{(b-3)/2}\ \ (|t|\le\sqrt b),\qquad
       a_b=\frac{\Gamma(b/2)}{\sqrt{\pi b}\,\Gamma((b-1)/2)}
                      =\frac{1+O(1/b)}{\sqrt{2\pi}}.
~~~

Its absolute first moment divided by two is $`a_b b/(b-1)`$. The identity $`f(\lambda t)=\lambda |t|/2+\ln(1+e^{-\lambda|t|})`$ and the density bound $`a_b`$ therefore give

~~~math
    \mathop{\mathrm{vrad}}(K)
          \le a_b\frac b{b-1}+
                  \frac{\pi^2 a_b}{6\lambda^2}-\frac{\sigma}{\lambda}
                  +\epsilon .
~~~

Here $`\int_0^\infty\ln(1+e^{-s})\,ds=\pi^2/12`$ by expanding the logarithm. Choose $`\lambda=\pi^2a_b/(3\sigma)`$, giving a decrease $`3\sigma^2/(2\pi^2 a_b)`$ and proving (3).

## A lower bound for the full projected volume

We prove

~~~math
             \mathop{\mathrm{vrad}}(Z)\ge
          \frac1{\sqrt{2\pi}}\exp\left(-O\left(
                            \frac rb\ln(ed/r)\right)\right).          \tag{4}
~~~

The projection can have many exact arithmetic relations. We use the small number of off-circle conjugates to control repeated ratios, and weight tuples of columns by their squared determinant to handle ratios which are roots of unity.

Let $`U_1,\ldots,U_b`$ be independent samples of $U$ and $D$ the absolute determinant of the matrix of these columns. The zonotope volume formula and passage to the limit give $`\mathop{\mathrm{vol}} Z=\mathbb E D/b!`$. Indeed for finite $m$ an ordered tuple sampled with replacement contributes zero for any repeated index and otherwise each unordered determinant occurs $b!$ times. Isotropy gives $\mathbb E D^2=b!$ by expanding the determinant. Let $`\mathbb P_*`$ have density $D^2/b!$ with respect to the independent law. Jensen's inequality gives

~~~math
   \frac{\mathbb E D}{\sqrt{b!}}
     =\mathbb E_*\left(\frac{\sqrt{b!}}D\right)
     \ge\exp\left(-\tfrac12\mathbb E_*\ln(D^2/b!)\right).              \tag{5}
~~~

The tilted law gives zero probability to singular tuples.

Suppose $b-k$ columns have been exposed and let $P$ be the orthogonal projection onto their orthogonal complement. Under $`\mathbb P_*`$ the conditional law of the next column has density $W/k$ relative to $U$, where $`W=\|PU\|^2`$. In fact integrating the square determinant over the last $k$ columns gives $k!$ times the Gram determinant of the first $b-k$, by isotropy and projection. The same calculation for the next prefix gives the stated density. Thus the chain rule for the expected log density and Jensen's inequality give

~~~math
 \mathbb E_*\ln(D^2/b!)
   \le \sum_{k=1}^b\ln\left(1+
             \frac{\mathbb E_*\mathop{\mathrm{Var}}_U(W)}{k^2}\right). \tag{6}
~~~

Here the variance uses one independent column at the displayed $P$. Indeed the conditional mean of $W/k$ under the tilted law is $`\mathbb E_U W^2/k^2`$ and $`\mathbb E_U W=k`$.

### The two moments of the projection

For the projection at this stage,

~~~math
           \mathbb E_* P=\frac{k}{b}I,\qquad
           \mathbb E_*\bigwedge^2 P=\frac{k(k-1)}{b(b-1)}I .          \tag{7}
~~~

For clarity let $l=b-k$ and $`u=U_1\wedge\cdots\wedge U_l`$. Its second moment matrix under the original law is $l!I$ in the exterior basis, by the minor expansion and isotropy. The density on this prefix is $`\|u\|^2/(\binom bl\cdot l!)`$. For an exterior vector $v$ of degree $a=1$ or $2$,

~~~math
               \|u\|^2\langle v,(\bigwedge^a P)v\rangle
                            =\|u\wedge v\|^2 .
~~~

Averaging the right side under the original law gives $`l!\binom{b-a}{l}\|v\|^2`$ by the second moment matrix. Dividing gives (7), including the zero cases. These identities persist in any complex orthonormal basis after complexification.

Consequently for any complex matrix $A$ of trace zero,

~~~math
 \begin{aligned}
   \mathbb E_*|\mathop{\mathrm{tr}}(PA)|^2
      &=\mathbb E_*\mathop{\mathrm{tr}}(PAP A^*)
                    -\frac{k(k-1)}{b(b-1)}\|A\|_{\rm F}^2
      \\ &\le\frac{k(b-k)}{b(b-1)}\|A\|_{\rm F}^2 .
 \end{aligned} \tag{8}
~~~

Indeed the difference of the two trace expressions before averaging is the coefficient of $st$ in $`\mathop{\mathrm{tr}}\bigwedge^2(P(sA+tA^*))`$, by the formula for the second elementary symmetric function. Apply (7) to it. The inequality uses $`\|PAP\|_{\rm F}^2\le\|PA\|_{\rm F}^2`$ and the first moment in (7). Here the subscript denotes the Frobenius norm.

### Ratios with and without finite order

Use the unitary change from each real pair of coordinates $(x,y)$ to $((x+iy)/\sqrt2,(x-iy)/\sqrt2)$. Write $`z_1,\ldots,z_b`$ for the neutral conjugates. The columns along the original orbit now have entries $`z_i^j`$. For each ratio $t\ne1$ let $`A_t`$ have entry one at $(i,l)$ if $`z_i/z_l=t`$, and zero elsewhere. Orthogonality of distinct frequencies in the time average gives

~~~math
            \mathop{\mathrm{Var}}_U(W)
                  =\sum_{t\ne1}|\mathop{\mathrm{tr}}(PA_t)|^2 .          \tag{9}
~~~

For $t$ of infinite order there is an automorphism of the splitting field sending $t$ off the circle. Otherwise the unit $t$ would be a root of unity by Kronecker's theorem. Apply the same automorphism to every pair giving $t$. One of its images has to be among the $r$ off-circle conjugates. Each image in one position determines the other, so there are at most $2r$ pairs for this $t$. Cauchy–Schwarz on each set of entries bounds their total contribution in (9) by $`2r\|P\|_{\rm F}^2=2rk`$ for every $P$.

Each class of conjugates modulo roots of unity has size at most $r$. Indeed send one member to an off-circle conjugate. All members then move off the circle. Thus the matrices for finite-order ratios other than one have total squared Frobenius norm at most $b(r-1)$. Their total expected contribution in (9) is at most $kr$ by (8).

Consequently (6) is at most

~~~math
      \sum_{k=1}^b\ln(1+3r/k)
           =\ln\binom{b+3r}b\ll r\ln(ed/r).
~~~

By (5), $`\mathop{\mathrm{vol}} Z\ge (b!)^{-1/2}\exp(-O(r\ln(ed/r)))`$. Stirling's formula for $b!$ and $`\kappa_b`$ proves (4), since $\ln(2b)\ll r\ln(ed/r)$.

## Adding the second row in every residue class

Let $J=L\cap\beta^{-1}L$. This is an ideal of $L$ with $`[L:J]=M_\beta`$. In every coset of $J$, the centered projections of the binary readings form a net in $Z$ of mesh tending to zero. Indeed the image of $\theta$ acts invertibly in the finite quotient. Reserve a fixed number of initial positions sufficient to attain every residue by binary sums. This is possible by repeating the period of the powers enough times to realize arbitrary multiples of the generating powers. On all other positions approximate any point of $Z$ by real coefficients using the converging zonotopes. Rounding the coefficients independently to bits with the prescribed means incurs expected squared projection error at most $b/(4m)$. Fix a choice with at most this error and use the reserved positions to correct the residue, at cost $`O_{\theta,J}(1/m)`$ in the projection. This proves the claim. Multiplication by $\beta$ acts on the neutral planes by rotations, so the corresponding projections of the second row form nets in a rotated copy of $Z$ of the same volume.

Keep the subset $`A\subset A_m`$ of the first row in (3). For each of the $`M_\beta`$ cosets let $D'$ be the second row $`\beta A_m`$ restricted to that input coset before multiplication. The sets $A+D'$ for distinct cosets are disjoint modulo $L$. The [projected net inequality (4)](../2026-12-21/the-neutral-gain-in-an-overlap-of-two-ordinary-binary-sums.md#growth-from-a-projected-net) gives

~~~math
   \frac{|A+D'|}{|A|}\ \ge
          \ (1-o(1))\left(1+
               \frac{\mathop{\mathrm{vrad}}(Z)}{\mathop{\mathrm{vrad}}(K)}\right)^b .
~~~

Indeed take its smoothing parameter to be the square root of the mesh in units of $K$, which tends to zero. Independent translations for the two projections are allowed there. The errors are uniform over a finite list of $J$ and all the rotations. Sum over cosets and use $`|A|/|A_m|\to1`$. Sending $\epsilon$ to zero in (3) and using (4) gives the first inequality of (1), since $\ln(1+e^x)$ is 1-Lipschitz and the $O(1/b)$ in (3) costs only $O(1)$ after multiplication by $b$. For the second, use $\ln(1+1/(1-t))\ge\ln2+t/2$ for $`0\le t<1`$ and absorb the missing $r$ dimensions in the error.

## The bounded loss for Salem numbers

In this case one neutral root from each conjugate pair forms a multiplicatively independent list. Given a product relation, send one chosen root to the expanding real root by a Galois automorphism. Its inverse maps to the contracting root. All other members of the list stay on the circle. Taking absolute values makes the chosen exponent zero. Repeat for each root. Thus in the limiting law $U$ the phases are independent and uniform, by character averages.

For a real unit vector $v$ group its coordinates into complex numbers $`c_i`$ with $`\sum_i|c_i|^2=1`$. Write $`\xi_i`$ for independent uniform points of the circle. By rotational invariance and [Sawa's sharp inequality for the first absolute moment](https://doi.org/10.4064/sm-81-1-107-126),

~~~math
      h_Z(v)=\frac{\sqrt2}{\pi}\mathbb E\left|\sum_i c_i\xi_i\right|
                  \ge \frac{\sqrt2}{\pi}\frac{\sqrt\pi}{2}
                  =\frac1{\sqrt{2\pi}}.
~~~

Hence $Z$ contains the ball of this radius. Substituting the resulting volume radius directly in the net argument, with $\sigma=H$ and $b=d-2$, costs only $O(1)$ in the logarithm from (3) and the two missing dimensions. This proves (2), uniformly in the shift.

## What a bounded two-row ratio must pay in the prime cycle

Fix $Q\ge2$ and take the [prime window](residue-saturation-of-every-long-binary-row.md#the-prime-window) with $m/200\le S\le m/100$ and $`T_1=O(1)`$. Thus $B$ is the binary row on $x^{Qi}$, $`S=\ln|B|`$, $`T_j=\ln(|B+x^jB|/|B|)`$ and the prime has $2Qm$ bits. The finite list there gives at each large $m$ a lift $\alpha$ of $x$, with $\theta=\alpha^Q$ of the same degree and $\sigma=Q\ln M(\alpha)\in[1/200,1/100)$. Use $`M_j=[L+\alpha^j L:L]`$ and $`P_j=\sum_\tau\ln(1+|\tau\alpha|^j)`$.

Whenever $b>0$, uniformly for integers $`|j|\le m/10`$, we have

~~~math
 \boxed{\displaystyle
       T_j\ge \ln M_j+d\ln2+\frac{3}{2\pi}d(S/m)^2
                     -O\big(r\ln(ed/r)\big)-o(1).}                   \tag{10}
~~~

Indeed the partitions transfer to the lift by the norm bound in the prime window. Each neutral conjugate of $\theta$ comes from a neutral conjugate of $\alpha$. Apply (1) uniformly in $j$ on each of the finitely many lifts. For a fixed lift $S/m=\sigma+o(1)$, which proves (10). The implicit constant on the $r$ term is absolute. Only the vanishing error can depend on the stride and the bound on $`T_1`$.

For example, take a sequence of strides $Q\to\infty$ with one fixed admissible lift per stride, and suppose $r=o(d)$. Then $d\to\infty$ by $`0<\ln M(\alpha)<1/(100Q)`$ and finiteness in bounded degree. At each stride take the lower limit as $m\to\infty$ along prime inputs using that lift. For $j=1$ the lower bound becomes

~~~math
       \liminf_{m\to\infty}(T_1-\ln M_1-P_1)
                 \ge \left(\frac{3}{80000\pi}-o(1)\right)d .
~~~

Indeed $`P_1\le d\ln2+\ln M(\alpha)`$, and the $o(1)$ here concerns the subsequent limit in $Q$. This includes Salem lifts. Thus in this regime the order and the product of the archimedean factors alone underestimate the actual ratio by a factor exponential in $d$.

The lower bound can still be a constant in $m$ at fixed $Q$ and fixed lift. Proving unbounded growth with $m$ at one fixed stride remains open.
