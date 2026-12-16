# The relative trace of the cyclic collision value at the square torus

Let $`p`$ be an odd prime, $`a=(a_0,\ldots,a_{m-1})`$ a list in $`C_p`$, and $`h=(a,-a)`$. Assume $`H=h\cdot h\ne0`$ in $`\mathbb F_p`$. With $`q=e^{2\pi iz}`$ define

~~~math
 D(z)=\frac{\sum_{v\in(2\mathbb Z+1)^{2m},\ h\cdot v=0\bmod p}q^{\|v\|^2}}
                  {(\sum_{u\in2\mathbb Z+1}q^{u^2})^{2m}},\qquad D_0=D(i).
~~~

Write $`K_f=\mathbb Q(j(fi))`$ as a subfield of $`\mathbb R`$ in its indicated embedding, and put $`N=16p^2`$, $`N'=16p`$. There are $`p`$ relative embeddings of $`K_N`$ in $`\mathbb C`$ fixing $`K_{N'}`$. For **every** such list,

~~~math
 K_{N'}(D_0)=K_N,\qquad \operatorname{Tr}_{K_N/K_{N'}}D_0=1.
~~~

The value $`D_0`$ is the unique real image under these embeddings and strictly exceeds the modulus of each other image. Every other image has absolute value at most $`p^{-1/2}`$, uniformly in the length and entries of the list. When $`p\equiv3\pmod4`$ there is a second exact trace, $`\operatorname{Tr}_{K_N/K_{N'}}(D_0^2)=1/p`$. The fields lie in the real numbers in the chosen embedding, while their other embeddings may have complex image.

For the original list $`a_j=x^j`$, the condition $`H\ne0`$ holds whenever $`\operatorname{ord}_p(x)>2m`$ by the geometric-sum formula. If $`C`$ is the fair binary collision probability, then $`-\log C\le-\log D_0\le(1+2\cdot10^{-21})(-\log C)`$. A uniform exponential upper bound at this embedding remains open. [Square-torus comparison, rational model and CM field degrees](comparing-the-first-two-shells-and-a-fixed-value-of-the-cyclic-collision-theta-series.md#a-single-algebraic-value-at-the-square-torus)

## The relative embeddings are the points in one modular fiber

For $`f=N,N'`$, the residue field of the point $`P_f=[i]`$ on $`X_0(f)`$ equals $`K_f`$. Indeed the pair of $`j`$-invariants is $`(1728,j(fi))`$. A degree-$`f`$ isogeny from $`\mathbb C/\mathbb Z[i]`$ to $`\mathbb C/(\mathbb Z+fi\mathbb Z)`$ is multiplication by $`f`$ times a Gaussian unit, as follows by applying its lattice map to $`1,i`$ and comparing covolumes. All such isogenies define the same point modulo source automorphisms, so the geometric point over the given pair is unique. The class number of the target order gives $`[K_N:\mathbb Q]=8p(p-\chi_{-4}(p))`$ and $`[K_{N'}:\mathbb Q]=8(p-\chi_{-4}(p))`$. [CM field proof and references](comparing-the-first-two-shells-and-a-fixed-value-of-the-cyclic-collision-theta-series.md#a-single-algebraic-value-at-the-square-torus)

The natural projection $`X_0(N)\to X_0(N')`$ is defined over $`\mathbb Q`$ and takes $`P_N`$ to $`P_{N'}`$, so $`K_{N'}\subset K_N`$ and the relative degree is $`p`$. The subgroup index $`[\Gamma_0(N'):\Gamma_0(N)]=p`$ follows from the usual index formula, or reduction modulo $`p^2`$ in the lower-left entry. Representatives for the left cosets are

~~~math
 \gamma_k=\begin{pmatrix}1&0\\N'k&1\end{pmatrix},\qquad 0\le k<p.
~~~

Their classes are distinct since $`\gamma_k\gamma_l^{-1}\in\Gamma_0(N)`$ exactly when $`k=l\bmod p`$. The stabilizer of $`i`$ in $`\Gamma_0(N')`$ consists of $`\pm I`$, since the other elements in its $`\mathrm{SL}_2(\mathbb Z)`$ stabilizer have lower-left entry $`\pm1`$. Thus the $`p`$ geometric points $`[\gamma_k i]`$ are distinct and exhaust the fiber. The residue degree already accounts for all of them in characteristic zero. In particular the values $`D_k=D(\gamma_k i)`$, including multiplicities before proving primitivity, are exactly the relative images of $`D_0`$. Here $`D`$ is rational on $`X_0(N)`$, and its denominator has no zero at these points by the calculation below.

## The finite quadratic Fourier transform of the collision law

Use $`e_p(u)=\exp(2\pi i u/p)`$. For $`s\in\mathbb F_p`$ define

~~~math
 A_s(z)=\sum_{v\in(2\mathbb Z+1)^{2m}}e_p(s h\cdot v)q^{\|v\|^2},\qquad w_s=A_s(i)/A_0(i).
~~~

Thus $`A_0`$ is the denominator and $`D(z)=p^{-1}\sum_s A_s(z)/A_0(z)`$. For each $`k`$ one has the exact formula

~~~math
 D_k=\frac1p\sum_{s\bmod p}w_s e_p(-4kHs^2).                                      \tag{1}
~~~

To verify the phase, impose odd coordinates on $`A_s`$ by inclusion and exclusion. Each term sums over a rectangular lattice $`M`$ with coordinate spacings one or two and has a twist $`\exp(2\pi i\langle v,\lambda\rangle)`$ with $`\lambda=sh/p`$, using an integral lift of $`h`$. For $`S=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)`$ the weight-$`m`$ slash by $`S`$ takes this term, by Poisson summation, to a constant times the shifted dual theta series with exponents $`\|u-\lambda\|^2/4`$ for $`u\in M^*`$. The factor $`1/4`$ comes from the convention $`q^{\|v\|^2}`$ at $`q=e^{2\pi iz}`$. Translation by $`-16pk`$ now multiplies each term by

~~~math
 \exp(-2\pi i\,4pk\|u-\lambda\|^2)=e_p(-4kHs^2).
~~~

Indeed $`2u`$ is integral, so the terms $`4pk\|u\|^2`$ and $`8pk\langle u,\lambda\rangle`$ are integers. The remaining multiplier is independent of $`u`$ and $`M`$. Since $`\gamma_k=S T^{-16pk}S^{-1}`$ with $`T:z\mapsto z+1`$, applying the inverse slash by $`S`$ proves $`A_s|_m\gamma_k=e_p(-4kHs^2)A_s`$. In particular $`A_0|_m\gamma_k=A_0`$ and $`A_0(i)>0`$, proving (1).

For the independent odd integer digits of law proportional to $`e^{-2\pi v^2}`$ let $`U=h\cdot v\bmod p`$. Then $`w_s=\mathbb E[e_p(sU)]`$. The paired list $`h=(a,-a)`$ makes $`w_s`$ the product of squared absolute one-digit characteristic functions. Jacobi's product shows these factors are strictly positive since $`p`$ is odd and the corresponding cosines never vanish. Thus $`0<w_s\le1`$, $`w_0=1`$ and $`w_{-s}=w_s`$. [One-digit theta product](comparing-the-first-two-shells-and-a-fixed-value-of-the-cyclic-collision-theta-series.md#jacobis-product-at-a-positive-nome)

## Trace, primitivity and cancellation

Summing (1) over $`k`$ removes every term except $`s=0`$, proving the trace identity. For $`k\ne0`$, the phases at $`s=0`$ and $`s=1`$ differ. Strict positivity of all weights gives $`|D_k|<D_0`$ by the triangle inequality. In particular $`D_0\notin K_{N'}`$. Since the relative degree is prime, $`D_0`$ generates $`K_N`$ over $`K_{N'}`$. The $`D_k`$ are therefore pairwise distinct. Formula (1) gives $`\overline{D_k}=D_{-k}`$, proving that only $`D_0`$ is real.

For a uniform estimate insert $`w_s=\mathbb E[e_p(sU)]`$ into (1). For $`k\ne0`$ the inner sum $`\sum_s e_p(-4kHs^2+sU)`$ has absolute value $`\sqrt p`$ for every $`U`$. Indeed in its absolute square change variables to $`s-t,s+t`$ and sum the resulting nontrivial linear character, leaving exactly $`p`$. Hence $`|D_k|\le p^{-1/2}`$. In particular the absolute relative norm of $`D_0`$ in this embedding of $`K_{N'}`$ is at most $`D_0p^{-(p-1)/2}`$.

Orthogonality in (1) gives two further moment identities.

~~~math
 \sum_k|D_k|^2=\frac1p\left(1+2\sum_{s\ne0}w_s^2\right)\le2D_0,
 \qquad
 \operatorname{Tr}_{K_N/K_{N'}}(D_0^2)
      =\frac1p\sum_{s^2+t^2=0\bmod p} w_s w_t.
~~~

The first uses that equal nonzero squares have precisely the two square roots $`s,-s`$. In the second, when $`p\equiv3\pmod4`$ the only pair is $`(0,0)`$. The resulting trace $`1/p`$ is an algebraic trace of squares. The sum of squared moduli measures a different quantity because complex conjugation exchanges the images in pairs.

## The cubic trace as an average over isotropic checks

This part allows every normal $`h=(a,-a)`$, including $`H=0`$. Write $`D=\Pr(U=0)=D(i)`$ for the value of its collision quotient, $`w_s=\mathbb E[e_p(sU)]`$, and let $`U_1,U_2,U_3`$ be independent copies of $`U`$. For a projective point $`[b]`$ of the conic $`\mathcal C:b_1^2+b_2^2+b_3^2=0`$ over $`\mathbb F_p`$, put

~~~math
 A_b=\Pr(b_1U_1+b_2U_2+b_3U_3=0),\qquad
 A=\frac1{p+1}\sum_{[b]\in\mathcal C}A_b,\qquad T=\frac{(p+1)A-1}{p}.
~~~

The conic is nonsingular since $`p`$ is odd and has a rational point since the squares and minus one minus the squares each occupy $`(p+1)/2`$ residues. Lines through a rational point give its $`p+1`$ projective points, with the tangent corresponding to that point itself. Each $`A_b`$ is a positive square-torus theta quotient at level $`16p`$. Indeed its normal concatenates $`b_1h,b_2h,b_3h`$, which pairs as a signed list and has squared norm $`H\sum_i b_i^2=0\bmod p`$. The isotropic level bound thus puts every $`A_b`$, and hence $`T`$, in $`K_{16p}`$. [Isotropic normal and CM field](comparing-the-first-two-shells-and-a-fixed-value-of-the-cyclic-collision-theta-series.md#a-single-algebraic-value-at-the-square-torus)

Fourier inversion gives $`A_b=p^{-1}\sum_s\prod_i w_{s b_i}`$. In the sum over the projective conic, its lines partition the nonzero points of the affine cone, while the origin occurs $`p+1`$ times. Consequently

~~~math
 T=\frac1{p^2}\sum_{s_1^2+s_2^2+s_3^2=0} w_{s_1}w_{s_2}w_{s_3}\ge0.
~~~

For $`H\ne0`$, cubing (1) and summing the quadratic phases over $`k`$ identifies this expression with $`\operatorname{Tr}_{K_N/K_{N'}}(D^3)`$. For $`H=0`$ the conic average itself still gives the same positive lower-level test.

Any nonzero triple $`u\in\mathbb F_p^3`$ is perpendicular to at most two conic points because the projective line $`b\cdot u=0`$ meets the nonsingular conic in at most two points. The zero triple is perpendicular to every point and has probability $`D^3`$. Thus for some $`0\le e\le2`$ one has $`(p+1)A=(p+1)D^3+e(1-D^3)`$. In particular

~~~math
                  |T-D^3|\le \frac{1-D^3}{p}.                         \tag{2}
~~~

More generally, if $`A_K`$ is the average for **any** $`K`$ distinct preselected points, $`1\le K\le p+1`$, the same incidence count gives $`0\le A_K-D^3\le2(1-D^3)/K`$.

For $`m=\lceil\log_2 p\rceil`$ these bounds preserve positive exponential rates in both directions. If $`T\le p^{-\delta}`$, then $`D\le(2p^{-\min(\delta,1)})^{1/3}`$, and (2) of the fixed-value comparison gives $`C\le D^{1/(1+2\cdot10^{-21})}`$ for the original fair binary collision probability $`C`$. Its distinct support has size at least $`1/C`$. Conversely exponential support at this width implies a positive exponential collision exponent by the dissociated-mask bound, and $`D\le C`$ then gives $`T\le C^3+1/p`$. A small $`A_K`$ suffices even for $`K=1`$, since $`D^3\le A_K`$. For $`K\ge p^\kappa`$ with fixed $`\kappa>0`$, the upper error bound also gives the converse for every preselection. This reduces the uniform positive-rate question to the positive quantities at level $`16p`$. A power saving for the conic average over all eligible multipliers remains open. [Fixed-value comparison and support versus collision](comparing-the-first-two-shells-and-a-fixed-value-of-the-cyclic-collision-theta-series.md)
