# The exact volume constant and missing binary words at a Salem number

Let $`\lambda`$ be a Salem number with minimal polynomial $`P`$ of degree $`d=2r+2`$, $`r\ge1`$. Put $`H=\log\lambda`$, $`\Delta=|\mathop{\mathrm{disc}}P|`$, and let $`s_{k,D}`$ count the distinct values of $`\sum_{j\lt k}c_j\lambda^j`$, with integer digits $`0\le c_j\le D`$ and $`0\le j\lt k`$. For every sequence of positive integers $`D=D(k)\to\infty`$,
```math
 \frac{s_{k,D}}{D^d\lambda^k k^{2r}}\ \longrightarrow
 A(P)=\frac{2^r\lambda V_r}{(\lambda-1)^2\sqrt{\Delta}}.                  \tag{1}
```
The constant $`V_r`$ depends only on the number of compact conjugate pairs. Its precise definition is below and $`V_r=4^{-r}\exp(O(1))/r!`$, with an absolute implied constant.

For a **fixed** digit bound $`D\ge1`$ and $`0<H\le\log2`$ the ratio in (1) has limit superior strictly below $`A(P)`$. There are absolute constants $`c,C>0`$ such that
```math
 \limsup_{k\to\infty}\frac{s_{k,D}}{D^d\lambda^k k^{2r} A(P)}
       \le \min\{1,\exp(C-c rH^2/D)\}.                                  \tag{2}
```
Thus for any hypothetical sequence of Salem numbers tending to one, the asymptotic fraction realized by binary words tends to zero. First take the limit superior in width for each fixed source. Then its degree tends to infinity by Northcott, and Dobrowolski's lower bound gives $`rH^2\to\infty`$. Earlier bounds give the fixed-source order $`\lambda^k k^{2r}`$ for binary words when $`\lambda<2^{1/3}`$. Formula (2) bounds the proportion as the source varies. [Fixed-source binary count](how-many-binary-subset-sums-does-a-small-salem-number-have.md) · [Dobrowolski’s bound](https://doi.org/10.4064/aa-34-4-391-401)

## The compact conjugates and their volume

Choose one conjugate $`\zeta_i`$ from each compact inverse pair. They are multiplicatively independent modulo roots of unity. Indeed, transport any chosen $`\zeta_i`$ to $`\lambda`$ by a Galois automorphism. Only its unchosen inverse maps to $`1/\lambda`$, and every other chosen root still has modulus one. Taking absolute values in any proposed torsion relation kills the exponent at $`i`$. Consequently the sequence $`(\zeta_1^j,\ldots,\zeta_r^j)`$ is Haar equidistributed on the full torus.

Identify the compact embedding space with $`\mathbb R^{2r}`$ and write $`X=(\cos U_i,\sin U_i)_{i\le r}`$ for independent uniform angles. The origin-symmetric convex body $`B_r`$ is the Minkowski average of the segments $`[-X/2,X/2]`$. Its support function and volume are
```math
 h(w)=\tfrac12\mathbb E|\langle w,X\rangle|,\qquad
 V_r=\mathop{\mathrm{vol}}(B_r)
     =\frac{\mathbb E|\det(X_1,\ldots,X_{2r})|}{(2r)!},                  \tag{3}
```
with $`X_j`$ independent copies of $`X`$. The determinant formula follows by approximating the mean by finite equally weighted sums of segments and applying the zonotope volume formula.

For a unit direction $`w`$, write its coordinates in complex pairs $`a_i`$ with $`\sum_i|a_i|^2=1`$. Common rotation of all phases gives $`h(w)=\pi^{-1}\mathbb E|\sum_i a_i e^{\mathrm i U_i}|`$. Sawa's sharp Steinhaus inequality gives $`h(w)\ge r_0=1/(2\sqrt\pi)`$. The spherical mean of $`h`$ equals $`\bar h=\sqrt r\,\Gamma(r)/(2\sqrt\pi\,\Gamma(r+1/2))`$ since $`\|X\|=\sqrt r`$. Thus $`\bar h/r_0=1+O(1/r)`$. The inscribed ball and Urysohn's inequality, that a Euclidean ball maximizes volume at fixed mean support, give $`\mathop{\mathrm{vol}}(\mathbb B^{2r})r_0^{2r}\le V_r\le\mathop{\mathrm{vol}}(\mathbb B^{2r})\bar h^{2r}`$. This proves the stated estimate for $`V_r`$. [Sawa, Theorem B](https://doi.org/10.4064/sm-81-1-107-126)

## A finite upper bound and its exact limit

Let $`Z_k`$ be the image of $`[-1/2,1/2]^k`$ under evaluation in the integral power basis of $`\mathbb Z[\lambda]`$, with its coordinate unit cube of volume one. Write $`W_t(k)=\sum_{j\lt k}t^j`$. At every $`k\ge d`$,
```math
 s_{k,D}\le (D+1)^d\mathop{\mathrm{vol}}(Z_k),\qquad
 \mathop{\mathrm{vol}}(Z_k)\le
 \frac{2^r V_r}{\sqrt{\Delta}}W_\lambda(k)W_{\lambda^{-1}}(k)k^{2r}.       \tag{4}
```
For the first inequality, add disjoint coordinate unit cells about the integer values. Each fits in the enlarged zonotope since its first $`d`$ generators form the coordinate cube. For the second, use the embedding coordinates at $`\lambda,\lambda^{-1}`$ and the chosen compact roots. The absolute Jacobian is $`2^{-r}\sqrt\Delta`$, by the Vandermonde determinant. The two real projections are intervals of lengths $`W_\lambda(k)`$ and $`W_{\lambda^{-1}}(k)`$. The Minkowski average of the compact projection under independent rotations of its $`r`$ coordinate planes is exactly $`kB_r`$, one mean segment for each generator. Brunn–Minkowski bounds its original volume by $`k^{2r}V_r`$. Taking the product of the three projections yields (4).

The volume inequality in (4) is asymptotically an equality for every fixed $`P`$. Divide the first real coordinate by $`\lambda^k`$ and the compact coordinates by $`k`$. In any fixed support direction, the last $`\lfloor\sqrt k\rfloor`$ segments then contribute just the expanding interval in the limit, with length $`1/(\lambda-1)`$. The first $`\lfloor\sqrt k\rfloor`$ give the contracting interval of length $`\lambda/(\lambda-1)`$. Their compact contributions are $`O(k^{-1/2})`$, and the remaining real tails are geometrically small. The middle segments give $`B_r`$ by torus equidistribution. These support functions converge uniformly on the unit sphere by boundedness and a finite net. The bodies therefore converge in Hausdorff distance to the Cartesian product, and their volumes converge. In particular the right side of (4) is sharp in its leading constant.

Put $`R=\sum_i|P_i|`$. For $`D>R+2`$ the integral rounding bound gives $`s_{k,D}\ge(D-R-2)^d\mathop{\mathrm{vol}}(Z_k)`$. It rounds the real cofactor of $`P`$ in a representation of a lattice point in the inner zonotope. Together with (4), this proves (1) for every rate of growth of $`D(k)`$. At any fixed width (4) also bounds $`\sqrt\Delta`$ from the measured count by rearrangement. At a prime-field root the same upper bound holds, since reduction only identifies values. An exact partition lift gives the native count itself. [Integral cofactor rounding and the prime-field test](the-mahler-infimum-from-one-binary-list-in-a-prime-field.md#a-finite-test-and-its-degree-correction)

## Why a fixed alphabet misses a positive fraction

Translate the digits by $`-D/2`$, so the compact projection divided by $`k`$ lies in a body converging to $`D B_r`$. Fix a unit direction $`w`$ and write $`y_j=\langle w,(\zeta_i^j)_{i\le r}\rangle`$ in real coordinates. The maximum unnormalized word projection is $`M_k(w)=\tfrac D2\sum_{j\lt k}|y_j|`$, with $`M_k(w)/k\to Dh(w)`$. The loss from this maximum at site $`j`$ is $`l_j|y_j|`$, where $`l_j`$ runs from zero to $`D`$. For any $`t\ge1`$ the number of words within $`k\eta`$ of the maximum is bounded by
```math
 \exp(kt\eta)\prod_{j\lt k}\sum_{l=0}^D e^{-tl|y_j|}.
```
The logarithm of the product divided by $`k`$ tends to $`F(w)=\mathbb E\log\sum_{l=0}^D e^{-tl|\langle w,X\rangle|}`$ by continuity and equidistribution.

The spherical mean of $`F(w)`$ is at most $`C_0/t`$ for an absolute $`C_0`$, uniformly in $`D`$ and $`r`$. Indeed, for fixed $`X`$ and uniform $`w`$, the density of $`y=\langle w,X\rangle`$ is proportional to $`r^{-1/2}(1-y^2/r)^{r-3/2}`$ on $`|y|<\sqrt r`$. It is bounded absolutely on $`|y|\le1/2`$, by the gamma ratio for the spherical coordinate normalization, including $`r=1`$. Bound the digit sum by the infinite geometric series. The integral of $`-\log(1-e^{-t|y|})`$ over $`|y|\le1/2`$ is $`O(1/t)`$ by the substitution $`v=t|y|`$, and the remainder contributes $`O(e^{-t/2})`$. Markov's inequality gives a closed set $`G`$ of spherical measure at least one half on which $`F(w)\le 2C_0/t`$.

Take $`t=A/H`$ with an absolute $`A`$ sufficiently large, and $`\eta=H^2/(16A)`$. Then $`t\eta+2C_0/t\le H/4`$. Define $`K`$ as the intersection of $`DB_r`$ with the half-spaces $`\langle w,x\rangle\le Dh(w)-\eta/4`$ for $`w\in G`$. Apart from $`O_{P,D}(\exp(kH/2))`$ words, all normalized compact projections lie in an $`o(1)`$ enlargement of $`K`$. Indeed take a fixed sufficiently fine net in $`G`$ with mesh at most $`\eta/(32D\sqrt r)`$. At each net point the exponential estimate discards all projections above $`Dh(w)-\eta/2`$ for large $`k`$. The projections and their support bounds are $`D\sqrt r`$-Lipschitz in direction, so the remaining points obey every displayed half-space. Their distance from $`DB_r`$ tends uniformly to zero by the convergence of the full compact zonotope. Compactness now gives the assertion.

The mean support of $`K`$ is at most $`D\bar h-\eta/8`$. For large enough $`A`$ it contains a ball of positive radius since $`h\ge r_0`$. It has strictly smaller volume than $`DB_r`$ since even one of the half-spaces cuts off a cap of positive volume. Urysohn and (3) further give absolute constants in
```math
 \frac{\mathop{\mathrm{vol}}K}{D^{2r}V_r}
    \le\left(\frac{D\bar h-\eta/8}{Dr_0}\right)^{2r}
    \le \exp(C-c rH^2/D).                                                \tag{5}
```

To count lattice points in the remaining product, multiply every centered word value by $`\lambda^{-\lfloor k/2\rfloor}`$. This preserves the embedding lattice up to its common translate. The two real interval lengths are now comparable, for this fixed source, to $`D\lambda^{k/2}`$, and their product is still $`D^2 W_\lambda(k)W_{\lambda^{-1}}(k)`$. The compact set lies in a rotation of $`k(K+o(1)\mathbb B^{2r})`$. Adding a fixed fundamental cell enlarges the product by a relative $`1+o(1)`$, since all these scales tend to infinity and $`K`$ has interior. Dividing by the embedding covolume shows that the limit superior in (2) is at most $`\mathop{\mathrm{vol}}K/(D^{2r}V_r)`$. The discarded words contribute $`o(\lambda^k k^{2r})`$. This proves both strictness and (2).

For binary digits the bound $`\log\cosh y\le y^2/2`$ also gives an explicit estimate at the larger Salem numbers. In direction $`w`$ the log generating function per site tends to $`\log2+\mathbb E\log\cosh(t\langle w,X\rangle/2)\le\log2+t^2/16`$, since $`\mathbb E\langle w,X\rangle^2=1/2`$. Taking $`t=8a`$ bounds the number of words with projection at least $`ak`$ by $`\exp(k(\log2-4a^2+o(1)))`$. Take $`a>\sqrt{\log2-H}/2`$, use a finite direction net as above, and let $`a`$ decrease to this endpoint. The surviving compact volume is at most that of a ball of radius $`\sqrt{\log2-H}/2`$. Relative to $`V_r`$ this gives the upper bound $`[\pi(\log2-H)]^r`$ by the inscribed ball from (3).

For example, $`P(T)=T^4-T^3-T^2-T+1`$ has $`\Delta=507`$ and $`V_1=1/\pi`$ since $`B_1`$ is a disk of radius $`1/\pi`$. Its sharper binary fraction bound using this exact area is $`\pi^2(\log2-\log\lambda)/4<0.371`$. At widths $`4,8,16,32`$, summing the absolute integer determinants of the four-column power-basis minors gives volumes $`1,146,83913,2657657792`$. They are respectively $`0.097,0.324,0.587,0.777`$ of the upper bound in (4), rounded to three decimal places.
