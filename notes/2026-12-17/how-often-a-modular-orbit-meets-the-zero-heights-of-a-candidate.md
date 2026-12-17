# How often a modular orbit meets the zero heights of a candidate

Let $`P`$ be a monic reciprocal integer polynomial with constant term one. Write $`h_j=-\ln|\alpha_j|>0`$ for its contracting roots, counting multiplicities, so $`H=\log M(P)=\sum_jh_j`$. The candidate's Euler product and the reciprocal heights of its zeros are

~~~math
 F_P(z)=\prod_{m\ge1}P(e^{2\pi imz}),\qquad
 \mathcal Y_P=\left\{\frac{2\pi m}{h_j}:m=1,2,\ldots\right\}_{j}.
~~~

The factor at $`m`$ vanishes when $`e^{2\pi imz}=\alpha_j`$, at height $`\mathop{\mathrm{Im}}z=h_j/(2\pi m)`$. The product converges locally uniformly and has no additional zeros. In the multiset $`\mathcal Y_P`$ each root and each factor index contribute once. Thus a circle of $`m`$ angular solutions from one pair $`(j,m)`$ contributes one entry. [The candidate product and its Jacobi representation](triangular-fourier-coefficients-and-torsion-models-for-a-reciprocal-candidate.md)

**Theorem.** Choose any zero $`z`$ of the product in the upper half-plane and any positive integer $`N`$. For $`k\ge1`$ put

~~~math
 \gamma_k=\begin{pmatrix}1&Nk\\Nk&1+N^2k^2\end{pmatrix}\in\Gamma(N),
 \qquad u_k=\frac{1}{\mathop{\mathrm{Im}}(\gamma_k z)}.
~~~

For every fixed tolerance $`D>0`$ the mean number of zero heights within $`D`$ in this coordinate is exactly

~~~math
 \lim_{K\to\infty}\frac1K\sum_{k=1}^K
        \#\big(\mathcal Y_P\cap [u_k-D,u_k+D]\big)
               =\frac{D}{\pi}\log M(P).                                   \tag{1}
~~~

The upper density of indices having even one such near return is at most $`DH/\pi`$. At tolerance one, an upper density of at least $`1/19`$ forces $`H\ge\pi/19>\ln(1.1763)`$, excluding a strict improvement on the degree-ten benchmark. When $`P`$ is the minimal polynomial of a Salem number there is just one contracting root. The density of near returns is then exactly $`\min(1,DH/\pi)`$. The limits apply to each polynomial individually.

## The distribution of the heights

Put $`x=\mathop{\mathrm{Re}}z`$ and $`y=\mathop{\mathrm{Im}}z`$. Since some positive power of $`e^{2\pi iz}`$ is a root of $`P`$, the exponential is algebraic. The number $`z`$ must be transcendental. Otherwise $`2z`$ would be algebraic and nonreal, and the Gelfond–Schneider theorem applied to the value $`(-1)^{2z}=\exp(2\pi iz)`$ would give a contradiction. [Gelfond–Schneider theorem](https://mathworld.wolfram.com/GelfondsTheorem.html)

For each $`j`$ take $`\lambda=h_j/(2\pi y)>0`$. Its associated reciprocal-height progression is sampled at phases

~~~math
 \frac{h_j u_k}{2\pi}
 =\lambda\left(N^4 k^4+2N^3x k^3+N^2(|z|^2+2)k^2+2Nxk+1\right).
~~~

If all the nonconstant coefficients were rational then the leading coefficient would make $`\lambda`$ rational. The next two coefficients would make $`x`$ and $`|z|^2`$ rational. This would make $`z`$ a root of $`T^2-2xT+|z|^2`$ over the rationals. Thus this polynomial in $`k`$ has an irrational nonconstant coefficient, and its values are equidistributed modulo one by Weyl's theorem. The conclusion holds separately for every contracting root, including repeated moduli. [Weyl's polynomial equidistribution theorem](https://pmc.ncbi.nlm.nih.gov/articles/PMC11872991/)

For $`a\ge0`$ the mean over one period of the number of integers in $`[t-a,t+a]`$ is $`2a`$, by integrating their indicator functions. This count is bounded and Riemann integrable. Take $`a=Dh_j/(2\pi)`$ and use the equidistribution just proved. Since $`u_k\to\infty`$ only positive integers contribute for large $`k`$. Summing the finitely many means gives (1) without an independence hypothesis on the conjugates. The indicator of any return is at most the count. With a single progression its mean is exactly the length $`\min(1,2a)`$ of the corresponding set modulo one.

There is also a fixed starting point independent of $`P`$. Along $`z_k=i/(1+Nki)`$ one has $`1/\mathop{\mathrm{Im}}z_k=1+N^2k^2`$ and the same formula (1). Indeed $`h_j/(2\pi)`$ is irrational. A nonzero rational value would make $`e^{h_j}=(-1)^{-i h_j/\pi}`$ transcendental by the same theorem, whereas $`1/|\alpha_j|`$ is algebraic.

Taking $`D\downarrow0`$ in the density bound shows that exact height returns have density zero. For a scalar modular form, the image of any interior zero under its group is again a zero. Every finite-index subgroup of $`\mathrm{SL}_2(\mathbb Z)`$ contains powers of both integral elementary unipotents. For a common exponent $`N`$ it contains every $`\gamma_k`$ above, by multiplying the lower and upper unipotents in that order. Hence exact scalar modularity of this product on such a group is impossible whenever it has an interior zero. For $`F_P`$, (1) quantifies how a small measure limits even proximity in reciprocal height along the displayed group elements. An independent positive lower bound for the mean across all candidates would give a uniform measure gap.
