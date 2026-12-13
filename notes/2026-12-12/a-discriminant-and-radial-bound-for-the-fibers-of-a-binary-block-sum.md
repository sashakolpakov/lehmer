# A discriminant and radial bound for the fibers of a binary block sum

Let $\beta$ be an algebraic unit of degree $d$, let $m\ge d$ and let $S$ be the ordinary subset sums of its first $m$ powers. Every fiber of $(s,t)\mapsto s+\beta^m t$ on $S\times S$ has size at most
```math
     (Ce^H)^d\left(\frac{m}{d}\right)^{d/2}
         \prod_{\rho}\left(\frac{L_\rho}{D_P}\right)^{1/2},\qquad
     L_\rho=\sum_{j=0}^{m-1} e^{-2j|\log|\rho||}.
```
Here $P$ is the monic minimal polynomial, $`D_P=|\mathop{\mathrm{disc}}P|^{1/d}`$, $H=\log M(P)$, and the product counts every conjugate separately. The constant $C$ is absolute. In particular, all fibers have subexponential size in $m$ along any sequence with bounded $H$, $d=o(m)$ and $d\log^+(d/D_P)=o(m)$. This includes $D_P\gg d$ with arbitrary bounded or growing degree $d=o(m)$. Whenever the binary partitions through width $2m$ transfer exactly to a prime, the same bounds apply to the prime-field fibers.

Put $D=S-S$ and $Z=D\cap\beta^{-m}D$. Within a fiber fix an upper endpoint $t_0$. Subtracting its representation from each other representation in the fiber shows $t-t_0\in Z$. Distinct pairs give distinct upper endpoints. We will bound the whole set $Z$.

In the real Minkowski space of $\mathbb Z[\beta]$, take real and imaginary coordinates for a complex pair. Each carry has two signed representations, respectively using sites $0,\ldots,m-1$ and $-m,\ldots,-1$. Form a real $d$ by $(2m+d)$ matrix $W$. In the first $m$ columns put the nonnegative power columns only in the coordinate rows of conjugates with $|\rho|\le1$, with zeros elsewhere. In the next $m$ columns put the negative power columns only in the remaining rows. In the last $d$ columns put the full first $d$ nonnegative power columns. The last columns form a lattice basis. Translating its centered fundamental cell to each carry gives disjoint interiors; their union lies in $W[-1,1]^{2m+d}$, by choosing the two signed words separately and using the basis columns for the cell.

In either coordinate row belonging to $\rho$, the first $2m$ squared entries sum to at most $L_\rho$. This includes the expanding case, since its negative exponents start at $-1$. The basis columns contribute at most $\max(1,|\rho|)^{2(d-1)}L_\rho$, by reversing their order if $|\rho|>1$. Thus the product of the row norms of $W$ is at most $2^{d/2}e^{(d-1)H}\prod_\rho L_\rho^{1/2}$. The digit cube lies in the Euclidean ball of radius $\sqrt{2m+d}$. The volume of its image is at most $(C\sqrt{m/d})^d\sqrt{\det(WW^{\mathsf T})}$ by the unit ball volume bound. Apply Hadamard's inequality and divide by the fundamental-cell volume $`2^{-r_2}|\mathop{\mathrm{disc}}P|^{1/2}`$ to obtain the stated result.

For the assertion concerning $d=o(m)$, replace each $L_\rho$ by $m$. The log bound becomes at most $d[\log C+H+\log(m/d)+\tfrac12\log^+(d/D_P)]$, and $d\log(m/d)=o(m)$. At a prescribed exponential average loss $|S|^2/|S+\beta^m S|\ge e^{cm}$ the same expression must be at least $cm$. When $d=o(m)$, this forces $\log(d/D_P)\ge (2c-o(1))m/d$ for bounded $H$. This isolates a large discriminant defect as a necessary condition in that degree regime. The statement applies with or without injectivity under the other dilate in the [paired comparison](comparing-two-dilates-of-the-same-subset-sums-at-one-prime.md).
