# When two short subset counts predict the last missing residue

Fix a Salem number $`1<\lambda<\sqrt2`$ of degree $`d`$, let $`H=\log\lambda`$, $`u=d-2`$, and write $`O=\mathbb Z[\lambda]`$. At any ideal of finite index $`D`$ in $`O`$, let $`Y_j`$ count the distinct reductions of ordinary binary sums of the first $`j`$ powers. Write $`K_j`$ for the number before reduction, and let $`T`$ be the first width with $`Y_T=D`$. This includes every scalar root of the minimal polynomial modulo every prime, with $`D=p`$.

Set $`n=\lceil\log_2 D\rceil`$, $`a=\lfloor n/2\rfloor`$. Just the two counts $`Y_a,Y_{2a}`$ eventually give

~~~math
 \begin{aligned}
 \widehat u&=\mathop{\mathrm{round}}\left(
           \frac{\log(Y_a^2/Y_{2a})}{\log(a/2)}\right)=d-2,
 \\ \widehat H&=\frac{\log(Y_{2a}/Y_a)-\widehat u\log2}{a}
                    = H+O_\lambda(1/n),
 \\ T&=\frac{\log D-\widehat u\log\log D}{\widehat H}+O_\lambda(1).
 \end{aligned}
~~~

The degree is exact after rounding, and the error in the prediction for full coverage is bounded independently of the ideal. Neither short count requires more than the natural width. The condition that $`D`$ be sufficiently large and the constants in the errors can depend on the fixed source.

The input is the native support estimate $`K_j\asymp_\lambda V_j`$ for $`V_j=\lambda^j j^u`$ and the all-ideal covering theorem $`T=(\log D-u\log\log D)/H+O_\lambda(1)`$. More precisely in the centered embedding coordinates the sums lie in a product of volume $`O_\lambda(V_j)`$ and contain every order point in a translate of a smaller product of volume $`\gg_\lambda V_j`$. The two real side lengths in the centered window are comparable to $`\lambda^{j/2}`$ and the neutral lengths to $`j`$. Multiplying by a power of the unit translates the exponent interval and permutes the quotient. For even widths, retaining a centered odd subwindow of one fewer position gives the same lower estimate. [Binary covering and the represented inner box, equation (5)](../../research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#completing-an-arbitrary-residue-class)

Any nonzero signed difference at width $`j`$ has absolute norm at most $`C_\lambda V_j`$. At the expanding and contracting embeddings this follows by summing geometric series, and at the other $`u`$ embeddings each magnitude is at most $`j`$. The norm of a nonzero ideal element is divisible by $`D`$ since its principal ideal lies in the given ideal. In particular

~~~math
                 C_\lambda V_j\lt D\quad\Longrightarrow\quad Y_j=K_j .
~~~

This holds for every $`j\le n`$ at all sufficiently large $`D`$ since $`H<\log2`$. Thus $`\log Y_j=jH+u\log j+O_\lambda(1)`$ at $`a`$ and $`2a`$. In $`2\log Y_a-\log Y_{2a}`$ the linear term cancels exactly, leaving $`u\log(a/2)+O_\lambda(1)`$. Subtracting the two log counts the other way and using the recovered $`u`$ proves the error for $`\widehat H`$. Since $`\log D=O(n)`$ and $`H>0`$ is fixed, substitution in the covering theorem changes its prediction by at most a bounded amount.

This norm estimate also strengthens the earlier result at the extrapolated width $`m=\lceil n\log D/\log Y_n\rceil`$. There $`V_m\asymp_\lambda Dn^{-(d-2)(\log(2)/H-1)}=o(D)`$. Hence **the reduction at that width is exactly injective on the native endpoints at every sufficiently large index $`D`$**. In particular the earlier degree formula involving $`Y_m`$ also holds without a prime exception. [Exponent at the extrapolated width, equation (6)](how-many-distinct-subset-sums-survive-at-the-predicted-covering-width.md#exact-recovery-of-a-salem-degree-from-the-two-counts)

## How many different algebraic sums represent one residue

For positive widths $`j`$ and $`y\in O/\mathfrak a`$, let $`N_j(y)`$ count the distinct native endpoints in that class. There are positive constants depending only on $`\lambda`$ such that

~~~math
 \begin{aligned}
 N_j(y)&\le C_\lambda(1+V_j/D) &&\text{at every width},
 \\ N_j(y)&\ge c_\lambda V_j/D &&\text{if }V_j\ge C'_\lambda D .
 \end{aligned}
~~~

To prove the upper bound, rescale the axes by the side lengths of the centered embedding box. Differences of points in a single coset lie in the ideal lattice. The norm divisibility gives a lower bound $`c_\lambda(D/V_j)^{1/d}`$ on their nonzero scaled Euclidean lengths, counting a complex modulus twice in the norm. Packing disjoint balls in a bounded box gives the upper estimate, uniformly in the aspect ratios.

For the lower bound use the represented inner box. In the rescaled coordinates it contains a ball of fixed radius. The ideal lattice has covolume comparable to $`D/V_j`$ and the same lower bound for its shortest vector. Minkowski's second theorem bounds the last successive minimum by $`C_\lambda(D/V_j)^{1/d}`$. Independent vectors attaining this last bound span a sublattice with a parallelepiped of diameter $`O_\lambda((D/V_j)^{1/d})`$ and volume $`O_\lambda(D/V_j)`$. Use a translate of that sublattice inside the chosen coset. Once the diameter is less than half the ball radius, at least $`c_\lambda V_j/D`$ cells with centers in the ball are required to cover its concentric half-radius ball. Their centers belong to the represented set. The finitely many small widths can be absorbed by increasing the threshold constant.

Consequently $`Y_j\asymp_\lambda\min(D,V_j)`$ uniformly in the width and ideal. For the uniform distribution on the $`K_j`$ distinct native sums reduced to this quotient, every Rényi entropy of order from zero to infinity is

~~~math
                     \min(\log D,\ jH+u\log j)+O_\lambda(1).
~~~

Indeed the largest atom is at most $`C_\lambda(1+V_j/D)/K_j`$ and the support size is at most $`\min(D,K_j)`$. These two bounds enclose all the stated entropies. Uniform sampling of a distinct algebraic endpoint and uniform sampling of a binary word give different laws when the native multiplicities vary.

The last width on which the native endpoints inject, the first width occupying any prescribed fixed fraction $`0<t<1`$ of the quotient, and the first width occupying the whole quotient all differ by $`O_{\lambda,t}(1)`$. For injectivity use the norm bound on the lower side and $`K_j>D`$ on the upper side. For the other two use $`Y_j\le K_j`$ and the covering theorem. Each condition thus changes within bounded distance of the solution of $`jH+u\log j=\log D`$. These are fixed-source estimates. The bound on the ordinary binary growth rate uniform over varying sources remains open.
