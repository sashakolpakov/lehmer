# Wild inertia and a cubic height bound for the square-torus ratio

Let $`q>3`$ be prime, $`X=(q-1)/2`$, $`N=3q`$ and $`K=\mathbb Q(i)`$. For minimal polynomials $`P`$ of nontorsion algebraic units put $`G_r=\min_P 2^{\deg P}\|P^{[r]}\|_1`$, where powering raises all roots to their $`r`$th powers. Use $`T_r`$ for the score of the degree-ten Lehmer polynomial alone. Write $`h=\inf_P\ln M(P)`$, $`h_0=\ln M(P_0)`$ and $`\delta=h_0-h`$. For $`A=G,T`$ let $`D_A`$ be the modular sum of $`A_r/r`$ times the kernels $`B_{r,N}`$ on $`X<r\le2X`$. At the square torus set $`C_X=D_G(i)/D_T(i)`$, and let $`f_X`$ be its primitive integer minimal polynomial. [Kernels, modularity and the original value](approximating-the-raw-score-series-by-holomorphic-modular-forms.md#comparing-the-two-series-at-one-complex-multiplication-point)

**Theorem.** If any unit has smaller measure than the benchmark, then at every sufficiently large auxiliary prime $`q`$,

~~~math
 q X\mid\deg f_X,\qquad \ln M(f_X)\gg \delta X^3 .
~~~

There is wild ramification above $`q`$ in $`K(C_X)/K`$. The reduction of the homogenized $`f_X`$ modulo $`q`$ is a $`q`$th power over $`\mathbb F_q`$. On the optimal-benchmark branch $`f_X(T)=T-1`$ once $`X\ge4096`$.

The same divisibility, reduction and ramification hold, with $`\ln M(f_X)\gg X^3`$, if even one eligible prime input of width $`n\le30X`$ has at most $`e^{n/55}`$ distinct ordinary subset sums. Here the input prime is $`p`$, $`n=\lceil\log_2 p\rceil`$, and the multiplier has order at least $`n`$. Thus one nonzero formal partial derivative of the reduced homogeneous polynomial certifies strict exponential growth throughout this range. Proving the nonvanishing at unbounded prime widths remains open.

## A principal unit and its transformed kernels

Put $`\rho=e^{-2\pi}<1/500`$ and $`e_j(v)=\exp(2\pi i v/j)`$. At level $`N^2`$ consider the principal units $`1+3Ns i`$ for $`s\bmod q`$. They form an additive group of order $`q`$ modulo $`N^2`$, are trivial modulo $`9`$, and are congruent to one modulo $`q`$. Their determinants are one modulo $`N^2`$. Compose their CM actions with those of scalars $`a\in(\mathbb Z/N\mathbb Z)^\times`$. Lifts of a scalar modulo $`N^2`$ induce the same actions on the value, by the index calculation below. All actions commute in the ray class group. [CM reciprocity for the square-torus ratio](scalar-conjugates-of-the-score-ratio-on-the-square-torus.md#positive-conjugates) · [Explicit reciprocity, Gee](https://www.numdam.org/item/JTNB_1999__11_1_45_0/)

The rational expansion of the original quotient removes the determinant action of the scalar. The remaining matrix modulo $`N^2`$ is $`\mathop{\rm diag}(a,a^{-1})`$ times the matrix with diagonal entries one and off-diagonal entries $`-3Ns,3Ns`$. One can interchange $`s`$ with $`-s`$ according to the square-lattice basis. A determinant-one lift acts on $`Nz`$ by multiplying its upper-right entry by $`N`$ and dividing its lower-left entry by $`N`$. Thus the Siegel indices $`(r,b)`$ modulo $`N`$ become $`(ar+3sb',b')`$, where $`b'=a^{-1}b`$. The original averaging weights become $`(e_N(ab')+e_N(-ab'))/N`$. Constant roots of unity disappear on logarithmic differentiation. For $`s\ne0`$ the leading logarithmic derivative depends only on $`ar+3sb'\bmod N`$ and is periodic in $`b'`$ modulo $`q`$. Summing the weights over the three lifts cancels it, since $`3\nmid a`$. [Siegel products and transformation laws](https://www.numdam.org/item/CM_1978__37_3_321_0/)

Denote the transformed kernel at $`i`$ by $`B^{a,s}_r`$. For $`s\ne0`$ each factorization $`mk`$ with $`m,k\ge1`$ contributes to the coefficient of $`\rho^{mk}`$ through sign pairs $`\varepsilon,\sigma\in\{-1,1\}`$ satisfying

~~~math
 \varepsilon m\equiv ar\pmod3,\qquad \varepsilon k+\sigma a\equiv0\pmod3 .
~~~

Each such pair contributes

~~~math
 \frac{m}{q}\ e_q\!\left((9s)^{-1}(\varepsilon m-ar)(\varepsilon k+\sigma a)\right).
 \tag{1}
~~~

Indeed the first congruence gives $`b'\equiv s^{-1}(\varepsilon m-ar)/3\bmod q`$. The character on its three lifts survives under precisely the second congruence. Their sum supplies $`3/N=1/q`$. When the first Siegel index is zero its initial Euler factor is a nonzero constant. The two infinite progressions still obey (1). Both indices cannot vanish since the index change is invertible and $`0<r<N`$. Put $`D^{a,s}_A=\sum_r(A_r/r)B^{a,s}_r`$. The resulting ratios are conjugates of $`C_X`$ wherever the displayed denominator is nonzero.

## The order-$`q`$ action measures the far end of the block

At $`a=1`$, all terms with $`k=1`$ in (1) are positive, since the allowed sign $`\sigma=-\varepsilon`$ gives phase one. The first admissible $`m`$ is $`m_0=1`$ for $`3\nmid r`$ and $`m_0=3`$ for $`3\mid r`$. The error at $`k\ge2`$ is at most $`4q^{-1}\sum_{m\ge m_0,k\ge2}m\rho^{mk}<m_0\rho^{m_0}/(2q)`$ by geometric summation. Thus $`\Re B_r^{1,s}\gg1/q`$ and $`|B_r^{1,s}|\ll1/q`$, uniformly in $`r`$ and $`s\ne0`$. For nonnegative nonzero input weights,

~~~math
 |D^{1,s}_A|\asymp q^{-1}\sum_{X\lt r\le2X} A_r/r .
~~~

Since $`G_r^{1/r}\to e^h`$ and $`T_r^{1/r}\to e^{h_0}`$, these sums have $`X`$th-root limits $`e^{2h}`$ and $`e^{2h_0}`$, including $`h=0`$. Use geometric upper bounds and the term at $`2X`$. Consequently, uniformly for $`s\ne0`$,

~~~math
 \left|\frac{D^{1,s}_G}{D^{1,s}_T}\right|^{1/X}\longrightarrow e^{-2\delta},
 \qquad C_X^{1/X}\longrightarrow e^{-\delta}.
~~~

The second limit uses the original kernels, which decay like $`\rho^r`$ and select the beginning of the block. If $`\delta>0`$, the group of order $`q`$ acts faithfully on the value at every sufficiently large $`q`$.

The same holds under the finite small-support hypothesis. Its marked unit satisfies $`\ln G_r\le 2d\ln2+rH`$ and $`2d\ln2+2XH<0.162X`$ for $`n\le30X`$. In the original kernel $`B_{r,N}(i)/r=(1+o(1))\rho^r`$ uniformly on the block. Using $`G_{X+1}\ge1`$ and $`T_r\le4^{10}e^{h_0r}`$ gives $`C_X\gg e^{-h_0 X}`$. For $`s\ne0`$ the new upper bound on $`G`$ and the lower bound $`T_{2X}\ge2^{10}e^{2h_0X}`$ give $`|D_G^{1,s}/D_T^{1,s}|\ll X\exp((0.162-2h_0)X)`$. These values differ since $`h_0>0.162`$. [Marked-unit bound at finite width](common-denominators-of-the-score-ratios-at-a-slow-prime.md#a-saving-of-one-in-the-degree-at-a-prime-width)

The known scalar stabilizer at these prime widths has at most four elements, all reducing to $`\pm1\bmod q`$, both after a drop and under the finite hypothesis. Its order divides four. The scalar group has order $`2(q-1)=4X`$, coprime to $`q`$. In the product of the scalar group and the order-$`q`$ group every stabilizer splits into the two separate stabilizers by taking powers. Thus each value occurs at most four times on this product, and its orbit size is a multiple of $`qX`$. This size divides $`[K(C_X):K]`$, since the full CM extension is abelian over $`K`$. This degree equals $`\deg f_X`$ since $`C_X`$ is real. [Scalar stabilizer after a drop](scalar-conjugates-of-the-score-ratio-on-the-square-torus.md#prime-widths) · [Scalar stabilizer at a slow input](common-denominators-of-the-score-ratios-at-a-slow-prime.md#a-saving-of-one-in-the-degree-at-a-prime-width)

## A positive fraction of the conjugates and their joint height

Fix a scalar $`a`$. For $`t=(9s)^{-1}\bmod q`$ define $`F_a(t)=D_T^{a,s}`$ for $`t\ne0`$ and extend (1) formally to $`t=0`$. Its Fourier expansion is

~~~math
 F_a(t)=\sum_{\ell\bmod q} b_\ell e_q(t\ell),\qquad b_\ell\ge0 .
~~~

Each allowed term contributes $`(T_r/r)(m/q)\rho^{mk}`$ to exactly one coefficient. All contributions are nonnegative even when several terms have the same frequency. Put $`B_X=e^{2h_0 X}/(qX)`$. Choose $`r`$ equal to $`2X`$ or $`2X-1`$ with $`3\nmid r`$ and take $`m=k=1`$. There is an allowed pair of signs because $`a,r`$ are units modulo three. The bound $`T_r\ge2^{10}e^{h_0r}`$ gives $`\max_\ell b_\ell\ge c_1B_X`$ for an absolute $`c_1>0`$. Also,

~~~math
 \sum_\ell b_\ell
 \le \frac4q\sum_{m,k\ge1}m\rho^{mk}
           \sum_{X\lt r\le2X}\frac{4^{10}e^{h_0r}}{r}
 \le c_2 B_X
~~~

with an absolute $`c_2`$. Parseval gives $`q^{-1}\sum_t|F_a(t)|^2=\sum_\ell b_\ell^2\ge c_1^2 B_X^2`$. Since $`|F_a(t)|\le c_2B_X`$, an absolute positive fraction of the parameters have $`|F_a(t)|\ge c_1B_X/2`$. Discarding the single formal parameter zero preserves a positive fraction for all large $`q`$, uniformly over every scalar.

For the numerator (1) gives $`|D^{a,s}_G|\ll q^{-1}\sum_r G_r/r`$ at all nonzero parameters. After a drop, $`G_r\le \exp(2hX+o(X))`$ uniformly on the block. Thus at the selected parameters

~~~math
 \left|D^{a,s}_G/D^{a,s}_T\right|
       \le \exp(-2\delta X+o(X)).
~~~

Under the finite small-support hypothesis the bound is instead $`O(X)\exp((0.162-2h_0)X)`$. There are $`\gg q^2`$ pairs of parameters, each algebraic conjugate occurring at most four times in the product orbit. In particular there are $`\gg q^2`$ distinct small roots of $`f_X`$. The nonzero integral constant term gives

~~~math
 \ln M(f_X)=\ln|f_X(0)|+\sum_{f_X(\alpha)=0,\ |\alpha|<1}-\ln|\alpha|
       \ \ge\sum_{f_X(\alpha)=0,\ |\alpha|<1}-\ln|\alpha| .
~~~

This proves the cubic bounds. In particular there is an absolute $`c_*>0`$ such that along the auxiliary primes $`\liminf_X X^{-3}\ln M(f_X)\ge c_*(h_0-h)`$. Thus a subcubic upper bound along one unbounded sequence would exclude every drop. A strict upper limit below $`c_* h_0`$ along one such sequence would already give $`h>0`$. Both bounds concern the polynomial of the actual CM value.

## A necessary congruence at the moving prime

In the ray class description, each $`1+3Ns i`$ comes from principal local units at the places over $`q`$ and is trivial at all the other places of the modulus. The local Artin image of units lies in inertia, and the group of principal local units is pro-$`q`$. Its finite image therefore lies in wild inertia. If $`q`$ splits there are two local factors. The nontrivial product action proved above implies that at least one of those factors acts nontrivially on $`L=K(C_X)`$. Thus a wild inertia group of $`L/K`$ has an element of order $`q`$. [Local reciprocity and units, Sharifi](https://math.ucla.edu/~sharifi/notes/algnum-ch09.html) · [Compatibility of local and global Artin maps](https://websites.umich.edu/asnowden/teaching/2019/776/cft-04.pdf)

All roots of $`f_X`$ lie in $`L`$ since $`[L:K]=\deg f_X`$ and $`L/K`$ is Galois. Each conjugate generates $`L`$ over $`K`$. At a place of $`L`$ fixed by the chosen inertia element, its action permutes the roots freely in cycles of size $`q`$, and every root in one cycle has the same reduction in the projective line. This includes reduction to infinity. Homogenize the primitive integral polynomial $`f_X`$ to its actual degree. Scale each linear factor at this place to have maximum coefficient norm one. The product has the same norm by multiplicativity of the Gauss norm, so primitivity makes the remaining scalar a unit. Thus all geometric projective zeros of the reduced homogeneous polynomial have multiplicities divisible by $`q`$. Over the perfect field $`\mathbb F_q`$ the form is a $`q`$th power. Equivalently both of its formal partial derivatives vanish.

A nonzero derivative at one sufficiently large auxiliary prime certifies the finite subset-sum bound through width $`30X`$. An unbounded sequence with a nonzero derivative would prove benchmark optimality. Descent of $`C_X`$ to the ray class field of modulus $`9q`$ along an unbounded sequence would also suffice, since the displayed principal units die at that level. The available construction at modulus $`9q^2`$ supplies the action and the necessary congruence. Whether such descent or derivative nonvanishing occurs at unbounded widths is open.
