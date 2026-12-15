# Polynomial interpolation at separated points near the unit circle

Let $`m\ge1`$ be an integer. Let $`w_i=\exp(\rho_i+\mathrm i\theta_i)`$, for $`1\le i\le k`$, with $`|\rho_i|\le1/(10m)`$. Assume distinct angles have circular distance at least $`12/m`$ and that no two nodes have the same angle. For prescribed values $`e_i`$ there is a polynomial $`J`$ supported on degrees $`1,\ldots,2m-1`$ such that

~~~math
J(w_i)=e_i,\qquad \|J\|_1=\sum_{j=1}^{2m-1}|[z^j]J|
\le 2\left(\sum_{i=1}^k|e_i|^2\right)^{1/2}
\le 2\sqrt{k}\max_i|e_i|.
~~~

If the data are closed under conjugation, with conjugate targets at conjugate nodes and real targets at the real nodes, $`J`$ can be taken real. Its constant coefficient vanishes. Both the degree estimate and the permitted radial perturbation are independent of $`k`$.

In particular, if the angular separation is $`c/L`$ with fixed $`c>0`$, use $`m=\lceil12L/c\rceil`$. The radial hypothesis then holds if $`|\rho_i|\le c/[10(12L+c)]`$. If the separation is at least $`12/L`$ and $`L`$ is an integer, degree $`2L-1`$ suffices under $`|\rho_i|\le 1/(10L)`$.

## The evaluation matrix on the circle

For $`1\le j\le2m-1`$, let $`q_j`$ be $`m^{-2}`$ times the number of ordered pairs of integers $`0\le a,b<m`$ with $`a+b+1=j`$. These positive weights sum to one. Define the complex matrix $`E`$ by $`E_{ij}=\sqrt{q_j}\exp(\mathrm i j\theta_i)`$. Its Gram matrix $`EE^*`$ has diagonal one. For $`t=\theta_i-\theta_l`$ with $`i\ne l`$, the corresponding entry has modulus

~~~math
\left|\sum_j q_j e^{\mathrm ijt}\right|
=\left|\frac1m\sum_{a=0}^{m-1}e^{\mathrm iat}\right|^2
=\left|\frac{\sin(mt/2)}{m\sin(t/2)}\right|^2
\le\frac{\pi^2}{m^2\|t\|_{2\pi}^2},
~~~

where $`\|t\|_{2\pi}`$ is the distance to $`2\pi\mathbb Z`$. On each closed semicircle issuing clockwise or counterclockwise from $`\theta_i`$, the $`h`$-th other node is at angular distance at least $`h\Delta`$, with $`\Delta=12/m`$. Count a possible antipodal node on just one side. The off-diagonal absolute row sum is bounded above by

~~~math
\frac{2\pi^2}{m^2\Delta^2}\sum_{h=1}^{\infty}\frac1{h^2}
=\frac{\pi^4}{3m^2\Delta^2}<\tfrac14.
~~~

For $`k=1`$ that row sum is zero. The Hermitian matrix $`EE^*`$ consequently has spectrum in $`[3/4,5/4]`$ by diagonal dominance.

## Moving the nodes radially

Put $`F_{ij}=\sqrt{q_j}\,w_i^j`$. For every $`s\ge1`$, let $`D_s`$ on the rows have diagonal entries $`(m\rho_i)^s`$, and let $`A_s`$ on the columns have diagonal entries $`(j/m)^s`$. Expansion of the radial exponential gives an absolutely convergent series in operator norm,

~~~math
F-E=\sum_{s\ge1}\frac{D_s E A_s}{s!},\qquad
\|F-E\|_{2\to2}\le\sqrt{5/4}\,(e^{1/5}-1).
~~~

Indeed $`\|D_s\|\le10^{-s}`$ and $`\|A_s\|\le2^s`$. Thus every output vector $`y`$ satisfies

~~~math
\|F^*y\|_2\ge
\left(\sqrt{3/4}-\sqrt{5/4}\,(e^{1/5}-1)\right)\|y\|_2
>\tfrac12\|y\|_2 .
~~~

For the last inequality one can use $`e^{1/5}<5/4`$. Therefore $`FF^*`$ is invertible and $`v=F^*(FF^*)^{-1}e`$ has $`Fv=e`$ and $`\|v\|_2\le2\|e\|_2`$. With $`J(z)=\sum_j\sqrt{q_j}v_jz^j`$ the coefficient estimate follows from Cauchy–Schwarz and $`\sum_jq_j=1`$. Averaging $`J(z)`$ with $`\overline{J(\overline z)}`$ preserves conjugation-compatible values and the norm bound.

More generally at angular separation $`\Delta`$ and radial bound $`\max_i|\rho_i|\le\eta/m`$, the same proof bounds the least row singular value below by

~~~math
\sqrt{1-b}-\sqrt{1+b}\,(e^{2\eta}-1),
\qquad b=\frac{\pi^4}{3m^2\Delta^2},
~~~

provided $`b<1`$. Whenever this lower bound is positive, its reciprocal replaces the constant two in the coefficient estimate.
