# The minimum cost and digit cap of a quadratic trace power at a Salem number

Fix a Salem number $`1<\beta<\sqrt2`$ of degree $`d`$, set $`x=-\beta`$, $`y=2-x^2`$, and use the original sites $`x,\ldots,x^n`$. An integer coefficient permits repeated uses of its site. Write $`L_n(j)`$ for the least total number of uses, $`\sum_{i=1}^n c_i`$, in a representation $`y^j=\sum_{i=1}^n c_i x^i`$ with integer $`c_i\ge0`$. Write $`D_n(j)`$ for the least possible $`\max_i c_i`$ over the same representations. Put

```math
 a=2-\beta^{-2},\qquad B=\max_{|z|=1,\ z\sim\beta}|2-z^2|.
```

Here $`z\sim\beta`$ means an algebraic conjugate. Then $`1<a<3/2<\sqrt3<B<3`$. For all sufficiently large $`n,j`$,

```math
 B^j\ \le\ L_n(j)\ \le
 \ B^j\left(1+\frac{C_\beta}{\min\{\ln(n+1),j\}^{\,2}}\right).        \tag{1}
```

The same bounds hold for signed integer coefficients with cost $`\sum_i |c_i|`$, at either $`\beta`$ or $`-\beta`$. At fixed $`n`$ the optimal leading coefficient is instead given by a finite linear program and is strictly above one. In (1) the gain over the cost $`3^j`$ of formal binomial expansion is exponential at each fixed source.

Uniformly over $`j\ge1`$ and all sufficiently large $`n`$ depending only on $`\beta`$,

```math
 D_n(j)\asymp_\beta \max\{1,a^j,B^j/n\},\qquad
 \min_{n\ge1}D_n(j)=\left\lfloor(\beta^2-1)a^j\right\rfloor+1.      \tag{2}
```

Either minimum is infinite when no representation exists at the specified width. The two expressions in (2) describe both the exponential scale of the width needed to approach the unrestricted cap and its exact integer value when unlimited width is allowed.

## The conjugate giving the total cost

At the expanding place $`y_+=2-\beta^2\in(0,1)`$, and at the contracting place $`y_-=a`$. The product of the two real factors in $`|N(1-\beta^2)|`$ is $`(\beta-\beta^{-1})^2<1/2`$. Since the norm is a nonzero integer, some unit-circle conjugate $`z`$ satisfies $`|1-z^2|>1`$. The identity $`|2-z^2|^2=1+2|1-z^2|^2`$ gives $`B>\sqrt3`$. Equality with three would force $`z^2=-1`$, which is incompatible with the irreducible Salem polynomial. The maximizing conjugate pair is unique. Equal moduli force equal real parts of the two squared conjugates, hence the original conjugates agree up to sign and complex conjugation. Opposite conjugates cannot occur since a Galois automorphism sending one to $`\beta`$ would give the additional expanding conjugate $`-\beta`$.

Use one representative $`w_h`$ of each neutral conjugate pair of $`x=-\beta`$, choosing $`w_1`$ to be the maximizer. Write $`\phi=\arg(2-w_1^2)`$. In the real vector space of all archimedean coordinates, with one complex coordinate per pair, put $`E(u)=(0,0,u,0,\ldots,0)`$. Then for some fixed $`\rho<1`$,

```math
 \iota(y^j)/B^j=E(e^{ij\phi})+O_\beta(\rho^j).                      \tag{3}
```

Every original site has modulus one in the first neutral coordinate. The triangle inequality proves the lower bound in (1).

## Integral and nonnegative corrections

Let $`P`$ be the monic minimal polynomial of $`x`$. The powers $`x,\ldots,x^d`$ form an integral basis of the order $`O=\mathbb Z[x]`$ because $`x`$ is a unit. The archimedean vectors of this basis span the real embedding space. The polynomial $`P`$ has no positive real root and has positive constant term. There exists an integer multiple $`H(T)`$ of $`P(T)`$ with strictly positive coefficients at every position from zero to its degree. To see this, let $`P(T)=\sum p_iT^i`$. The polynomial $`g(v)=\sum_i p_i v^i(1-v)^{d-i}`$ is strictly positive on $`[0,1]`$. The coefficient of $`T^k`$ in $`(1+T)^{N-d}P(T)`$ divided by $`\binom Nk`$ is

```math
 \sum_i p_i\frac{(k)_i(N-k)_{d-i}}{(N)_d}
     =g(k/N)+O_\beta(N^{-1})
```

uniformly for $`0\le k\le N`$, where falling factorials occur. For sufficiently large $`N`$ the integer coefficients are positive.

A vector of norm $`r`$ therefore has a real nonnegative representation on a fixed initial window at total cost $`O_\beta(r)`$. First solve in the basis $`x,\ldots,x^d`$ with signed real coefficients of size $`O_\beta(r)`$. Add a suitable nonnegative real multiple of $`TH(T)`$ to erase negative coefficients.

If an order point has a real nonnegative representation of cost $`L`$ on $`[1,N]`$, where $`N`$ exceeds that initial window, it has an integer nonnegative representation on the same sites of cost at most $`L+O_\beta(N)`$. Take an integer polynomial on the initial basis with that value, calling it $`A`$, and the real representation $`Q`$. The real polynomial $`Q-A`$ vanishes at every conjugate of $`x`$. Hence $`Q-A=PH_1`$ with a real quotient whose constant term vanishes. Round the coefficients of $`H_1`$ to the nearest integers. The resulting $`A+P[H_1]`$ changes the cost by $`O_\beta(N)`$ and every coefficient by at most $`\|P\|_1/2`$. Cover $`[1,N]`$ by translates of the support of $`H`$ lying within that interval, using at most $`N`$ translates. Add a fixed integer multiple of each translated $`H`$ to ensure nonnegativity, at additional cost $`O_\beta(N)`$. For signed coefficients only the quotient rounding is needed.

## Concentrating positive site weights on the maximizing circle

Every nonzero multiplicative relation among the $`w_h`$ up to a root of unity is impossible. Send a chosen $`w_h`$ to $`-\beta`$ by an automorphism of the normal closure. None of the other chosen neutral representatives can go to either real conjugate, since their preimages are precisely $`w_h,w_h^{-1}`$. Absolute values force the chosen exponent to vanish. [Independence of the Salem angles](../../solved-conjectures/research/lehmer-mahler-measure/many-distinct-binary-sums-at-every-prime-reduction-of-a-salem-number-below-the-square-root-of-two.md#a-finite-pattern-in-the-compact-coordinates)

For the finite frequencies needed below there is an elementary bound

```math
 |1-u|\ge \exp(-C_\beta(M+1))
 \quad\bigl(u=w_1^h\ \text{or}\ u=w_\ell w_1^h,\quad
             |h|\le M,\ u\ne1\bigr).                                \tag{4}
```

Indeed $`1-u`$ is an algebraic integer in the fixed normal closure. At each conjugate its modulus is at most $`1+\beta^{M+1}`$, and its absolute norm is at least one.

Take a large width $`N`$. We claim that all unit vectors $`E(e^{i\theta})`$ have a real nonnegative representation on $`[1,N]`$ of cost at most $`1+C_\beta/(\ln N)^2`$. Put $`M=\lfloor c_\beta\ln N\rfloor`$ with $`c_\beta>0`$ sufficiently small. The nonnegative trigonometric polynomial

```math
 K(t)=\left|\sum_{h=0}^{M} u_h e^{iht}\right|^2,\qquad
 u_h=\sqrt{\frac2{M+2}}\sin\frac{(h+1)\pi}{M+2}
```

has constant Fourier coefficient one, all Fourier coefficients of modulus at most one, and first coefficient $`\cos(\pi/(M+2))=1+O(M^{-2})`$. The first identity follows from $`\sum_h u_h^2=1`$. For the last one, the sine vector satisfies $`u_{h-1}+u_{h+1}=2\cos(\pi/(M+2))u_h`$ with zero boundary values.

Average the sites with indices $`k\in[N/4,N/2]\cap\mathbb Z`$ using weights proportional to $`K(k\arg w_1-\theta)`$. The unnormalized mean weight is $`1+O_\beta(N^{-1/2})`$. In each nonconstant Fourier term the geometric progression averaged over the interval has magnitude at most $`O(1/(N|1-u|))`$. Sum using (4) and the choice of $`M`$. In the weighted mean of $`w_1^k`$ the only constant frequency term is $`e^{i\theta}\widehat K(-1)`$. In the corresponding means of the other $`w_\ell^k`$ there is no constant frequency, by angular independence. Consequently the vector of weighted neutral coordinates is $`(e^{i\theta},0,\ldots,0)+O_\beta((\ln N)^{-2})`$.

Choose an odd integer $`J`$ between $`N/4`$ and $`N/3`$. Alongside every weighted site $`k`$ add site $`k+J`$ with $`\beta^{-J}`$ times its weight. The expanding coordinate cancels exactly since $`x^J=-\beta^J`$ there. The contracting coordinate is $`O_\beta(\beta^{-N/4})`$, and the added neutral contribution and total cost are at most $`\beta^{-J}`$. The error from the desired $`E(e^{i\theta})`$ now has norm $`O_\beta((\ln N)^{-2})`$. Repair it exactly with the nonnegative initial-window construction. The asserted cost bound follows. This builds on the use of the convex hull of the neutral orbit in the Salem walk. [Neutral-coordinate correction for the Salem walk](../2026-12-09/signed-greedy-expansions-and-the-speed-at-lehmers-number.md#a-pressure-bound-at-a-fixed-real-source)

Apply this construction to (3), correcting the $`O_\beta(\rho^j)`$ vector in the same fixed initial window. Multiply by $`B^j`$ and round as above. With $`N=\min(n,\lfloor B^{j/2}\rfloor)`$, the relative rounding cost is $`O_\beta(B^{-j/2})`$ and $`\ln N\gg_\beta\min(\ln(n+1),j)`$ for large $`n,j`$. This gives (1).

For a fixed sufficiently large $`n`$, let $`g_n`$ be the gauge of the convex hull of zero and the $`n`$ site vectors. Its dual formula is the maximum of $`\ell(v)`$ over real linear functionals $`\ell`$ satisfying $`\ell(\iota(x^i))\le1`$ at each site. The positive null polynomial and integral basis ensure the hull contains a neighborhood of zero. Consequently $`g_n`$ is Lipschitz and quotient rounding gives, uniformly in $`j`$,

```math
 L_n(j)/B^j=g_n(E(e^{ij\phi}))+O_{\beta,n}(\rho^j+B^{-j}).           \tag{5}
```

On the neutral unit circle $`g_n(E(u))>1`$. Equality in the triangle inequality at $`w_1`$ would require all sites of positive weight to point in the same direction there. Distinct powers of $`w_1`$ never coincide, so this would leave just one site, whose expanding coordinate is nonzero. Compactness makes the minimum strictly greater than one for each fixed $`n`$. For signed words use the symmetric hull and the same proof, since no two distinct powers differ by a sign either.

## The cap and its transition with width

Write $`A_n(x)`$ for binary sums on the strictly positive sites up to $`n`$. A representation of maximum coefficient $`D`$ means exactly membership in the $`D`$-fold sumset of $`A_n(x)`$. At the contracting coordinate every positive digit sum of cap $`D`$ is strictly below $`D/(\beta^2-1)`$, by summing the even sites. In a maximizing neutral coordinate it has modulus at most $`nD`$. This gives the finite-width lower bound in (2).

For the upper bound use the established interior for this fixed negative Salem base. There is a fixed $`\epsilon>0`$ such that all order points $`t`$ with $`|t_+|\le\epsilon\beta^n`$, $`|t_-|\le\epsilon`$ and $`\max_z|t_z|\le\epsilon n`$ belong to $`A_n(x)`$ once $`n`$ is sufficiently large. The unrestricted binary union consists exactly of the order points with contracting coordinate in $`I=(-\beta/(\beta^2-1),1/(\beta^2-1))`$. [Interior and exact strip, (2)–(3)](how-much-of-the-quadratic-trace-cube-fits-in-a-negative-salem-base.md#which-order-points-have-an-unsigned-representation)

Choose a basis $`x^J,\ldots,x^{J+d-1}`$ of $`O`$ with $`J`$ so large that the sum of the absolute contracting coordinates is below $`\epsilon/2`$. The neutral coordinate sums of absolute values are at most $`d`$, and the expanding sum is fixed. For any integer $`D\ge1`$ and any $`t\in O`$, write each coordinate of $`t`$ in this integral basis as a sum of $`D`$ integers equal to its lower or upper integer quotient by $`D`$. Combining these choices gives $`t=\sum_{\ell=1}^D t_\ell`$ with all $`t_\ell\in O`$. In every embedding, $`t_\ell-t/D`$ is bounded in absolute value by the sum of the basis-vector absolute values there. For $`t=y^j`$, take $`D=\lceil C_\beta\max(1,a^j,B^j/n)\rceil`$. With $`C_\beta`$ large, $`t/D`$ satisfies all the interior inequalities with $`\epsilon/2`$. The rounding errors fit in the other half for all sufficiently large $`n`$, uniformly in $`j,D`$. Thus every $`t_\ell`$ is a binary word, giving the claimed representation.

For an unrestricted width the $`D`$-fold strip sum is exactly $`\{t\in O:t_-\in D I\}`$. Necessity follows by adding the inequalities. For $`D\ge2`$ and any such target, choose an order point $`u`$ whose contracting coordinate is close enough to $`t_-/D`$ to put both $`u_-`$ and $`t_--(D-1)u_-`$ in $`I`$. This is possible since the projection contains the dense group $`\mathbb Z+\beta^{-1}\mathbb Z`$. Use $`D-1`$ copies of $`u`$ and the residual, each with a finite binary representation. The case $`D=1`$ is the original strip. Since $`t_-=a^j`$, the exact formula in (2) follows.

## Exact transfer to reducing primes

Fix $`n=\lfloor\log_2p\rfloor`$. For any fixed

```math
                   0\lt c<\frac{\ln2-\ln\beta}{d\ln B},
```

at every sufficiently large reducing prime the native and modular minima agree at this same width for every $`1\le j\le cn`$. This holds for total nonnegative cost, total signed cost, and the nonnegative digit cap. Indeed there are native total-cost and cap witnesses of size at most $`C_\beta B^j`$ for all $`j`$ and all large $`n`$, by the fixed initial basis, the positive null-polynomial correction and (3). Thus any candidate doing at least as well has coefficient one-norm at most $`C_\beta n B^j`$, including the cap problem. The norm of its difference from $`y^j`$ is at most $`(C_\beta n B^j)^d \beta^n`$. This is below $`2^n\le p`$ uniformly in the stated range. Since the reduction kernel has index $`p`$, the difference must vanish in the order. The converse follows by reducing any native minimizer.

In particular, for any fixed $`b>0`$, the greatest $`j\le cn`$ admitting a representation of total cost at most $`n^b`$ is $`b\ln n/\ln B+O_\beta(1)`$ at every sufficiently large reducing prime. The lower bound uses the actual representations in (1). The upper bound uses the maximizing conjugate and the lifting argument. This identifies the logarithmic stride attained by polynomial-cost witnesses at these fixed sources. [General implications of an observed short return](how-a-short-original-representation-of-one-quadratic-trace-power-forces-growth.md)

## An exact width-thirty minimum at Lehmer's number

Let $`\tau`$ be the Salem root of $`T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1`$. Here $`B=2.88380582\ldots`$, $`a=1.27726685\ldots`$, and the modular stride coefficient above is $`0.0501165\ldots`$. For example the neutral trace closest to zero, $`t=z+z^{-1}`$, lies in $`(-10362/17723,-6847/11711)`$ by Sturm isolation of $`t^5+t^4-5t^3-5t^2+4t+3`$, and $`B^2=9-2t^2`$.

At $`x=-\tau`$ the exact minimum $`L_{30}(16)`$ is $`31\,310\,689`$. An attaining polynomial has the following sites and multiplicities, in matching order,

```math
 \begin{gathered}
  (3,6,8,12,15,17,18,21,22,23),
  \\ (3837471,557148,5713380,7663071,1610114,6643871,113055,
    253410,3420612,1498557).
 \end{gathered}
```

For an integer check, reduce all powers modulo the degree-ten minimal polynomial of $`x`$ in the basis $`1,T,\ldots,T^9`$. The weighted sum above and $`(2-T^2)^{16}`$ have the same remainder. On the coefficient vector of a remainder use the integral linear functional with entries $`(-1,-1,0,1,-2,0,1,1,1,0)`$. Its maximum on $`T^i`$, $`1\le i\le30`$, is one, attained at $`i=3,6,7,8,12,15,17,18,21,22,23,24,27`$. Its value at the target is $`31\,310\,689`$. This proves optimality directly, with an attained cost below $`3^{16}=43\,046\,721`$.
