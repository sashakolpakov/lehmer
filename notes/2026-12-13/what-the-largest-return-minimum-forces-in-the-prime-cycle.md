# What the largest return minimum forces in the prime cycle

Let $p$ be prime, $n=\lceil\log_2p\rceil$, and let $x\in\mathbb F_p^\times$ have order greater than $2n$. Put $`L_m=\{f\in\mathbb Z[T]_{<m}:f(x)=0\bmod p\}`$, where the subscript denotes polynomials of degree strictly less than $m$. Write $H_i(m)$ for the least coefficient height at which $L_m$ contains $i$ linearly independent vectors. All logarithms other than $\log_2$ are natural.

**Binary collisions at every prime.** There is an absolute $C$ such that, for all sufficiently large $p$, the condition $H_n(n)>Cn\sqrt{\ln(2n)}$ implies the existence of a monic irreducible nontorsion unit polynomial $P$, of degree $e\le\ln p/(\ln n+4)$ and Mahler measure $M(P)<2$, with the following property. For every signed polynomial $F$ of degree below $n$ with coefficients in $`\{-1,0,1\}`$,
```math
                    F(x)=0\pmod p\quad\Longleftrightarrow\quad P\mid F.       \tag{1}
```
In particular the binary subset sums on **every mask of positions** have exactly the same equality partition at $x$ and at a complex root of $P$.

If $H_n(n)\ge p^\epsilon$ for fixed $0<\epsilon<1$, the polynomials $P$ can be taken from a single finite list depending only on $\epsilon$. Every mask $I\subseteq[0,n)$ then has at least $2^{c_\epsilon |I|}$ distinct binary sums with an absolute-in-$`p`$ constant $c_\epsilon>0$. Thus a sequence of marks of order greater than $2n$ with $\ln |\Sigma_n(x)|=o(n)$ necessarily satisfies $H_n(n)=p^{o(1)}$. The estimates below give the size and multiplicity of every unbounded successive minimum at marks where $H_n(n)\ge p^\epsilon$.

## From large independent returns to exact signed collisions

Let $S$ be the binary support on the $n$ positions. If the digit cube $[0,K]^n$ covers $\mathbb F_p$, choose a lift $a(t)$ in that cube for each residue $t$. For each standard basis vector $v_i$ the return vectors $a(t)+v_i-a(t+x^i)$ have coefficient height at most $K+1$. Summing over $t\in\mathbb F_p$ yields $pv_i$. Thus $H_n(n)\le K+1$. In particular, $K+1<H_n(n)$ implies $KS\ne\mathbb F_p$.

Set $Q=\ln p$, $w=\ln n+4$ and $b=\lfloor Q/w\rfloor$. Since $n\ge4b+6$ eventually, failure of coverage for $K=\lceil C_0e^w\sqrt{\ln(2n)}\rceil$ gives a primitive positive-degree integral polynomial $D$ vanishing at $x$ with nonzero endpoints, and an integer $c$ such that
```math
                  1\le\deg D\le c\le b,\qquad
                  (n-2c-1)\ln M(D)+wc\le Q.                               \tag{2}
```
Here $C_0$ is the absolute covering constant of the earlier finite inverse. The present hypothesis ensures failure of coverage on increasing the absolute $C$. [Finite inverse, equation (4)](../2026-12-09/the-digit-alphabet-needed-to-cover-every-multiplier-above-an-order-cutoff.md#a-cube-covering-bound-in-the-finite-inverse)

Since $Q\le n\ln2$ and $wc>(2c+1)\ln2$, (2) yields $M(D)<2$. Both nonzero endpoints are units. Therefore some monic irreducible factor $P$ of $D$ vanishes at $x$, is a unit polynomial, and has $M(P)\le M(D)$. If $P$ were cyclotomic of order $q$, then $`q\ge\mathop{\mathrm{ord}}_p(x)>2n`$. If $q$ has $k$ distinct prime divisors, their increasing list has $`j`$th member at least $j+1$, hence $q/\varphi(q)\le k+1\le1+\log_2 q$. The resulting bound $\varphi(q)\ge q/(1+\log_2q)$ exceeds $b$ for $q>2n$ and all sufficiently large $n$. This excludes a cyclotomic factor at the mark.

For $P\nmid F$ of the stated type, the nonzero integer $`\mathop{\mathrm{Res}}(P,F)`$ has absolute value at most $n^eM(P)^{n-1}$ by direct evaluation at the complex roots of $P$. Its logarithm is bounded by
```math
              Q-wc+2c\ln M(P)+e\ln n < Q
```
using $e\le c$ and $w=\ln n+4$. If $F(x)=0$ the resultant is divisible by $p$, which is impossible. This proves (1).

Under $H_n(n)\ge p^\epsilon$ instead take $w=(\epsilon/2)Q$. The same proof applies for all sufficiently large $p$, now with degree at most $2/\epsilon$. The coefficient bound $|P_j|\le\binom e j M(P)$ gives the fixed finite list. For each member choose a conjugate $z$ with $|z|>1$, which exists by Kronecker's theorem, and choose $k$ with $|z|^k\ge2$. In a fixed residue class modulo $k$ the largest term of any nonzero signed word strictly dominates all earlier terms at $z$. By (1) the powers in this class are dissociated at $x$. Some class contains at least $|I|/k$ positions of any specified mask. Taking the largest $k$ in the finite list proves the binary bound. The constant also works simultaneously for all masks at the mark.

The measured minimum also gives an explicit binary rate. Take $w=\ln(H_n(n)/(A\sqrt{\ln(2n)}))$ with an absolute $A$ large enough that the required $K+1$ is below $H_n(n)$. Under the polylogarithmic threshold, on enlarging $C$ if necessary, $w\ge\ln n+4$. The same proof gives (1) with $e\le Q/w$. Dimitrov's Schinzel–Zassenhaus theorem applied to the reciprocal of $P$ gives a conjugate $|z|\ge2^{1/(4e)}$. Thus $k=4e$ works for the dissociation argument. For each mask $I$,
```math
  \log_2 |\Sigma_I(x)|
    \ge \frac{|I|}{4e}
    \ge \frac{|I|}{4\ln p}\ln\!\left(\frac{H_n(n)}{A\sqrt{\ln(2n)}}\right).
```
In particular if $H_n(n)\ge p^\epsilon$, the coefficient of $|I|$ on the right is at least $\epsilon/4-o(1)$. [Dimitrov, The Schinzel–Zassenhaus conjecture](https://annals.math.princeton.edu/articles/22975)

## The number and size of the large minima

Fix any monic irreducible unit polynomial $P$ and any mark with $P(x)=0$. Let $s\ge0$ be fixed, $1\le q\le\infty$, and $q'$ the conjugate exponent. Define $H_i^{(q,s)}(m)$ using the norm $`\|(e^{-sj}f_j)_{j<m}\|_q`$. For all $m\ge2e$ set
```math
 R_z=\|((e^s|z|)^j)_{j\lt m}\|_{q'},\qquad
 L=\left(p\Big/\prod_{P(z)=0}R_z\right)^{1/e}.
```
The product counts every complex root once. The first $m-e$ minima are at most $`\|P\|_1`$. The remaining $e$ satisfy, with constants depending only on $P,s$,
```math
       L\le H_{m-e+i}^{(q,s)}(m)\le C_{P,s}\big(L+m^{1/q}\big),
       \qquad 1\le i\le e.                                               \tag{3}
```
For $s>0$, one can replace $m^{1/q}$ by $1$. The inequality holds for every marked prime and all $q$, including both endpoints.

Indeed the $m-e$ shifts of $P$ span the kernel of evaluating coefficient vectors in $\mathbb Q(\alpha)$ for a root $\alpha$ of $P$. The image of the modular returns lies in the index-$`p`$ kernel ideal $\mathfrak p$ of $\mathbb Z[\alpha]\to\mathbb F_p$. If $a=f(\alpha)\ne0$ belongs to this ideal, $p$ divides its algebraic norm. Hölder's inequality gives $`|f(z)|\le R_z\|f\|_{q,s}`$ at each root. Their product proves the lower bound.

For the upper bound, apply the Minkowski embedding of the order and divide each embedding coordinate by its radius $R_z$. Each member of a complex pair gets the same scale on its two real coordinates. The covolume of the resulting ideal lattice is $c_P p/\prod_z R_z=c_P L^e$. In the product of real intervals and complex unit disks its first minimum is at least $L$, by the same norm bound. Minkowski's second theorem therefore supplies $e$ independent elements $a$ of the ideal with $|\sigma(a)|\le C_P LR_{\sigma(\alpha)}$ for all embeddings $\sigma$.

To lift each element with controlled coefficients, let $J_z=P(T)/((T-z)P'(z))$, the interpolation polynomial equal to one at $z$ and zero at all other roots. Put $d=m-e$ and $\rho=e^s|z|$. Use one of the following polynomials, which all retain the values of $J_z$ at the roots and have degree below $m$:
```math
  B_z(T)=
  \begin{cases}
    J_z(T), & \rho<1,
    \\ J_z(T)(T/z)^d, & \rho>1,
    \\ J_z(T)\displaystyle\frac{1}{d+1}\sum_{j=0}^{d}(T/z)^j, & \rho=1 .
  \end{cases}
```
In each case $`\|B_z\|_{q,s}\le C_{P,s}/R_z`$. For $\rho<1$ the geometric sequence has bounded $\ell^1$ norm. For $\rho>1$ its norm is comparable to $\rho^{m-1}$ uniformly in $q'$. At $\rho=1$ convolution with the averaged sequence costs at most $`\|J_z\|_{1,s}(d+1)^{-1+1/q}`$ by Young's inequality, and $d+1\ge m/2$. Consequently $b(T)=\sum_\sigma \sigma(a)B_{\sigma(\alpha)}(T)$ has real coefficients, evaluates to $a$ in all embeddings, and has coefficient norm at most $C_{P,s}L$.

Choose an integral representative $g(T)$ of $a$ in degree below $e$. Then $g-b=Ph$ over the reals. Subtract $P$ times the coefficientwise rounding of $h$ from $g$. This integral polynomial still represents $a$, and differs from $b$ by a vector whose unweighted coefficient height is at most $`\|P\|_1/2`$. The resulting weighted norm error is at most $`\frac12\|P\|_1m^{1/q}`$, bounded in $m,q$ for $s>0$ by using the convergent geometric weights. These $e$ lifts and the $m-e$ shifts of $P$ are independent. Bounding both sets gives (3).

## Counting conjugates on a specified circle

Write $\Psi_P(s)=\sum_z (s+\ln|z|)_+$ and $`u_s=\#\{z:e^s|z|=1\}`$. Directly from the geometric sequences,
```math
                \prod_z R_z\asymp_{P,s}
                \exp(m\Psi_P(s))\,m^{(1-1/q)u_s}.
```
At width $m=\lfloor c\ln p\rfloor$ with $c\Psi_P(s)<1$, the quantity $L$ dominates $m$. At every reduction of $P$, all $e$ final minima therefore have the common logarithmic profile
```math
 \ln H_{m-e+i}^{(q,s)}(m)
  =\frac{\ln p-m\Psi_P(s)}{e}
    -\frac{(1-1/q)u_s}{e}\ln m+O_{P,s}(1).                              \tag{4}
```
Taking $q=1$ and $q=\infty$ and subtracting gives $(u_s/e)\ln m+O_{P,s}(1)$. Alternatively the jump of the slope of $\Psi_P$ at $s$ counts the same roots. For every fixed $s\ge0$ one can choose $c$ small enough to observe this profile. Replacing $x$ by $x^{-1}$ and $P$ by its monic reciprocal accesses the exterior circles through the same formula.

In particular, at width $n$ and $s=0$ the hypothesis $H_n(n)\ge p^\epsilon$ gives a finite list with $M(P)<2$. Formula (4), equally valid with the stated rounding of $n$, applies uniformly over that finite list. Exactly $e$ minima grow as a positive power of $p$ and all preceding minima stay bounded. The exponent is $(1-\log_2 M(P))/e$, and the coefficient of $-\ln n$ in each last logarithm is $(1-1/q)u_0/e$. The finite-list conclusion treats the large-minimum regime. The binary problem still requires a uniform positive growth rate along sequences where $H_n(n)=p^{o(1)}$.

## An absolute count in a shrinking binary Fourier shell

At a mark with $H_n(n)\ge p^\epsilon$ fix its label $P$ and let $z_1,\ldots,z_e$ be its conjugates. For $h\in\mathbb F_p$ put $D(h)=1-\prod_{j<n}\cos^2(\pi h x^j/p)$. Count each residue $h$ in the shell
```math
       1-e^{-\pi^2 a^2}\lt D(h)\le1-e^{-\pi^2 b^2}.
```
Suppose $0\le a<b=o(1)$, $a/b$ stays bounded away from one, and
```math
          b\left(p\big/(M(P)^n n^{u_0/2})\right)^{1/e}\longrightarrow\infty.
```
Then the shell count is
```math
        (1+o(1))\,
        \frac{p\,\omega_e(b^e-a^e)}{C(P)M(P)^n n^{u_0/2}},                \tag{5}
```
where $\omega_e$ is the Euclidean unit-ball volume. The error tends to zero uniformly over the fixed finite list. The constant is explicit. Form the Vandermonde matrix $V=(z_i^j)_{i\le e,0\le j<e}$ and the two positive definite matrices
```math
      G_- = \left(\frac1{1-z_i\overline{z_k}}\right)_{|z_i|,|z_k|<1},
      \qquad
      G_+ = \left(\frac1{z_i\overline{z_k}-1}\right)_{|z_i|,|z_k|>1}.
```
An empty determinant is one. Then $C(P)=\sqrt{\det G_-\det G_+}/|\det V|$.

Indeed the section $B$ of $L_n$ spanned by shifts of $P$ is exactly the integral kernel of the $e$-by-$`n`$ power-coordinate matrix $A$ whose columns are coefficients of $T^j\bmod P$. Its first $e$ columns are the identity. The normalized Euclidean covolume formula for this primitive kernel gives $\det B=\sqrt{\det(AA^{\mathsf T})}$. For example, writing $`A=[I\,|\,C]`$ gives kernel basis columns $`[-C^{\mathsf T}\,|\,I]^{\mathsf T}`$ and the identity $\det(I+C^{\mathsf T}C)=\det(I+CC^{\mathsf T})$. The rows of $VA$ are $`(z_i^j)_{j\lt n}`$. Divide each exterior row by $z_i^n$ and each unit-circle row by $\sqrt n$. The Gram matrix of these rescaled rows tends to the block diagonal matrix with blocks $G_-$, $G_+$ and the identity. This follows from summing the geometric series, including cross terms between an interior and exterior row whose product of radii is one. The two infinite geometric Gram matrices are positive definite since distinct bases give independent sequences, also after inversion of the exterior roots. Thus $\det B\sim C(P) M(P)^n n^{u_0/2}$.

The shift vectors have Euclidean norms at most $`\|P\|_2`$. The next independent minimum is at least $L$ from (3) with $s=0,q=2$, and this is a positive power of $p$ up to logarithms. The orthogonal-section shell estimate consequently has mesh $O_P(1/L)$, error $o(1)$ under the displayed conditions on $a,b$, and leading count $p\omega_e(b^e-a^e)/\det B$. Substituting the covolume gives (5). [Binary Fourier shell estimate, equations (1)–(2)](counting-binary-fourier-shells-across-a-gap-in-the-dual-minima.md#counts-for-the-exact-loss)

## A finite-group criterion with arbitrarily slowly increasing dimension

Choose any positive real function $g(p)\to\infty$ with $g(p)=o(\sqrt{\ln p})$. Retain only the marks of order greater than $2n$ with $H_n(n)\ge p^{1/g(p)}$. Let $r(x)$ count the minima of their modular return lattice exceeding $p^{1/(2g(p))}$. With the minimum of an empty set interpreted as $+\infty$,
```math
 \liminf_{p\to\infty}\ \min_{x\ \text{retained}}
    \frac{\ln p-r(x)\ln H_n(n)}{n}
    =\inf_{\alpha\ \text{nontorsion algebraic unit}}\ln M(\alpha).          \tag{6}
```
At every sufficiently large retained mark, $1\le r(x)\le 2g(p)$. All quantities on the left can be defined using only the ordinary powers in the finite cyclic group. The choice of $g$ may be made in advance and may diverge arbitrarily slowly. A fixed bound for $g$ only tests bounded degrees.

We give degree-uniform estimates to justify the moving threshold. Suppose a monic irreducible unit polynomial $P$ of degree $e$ vanishes at $x$ modulo $p$. Write $M=M(P)$ and $X=(p/M^m)^{1/e}$. For $m\ge3e$, all the first $m-e$ minima are at most $`\|P\|_1\le2^eM`$, and
```math
       X/m\le H_{m-e+i}(m)\le 2^e M+2M^2X,\qquad 1\le i\le e.               \tag{7}
```
For the lower bound, if a return $F$ is not divisible by $P$, its algebraic norm is nonzero and divisible by $p$, whereas its modulus is at most $`(m\|F\|_\infty)^eM^{m-1}`$.

For the upper bound use width $v=m-e+1$ and the real zonotope $Z$ generated by the segments $[-\alpha^j,\alpha^j]$, $0\le j<v$, in the power coordinates of $\mathbb Z[\alpha]$. Its volume is at least $2^e M^{v-e}$. Indeed let $A$ be the companion matrix of multiplication by $\alpha$. The first $e$ columns of the zonotope are the identity and the last $e$ columns form $A^{v-e}$. These are disjoint lists of positions. Take $k$ equal to the number of expanding roots. The spectral radius of the $`k`$th exterior power of $A^{v-e}$ equals $M^{v-e}$. The sum of the absolute entries of this exterior power dominates its spectral radius. Each entry is, up to sign, a determinant using $k$ of the last columns and $e-k$ identity columns. These are distinct selections in the determinant formula for the volume of a zonotope. The argument includes $k=0$ with the empty minor one.

The marked kernel ideal has covolume $p$ in power coordinates. By Minkowski's first theorem, $2(p/M^{v-e})^{1/e}Z$ contains a nonzero point of this ideal. Its real coefficient representation lifts to an integral polynomial $F$ of width $v$, with added height at most $`\|P\|_1/2`$, by the cofactor rounding used for (3). Since $F(\alpha)\ne0$, its first $e$ shifts are independent modulo $P$ over $\mathbb Q$. They fit at width $m$. Together with the $m-e$ shifts of $P$ they establish (7), using $(m-v+e)/e=(2e-1)/e\le2$.

At a retained mark use (2) with $w=\ln p/(2g(p))$. This eventually exceeds $\ln n+4$, and $C_0 e^w\sqrt{\ln(2n)}+2<H_n(n)$. It gives a nontorsion unit label with $e\le2g(p)$ and $M<2$, just as in (1). As $g(p)^2=o(\ln p)$, the quantity $2^eM$ is smaller than $p^{1/(2g(p))}$ by a factor tending to infinity uniformly. By (7), $H_n(n)\le16X$ for all sufficiently large retained marks. The last $e$ minima are all at least $H_n(n)/(16n)>p^{1/(2g(p))}$, while the preceding ones are below that cutoff. Thus $r(x)=e$. Also (7) gives the uniform estimate
```math
      \left|\frac{\ln p-r(x)\ln H_n(n)}{n}-\ln M(P)\right|
            \le \frac{e\ln(16n)}{n}=o(1). 
```
This proves the lower inequality in (6).

For the other direction, fix any nontorsion unit $\alpha$ with $M(\alpha)<\sqrt2$. Its minimal polynomial has a root modulo infinitely many primes: for any finite product $B$ of primes its values at integer multiples of $B$ are congruent to its constant coefficient $\pm1$ at those primes and are unbounded. At any root prime the order $q$ satisfies $p\le |N(\alpha^q-1)|\le2^e M^q$, so $q>2n$ eventually. Formula (3) or (7) gives $H_n(n)\ge n^{-1}(p/M^n)^{1/e}\ge p^{1/g(p)}$ eventually. These primes are all retained, and the observed expression tends to $\ln M(\alpha)$. The infimum over such units equals the unrestricted infimum: the polynomial $T^3-T-1$ has its single real root between $1$ and $\sqrt2$ and a conjugate complex pair of modulus less than one. This proves (6). A uniform bound keeping the left side of (6) positive as the measured dimension grows remains open.
