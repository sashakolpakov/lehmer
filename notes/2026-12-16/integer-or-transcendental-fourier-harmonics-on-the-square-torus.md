# Integer or transcendental Fourier harmonics on the square torus

Let $P$ be the minimal polynomial of a nontorsion reciprocal algebraic unit of degree $2g\ge4$. Choose one root $z_j$ from each inverse pair. Put $H=\ln M(P)$ and fix a positive integer $m$. There is a meromorphic Jacobi function of weight and index zero whose degeneration generates the **signed cyclic resultants** of $P$ at the multiples of $m$. On the fixed square torus, take its logarithmic modulus along the horizontal circle halfway up a period. Its normalized Fourier coefficients $B_k$ have the following exact alternatives.

* If $mH<\pi$, then $B_k=\operatorname{Res}(P,T^{mk}-1)\in\mathbb Z$ for every $k\ge1$.
* If $mH>\pi$, at least one $B_k$ with $1\le k\le (3^g-1)/2$ is transcendental. For a Salem polynomial, $B_1$ itself is transcendental.

A fixed rotation of the elliptic arguments improves this to **one Fourier harmonic for every reciprocal polynomial**, with the same square torus, the same rotation rule and no degree cutoff. The rotated harmonic is algebraic below the threshold and transcendental above it. The squared norm of that first harmonic under angular rotation gives a test directly at the benchmark. Its curvature from the left is zero below the benchmark and at least 16 at or above it, in every degree. Equation (11) gives the precise first-drop criterion.

The equality $mH=\pi$ is impossible because $M(P)$ is algebraic and $e^\pi$ is transcendental. For instance at $m=20$ a proof that the single rotated harmonic is transcendental for every eligible $P$ would give $M(P)>e^{\pi/20}$. Nonreciprocal algebraic integers already satisfy Smyth's larger bound, and reciprocal quadratic nontorsion units have measure at least $(3+\sqrt5)/2$. The threshold $e^{\pi/20}$ is about $1.17009$, below the degree-ten benchmark $1.1762808\ldots$. The outstanding assertion for this bound is that the rotated harmonic takes the transcendental alternative for every eligible polynomial. [Gel'fond–Schneider theorem](https://www.cambridge.org/core/books/abs/irrational-numbers/gelfondschneider-theorem/BEB195D155B5E21FC90467893CFBEE6E) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169) · [Benchmark and the exact dyadic score](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

## The Jacobi function before taking the minimum

Set $c_0=2$, $c_1=c_{-1}=-1$ and for $e\in\{-1,0,1\}^g$ put $c(e)=\prod_j c_{e_j}$. Use the elliptic variables $v,u_1,\ldots,u_g$, and later specialize $e^{2\pi i u_j}=z_j^m$. The quotient is
~~~math
 \mathcal J(v,u;\tau)=\prod_e
   \theta_1\big(\pi(v+e\cdot u)\mid\tau\big)^{c(e)} .
 \tag{1}
~~~
It is invariant under separate period shifts by $1$ and $\tau$ in each variable, and under simultaneous modular transformation of the lattice and elliptic variables. Indeed $\sum_e c(e)A(e)=0$ for every polynomial $A$ of total degree below $2g$. The one-variable weights annihilate constants and linear polynomials, so every such monomial has a vanishing factor in the sum. In the theta transformation law the scalar multiplier and weight contribute a constant exponent, and the Gaussian contributes a quadratic in $e$. For a period shift the sign exponent is linear and the exponential exponent is at most quadratic. All vanish when $g\ge2$. This gives a meromorphic function on the product of the elliptic curves, with the modulus transforming on the full modular group. Modular inversion acts on every $u_j$ as well as on $v$. [Theta translations](https://dlmf.nist.gov/20.2.ii) · [Theta transformations at inversion and translation](https://dlmf.nist.gov/20.7.viii)

Write $b_e=\prod_j z_j^{m e_j}$, $w=e^{2\pi i v}$, $q=e^{2\pi i\tau}$ and $D(w)=\prod_e(1-b_e w)^{c(e)}$. The signed cyclic resultant is
~~~math
 r_k=\operatorname{Res}(P,T^{mk}-1)
     =\prod_{j=1}^g(2-z_j^{mk}-z_j^{-mk})
     =\sum_e c(e)b_e^k .
~~~
Hence $\log D(w)=-\sum_{k\ge1}r_k w^k/k$ near zero. The theta product formula, with its monomial factors canceled by the same vanishing moments, gives the exact lift
~~~math
 \mathcal J=D(w)\prod_{n\ge1}D(q^n w)D(q^n/w).
 \tag{2}
~~~
Here $b_{-e}=b_e^{-1}$. In particular $D$ itself occurs at the degenerating cusp for fixed $w$ away from its poles and zeros. [Jacobi triple product](https://dlmf.nist.gov/20.5.E1) · [Divisor of the cyclic-resultant zeta function](the-first-poles-of-the-cyclic-resultant-zeta-function.md)

## The midpoint of a vertical period

For $t>0$ set $\tau=it/\pi$ and $v=x+\tau/2$. Write $\ell_e=\ln|b_e|$ and $b_e=|b_e|e^{i\theta_e}$. Define
~~~math
 B_k(t)=-2k\sinh(kt)\int_0^1\log|\mathcal J(x+\tau/2,u;\tau)|
                           e^{-2\pi i kx}\,dx .
 \tag{3}
~~~
The integral exists even if the circle contains a zero or pole, by local integrability of a logarithm. The $B_k$ in the theorem are $B_k(\pi)$. For the signed distance $s_e$ from $\ell_e$ to its nearest multiple of $2t$, choose the nearest integer $j_e$ to $\ell_e/(2t)$ and put $s_e=\ell_e-2t j_e$. At ties choose the integer nearer zero, so negating $\ell_e$ negates $s_e$. Then
~~~math
 B_k(t)=\sum_e c(e)e^{ik\theta_e}\cosh(ks_e)
       =\sum_e c(e)\big(b_e e^{-2t j_e}\big)^k .
 \tag{4}
~~~
In fact the $k$th positive Fourier coefficient of $\log|1-ae^{2\pi ix}|$ is $-e^{ik\arg a-k|\ln|a||}/(2k)$ for $a\ne0$. This follows by expanding in the disk, factoring out $a$ outside, and taking the integrable radial limit on the circle. In (2) the factors with $1/w$ reverse the phase, and inversion $e\mapsto-e$ supplies the other half of the vertical periodization. The kernel is
~~~math
 \sum_{n\in\mathbb Z} e^{-k|\ell_e-(2n+1)t|}
       =\frac{\cosh(ks_e)}{\sinh(kt)} .
~~~
Only finitely many factors can have a singularity on the line and the remaining tails are uniformly summable. Finally the weighted list of $b_e$ is closed under complex conjugation and under inversion, since conjugation permutes the reciprocal pairs with possible inversions. In (4) these symmetries make the $e^{ks_e}$ and $e^{-ks_e}$ contributions equal and real. This proves both expressions.

## When folding a root product changes its arithmetic

Choose $|z_j|>1$ from each pair off the circle. Let $s$ be the number of these pairs, listed first. The largest value of $\ell_e$ is $mH$. If $mH<t$, every $j_e=0$ and (4) gives $r_k$.

Take $t=\pi$ and suppose $mH>\pi$. Then the indices attaining the largest radius belong to a single layer $j_e=J\ge1$. Their combined first power sum is
~~~math
   (-1)^s\Big(\prod_{j\le s}z_j^m\Big)
               \prod_{j>s}(2-z_j^m-z_j^{-m})\ne0 .
 \tag{5}
~~~
Every off-circle exponent is forced to be $+1$ and the remaining exponents are free. Each remaining factor is $|1-z_j^m|^2>0$. Thus at least one node of maximal modulus has nonzero total weight after coincident nodes are combined. Nodes of smaller modulus in the same layer cannot coincide with it.

There are at most $(3^g-1)/2$ nodes in this positive layer, since negating an index negates its layer. If its surviving distinct nodes are $w_1,\ldots,w_h$, at least one of its power sums of index $1\le k\le h$ is nonzero. The determinant of $(w_i^k)_{1\le k,i\le h}$ is a nonzero Vandermonde times $\prod_i w_i$. For this $k$ the right side of (4) is the value of the Laurent polynomial
~~~math
          \sum_j X^{-jk}\sum_{e:j_e=j} c(e)b_e^k
                   \quad\text{at } X=e^{2\pi}.
~~~
The coefficients are algebraic and the coefficient of $X^{-Jk}$ is nonzero. A nonconstant rational function over the algebraic numbers takes a transcendental value at a transcendental argument. This proves the second alternative.

The same proof applies on every rectangular complex multiplication torus $\tau=ia/b$ with positive integers $a,b$, using $t=\pi a/b$. These curves are isogenous to the square torus and $e^{2t}$ is again transcendental. Taking $t/m$ tending up to $\ln(1.1762808\ldots)$, with the exact benchmark logarithm as the limit, tests the sharp first-drop threshold. The fixed curve and $m=20$ already test the stated positive bound.

## One harmonic for every reciprocal signature

Fix $\eta=(2+i)/(2-i)$, which has complex absolute value one. Rotate the $j$th multiplicative argument $z_j^m$ to $z_j^m\eta^{3^{j-1}}$. Let $B_1^\eta(t)$ denote (3) with these rotated arguments. This rotation leaves all radii and all $j_e$ unchanged. It gives the exact equivalence
~~~math
 B_1^\eta(\pi)\in\overline{\mathbb Q}
                \quad\Longleftrightarrow\quad m\ln M(P)<\pi .
 \tag{7}
~~~
The conclusion holds for every ordering and orientation of the root pairs.

To prove it, put $h_e=\sum_{j=1}^g e_j 3^{j-1}$. Before using any conjugation symmetry, the first expression in (4) for the rotated data gives
~~~math
 2 B_1^\eta(t)=\sum_e c(e)\eta^{h_e}
           \left(b_e X^{-j_e}+\overline{b_e}^{\,-1}X^{j_e}\right),
       \qquad X=e^{2t}.
 \tag{8}
~~~
The formula uses only inversion symmetry, which the rotated data retain. When every $j_e=0$, it is explicitly algebraic. Otherwise take a largest layer $J>0$ with some $j_e=J$. Its coefficient at $X^{-J}$ in (8) gets contributions from the disjoint layers $j_e=J$ and $j_e=-J$. Each contribution is $\eta^{h_e}$ times an algebraic unit times a signed power of two. Use any prime of a common number field above the Gaussian prime $2+i$. All algebraic units and powers of two have valuation zero there, whereas $\eta$ has positive valuation. The integers $h_e$ are distinct by uniqueness of balanced ternary digits. The summands therefore have pairwise distinct valuations, so their sum is nonzero. At $t=\pi$ the nonconstant Laurent polynomial (8) takes a transcendental value, proving (7). This argument also explains why the rotations can be chosen once for all inputs.

There is a real inequality that avoids testing transcendence. Replace $\eta$ by $e^{2\pi i a}$ and average over $0\le a\le1$. Set $B^{(a)}=B_1^{e^{2\pi i a}}(t)$, and let $U^{(a)}$ be given by the same formula (8) with all $j_e$ set to zero. Orthogonality of the distinct integers $h_e$ gives
~~~math
 \begin{aligned}
 \int_0^1\big(|U^{(a)}|^2-|B^{(a)}|^2\big)\,da
   &=\sum_e c(e)^2\big(\cosh^2\ell_e-\cosh^2 s_e\big) \\
   &\ge 2\big(\cosh^2(mH)-\cosh^2 t\big)_+ .
 \end{aligned}                                                       \tag{9}
~~~
All summands are nonnegative. When $mH>t$, an index of maximal radius and its negative each contribute at least the displayed difference before doubling. When $mH\le t$ the integral is zero. In particular at $t=\pi$ the integral is positive exactly in the transcendental case of (7), and for $mH\ge\pi+\delta$ it has a degree-independent lower bound depending only on $\delta>0$. Proving strict positivity for every eligible $P$ at $m=20$ would give the bound stated above. Neither (8) nor the termwise positivity in (9) supplies a folded layer for every $P$.

## A uniform curvature gap at the exact first-drop threshold

Set $\mathcal E_{P,m}(t)=\int_0^1|B^{(a)}|^2\,da$. The angular average is canonical. Equivalently rotate the $g$ elliptic variables independently with uniform Haar measure, since orthogonality gives the same sum. Write the second difference from the left as
~~~math
 \mathcal K_{P,m}(t)=\lim_{h\downarrow0}
   \frac{\mathcal E_{P,m}(t)-2\mathcal E_{P,m}(t-h)
                           +\mathcal E_{P,m}(t-2h)}{h^2}.
~~~
Let $u$ be the number of reciprocal pairs on the unit circle. Then
~~~math
 \mathcal K_{P,m}(t)=
  \begin{cases}
      0,& mH<t,\\
      \displaystyle\ge16\cdot6^u,&mH\ge t .
  \end{cases}                                                         \tag{10}
~~~
Indeed $\mathcal E_{P,m}(t)=\sum_e c(e)^2\cosh^2(\ell_e-2j_e t)$ by orthogonality. For fixed $t>0$ all the nearest integers stabilize on a common interval just to its left, since there are finitely many $e$. Denote those values by $j_e^-$. At an endpoint tie the squared hyperbolic cosines from the two sides agree. The defining second difference therefore exists and equals
~~~math
       8\sum_e c(e)^2(j_e^-)^2
                    \cosh\big(2(\ell_e-2j_e^-t)\big).
~~~
Every term is nonnegative. If $mH<t$ all those integers vanish. If $mH\ge t$, every index at either extreme radius $\ell_e=\pm mH$ has $|j_e^-|\ge1$. On either extreme, all off-circle signs are forced and each unit-circle pair supplies the squared-weight sum $1+4+1=6$. The two extremes are distinct and give (10), including equality $mH=t$. This proof uses no algebraic independence or root separation. Using the second difference from the right at equality would give zero.

In particular put $t_0=\ln M(P_0)$ for the degree-ten benchmark $P_0$ and take $m=1$. Under the established dyadic score reduction, persistence of the benchmark is equivalent to the following single inequality at the same rectangular torus for every reciprocal candidate of degree at least four:
~~~math
                           \mathcal K_{P,1}(t_0)\ge16 .                 \tag{11}
~~~
A first drop would give a polynomial with curvature exactly zero. Nonreciprocal and quadratic inputs exceed the benchmark by the bounds cited above. One can replace $t_0$ by any smaller positive threshold to test a positive uniform gap. The local formula proves the empty interval $(0,16)$ for the curvature. The assertion that every eligible polynomial occupies the positive branch at $t_0$ remains open. In the original generating function the minimum is taken over these polynomials, so the transformation of (1) alone cannot supply that assertion. [Dyadic score comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

## A single harmonic for Salem polynomials

If $P$ is Salem, its only expanding root is the positive real $M(P)$. In (4) the two off-circle layers and the central layer factor. For all $t>0$,
~~~math
 \frac{B_1(t)}{r_1}
       =\frac{\sinh^2\!\big(\operatorname{dist}(mH,2t\mathbb Z)/2\big)}
                    {\sinh^2(mH/2)} .
 \tag{6}
~~~
The common factor from the unit-circle pairs is $\prod_{j>1}|1-z_j^m|^2$. If $mH>\pi$ the positive layer here consists entirely of the outer nodes in (5), so $B_1(\pi)$ is transcendental. At any torus height the ratio in (6) equals one when $mH\le t$. If $mH\ge(1+\delta)t$ with $\delta>0$, the ratio is at most $(1+\delta)^{-2}$, by $\operatorname{dist}(mH,2t\mathbb Z)\le t$ and the monotonicity of $\sinh v/v$ for $v>0$. This gives a degree-independent relative margin at a specified separation from the threshold.

For general reciprocal polynomials, (5) prevents the outermost shell from disappearing in every harmonic. The fixed rotation in (7) removes the degree dependence in the number of harmonics. The modular invariance in (1) holds for polynomials on either side of any threshold, and leaves the uniform arithmetic alternative at $m=20$ undecided.
