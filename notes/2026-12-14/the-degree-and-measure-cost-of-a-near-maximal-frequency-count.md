# The degree and measure cost of a near-maximal frequency count

Let $p$ be prime, $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$, $m=a-1$, and let $x\in\mathbb F_p^\times$ have order at least $n$. With $e(t)=\exp(2\pi it)$, put

```math
 F_x=\frac1p\#\left\{\xi:\left|\sum_{j=0}^{a-1}e(\xi x^j/p)\right|\ge a-1\right\},
 \qquad X_x=-\ln F_x,\qquad c_0=\ln(6/5).
```

Along any sequence with $p\to\infty$, **$`X_x=o(a)`$ if and only if $x$ is a root modulo $p$ of a monic irreducible unit polynomial $P$ with $H=\ln M(P)=o(1)$ and $d\ln a=o(a)$, where $d=\deg P$.** The polynomial may vary with the input. The estimates below also compare every generator of one fixed index with generators of another index at the same prime.

We use two results of the supplied manuscript *Near-maximal exponential sums modulo a prime — consolidated work*, dated 14 December 2026. First, for $a\ge512$ and $0<c\le c_0$, a violation $F_x>e^{-ca}$ gives a monic reciprocal irreducible unit polynomial $P$ with $P(x)=0\bmod p$, $0<H<c$ and even degree $8\le d<\lceil(ca+4)/\ln2\rceil$. Second, each counted $\xi$ gives a lift of $\xi(x-1)(1,x,\dots,x^{m-1})/p$ of Euclidean norm at most $1/2$. Indeed, after rotating the sum to a positive real number, the centered phases $u_j$ satisfy $\sum u_j^2\le1/16$ and their adjacent differences give the lift. [Obstruction (B2) and the Fourier estimate](near-maximal-frequency-counts-at-orders-with-small-totient.md#the-finite-resultant-test)

## Reading a block of $d$ coordinates

Use a polynomial $P$ given by this obstruction. No nonzero polynomial $Q$ of degree less than $d$ with coefficient magnitudes at most $a$ can vanish at $x$. Otherwise its nonzero integer resultant with $P$ would be divisible by $p$, whereas $`|\mathop{\mathrm{Res}}(P,Q)|\le e^{(d-1)H}(ad)^d<p`$, by $\ln p>(2^a-1)\ln2$ and $a\ge512$.

Write $K=\lfloor m/d\rfloor$ and $R=(2K)^{-1/2}$. In at least half of the first $K$ disjoint blocks of $d$ coordinates, the lift has squared norm at most $R^2$, since its total squared norm is at most $1/4$. Multiplication by $(x-1)x^{id}$ permutes the frequencies at every block $i$. Hence $F_x\le2\mu(B_R)$, where $\mu$ is the uniform law of $\eta(1,x,\ldots,x^{d-1})/p$ modulo one, and $B_R$ is the image of the Euclidean ball.

Add independent noise in every coordinate with density $(a+1)^{-1}|\sum_{j=0}^a e(jt)|^2$. The sum has Haar law on the torus: the noise has Fourier support in $[-a,a]^d$, and the only frequency there annihilating $\mu$ is zero. With coordinates centered in $[-1/2,1/2]$, use $|\sin\pi t|\ge2|t|$ to get $`\mathbb E\|T\|_2^2\le d/(8(a+1))\le R^2/4`$. Thus the noise has norm at most $R$ with probability at least $3/4$. Writing $\kappa_d$ for the volume of the Euclidean unit ball gives

```math
 F_x\le\frac83\,\kappa_d(2/K)^{d/2}
     \le\frac83\left(\frac{8\pi e}{a-1}\right)^{d/2}.                  \tag{1}
```

Here $\kappa_d\le(2\pi e/d)^{d/2}$ by Gaussian integration and $Kd\ge m/2$. More generally (1) holds for any $`x\in\mathbb F_p\setminus\{0,1\}`$ and $1\le d\le a-1$ such that every nonzero integer polynomial of degree less than $d$ and coefficient magnitudes at most $a$ is nonzero at $x$ modulo $p$. The block argument above uses only this congruence hypothesis.

For an exact integer cutoff define $D(a)$ as the largest of $10$ and all even integers $d$ satisfying

```math
 8\le d<\left\lceil\frac{ac_0+4}{\ln2}\right\rceil,\qquad
 \frac83\,\kappa_d\left(\frac2{\lfloor(a-1)/d\rfloor}\right)^{d/2}
       > e^{-ac_0}.
```

Let $L_D$ be the least Mahler measure among primitive irreducible noncyclotomic integer polynomials with nonzero constant term and degree at most $D$. Then **$`F_x\le L_{D(a)}^{-a}`$ for every eligible $x$ and $a\ge512$.** Indeed $1<L_{D(a)}<6/5$ by Kronecker's theorem, coefficient finiteness and the degree-ten example. A violation with $c=\ln L_{D(a)}$ would give a polynomial of degree at most $D(a)$ with $M(P)<L_{D(a)}$. A simpler ceiling bound for $D(a)$ is the larger of $10$ and $\lceil 2(ac_0+\ln(8/3))/\ln((a-1)/(8\pi e))\rceil-1$. Thus the required degree is at most $(2c_0+o(1))a/\ln a$. [Degree-ten example](one-order-interval-for-near-maximal-exponential-sums.md#equality-of-the-admissible-exponents)

For example $D(512)=68$ and $D(1024)=108$. For either width the upper and lower substitutions $333/106<\pi<355/113$ give the same largest passing even $d$ through $a-1$ in the second test, using $\kappa_d=\pi^{d/2}/(d/2)!$ and $e^{-ac_0}=(5/6)^a$. Both maximizing degrees pass the first test.

## Adding the degree and measure terms

For the same marked polynomial,

```math
 F_x\le(1-1/a)^{-1}\left(\frac{\pi e}{2d}\right)^{d/2}
                       \exp(-(m-d)H).                                    \tag{2}
```

Here are the kernel details. Use the Fourier convention $`\widehat f(y)=\int f(t)e(-yt)\,dt`$. Sections 3–4 of the supplied manuscript use the function

~~~math
 f(t)=\max(0,1-|3t/2|)^3(1+9|t|/2).
~~~

They prove that this function has $0\le f\le1$, $\widehat f\ge0$, $`\|f'\|_\infty=8/3`$, $f(t)\ge\exp(-27t^2/2)$ for $|t|\le1/2$, and $\sum_{k\in\mathbb Z}\widehat f(bk+s)\le\max(1/b,4/5)$ for all $b>0$ and $s\in\mathbb R$.

Orthonormalize the coefficient vectors of $P,TP,\ldots,T^{m-d-1}P$ in that order. In their $m-d$ directions use factors $f$ and in $d$ orthogonal directions use $g(t)=\exp(-2dt^2)$. Their product $G$ is at least $e^{-d/2}$ on the ball of radius $1/2$, since $d\ge8$. Periodize and convolve with independent Fejér kernels of degree $B-1$, where $B=\lceil e^{10a}\rceil$. This gives a nonnegative trigonometric polynomial. Its value on that ball is at least $(1-1/a)e^{-d/2}$. Indeed the zero translate alone gives $`G(v)-\mathop{\mathrm{Lip}}(G)\sqrt{m/(8B)}`$, by the same noise estimate. The gradient bound $`\mathop{\mathrm{Lip}}(G)\le\sqrt m\max(8/3,\sqrt{4d/e})\le2a`$ gives the stated error for $a\ge512$. The compact factors and Gaussian decay justify periodization.

On averaging over the prime subgroup, every surviving Fourier label has degree below $m$ and coefficients of magnitude below $B$. It is an integer multiple of $P$: otherwise $p$ divides a nonzero resultant bounded by $e^{(m-1)H}(mB)^d<p$. The logarithm of this upper bound is less than $20a^2<(2^a-1)\ln2$. All Fourier factors are nonnegative, so drop the Fejér weights and sum over the full lattice of polynomial multiples. The $d$ perpendicular factors give $\widehat g(0)^d=(\pi/(2d))^{d/2}$. In each of the $m-d$ other coordinates the integer progression has step the corresponding Gram–Schmidt length $b_i\ge M(P)$. Its residual polynomial is $P$ times a monic real polynomial, so its Euclidean coefficient norm is at least its Mahler measure and hence at least $M(P)$. Sum over the coefficients of $P,TP,\ldots$ in that order, applying the bound on $\widehat f$ at each step. Since $M(P)<6/5$, each progression costs at most $1/M(P)$. Division by the lower kernel value proves (2).

## A lower bound from any marked unit polynomial

Let $P$ now be any monic irreducible unit polynomial with $P(x)=0\bmod p$ and $d\le a$. Write $V$ for the $a$ by $d$ integer matrix whose $`j`$th row lists the coefficients of $T^j\bmod P$, starting at $j=0$. Its first $d$ rows form the identity. Multiplying $V$ by the Vandermonde matrix of the conjugates gives the matrix $(z_i^j)$. Hadamard's inequality in those columns gives

```math
 \sqrt{\det(V^{\mathsf T}V)}
 \le\frac{a^{d/2}e^{(a-1)H}}{\sqrt{|\mathop{\mathrm{disc}}P|}} .
```

The lattice $\mathbb Z^d+\mathbb Z(1,x,\ldots,x^{d-1})/p$ has covolume $1/p$. Set $`B=\{w:\|Vw\|_2\le1/(\sqrt2\,\pi)\}`$. Averaging a translate of $B/2$ over a fundamental domain yields at least $`p\,\mathop{\mathrm{vol}}(B)/2^d`$ lattice points for some translate. Subtract any one of these points from them all. The differences lie in $B$ and correspond to distinct frequencies, since $B$ contains no nonzero integer vector and differences between the original points lie in $B$. Each frequency is counted by $1-\cos(2\pi t)\le2\pi^2t^2$. The cube inscribed in the unit ball gives $\kappa_d\ge(2/\sqrt d)^d$. Consequently

```math
 F_x\ge\sqrt{|\mathop{\mathrm{disc}}P|}\,
             (\sqrt2\,\pi\sqrt{ad})^{-d}e^{-(a-1)H}.                   \tag{3}
```

The argument applies to any squarefree monic polynomial of degree at most $a$ with a root at $x$. For a reducible host one can take a marked irreducible divisor. [Earlier ellipsoid estimate](counting-the-original-power-directions-with-bounded-total-angular-defect.md)

## Changing generators at the same prime

When $X_x/a<c_0$, let $c$ decrease to $X_x/a$ in the obstruction above. At this fixed input only finitely many polynomials meet the degree and measure bounds, so one recurs with $H\le X_x/a$. For that polynomial (1) gives $d\ln((a-1)/(8\pi e))\le2(X_x+\ln(8/3))$. These two bounds prove necessity in the opening equivalence, and (3) proves sufficiency.

Suppose $y^u=x^v$ in $\mathbb F_p^\times$, for positive integers $u,v$. The monic polynomial $P_v(Z)=\prod_{P(z)=0}(Z-z^v)$ is integral even when it has repeated roots, and $\ln M(P_v)=vH$. Since $P_v(x^v)=0\bmod p$, a monic irreducible divisor of $P_v(T^u)$ is marked at $y$. Its degree $d'$ is at most $ud$ and its logarithmic measure at most $vH$. If $ud\le a$, (1) and (3) give the explicit same-prime transfer

```math
 X_y\le vX_x+
     \frac{2u\ln(\sqrt2\,\pi a)}{\ln((a-1)/(8\pi e))}
                     \left(X_x+\ln(8/3)\right).                        \tag{4}
```

Here $X_y$ uses the original width $a$. This holds for every such $y$. For fixed $u,v$ and $X_x/a<c_0$, the condition $ud\le a$ holds for all sufficiently large $a$ by (1). The coefficient of $X_x$ in (4) tends to $v+2u$.

For normalized exponents the additive estimate gives the stronger comparison

```math
 \frac{X_y}{a}\le\max(v,2u)\frac{X_x}{a}
                      +O_{u,v}\!\left(\frac{\ln\ln a}{\ln a}\right).
```

Indeed (1) gives $d=O(a/\ln a)$ uniformly in the indicated range. In (2) one can therefore replace $d\ln d/a$ by $d\ln a/a$ at a cost $O(\ln\ln a/\ln a)$, since their difference is $(d/a)\ln(a/d)$. This gives $H+d\ln a/(2a)\le X_x/a+O(\ln\ln a/\ln a)$. Applying (3) at $y$ costs at most $vH+u d\ln a/a+O_u(d/a)$, proving the comparison.

For fixed indices $I,J$ dividing $p-1$, take any element $x$ of index $I$. It has a primitive $`I`$th root $g$: a unit exponent modulo $(p-1)/I$ lifts to a unit exponent modulo $p-1$ by the Chinese remainder theorem. Then $y=g^J$ has index $J$, and $y^{I/b}=x^{J/b}$ for $b=\gcd(I,J)$. Thus (4) compares the smallest $X/a$ over all generators of the two indices at the very same prime; interchange $I,J$ for the reverse inequality. On any sequence of primes admitting both indices, a uniform positive exponent at one index is equivalent to a uniform positive exponent at the other. In particular this applies to indices one and two at every sufficiently large odd prime, and to every fixed finite list on primes where those indices occur. The estimate depends on the indices. The uniform positive exponent for the unrestricted problem remains open.

## Removing all common exponent factors at the original width

Suppose $X_x/a<c_0$ and take the marked polynomial $P$ used in (2). Let $g$ be the gcd of its positive occupied exponents and write $P(T)=P_0(T^g)$. Then $P_0$ is monic and irreducible, its constant term is a unit and its occupied exponents have gcd one. The degree of $P_0$ is $d/g$ and substitution preserves its logarithmic Mahler measure $H$. At the **same prime and the same width $a$**, the multiplier $z=x^g$ is a root of $P_0$ modulo $p$. If $g\ge2$, then

```math
 X_z\le X_x+d\left(H+2+\frac14\ln(a/d)\right)-\ln(1-1/a).             \tag{5}
```

Indeed, (3) for $P_0$ and $`|\mathop{\mathrm{disc}}P_0|\ge1`$ give $`X_z\le(a-1)H+(d/g)\ln(\sqrt2\,\pi\sqrt{ad/g})`$. Subtract the lower bound for $X_x$ from (2). The degree contribution is largest at $d/g=d/2$. After cancellation of the logarithms of $d$ it is at most $\tfrac d4\ln(a/d)+2d$. This proves (5).

Uniformly as $a\to\infty$, (1) gives $d=O(a/\ln a)$, so (5) implies $X_z/a\le X_x/a+O(\ln\ln a/\ln a)$. The case $g=1$ gives $z=x$ directly. The exact order of $z$ is $r/\gcd(r,g)$ for $r$ the order of $x$. At $r=(p-1)/2$ this is at least $(p-1)/(2a)$ and hence exceeds $n$ for all sufficiently large $p$. It remains $(p-1)/2$ whenever $g$ is coprime to $r$.

In particular any sequence of half-order inputs with $X_x/a\to0$ gives a sequence of eligible inputs $z$ at these same primes with $X_z/a\to0$ and an exponent-gcd-one marked polynomial. The obstruction (B2) at each such $z$ must eventually give $P_0$: two distinct monic irreducible polynomials of degrees at most $a$ and log measures below $c_0$ have nonzero resultant of absolute value at most $2^{a^2}e^{2ac_0}<p$, so they cannot both vanish at $z$ modulo $p$. A uniform gap for these primitive inputs at the indicated descendant orders would therefore bound the original half-order inputs.
