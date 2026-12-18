# The modular form of the positive partition counts and its first branch point

Fix $0<s\le\ln2$. For each odd $m$ retain it in $S$ if $G_m\ge e^{sm}$, where $G_m$ minimizes $`2^{\deg P}\|P^{[m]}\|_1`$ over monic minimal polynomials of nontorsion algebraic units. The roots of $P^{[m]}$ are the $`m`$th powers of the roots of $P$, counted with multiplicity. Write $h=\inf_P\ln M(P)$. Then $1\in S$, and $S$ consists of all odd positive integers if $h\ge s$. If $h<s$, a fixed polynomial of smaller log measure omits all sufficiently large odd indices, by $`\|P^{[m]}\|_1\le2^{\deg P} M(P)^m`$. The full case follows from $`\|P^{[m]}\|_1\ge M(P)^m`$.

Define

~~~math
 P_S(x)=\prod_{m\in S}(1+x^m)^{24},\qquad
 Z_k=[x^k]P_S(x)^k,\qquad
 F_S(z)=\sum_{k\ge0} Z_k z^k .
~~~

Thus $Z_0=1$, and $Z_k$ counts selections totaling $k$ with $24k$ distinguishable copies of each allowed part. The following alternative concerns the generating function of these positive counts themselves.

* When $h\ge s$, the pullback of $F_S$ in the level-two coordinate below is a meromorphic modular form of weight $-2$. The sequence $Z_k$ satisfies no eventual nonzero linear recurrence with polynomial coefficients in $k$.
* When $h<s$, the germ $F_S(z)$ is algebraic of degree exactly $24\sum_{m\in S}m$ over $\mathbb C(z)$. Its pullback in the same coordinate has an interior square-root singularity and cannot extend meromorphically to the upper half-plane. The sequence satisfies a polynomial-coefficient recurrence.

Thus nonrecurrence at one fixed positive $s$ would prove a uniform positive gap. The actual recurrence alternative at such a threshold remains unresolved. [Definition of the positive count and its exponential benchmark](a-square-root-at-the-level-two-elliptic-point-and-the-growth-of-the-score-coefficients.md#a-positive-count-with-sharp-exponential-benchmark-64)

## Inverting the series and identifying the modular form

Let $x(z)$ be the unique series with $x(0)=0$ solving $x=zP_S(x)$. Lagrange inversion gives, for $k\ge1$,

~~~math
 [z^k]\ln(x/z)=\frac1k[t^{k-1}] P_S'(t)P_S(t)^{k-1}
              =\frac1k[t^k]P_S(t)^k .
~~~

The derivative of $P_S(t)^k$ gives the last equality. Consequently

~~~math
 F_S(z)=\frac{z x'(z)}{x(z)}
       =\frac{1}{1-x(z)P_S'(x(z))/P_S(x(z))}.
 \tag{1}
~~~

For the full set put $q=e^{2\pi i\tau}$ and $x=-q$. Oddness of the indices gives $P_S(-q)=\prod_{m\ {\rm odd}}(1-q^m)^{24}$. Using $\Delta(\tau)=q\prod_{j\ge1}(1-q^j)^{24}$ and the Jacobi expression for the odd product gives

~~~math
 z(\tau)=-\frac{\Delta(2\tau)}{\Delta(\tau)}
        =\frac{\lambda(\tau)^2}{256(\lambda(\tau)-1)} .
 \tag{2}
~~~

This is a modular function on $\Gamma_0(2)$. Since $`q\,d\ln\Delta(\tau)/dq=E_2(\tau)`$, differentiating the two expressions $x=-q$ and $z=z(\tau)$ gives the identity of germs

~~~math
        F_{\rm full}(z(\tau))
             =\frac{1}{2E_2(2\tau)-E_2(\tau)} .
 \tag{3}
~~~

The denominator, the logarithmic derivative of the invariant $z$ divided by $2\pi i$, transforms with weight two and is holomorphic at the cusps by the Fourier expansion of a modular unit there. Its reciprocal gives the claimed meromorphic extension. [Jacobi product and lambda identity](a-square-root-at-the-level-two-elliptic-point-and-the-growth-of-the-score-coefficients.md#the-square-root-for-the-full-odd-product) · [Modular units at genus-zero levels, Maier](https://arxiv.org/abs/math/0611041)

## One path to the first branch point

Write $\mu_S(x)=xP_S'(x)/P_S(x)$ for $0<x<1$. This is strictly increasing since it is $24\sum_{m\in S}m x^m/(1+x^m)$. At the unique point $t_S\in[e^{-\pi},1/23]$ where it equals one put $K_S=P_S(t_S)/t_S$, $R_S=1/K_S$ and $\sigma_S^2=t_S\mu_S'(t_S)>0$. The positive-count theorem gives $K_{\rm full}=64$ and $K_S<64$ at any omission. Also $K_S>24$, since $1\in S$ gives $P_S(x)\ge(1+x)^{24}>24x$ at $x=t_S$. Thus at a finite selector $1/64<R_S<1/24$. [Saddle and radius of convergence](a-square-root-at-the-level-two-elliptic-point-and-the-growth-of-the-score-coefficients.md#a-positive-count-with-sharp-exponential-benchmark-64)

The inverse branch from zero takes $x\uparrow t_S$ as $z\uparrow R_S$. Indeed $x/P_S(x)$ increases strictly up to this point. Its logarithm has second derivative $-\sigma_S^2$ there in the coordinate $\ln x$. Taylor expansion and (1) yield

~~~math
 F_S(z)=\frac{1}{\sqrt{2\sigma_S^2}}\,(1-z/R_S)^{-1/2}+O_S(1)
       \qquad(z\uparrow R_S).
 \tag{4}
~~~

This is also a local square-root expansion, since $x/P_S(x)$ has nonzero second derivative and zero first derivative at $t_S$.

Take the vertical path $\tau=1/2+iy$ from the cusp at infinity down to $`\tau_*=(1+i)/2`$. On this segment $x=-q$ increases to $e^{-\pi}=t_{\rm full}$. The full formula $z=x/P_{\rm full}(x)$ shows that $z$ increases from zero to $1/64$. Continue along $\tau=it/(1+it)$ from $t=1$ to $t=2$. If $b=\lambda(it)$ then $\lambda(\tau)=1/b$ and

~~~math
                       z(\tau)=\frac{1}{256b(1-b)} .
~~~

On the positive imaginary axis $b$ decreases strictly from $\lambda(i)=1/2$ to $\lambda(2i)=(\sqrt2-1)^4<1/16$. For example $t=K(\sqrt{1-b})/K(\sqrt b)$ from the elliptic nome and the complete elliptic integral $K$ strictly increases with its modulus. The value at $2i$ follows from Landen duplication. Thus $z$ increases strictly from $1/64$ to a value exceeding $1/16$. Every proper $R_S$ is attained once in the interior of this second arc. At that point the derivative of (2) with respect to $\lambda$ is $\lambda(\lambda-2)/(256(\lambda-1)^2)\ne0$. The map $\lambda$ from the upper half-plane to $`\mathbb C\setminus\{0,1\}`$ is an unramified covering, so $z$ is a local holomorphic coordinate there. [Lambda transformations](https://dlmf.nist.gov/23.18.E1) · [Elliptic nome](https://dlmf.nist.gov/23.15.E1) · [Landen transformation](https://dlmf.nist.gov/22.7) · [Thrice-punctured sphere covering, McMullen, Theorem 2.9](https://legacy-www.math.harvard.edu/~ctm/home/text/class/harvard/213b/14/html/home/course/course.pdf#page=10)

Along the arc before this endpoint the germ $F_S(z(\tau))$ is given by its convergent series, including at $`\tau_*`$ because $1/64<R_S$. At the endpoint (4) has a nonintegral pole order in a regular coordinate. A meromorphic function on the upper half-plane has integral order there. This rules out a meromorphic continuation on that plane in any modular weight or finite level.

## Linear recurrences and the exact algebraic degree

The map $\lambda$ is the universal covering with deck group $`\Gamma(2)/\{\pm I\}`$. In (2) the remaining degree-two rational map has its only interior ramification at $\lambda=2$. Start at an ordinary base point $\tau$ near the cusp, and write $\tau(z)$ for its inverse on a small disk. For each $j\ge1$ take the matrix in $\Gamma_0(2)$ with rows $(1,0)$ and $(2j,1)$. Join the base point to its image in the upper half-plane avoiding the discrete fibers of the branch values. Projection of the path in $z$ is a loop. We may also avoid the fibers of any specified finite set of additional points, choosing the original base point outside those fibers. By (3), continuation of the original branch around these loops gives the functions

~~~math
        \frac{F_{\rm full}(z)}{(2j\tau(z)+1)^2},\qquad j\ge1.
~~~

Any finite subset is linearly independent over $\mathbb C$. Divide by the common nonzero germ and use the fact that the rational functions of $\tau$ have double poles at distinct points. The branches of any solution to a nonzero linear differential equation with polynomial coefficients span a finite-dimensional space at an ordinary point, since they solve the same equation. The full germ therefore satisfies no such equation. A sequence satisfies an eventual linear recurrence with polynomial coefficients exactly when its generating series satisfies a nonzero linear differential equation with polynomial coefficients. This equivalence follows by comparing coefficients and absorbing a finite initial polynomial by differentiation. [Stanley, Differentiably finite power series](https://doi.org/10.1016/S0195-6698(80)80051-5)

For finite $S$, let $D=\deg P_S=24\sum_{m\in S}m$. The rational function $z=x/P_S(x)$ on the $x$-sphere has degree $D$ because the numerator and denominator are coprime. Equation (1) puts $F_S$ in the field $\mathbb C(x)$. To see that it generates this degree-$`D`$ extension of $\mathbb C(z)$, form the intermediate field $\mathbb C(z,F_S)$. By Lüroth's theorem it has the form $\mathbb C(w(x))$ for a rational map $w$ of some degree $e$. The differential $`F_S\,dz/z`$ on the $w$-sphere pulls back to $dx/x$ by (1). A pole of order greater than one remains so under a branched pullback, and a simple pole of residue $a$ pulls back to a simple pole of residue $la$ at local degree $l$. Thus downstairs there are only simple poles, and their complete fibers consist of $x=0,\infty$. These two points map to distinct poles since their residues $+1,-1$ cannot be positive integer multiples of the same residue. Each is the sole preimage of its respective pole, so $w$ has local degree $e$ at zero. But $z=x+O(x^2)$ factors through $w$ and has local degree one there. Hence $e=1$ and $[\mathbb C(z,F_S):\mathbb C(z)]=D$. Algebraic functions satisfy a linear differential equation over $\mathbb C(z)$, since successive derivatives belong to the same finite-dimensional function field. This proves the recurrence alternative and its claimed degree.

## Critical-point tests for the arithmetic selector

The full function has a simple pole at $`\tau_*`$. Indeed $`\lambda(\tau_*)=2`$ and (2) has a simple critical point in the local coordinate $\lambda$ there. Thus the denominator of (3) has a simple zero. For a late first omitted size $M$, the crossing $\tau_S$ on the fixed geodesic satisfies

~~~math
                 |\tau_S-\tau_*|\asymp e^{-\pi M/2}.
~~~

The positive partition estimate gives $\ln(64R_S)\asymp e^{-\pi M}$ with absolute constants. The local expansion of $z-1/64$ has a nonzero quadratic leading term at $`\tau_*`$, giving the claimed distance. Meromorphic continuation of the arithmetic germ along the indicated path would alone suffice to exclude every first omission. The simple pole is allowed along this path.

Equivalently one can seek divergence of the positive sum $\sum_{k\ge0} Z_k/64^k$ at one fixed threshold. On the full branch it diverges by (4). Otherwise $1/64$ is inside the disk of convergence. A complementary calculation gives an integral series whose first nonsquare coefficient is exactly the first omitted size. [Square coefficients and the value at the elliptic point](the-first-nonsquare-coefficient-of-the-positive-partition-period.md)

There is also a quantitative implication from congruence frequency to the position of the branch point. Let $\eta_s$ be the lower limit of $\ln(1+E_s(X))/\ln X$, where $E_s$ counts odd indices $3\le k\le X$ with $Z_k\equiv8\pmod{16}$. After a first omission the explicit lower bound gives $1/\eta_s\le\lceil\log_2(4[24(M^2-M)]^3)\rceil\le C+6\log_2 M$ for an absolute $C$. Substitution in the distance estimate shows that

~~~math
               |\tau_S-\tau_*|\ \ll\ \exp\bigl(-c\,2^{1/(6\eta_s)}\bigr)
~~~

with an absolute $c>0$, enlarging the implied constant for bounded $M$. Thus a small positive exception exponent forces the branch point close to the elliptic point, while a zero exponent gives the full modular form. [Proof of the exception bound](how-often-a-first-omission-breaks-the-partition-congruence.md#an-explicit-exponent-from-three-conjugates)
