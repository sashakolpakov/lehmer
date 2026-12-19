# A uniform angular expansion for moving units and their carry lattices

The [fixed-unit collision formula](exact-lifting-and-the-angular-location-of-binary-collision-zeros.md#every-zero-at-linear-scale-for-a-fixed-unit) integrates over a ball where the integer recurrence has no carries. Its radius can be extremely small when the degree grows. Here we integrate over **every translate of the real recurrence space**. A lattice of dimension at most $4d$ accounts for the carries to exponentially small error. We obtain a uniform relative estimate of the real collision moments, an angular expansion, and the second term of the minimum zero modulus. We also give conditions under which the carry term disappears, including a criterion using one signed relation.

## The model and the results

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$, of degree $d<n$ and log Mahler measure $0<h\le0.2$. Both the unit and the width may vary. Put

~~~math
       a=(n-d)h,\qquad b=d/2 .
~~~

Take a Haar character of $\mathbb Z[\alpha]$ and write its phases on the first $n$ powers in turns as $y_i$. Put

~~~math
     X=\prod_{i=0}^{n-1}\cos^2(\pi y_i),\qquad
     \mu_j=\mathbb E X^j,\qquad G(z)=\mathbb E e^{zX}.
~~~

Thus $\mu_j$ is the probability that two sums of $j$ independent ordinary binary words give the same reading. Let $\beta$ solve $G(\beta)=2$ and let $R$ be the smallest modulus of a zero. The results also apply to the actual prime-cycle $\mu_j,G,\beta,R$ whenever the [exact lift (1)](exact-lifting-and-the-angular-location-of-binary-collision-zeros.md#the-finite-problem-and-the-exact-transfer) holds. Indeed for $B\le0.17n$ there the source $P$ works through all integer orders $j\le n^{1.01}$. On $|z|\le Cn$ the two functions agree to $O_C(e^{-n^{1.01}})$ by their factorial tails. We will take these errors into account at the zeros.

Write $\mathcal L\subset\mathbb Z^n$ for the lattice of multiples of $P$, with coefficients in increasing order. Define

~~~math
  E=(\mathop{\mathrm{span}}\mathcal L)^\perp,\quad
  D=\det\mathcal L,\quad \Gamma=\mathcal L^\vee
                           \ \text{in }\mathop{\mathrm{span}}\mathcal L,
  \qquad
  \Theta(z)=\sum_{\gamma\in\Gamma}e^{-\pi^2 z\|\gamma\|^2}.
~~~

Here $D$ is the square root of the Gram determinant of the $n-d$ shifts of $P$. The space $E$ has dimension $d$ and consists of real solutions of the recurrence. Use the principal logarithm on the right half-plane.

**Theorem 1.** Uniformly for $n^{3/4}\le j\le n^{1.01}$,

~~~math
        \boxed{\displaystyle
             \mu_j=\frac{\Theta(j)}{D(\pi j)^b}(1+O(d/j)).}             \tag{1}
~~~

This gives a relative asymptotic whenever $d=o(j)$. No coefficient-height condition is imposed.

**Theorem 2.** Suppose $d^2=o(a)$. Throughout each fixed sector

~~~math
                  a/2\le t=\Re z\le2a,\qquad |z|\le C a,
~~~

we have uniformly

~~~math
 \boxed{\displaystyle
 G(z)=1+\frac{e^z}{D(\pi z)^b}
          \left(\Theta(z)+O_C\left(\frac{d^2}{a}\Theta(t)\right)\right)
                 +O_C(n^{-6}).}                                      \tag{2}
~~~

In the narrower strip $|\Im z|\le c a/d$ for an absolute $c>0$, the complex theta term has modulus comparable with $\Theta(t)$. In that strip the equation

~~~math
      f(z):=z-\ln D-b\mathop{\mathrm{Log}}(\pi z)
                         +\mathop{\mathrm{Log}}\Theta(z)=(2k+1)\pi i       \tag{3}
~~~

locates every zero to $O(d^2/a)$. There is one simple zero per solution, with the precise boundary convention [below](#resolving-the-central-zeros). If $t_0$ solves $f(t_0)=0$ on the real interval $[a/2,2a]$, then

~~~math
        \boxed{\displaystyle
                \beta=t_0+O(d^2/a),\qquad
                R=\beta+\frac{\pi^2}{2\beta}+O(d^2/\beta^2).}           \tag{4}
~~~

In particular the error in the second assertion is $o(1/\beta)$. These estimates apply, for example, throughout $d=o(\sqrt n/(\ln n)^{3/2})$ by the [degree lower bound in the proof of (7)](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md).

The [last section](#when-the-carry-factor-disappears) gives an unconditional range $d=o((\ln n/\ln\ln n)^2)$ and a condition reaching polynomial degrees where one may replace $\Theta$ by one **throughout every fixed sector**, including in the equation locating the zeros. The [full bit-length estimate](#all-degrees-at-the-full-bit-length) resolves a central strip for every multiplier, including every degree of a lifted unit. The uniform gap itself is still open.

## Keeping the effective dimension small

The lattice $\mathcal L$ is primitive in $\mathbb Z^n$. A word is in the lattice exactly when it annihilates $\alpha$, by monic division. The powers modulo $P$ give an $n$ by $d$ integer matrix with the identity in its first $d$ rows and column span $E$. Its columns form a lattice basis of $E\cap\mathbb Z^n$, of volume $D$ by complementary minors, since the shifted relation basis has a triangular minor of determinant one on the last $n-d$ positions. We use

~~~math
            a\le \ln D\le(n-1)h+\tfrac d2\ln n.                        \tag{5}
~~~

The lower bound, also valid with $a$ replaced by $rh$ for any rank-$`r`$ sublattice, is the [outer factor bound](a-discrete-stam-inequality-for-one-bit-prediction.md#entropy-of-the-polynomial-reading). The upper bound follows by evaluating the powers at the roots as in the [recurrence volume estimate (3)](a-common-cyclotomic-recurrence-for-small-character-carries.md#choosing-one-multiple-whose-errors-cost-a-constant).

Let $u=n^{1/4}$ and take $M\subseteq\mathcal L$ minimizing

~~~math
               (n-\mathop{\mathrm{rank}}M)\ln u+\ln\det M.
~~~

If its codimension is $k$, comparison to $\mathcal L$ and (5) give

~~~math
             (k-d)(\ln u-h)\le (d-1)h+(d/2)\ln n .
~~~

In particular $k\le4d$ for large $n$. Put $\Gamma_0=\Gamma\cap M^\perp$, of rank $k-d$. Projection of $\Gamma$ onto the span of $M$ gives $M^\vee$, since $M$ is primitive in $\mathcal L$ by minimality and every integer functional on $M$ extends to $\mathcal L$. Also every sublattice of $u M^\vee$ has determinant at least one by comparison to kernels of orthogonal quotients of $M$.

For $t\ge n^{3/4}/4$, summing over projected fibers, centering by Poisson summation and using the [stable Gaussian estimate (4)](a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-volume-bound) gives

~~~math
  1\le
    \frac{\Theta(t)}{\Theta_0(t)}
      \le \sum_{y\in M^\vee}e^{-\pi^2 t\|y\|^2}
      \le(1-e^{-\pi t/(2e u^2)})^{-n}
      \le 1+O(e^{-c_1 n^{1/4}}),                                      \tag{6}
~~~

where $\Theta_0$ is the sum on $\Gamma_0$. The same absolute error times $\Theta_0(t)$ bounds $|\Theta(t+iv)-\Theta_0(t+iv)|$ at every real $v$.

Poisson summation on $\Gamma_0$ gives $\Theta_0(t/2)\le2^{(k-d)/2}\Theta_0(t)$. It follows that for $t\ge n^{3/4}/2$,

~~~math
          \Theta(t/2)/\Theta(t)\le e^{C_1 d},
          \qquad -(\ln\Theta)'(t)\le C_2 d/t .                         \tag{7}
~~~

For the derivative, use convexity of $\ln\Theta$ on $[t/2,t]$. We also use

~~~math
                \Theta(t)\le(1+O(n^{-10}))D e^{-a}
                         \qquad(t\ge C_3\ln n).                       \tag{8}
~~~

Indeed by Poisson summation $\Theta(t)/D=(\pi t)^{-(n-d)/2}\rho_{\sqrt{\pi t}}(\mathcal L)$, writing $`\rho_s(L)=\sum_{x\in L}e^{-\pi\|x\|^2/s^2}`$. The last Gaussian estimate in the [proof of (4)](exact-lifting-and-the-angular-location-of-binary-collision-zeros.md#a-gaussian-bound-without-losing-a-logarithm-per-dimension) proves (8) directly, also for real $t$ and $h\le0.2<\ln2$.

## Unfolding the character integral

Take centered phases in the half-open cube $C_0=[-1/2,1/2)^n$. For any integrable function $g$ on that cube, extended by zero, we have

~~~math
           \mathbb E g(y)=
             \frac1D\sum_{\gamma\in\Gamma}\int_E g(\gamma+v)\,dv.      \tag{9}
~~~

Indeed the character torus is $E/(E\cap\mathbb Z^n)$ in the phase torus, by the integer matrix of powers. Integrate its periodic lift on a cell in $E$ of volume $D$, summing integer translates of $g$. Projection of $\mathbb Z^n$ onto $E^\perp$ is $\Gamma$ by primitivity of $\mathcal L$. Grouping translates with the same projection unfolds that cell to all of $E$.

For (1), the Gaussian $`e^{-\pi^2 j\|y\|^2}`$ bounds $X^j$ above on the cube. Its integral on the full family of affine planes is exactly the leading term on the right of (1). After normalization, the variables $\gamma$ and $v$ are independent Gaussians, discrete on $\Gamma$ and continuous on $E$, with weight $`e^{-\pi^2j\|\cdot\|^2}`$. By (6) we may restrict $\gamma$ to $\Gamma_0$ at a loss of probability $O(e^{-c_1 n^{1/4}})$.

Under this conditioning put $Y=\gamma+v$ and let $\Pi$ project onto $`E\oplus\mathop{\mathrm{span}}\Gamma_0`$. Completing the square and centering the translated Gaussian on $\Gamma_0$ gives, for each real $s$,

~~~math
             \mathbb E e^{sY_i}
                 \le \exp\left(\frac{s^2\|\Pi e_i\|^2}{4\pi^2 j}\right).
~~~

The resulting two-sided tail estimate integrated against $`4t^3\,dt`$ gives

~~~math
             \mathbb E\sum_i Y_i^4
                \ll j^{-2}\sum_i\|\Pi e_i\|^4
                \le k/j^2 .
~~~

Except on an event of probability $O(k/j^2)$ all coordinates have modulus at most $1/4$. There the ratio of $X^j$ to the Gaussian lies between $\exp(-C j\sum_i Y_i^4)$ and one by Taylor's formula for $\ln\cos^2$. The expected loss in the ratio is $O(k/j)$ by $1-e^{-x}\le x$ for $x\ge0$. This gives (1).

## Rotation on the real solution space

Assume $d^2=o(a)$ until the final section. Then $d\ln n=o(a)$ and $a\gg n/(\ln n)^3$ by the degree bound and $d^2=o(n)$. For $t=\Re z\in[a/2,2a]$ and $|z|\le Ca$ work first with the native torus. Let $`S(z)=\mathbb E[e^{zX}1_{\{X>n^{-9}\}}]`$. We have

~~~math
          G(z)=1+S(z)+O_C(n^{-6}),\qquad
          \Pr(X>n^{-9})\le e^{-a+O((\ln n)^2)} .                     \tag{10}
~~~

For the probability use Markov at $j=\lceil C_3\ln n\rceil$ with the Gaussian upper bound from (9) and (8). On the complement $e^{zX}-1=O_C(n^{-8})$. The first estimate in (10) holds throughout $|z|\le Ca$.

Choose a sufficiently small constant $\epsilon>0$ depending only on $C$. In (9) retain

~~~math
                     \|\gamma\|\le\epsilon,\qquad\|v\|\le\epsilon .
~~~

These points lie in the cube and have $X\ge e^{-C_4\epsilon^2}$. At every other point in the cube we have $X\le e^{-\pi^2\epsilon^2}$. By (10) the discarded contribution to $S$ is exponentially small relative to

~~~math
                    \mathcal A=\frac{e^t\Theta(t)}{D(\pi|z|)^b}.
~~~

Indeed $\ln\mathcal A\ge t-a-O(d\ln n)$ by (5) and the term $\gamma=0$.

Write $z=|z|e^{i\psi}$. In each retained integral on $E$ turn the radial variable through angle $-\psi/2$. This preserves the exact Gaussian phase in the continuous directions without a loss growing like $(|z|/t)^b$. Here are details including the errors from the discrete directions.

On the rotated radial paths $y=\gamma+e^{-i\theta}v$ with $\theta$ between zero and $\psi/2$, the entire product $X(y)=\prod_i\cos^2(\pi y_i)$ satisfies

~~~math
  X(y)=1-\pi^2(\|\gamma\|^2+e^{-2i\theta}\|v\|^2)
                          +O((\|\gamma\|^2+\|v\|^2)^2).
~~~

This follows by summing the Taylor formula for the analytic log cosine near zero, using orthogonality to remove the mixed term. The error constant is independent of dimension. Since $\Re(ze^{-2i\theta})\ge t$, reducing $\epsilon$ if necessary gives

~~~math
            |e^{z(X(y)-1)}|\le
             \exp\left(-\tfrac{\pi^2}2t(\|\gamma\|^2+\|v\|^2)\right).
~~~

To rotate, apply Cauchy's theorem to the one-dimensional radial integral in each real unit direction, including the polynomial Jacobian of degree $d-1$. On the connecting arc of radius $\epsilon$ the last bound gives total cost relative to $\mathcal A$ at most

~~~math
       e^{-c_\epsilon t+O_C(d\ln n)}
                     \Theta(t/2)/\Theta(t)=e^{-\Omega_C(a)}
~~~

by (7). Here the surface area of the unit sphere in dimension $d$ is at most $e^{O(d)}$, for instance by bounding the unit ball by its enclosing cube.

At the final angle replace $e^{z(X(y)-1)}$ by

~~~math
                 e^{-\pi^2 z\|\gamma\|^2-\pi^2 |z|\|v\|^2}.
~~~

Normalize the modulus of the latter expression on all of $\Gamma\times E$ to a probability law, and put $`W=\pi^2(t\|\gamma\|^2+|z|\|v\|^2)`$. By (7),

~~~math
                 \mathbb E e^{W/2}
                         =2^b\Theta(t/2)/\Theta(t)\le e^{C_5 d}.
~~~

Thus the Gaussian mass omitted by the two cutoffs is exponentially small relative to the full mass. On the retained region the absolute multiplier error in the replacement is bounded by

~~~math
             C_6 W^2 a^{-1}\exp(C_6 W^2/a),
~~~

with $C_6$ depending on $C$. Its expectation on this region is $O_C(d^2/a)$. In fact on $W\le Ld$ for a large fixed $L$ use $d^2=o(a)$. Elsewhere on the region take $\epsilon$ small enough that $C_6 W^2/a\le W/8$. Since $W^2e^{W/8}\ll e^{W/4}$, the tail expectation is at most $O_C(a^{-1})e^{C_5d-Ld/4}$. This proves the claimed error after taking $L>4C_5$.

The radial rotation contributes the factor $e^{-id\psi/2}$. Integrating the replaced expression and including this factor gives

~~~math
    S(z)=\frac{e^z\Theta(z)}{D(\pi z)^b}+O_C((d^2/a)\mathcal A).       \tag{11}
~~~

Equations (10) and (11) prove (2), including at reducing primes by the factorial tail estimate.

## Resolving the central zeros

For $|\Im z|\le2c a/d$ and $a/2\le t\le2a$, (7) gives

~~~math
       |\Theta(z)-\Theta(t)|
           \le |\Im z|(-\Theta'(t))\le C_7 c\,\Theta(t).
~~~

Choose $c$ so small that $C_7 c<1/2$. The theta sum has positive real part in this rectangle, so its principal logarithm is analytic and $f'(z)=1+O(d/a)$. By (5), (8) and $\Theta(t)\ge1$, $f(t)=t-a+O(d\ln n)$ on the real interval. Thus there is a unique real root $t_0=a+O(d\ln n)$. At $t_0\pm Kd^2/a$ with a sufficiently large absolute $K$, (2) brackets the value two, proving the first part of (4).

For each odd multiple $y$ of $\pi$ with $|y|\le3ca/(2d)$ there is a unique solution $w$ in the rectangle of $f(w)=iy$. Indeed $z\mapsto z+iy-f(z)$ contracts a disk of fixed sufficiently large radius about $t_0+iy$ into itself, since $|f(t_0+iy)-iy|=O(d|y|/a)$. The radius fits because $a/d\to\infty$. The derivative estimate also gives uniqueness throughout the rectangle by integration along a segment.

At every zero in the smaller rectangle $|\Im z|\le ca/d$ equation (2) gives $e^{f(z)}=-1+O(d^2/a)$, as $\Theta(z)$ is comparable in modulus with $\Theta(t)$. Thus $f(z)=iy+O(d^2/a)$ for an odd multiple as above and $|z-w|=O(d^2/a)$. Conversely around each specified solution a circle of sufficiently large constant radius times $d^2/a$ carries exactly one zero inside by Rouché's theorem applied to $1+e^f$ and (2). This zero is simple. The use of the larger rectangle allows either member of a matched pair to be just outside the smaller one.


### Minimum modulus at finer precision

Continue to use the native high part $S$, even if $\beta$ is defined at the reducing prime. By (10) and the common Taylor coefficients, $S(\beta)=1+O(n^{-6})$. Under the probability measure proportional to $`e^{\beta X}1_{\{X>n^{-9}\}}`$ on the native torus write $\Delta=1-X$. Put $v=\beta/(4d)$. By (11) on the real axis and (7),

~~~math
       \mathbb E_{\rm tilt} e^{v\Delta}
             =e^v S(\beta-v)/S(\beta)
             \ll (\beta/(\beta-v))^b\Theta(\beta-v)/\Theta(\beta)
             \ll 1 .
~~~

In particular $\delta=\mathbb E_{\rm tilt}\Delta=O(d/\beta)$ and $\mathbb E_{\rm tilt}\Delta^2=O(d^2/\beta^2)$. Taylor expansion at bounded $w$ gives

~~~math
       G(\beta+w)=1+e^{(1-\delta)w}+O(d^2/\beta^2),
                                        \qquad |w|\le 5.
~~~

Consequently there is a zero at $\beta+i\pi/(1-\delta)+O(d^2/\beta^2)$ by Rouché. Its modulus is at most $\beta+\pi^2/(2\beta)+O(d^2/\beta^2)$.

For the lower bound any zero of modulus at most $2a$ satisfies $S(\Re z)\ge1-O(n^{-6})$ by (10) and positivity. On $[\beta-1,\beta]$ the derivative of $S$ is bounded below by a positive constant, since it is at least $e^{-1}S(\beta)(1-\delta)$. Thus $\Re z\ge\beta-O(n^{-6})$. Also no zero has $|\Im z|<\pi$ since all phases $e^{iX\Im z}$ then lie in a common open semicircle. Taking the modulus proves (4).

## When the carry factor disappears

The following two bounds allow us to omit $\Theta$ in (2) and (3). In both cases the factor is $1+O(n^{-10})$ throughout $t\ge a/2$, even at arbitrary imaginary parts. Consequently (6) of the [fixed-unit theorem](exact-lifting-and-the-angular-location-of-binary-collision-zeros.md#every-zero-at-linear-scale-for-a-fixed-unit) holds throughout each fixed sector of (2) with error $O_C(d^2/a)$, using a slightly larger sector for zeros or solutions near the boundary. Indeed the same derivative and Rouché argument now uses $`f(z)=z-\ln D-b\mathop{\mathrm{Log}}(\pi z)`$, whose derivative differs from one by $O(d/a)$ throughout. For $|y|\le (C+1)a$ the contraction disk about $t_0+iy$ can be taken of radius $O_C(d)$ since the residual there is $O_C(d)$. Here $t_0$ may be taken to solve the simplified real equation.

For either bound use the discrete Gaussian $\gamma$ on $\Gamma$ with weights $`e^{-\pi^2 t\|\gamma\|^2}`$. The ratio $(\Theta(t)-1)/\Theta(t)$ is exactly the probability that $\gamma\ne0$. For any real test row $v$, completing the square and centering imply

~~~math
            \Pr(|\langle v,\gamma\rangle|\ge1)
                          \le 2 e^{-\pi^2 t/\|v\|^2} .               \tag{12}
~~~

The zero row is harmless. The analogous bound for the modulus of a complex linear form holds with a prefactor four and half the exponent, by testing the real and imaginary parts at threshold $1/\sqrt2$.

### A degree bound with no extra hypothesis

The $n-d$ shifted tests $P$ are integral on $\Gamma$, and their simultaneous vanishing implies $\gamma=0$ since $`\gamma\in\mathop{\mathrm{span}}\mathcal L`$. By (12) we may omit $\Theta$ if $`\|P\|_2^2\ln n=o(a)`$, using the coefficient norm.

This holds unconditionally for $d=o((\ln n/\ln\ln n)^2)$. Indeed for any $|\xi|=1$ take a confluent Vandermonde determinant at the roots of $P$ and $r=\lceil\sqrt d\rceil$ copies of $\xi$, using derivative orders $0,\ldots,r-1$ divided by the corresponding factorials. In absolute value it is $`|\mathop{\mathrm{disc}}P|^{1/2}|P(\xi)|^r`$, by coalescing the last $r$ rows of an ordinary Vandermonde after dividing out their mutual differences. Its size $N=d+r$ gives by Hadamard

~~~math
           |P(\xi)|^r\le N^{N/2+r(r-1)/2}e^{(N-1)h}.
~~~

Each derivative row of order $i$ has norm at most $\sqrt N N^i$. The ordinary rows use the log measure bound, and the nonzero integral discriminant has magnitude at least one. Parseval gives $`\ln\|P\|_2\ll\sqrt d\ln(2d)`$, proving the assertion.


### A polynomial range from a single short multiple

Suppose there is a monic integer multiple $F=P Q$ of degree $v<n$ with **squarefree quotient** $Q$. Put $`A=\|F\|_1`$ for its coefficient sum in absolute value. Then a second sufficient condition is

~~~math
                        A^2 v\ln n=o(a).                              \tag{13}
~~~

This condition implies $d^2=o(a)$ for a dense signed witness of length comparable with $d$. In general the angular conclusions here still assume $d^2=o(a)$ as above. In particular a signed $F$ of degree $v$ works whenever $v^3\ln n=o(a)$. The quotient condition is automatic for a squarefree signed relation. We do not assume any bound on the coefficients of its irreducible factor $P$ in this argument.

If $Q=1$ use the first test directly. Otherwise for each distinct root $\rho$ of $Q$ use all shifts fitting at width $n$ of the complex row

~~~math
                    F(T)/(T-\rho)=P(T)\,Q(T)/(T-\rho).
~~~

Its norm is at most $A\sqrt v$. Indeed synthetic division from the top bounds every coefficient by $A$ if $|\rho|\le1$. If $|\rho|>1$ divide from the constant term instead, using inverse powers of $\rho$.

The values of these tests on $\gamma$ are algebraic integers because $P(S)\gamma$ has integral entries, $S$ denoting the forward shift, and $Q(T)/(T-\rho)$ has coefficients in $\mathbb Z[\rho]$. For each shift the entire conjugacy orbit of every such value occurs among the tests. If all moduli are below one, the integer norm forces all values to vanish. Since $Q$ is squarefree, the polynomials $Q(T)/(T-\rho)$ form a basis of the polynomials of degree below $\deg Q$ by evaluation at the roots. Consequently every window of $\deg Q$ successive entries of $P(S)\gamma$ is zero, forcing $\gamma=0$. Apply (12) to the at most $n^2$ tests. This proves the claim under (13).

All of these bounded-height witnesses can be found or specified directly at a multiplier covered by (1) of the exact lifting theorem. A signed collision there is already a native multiple. We have not proved that a short multiple with squarefree quotient always exists in the required range, or that the uniform gap follows from the angular expansion.

## All degrees at the full bit length

There is a way to remove $d^2=o(a)$ altogether for the central zeros. Keep the radial dependence on squared length before expanding the outer exponential. The resulting function of one complex variable is explicit in the lattice and the dimension. In particular the next estimate applies to **every** multiplier of order at least $n$ at an odd prime of bit length $n$, whether or not it lifts.

Let $G,\beta$ now denote the actual prime-cycle data. Take either of the following lattices $\mathcal K$.

* Always available is the full modular kernel of width $n$. Here $D=p$, $E=0$ and $\Gamma$ consists of all integer translates of the phase vectors of the $p$ frequencies.
* When $B\le0.17n$ one can instead use the [exactly lifted](exact-lifting-and-the-angular-location-of-binary-collision-zeros.md#the-finite-problem-and-the-exact-transfer) lattice $\mathcal L$ with $D,E,\Gamma$ as above. Here $B$ is the determinant minimum of the modular kernel at threshold $(\ln n)/2$, as in that transfer. There is **no additional degree restriction**.

Use the measure $d\nu$ from the right side of (9) on the union of affine planes, including the factor $1/D$. In the modular case this means mass $1/p$ at every lattice point. Define

~~~math
         Y(y)=e^{-\pi^2\|y\|^2},\qquad
         \mathcal U=\{y:Y(y)>n^{-9}\},\qquad
         F(z)=\int_{\mathcal U}e^{zY(y)}\,d\nu(y).
~~~

In the lifted model with $b=d/2$ this is just a finite sum of one-dimensional integrals, by polar coordinates. With $`r_\gamma=\pi^2\|\gamma\|^2`$,

~~~math
       F(z)=\frac{1}{D\pi^b\Gamma_{\rm Euler}(b)}
          \sum_{r_\gamma<9\ln n}
            \int_0^{9\ln n-r_\gamma}
                  x^{b-1}\exp\left(z e^{-r_\gamma-x}\right)\,dx .
~~~

Here $\Gamma_{\rm Euler}$ denotes the gamma function.

Take the minimizer at $u=n^{1/4}$ in $\mathcal K$ as before, using threshold $\ln u$, with codimension $k$ in $\mathbb R^n$. Set $\epsilon=(k+1)/\beta$. In the lifted case $k\le4d$, and in the modular case $k\le4B/\ln n$ by comparison of the two thresholds. Since $B\asymp\beta$ and $B\ge d(\ln n)/2$ in the lifted case, in either model $\epsilon=O(1/\ln n)$.

**Theorem 3.** For each fixed $C$, throughout $\beta/2\le t=\Re z\le2\beta$ and $|z|\le C\beta$,

~~~math
             \boxed{G(z)=1+F(z)+O_C(\epsilon F(t)+n^{-6}).}            \tag{14}
~~~

Let $`t_*`$ solve $`F(t_*)=1`$ on the real line. Then

~~~math
                 \beta=t_*+O(\epsilon),\qquad
                 R=\beta+\pi^2/(2\beta)+O(\epsilon^2).
~~~

For each odd multiple $y$ of $\pi$ with $|y|\le c/\epsilon$ there is one simple zero within $O(\epsilon)$ of the solution near $`t_*+iy`$ of

~~~math
                          \log F(w)=iy ,                              \tag{15}
~~~

using the branch real on the real axis. Every zero with $\beta/2\le\Re z\le2\beta$ and $|\Im z|\le c/(2\epsilon)$ occurs this way. Here $c>0$ is absolute. Thus there is still an additive $o(1)$ location on a growing strip even for moving units beyond the range of (2). In this generality the error in the formula for $R$ need not be smaller than $1/\beta$.

### Bounding all the affine translates at once

We use the [first sign comparison (3)](the-first-negative-cumulant-and-the-zeros-of-the-binary-collision-series.md#the-frequencies-that-contribute-to-large-moments) and the [dual Gaussian estimate (4)](the-same-exponent-for-near-maximal-frequencies-and-the-entire-digit-support.md#a-gaussian-upper-bound-on-the-dual-lattice). They give $B\gg n/(\ln n)^3$, $\beta=(1+o(1))B$, and for the **modular** lattice at $T=\sqrt n/(\ln n)^5$,

~~~math
       \frac1p\sum_{\gamma\in\Gamma}e^{-\pi T^2\|\gamma\|^2}
                                    \le e^{-(1-o(1))B}.
~~~

For either model write $`\Xi(j)=\int Y^j\,d\nu`$. Poisson summation in the span gives

~~~math
          \Xi(j)=\frac{\Theta(j)}{D(\pi j)^{\dim E/2}}
                   =(\pi j)^{-n/2}\rho_{\sqrt{\pi j}}(\mathcal K).
~~~

Since the lifted lattice is contained in the modular kernel, its $\Xi(j)$ is at most the modular $\Xi(j)$ for the same $j$. Taking $j=T^2/\pi$ and using $9j\ln n=o(B)$ gives in both models

~~~math
                        \nu(\mathcal U)\le e^{-(1-o(1))\beta}.         \tag{16}
~~~

This includes all translates, even those outside the centered cube.


### The relative error in the radial integral

Extend the product $X$ of squared cosines by zero outside the centered cube, so $0\le X\le Y$. Write $`\mu_j^{\mathcal K}=\int X^j\,d\nu`$ for $j\ge1$, and $G_{\mathcal K}$ for the corresponding series with constant term one. This is either $G$ itself or the native model. All estimates in (6) hold with this $k$ in either model. Consequently the proof of (1) gives, for every integer $j\ge\beta/8$,

~~~math
      0\le\Xi(j)-\mu_j^{\mathcal K}\ll\epsilon\Xi(j),
              \qquad -\Xi'(j)\ll\epsilon\Xi(j).                       \tag{17}
~~~

Indeed (6) holds for arbitrarily large $j$ with an exponentially small error, while the fourth-moment loss is $O(k/j)$. The second estimate follows from (7) with $O(k+1)$ in place of $O(d)$, including the factor from the continuous Gaussian. In particular

~~~math
           \sum_{j\ge\beta/8}\Xi(j)t^j/j!\le 2(G_{\mathcal K}(t)-1).
~~~

For the comparison on $\mathcal U$, the terms of orders below $\beta/8$ have total integral at most

~~~math
          \nu(\mathcal U)\sum_{0\le j<\beta/8}\frac{(2\beta)^j}{j!}
               \le \exp\left(-\beta+(1+\ln16)\beta/8+o(\beta)\right)
               \le e^{-\beta/2}
~~~

by (16). At the higher orders use $`\int_{\mathcal U}(Y^j-X^j)\,d\nu\le\Xi(j)-\mu_j^{\mathcal K}`$. Hence

~~~math
    \int_{\mathcal U}(e^{tY}-e^{tX})\,d\nu
                   \ll \epsilon(G_{\mathcal K}(t)-1)+e^{-\beta/2}.
~~~

The same estimate holds for $`\int_{\mathcal U}(1-Y)e^{tY}\,d\nu`$, since $`\int_{\mathcal U}(1-Y)Y^j\,d\nu\le-\Xi'(j)`$. Outside $\mathcal U$ the integral of $e^{zX}-1$ costs $O_C(n^{-8})$ as it is supported on the cube of mass one. Thus on the real line $G_{\mathcal K}(t)-1\le F(t)+O_C(n^{-8})$. In the complex estimate apply

~~~math
         |e^{zY}-e^{zX}|\le (|z|/t)(e^{tY}-e^{tX}),
~~~

by integrating in the real variable between $X$ and $Y$. This proves (14), using the factorial tail for $G-G_{\mathcal K}$ in the lifted case, and gives

~~~math
                0\le F(t)-F'(t)\ll \epsilon F(t)+n^{-8}.               \tag{18}
~~~

Here $\beta=O(n)$ because the zero frequency alone implies $G(\beta)\ge e^\beta/p$.

### Locating and separating the zeros

At $\beta$ we have $F(\beta)=1+O(\epsilon)$ by (14). As $F$ is strictly increasing and $0<F'\le F$, we have $F(t)\gg1$ throughout $[\beta-3,\beta+3]$. Hence (18) gives $(\ln F)'=1+O(\epsilon)$ there and the asserted unique $`t_*=\beta+O(\epsilon)`$. In fact the derivative estimate holds up to $2\beta$ by monotonicity of $F$. On $t\in[\beta-3,2\beta]$ we obtain

~~~math
      |F(t+iv)-e^{iv}F(t)|\le |v|(F(t)-F'(t)),\qquad
      |F'(t+iv)-F(t+iv)|\le F(t)-F'(t).
~~~

For $|v|\le2c/\epsilon$ with $c$ sufficiently small, it follows that $|F(t+iv)|\ge F(t)/2$ and $(\log F)'=1+O(\epsilon)$ throughout the rectangle. In particular there is a single analytic logarithm there fixed by the real axis. By (14) and the derivative estimate, a zero of $G$ in this range must satisfy $|t-\beta|<2$. For $t\le\beta-2$ down to $\beta/2$ this also follows directly from $|F(t+iv)|\le F(t)$.

As in (3), the derivative bound gives injectivity of $\log F$ on the rectangle. For $|y|\le c/\epsilon$ the residual at $`t_*+iy`$ is $O(\epsilon|y|)$, less than $1/2$ by decreasing $c$. Thus $w\mapsto w+iy-\log F(w)$ contracts the closed unit disk around that point into itself. Equation (14) and Rouché's theorem on a circle of sufficiently large constant radius times $\epsilon$ about the solution prove existence and simplicity of the matched zero. Conversely each zero in the indicated smaller window satisfies $\log F(z)=iy+O(\epsilon)$ for one such odd multiple, and the derivative bound locates it within $O(\epsilon)$ of the solution.

### Minimum modulus in the full range

For this last estimate use the original finite prime-cycle distribution, with $`S_1(z)=\mathbb E[e^{zX}1_{\{X>n^{-9}\}}]`$. Then $G(z)=1+S_1(z)+O_C(n^{-6})$ by (16) in the modular model. We need a second moment under this original tilt, since (14) alone has an error of order $\epsilon$.

For $v=c_0/\epsilon$ with small absolute $c_0>0$ put $t=\beta-v$, which is at least $\beta/2$. We have

~~~math
                       e^v S_1(t)\ll 1.                               \tag{19}
~~~

To see this, the orders below $\beta/8$ in $S_1(t)$ cost at most $e^{-\beta/2}$ as above. At higher orders bound by $\Xi(j)$ using the chosen model, with the negligible factorial tail if the lifted moments agree only through $n^{1.01}$. For a direct comparison of the resulting Poisson averages, let $N$ and $M$ be independent Poisson variables of means $t$ and $v$. By (7) with $O(k+1)$ replacing $O(d)$, the logarithmic derivative of $\Xi$ has magnitude at most $C'\epsilon$ for all real arguments at least $\beta/8$. On $N\ge\beta/8$ we have

~~~math
                       \Xi(N+M)\ge e^{-C'\epsilon M}\Xi(N).
~~~

Averaging in $M$ gives a factor $\exp(v(e^{-C'\epsilon}-1))\gg1$. Since $N+M$ is Poisson of mean $\beta$, (17) yields

~~~math
   e^\beta\mathbb E[\Xi(N)1_{\{N\ge\beta/8\}}]
      \ll e^\beta\mathbb E[\Xi(N+M)1_{\{N+M\ge\beta/8\}}]
      \ll G_{\mathcal K}(\beta)-1=O(1).
~~~

This proves (19). Under the normalized $S_1(\beta)$ tilt it gives $\mathbb E_{\rm tilt}(1-X)^2=O(\epsilon^2)$. The same bounded-argument Taylor estimate and near-real zero exclusion as in the proof of (4) now give $R=\beta+\pi^2/(2\beta)+O(\epsilon^2)$. The use of the exact projected kernel is what permits both the low-moment cutoff and this comparison with the lifted model at larger degrees.
