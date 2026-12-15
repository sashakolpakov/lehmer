# How far the radii can be stretched at a slow cyclic subset sum

A hypothetical sequence of slow binary subset sums forces a small discriminant even after a large radial change to the conjugates of the underlying algebraic unit. The arguments stay fixed. The change can separate two conjugates on the same ray. The estimate applies in every signature.

Write the conjugates of a nontorsion algebraic unit as $\alpha_i=u_i e^{H b_i}$, where $|u_i|=1$, $H=\log M(\alpha)>0$, and $\sum_i b_i=0$, $\sum_i b_i^+=1$. Let $d$ be the degree. At total logarithmic measure $t>0$ put

~~~math
   z_i(t)=u_i e^{t b_i},\qquad
   D(t)=\prod_{i\lt j}|z_i(t)-z_j(t)|^2,\qquad
   F(t)=\log\frac{d}{D(t)^{1/d}} .
~~~

At the original measure $D(H)$ is the absolute polynomial discriminant. The comparison value $d^d$ is the squared Vandermonde product for the vertices of a regular $d$-gon. The $z_i(t)$ need not be algebraic for real $t$.

**Finite test.** Suppose no quotient of distinct conjugates is a root of unity. For any positive integer $j\le1001$, form the points $\alpha_i|\alpha_i|^{j-1}$. If their squared Vandermonde product is at least $(d/20)^d$, then

~~~math
                       H>1/2000.
~~~

The test holds in every degree. In particular it suffices that it passes for one $j$ in the indicated range. For reciprocal inputs it gives $\Delta_{d^2}/\Delta_{d^2-1}>1001/1000$ for the original Gram determinants. The test is an algebraic comparison on the roots of the original integer polynomial. It permits repeated arguments. An explicit all-prime application to ordinary binary sums is given below.

**Quantitative restriction on the remaining inputs.** Set $a=12^{-1/3}$, $m=3a/8$ and $X=H^{-1/3}$. Along any such sequence with $H\to0$,

~~~math
       \liminf \frac{F(\lambda X)}{X}
             \ge \frac{3a}{4}\left(\log\frac{m}{\lambda}-1\right)
                      \qquad (0<\lambda\lt m).                              \tag{1}
~~~

In particular for every $0<\lambda<m/e$ the deficit still tends to infinity at a total logarithmic measure of $\lambda H^{-1/3}$. The individual logarithmic radii have then been multiplied by $\lambda H^{-4/3}$. The estimate concerns the discriminant of the entire complex configuration after the change, including pairs whose arguments agree. The unrestricted problem would require ruling out inputs that continue to have this large deficit.

## A generating function with positive coefficients

The radial normalization cancels from the total product because $\sum b_i=0$. Hence there is a finite product identity

~~~math
 D(t)=\prod_{i\lt j}\left(|u_i-u_j|^2+
              2\big(\cosh((b_i-b_j)t)-1\big)\right)
     =\sum_{k\ge0} c_k t^{2k},\qquad c_k\ge0.                           \tag{2}
~~~

The series is entire. Its first nonzero index is the number of unordered equal-argument pairs. Each such pair has unequal logarithmic radii and contributes a factor with a double zero at zero. Thus (2) retains precisely these pairs, even in the limit at zero. All factors are strictly positive when $t>0$.

Hölder's inequality in the last sum makes $\log D(t)$ convex in $\log t$. Hadamard's bound on the Vandermonde matrix gives $D(c)\le d^d\exp(2(d-1)c)$ for every $c>0$. Indeed the row at $z_i(c)$ has squared norm at most $d\max(1,|z_i(c)|)^{2(d-1)}$, and the product of the maxima is $e^c$. Concavity of $F$ in $\log t$ and the resulting $F(c)\ge-2c$ give, for $H\le t<c$,

~~~math
              F(t)\ge
          \frac{\log(c/t)F(H)-2c\log(t/H)}{\log(c/H)}.                 \tag{3}
~~~

Also $F$ is decreasing in $t$ by (2). It tends to $-\infty$ as $t\to\infty$, since there is a pair with distinct logarithmic radii and all other factors stay positive and nondecreasing.

For reciprocal input with real coefficients, stretching preserves conjugation and inversion, so the points have a monic real reciprocal polynomial $B_t$. Its coefficient-shift Gram series has a pole of order $d+1$ at one and leading coefficient of absolute value $d!/D(t)$. The Vandermonde proof of the identity works over the reals. Thus a single leading coefficient at the stretched configuration suffices to run the finite test. For odd integer $j=2k+1$ the stretched root at $t=jH$ is simply $\alpha_i^{k+1}\bar\alpha_i^k$. These roots can be computed without logarithms. [Leading pole formula and proof](../2026-12-14/what-the-pole-at-one-and-the-ratio-poles-of-a-gram-series-determine.md#two-pole-orders-with-exact-coefficients)

One can also recover the slope of the positive series by an absolutely convergent count. For each pair with $v=|b_i-b_j|>0$, choose $\theta$ with $u_i\bar u_j=e^{i\theta}$. Its contribution to $tD'(t)/(2D(t))$ is

~~~math
        \frac{vt\sinh(vt)}{2(\cosh(vt)-\cos\theta)}
           =\sum_{k\in\mathbb Z}
                     \frac{(vt)^2}{(vt)^2+(\theta+2\pi k)^2}.
~~~

This follows by periodizing $w^2/(w^2+s^2)$ on the real line at $w=vt$. Its Fourier coefficients are $(w/2)e^{-|k|w}$ by the elementary Fourier integral, and summing the geometric series gives the left side. Equal-argument pairs have a term identically one at $k=0$. Pairs with identical logarithmic radii have zero slope. The series (2) and this count describe the same deformation.

## Proof of the finite and asymptotic estimates

Suppose $H\le1/2000$ and $F(jH)\le\log20<3$. In (3) use $t=jH$, $c=4jH$ and rearrange. Since $j\le1001<4^5$,

~~~math
          F(H)\le (1+\log_4j)F(jH)+8jH\log_4j
                  <18+40\cdot1001/2000<40.
~~~

Thus the original polynomial has root discriminant greater than $d e^{-40}>22d/10^{19}$. The order generated by every positive power of the unit has the same rank and is contained in the order generated by the unit. Each power-polynomial discriminant is consequently at least the original one in absolute value. The integer powered-discriminant certificate gives $2H>1/1000$, a contradiction. The comparison at 40 follows from $22(2719/1000)^{40}<10^{19}$. [Integer certificate and its proportional discriminant threshold](a-degree-bound-of-ten-to-the-nineteenth-from-powered-discriminants.md#cutting-off-degrees-using-the-generating-functions-at-one)

For (1) the arithmetic input, at the original algebraic unit, is

~~~math
             F(H)\ge(a-o(1))H^{-1/3}\log(1/H).
~~~

The cited weighted determinant proof gives the constant $a$ when positive powers all retain degree. This holds under the torsion-quotient assumption. [Proof of the arithmetic bound](a-discriminant-test-at-every-slow-prime-multiplier.md#choosing-the-weights-and-their-cutoff) · [Matveev's discriminant form of the height inequality](https://www.mathnet.ru/eng/mzm1729)

Write $u=\log(1/H)$. Put $t=\lambda X$, $c=\mu X$ with fixed $0<\lambda<\mu$. Then $\log(c/H)=4u/3+\log\mu$. Divide (3) by $X$ and take the lower limit. It is at least $(3a/4)\log(\mu/\lambda)-2\mu$. The choice $\mu=m$ proves (1). For smaller stretches $t=H^{-\sigma}$ with $0\le\sigma<1/3$, the same calculation with $c=X$ gives the stronger scale

~~~math
        F(H^{-\sigma})\ge
         \left(\frac{a(1-3\sigma)}4-o(1)\right)X\log(1/H).              \tag{4}
~~~

For example, normalizing the total log measure to one retains at least one quarter of the leading arithmetic lower bound for the deficit. For any fixed $B$, if $\tau_B$ denotes the first positive $t$ with $F(t)\le B$ (using the infimum), (1) and monotonicity imply $\liminf H^{1/3}\tau_B\ge m/e$.

## Sharper bounds when few radii contribute

Put $\kappa=d^{-1}\sum_{i<j}|b_i-b_j|$ and let $J$ be the number of unordered pairs with $b_i\ne b_j$. Since $\sum |b_i|=2$ and $\sum b_i=0$, the triangle inequality gives $1\le\kappa\le2(1-1/d)$. The upper bound $F(c)\ge-\kappa c$ improves Hadamard's estimate. To prove it, set $`f(z)=\det[(u_i e^{b_i z})^j]_{i,\,0\le j<d}`$. In the determinant expansion the greatest exponential frequency is at most $B=\tfrac12\sum_{i<j}|b_i-b_j|$ by rearrangement and $\sum b_i=0$. The analytic function $e^{-Bz}f(z)$ is bounded in the right half-plane. On the imaginary axis its modulus is at most $d^{d/2}$ by Hadamard. The same bound holds throughout that half-plane. For instance, divide by $1+\varepsilon z$, use the maximum modulus principle on a right half-disk of increasing radius, then let $\varepsilon\downarrow0$. Substituting $z=c$ proves the improvement. Consequently, along a sequence with $\kappa\to\kappa_0$, the threshold $m/e$ in (1) increases to $3a/(4e\kappa_0)$, by maximizing $(3a/4)\log(\mu/\lambda)-\kappa_0\mu$.

There is a larger admissible stretch when $J/d=o(X)$. Pairwise comparison in (2) gives, for every $t\ge H$,

~~~math
       F(t)\ge F(H)-\frac{2J}{d}\log(t/H)-\kappa(t-H).
~~~

Indeed for $v=|b_i-b_j|>0$ the ratio of pair factors is at most $[\sinh(tv/2)/\sinh(Hv/2)]^2$, since the same nonnegative angular term occurs in both. Integrating $\coth y\le1+1/y$ gives the stated bound. The pairs with $v=0$ contribute no change. At $t=\lambda X\log(1/H)$ we therefore have

~~~math
       F(t)\ge (a-\kappa\lambda-o(1))X\log(1/H)
                \qquad\text{if }J/d=o(X).
~~~

It suffices that the number of conjugates off the unit circle be $o(X)$, since every counted pair includes at least one of them. In particular this includes any sequence of Salem numbers tending to one. The assertion is conditional on the existence of such a sequence.

## What a prime-field counterexample must exhibit

Let $n=\lceil\log_2p\rceil$ and let $Y$ be the number of ordinary subset sums of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$, where $\mathrm{ord}_p(x)\ge n$. Write $g=(\log Y)/n$. At every sufficiently late member of a sequence with $g\to0$, the all-prime inverse estimate provides a nontorsion unit polynomial $P$ marked at $x$, with $H\le g+O(e^{-c/g})$ for an absolute $c>0$. Take products within the classes of conjugates differing by roots of unity. The resulting unit polynomial $Q$ has the same $H$, and all powers of its roots retain degree. Write $d=\deg Q$ and form $F_Q$ as above. The marked root modulo $p$ is required of $P$. [Prime lift and class-product construction](a-discriminant-test-at-every-slow-prime-multiplier.md#returning-to-the-measured-prime)

Choose any fixed $0<\lambda<m/e$. The largest odd integer $j$ at most $\lambda g^{-4/3}$ is eventually positive. Then

~~~math
 \liminf g^{1/3}F_Q(jH)\ge
            \frac{3a}{4}\left(\log\frac{m}{\lambda}-1\right)>0 .         \tag{5}
~~~

Indeed $jH\le(\lambda+o(1))H^{-1/3}$ and $g^{1/3}/H^{1/3}\ge1-o(1)$. Bound $F_Q(jH)$ below by (1) with any fixed slightly larger $\lambda'<m/e$, and let $\lambda'$ decrease to $\lambda$. By monotonicity the same bound holds at all smaller positive integer stretches for that input. Thus even the integer stretch selected from the observed cyclic count separates too little total Vandermonde mass on a putative slow sequence. No source field or angular signature is fixed in this conclusion.

There is a numerical positive rate at a single prime, with no asymptotic qualification on $p$. Take any nonempty list of nonzero integer relations $W(x)=0\bmod p$ of degree below $n$ and coefficient two-norm at most $e^{12}$. Suppose every nontorsion monic unit factor of their rational gcd marked at $x$ has class product $Q$ passing the finite Vandermonde test above. Then $Y>e^{n/2003}$. Indeed for $g\le1/55$ the fixed-scale prime lift produces just such a factor with $g\ge(1-e^{-2H})/2-10^{-7}$. The test implies $H>1/2000$, and $1/2002-10^{-7}>1/2003$. The case $g>1/55$ is immediate. The hypothesis is an exact test on a finite list of polynomials at the original prime. [Short-relation theorem and explicit constants](a-short-relation-test-for-exponential-subset-growth-at-every-prime.md)
