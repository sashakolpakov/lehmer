# Oscillation at the seven-term Mahler limit along a fixed first coordinate

Put $B(X,Y)=(1+X)(1+XY^2)+(1+X+X^2)Y$ and let $H=m(B)$ denote logarithmic Mahler measure on the two-torus. Boyd and Mossinghoff computed $e^H=1.255433866\ldots$. Write $H_n(s)=m(B(T,e^{is}T^n))$ for real $s$. The two real twists $s=0,\pi$ approach $H$ from opposite sides on two positive-density sets of integers $n$. Every two distinct choices of index and real twist have disjoint nontorsion roots. This disjointness holds directly in prime fields under an explicit order cutoff. [Boyd and Mossinghoff](https://doi.org/10.1080/10586458.2005.10128936)

Set $b=\sqrt2-1$, $\vartheta=2\arccos(b/2)$ and $\kappa=b/((1+b)\sin(\vartheta/2))$. As $n\to\infty$, uniformly in the twist $s$,

```math
 H_n(s)-H=-\sqrt{\frac{2}{\pi\kappa}}\,n^{-3/2}
  \sum_{r\ge1}\frac{\cos(rs)\cos(r(n+1/2)\vartheta-\pi/4)}{r^{3/2}}
  +O(n^{-2}).
```

The direction of the specialization matters. For the diagonal sequence $B(T^m,T^{m+1})$ the two tangencies occur at different points and give a different leading coefficient and phase. The curve in the present problem also has infinitely many torus zeros. A direct calculation supplies the signed error term. [Diagonal calculation](../2026-12-12/how-many-components-one-collision-pattern-forces-below-boyds-exponent.md#the-oscillating-specialization) · [Boyd's discussion of the error-term question](https://ems.press/content/book-chapter-files/27392?nt=1#page=5)

## The two tangencies

After removing the monomial $XY$, the polynomial on the torus is the real function

```math
 F(x,y)=1+2\cos x+2\cos y+2\cos(x+y)
       =u^2-1+2u\cos(y+x/2),\qquad u=2\cos(x/2).
```

Represent $x$ in $[-\pi,\pi]$, so $u\ge0$. At a zero $u>0$. The simultaneous equations $F=0$ and $F_y=0$ require $\cos(y+x/2)=1$ and $u=b$. The other sign would require $u=1+\sqrt2>2$. There are exactly two solutions on the torus, $(\vartheta,-\vartheta/2)$ and its negative. At the positive point $F_x=-2(1+b)\sin(\vartheta/2)\ne0$ and $F_{yy}=-2b$. Thus the zero curve is smooth everywhere. In a chart $x=v(y)$ about this point, $v'=0$ and $v''=-F_{yy}/F_x=-\kappa$. At the negative point the second derivative has the opposite sign.

## Fourier coefficients along the required rays

Write $L=\ln|F|$ and use Fourier coefficients with exponent $-i(jx+ky)$ and normalization $(2\pi)^{-2}$. Smoothness of the zero curve implies $L$ is integrable. For $r\ge1$, put $N=nr$. Near the positive tangency let $y_n$ solve $v'(y_n)=1/n$, and set $\Phi_n=nv(y_n)-y_n$, $\kappa_n=-v''(y_n)$. These numbers satisfy

```math
    \Phi_n=(n+1/2)\vartheta+O(n^{-1}),\qquad
    \kappa_n=\kappa+O(n^{-1}).
```

Indeed $y_n=-\vartheta/2+O(1/n)$ and $v'$ vanishes at $-\vartheta/2$. We claim, with one constant for every $r\ge1$ and all sufficiently large $n$,

```math
 \widehat L(N,-r)=
  -\frac{\cos(r\Phi_n-\pi/4)}{\sqrt{2\pi\kappa_n}\,N^{3/2}}
  +O(N^{-2}).
```

Use smooth cutoffs equal to one near each tangency with disjoint supports contained in their charts. After putting $z=x-v(y)$ in either chart, $L$ equals $\ln|2\sin(z/2)|$ plus a smooth function. For any smooth cutoff $w(z,y)$ supported in that chart,

```math
 \int e^{-iNz}w(z,y)\ln|2\sin(z/2)|\,dz
       =-\frac{\pi}{N}w(0,y)+O(N^{-2}).
```

To see this, extend the cutoff smoothly with period $2\pi$ in $z$. The nonzero Fourier coefficients of the logarithm are $-1/(2|k|)$ and its constant term is zero, by Abel limiting the series of $\ln|1-\rho e^{iz}|$. Convolve with the rapidly decaying coefficients of $w$. For $|k|\le N/2$ one has $|1/(N-k)-1/N|\le2|k|/N^2$. The remaining tail is $O(N^{-2})$. These estimates are uniform in $y$ on the chart.

The remaining unnormalized integral on the positive chart has phase $-N(v(y)-y/n)$. Its unique critical point is $y_n$ with positive second derivative $\kappa_n$ for the normalized phase. The one-dimensional stationary-phase contribution is $e^{-ir\Phi_n+i\pi/4}\sqrt{2\pi/(N\kappa_n)}$. Its error is $O(N^{-3/2})$, uniformly for $1/n$ near zero by nondegeneracy and compactness of the cutoff. The cutoff is one at $y_n$. Choose the cutoff on the negative chart by reflection to get the conjugate contribution. Multiplication by $-\pi/N$, summation and the measure normalization give the claimed coefficient. [Stationary phase with parameters](https://math.stanford.edu/~andras/205C-2.pdf)

On the rest of the zero curve use finitely many charts $y=w(x)$, since $F_y\ne0$ there. With $z=y-w(x)$ fixed, the phase in $x$ has derivative $-N+rw'(x)$ of magnitude at least $N/2$ for large $n$. Twice integrating by parts in $x$ costs $O(N^{-2})$ uniformly. The remaining factor $\ln|2\sin(z/2)|$ is integrable and independent of $x$. The portion of $L$ away from the zero curve is smooth and has the same bound. This accounts for every chart, including directions close to either tangency.

## Restriction to the circle and the signs of the error

For fixed $n\ge3$, the integral of $L(x,nx+s)$ against normalized circle measure in $x$ is $H_n(s)$. This function is continuous in $s$ even at slices tangent to the zero curve. The coefficients of $B(T,e^{is}T^n)$ vary continuously, its degree is fixed and its leading coefficient has absolute value one. Jensen's formula expresses the integral as the sum of the continuous functions $\ln\max(1,|z|)$ of its roots with multiplicity. Taking the Fourier coefficient in $s$ is now justified by Fubini on the torus with $y=nx+s$. The $r$-th coefficient equals $\widehat L(-nr,r)$, equal to $\widehat L(nr,-r)$ by simultaneous negation. The mean is $H$. Absolute summability from the coefficient estimate and uniqueness for continuous functions identify the Fourier series at every $s$.

The series $S_s(v)=\sum_{r\ge1}r^{-3/2}\cos(rs)\cos(rv-\pi/4)$ is uniformly $1/2$-Hölder in $v$, by summing $r^{-3/2}\min(2,r|h|)$ for a phase increment $h$. Thus replacing $\Phi_n$ by $(n+1/2)\vartheta$ costs $O(n^{-2})$ after multiplication by $n^{-3/2}$. The change from $\kappa_n$ to $\kappa$ and the summed coefficient errors fit the same bound. This proves the asserted expansion.

The angle $\vartheta/(2\pi)$ is irrational. Otherwise $b=2\cos(\vartheta/2)$ would be a sum of a root of unity and its inverse, all of whose algebraic conjugates are in $[-2,2]$. One conjugate of $b$ is $-\sqrt2-1<-2$. Consequently $(n+1/2)\vartheta$ equidistributes modulo $2\pi$. At $v=0$ we have $S_0(0)=\zeta(3/2)/\sqrt2>0$ and $S_{\pi}(0)=-(1-2^{-1/2})\zeta(3/2)/\sqrt2<0$. The two values interchange at $v=\pi$. On small arcs about these points continuity preserves opposite signs with both magnitudes bounded away from zero. Each arc therefore gives a positive natural density of indices, and on it the deviations on both sides exceed $c n^{-3/2}$ in magnitude for a common $c>0$ and large $n$. The same statement holds within every fixed arithmetic progression of indices by irrationality.

## The exact density for each sign

Let $a_1<a_2$ be the two zeros of $a\mapsto\zeta(-1/2,a)$ in $(0,1)$, and set $\delta=1-a_2+a_1$. Each of the two real specializations lies strictly below $H$ with natural density $\delta$, also relative to every fixed arithmetic progression. For all large $n$ at least one specialization exceeds $H+c n^{-3/2}$ with an absolute $c>0$. The density of indices with exactly one specialization below $H$ is $2\delta$.

Indeed Hurwitz's formula gives $S_0(2\pi v)=-2\sqrt2\pi\zeta(-1/2,1-v)$ for $0<v<1$. The Hurwitz function is strictly concave here since its second derivative in $a$ equals $-\zeta(3/2,a)/4$. Both endpoint limits equal $\zeta(-1/2)<0$ by the Fourier identity and $S_0(0)>0$. Its values at $1/8$ and $5/8$ are positive. Here is a short direct sign check using the same partial-summation bound as below. At $v=7\pi/4$ the first three terms of $S_0(v)$ sum to $-1/4-1/(3\sqrt3)<-5/12$, and the tail has modulus at most $4^{-3/2}/\sin(\pi/8)<3/8$. At $v=3\pi/4$ the first four sum to $-1/4+1/(3\sqrt3)-1/(8\sqrt2)<-2/15$, and the tail is at most $5^{-3/2}/\sin(3\pi/8)<1/9$. This proves the two signs. [Hurwitz's Fourier expansion](https://dlmf.nist.gov/25.11.E9) · [Derivative in the parameter](https://dlmf.nist.gov/25.11.E17)

Consequently there are exactly two zeros, with $a_1<1/8<5/8<a_2$. The positive set of $S_0$ on the circle is one open arc of relative length $\delta<1/2$, and $S_\pi(v)=S_0(v+\pi)$. Their closed nonnegative arcs are disjoint, so at every phase one coefficient is bounded above by a negative absolute constant by compactness. The uniform expansion proves the pointwise assertion. The two boundary points per twist have measure zero, so equidistribution gives the density statements. Numerically $\delta\approx0.40955$.

## Different specializations have disjoint high-order roots

Suppose that $\sigma x^n$ and $\sigma'x^m$, with $`\sigma,\sigma'\in\{-1,1\}`$, both solve $B(x,Y)=0$. If $x\ne0,-1$, this is a genuine quadratic in $Y$ with root product $x^{-1}$. Equal readings give $x^{n-m}=\sigma\sigma'$. Unequal readings give $x^{n+m+1}=\sigma\sigma'$. In characteristic zero a nontorsion $x$ can therefore belong to only one signed specialization. The same holds at each odd prime if the indices are at most $D$ and the order of $x$ exceeds $4D+2$. In particular, in a width-$`a`$ test with order above $2(a-1)^2$ and $a\ge5$, all the high-order root sets for $1\le n<a$ are pairwise disjoint for the two signs together.

For large $n$, every specialization in the formula at $s=0,\pi$ has measure strictly between one and the plastic number. It has a nontorsion irreducible factor, and Smyth's bound forces each such factor to be reciprocal. Its seven signed sites form a minimal return at a root of the factor. Indeed no reciprocal nontorsion root admits a signed two- or three-term return, so a decomposition would require at least eight sites. Positions zero and one are adjacent, certifying the strict comparison across every prime stride as soon as all seven positions fit. [Reciprocal trinomial argument](the-prime-mean-near-the-plastic-subset-sum-cutoff.md#a-six-term-return-that-meets-every-prime-stride) · [Smyth's bound](https://doi.org/10.1112/blms/3.2.169)

## A below-limit index avoiding prescribed modular roots

There are absolute $J,c>0$ such that for every sufficiently large integer $Q$ there is an index $n=jQ-1$ with $1\le j\le J$ and

```math
 m(B(T,-T^n))\le H-c n^{-3/2},\qquad
 B(u,-u^n)=1\quad\text{whenever }u^Q=1.
```

The second equality holds over every field by the Laurent polynomial identity $B(X,-X^{-1})=1$. For the first inequality take $\xi=\pi-\vartheta/2$. The first term of $S_\pi(-\vartheta/2)$ equals $\cos(\xi-\pi/4)=(\sin(\vartheta/2)-\cos(\vartheta/2))/\sqrt2>1/2$. Indeed $\cos(\vartheta/2)=(\sqrt2-1)/2<0.21$ and $\sin(\vartheta/2)>0.97$. Partial summation of the geometric series bounds the modulus of the entire complex tail $\sum_{r\ge2}r^{-3/2}e^{ir\xi}$ by $2^{-3/2}/\sin(\xi/2)<1/2$, since $\cos\xi<0$. Thus $S_\pi$ is bounded below by a positive absolute constant throughout a neighborhood of $-\vartheta/2$. Choose $J$ so that this neighborhood contains all points at circular distance at most $2\pi/J$. Among $0,Q\vartheta,\ldots,JQ\vartheta$ modulo $2\pi$ two points lie in the same one of $J$ equal subintervals. Their difference supplies $j$. Now $(n+1/2)\vartheta=jQ\vartheta-\vartheta/2$ lies in the indicated neighborhood. The uniform asymptotic proves the bound for all sufficiently large $Q$.

Consequently, at the strict cutoff $H$ one can require pairwise coprime reductions of an infinite sequence of spacing-one sources at all primes up to $\ln d/\omega(\ln d)$, where $d$ is the later source degree and $\omega$ is any prescribed nondecreasing function tending to infinity. Each source has binary support rate strictly below $H$ by its measure bound. Its weighted retained fraction is strictly below $H/\ln(3/2)$ by summing the nonempty weights on a valid set.

To construct the sequence, let $E$ be the largest previous degree, taking $E=1$ initially. For an integer $Y$ let $Q$ be the least common multiple of the primes $p\le Y$ and all $p^i-1$ for $1\le i\le E$, $p\le Y$. This exponent kills every root of every previous polynomial modulo each such prime, since the roots lie in finite fields of residue degrees at most $E$ and are nonzero. The new specialization is exactly one at all of them. Choose any nontorsion irreducible factor. Its reductions are therefore coprime to all earlier reductions at these primes. By the elementary Chebyshev bound $\sum_{p\le Y}\ln p=O(Y)$ one has $\ln(2n+2)\le C_E Y$. The degrees of the possible nontorsion factors tend to infinity as $Y\to\infty$, since there are only finitely many monic integer polynomials of bounded degree and bounded measure, and no nontorsion root occurs at two distinct indices. Take $Y$ sufficiently large that the new degree $d$ exceeds $E$ and $\omega(Y)\ge\max(1,C_E)$. If $\ln d\le Y$, then $\ln d/\omega(\ln d)\le Y$ once $d$ is large. Otherwise $\omega(\ln d)\ge\omega(Y)$ and $\ln d\le\ln(2n+2)\le C_EY$ give the same conclusion. This extends the disjoint-reduction construction to its exact endpoint. [Construction above the endpoint and a direct bound on the curve measure](how-many-slow-sources-can-share-their-reductions-at-small-primes.md)
