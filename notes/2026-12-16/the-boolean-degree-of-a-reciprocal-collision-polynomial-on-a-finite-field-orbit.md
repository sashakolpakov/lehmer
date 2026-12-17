# The Boolean degree of a reciprocal collision polynomial on a finite-field orbit

Let $P$ be the monic reciprocal minimal polynomial of a nontorsion algebraic unit, $d=\deg P$, and $H=\ln M(P)$. Put $t=\lceil\log_2(d+1)\rceil$ and $v=2^t-1$, so $d\le v<2d$. Write $b_i$ for the coefficient of $T^i$ in the representative of $P\bmod(2,T^v-1)$ of degree less than $v$. Choose any primitive element $\gamma$ of $\mathbb F_{2^t}$. Label the nonzero field inputs by $f(\gamma^i)=b_i$ for $0\le i<v$. Let $k$ be the minimum algebraic degree of a Boolean extension $f$ to the $t$-dimensional binary vector space, allowing either bit at zero. The degree is that of the multilinear polynomial in any binary linear coordinates. It is independent of the basis.

For every sufficiently large $d$,

~~~math
  k\le \frac{t}{2}+\frac{\sqrt t}{12}
      \quad\Longrightarrow\quad M(P)>1.1763.                              \tag{1}
~~~

Thus the condition excludes a candidate of sufficiently large degree at every possible first loss of the degree-ten benchmark. More generally for each fixed real $C$, the wider bound $k\le t/2+C\sqrt t$ gives $H\ge c_C>0$. It suffices that the degree bound hold for **one** primitive element. A quantitative converse on every sequence with $H\to0$, simultaneously for all primitive elements, is

~~~math
    k\ \ge\ \frac t2+\left(\frac12-o(1)\right)\sqrt{t\ln(1/H)}.            \tag{2}
~~~

The labelling uses powers in a field of odd multiplicative order. The earlier test with the binary digits of the integer index $i$ uses a repeated root of a polynomial of period $2^t$. [Test with the bits of the integer index](../2026-12-14/selection-from-the-boolean-degree-and-reflection-of-a-coefficient-mask.md)

## The two tails of the Hamming-weight distribution

For $0\le j<v$ put $w(j)$ equal to the number of ones in its $t$-bit expansion. The unique interpolant on the nonzero elements in the powers $1,Y,\ldots,Y^{v-1}$ has coefficient $P(\gamma^{-j})$ at $Y^j$. Indeed the inverse multiplicative Fourier transform averages $f(\gamma^i)\gamma^{-ij}$, and $v=1$ in characteristic two. Each binary coordinate is a linearized polynomial in $Y$, a linear combination of the $Y^{2^h}$ for $0\le h<t$, by the finite-field trace pairing. A product of $k$ such coordinates contributes only exponents which modulo $v$ are sums of at most $k$ powers of two. Binary carries on the cycle replace two equal sites by one at the next site, including the wrap $2^t\equiv1\bmod v$. For any resulting nonzero residue $j$ this gives $w(j)\le k$. Conversely each $Y^j$ has binary algebraic degree at most $w(j)$ since the Frobenius powers are binary linear. The interpolant at zero has value $P(1)\bmod2$, so it gives an admissible Boolean extension. These observations identify the minimum degree with the largest weight of an occupied exponent, with the degree convention zero for constant functions. [Finite-field interpolation and Boolean degree, Carlet, Chapter 2](https://www.math.univ-paris13.fr/~carlet/book-fcts-Bool-vect-crypt-codes.pdf#page=62)

Reciprocity gives $P(y)=y^dP(1/y)$ in characteristic two. Thus the nonzero occupied frequencies come in pairs $j,v-j$, with $w(j)+w(v-j)=t$. Only the trivial frequency and the weights in $[t-k,k]$ can occur. Since $T^v-1$ splits into $v$ simple roots, this proves the finite rank bound

~~~math
 U:=\deg\gcd(\overline P,T^v-1)
 \ \ge\ v-1-\sum_{\substack{0\le h\le t\\t-k\le h\le k}}\binom th.       \tag{3}
~~~

This formula includes the case $d=v$ when the leading and constant coefficients meet in the cyclic reduction. In particular $U\ge6d/7$ whenever the right side of (3) is at least $6d/7$. The partial-period theorem at two then gives $M(P)>11763/10000$ because $v\le2d$. For (1) the sum in (3) is at most $(\sqrt t/6+1)\binom t{\lfloor t/2\rfloor}$. By Stirling this is at most $(\sqrt{2/\pi}/6+o(1))2^t$. The constant is strictly below $1/7$, and $d\le v$, proving (1). The partial-period condition applies to the entire polynomial even if the residual roots have repetitions elsewhere. [Auxiliary-polynomial bound for a partial period](applying-auxiliary-polynomials-to-partial-residue-periods.md)

## How many reciprocal masks are included

For every even $t\ge4$, set $d=v-1$. In any fixed primitive labelling there are exactly
~~~math
                   2^{\binom{t}{t/2}/2}
~~~
monic reciprocal degree-$d$ parity words satisfying $k\le t/2$. Each is the reduction of a nontorsion reciprocal irreducible integer unit polynomial. Thus the class in (1) includes exponentially many freely chosen parity bits on the scale $d/\sqrt{\ln d}$.

Indeed write the input as $y=\gamma^{d/2}z$, so reflection $i\mapsto d-i$ becomes $z\mapsto1/z$. Besides the constant, the allowed frequencies at $k=t/2$ are exactly the indices of weight $t/2$. Their Fourier coefficients $c_j$ satisfy $c_{2j}=c_j^2$ for binary values and $c_{-j}=c_j$ for inversion. These conditions are also sufficient by Fourier inversion. For a doubling orbit of size $s$ paired with a different negative orbit, the pair carries $s$ free bits from one element of $\mathbb F_{2^s}$. On a self-paired orbit, negation acts by the unique shift of order two, and the free parameter is in $\mathbb F_{2^{s/2}}$. Consequently each nonconstant frequency accounts on average for one half-bit. The constant bit uniquely sets the equal endpoint coefficients to one.

To realize any such parity word, first choose a monic reciprocal irreducible over $\mathbb F_3$ of degree $2m=d$. For example take a root of multiplicative order $3^m+1$ in $\mathbb F_{3^{2m}}$. The least positive $k$ with $3^k=1\bmod(3^m+1)$ is $2m$, since $3^m=-1\bmod(3^m+1)$ and $3^j+1<3^m+1$ for $0\le j<m$. The $3^m$-power conjugate is the inverse, so the polynomial is reciprocal with constant coefficient one. Lift the two reciprocal coefficient lists simultaneously by the Chinese remainder theorem, fixing both endpoint coefficients at one. Irreducibility follows on reduction at three. A middle coefficient may be made larger than $\binom{2m}{m}$ in absolute value, ruling out torsion roots.

## A quantitative estimate for smaller measures

For each integer $J\ge2$ and $\eta=U/d$ one has

~~~math
 \eta\ln2\le \frac{\ln J}{J-1}+\frac{J+1}{3}\frac{vH}{d}.                \tag{4}
~~~

Indeed multiplication by $\alpha^{vi}-1$ on the integral power order has nullity at least $U$ modulo two for every $i\ge1$, by divisibility of $T^{vi}-1$ by $T^v-1$. Its nonzero determinant is consequently divisible by $2^U$. Apply this with weights $J-i$ for $1\le i<J$. The conjugate-wise upper bound is the Vandermonde estimate for $\prod_{i=1}^{J-1}(1-Z^i)^{J-i}$ at $Z=\alpha^v$. Its maximum on the circle is at most $J^{J/2}$ by Hadamard and its degree is $J(J^2-1)/6$. The maximum principle for the polynomial and its reversal gives (4) on taking the product over conjugates. [Vandermonde estimate at one exponent](../2026-12-13/a-positive-fraction-from-many-local-residue-degrees.md#a-bound-for-one-exponent)

Under $k\le t/2+C\sqrt t$ the two tails outside the belt have total binomial probability bounded below by a positive constant depending on $C$. This follows from the central limit theorem if $C\ge0$ and the belt is empty for $C<0$. Since $d\le v$, equation (3) gives $\eta\ge\eta_C>0$ in large degrees. Choose $J$ with $\ln J/(J-1)<\eta_C\ln(2)/2$ in (4) and use $v/d<2$. Bounded degrees have a positive lower measure bound by integrality, bounded-degree finiteness and Kronecker's theorem.

For (2), along $H\to0$ take $J=\lceil\sqrt{\ln(1/H)/H}\rceil$ in (4). This gives $\eta=O(\sqrt{H\ln(1/H)})$. Write $u=k-t/2$ and $L=\ln(1/H)$. We already know $u/\sqrt t\to\infty$. Dobrowolski's degree estimate gives $L=O(\ln t)$ since $t\asymp\ln d$. It is enough to consider $u\le\sqrt{tL}$, the complementary range already satisfying (2). Uniformly for this range with $u/\sqrt t\to\infty$ the upper binomial tail obeys
~~~math
  2^{-t}\sum_{h>k}\binom th
     \ \gg\ \frac{\sqrt t}{u}\exp(-2u^2/t).
~~~
Indeed use Stirling on the indices from $k+1$ through $k+\lfloor t/u\rfloor$. Each mass is at least a constant times $t^{-1/2}\exp(-2u^2/t)$ since the quadratic exponent varies by $O(1)$ and the entropy Taylor error is $O((u+t/u)^4/t^3)=o(1)$. The losing endpoint $h=t$ and the trivial frequency together cost $O(2^{-t})$, negligible compared with this tail. Thus (3) and the upper bound on $\eta$ give $2u^2/t\ge L/2-O(\ln L)$, proving (2). [Dobrowolski's bound and quantitative degree comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes)

## Consequence for ordinary subset sums

Take $x\in\mathbb F_p^\times$ of order at least $n=\lceil\log_2 p\rceil$ and let $Y_m(x)$ count the distinct binary sums of its first $m$ powers. Suppose a signed collision at width $b=\lfloor\log_2 n\rfloor$ has the short-prefix mark with $Y_b(x)\le e^{b/4}$. For all sufficiently large $p$ the mark $P$ has $d<b$, $H\le(\ln2)/2$, and its native equality partition survives through width $n$. In particular $\ln Y_n(x)/n\ge(1-e^{-2H})/2$. If $P$ is reciprocal, the Boolean test above therefore gives a uniform positive exponent under $k\le t/2+C\sqrt t$ for any fixed $C$. When the finite bound (3) gives $U\ge6d/7$, it gives the explicit exponent $(1-(10000/11763)^2)/2$. A nonreciprocal mark already has a uniform positive measure bound by Smyth's theorem. [Short-prefix mark and ordinary binary growth](a-sparse-residue-polynomial-of-bounded-span-forces-ordinary-binary-growth.md#two-consequences-for-the-original-prime-cycle)

At any sequence of eligible primes with $g=(\ln Y_n(x))/n\to0$, the all-prime inverse theorem supplies a reciprocal $P$ with $P(x)=0\bmod p$ and $0<H\le g+O(e^{-c/g})$. Formula (2) therefore holds at every primitive labelling of this mark with $\ln(1/g)$ in place of $\ln(1/H)$. This restriction still leaves marks of higher Boolean degree. [All-prime inverse estimate](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)
