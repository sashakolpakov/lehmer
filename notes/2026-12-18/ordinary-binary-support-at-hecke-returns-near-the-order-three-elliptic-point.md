# Ordinary binary support at Hecke returns near the order-three elliptic point

At an odd prime $p$ write $n=\lceil\log_2p\rceil$ and $Y_j(x)$ for the number of subset sums of $1,x,\ldots,x^{j-1}$ in $\mathbb F_p$. Consider an actual cyclic isogeny between the invariants $x^a,x^b$ over the algebraic closure, with nonzero integer $a,b$, level $N\ge2$ prime to $p$, and $x\in\mathbb F_p^\times$. Equivalently $\Phi_N(x^a,x^b)=0$ for the classical modular polynomial. Put $m=\min(|a|,|b|)$ and $s=\max(|a|,|b|)$. The conditions below use an integer degree bound $d$. One absolute constant $C$ works throughout.

1. If $a=b$, every level and stride qualify. If $N=2$ and $ab>0$, every pair qualifies.
2. If $ab>0$, $a\ne b$, it suffices that
   ~~~math
   m\ge Cd\left(\ln(2N)+\ln^+\frac{d}{|a-b|}\right).
   ~~~
   The second logarithm may be omitted whenever $N$ is not the norm of an Eisenstein integer, for example when a prime congruent to two modulo three has odd valuation in $N$. Here $\ln^+ t=\max(0,\ln t)$.
3. If $ab<0$, it suffices that $s\ge CdN$.

Fix any subpower caps $N,|a|,|b|\le p^{o(1)}$. On a set of primes of relative density one **every** qualifying multiplier has $Y_n(x)\ge p^{1-o(1)}$, taking $d=n$. For conditions 2 and 3 assume $\varphi(\mathop{\rm ord}_p x)\ge n$. Condition 1 requires no order hypothesis. In particular at level two an isogeny between positive powers of *any* sizes through the prescribed cap suffices, even at small or equal strides. At levels $N\le n$ the new sufficient threshold for similarly signed unequal strides is $O(n\ln n)$ on the smaller absolute exponent. The earlier large-stride bounds used either maximum exponent above $n^{5/2}$ or absolute exponent separation above $n^2$ in this example. [Previous general-level bounds](../2026-12-16/ordinary-subset-sums-when-two-powers-are-linked-by-a-cyclic-isogeny.md)

## Complex separation near the elliptic point

No nontorsion algebraic unit $\alpha$ of degree at most $d$ can satisfy $\Phi_N(\alpha^a,\alpha^b)=0$ under any of the three conditions. Under condition 1 there are no algebraic unit solutions of any degree, including torsion.

On the diagonal, a cyclic self-isogeny of degree $N\ge2$ in characteristic zero forces complex multiplication. Every scalar endomorphism of degree greater than one has noncyclic kernel. The corresponding singular modulus cannot be an algebraic unit. For level two with positive exponents use the classical formula
~~~math
 \Phi_2(U,V)=U^3+V^3-U^2V^2+1488UV(U+V)-162000(U^2+V^2)
 +40773375UV+8748000000(U+V)-157464000000000 .
~~~
On $|U|,|V|\le1$ the sum of the nonconstant absolute terms is below $2\cdot10^{10}$, less than the constant magnitude. An algebraic unit has a conjugate of modulus at most one. For two negative exponents use the inverse unit. [Bilu, Habegger and Kühne, *No singular modulus is a unit*](https://arxiv.org/abs/1805.07167) · [Classical modular polynomial at level two](https://klein.mit.edu/~drew/ClassicalModPolys.html)

Let $\rho=(-1+i\sqrt3)/2$. For an integral matrix $g$ of positive determinant $N$ with entries $A,B,C',D$ in row order, hyperbolic distance satisfies
~~~math
 \cosh d_{\rm hyp}(\rho,g\rho)-1
 =\frac{|C'\rho^2+(D-A)\rho-B|^2}{2N(\Im\rho)^2}.
~~~
The numerator is the squared modulus of an Eisenstein integer. Thus either $g\rho=\rho$ or the distance is at least $c/\sqrt N$ for an absolute $c>0$. If $g\rho=\rho$, its eigenvalue on the vector $(\rho,1)$ is $C'\rho+D$ and its determinant is the norm of that Eisenstein integer. The norm form $u^2-uv+v^2$ is zero modulo a prime $q\equiv2\pmod3$ only when both variables vanish modulo $q$, by irreducibility of $T^2-T+1$ there. This proves the stated sufficient condition for nonoccurrence of a stabilizing matrix (at $q=2$ check the same polynomial).

Write $w=(z-\rho)/(z-\bar\rho)$. In this disk coordinate the stabilizer of order three in the modular group acts by rotation. Its invariance and the triple zero give the local expansion $j(z)=c_3 w^3(1+O(w^3))$ with $c_3\ne0$. Thus a sufficiently small invariant $J$ has a representative hyperbolically within $O(|J|^{1/3})$ of $\rho$. Given two such invariants $J_1,J_2$ in a cyclic $N$-isogeny, choose both representatives this way. There is an integral matrix $g$ of determinant $N$ carrying the first representative to the second, since the changes of representatives have determinant one. By the triangle inequality $d_{\rm hyp}(\rho,g\rho)\ll\max_i|J_i|^{1/3}$. In particular there is an absolute $c_0>0$ such that $\max |J_i|\le c_0 N^{-3/2}$ forces $g\rho=\rho$. Then $g$ acts by an exact rotation in $w$; using the expansion at the two representatives gives for nonzero $J_i$
~~~math
               |\ln |J_1|-\ln|J_2||\ll\max_i|J_i|.
\tag{1}
~~~
The constant is absolute for this entire family of isometries. [Elliptic points, the order of vanishing of $j$, and the modular coordinate](https://terrytao.wordpress.com/2021/02/02/246b-notes-3-elliptic-functions-and-modular-forms/) · [Cyclic isogenies and determinant matrices](https://www.jmilne.org/math/CourseNotes/MF.pdf)

Normalize two exponents of the same sign to be positive by inverting the unit when necessary. Dimitrov's theorem supplies a conjugate $z$ with $-\ln|z|\ge c_1/d$ where $c_1=(\ln2)/4$. Both invariants $J_1=z^a,J_2=z^b$ have modulus at most $\exp(-c_1 m/d)$. With sufficiently large $C$ the first summand $Cd\ln(2N)$ already forces a stabilizing matrix. If $a\ne b$, (1) now requires $c_1|a-b|/d\ll\exp(-c_1 m/d)$, contradicted by the bound in condition 2 after increasing $C$. [Dimitrov, *The Schinzel–Zassenhaus conjecture*](https://annals.math.princeton.edu/articles/22975)

For opposite signs normalize so that the exponent of larger magnitude is negative. At the same conjugate, one invariant has modulus at most one and the other has logarithmic modulus at least $c_1s/d$. Representatives in the standard fundamental domain of all $|j|\le1$ lie in a fixed compact set $K$ by the pole at infinity. For $z\in K$ and an integral matrix of determinant $N$, its image has imaginary part $N\Im z/|cz+d'|^2\ll N$: the denominator is at least one if $c=0$, and at least $(\Im z)^2$ otherwise. We may take the target representative to be reduced by multiplying on the left by a modular transformation. In the fundamental domain $\ln^+|j(z')|\ll1+\Im z'$ by the expansion at infinity. The target therefore satisfies $c_1s/d\ll N$, contradicting condition 3 for large enough $C$.

## Prime incidence and full binary coverage

For $X=2^{n-1}<p<2X$ take integer caps $N\le B$ and $|a|,|b|\le T$. For a support upper bound $2\le V\le X$ the number of primes in the dyad admitting a qualifying mark with $Y_n(x)\le V$ is
~~~math
     \ll V B^2 T^2\left(\ln(2B)+\frac{T\ln(2n)}n\right).
\tag{2}
~~~
For condition 2 or 3 remove any cyclotomic part of a nonzero signed difference $F$ of binary words of length $n$, after trimming its initial monomial. At a tested mark with $r=\mathop{\rm ord}_p x$ and $\varphi(r)\ge n$, no removed factor $\Phi_h$ can vanish: reduction gives $r\mid h$, hence $\varphi(r)\le\varphi(h)\le\deg F<n$. The remaining monic factor $F_0$ has Mahler measure at most $\sqrt n$ by Jensen and Parseval. Condition 1 permits keeping all factors. By the complex separation theorem, the product of $\Phi_N(\alpha^a,\alpha^b)$ over all roots of $F_0$ is a nonzero rational integer. Negative exponents preserve integrality since the roots are units. If $F(x)=0$ at a qualifying mark, $p$ divides that integer by reducing at a prime over $p$.

With $D=\psi(N)=N\prod_{q\mid N}(1+1/q)$, the modular polynomial has bidegree $(D,D)$ and log coefficient length $O(D\ln(2N))$. Thus the product integer has log absolute value $O(nD\ln(2N)+TD\ln(2n))$: normalize each conjugate by its positive and negative exponent extremes and use $M(F_0)$ for both radial directions. Sum over the tested triples and use $\sum_{N\le B}\psi(N)\ll B^2$. Dividing each log by $\ln X$ bounds the primes charged by this one difference. Average over two independent fair words. At any mark with $Y_n\le V$, their chance of a collision with nonidentical words is at least $1/V-2^{-n}\ge1/(2V)$. This proves (2). For subpower caps use (2) at every fixed exponent $V=X^{1-\epsilon}$ and take a diagonal density-one set. [Coefficient height, Breuer and Pazuki](https://arxiv.org/pdf/2211.06019#page=2) · [Collision averaging in the prime dyad](near-full-binary-subset-sums-from-a-product-of-power-traces.md#counting-the-primes-at-the-original-width)

For every fixed $K\ge1$ and caps $B,T\le n^K$, the same argument gives complete coverage $Y_{\lceil C_Kn\rceil}(x)=p$ on density-one primes, under the stated conditions now imposed with $d=\lceil C_K n\rceil$ and, in cases 2 and 3, $\varphi(r)\ge d$. The level-two and diagonal cases retain their full stride ranges. In detail (2) gives $Y_n>p/n^{5K+4}$ after deleting a density-zero set. Choose an integer $h>3(5K+4)$, put $l=\lceil n/\ln n\rceil$ and choose $C_K=2h+4$. Let $e_i$ range independently over the $l$ consecutive integers starting at $in+(i-1)l$, for $1\le i\le h$. Outside $n^{O_K(1)}$ further primes per dyad, the $l^h$ values $s=\sum_i x^{e_i}$ are distinct and nonzero at all qualifying marks. Indeed a zero or duplicate gives a nonzero signed word of degree below $d$ with at most $2h$ terms. Apply the preceding nonzero-product argument separately to each of the polynomially many words and triples with this degree bound and with $\ln M(F_0)\le\ln(2h)$. Monomial differences have no nonzero roots. The windows are disjoint so distinct choices have distinct formal polynomials.

Put $A$ equal to the full width-$`n`$ support and $\Delta=p/|A|-1$. We have $l^h>\Delta^3$ eventually. For the uniform probability on $A$ the squared absolute Fourier coefficients at nontrivial characters sum to $\Delta$. Averaging their products at a frequency and its $s$-multiple over our $l^h$ nonzero scalars gives a scalar with sum at most $\Delta^2/l^h$. Parseval and Cauchy–Schwarz give $p/|A+sA|-1\le\Delta^2/l^h$. If $\Delta>0$ this implies $|A+sA|+|A|>p$. Therefore adding a final dilated copy of $A$ covers the field. All $h$ shifted copies of the word defining $sA$ fit between the first and final blocks since consecutive chosen exponents differ by at least $n$. The resulting width is at most $(h+2)n+hl\le C_K n$. The case $\Delta=0$ is immediate. In particular the first $q$-power width of odd support is less than $q\lceil C_Kn\rceil$ for each odd prime $q$. [Support parity and the least Eisenstein level](../2026-12-16/the-least-modular-level-detected-by-the-parity-of-ordinary-binary-supports.md)

The existence of a qualifying isogeny for every exceptional multiplier is open. The argument establishes exponential binary growth and the stated covering estimates whenever the correspondence is present.

## One isogeny among short signed subset sums

At level two one can test sums at both endpoints in place of single powers. Let $A,B$ be any integer polynomials of degree at most $T$ and coefficient one-norm at most 1000. They may also both be evaluated at $x^{-1}$ in place of $x$. If $\Phi_2(A(x),B(x))=0$, then

* at **every** sufficiently large prime, $\mathop{\rm ord}_p x\ge n$ and $T\le15n/2$ imply $Y_n(x)>e^{n/55}$,
* at density-one primes every hit at any subpower cap $T=p^{o(1)}$ has $Y_n(x)\ge p^{1-o(1)}$, at every order,
* for every fixed $K$, at density-one primes every hit with $T\le n^K$ has $Y_{\lceil C'_K n\rceil}(x)=p$ for a constant $C'_K$.

Indeed, on the bidisk of radius 1000 the sum of absolute values of the nonconstant terms of $\Phi_2$ is less than $63\cdot10^{12}$. The constant term has magnitude greater than $157\cdot10^{12}$. It follows both that $W=\Phi_2(A,B)$ has no zero in the unit disk, and that $`\|W\|_1<2^{48}`$ by substitution and the triangle inequality. In particular it shares no root with an integer unit polynomial irreducible over the rationals, since every algebraic unit has a conjugate in that disk. The degree of $W$ is at most $4T$. Inversion preserves binary support sizes by reversing the word and multiplying by a nonzero scalar.

For the first assertion suppose $Y_n\le e^{n/55}$. The fixed-rate inverse supplies a marked nontorsion unit $\alpha$ of degree $d<n/316$ and log measure $H<3/160$ reducing to $x$. The nonzero integer norm of $W(\alpha)$ is divisible by $p$. Yet at the tested width,
~~~math
 \ln|\mathrm N W(\alpha)|\le48d\ln2+4TH
        < n\big(48\ln(2)/316+90/160\big)<\ln p
~~~
for sufficiently large $n$. [Fixed-rate degree and measure estimate](../2026-12-17/ordinary-subset-growth-far-beyond-one-certified-score-width.md#the-degree-available-at-an-input-with-small-support)

There are $O((2T+3)^{2000})$ choices of the pair, by using up to 1000 signed monomials in each polynomial with repetitions allowed. Apply the proof of (2) with all factors of $F$ retained, using the degree and coefficient bounds for $W$. For subpower $T$ the prime count at threshold $V$ is $V X^{o(1)}$. For polynomial $T$ this count is $V n^{O_K(1)}$. The disjoint-window proof applies unchanged, since its additional sparse word differences also have only algebraic unit roots. This proves the final two assertions.

Finally, throughout the density-one conclusions with degree parameter $d\le C_K n$, the displayed hypothesis $\varphi(r)\ge d$ can be replaced by $r\ge n$ after removing a further density-zero set. Indeed $r/\varphi(r)\le1+\log_2r$, so an exceptional order would be a divisor of $p-1$ in $[n,O_K(n\ln n)]$. Ford's shifted-prime divisor estimate gives prime density zero in this range. The exceptional-prime estimate (2) itself uses the original totient hypothesis. [Shifted-prime divisor bound in this range](../2026-12-16/ordinary-subset-sums-when-two-powers-are-linked-by-a-cyclic-isogeny.md)

## Testing the entire ordinary binary support for a two-isogeny

Write $S_n(x)$ for the set of all $Y_n(x)$ ordinary sums. Suppose that two elements of $n^{-1}S_n(x)$, possibly equal, satisfy $\Phi_2(u,v)=0$ in $\mathbb F_p$. The two words may have arbitrary weight and may use every position. Among primes $X=2^{n-1}<p<2X$, the number admitting even one such multiplier of order at least $n$ and rate $g=n^{-1}\ln Y_n(x)\le1/55$ is at most
~~~math
          X^{2(1/55+10^{-7})/\ln2+o(1)}< X^{0.053}.
\tag{3}
~~~
More generally, for each $\epsilon>0$ there is a fixed $s>0$ for which the number admitting such a multiplier with $g\le s$ is at most $X^\epsilon$. Thus for the prime-counting question with those quantifiers it suffices to consider the multipliers whose normalized full support contains no two-isogeny. At **every** prime, along any sequence of eligible multipliers for which the normalized support contains a two-isogeny and $p\to\infty$, one has
~~~math
           \liminf\frac{g\ln n}{\ln\ln n}\ \ge\ \frac{\ln2}{4}.
\tag{4}
~~~

To prove (3), use the fixed-rate inverse cited above. Its marked unit $\alpha$ has degree $d<n/316$, log measure $H<3/160$ and native support of size at most $e^{nt}$, where $t=1/55+10^{-7}$. Over the whole prime dyad the number of possible minimal polynomials is $e^{o(n)}$ by the subexponential count at bounded measure. Fix one of these polynomials and one of its complex roots $\alpha$. For every distinct value in $S_n(\alpha)$, choose one representing binary polynomial. Every reduction of this root at a multiplier has its entire support covered by the reductions of these representatives, because equality at $\alpha$ implies equality at the marked multiplier. [Count at bounded measure](../2026-12-11/a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md)

For any pair $A,B$ of the chosen representatives put $U=n^4\Phi_2(A(\alpha)/n,B(\alpha)/n)$. This is an algebraic integer since the total degree is four. It is nonzero because $\alpha$ has a conjugate of modulus at most one, at which both normalized words have modulus at most one. At every embedding $\sigma$ one has $|A(\sigma\alpha)|/n,|B(\sigma\alpha)|/n\le\max(1,|\sigma\alpha|)^{n-1}$. Thus for the fixed constant $C_2=\sum_{i,j}|[X^iY^j]\Phi_2|$,
~~~math
   \ln |\mathrm N U|\le d(4\ln n+\ln C_2)+4(n-1)H.
\tag{5}
~~~
Any marked reduction giving an edge has $p\mid\mathrm N U$. The right side of (5) is $O(n\ln n)$, so at most $O(\ln n)$ primes of the dyad divide any one norm. There are at most $e^{2nt}$ pairs per polynomial. Multiplying the counts and substituting $n=1+\ln X/\ln2$ proves (3). For general sufficiently small fixed $s$, full-width transfer gives the native bound with $t=s+O(e^{-c/s})$, bounded $H$, and $d=O(n)$. The same count proves the assertion for $X^\epsilon$ by taking $s$ small enough. [Full-width transfer and joint degree and measure bounds](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width)

For (4), suppose along a sequence that $g\le \eta\ln\ln n/\ln n$ for some fixed $0<\eta<(\ln2)/4$. Write $v=\ln(1/g)$. The joint bound for the same unit gives $H\le g+O(e^{-c/g})=o(1)$ and $(d/n)(v-\ln v-O(1))\le g+O(g^3)$. Since $v\ge(1-o(1))\ln\ln n$ we get $d/n\le(\eta+o(1))/\ln n$. Divide (5) by $n$. Its right side is at most $4\eta+o(1)<\ln2$, whereas divisibility by $p$ requires at least $(\ln p)/n\to\ln2$. This proves (4).

The prime count also holds uniformly when the two tested sets are $(S_n(x)+b_i)/h_i$, $i=1,2$, with integers $h_i>0$, $n+|b_i|\le1000 h_i$ and $h_i,|b_i|\le e^{o(n)}$ for any prescribed subexponential cap. The number of choices multiplies (3) by $e^{o(n)}$. After clearing denominators by $h_1^3h_2^3$, the two normalized words at a contracting conjugate lie in the radius-1000 bidisk. At other conjugates each has modulus at most $1000\max(1,|\sigma\alpha|)^{n-1}$. The log norm is $O(n(1+\ln(h_1h_2)))$ and hence costs only polynomially many primes per pair. In particular all these moving affine images of the support can be tested at once in the prime-counting reduction. Whether they necessarily contain such a pair for the remaining multipliers is open.
