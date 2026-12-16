# A finite set of exponent patterns for short pair-sum collisions

Let $n=\lceil\log_2p\rceil$ and $\operatorname{ord}_p(x)\ge n$. Suppose two different unordered pairs of powers of $x$ have equal sums, and their four exponents lie in an interval of span $s=o(n)$. Write $Y_n(x)$ for the number of ordinary subset sums of the first $n$ powers. All the estimates below apply along every sequence of such primes and multipliers.

* One always has $Y_n(x)\ge p^{0.40361289-o(1)}$. The fair-word collision probability is at most $p^{-0.40361289+o(1)}$.
* For four distinct positions, subtract their minimum and divide the resulting exponents by their gcd. If the span of these normalized positions tends to infinity, then $Y_n(x)\ge p^{0.4597352-o(1)}$.
* Write $\theta=1.324717957\ldots$ for the positive root of $X^3-X-1$. To prove $Y_n(x)\ge p^{\log_2\theta-o(1)}$ for the entire short-pair class, it suffices to test four distinct normalized positions of span at most $62{,}595$. Each test compares the spectral radius of a finite nonnegative integer matrix with $\theta$. The optimal growth base for this class is attained by a fixed polynomial in this finite family.

The cutoff $62{,}595$ follows from two Fourier degrees, $117$ and $535$. The finite list has not been checked. The result concerns multipliers with the indicated collision. The unrestricted growth estimate at arbitrary high-order multipliers remains open.

## Passing from a pair equality to its algebraic factor

For four distinct positions, translation and an overall sign give $R=1+T^a-T^b-T^c$ with distinct positive $a,b,c$. Write $g=\gcd(a,b,c)$, $R(T)=R_0(T^g)$ and $D=\deg R_0$. A cyclotomic factor of $R$ can only occur when two powers at a root of unity coincide or are opposites. Indeed two chords of the unit circle with the same nonzero midpoint have identical endpoint pairs, and a chord through zero is a diameter. Thus every cyclotomic factor divides some $T^j\pm1$ with $j$ at most the original span. Since that span is $o(n)$, no cyclotomic factor vanishes at $x$ for large $p$. The same argument works if one pair uses a repeated position.

For four distinct positions, every nontorsion factor is nonreciprocal. Equality at a root and its inverse forces identical pair products if the common sum is nonzero, and then identical pairs. A zero sum also forces torsion. By Mills's factorization theorem there is a unique noncyclotomic factor, with multiplicity one. The four exceptional families in that theorem have sign product $-1$ and the families that are products of binomials have only torsion roots. Consequently the unique factor $P$ of $R$ has $M(P)=M(R)=M(R_0)<2$, the strict inequality following from Jensen and Parseval. If $P_0$ is the corresponding factor of $R_0$, then $P_0(T^g)$ is irreducible. It has only nontorsion roots, and all remaining factors of $R_0(T^g)$ are cyclotomic. For a root $\alpha$ of $P$ this yields $[\mathbb Q(\alpha):\mathbb Q(\alpha^g)]=g$. The $g$ residue classes of positions modulo $g$ therefore give independent coordinates over $\mathbb Q(\alpha^g)$. [Mills, Theorem 2](https://journals.msp.org/mscand/article/download/1562/1561/1593#page=7) · [Factorization details](../2026-12-11/counting-primitive-returns-at-all-roots-of-signed-trinomials-and-quadrinomials.md#factorization-and-the-four-exceptional-families)

For any of the pair witnesses, an irreducible factor vanishing at $x$ has $M(P)\le2$ and degree at most the original span. For a doubled position the bound follows by writing the host on the circle as $2(1-U)$ up to a unit monomial, with $U$ an average of the two other monomials. The constant coefficients in the powers of $U$ are nonnegative, so the circle mean of $\log|1-rU|$ is nonpositive for $r<1$. Let $r\uparrow1$ by continuity of Mahler measure. The factor is nonreciprocal or a nonunit by the same pair and inverse argument. At the full width, the interpolation estimate for a nonreciprocal irreducible factor of a witness of coefficient one-norm four bounds the number of distinct native word values in one residue by $K=\exp(o(n))$, uniformly. If the native fair-word probabilities are $u_j$, Cauchy–Schwarz gives
~~~math
 \sum_z\left(\sum_{j\mapsto z}u_j\right)^2\le K\sum_j u_j^2.
~~~
For a nonunit all native words are distinct by the two unit extreme coefficients of a trimmed word difference. Every nonreciprocal unit has native collision probability below $2^{-0.40361289n}$ at every width. This proves the first claim, since support is at least the reciprocal of the collision probability. [All-prime transfer for a bounded relation](binary-word-fibers-at-an-expanding-factor-of-a-bounded-relation.md#nonreciprocal-factors-with-roots-on-both-sides-of-the-circle) · [Native collision theorem](../2026-12-12/optimizing-the-gaussian-bound-for-a-failure-of-digit-reversal.md)

With one doubled position the sharper target for support already holds. A pair on the same side of that position gives distinct native word values at every nontorsion factor. For opposite sides, at a unit root the directed sandpile bound gives $Y_n(\alpha)\ge M(P)^n$ at every width. The sign condition there holds for the ordinary midpoint. Smyth's bound gives $M(P)\ge\theta$. The same transfer loses only $K$. [Same-side and opposite-side midpoint proofs](../2026-12-11/binary-growth-when-two-powers-average-to-the-middle-site.md) · [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

## A lower bound from an edge of the Newton polygon

Set $F=1+X-Y-Z$ on the three-dimensional unit torus. Let $H$ be a connected subtorus of dimension at least two containing the circle with coordinates $(T^{a/g},T^{b/g},T^{c/g})$. The four support characters on $H$ are distinct and span its character lattice over $\mathbb Q$. Assume the circle section has a nontorsion root. For the log measure with respect to Haar probability,
~~~math
 m_H(F)\ge I=\frac2\pi\int_0^{\pi/3}\log(2\cos u)\,du
                =0.3230659472\ldots .                              \tag{1}
~~~
In rank two, choose an edge containing exactly two support points, with a single support point at the opposite extreme of the normal projection. A triangle admits such an edge even if the fourth point lies on its boundary. In a quadrilateral choose an edge without a parallel opposite edge. The remaining case is a parallelogram, for which the sign product $+1$ factors $F$ into two binomials up to a unit monomial. Its circle section then has only torsion roots. In rank three the four points are affinely independent and an integral projection can assign equal height to two points and different positive heights to the other two. Divide the projection by its content to use it as an integer coordinate.

At each choice of the transverse angles the polynomial in the projected variable has one extremal coefficient a unit monomial and the other a binomial. Univariate Jensen bounds its log measure below by the larger of their log moduli. On transverse averaging this is $\int\log^+|1+e^{it}|\,dt/(2\pi)=I$, since the character quotient in the binomial is nontrivial. This proves (1). Four equal-panel trapezoids and concavity of $\log(2\cos u)$ give the elementary bound $I\ge \log(12(2+\sqrt3))/12>0.316$.

In rank three the exact mean is $7\zeta(3)/(2\pi^2)>0.426$. Indeed group the four terms into two binomials and integrate their relative phase first. Jensen gives the maximum of two independent copies of $\log(2\cos u)$ with $u$ uniform on $[0,\pi/2]$. The smaller of the two angles gives the larger logarithm. Its density yields the integral
~~~math
       \frac8{\pi^2}\int_0^{\pi/2}(\pi/2-u)\log(2\cos u)\,du
       =\frac4{\pi^2}\sum_{k\ {\rm odd}}\frac1{k^3}.
~~~
For the equality integrate the cosine series $\sum_{k\ge1}(-1)^{k-1}\cos(2ku)/k$, first with Abel damping. The logarithms converge in $L^1$, for example by dominance by a constant plus $|\log\cos u|$ for damping parameters in $[1/2,1)$. The same series on $[0,\pi/3]$ gives the tighter elementary bound $I>0.32305$. In fact $I$ is $\sqrt3/(2\pi)$ times the sum, over $j\ge0$, of
~~~math
 (6j+1)^{-2}+(6j+2)^{-2}-(6j+4)^{-2}-(6j+5)^{-2}.
~~~
All groups are positive and the first thirty give the stated lower bound. The first thirty terms of the ordinary zeta series suffice for the rank-three lower bound.

## A logarithmic estimate on the original circle

Write $v=(v_1,v_2,v_3)=(a/g,b/g,c/g)$, $D=\max_i v_i$, and $W(t)=|F(e^{2\pi i v_1t},e^{2\pi i v_2t},e^{2\pi i v_3t})|$. Put
~~~math
    k_1=v_1+v_2-v_3,\quad k_2=v_1-v_2+v_3,\quad k_3=-v_1+v_2+v_3 .
~~~
Every $k_i$ is nonzero, since an equality of two pair sums of the *exponents* makes the support a parallelogram and the signs factor the host into cyclotomic binomials. For any two distinct indices,
~~~math
                W(t)\ge|\sin(\pi k_it)\sin(\pi k_jt)|.                  \tag{2}
~~~
For the first two, group $1+X$ against $Y+Z$ and use $W\ge\big||1+X|^2-|Y+Z|^2\big|/4$. The cosine difference gives (2). The other two groupings use $1-Y$ against $Z-X$, or $1-Z$ against $Y-X$, with the same absolute sine factors.

Choose $|k_i|=L$ largest. Since each $2v_j$ is a sum of two $k_i$, we have $L\ge D$ and $\gcd(k_1,k_2,k_3)\le2$. If $d_1,d_2$ are the gcds of $L$ with the other two absolute frequencies, then $d_1d_2=\gcd(d_1,d_2)\operatorname{lcm}(d_1,d_2)\le2L$. Choose the smaller gcd and divide both frequencies of this pair by it. The larger reduced frequency $b'$ satisfies $b'\ge\sqrt{D/2}$, and the smaller $a'$ is coprime to $b'$. Removing the common divisor preserves the joint distribution of the two absolute sines.

Define, for $\eta>0$,
~~~math
 J(\eta)=\int_0^1\operatorname{arsinh}\!\left(\frac{\eta}{|\sin\pi u|}\right)du .
~~~
Then
~~~math
 \int_0^1\frac12\log(1+\eta^2/W(t)^2)\,dt
 \ \le\ J(\eta)+\frac1{b'}\log(1+e^{-2b'\operatorname{arsinh}\eta}).      \tag{3}
~~~
To prove this, apply (2) and condition on $u=b't\bmod1$. The possible values of $x=a't\bmod1$ are the $b'$ translates of $a'u/b'$ by multiples of $1/b'$, with equal weights. Write $s=\operatorname{arsinh}(\eta/|\sin\pi u|)$. The log integrand for the sine product is $\log|\sin(\pi x+is)/\sin(\pi x)|$. By the finite sine product its conditional average equals
~~~math
       \frac1{b'}\log\left|\frac{\sin(\pi a'u+ib's)}{\sin(\pi a'u)}\right|.
~~~
Use $|\sin(z+ih)|\le\cosh h$ for real $z,h$ and $\int_0^1\log|\sin(\pi a'u)|\,du=-\log2$. The resulting upper bound is $J(\eta)$ plus the average of $\log(1+e^{-2b's})/b'$. Since $s\ge\operatorname{arsinh}\eta$, this proves (3). All zero sets in these integrals are finite and their logarithms are integrable.

For numerical bounds we use
~~~math
       J(\eta)\le\frac{2\eta}{\pi}
           \left(1+\log(4/\eta)+\frac{\eta^2}{\pi^2}\right).            \tag{4}
~~~
On $0<u\le\pi/2$, the difference between $\operatorname{arsinh}(\eta/\sin u)$ and $\operatorname{arsinh}(\eta/u)$ is at most $\eta(\csc u-1/u)$. The last factor has integral $\log(4/\pi)$. The integral of $\operatorname{arsinh}(\eta/u)$ is $(\pi/2)\operatorname{arsinh}(2\eta/\pi)+\eta\operatorname{arsinh}(\pi/(2\eta))$. Apply $\operatorname{arsinh} z\le z$ to the first term and $\operatorname{arsinh} z\le\log(2z)+1/(4z^2)$ to the second to obtain (4).

## Polynomial majorants and the two Fourier degrees

Let $l\ge25$, $B=2l-1$, $w=|F|^2/16\in[0,1]$ and $V(w)=T_l(1-2w)$, where $T_l$ is the Chebyshev polynomial of the first kind. Let $Q_B$ interpolate the values and first derivatives of $\log w$ at the $l$ distinct roots of $V$ in $(0,1)$. Its degree is at most $B$. For $0<w\le1$,
~~~math
 0\le Q_B(w)-\log w
   =V(w)^2\int_0^\infty\frac{du}{(w+u)V(-u)^2}
   \le \log\!\left(1+\frac{0.347}{l^2w}\right).                       \tag{5}
~~~
Indeed the polynomial $[1-V(w)^2/V(-u)^2]/(w+u)$ interpolates $1/(w+u)$ with the required multiplicities. Integrate the interpolation identity in the representation $\log w=\int_0^\infty[(1+u)^{-1}-(w+u)^{-1}]\,du$. Finite-dimensional Hermite interpolation commutes with this integral because all the values and derivatives at its positive nodes converge.

To check the upper bound, $|V(w)|\le1$ on $[0,1]$, and $V(-u)^{-2}\le1$ on $u\ge0$. Its integral is
~~~math
  \frac1{2l}\int_0^\infty\sinh(z/l)\operatorname{sech}^2z\,dz
  \ \le\ \frac{\log2}{2l^2}+\frac{2}{l^4(2-1/l)^4}
  \ <\ \frac{0.347}{l^2}.
~~~
Here $\int_0^\infty z\operatorname{sech}^2z\,dz=\log2$. Use $\sinh x\le x+x^3e^x/6$ and $\operatorname{sech}^2z\le4e^{-2z}$ for the remaining term. Against the decreasing factor $(w+u)^{-1}$, moving this mass to the initial interval of length $0.347/l^2$ can only increase the integral. This proves (5).

Consequently $\log4+Q_B(w)/2$ majorizes $\log|F|$ everywhere, with an integrable singular difference at zeros. On the original circle the mean excess is bounded by the right side of (3) for any $\eta\ge4\sqrt{0.347}/l$. Its Fourier modes belong to $B\mathcal P$, where $\mathcal P$ is the convex hull of $e_i-e_j$ for $0\le i,j\le3$, $e_0=0$ and $e_1,e_2,e_3$ the coordinate vectors. This follows by expanding powers of $|F|^2$.

First take $l=59$, $B_1=117$. If no nonzero integral vector in $B_1\mathcal P$ annihilates $v$, the majorant has exactly the same mean on the circle as on the full three-torus. Thus its circle mean is at least the rank-three log measure. Otherwise fix one such vector $h_1$. Next take $l=268$, $B_2=535$. If $h_1$ spans all the annihilating modes in $B_2\mathcal P$ over $\mathbb Q$, the majorant at this second degree has the same mean on the circle as on the connected rank-two subtorus cut out by the primitive vector parallel to $h_1$. Indeed its Fourier modes integrate to one on either group precisely when they belong to this rational line, and to zero otherwise. The mean is therefore at least $I$ by (1).

The remaining possibility gives two independent annihilating integral vectors $h_1\in B_1\mathcal P$ and $h_2\in B_2\mathcal P$. Each component of $h_1\times h_2$ has absolute value at most $B_1B_2$. For two vertices of $\mathcal P$ every two-coordinate determinant is $0$ or $\pm1$: each projected vertex is a coordinate vector with either sign, a signed difference of the two coordinate vectors, or zero. Bilinearity and convexity give the bound on the whole pair of dilated polytopes. The integral cross product is a nonzero integer multiple of the primitive vector $v$. Hence $D\le B_1B_2=62{,}595$.

For $D>62{,}595$, inequality (3) has $b'>176.9$. At $l=59$ take $\eta=0.03994$. Equations (3) and (4) give mean excess below $0.14258$. At $l=268$ take $\eta=0.008793$ and the excess is below $0.04012$. For instance $\log(4/\eta)<4.607$ and $6.121$, respectively. For the last summand of (3), use $\operatorname{arsinh}\eta\ge\eta-\eta^3/6$ and $\log(1+x)\le x$, giving upper bounds $10^{-8}$ and $0.000253$. Thus one of the two comparisons gives
~~~math
 \log M(R_0)\ge\min(0.426-0.14258,\ 0.32305-0.04012)
                 >0.28290>\log(1.326967).                              \tag{6}
~~~
The last comparison follows from the first six terms of the exponential series. To obtain the growing-span limit, use any fixed common degree $B=2l-1$ in both rank comparisons. Two independent relations would give $D\le B^2$. Otherwise (1), (3) and (5) give $\liminf_{D\to\infty}\log M(R_0)\ge I-J(4\sqrt{0.347}/l)$. Sending $l\to\infty$ gives $I$. [General background on monomial substitutions](https://arxiv.org/abs/2203.12259)

## From the measure to the original word and the finite remainder

For a nontorsion unit of log measure $H$ the two-group discrete Gaussian estimate gives, at every word width, negative log collision probability per site at least
~~~math
 C(H)=\tfrac12\log\frac{\Theta(1/2)}{\Theta(e^{4H}/2)},\qquad
          \Theta(u)=\sum_{j\in\mathbb Z}e^{-uj^2}.
~~~
It is increasing. The preceding bounds give $C(I)/\log 2=0.459735214\ldots$ in the growing-span limit. Above the explicit cutoff, (6) gives $M(P)>1.326967$. The optimized native collision estimate at this measure gives at least $\log\theta$ per site. The all-prime fiber bound transfers both conclusions. [Finite Gaussian inequality (3)](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression) · [Measure threshold and enclosures](../2026-12-12/optimizing-the-gaussian-bound-for-a-failure-of-digit-reversal.md)

For each remaining normalized host, discard cyclotomic factors and keep the unique noncyclotomic factor $P_0$ if one exists. Its roots are off the unit circle by the chord argument. At a root $\beta$, the growth base $\lambda(P_0)=\lim_{t\to\infty}Y_t(\beta)^{1/t}$ is the spectral radius of a finite nonnegative integer matrix. To see effectiveness, a path reading two equal words from highest exponent to lowest has integral carries in $\mathbb Z[\beta]$. At an embedded root $z$ they have absolute value at most $1/|1-|z||$, by summing the known prefix for $|z|<1$ and the required suffix for $|z|>1$. These bounds give a finite effectively enumerable set in the embedding lattice. Recognize equality of two words with those carries, project the language of pairs whose second word is smaller in lexicographic order, and take the complement. The resulting regular language has one representative per endpoint at each width. Its accessible and coaccessible transition matrix gives the rate. Existence of the limit also follows from submultiplicativity. [Automaton and spectral-radius proof](../2026-12-09/periodic-leading-constants-for-the-binary-counts-of-a-hyperbolic-unit.md#counting-one-representative-per-endpoint)

At a dilated host with this fixed primitive shape the $g$ independent lanes have lengths $\lfloor n/g\rfloor$ or $\lceil n/g\rceil$. These lengths tend to infinity since $g\le s=o(n)$ for the original collision span. Their support sizes multiply. The transfer bound and reduction of native equalities give $Y_n(x)^{1/n}\to\lambda(P_0)$.

Conversely each retained $P_0$ occurs at arbitrarily large primes, for example primes splitting completely in its splitting field. At every sufficiently large prime admitting a root, each such root has order greater than $n$. Otherwise $p$ would divide a nonzero norm of $\beta^j-1$ for $j\le n$, of size at most $2^{\deg P_0}M(P_0)^n<p$ since $M(P_0)<2$. The entire binary partition agrees at such a prime. Geometric summation in each off-circle embedding bounds the norm of a length-$n$ difference by $O_{P_0}(M(P_0)^n)<p$. Thus its growth rate is achieved on prime inputs.

The host $1+T^4-T^2-T^3=(T-1)(T^3-T-1)$ includes the plastic number itself, with $\lambda=\theta$. Its real binary sums have gaps at most one by induction since $1<\theta<2$, and the embedding bound gives the opposite exponential inequality. The infimum of the limiting lower rates for the full short-pair class is therefore the logarithm of the smallest $\lambda(P_0)$ in the finite test above. It lies between $0.40361289\log2$ and $\log\theta$. Determining whether the upper endpoint is attained as the minimum remains open.
