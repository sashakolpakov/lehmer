# Forcing signed square roots from a loss in dissociated size

## A constant factor over number fields

For a nonzero multiplier $z$ and $n\ge1$ use

~~~math
 A_I(z)=\left\{\sum_{i\in I}\epsilon_i z^i:\epsilon_i\in\{0,1\}\right\},
 \qquad S=\ln|A_{[0,n)}(z)|,\qquad
 r=\max_{I\subseteq[0,n)}\{|I|: |A_I(z)|=2^{|I|}\}.
~~~

Intervals of positions contain integers only. A set $I$ with all $2^{|I|}$ sums distinct is called dissociated.

**Theorem 1.** Let $\alpha$ be a nontorsion algebraic unit, $K=\mathbb Q(\alpha)$. If $i=\sqrt{-1}\notin K$ and neither $\alpha$ nor $-\alpha$ is a square in $K$, then at $z=\alpha$, at every width,

~~~math
                         \boxed{ r\ln2\le S\le C r }                 \tag{1}
~~~

with an absolute $C$. In particular this holds for every positive real algebraic unit $\alpha$ with $\sqrt{\alpha}\notin\mathbb Q(\alpha)$.

For a positive real unit $\alpha\ne1$ let $a$ be the largest integer $j\ge0$ for which $\alpha$ has a $2^j$-th root in $K$. With $L(k)=\ln(2+k)\ln(2+\ln(2+k))$ one has more generally

~~~math
                              S\ll r L(a).                          \tag{2}
~~~

There is no dependence on the degree or on multiplicities in the relation polynomials. In fact the same estimate holds without the real hypothesis when $i\notin K$ if $a$ is defined using either sign of $\alpha$.

The restriction to no further square root is useful even for a sequence of positive real units with log Mahler measures tending to zero. Replace each $\alpha$ by its positive $2^a$-th root $\gamma$ in $K$. It generates the same field since $\gamma^{2^a}=\alpha$. It is a unit, has no further square root in $K$, and has log measure $2^{-a}\ln M(\alpha)$ by the product over embeddings. Finiteness of $a$ follows since the possible roots have bounded degree and bounded conjugates, hence belong to a finite list by the coefficient bounds. The same argument works with signs.

For a Salem number the positive root $\gamma$ is again a Salem number of the same degree. Raising all conjugates to $2^a$ gives precisely the conjugates of $\alpha$. Hence only $\gamma$ lies outside the unit circle and there is a nonreal conjugate on it. The complex conjugate of that latter root is its inverse. The irreducible polynomial therefore shares a root with its reciprocal and is reciprocal up to sign, giving the conjugate $1/\gamma$. Thus the Salem gap can be tested within the real case of (1).

## A direct prime consequence from a short prefix

Take an odd prime $p$ and $x\ne0$ modulo $p$. Suppose that an $\alpha$ as in (1) reduces to $x$, with degree $d$. Use $S,r$ at $x$ and put $v=2Ar$ with $A$ a sufficiently large fixed integer. If $v\le n$ and

~~~math
               (v-1)\ln M(\alpha)+d\ln v<\ln p,                     \tag{2a}
~~~

then $S\ll r$ at $x$ with an absolute constant. This only tests the first $v$ sites. It allows $p$ to be below the corresponding norm threshold at width $n$.

Indeed any two words of width $v$ with equal residues give a ternary difference $f$. If $f(\alpha)\ne0$, its absolute norm is at least $p$ by reduction and at most $v^d M(\alpha)^{v-1}$ by multiplying the bounds at all embeddings. Thus both partitions at $v$ agree. The proof of (1) below gives a polynomial on a prefix of this width. We explain after (9) why the same polynomial suffices at $x$ for the entire word.

## A necessary configuration in a prime cycle

Take an odd prime $p>2^{n-1}$ and $z=x\in\mathbb F_p^\times$ of order at least $n$. Let $h\ge1$ be an integer. Use the same $S,r,L$.

**Theorem 2.** For each sufficiently large absolute integer $A$ there is a constant $C_1=C_1(A)$ such that if

~~~math
                                S>C_1 r L(h),                       \tag{3}
~~~

then there is a power of two $R$ and a sign $\sigma$ such that, with $m=\lfloor Ar/R\rfloor$, there are nonzero residues $y_0,\ldots,y_h$ satisfying

~~~math
    \boxed{\begin{gathered}
         y_0=\sigma x^R,\qquad y_j^2=y_{j-1}\quad(1\le j\le h),
         \\ R>1\quad\Longrightarrow\quad \sigma=-1 ,
 \\ \ln\left|\left\{\left(\sum_{a=0}^{m-1} e_a y_j^a\right)_{j=0}^h:
                        e_a\in\{0,1\}\right\}\right|\le C_2(A)\,r/R .
    \end{gathered}}                                                  \tag{4}
~~~

Here $m\ge1$, $C_2(A)\ll\ln(\mathrm e A)$, and the implied constant is absolute. Thus the joint log count per site can be required to be arbitrarily small by first fixing $A$ sufficiently large. The same bits occur in every coordinate. In fact $2^h\ll(1+\ln m)^3$ and the $y_j$ are pairwise distinct.

There is a restriction on $R$ visible just from the group orders. Set

~~~math
       a=v_2(p-1),\qquad b=v_2((p-1)/\mathop{\mathrm{ord}}_p x).
~~~

If $b<a-1$ and $h>b$, then $R>1$ and

~~~math
        v_2(R)\ge\min(h,a-1)-b,\qquad
        h\ge a\quad\Longrightarrow\quad R=2^{a-1-b}.                 \tag{5}
~~~

For example, at $p\equiv5\bmod 8$ and a nonsquare $x$, (3) for any $h\ge2$ forces $R=2$. Thus it requires a chain starting **exactly at $-x^2$**, with the joint count in (4).

Indeed take exponents with respect to a generator modulo $p$. If $b<a-1$, an exponent of $x$ has 2-adic valuation $b$ and that of $-1$ has valuation $a-1$. For $R=1$ neither sign can give a $2^h$-th power if $h>b$. For $R>1$ the exponent of $-x^R$ must vanish modulo $2^{\min(a,h)}$. If $b+v_2(R)\ne a-1$ its valuation is the smaller of those two numbers. This proves (5).

We give the proof through an optimizer on one prefix. When $R>1$ a positive-sign predecessor in the polynomial constructed there would give a contraction of the lattice that cuts its shortest polynomial degree in half. In that case the other sign requires a primitive fourth root of unity in the number field. To pass down the entire chain in the prime problem, a single resultant excludes all failures of descent to the prime field.

## A prefix and a contraction

Take $A$ a sufficiently large fixed positive integer and suppose $n\ge 4Ar$, since otherwise $S\le n\ln2$ suffices for (1) and (2) and excludes (3). At width $w$ use the lattice of integer coefficient vectors whose polynomials of degree below $w$ vanish at $z$. Minimize

~~~math
          \ln\det M+u(w-\mathop{\mathrm{rank}}M),\qquad u=\ln\sqrt2 ,
~~~

over its sublattices, using covolume in the span and the greatest rank at ties. Write $B(w)$ for the minimum. In both settings the [binary lattice comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) and [binary Sauer bound](../2026-12-13/how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum) give for $r\le w\le n$

~~~math
              S_w\le2B(w)\le96r\ln(\mathrm e w/r),
             \qquad S_w=\ln|A_{[0,w)}(z)|.
~~~

The Sauer argument uses only the additive group. Thus on $[Ar,2Ar]$ the optimizer is nonzero and its codimension starts below $Ar/2$. By [shift inclusion and the consecutive-width argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), at some integer $Ar\le w<2Ar$ the codimension is unchanged at $w+1$ and the span at $w$ consists of all fitting multiples of a primitive integer polynomial $G$. In the prime setting use the [prime lift at this prefix](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) as in [the preparation at a regular width](removing-roots-of-unity-by-following-the-multiplicities-under-squaring.md#preparing-the-polynomial-at-the-prime). It gives a nontorsion algebraic unit $\alpha$ reducing to $x$ with the same optimizer. At an algebraic unit take $\alpha=z$ directly.

In either case the optimizer $M$ is the entire lattice of fitting integer multiples of $G$ by saturation in the kernel at $\alpha$ and Gauss's lemma. In particular $G(\alpha)=0$. Write $t_W(F)$ for the log Euclidean covolume of the $W-\deg F$ fitting coefficient shifts of a polynomial $F$ at width $W$. We have

~~~math
 X=B(w)=t_w(G)+u\deg G\ll r\ln(\mathrm e A),\qquad \deg G\ll X .
~~~

Thus $\deg G/w$ and $X/w$ are as small as needed. Jensen's inequality on each orthogonalized shift gives $(w-\deg G)\ln M(G)\le t_w(G)$, where $M(G)$ denotes Mahler measure. Hence both end coefficients have absolute value one, and we take $G$ monic.

Every linear contraction taking $M$ into the integer kernel at $\alpha$ takes it into $M$. Indeed, if its image projected off the span of $M$ has positive rank $j$, it has covolume strictly greater than $e^{uj}$ by comparison with the enlarged lattice and the tie rule. But the orthogonal quotient of $M$ by the kernel of this projected map has covolume at most $e^{uj}$ by comparison with the kernel, and a contraction cannot increase this volume. For zero rank use saturation.

Write

~~~math
                 G(T)=Q(T^R),\qquad \beta=\alpha^R,
~~~

with $R$ the greatest power of two possible. We have $Q(-\beta)\ne0$. Otherwise all the $2R$ rotations of $\alpha$ by $2R$-th roots of unity are roots of $G$. Projecting to each residue class of exponents modulo $2R$ then takes $M$ into the kernel at $\alpha$ by Fourier inversion, and hence into $M$. Applied to $G$, the class containing the constant term must be the whole of $G$ by divisibility and degree, contradicting maximality.

**The extra contraction.** If $R>1$, then

~~~math
                      Q(\alpha^{R/2})Q(-\alpha^{R/2})\ne0 .           \tag{6}
~~~

For $f\in M$, put $f_0(T)=\sum_j f_{Rj}T^j$. Since $G\mid f$, we have $Q\mid f_0$ by taking the same section in the product. If $Q(\tau\alpha^{R/2})=0$ with $\tau=\pm1$, the map

~~~math
                         f\longmapsto f_0(\tau T^{R/2})
~~~

takes $M$ into the kernel at $\alpha$. This is a contraction, selecting coordinates and reinserting them with signs at distinct positions within the width. It would send $G$ into $M$ as a nonzero polynomial of degree $\deg G/2$, which is impossible. This proves (6).

## The length of a chain that must survive

Write $Q^-$ for the monic associate of $Q(-T)$ and put

~~~math
          J=\gcd(Q,Q^-),\qquad P=Q/J,\qquad W=\lfloor w/R\rfloor .
~~~

Then $P(\beta)=0$ and $P$ has no pair of opposite roots. We have

~~~math
    \deg P\le\deg Q\ll X/R,\qquad
       t_W(Q)\le X/R,\qquad t_W(P)\ll X/R .                         \tag{7}
~~~

For clarity, the degree is small compared with $W$ since $R\le\deg G\ll X\ll r\ln(\mathrm e A)$ and $w\ge Ar$. Split the shifts of $G$ by residues modulo $R$ for the bound on $Q$. Reflection preserves the shift volume. The [gcd and lcm inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) gives $t_W(J)\le2X/R$. The [quotient estimate at half width](removing-roots-of-unity-by-following-the-multiplicities-under-squaring.md#preparing-the-polynomial-at-the-prime), applied to $Q,J$, now gives the last estimate exactly as in [the reduction to a polynomial without opposite roots](a-logarithmic-multiplicity-bound-by-interpolating-between-farey-neighbors.md#returning-to-ordinary-sums).

For a sign $\sigma$ construct a chain in $P$ starting at $\gamma_0=\beta$ and continuing by

~~~math
      \gamma_{j-1}=\sigma\gamma_j^2,\qquad P(\gamma_j)=0.
~~~

There is at most one choice at each step. The chain ends since a repeated value would make $\beta$ torsion. Write $l_\sigma$ for its number of steps. For every step

~~~math
                        \mathbb Q(\gamma_j)=\mathbb Q(\beta).         \tag{8}
~~~

In fact an automorphism of the splitting field fixing $\gamma_{j-1}$ fixes its unique predecessor in $P$, and the square relation gives the reverse inclusion.

The [integral interpolation lemma (2)](a-logarithmic-multiplicity-bound-by-interpolating-between-farey-neighbors.md#a-polynomial-with-no-pair-of-opposite-roots) gives

~~~math
 \begin{aligned}
    S&\ll_A r &&\text{if }l_+=l_-=0,
    \\ S&\ll_A r L(l_\sigma) &&\text{for each sign with }l_\sigma>0 .
 \end{aligned}                                                       \tag{9}
~~~

Indeed the number of record ratios strictly between $1/2$ and one is at most the number of steps, since the final vertex has ratio one. If neither sign works use the zero-record case. Let $U\mid P$ be the resulting monic integral divisor retaining $\beta$ and having no roots of unity. By (7) it costs $t_W(U)\ll (X/R)L(l_\sigma)$, taking $l_\sigma=0$ in the first case. Thus $F(T)=U(T^R)$ vanishes at $\alpha$ and in the modular case also at $x$. This polynomial has no torsion roots, unit constant coefficient, degree at most $\deg G\le w/2$ and

~~~math
       t_w(F)\le R\, t_{W+1}(U)\le2R\,t_W(U)\ll X L(l_\sigma).
~~~

The extra shift uses subadditivity in the number of shifts. The [one-polynomial bound (2)](keeping-one-polynomial-in-the-relation-lattices-at-all-later-widths.md#one-polynomial-suffices) applies since $w\ge32768r$ for our choice of $A$. That bound holds for orbits of abelian group automorphisms, including multiplication by the nonzero field element here. This proves (9).

If $R>1$, equation (6) gives $l_+=0$. A negative-sign step gives $\gamma_1/\alpha^{R/2}\in\mathbb Q(\alpha)$ by (8), and this element squares to $-1$. Consequently when $i\notin K$ neither sign works at $R>1$. At $R=1$, a chain of length $l\ge1$ gives

~~~math
                       \sigma\alpha=\gamma_l^{2^l}
                           \quad\text{in }K .
~~~

Using (9) proves (1) and (2), with $A$ now fixed absolutely. The lower bound in (1) is immediate from the definition of $r$.

For (2a), apply the prefix construction at $\alpha$ using the interval $[Ar,2Ar]$ with $r$ taken at $x$. The only input needed to find $w$ is an upper bound $r$ on the dissociated size through $2Ar$, true by the partition agreement. In this application $n\ge2Ar$ suffices. The resulting polynomial $F$ has $t_w(F)\ll_A r$ and vanishes at $x$ by reduction. Apply the one-polynomial bound directly to the orbit at $x$ of length $n$, with this $w$, to obtain $S\ll_A r$ there.

## Descent at the given prime

Under (3), by (9) and a sufficiently large choice of $C_1(A)$, some sign has a chain of at least $h$ steps. When $R>1$ this must be the negative sign by (6). Use a prime of the splitting field extended from the specified reduction $\alpha\mapsto x$, enlarging the field to contain $\alpha$ if necessary. The roots are units.

To keep the reductions in $\mathbb F_p$, write $P^-$ for the monic reflection of $P$. The absence of opposite roots gives a nonzero integral resultant. Since $2\deg P\le W$, the same gcd and lcm inequality used above gives

~~~math
     0\le\ln|\mathop{\mathrm{Res}}(P,P^-)|\le2t_W(P)
                              \ll r\ln(\mathrm e A)/R<\ln p.         \tag{10}
~~~

The strict inequality holds by $n\ge4Ar$ for $A$ sufficiently large. Thus the reduction of $P$ has no opposite roots even over the algebraic closure of $\mathbb F_p$. Starting with $\bar\gamma_0=x^R$, induct on the chain. Frobenius fixes the square of the next root, so either fixes that root or takes it to its negative. The latter is impossible by (10). Therefore $y_j=\sigma\bar\gamma_j$ belong to $\mathbb F_p^\times$ and satisfy the first two lines of (4).

For the joint count use the relation lattice of the columns

~~~math
                       (y_j^a)_{0\le j\le h},\qquad 0\le a\lt m .
~~~

It contains all fitting shifts of $Q(\sigma T)$, up to a global sign. Here $Ar/R\ge w/(2R)$, so $m\gg W$ for large $A$ and $m\le W$. In particular $\deg Q\le m/2$. Applying the binary lattice comparison to these columns gives

~~~math
  \ln|\text{joint support}|\le 2t_m(Q)+2u\deg Q
                    \ll X/R\ll r\ln(\mathrm e A)/R ,
~~~

as required. The bound does not grow with the number of readings.

Finally put $d=[\mathbb Q(\beta):\mathbb Q]$. By (8) and the product over embeddings, $\ln M(\beta)=2^h\ln M(\gamma_h)$. The left side is at most $\ln M(Q)\le t_W(Q)/(W-\deg Q)\ll1$ by (7). The [cubic lower bound on log measure](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution), with finiteness in bounded degree, gives $\ln M(\gamma_h)\gg(1+\ln d)^{-3}$. Thus $2^h\ll(1+\ln m)^3$. Since $m\gg A/\ln(\mathrm e A)$ we can take $A$ large enough that $2^h<m$. But $y_0$ has order at least $n/(2R)\ge2m$. A repetition among $y_0,\ldots,y_h$ would force $y_0^{2^j-1}=1$ for some $1\le j\le h$, which is impossible. This completes Theorem 2.

The argument does not exclude the configurations in (4). Even the constant comparison in (1) still requires a separate lower bound on $r/n$ to give a uniform positive exponential growth rate.
