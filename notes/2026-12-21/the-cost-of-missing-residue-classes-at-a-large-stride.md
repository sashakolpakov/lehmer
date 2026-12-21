# The cost of missing residue classes at a large stride

## A strict gain from an omitted fraction

Let $\alpha$ be a nontorsion algebraic unit, $H=\ln M(\alpha)$, $L=\ln(1/H)$, and suppose $\alpha^q$ has the same degree as $\alpha$ for an integer $q\ge2$. Put

~~~math
             s=qH,\qquad K=1+s/L .
~~~

For a finite set $I$ of integer positions let $\Lambda_I$ be the integer relations among the powers $\alpha^i$ on $I$. Use Euclidean covolumes in the span. Every rank-$`r`$ sublattice has log covolume at least $rH$ by ordering a lattice basis in echelon form and applying Jensen and Parseval at each leading position.

**Theorem.** Suppose $H$ is sufficiently small and $q\le L H^{-3/2}$. If $I$ occupies at most $(1-\delta)q$ residue classes modulo $q$, $0<\delta<1$, then for every nonzero sublattice $M\subseteq\Lambda_I$,

~~~math
 \boxed{\displaystyle
     \frac{\ln\det M}{\mathop{\mathrm{rank}} M}
             \ge H\left(1+\min\left\{\delta/2,\frac{c}{K^2}\right\}\right)
       }                                                              \tag{1}
~~~

with an absolute $c>0$. In particular there is a fixed fractional gain for **every** fixed omitted fraction at strides $q\le A L/H$ for any fixed $A$. This applies to composite strides and makes no assumption on the sizes or arrangement of the occupied classes. Below we can take $c=10^{-12}$.

For example, the [scalar Fourier bound (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) with auxiliary integer $\lfloor1/H\rfloor$ implies

~~~math
     -\ln\max_y\Pr\left(\sum_{i\in I} B_i\alpha^i=y\right)
        \ge H|I|\left(1+\min\left\{\delta/2,c/K^2\right\}
                                      -O((\ln L)/L)\right)            \tag{2}
~~~

for independent fair bits. Indeed the lattice cost at the right side of (1) per position uses the zero lattice. For large $L$, this threshold is below $\sqrt H$, and the absolute Fourier factor for a bit at phase $y$ is at most $\exp(-(1-\cos y)/4)$. The error in (2) can exceed the gain at the largest strides. The estimate transfers to a prime at which the binary equalities on $I$ lift.

We prove (1) by combining several translated copies of a lattice and keeping all but one of their scalar equations. We then enlarge an arbitrary pattern by translations. If the missing set shrinks too abruptly, we obtain a smaller modulus where the [bound for arbitrary rows (1)](a-logarithmic-threshold-for-arbitrary-residue-classes.md#keeping-the-entropy-of-the-whole-word) suffices.

## A lattice using nearly all residue classes

Set $`v=H(1+\min\{\delta/2,c/K^2\})`$ and $\beta=\alpha^q$, so $\ln M(\beta)=s$. Write a position as $a+qj$ with $0\le a<q$, referring to $a$ as its row and $j$ as its time. On any finite set $E$, use a greatest-rank minimizing lattice for

~~~math
         C_v(E)=\min_{N\subseteq\Lambda_E}
                   \big(\ln\det N+v(|E|-\mathop{\mathrm{rank}}N)\big),
                     \qquad \det 0=1 .
~~~

Suppose a lattice violates (1). The minimizing lattice on its set is nonzero. Restrict that minimizer to its active positions. It still minimizes with greatest rank there, since any competitor can be extended by zeros. Let $B$ be the set of rows it uses. Let $D$ be **any union of translates** of $B$ modulo $q$, and $b=|D|$. On the rectangle with rows $D$ and times $0\le j<J$, denote the greatest-rank minimizing lattice by $M_J$. By [nesting under isometric inclusion](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), $M_J$ contains every fitting translation of the original minimizer to these rows. All but $O(1)$ sites of the rectangle are active, meaning used by some vector of the lattice. Here and until we take the limit in $J$, constants can depend on all fixed data. Every log determinant is bounded by $v$ times the rank for these minimizers.

Represent each relation by its polynomial in $T$ on each row, with $T$ acting as the shift by $q$ sites. As in the [fixed-cost shift argument](a-logarithmic-threshold-for-arbitrary-residue-classes.md#shifting-at-fixed-cost), the spans over $\mathbb Q(T)$ stabilize at a space $W$ of dimension $b-k$ and

~~~math
        \mathop{\mathrm{rank}} M_J=(b-k)J-O(1).
~~~

Indeed a fixed basis of polynomial lists and all fitting shifts give the lower bound, while projection to $b-k$ independent coordinates gives the upper bound. The [active coordinate bound (2)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#the-deterministic-side) yields

~~~math
          k\ln(1/(2v))\le 2bv,\qquad k\le4K.                          \tag{3}
~~~

For any active position the squared projection of its coordinate vector off the lattice span is at most $2v$. If $bv<s$, then $k\ge1$. Indeed full polynomial rank would leave a kernel of rank $J-O(1)$ on projection away from one designated row onto all other rows. That kernel consists of scalar relations at $\beta$, costing at least $Js-O(1)$ by the echelon bound. The projected image is integral, so its covolume is at least one, and projection contracts the orthogonal quotient. This contradicts $\ln\det M_J\le bvJ$.

We will rule out the simultaneous conditions

~~~math
                  bv\lt s,\qquad (q-b)/q\le 1/(500 K).                  \tag{4}
~~~

## Distinct leading coordinates after translation

Write $W$ as the common kernel of $k$ independent row functionals on the $b$ coordinates over $\mathbb Q(T)$. For a nonzero functional $u$, call the unique minimizing coordinate of

~~~math
                \mathop{\mathrm{ord}}_0(u_a)-a/q\qquad(a\in D)
~~~

its leading coordinate, using order $+\infty$ at zero. The fractional parts distinguish the coordinates. Choose a basis with distinct leading coordinates by taking one functional, then recursing on the subspace vanishing at its leading coordinate. Write $P\subseteq D$ for the resulting $k$ coordinates.

Translate the positions by $h$ with $0\le h<q$. For row $a$ let $a'=a+h-qe$ with $0\le a'<q$ and $`e\in\{0,1\}`$. The relation polynomial moves to row $a'$ and is multiplied by $T^e$. Thus the translated functional uses $T^{-e}u_a$ there. Its value in the minimum above decreases by exactly $h/q$ at every coordinate. The leading coordinates become $P+h$.

Choose $l=\lceil 8K/k\rceil$. Then $l\ge2$ and $lk\le12K$. Under (4) there are $l$ shifts $h_i$ with the $P+h_i$ pairwise disjoint and all contained in every $D+h_j$. Indeed each earlier shift forbids at most $k^2+2k(q-b)$ new shifts, and

~~~math
       (l-1)(k^2+2k(q-b))/q
                   \le 48K^2/q+24/500 .
~~~

Here $K^2/q\le 2/q+2qH^2/L^2$. We may first exclude $q\le1000$ by the arbitrary-row bound on $B$, since $s\to0$ and $q/|B|\ge1/(1-\delta)$, using scalar Jensen for one row. For $q>1000$ the displayed quantity is less than one for small $H$.

Put $`P_*=\bigcup_i(P+h_i)`$. On restriction to $`P_*`$ the $lk$ translated functionals are independent. Indeed each keeps its distinct leading coordinate, and scaling a functional adds an integer to all its finite weights. In any nontrivial linear combination the least weight among the scaled functionals is unique, so its coefficient cannot cancel.

## Keeping all but one of the scalar equations

Use $l$ copies of $M_J$, translating copy $i$ by $h_i$ as above. For every $`a\in P_*`$ and $1\le j\le J-1$, replace the $l$ coordinates at $a+qj$ by the $l-1$ differences with the last copy. These coordinates are present in every translated rectangle. Leave all other coordinates alone. The kernel consists of vectors supported on these groups and identical across the copies there. Thus on the product of the lattice spans the map is injective. In fact the common list of polynomials would be annihilated by every translated functional on $`P_*`$. The independence just proved gives injectivity over the rationals, hence also over the reals by rationality of the map and spans.

There are $g=lk(J-1)$ groups. Projection orthogonal to the normalized diagonal in each group has volume ratio on the product of the spans at most $(2v)^{(g-O(1))/2}$. To see this let $U$ have those diagonal vectors as orthonormal columns and $V$ have orthonormal columns spanning the product. The squared volume ratio is

~~~math
     \det(I-V^*UU^*V)=\det(I-U^*VV^*U).
~~~

All but $O(1)$ diagonal entries on the right are at most $2v$, by the active coordinate estimate in each copy and orthogonality of the copies. The remaining entries are at most one. Apply Hadamard's inequality. On each diagonal complement the difference map has singular values $\sqrt l$ once and one in the remaining dimensions. Thus for the image lattice $N_J$,

~~~math
       \ln\det N_J\le l bvJ+\tfrac12 lkJ\ln(2lv)+O(1).              \tag{5}
~~~

There are $lbJ-g=l(b-k)J+O(1)$ output coordinates and the rank is $l(b-k)J-O(1)$. The image satisfies $l-1$ scalar equations obtained by subtracting the last translated reading from each other translated reading. At a single chosen $`a\in P_*`$ keep only the $l-1$ output rows at times $1,\ldots,J-1$. The sublattice supported on these positions has rank at least $(l-1)J-O(1)$. On it each scalar equation is a separate relation at $\beta$ with a nonzero common multiplier. Its log covolume is at least $s$ times its rank. Indeed project onto the first row, then repeat on the kernel, applying scalar Jensen to each projection. By projecting $N_J$ onto the omitted coordinates, whose image is integral, we obtain

~~~math
              \ln\det N_J\ge(l-1)sJ-O(1).
~~~

Finally $l\le12K\le12(1+H^{-1/2})$, so $\ln(1/(2lv))\ge L/3$ for sufficiently small $H$. In particular $(lk/2)\ln(1/(2lv))\ge 4KL/3>s$. This contradicts (5) under (4) as $J\to\infty$.

## Enlarging the pattern by translations

Write $\epsilon=1/(500K)$ and $\eta=\epsilon^2/100$. If $B$ already misses at most $\epsilon q$ rows we have (4) since $|B|\le(1-\delta)q$. Otherwise we seek a union $D$ of translates of $B$ with missing fraction between $\eta$ and $\epsilon$. This too gives (4), since $c/K^2<\eta$.

Start with $D=B$. While the density of $D$ is below $1/4$, add any translate of $B$ contributing a new point. The first crossing is still below $1/2$. Now as long as the missing fraction $z$ is above $\epsilon$ let $C$ be the complement of $D$ and write

~~~math
            f(a)=|C\cap(C+a)|/q,\qquad \mathbb E_a f(a)=z^2 .
~~~

If some value lies in $[\eta,z-\eta]$, replace $D$ by $D\cup(D+a)$. The missing fraction falls by at least $\eta$ and remains at least $\eta$. Thus it remains to rule out the case where all values are below $\eta$ or above $z-\eta$, for $\epsilon<z\le3/4$.

In this case $`P_0=\{a:f(a)>z-\eta\}`$ is a subgroup. The triangle inequality for symmetric differences gives $f(a+b)\ge f(a)+f(b)-z$, and $z>3\eta$ forces closure. Its index $d$ is greater than one, since $z^2<z-\eta$. The upper bound on the mean $z^2\le z/d+\eta$ gives $d\le2/z$. Some coset of $P_0$ has fraction at least $1-\eta/z$ lying in $C$. Indeed if its coset densities are $c_i$, the average of $f$ on the subgroup is $d^{-1}\sum_i c_i^2>z-\eta$ and $\sum_i c_i=dz$.

This is a residue class modulo $d$. In $M_J$ impose zeros on the at most $\eta qJ/(zd)$ coordinates of that class. Call the resulting lattice $M'_J$. Its log covolume is at most $\ln\det M_J$ by integrality of the coordinate image. Its rank is at least the old rank minus the number of coordinates removed. By (3), $b\ge q/4$ and $k/b=o(1)$ uniformly as $H\to0$. Thus

~~~math
   \limsup_{J\to\infty}\frac{\ln\det M'_J}{\mathop{\mathrm{rank}} M'_J}
               \le \frac{v}{1-8\eta/(zd)}
                < \frac{dH}{d-1}.
~~~

The strict inequality follows from $8\eta/z<1/4$ and $dc/K^2<1/4$. But $d\mid q$ ensures $\alpha^d$ preserves degree, and $dH\le 1000KH=o(1)$. At most $d-1$ residue classes are used. The arbitrary-row bound at stride $d$ gives the opposite inequality for each $J$, again using scalar Jensen for one row. This contradiction finishes (1).
