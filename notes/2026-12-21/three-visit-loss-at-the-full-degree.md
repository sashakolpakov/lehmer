# Three-visit loss at the full degree

## An additive loss in the logarithm

Let $p$ be a prime of bit length $n^4$, let $x\in\mathbb F_p^\times$ have order at least $n^2$, and put

~~~math
 \begin{aligned}
     B&=2^n,\qquad D_n=\left\{\sum_{i=0}^{n-1}a_i x^i:
                           a_i\in\mathbb Z,\ |a_i|\lt B\right\},
     \\ V&=D_n\cap x^{-n}D_n\cap x^{-r}D_n .
 \end{aligned}
~~~

Write $u=h_{2n-1}$ for the smallest positive log Mahler measure among algebraic units of degree at most $2n-1$.

**Theorem.** There are absolute $C,c>0$ such that for all sufficiently large $n$ with $u$ sufficiently small and all integers $C n\le r\le n^2$,

~~~math
         \boxed{\displaystyle
             \ln|V|\le n^2\ln 2-r u-c n\min\{(r/n)^{1/4},u^{-1/3}\}.}                    \tag{1}
~~~

In particular at the quadratic separation the [loss for the maximum over all inputs](three-visits-and-a-short-list-of-doubling-times.md#the-loss-at-three-visits-before-taking-a-limit) $g_n$ satisfies

~~~math
                       g_n\ge u+\frac{c}{n u^{1/3}} .
~~~

This holds in the small-measure regime with the actual finite-degree minimum, without assuming a positive infimum over all degrees. Indeed at $r=n^2$ the minimum in (1) is $u^{-1/3}$ eventually since the [degree bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights) gives $u^{-1/3}\ll\ln n/\ln\ln n$. The estimate also yields an unconditional loss $\gg n(r/n)^{1/4}$ throughout $C n\le r\le n^2$, as shown below. Neither assertion proves a uniform positive gap.

At a single reciprocal unit of degree $d=n$ and log measure $H$, the more general estimate behind (1) is

~~~math
     \boxed{\displaystyle
      \ln|V|\le n\ln B-(r-n/2)H-\tfrac12 f_P(2n)+O(n),}               \tag{2}
~~~

where $P$ is its minimal polynomial and $f_P(w)$ is the log covolume of all its coefficient shifts of degree below $w$. We give the precise lifting and size conditions for (2) below. Its key point is that the determinant contribution from two adjacent words adds to the height contribution from the distant shift. Both contributions are paid even though the final translate of the adjacent pair is missing.

## The volume of two adjacent words

Let $P$ be the monic minimal polynomial of a nontorsion unit $\alpha$, $d=\deg P$ and $H=\ln M(P)$. In this section suppose $H$ is sufficiently small. We prove

~~~math
       \boxed{\displaystyle f_P(2d)\gg d H^{-1/3}}                   \tag{3}
~~~

without any condition on coincidences under powering. This is [the angular contribution (5) at one word length](short-trajectories-at-small-measure.md#the-angular-contribution-at-every-width). To recall the argument, put $L=\ln(1/H)$ and $N=\lceil\epsilon d H^{-4/3}L\rceil$. The [degree-uniform fourth root bound (2)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) gives

~~~math
           f_P(d+N)+d\gg \epsilon^{1/4} d H^{-1/3} L.
~~~

Since $NH\sim\epsilon d H^{-1/3} L$, choose $\epsilon$ sufficiently small and fixed to get $E_P(N):=f_P(d+N)-NH\gg d H^{-1/3}L$.

Apply the [finite-width comparison (2)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#the-finite-test) at $k=K=\lceil A d\rceil$ with its absolute constant $A$. The two inequalities there imply

~~~math
       E_P(N)+d\ll \ln(N/d)\big(E_P(k)+d\big).
~~~

The increments of $E_P$ decrease by shifting the preceding shortest monic approximation one place. Since $E_P(0)=0$, $E_P(k)\le (k/d)E_P(d)$. Now $\ln(N/d)\ll L$, proving (3).

## Reflecting the three times

Let $P$ now be reciprocal and irreducible of degree $d$, monic with unit constant coefficient. Let $T$ be multiplication by $X$ on the monomial basis of $\mathbb Z[X]/(P)$. For any nonempty finite set $J$ of integer times define

~~~math
       Q_J=\sum_{j\in J}(T^j)^{\mathsf T}T^j,\qquad
                  F(J)=\tfrac12\ln\det Q_J .
~~~

For $r>n\ge1$ we claim

~~~math
        \boxed{\displaystyle
         F(\{0,n,r\})\ge (r-n/2)H+
                                    \tfrac12 F(\{0,n\}).}            \tag{4}
~~~

Time translation preserves $F$ since $T$ is unimodular. Time reversal also preserves it. Indeed reversing the $d$ coefficients is the orthogonal involution $f(X)\mapsto X^{d-1}f(X^{-1})$ in the quotient by reciprocity. This conjugates $T$ to $T^{-1}$.

The function $F$ is submodular on pairs of sets with nonempty intersection. The gain of adding a fixed positive form $A$ to $C$ equals $\tfrac12\ln\det(I+A^{1/2}C^{-1}A^{1/2})$ and decreases when $C$ increases. Reflect the three times about $(r+n)/2$. Taking their union and intersection with the reflected list gives

~~~math
       2F(\{0,n,r\})\ge F(\{0,n,r,r+n\})+F(\{n,r\}).
~~~

For any metric $Q>0$,

~~~math
         \tfrac12\ln\frac{\det(Q+(T^j)^{\mathsf T}QT^j)}
                                  {\det Q}\ \ge\ jH
                                                 \qquad(j\ge0).     \tag{5}
~~~

In fact the ratio before the log is the product of $1+s_i^2$ over the singular values of $T^j$ in this metric. The product of the largest $k$ singular values dominates the product of the largest $k$ eigenvalue moduli by the exterior power norm. Take $k$ equal to the number of expanding eigenvalues counted with multiplicity. Use (5) with $`Q=Q_{\{0,n\}}`$, $j=r$ on the union, and with $Q=I$, $j=r-n$ on the translated intersection. This proves (4).

Finally,

~~~math
                      F(\{0,d\})= f_P(2d).                            \tag{6}
~~~

Indeed the pairs $(v,-T^dv)$ in the two blocks, putting $v$ in the **upper** block, are exactly the fitting multiples of $P$ in width $2d$. Their Gram determinant on the unit vectors of $v$ is $\det(I+(T^d)^{\mathsf T}T^d)$.

## Lattice points and the range of the estimate

Suppose each residue in a set $V$ gives three words of length $n$, with digits of magnitude less than $B$, whose values in $\mathbb Z[\alpha]$ are $v,\alpha^n v,\alpha^r v$, with distinct initial values $v$. This is the lifting assumption. We use the same letters for values and their coordinate vectors in the monomial basis. For this section $r>n$ and $B\ge2$ may be arbitrary. We allow a primitive irreducible $P$ with nonzero constant term and positive leading coefficient $a$, and assume $H\le C_1\ln(2d)$ with fixed $C_1$. If $P$ is not monic then $T$ acts on the rational power basis, and $v$ can have rational coordinates. Write $`J=\{0,n,r\}`$.

There is a $C_0$ depending only on $C_1$ such that, for

~~~math
              B_0=\exp\big((r+d)H/d+C_0\sqrt d\ln(2d)\big),
~~~

some nonzero integral $z$ has $T^j z$ integral and $`\|T^j z\|_\infty\le B_0`$ for $0\le j\le r+d$. Here is the [interpolation argument](the-same-residues-at-every-time-through-a-quadratic-length.md#a-common-set-of-integral-starting-points) with the denominator cost included.

Write $z_i$ for the roots, $R_i=\max(1,|z_i|)$ and $\Delta$ for the polynomial discriminant. We have

~~~math
     \max_i\|P(X)/(X-z_i)\|_{\rm coeff,\infty}
                        \le Q_d:=\exp(O_{C_1}(\sqrt d\ln(2d))).
~~~

Indeed in the [folded power sum proof of (4)](the-same-residues-at-every-time-through-a-quadratic-length.md#a-uniform-interpolation-estimate), the upper bound for the quadratic sum with $s=1-1/d$ becomes

~~~math
          d\ln d-\tfrac12d(d-1)\ln s+2(d-1)H-\ln|\Delta|
                       \ll_{C_1}d\ln(2d)
~~~

for $d\ge2$. The leading coefficient cancels because $\prod_{i<j}|z_i-z_j|^2=|\Delta|a^{-2(d-1)}$ and $\sum_i\ln R_i=H-\ln a$. In recovering the log modulus on the circle include $\ln a$ within $H$. The rest of the Cauchy–Schwarz proof is unchanged. The bound in degree one follows directly.

For $b=r+d$ restrict $\mathbb Z^d$ to vectors with $T^jz$ integral for every $0\le j\le b$. This costs index at most $a^b$, since at each step divisibility of the current last coordinate by $a$ suffices. In conjugate coordinates, counting each complex pair as a real plane, the unrestricted lattice has covolume $2^{-s_2}a^{1-d}\sqrt{|\Delta|}$ by the Vandermonde formula, where $s_2$ counts the pairs. Use the box of intervals and disks of radii

~~~math
             \frac{B_0 |P'(z_i)|}{2d Q_d} R_i^{-b}.
~~~

Lagrange interpolation gives coefficient bounds $B_0/2$ at every required time. The log volume of half the box divided by the restricted covolume is at least

~~~math
       d\ln B_0-bH-O_{C_1}(d^{3/2}\ln(2d)),
~~~

since $\prod_i|P'(z_i)|=a^{2-d}|\Delta|$ and $|\Delta|\ge1$. For $C_0$ sufficiently large some translate of half the box contains two distinct restricted lattice points, by averaging. Subtract to obtain $z$. By irreducibility $z,Tz,\ldots,T^{d-1}z$ are independent over $\mathbb Q$.

Assume now

~~~math
                              d B_0\le B .                            \tag{7}
~~~

For any three translated cubes of radii at most $3B$ in the sup norm, the number of $v\in\mathbb Z^d$ with $T^j v$ integral and in the prescribed cube at each $j\in J$ has log at most

~~~math
                        d\ln B-F(J)-r\ln a+O(d) .                           \tag{8}
~~~

We state log bounds for nonempty sets. The lattice $\mathcal L$ of these integrality conditions has index at least $a^r$. Indeed, if $U$ is a basis matrix, $T^rU$ is integral. The polynomial $a^r\det(YI-T^r)$ is primitive since it is the resultant of $P(X)$ and $Y-X^r$. Modulo each prime the roots of $X^r-Y$ over the rational function field in $Y$ are transcendental over the prime field. Thus the product of the nonzero polynomial $P$ at those roots is nonzero even if its leading term disappears. Now $\det(U)\det(YI-T^r)$ is integral, proving the index bound. The cell on the $d$ independent short vectors has all its images under $T^j$, $j\in J$, in the cube of radius $d B_0$. Add its centered translates to the counted points in each coset of the generated sublattice separately. After subtracting any fixed counted point, the resulting region lies in the ellipsoid $v^{\mathsf T}Q_Jv\le 147d B^2$ by (7). Its volume is at most $(CB)^d e^{-F(J)}$ by the unit ball volume bound in dimension $d$. The cell volume is the number of cosets inside $\mathcal L$ times the index of $\mathcal L$, so summing the counts leaves the factor $a^{-r}$. This proves (8) without assuming a dense lattice in the ellipsoid.

For reciprocal units with $d=n$, word values already meet the cube constraints. Thus (4), (6) and (8) prove (2), for **every** $r>n$ satisfying (7) and the lifting assumption. For example for any fixed $\eta>0$, (7) holds at large $n$ if $rH\le(1-\eta)n\ln B$ and $\sqrt n\ln n=o(\ln B)$.

## Nearby degrees

Return to $B=2^n$, $r\le n^2$. Fix any absolute $K>0$ and suppose $|d-n|\le K\ln n$. Assume $H\le C_1\ln(2d)$ and $\ln(dB_0)\le\frac14\ln B$. For a reciprocal unit and $b=|d-n|$,

~~~math
                  F(\{0,n\})\ge f_P(2d)-O(b\sqrt d\ln(2d)).           \tag{9}
~~~

Indeed the coefficient estimate just used bounds the coefficients of $P$ by $\exp(O(\sqrt d\ln(2d)))$ after multiplying back one linear factor. Both $T$ and $T^{-1}$ have operator norm at most this bound, by the companion matrix formula. All but at most one of the singular values of each are at most one, by restriction to the $d-1$ dimensional subspace of literal shifts. Passing from the pair $(v,T^n v)$ to $(v,T^d v)$ acts in the ambient space by $I\oplus T^{d-n}$. The log of its $d$-volume expansion is at most $O(b\sqrt d\ln(2d))$ by composing $b$ of these single steps. Now use (6).

For general leading coefficient and $d<n$, put $b=n-d$ and decompose each word into its first $d$ terms and the $b$ extra terms. Each extra monomial has coordinate norm at most $\exp(O((b+1)\sqrt d\ln(2d)))$ by applying $T$ to the last basis vector. Here we need only $`\|T\|`$, bounded as above also for $a>1$. The segment of its multiples by scalars of magnitude at most $B$ can be covered by at most

~~~math
                  2+2b\exp(O((b+1)\sqrt d\ln(2d)))
~~~

cubes of radius $B/b$, by subdividing the scalar interval. The entire word thus lies in one of $\exp(O(b(b+1)\sqrt d\ln(2d)))$ translated cubes of radius $2B$. This logarithmic cost, even at all three times, is $o(n)$ for fixed $K$. To handle integrality, also record at all three times the coefficients on the $b$ extra terms modulo $a^b$. This costs $O(b^2\ln a)=o(n)$ in the logarithm and determines all fractional coordinate parts, since $aT$ is integral. Subtract a fixed triple with the same records and cubes, then apply (8) to the differences. The differences still lie in translated cubes of the same radii.

For $d>n$, put $b=d-n$. All coordinates of the visited vectors are integral and bounded by $B$. However the starting vectors lie in a rational space of dimension at most $2n-d$. Indeed $X^n f_0-f_n$ is a multiple of $P$ in width $2n$, and the two disjoint blocks determine the first word. Choose $2b$ of the short independent vectors from (7) independent modulo the span of the starting vectors. To each starting vector add their independent integer multiples with coefficients in

~~~math
                     [0,\lfloor B/(d B_0)\rfloor].
~~~

All the enlarged points are distinct and their three images meet cubes of radius $2B$. Apply (8) and subtract at least $2b\ln(B/(d B_0))$ from the upper bound. This recovers more than the extra $b\ln B$ in (8), since $\ln(d B_0)\le\tfrac14\ln B$ by assumption.

Thus for nearby degrees including $d=n$, (8) gives

~~~math
                       \ln|V|\le n\ln B-rH+O_{C_1,K}(n),
~~~

because $`F(J)\ge F(\{0,r\})\ge r(H-\ln a)`$ by the singular value proof of (5). For reciprocal units we have the stronger estimate

~~~math
     \ln|V|\le n\ln B-(r-n/2)H-\tfrac12 f_P(2d)+O_K(n)               \tag{10}
~~~

by (4) and (9) when $H\le\ln2$, taking $C_1=1$.

## Uniformity over the whole three-visit list

Suppose first that $V$ has a nonzero element. The [short relation and common lift](three-visits-and-a-short-list-of-doubling-times.md#why-the-short-list-lifts) give a primitive irreducible $P$ vanishing at $x$, degree $1\le d<2n$ and $H=\ln M(P)\ge u$. In fact $X^n f_0-f_n$ for one nonzero survivor gives the short relation, and comparisons for every survivor lift since the resultant bound has logarithm $O(n^3)$, smaller than $\ln p$. As there, the order excludes cyclotomic factors, and nonunits have $H\ge\ln2$. The [dimension-sensitive packing estimate](three-visits-and-a-short-list-of-doubling-times.md#counting-the-survivors) gives

~~~math
     \ln |V|\le \min(d,2n-d)
                  \left(n\ln 2-\frac{(r-n)H}{d}\right)_++O(n\ln n).
                                                                         \tag{11}
~~~

If $0<h\le H$ and $rh\le n^2(\ln 2)/8$, its right side is at most

~~~math
       n^2\ln 2-rh-c_0 n|d-n|+hn+O(n\ln n)                           \tag{12}
~~~

with $c_0=(\ln 2)/2$. For $d\le n$ the dimension loss on the positive branch is $n(n-d)\ln2$, apart from the change from $r-n$ to $r$. For $d>n$ the saved height charge relative to $(r-n)h$ is at most $2rh(d-n)/n$. The zero branch also satisfies (12).

We make the proof independent of how small $u$ is by setting $u_0=\min(u,\eta)$ for a sufficiently small **fixed** absolute $\eta>0$. If $|d-n|>K\ln n$, use (12) with $h=u_0$ and choose $K$ a sufficiently large absolute constant. This gives

~~~math
       \ln |V|\le n^2\ln2-r u_0-c n\min\{(r/n)^{1/4},u_0^{-1/3}\}     \tag{13}
~~~

since $u_0^{-1/3}\ll\ln n$. Next, if $rH\ge K' n\ln n+r u_0$ with $K'$ a sufficiently large absolute constant, use (12) at $h=u_0+K'n\ln n/r$. The condition on $rh$ holds for large $n$. The error $hn$ is at most $u_0n+K'n\ln n/C$ by $r\ge Cn$, so this again proves (13).

It remains that $|d-n|\le K\ln n$ and $rH< K' n\ln n+r u_0$. In particular $H\le C_1\ln(2d)$ with an absolute constant independent of $C\ge2$. Also

~~~math
              \ln(dB_0)\le (1+o(1))\eta n+o(n)
~~~

by the definition of $B_0$, so the nearby-degree estimates apply. If $H\ge H_0$ for a sufficiently small fixed $H_0>0$ and $\eta\le H_0/2$, the bound $n\ln B-rH+O_{C_1,K}(n)$ proves (13) by making $C$ sufficiently large, since $r/n$ dominates $(r/n)^{1/4}$.

Finally suppose $H<H_0$. Then $P$ is monic after choice of sign, with unit constant term, and is reciprocal by [Smyth's nonreciprocal bound](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=7). Insert (3) in (10) and absorb the $O_K(n)$ error for sufficiently small $H_0$. This gives a loss from $n\ln B$ of at least

~~~math
                         rH+c_1 nH^{-1/3}.
~~~

When $H\le2u_0$, the second term pays the extra loss of (13). Otherwise keep $r u_0$ and use

~~~math
              \frac{rH}{2}+c_1 nH^{-1/3}\gg n(r/n)^{1/4}
~~~

by minimizing over positive $H$. This proves (13) in every case. One can fix $K,K',C_1$ first, then $H_0,\eta$, and finally $C$. The case $`V=\{0\}`$ satisfies (13) directly by making $\eta$ small and $C$ large.

For $u\le\eta$ we have (1). Regardless of $u$, the total loss in (13) dominates $n(r/n)^{1/4}$. Indeed when $u_0^{-1/3}<(r/n)^{1/4}$ the linear term $r u_0$ already reaches that size. This proves the unconditional assertion.
