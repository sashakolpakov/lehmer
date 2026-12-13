# The plastic cubic annulus at two explicit 8192-bit primes

Take either the 8192-bit MODP group 18 prime in RFC 3526 or the ffdhe8192 prime in RFC 7919. For **every** root $x$ of $P(X)=X^3-X-1$ at that prime, put $n=8191$, $b=e^{-\sqrt n}$ and
```math
 E(h)=\sum_{i=0}^{n-1}\sin^2(\pi h x^i/p),\qquad A=\{h:b/2\lt E(h)\le b\}.
```
The actual finite group satisfies
```math
       |A|>e^{42.48}p^{9/16},\qquad
       |\{h\in A:(1+x)h\in A\}|>0.21926\,|A|,\qquad |S_n(x)|>2^{3324},    \tag{1}
```
where $S_n(x)$ is the ordinary binary subset-sum set. Both primes are safe, so every cubic root has order at least $(p-1)/2$ since neither $1$ nor $-1$ is a root. Computing $\gcd(P,X^p-X)$ over the two prime fields gives degrees three and one, respectively. At ffdhe8192 the unique root has order exactly $(p-1)/2$. The verifier reconstructs the primes from their published formulas. Their safe-prime status is taken from the standards. [RFC 3526, section 7](https://www.rfc-editor.org/rfc/rfc3526.html#section-7) · [RFC 6989, section 2.1](https://www.rfc-editor.org/rfc/rfc6989.html#section-2.1) · [RFC 7919, Appendix A.5](https://www.rfc-editor.org/rfc/rfc7919.html#appendix-A.5) · [Finite-prime verifier](verify_rfc8192_plastic_annulus.py)

## The finite Gram form and the mesh

Let $v$ be the plastic number, the real root of $P$. In the power basis write $v_i$ for the coordinate column of $v^i$. Let $U$ satisfy $v_{i+1}=U^{\mathsf T}v_i$, and put $G=\sum_{i<n}v_iv_i^{\mathsf T}$, $W=\sqrt{\det G}$, $r=\sqrt b/\pi$. The phase lattice is $\Lambda=\mathbb Z^3+\mathbb Z(1,x,x^2)^{\mathsf T}/p$ with integer lifts of $x,x^2$. In coordinates $z=G^{1/2}\gamma/r$ the lattice has covolume $\Delta=W/(pr^3)$. The normalized linear map for the second reading is $S=G^{1/2}(I+U)G^{-1/2}$. Exact integer determinant signs for the pencil $(I+U)^{\mathsf T}G(I+U)-tG$ locate its three roots in
```math
 (0.29665195,0.29665196),\quad (0.62375242,0.62375243),\quad
 (5.40431358,5.40431359).
```
These are the squared singular values of $S$, so $`\|S\|<3`$ and the normalized single shift has norm less than four. The verifier obtains the Gram form by iterating $G_{j+1}=U^{\mathsf T}G_jU+v_0v_0^{\mathsf T}$ from $G_0=0$. Minkowski gives a nonzero lattice vector of normalized length at most $2\Delta^{1/3}$. Its first three iterates at times $0,1,2$ span by rationality and irreducibility of $P$. Rounding in their parallelepiped bounds the covering radius by $(1+4+16)\Delta^{1/3}<e^{-1075}$, using $p\ge2^{8191}$ and the exact determinant.

## Keeping the two finite energy tests inside the angular integral

If $E(h)\le b$, its phases in turns, centered in $[-1/2,1/2]$, have magnitude at most $\sqrt b/2$. Each reading under the cubic recurrence is an integer of magnitude at most $3\sqrt b/2<1$, hence vanishes. The first three phases give the unique lift into the small ball. For a normalized vector of length $l\le2$, the sine estimate gives $bl^2(1-2b)\le E\le bl^2$. Conversely every $E\le b$ gives $l\le1+2b$ by the same Taylor estimate on the centered phases. In the region used below $2r<1/2$, so distinct lattice points yield distinct frequencies.

Set $c=1/\sqrt2$ and $\eta=10^{-6}$. Every Voronoi cell centered at a point of $A$ lies inside the enlarged radial range $[c-\eta,1+\eta]$. Every point of the eroded annulus $[c+\eta,1-\eta]$ rounds into $A$. If its image under $S$ also lies in that eroded annulus, its rounded frequency passes both tests: the rounding changes each of the two norms by at most three times the mesh. The verifier checks the strict Taylor margin at the inner boundary. With $\omega_3=4\pi/3$, these comparisons give in particular
```math
 \frac{|A|}{p^{9/16}}
       \ge \omega_3\big((1-\eta)^3-(c+\eta)^3\big)\frac{p^{7/16}r^3}{W}
       > e^{42.48}.
```
To lower-bound retention, divide the eroded intersection volume by the enlarged annulus volume. For a uniform unit vector $e$, write $`a_e=\|Se\|^{-3}`$. The resulting ratio is
```math
 \frac{\mathbb E_e\big[(1-\eta)^3\min(1,a_e)
                          -(c+\eta)^3\max(1,a_e)\big]_+}
                   {(1+\eta)^3-(c-\eta)^3},
```
where the positive part is taken before averaging. In the right singular axes the absolute axial coordinate is uniform on $[0,1]$ and the azimuth folds uniformly to $[0,\pi/2]$. Interval arithmetic with the finite pencil bounds over 256 axial bins and 16 azimuth bins certifies a lower bound greater than $0.21926$. This proves the finite retention assertion using the actual sine energy. [General annulus test and its continuum calculation](how-often-a-frequency-and-the-sum-of-two-of-its-rotates-share-an-annulus.md#a-family-passing-the-one-in-five-test)

Finally, a nonzero native binary difference has norm at most $n^3 v^{n-1}<p$, so the ordinary binary partition at either reduction equals its partition at $v$. On the real line the subset sums through every width have maximum consecutive gap at most one. Adding the next site superposes two translated copies whose potential intervening gap is at most $v^j-\sum_{i<j}v^i\le1$ since $1<v<2$. Their total span at width $n$ is $(v^n-1)/(v-1)$, giving the last inequality of (1).

## Recovering the degree and polynomial from the finite annulus

For all four reductions above, the mean $\bar e=|A|^{-1}\sum_{h\in A}E(h)/b$ lies within $7\cdot10^{-35}$ of
```math
 g(3)=0.7640754482034081470401447477894027\ldots,\qquad
 g(d)=\frac{d}{d+2}\frac{1-c^{d+2}}{1-c^d},\quad c=2^{-1/2}.
```
Here $g(d)$ is the mean squared radius of the Euclidean annulus $`c<\|z\|\le1`$ in dimension $d$. It strictly increases with $d$, since increasing the dimension tilts the radius density by a strictly increasing power of the radius. The verified interval for $\bar e$ lies strictly between $(g(2)+g(3))/2$ and $(g(3)+g(4))/2$ and selects dimension three. At the three lags $j=1,2,3$ form the finite-group statistic
```math
 L_j=\frac{3\sum_{h\in A}\big(E((1+x^j)h)-E((1-x^j)h)\big)}
              {4\sum_{h\in A}E(h)}.
```
The bounds $|L_1|<9\cdot10^{-34}$, $|L_2-2|<5\cdot10^{-33}$ and $|L_3-3|<3.1\cdot10^{-31}$ give the Newton sums $0,2,3$ by rounding. Newton's identities then give $X^3-X-1$. The verifier proves enclosures for the actual sums by the mesh estimate. [Finite trace and degree verifier](verify_rfc8192_plastic_traces.py)

Here are the error bounds implemented in that calculation. Take $\eta=10^{-36}$ and write $V=1-c^3$, $W_2=3(1-c^5)/5$. Volumes and integrals are in units of the volume of the unit ball. The union $\mathcal U$ of cells with centers passing the finite energy test has volume at most two. Its symmetric difference with the round annulus has volume at most
```math
 K=(1+\eta)^3-(1-\eta)^3+(c+\eta)^3-(c-\eta)^3.
```
Indeed the same eroded and enlarged radial brackets above hold at this smaller $\eta$, since $2b+\delta<\eta$ for mesh $\delta<e^{-1075}$ and $(c+\eta/2)^2(1-2b)>1/2$. The true normalized shell volume thus differs from $V$ by at most $K$.

For $z$ a cell center and $w$ in the cell, both lengths are at most $R=2$. The true finite observable $E(h)/b$ differs from $`\|w\|^2`$ by at most $bR^4/3+2R\delta$. This follows by applying $|\sin^2 a-a^2|\le a^4/3$ in each phase, bounding the sum of fourth powers by the squared sum of squares. Thus the integral of this observable over the cells differs from $W_2$ by at most $e_0=KR^2+2(bR^4/3+2R\delta)$. The difference of the two normalized means is at most $(e_0+g(3)K)/(V-K)$.

For $D=T^j$, $T=G^{1/2}UG^{-1/2}$, use $`a_j=4^j\ge\|D\|`$. At each center $z$ the images $(I\pm D)z$ represent the required finite residues modulo the phase lattice periods. Their energies are obtained by applying the same sine formula directly. The polarized sum divided by $4b$ differs from $\langle w,Dw\rangle$ by at most $b[R(1+a_j)]^4/6+2Ra_j\delta$. Its cell integral hence differs from the round-shell integral by at most
```math
 e_j=KR^2a_j+2\big(b[R(1+a_j)]^4/6+2Ra_j\delta\big).
```
Rotational symmetry gives the round-shell integral $`W_2\mathop{\mathrm{tr}}(U^j)/3`$. The final statistic has error at most $`(3e_j+|\mathop{\mathrm{tr}}(U^j)|e_0)/(W_2-e_0)`$, giving the three enclosures above with the exact same Gram form at both primes.
