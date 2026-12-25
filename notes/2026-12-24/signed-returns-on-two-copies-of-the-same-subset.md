# Signed returns on two copies of the same subset

## A test on long blocks in the prime cycle

Let $p$ be an odd prime of bit length $n$ and $x$ have multiplicative order at least $n$. Put

~~~math
          Y_I=\sum_{i\in I}\{0,x^i\},\qquad
          s_*=\min_{\varnothing\ne I\subseteq[0,n)}
                        |I|^{-1}\ln |Y_I| .
~~~

Define $D$ as the first length $l\ge1$ at which **two different words** with digits $0,\ldots,l^4$ have equal sums on $1,x,\ldots,x^{l-1}$. The length exists by $l=n$. The alphabet varies with the tested length. Set $m=\lfloor 3D/4\rfloor$.

**Theorem.** Fix $K\ge1$ and $\epsilon>0$. Suppose for some integer $1\le q\le KD$ with $q+m\le n$, at least $\exp(\epsilon m)$ different subsets $A\subseteq[0,m)$ admit signs such that

~~~math
           \sum_{i\in A}(\sigma_i x^i+\tau_i x^{q+i})=0\bmod p,
                   \qquad \sigma_i,\tau_i\in\{-1,1\}.               \tag{1}
~~~

The two sign choices can depend on the whole subset. Then there exists $`c_{K,\epsilon}>0`$ such that

~~~math
                 \boxed{|Y_I|\ge e^{c_{K,\epsilon}|I|}}
                  \qquad(\varnothing\ne I\subseteq[0,n)).           \tag{2}
~~~

The conclusion still holds if the right side in (1) is a common arbitrary target, and if each subset may add $`2\sum_{j\in J}c_j(A)x^j`$ on the left for any fixed $J\subseteq[0,n)$ of size at most $Km$ and arbitrary $`c_j(A)\in\{-1,0,1\}`$. The blocks can overlap. What matters is that a subset and its translate have the same indicator before assigning signs.

The earlier [grid test](a-grid-of-binary-positions-with-arbitrary-even-corrections.md#a-positive-exponent-from-one-compressed-set) required blocks shorter than its scale by a fourth power of a logarithm. In (1) each block occupies three quarters of the new scale. The extra freedom comes from allowing a common factor of large degree in the polynomial over the residue field.

## The general finite estimate

For integers $k\ge2$, $q\ge b\ge1$ set

~~~math
    J_0=\ln(2bk),\qquad
    \psi(k)=\frac{(\ln\ln(3k))^3}{k\ln^4(3k)} .
~~~

Take any prime $\ell$ and a nonzero $`g\in\mathbb F_\ell[T,U]`$ with $`\deg_T g<b,\ \deg_U g<k`$. For an absolute $\gamma>0$ require

~~~math
                    b J_0^2\le\gamma D\psi(k).                       \tag{3}
~~~

Consider a family of integer polynomials $R$ of degree less than $n$ with the same reading at $x$. Assume their supports lie in a fixed set of at most $Km$ positions, and $`\|R\|_2\le K\sqrt m`$ in coefficient norm. Suppose their reductions modulo $\ell$ are of the form

~~~math
             \bar R=V(T)+T^v g(T,T^q) W_R(T),\qquad
                         \deg W_R\lt m,                                \tag{4}
~~~

with common $V,v$, $v\ge0$ and all $`W_R`$ pairwise distinct. Allow $`W_R=0`$. If at least $\exp(\epsilon m)$ different polynomials belong to this one fiber, then

~~~math
              \boxed{\displaystyle
             s_*\gg_{K,\epsilon}\min(1,D\psi(k)/q).}                \tag{5}
~~~

Thus for $k$ fixed and $q\le KD$ there is a positive exponent. For $k$ growing and $kq\le KD$ the exponent is at least a constant times $(\ln\ln(3k))^3/\ln^4(3k)$. One can instead use the [prime-dependent estimate (1)](integral-bases-on-a-growing-grid-of-intervals.md#a-bound-uniform-in-the-number-of-blocks), replacing $\psi(k)$ in (3) and (5) by $\eta$ there, and $`J_0^2`$ in (3) by $`A J_0`$ with $`A=1+J_0/\ln\ell`$.

## Why the length can be proportional to the degree

Suppose $`s_*\to0`$. Use the [common lift and the minimizing lattice](a-grid-of-binary-positions-with-arbitrary-even-corrections.md#the-scale-from-the-larger-alphabet) for a mask attaining $`s_*`$. This gives a nontorsion algebraic unit $\beta$ reducing to $x$, of degree $d\le n/20$ and log Mahler measure $`H\le 2s_*`$ eventually. Indeed the error in the [lift (1)–(2)](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement) is $O(t e^{-2t})$ for $`t\gg \ln(1/s_*)/s_*`$. The lattice $M$ minimizing $`\ln\det M+t(n-\mathop{\mathrm{rank}}M)`$ inside the integer kernel at $x$ consists of equations at $\beta$. In the orthogonal projection off its span, every nonzero projected kernel point has norm at least $e^t$.

We have $d\to\infty$ since in bounded degree there are only finitely many monic integral polynomials of bounded measure, and a nontorsion unit has positive log measure. Also $D\to\infty$. Otherwise a collision of bounded degree and bounded coefficients would have difference of norm less than $e^t$, hence lie in the real span of $M$. It would vanish at $\beta$, contradicting $d\to\infty$.

For any fixed $\lambda>5/4$, take $l=\lceil\lambda d\rceil$. The readings of the digit words through $l^4$ at $\beta$ have modulus at each embedding $\sigma$ at most $`l^5\max(1,|\sigma\beta|)^l`$. Boxes of side $1/4$ in the real and complex coordinates separate different readings by the norm of their difference. The number of boxes needed is at most $(C l^5)^d e^{lH}$. Its log is at most $`5d\ln l+O_\lambda(d)`$, whereas the log number of words is at least $4l\ln l$. A collision follows and descends to $x$. Therefore

~~~math
             D\le(5/4+o(1))d,\qquad
             m\le(15/16+o(1))d .                                   \tag{6}
~~~

## Two readings in the lift suffice

To prove (5), assume along a sequence that $`s_*/\min(1,D\psi(k)/q)\to0`$. In particular $`s_*\to0`$. In the family of (4) there are two distinct polynomials $`R_1,R_2`$ with the same reading at $\beta$. Indeed, subtracting one fixed word, the differences are supported on at most $Km$ positions and have norm at most $2K\sqrt m$. In the projection off the span of $M$ the [Gaussian lattice count](../2026-12-19/the-exact-stride-cutoff-for-one-affine-intersection-at-full-width.md#counting-the-exceptions-to-exact-lifting) bounds the log number of different projections by

~~~math
               16\pi\mathrm e\, K^2 m t e^{-2t}
                      -Km\ln(1-e^{-2t})=o(m).
~~~

To apply the count, intersect the projected kernel with the projection of the common coordinate space. Its rank is at most $Km$, and every rank $r$ sublattice has determinant at least $e^{tr}$ by optimality of $M$. Equal projections give equal readings at $\beta$.

Write $P$ for the monic minimal polynomial of $\beta$. Then $`P\mid R_1-R_2`$ in $\mathbb Z[T]$, so

~~~math
               \bar P\ \mid\ T^v g(T,T^q)(W_{R_1}-W_{R_2}) .
~~~

The last factor is nonzero with degree less than $m$, and $\bar P(0)\ne0$. Hence $\deg\gcd(\bar P,g(T,T^q))\ge d-m\ge d/32$ eventually by (6). Choose $\gamma$ in (3) sufficiently small for the [growing grid theorem](integral-bases-on-a-growing-grid-of-intervals.md#a-bound-uniform-in-the-number-of-blocks) at fraction $1/32$, using $D\le2d$. That theorem gives $qH/d\gg\psi(k)$, contrary to $`H\le2s_*`$ and $`qs_*/d=o(\psi(k))`$. The prime-dependent version follows by the same reasoning.

Finally (1) is (4) with $\ell=2$, $g=1+U$, $k=2$, $b=1$ and $`W_R=\sum_{i\in A}T^i`$. The degree bound on $R$ follows from the two blocks and the correction positions. The coefficient norm is at most $(2+2\sqrt K)\sqrt m$ by the triangle inequality, and the joint support has size at most $(2+K)m$. Distinct subsets give distinct $`W_R`$ even for overlapping blocks. If (2) failed on a sequence then $D\to\infty$, so (3) would eventually hold and (5) would contradict failure. This proves (2).

## A test using just one polynomial at the prime

Keep (3) and the definitions of $m,k,b,q$. Fix $B\ge1$. Suppose a nonzero integer polynomial $R$ vanishes at $x$ modulo $p$, has $\deg R\le n-m$ and satisfies

~~~math
     \bar R=T^v g(T,T^q) W(T)\ne0,\qquad
               \deg W\lt m .
~~~

Take the $m$ coefficient rows of $R,TR,\ldots,T^{m-1}R$ padded to length $n$, with Gram matrix $`G_R`$. Then

~~~math
             \boxed{(\det G_R)^{1/(2m)}\le B
             \quad\Longrightarrow\quad
             s_*\gg_B\min(1,D\psi(k)/q).}                            \tag{7}
~~~

There is no coefficient bound or restriction on the number of terms. To prove it, take the same putative sequence violating the lower bound. If $R(\beta)\ne0$, the $m$ rows remain independent over the rationals after projection off the real span of $M$. Indeed any lost rational combination would imply $R(\beta)A(\beta)=0$ with $0\ne A\in\mathbb Q[T]$ of degree less than $`m<d`$. Real and rational rank agree because projection off a rational space has a rational matrix.

All the rows are in the prime kernel. The covolume of their projected lattice is at least $e^{tm}$ by optimality of $M$, while orthogonal projection cannot increase $m$-volume. This contradicts the given bound as $t\to\infty$. Hence $P\mid R$, and the gcd argument applies directly.

The proof of (2) controls returns on two copies with tied supports. Arbitrary long lists of positions need not be arranged into these pairs. A general proof would still have to handle inputs on which none of the return or determinant hypotheses is met.
