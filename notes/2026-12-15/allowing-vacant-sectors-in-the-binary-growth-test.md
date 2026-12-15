# Allowing vacant sectors in the binary growth test

Let $P$ be a monic irreducible reciprocal noncyclotomic integer polynomial of degree $d\ge4$. Write $H=\log M(P)$ and $D_{ij}=|\alpha_i-\alpha_j|/\sqrt{|\alpha_i\alpha_j|}$ for its distinct roots. Choose either regular angular grid with vertices the roots of $X^d-\epsilon$, where $`\epsilon\in\{1,-1\}`$. Assign a set $U$ of $d-b$ unit-circle roots to distinct closed grid sectors. The $b$ unassigned roots form $E$ and may have arbitrary arguments and moduli.

Define $T$ and $W$ by

~~~math
 T=\sum_{\substack{i\lt j\\\{\alpha_i,\alpha_j\}\cap E\ne\varnothing}}\log^+\frac{1}{dD_{ij}},
 \qquad W=\frac{(3b^2+16b)\log(2d)+2T}{d},
~~~

At most $2b+\binom b2$ terms of $T$ can be positive. Then

~~~math
 \log\frac{d}{|\mathrm{disc}(P)|^{1/d}}<\log(8\pi^2)+2H+W,
 \qquad 256H>\log\frac{2^{16}}{56\pi^2}-W.                       \tag{1}
~~~

In particular $W\le1/10$ gives $M(P)^2>28/27$ and $R(P)>28/27$ for the degree-squared Gram determinant ratio. For fixed $b,C\ge0$, the degree series counting failures at $28/27$ therefore has an effective finite cutoff on the family with $D_{ij}\ge d^{-C}$ for pairs meeting $E$. The theorem allows the number of vacant sectors to vary as well. For example $b^2\log(2d)+T=o(d)$ gives the same eventual strict margin. For polynomials whose roots retain their degree under powers, divided differences give the same margin for every $d\ge100(4b^2+11b+1)^2$ with arbitrary exceptional pair distances. The four-root case below gives an explicit cutoff even when the degree falls under powers. [Cutoff by divided differences](cutting-off-degrees-without-a-root-separation-hypothesis.md)

## Filling the vacant sectors

Complete the unit-circle configuration by putting a midpoint in each vacant cell. Denote the set of midpoints by $V$ and the completed $d$ points by $Z=U\cup V$. They are distinct. For an original root $\alpha_i$, put $a_i=|\alpha_i^d-\epsilon|/\max(1,|\alpha_i|)^d$. The integral resultant with $X^d-\epsilon$ is nonzero, so $\prod_i a_i\ge e^{-dH}$. Each $a_i\le2$ and each midpoint $v$ satisfies $|v^d-\epsilon|=2$. Hence

~~~math
                     \prod_{z\in Z}|z^d-\epsilon|\ge e^{-dH}.
~~~

The regular-sector argument applied to $Z$ now gives

~~~math
       \sum_{z\ne z'\in Z}\log|z-z'|
               > d\log d-d\big(\log(8\pi^2)+2H\big).
~~~

Indeed the concavity comparison for pairs in nonadjacent cells uses only the sector assignment. On adjacent cells sharing a vertex $\omega$, the angular chord bounds $|z-\omega|$, and $|z^d-\epsilon|\le d|z-\omega|$. The displayed product gives the required bound on the adjacent distances. These two comparisons are the entire geometric proof for the completed configuration. [Regular-sector product estimate](a-degree-tail-test-from-angular-moments-and-close-conjugates.md#one-conjugate-per-sector-gives-an-unconditional-cutoff)

## Replacing the midpoints by the actual roots

For $|v|=1$ set $g_v(z)=\log\max(1/d,|v-z|)$ on the circle and put $L=\log(2d)$. This function ranges from $-\log d$ to $\log2$ and has total variation $2L$. Its circular mean $\mu$ is independent of $v$. In fact $0\le \mu\le1/(2d)$. The untruncated chord log has mean zero. For circular distance $x\in[0,1/2]$ measured in turns, its chord is at least $4x$. The increase in its mean after truncation is at most $`2\int_0^{1/(4d)}\log(1/(4dx))\,dx=1/(2d)`$.

Each cell has one representative in $Z$. The error in replacing each cell average of $g_v$ by the value at its representative is at most that cell's oscillation. Summing the oscillations bounds the total error by the variation. In particular $|\sum_{z\in Z}g_v(z)-d\mu|\le 2L$. For any two centers $v,w$ this gives

~~~math
                  \sum_{u\in U}\big(g_v(u)-g_w(u)\big)\le(4+b)L.
~~~

The two full sums have the same mean term. Removing the $b$ midpoint summands costs at most $bL$ since both values lie in an interval of length $L$.

Match the midpoints bijectively with the exceptional roots. If $v$ is matched to $\alpha_i$, put $w=\alpha_i/|\alpha_i|$. For each $u\in U$, the normalized distance $D_{iu}$ is at least its angular chord $|w-u|$. Consequently

~~~math
 \log|v-u|\le g_v(u),\qquad
 \log D_{iu}\ge g_w(u)-\log^+(1/(dD_{iu})).
~~~

The loss on all ordered pairs between the two sets is at most $2b(4+b)L$ plus twice their part of $T$. For each unordered pair of midpoints their distance is at most two and its replacement has log distance at least $-\log d-\log^+(1/(dD_{ij}))$. Both orientations of these pairs cost at most $b(b-1)L$ plus twice their part of $T$. The other pairs are identical. Finally $\sum_{i\ne j}\log D_{ij}=\log|\mathrm{disc}(P)|$ since $P$ is a unit polynomial. This proves the first part of (1), even with $3b^2+7b$ in place of $3b^2+16b$. For each exceptional root, neutral partners at $D<1/d$ must lie in an angular arc of length $4\arcsin(1/(2d))<2\pi/d$ radians. Such an arc meets at most two of the cells, proving the bound on the number of positive summands in $T$.

The dyadic discriminant inequality at $k=7$ bounds the left side of (1) below by $16\log2-\log7-254H$. Comparison gives the second inequality. The numerical margin follows from $\pi<22/7$, $e^{1/10}<10/9$ and the exact integer inequality

~~~math
            9\cdot2^{16}\cdot49\cdot27^{128}
                   >10\cdot56\cdot22^2\cdot28^{128}.
~~~

Jensen and Parseval give $R(P)\ge M(P)^2$. For an explicit cutoff in the $b,C$ family, take $K=3b^2+16b+2(2b+\binom b2)\max(C-1,0)$. Then $W\le K\log(2d)/d$. At every $d\ge100(K+1)^2$ this is below $1/10$, using $\log(2d)\le\sqrt d$ for $d\ge100$. [Dyadic discriminant inequality, equation (1)](../2026-12-11/dyadic-resultants-and-the-discriminant-of-the-original-unit.md#compare-the-full-discriminant) · [Gram-ratio lower bound](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

Keeping a general dyadic index $k$ in the same comparison gives

~~~math
 2^{k+1}H>\frac{k^2-1}{3}\log2-\log(8k\pi^2)-W.
~~~

Any fixed upper bound on $W$ therefore gives a positive uniform margin, by taking one $k$ making the right side positive throughout the family. For fixed $b$, this includes the weaker spacing condition $D_{ij}\ge e^{-Cd}$ on pairs meeting $E$, for any fixed $C$. There are at most $2b+\binom b2$ positive summands in $T$, each at most $Cd$.

The number of required vacant sectors can also be bounded from the coefficients. For $\epsilon=1$, let $C$ denote the cyclic shift on $d$ coordinates. The eigenvalues of the symmetric integer matrix $P(C)$ are the nonzero real values $P(e^{2\pi ij/d})$. If consecutive values have the same sign, the real function $e^{-id\theta/2}P(e^{i\theta})$ has opposite signs at the corresponding endpoints and supplies a unit-circle root in that open sector. Let $b$ be the number of sign changes in the cyclic list of values. Distinct roots can thus be assigned in at least $d-b$ sectors. If $P(C)$ has $q$ negative eigenvalues counted with multiplicity, then $b\le2q$. Formula (1) now tests the pairs meeting the unassigned roots.

## Four nonreal roots off the circle

Suppose $E$ consists of $\alpha,\bar\alpha,1/\alpha,1/\bar\alpha$ with $\alpha=e^{h+i\theta}$ and $h>0$. Thus $H=2h$. For every such polynomial whose unit-circle roots occupy distinct sectors of one of the two grids, we obtain

~~~math
 M(P)^2>146/145\quad\text{in every degree},\qquad
 M(P)^2>28/27\quad\text{for }d\ge9000 .
~~~

The same lower bounds hold for $R(P)$. There is no restriction on the exterior angle or the degree of the compositum of the exterior pair. This includes an explicit irreducible family that fails the fully occupied sector criterion at every positive power. [An irreducible family with separated unit-circle roots](an-irreducible-family-with-four-off-circle-roots-and-separated-neutral-arguments.md)

Put $\rho=2|\sin\theta|$. At $d\ge9000$, Voutier's Corollary 2 gives $h>1/\log^3(3d)>1/d$. Indeed $d/\log^3(3d)$ increases there and $\log(27000)<11$. Pairs involving different moduli have $D_{ij}\ge2\sinh(h/2)>1/d$. Only the two conjugate pairs at constant radius can contribute to $T$, both at normalized distance $\rho$. Thus $T=2\log^+(1/(d\rho))$. Use the proved coefficient $3b^2+7b=76$ in the geometric inequality above. If $\rho\ge1/d$, its comparison with the dyadic estimate already gives $M(P)^2>28/27$.

Suppose $\rho<1/d$ and all dyadic powers retain degree. In the determinant for the product of the $k$ power polynomials at $q=2^j$, $0\le j<k$, there are $N=kd$ columns indexed by $0\le l<N$. In each of the two conjugate pairs of the $q$ block, replace one row by its difference with the other, divided by $\rho$. Its entry at column $l$ has magnitude at most $`ql\, r^{ql}`$, where $r$ is the radius of the original pair. This follows from $|z^m-w^m|\le m|z-w|$ on the unit circle. The maximum row norm of such a difference is therefore at most $qN\sqrt{N}\max(1,r)^{q(N-1)}$. Restoring the factors and applying Hadamard multiplies the usual squared-determinant upper bound by at most

~~~math
                   \rho^{4k}\prod_{j=0}^{k-1}(2^jkd)^4 .
~~~

In the lower bound the dyadic resultants give their usual integer powers of two. Each within-block discriminant is at least $|\mathrm{disc}(P)|$ by the inclusion of full-rank orders. The geometric lower bound on this last quantity includes the factor $(d\rho)^4$, from $e^{-2T}$. Its $`k`$th power cancels the factor $(d\rho)^{4k}$ in the upper estimate. Consequently

~~~math
 2^{k+1}H>
 \frac{k^2-1}{3}\log2-\log(8k\pi^2)
 -\frac{76\log(2d)+4\log k+2(k-1)\log2}{d}.
~~~

This calculation uses the two original differences at every dyadic power. New coincidences between the *angles* of powered roots do not affect the bound. [Dyadic resultant lower bound](../2026-12-11/dyadic-resultants-and-the-discriminant-of-the-original-unit.md#compare-the-full-discriminant) · [Divided differences for arbitrary clusters](cutting-off-degrees-without-a-root-separation-hypothesis.md)

It remains to allow degree loss. Two distinct conjugates then have a root-of-unity quotient. Send its numerator to $\alpha$ by a Galois automorphism. The denominator must have the same absolute value as $\alpha$, so it is $\bar\alpha$. The order $m$ of $\alpha/\bar\alpha$ satisfies $\varphi(m)\le [\mathbb Q(\alpha,\bar\alpha):\mathbb Q]\le d^2$. The prime-power formula gives $\varphi(m)\ge\sqrt{m/2}$, hence $m\le2d^4$. Since the quotient differs from one, $\rho=|\alpha/\bar\alpha-1|\ge4/m\ge2/d^4$. Thus $2T\le12\log d$. The original dyadic inequality allows degree loss and applies with $W\le 88\log(2d)/d$. At $k=7$ this same upper bound covers the error in the degree-preserving estimate. It is below $1/10$ for $d\ge9000$, since $\log(18000)<10$ and $\log(2d)/d$ decreases. The numerical comparison following (1) yields $M(P)^2>28/27$.

For $16\le d\le9000$, Voutier's theorem gives $2H>\tfrac12(\log\log d/\log d)^3$. This expression decreases on that interval, and at its right endpoint the logarithmic ratio exceeds $6/25$, using $9.10<\log9000<9.11$ and $\log(9.10)>2.20$. Since $\tfrac12(6/25)^3>1/145$, this proves $e^{2H}>146/145$. For $4\le d<16$, Corollary 2 gives $2H>4/\log^3(45)>1/145$. Thus the weaker absolute margin already covers all the smaller degrees analytically. [Voutier's theorem and Corollary 2](https://arxiv.org/pdf/1211.3110#page=3)

## The measured binary sums in a prime cycle

Let $x\in\mathbb F_p^\times$ and fix a measured width $a\ge1$. Suppose $P$ as above divides every nonzero polynomial $\sum_{j=0}^{a-1}(e_j-f_j)X^j$ coming from a collision of two binary words at $x$. If (1) certifies $M(P)^2>28/27$, then for every $1\le n\le a$ the support satisfies

~~~math
         \left|\left\{\sum_{j=0}^{n-1} e_j x^j:e_j\in\{0,1\}\right\}\right|
                             > \exp(n/56).
~~~

Indeed, padding by zeros shows that every collision at $x$ through width $a$ is also a collision at a root of $P$. Sending an occupied residue to its binary value at that root is a surjection onto the native support. The native largest fair-bit atom is at most $\exp[-n(1-M(P)^{-2})/2]$, and its reciprocal bounds the support below. If the words have no collisions at width $a$, all $2^n$ sums are distinct for $n\le a$. Thus the test uses the collision data at the prescribed width and gives a bound directly in the cyclic group. [Native finite-width atom estimate](an-explicit-all-prime-bound-for-ordinary-binary-words.md#transfer-from-a-short-collision) · [Collision-factor surjection](a-finite-degree-cutoff-from-the-angular-discrepancy-of-a-cyclic-word-relation.md#returning-to-the-original-binary-words)
