# The measure window for a first extra equality after five degree squares

Let $f$ be the minimal polynomial of a nontorsion algebraic unit $\alpha$ of degree $d$, let $H=\ln M(\alpha)$, and write $h_5=(\ln2)/5$. An extra equality modulo $2^d$ is a pair of binary words with distinct sums in $\mathbb Z[\alpha]$ and the same sum in $\mathbb Z[\alpha]/2^d\mathbb Z[\alpha]$. If no such pair occurs on the first $5d^2$ powers, then
```math
 M(\alpha)<1.148700 .
```
Moreover, a failure with $H\ge h_5$ requires $d>128000$. The natural measure $2^{1/5}$ is $1.1486983549\ldots$. A separate condition on the expanding conjugates below excludes failures at and above this measure in arbitrary degree. The bounds are necessary conditions for failure. The existence of an extra equality for every source at this width remains open. [Definition and degree-square problem](the-first-extra-binary-equality-modulo-an-integer.md)

## An estimate with an exponentially small loss

Write $A_m$ for the set of binary sums in the order on the first $m$ powers, and $\vartheta(z)=\sum_{k\in\mathbb Z}e^{-zk^2}$. For every positive integer $r$ the reflected Gaussian estimate for the collision probability gives
```math
 \ln |A_m|\ \ge\ \frac mr\ln\!\frac{\vartheta(1/r)}{\vartheta(e^{2rH}/r)}
                  +\min(d,m/r)\ln\vartheta(e^{2rH}/r).                \tag{1}
```
Indeed the reciprocal of the collision probability bounds the support size below by Cauchy–Schwarz. In the reflected estimate the sum of the ranks of the $r$ time classes, divided by $r$, is exactly $\min(d,m/r)$ on a full prefix. Its right side increases with $H$, since the coefficient of $\ln\vartheta(e^{2rH}/r)$ is nonpositive. [Finite collision bound, including the progression ranks](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

At any test value $h$ for $H$, use Poisson summation to write the first term as $m(h-E_r(h))$, where
```math
 E_r(h)=\frac1r\ln\frac{\vartheta(Y)}{\vartheta(\pi^2r)},\qquad
 Y=\pi^2 r e^{-2rh},\qquad
 0\le E_r(h)\le\frac{2e^{-Y}}{r(1-e^{-3Y})}.
```
For $r=4$ and $e^h\le 11487/10000$, $Y>13.02$, hence $E_4(h)<1109/10^9$. Also $\ln\vartheta(e^{8h}/4)\ge\tfrac12\ln(4\pi e^{-8h})>0.710$. To verify the exponential bound by rationals, put $L=\sum_{j=0}^{25}(651/50)^j/j!$ and use $1/(2L(1-L^{-3}))<1109/10^9$. The inequalities $\pi>3.14159$ and $e^{1.42}<4.14$ suffice for the other comparisons.

At $h=\ln(11487/10000)$ we have $h-h_5>1109/10^9$. This follows from $(11487/10000)^5>2/(1-5\cdot1109/10^9)$. Equation (1) therefore gives $|A_{5d^2}|>2^{d^2}$ for all $H$ at least this large. At $h=h_5$, retaining the rank term gives the same conclusion for $d\le128000$, since $5\cdot128000\cdot1109/10^9<0.710$. In either case two distinct sums must agree modulo $2^d$.

The same estimate applies when the proposed multiplier $C$ of $d^2$ varies. Put $h_C=(\ln2)/C$ and fix $\gamma<\pi^2/(2\mathrm e\ln2)$. For all sufficiently large positive integers $C$, every source with $H\ge h_C$ and $d\le e^{\gamma C}$ has an extra equality on the first $Cd^2$ powers. In fact the nearest integer $r$ to $1/(2h_C)$ has $Y/C\to\pi^2/(2\mathrm e\ln2)$ at $h=h_C$. For any fixed $\gamma'$ between $\gamma$ and this limit we have $E_r(h_C)=O(e^{-\gamma' C}/C)$, and $\ln\vartheta(e^{2rh_C}/r)\ge\tfrac12\ln(\pi r e^{-2rh_C})\sim\tfrac12\ln C$. Thus the positive rank term, with $\min(d,Cd^2/r)=d$ for large $C$, exceeds $Cd^2 E_r(h_C)$. Equation (1) again gives more binary sums than reduced vectors.

## Selecting independent lanes of an auxiliary power

Let $k$ be the number of expanding conjugates of $\alpha$, counting each nonreal pair twice. For $s\ge1$ put $e_s=[\mathbb Q(\alpha):\mathbb Q(\alpha^s)]$, and set $t=k/e_s$. If for some $s$
```math
                   s k H\ \le\ e_s e_{st}\ln 2,                         \tag{2}
```
then $|A_m|\ge e^{mH}$ at every width. In particular $H\ge h_5$ suffices for the extra equality at $5d^2$. This conclusion allows partial degree drops on powering.

To see this, put $z=\alpha^s$ and write $E=\mathbb Q(z)$. Every conjugate of $z$ has $e_s$ preimages among the conjugates of $\alpha$, all with the same modulus. Thus $z$ has $t$ expanding conjugates of total logarithmic modulus $sH/e_s$. Let $T$ be inverse multiplication by these conjugates on their real coordinate space, with the all-ones digit vector $v$. The determinant of $T^t$ on the span of $(T^t)^jv$ takes one copy of each distinct eigenvalue of $T^t$. Passing from $E$ to $\mathbb Q(z^t)$ groups its conjugates into fibers of common size $e_{st}/e_s$. Hence this determinant has absolute value $\exp(-s kH/(e_s e_{st}))$. Under (2) it is at least $1/2$.

The inverse-digit attractor for $T^t$ on that span is then path connected. In dimension one this follows by interval overlap. The full binary attractor for $T$ is the sum of its $t$ copies in the residue classes modulo $t$. In each copy one can connect zero to a power-basis vector $T^j v$, $1\le j\le t$. These vectors are independent, by the distinct expanding embeddings. The sum of the paths maps onto the real torus modulo their span over $\mathbb Z$ with degree one, so the binary attractor has positive volume. Its level-$`n`$ cover consists of one translate per binary value on the first $n$ powers of $z$, each of volume $\exp(-nsH/e_s)$ times the original volume. Thus the binary support at $z$ is at least $\exp(nsH/e_s)$ for every $n$. [Path connectedness criterion](https://arxiv.org/abs/1506.08714) · [Volume argument from the residue paths](../../research/lehmer-mahler-measure/mixed-volumes-and-independent-blocks-of-binary-powers.md#a-volume-bound-from-paths)

Among the $s$ residue classes of the original exponents modulo $s$, use the first $e_s$. They occupy at least $m e_s/s$ sites, since their lengths are the largest ones, and their scalar multipliers $1,\alpha,\ldots,\alpha^{e_s-1}$ are independent over $E$. Allowing the other digits to be zero, the support counts of these lanes multiply and give $|A_m|\ge e^{mH}$. Finally $M(\alpha)$ is an algebraic unit, since it is the product of all expanding conjugates up to sign. Therefore it cannot equal $2^{1/5}$. At $H\ge h_5$ the support exceeds $2^{d^2}$ strictly.

## A finite relation forces a path, and absence of a relation gives distinct sums

There is a stronger conclusion for any chosen collection of expanding places. For an integer $s\ge1$ set $z=\alpha^s$ and choose a nonempty conjugation-closed set of $t$ expanding conjugates of $z$ with total logarithmic modulus $h$. Then at every width
```math
      |A_m|\ \ge
            \ \min\left(\exp(m e_s h/s),\ 2^{m e_{st}/(st)}\right).       \tag{3}
```
In particular a failure at $5d^2$ requires $e_s h/s\le (\ln2)/5$ for every such choice with $st\le5e_{st}$. For $s=1$ this says that a conjugation-closed set of at most five expanding conjugates can carry at most $(\ln2)/5$ in total. This includes sources of arbitrary degree and arbitrarily many expanding places.

To prove (3), first suppose that $z^t$ satisfies a nonzero ternary polynomial. Remove initial zeros and normalize both extreme coefficients to have modulus one. Reverse the polynomial to obtain a signed relation in $(\sigma z)^{-t}$ for every selected embedding, with constant coefficient $\pm1$. Express its coefficients as differences of two binary strings. Their two first digits differ. On the cyclic span of $T^t$, with $T$ now restricted to the selected space, this is an equality of two finite digit expansions starting in different first-level pieces of the inverse-digit attractor. Choose the same zero tail in both strings. Hence the two first-level pieces meet.

For completeness, the two-piece attractor $K$ of these contractions is connected. Start from its compact convex hull. Its successive images under the union of the two digit maps are nested compact connected sets, since each contains $K$ and its two images meet at the same overlap point. Their intersection is $K$. It is also path connected. Indeed at every depth it is covered by finitely many connected compact pieces with diameters tending uniformly to zero. Around a point, the union of the pieces at that depth containing the point is connected, lies in a ball of radius twice their maximal diameter, and contains a relative neighborhood since the finitely many other pieces have positive distance from the point. This gives local connectedness. A compact connected locally connected metric space is a continuous image of an interval. The $t$ paths and the degree-one torus map used above now give positive volume on the selected $t$ coordinates. Their determinant per site is $e^{-h}$, so the first $n$ powers of $z$ have at least $e^{nh}$ distinct binary sums. Multiplying over the longest $e_s$ independent lanes yields $|A_m|\ge\exp(m e_s h/s)$.

If $z^t$ satisfies no such relation, its binary sums are all distinct in every width. Take the longest $e_{st}$ residue classes modulo $st$ in the original powers. Their coefficients are independent over $\mathbb Q(\alpha^{st})$. Every binary assignment to these sites gives a different value, and their number of sites is at least $m e_{st}/(st)$. At $m=5d^2$ and $st\le5e_{st}$ this gives at least $2^{d^2}$ sums. If equality happens there are unused sites, since $m>d^2$. Adding one unused site strictly increases the support, as no finite nonempty subset of a torsion-free additive group is invariant under translation by a nonzero element. This supplies the strict inequality needed for an extra equality.

In the full expanding space this also describes a separation forced by any failure with $H>h_5$. Take $s=1$ and $t=k$, using all expanding conjugates. The two compact first-level pieces for the inverse powers $\alpha^{-k}$ must be disjoint. Otherwise their overlap gives the path argument and the strict inequality $|A_m|\ge e^{mH}>2^{d^2}$. In particular there is $\delta_\alpha>0$ such that every ternary polynomial $F$ with $|F(0)|=1$, of arbitrary degree, satisfies
```math
          \max_{|\sigma\alpha|>1}\big|F((\sigma\alpha)^{-k})\big|
                \ge \delta_\alpha .
```
With digits starting at index zero, the vector on the left is a difference between the two first-level pieces, written in the maximum norm. Disjoint compact sets have positive distance. The separation constant here can depend on the source.
