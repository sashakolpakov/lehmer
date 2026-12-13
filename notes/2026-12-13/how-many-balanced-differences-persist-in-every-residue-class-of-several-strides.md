# Common balanced differences in every residue class of several strides

Let $A$ be the set of binary sums on $1,x,\ldots,x^{n-1}$ in a prime cycle and put $Y=|A|$. In each residue class $r$ modulo each stride $k\le K$, form $A_{k,r}$ using exactly half the sites of that class, rounded down. Define
```math
                I_K=\bigcap_{1\le k\le K}\ \bigcap_{0\le r\lt k}
                                  (A_{k,r}-A_{k,r}).
```
Every member is the same actual residue in all these differences. For each fixed stride the representations on its different lanes occupy disjoint sites and have equally many positive and negative signs after canceling.

At every sufficiently large reducing prime of Lehmer's degree-ten Salem number $\tau$, with $n=\lceil\log_2p\rceil$, one has
```math
 |I_4|=p^{\log_2\tau+o(1)},\qquad
 |I_5|\ge p^{1-4\log_2\tau-o(1)},\qquad I_8=\{0\}.
```
The two positive exponents are approximately $0.23423$ and $0.06307$. More generally, for any fixed Salem number $1<\beta<2$ the full exponent $\log_2\beta$ is attained simultaneously at all strides through $\lfloor\ln 2/\ln\beta\rfloor$. In arbitrary signatures, a sequence violating Lehmer would have degree-preserving examples for which $I_K$ retains asymptotically the entire exponent for *every* $K=o((\ln M)^{-1/2})$ as the measures decrease to one. The prime limit is taken first at each fixed source and choice of $K$.

## Counting one common set of differences

For any nonempty finite sets $B_1,\ldots,B_s$ in an abelian group,
```math
 \left|\bigcap_i(B_i-B_i)\right|
       \ \ge\ \frac{\prod_i |B_i|}{\prod_{i>1}|B_i-B_1|}.             \tag{1}
```
Record $b_i-b_1$ for $i>1$. In any fiber the displacement from a fixed tuple is the same in every coordinate and uniquely determines the tuple. It belongs to all the indicated difference sets. For a single partition into disjoint lanes with any nonempty restrictions on their words, each $|B_i-B_1|\le Y$. Complement the bits of the reference lane to turn subtraction into ordinary binary addition up to translation. Thus (1) is directly checkable in the original group.

One fiber actually provides a common translated set $B$: for some $t_1,\ldots,t_s$ one has $B+t_i\subset B_i$ for every $i$, with $|B|$ at least the right side of (1), denoted by $F$. Use the set of first coordinates in a largest fiber. Thus $B-B$ lies in the simultaneous difference set, and a single reference word per lane suffices for every displacement from a fixed point of $B$.

There are also many differences with many representations on every lane. Put $N_i(y)=|B_i\cap(B_i+y)|$ and let $D$ be any set containing all the simultaneous differences. Squaring the sizes of the fibers and summing counts pairs of tuples with one common displacement $y$. Cauchy–Schwarz gives
```math
      \sum_{y\in D}\ \prod_i \frac{N_i(y)}{|B_i|}
                      \ \ge\ F .
```
Each summand is at most one. The displacements for which the product is less than $F/(2|D|)$ account for at most $F/2$. Thus at least $F/2$ different displacements have $N_i(y)/|B_i|\ge F/(2|D|)$ simultaneously for every $i$. This counts distinct pairs of endpoints rather than the multiplicities of binary words in individual fibers.

For a fixed algebraic unit $\alpha$ let $H=\ln M(\alpha)$ and $d=[\mathbb Q(\alpha):\mathbb Q]$. Even when two lanes overlap, their differences belong to a single set of signed words on the full $n$ sites, of cardinality at most $C_\alpha(1+n)^d e^{nH}$. Indeed the bound on the modulus at each conjugate $z$ is $n\max(1,|z|)^{n-1}$. Cover the embedding coordinates by cubes of diameter less than one at every real and complex place. Two different algebraic integers cannot lie in the same cube, by the norm. When $H<\ln2$ and $n=\lceil\log_2p\rceil$, even the entire signed-word set reduces injectively for every sufficiently large reducing prime. A nonzero difference of two signed words has absolute norm bounded by $(2n)^d e^{(n-1)H}<p$, whereas a zero reduction forces divisibility of that norm by $p$. Consequently the native and modular intersections agree, including any relations between more than two lanes.

Write $h_0(\gamma)=\inf_m m^{-1}\ln |S_m(\gamma)|$ for the unrestricted binary support rate. For fixed $k,r$ the exact middle layer in $A_{k,r}$ has log size at least $(n/k)h_0(\alpha^k)-O_{\alpha,k}(\ln(2n))$. Indeed complementing a successive prefix passes through middle weight, and the native carry across the cut bounds the number of input endpoints that map to one balanced endpoint by a polynomial in $n$. [Middle-layer support and carry proof](ordinary-subset-sums-with-an-exact-number-of-ones-in-every-block.md#what-can-cross-a-cut)

Apply (1) to all the selected lanes, using the common signed-word bound for the denominator. For any finite set of strides $\mathcal K$ this gives
```math
 \liminf_{n\to\infty}\frac{\ln|\bigcap_{k\in\mathcal K,r}(A_{k,r}-A_{k,r})|}{n}
   \ \ge\ H-\sum_{k\in\mathcal K}\bigl(kH-h_0(\alpha^k)\bigr).       \tag{2}
```
For Salem $\beta$, $h_0(\beta^k)=\min(kH,\ln2)$. When $\beta^k\ge2$ the largest differing power dominates. When $1<\beta^k<2$ the binary sums have bounded gaps independent of the width: the two copies at the next step have bridge gap at most one, since $\beta^{km}-(\beta^{km}-1)/(\beta^k-1)\le1$. Induction starts at the single gap one, while the diameter grows like $\beta^{km}$. The upper bounds follow from the lattice and word counts. Hence the sharper general expression on the right of (2) is $H-\sum_{k\in\mathcal K}(kH-\ln2)_+$. This proves both positive bounds at $\tau$.

For the upper exclusion, put $b=\beta$ and suppose $b^k>2$. Every nonzero signed representation in lane $r$ whose largest exponent is $e$ has absolute real value in
```math
 b^e\left[1-(b^k-1)^{-1},\,1+(b^k-1)^{-1}\right].
```
At least $k-1$ separates the smallest and the largest of the $k$ distinct top exponents in a common set of representations. The finite tail bound is strict. Consequently such a common nonzero value is impossible as soon as $b^{k-1}(b^k-2)\ge b^k$, equivalently $b^k\ge b+2$. At $\tau$ this applies to $k=8$ and every larger stride.

For a unit of arbitrary signature with $\mathbb Q(\alpha^k)=\mathbb Q(\alpha)$ for all selected $k$, the log measure of $\alpha^k$ is $kH$. Its log support rate exceeds its fair Shannon entropy rate, which is at least $kH-C(kH)^3$ for $kH$ sufficiently small, uniformly in signature and degree. Substitution into (2) gives $H-CH^3\sum_{k\in\mathcal K} k^3$. For all strides through $K$ this is $H-O(K^4H^3)$, and for a single stride it is $H-O(K^3H^3)$. With a fixed bound $b$ on the number of contracting conjugates one can use the finer entropy loss $C_b\exp(-c_b/(kH))$. All strides through $K\le c'_b/[H\ln(1/H)]$ therefore preserve $H-o(H)$ for sufficiently small $c'_b>0$. [Uniform cubic entropy estimate](../../solved-conjectures/research/lehmer-mahler-measure/biased-binary-differences-and-the-largest-polynomial-residue-class.md) · [Bounded contracting dimension](how-much-the-ordinary-prime-subset-sum-reveals-about-interior-bits.md#reserving-independent-residue-classes)

The field hypothesis is necessary. If $\mathbb Q(\alpha^k)$ is proper, the signed differences in the zeroth and first lanes belong to the different lines $\mathbb Q(\alpha^k)$ and $\alpha\mathbb Q(\alpha^k)$, which intersect at zero. Conversely, among units with measure below any specified bound greater than one, a nontorsion one of smallest degree has every power generate its full field. Indeed for a proper power subfield of relative degree $e$, the norm of $\alpha$ to that field is a nontorsion unit: its $`k`$th power is $\alpha^{ke}$. Its absolute height is $e$ times that of $\alpha$, so its log measure is at most $H$, in strictly smaller degree.

## Sums of shifted copies inside one ordinary binary word

Use the largest-fiber construction on the first $n-L$ sites, with $0\le L<n$. Translate $B$ so it contains zero, adjusting the $t_i$. For every $k\le K$, any integers $0\le j_1,\ldots,j_k\le L$ (including repeats) and any signs $\sigma_i$, a single translate of the entire set
```math
                       \sum_{i=1}^k \sigma_i x^{j_i} B
```
lies in the ordinary binary support $A$ at the original width $n$. The set $B$ is the same for all choices of shifts and signs. Assign the $`i`$th term to target residue $i$ modulo $k$. Use the available translated copy of $B$ on source residue $i-j_i$ and shift its exponents forward by $j_i$. A negative sign on a copy is implemented by complementing all its available bits and adding a fixed translation. The resulting supports belong to distinct target classes and stay within the original window. This proves the inclusion for the full Cartesian choice of members of $B$. If $L=o(n)$ then all the lower exponents for $B$ above are retained.

In particular a translate of $kB$ lies inside the ordinary binary sums. For every nonzero $z\in B-B$ and every prescribed choice of shifts as above the ordinary sums contain a translate of
```math
           z\left\{\sum_{i=1}^k e_i x^{j_i}:e_i\in\{0,1\}\right\}.
```
Use the same two points of $B$ separated by $z$ in each copy. At zero shifts this gives an arithmetic progression of length $k+1$ in each of at least $|B|-1$ different directions, for $k<p$. The translations can depend on the shifts and direction.

## A finite-group criterion for the full gap

Lehmer's conjecture is equivalent to the existence of a fixed $K\ge2$ and $\epsilon>0$ such that at all high-order marks on a density-one set of primes,
```math
            |I_K|\ \le\ Y^{\,1-\epsilon},
  \qquad n=\lceil\log_2p\rceil,\quad \mathop{\mathrm{ord}}_p(x)>2n^2.   \tag{3}
```
Under the conjecture, the known finite-field equivalence gives $Y\ge e^{cn}$ at those marks for some $c>0$. One lane of stride $K$ has at most $\lceil n/K\rceil$ positions, hence at most $3^{\lceil n/K\rceil}$ signed differences. Taking $K>2\ln3/c$ gives (3), for example with $\epsilon=1/2$. Conversely take a minimal-degree unit at arbitrarily small positive $H$. For fixed $K$ estimate (2) at all reducing primes gives lower exponent $H-O_K(H^3)$ while $Y\le\exp(nH+O_\alpha(\ln n))$. These roots occur at a positive density of completely split primes. Removing primes at which a reduction has order at most $2n^2$ costs density zero, by summing the logarithms of the nonzero norms of $\alpha^j-1$ for $j\ll(\ln p)^2$ on each dyad. This contradicts (3) for small enough $H$. A uniform deficit in (3) remains to be proved. [Prime-cycle equivalence and the order sieve](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#consequence-for-the-gap)

