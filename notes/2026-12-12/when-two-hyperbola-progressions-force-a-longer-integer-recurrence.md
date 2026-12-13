# When two hyperbola progressions force a longer integer recurrence

Let $n=\lceil\log_2p\rceil$ at an odd prime, $f\to\infty$ with $f\le n^{1/3}$, and $K=2^{\lceil n/f\rceil}$. Write $`B_x(N,s)=\{h:\|hx^i/p\|\le s\ (0\le i<N)\}`$ with distance to the nearest integer. For $y\ne0$ and a ratio $x$ of order at least $n$, let $T_x(y)$ count the nonzero starts $h$ for which both $hx^j$ and $y/(hx^j)$ have centered integer representatives of magnitude at most $p/(2K)$ at every $0\le j<n$.

If $T_x(y)>0$, the narrow orbit determines one monic irreducible unit polynomial $P$ for all its surviving starts. Write $d=\deg P$, $H=\log M(P)$ and $E=nH+d\log K$. At every sufficiently large prime, the bounds $d\ll f$ and $H<\log2$ hold, and
```math
       T_x(y)\le \exp(O(n/\log n))\max(1,p e^{-2E}).                 \tag{1}
```
This has no square-root error term. In particular contributions of size $p^\delta$, for any fixed $\delta>0$, force $2E\le(1-\delta)\log p+O(n/\log n)$. For the total $T_p(y)$ over ratios the same assertion holds for at least one contributing ratio with $2E\le\log(p/T_p(y))+O(n/\log n)$ whenever $T_p(y)\ge p^\delta$. Indeed the number of active ratios is $\exp(O(f^2))$. At counts exceeding $p^{1/2+\epsilon}$ the Kloosterman estimate gives a smaller additive error in this inverse bound. [Common recurrence, active ratios and existing inverse bound (5)](counting-long-geometric-progressions-on-one-modular-hyperbola.md)

The individual pairs carry additional arithmetic information. Their algebraic products, defined below, all lie in one residue class of an ideal of norm $p^{2d-1}$. Distinct products inject into
```math
                B_x\big(2(n-d)+1,\ K^{-2}\exp(Cd\log(2d))\big)        \tag{2}
```
for an absolute $C$. If this new set contains only zero, every pair at the specified ratio and hyperbola factors **one algebraic integer** and $T_x(y)\le\exp(O(n/\log n))$. The same single-product conclusion holds whenever $2E>\log p+C'd^2$ for a sufficiently large absolute $C'$.

## The integer attached to a narrow word

Put $O=\mathbb Z[\alpha]$ for a root $\alpha$ of $P$, and let $O_F$ be the integers of $F=\mathbb Q(\alpha)$. Reversing the second list replaces a reciprocal progression by two forward ones with starts $h,g\in B_x(n,1/(2K))$ and $hg=u=yx^{1-n}\bmod p$. For any such start $a$ let $s_j=[ax^j]_p$. On polynomials of degree below $d$, set $l_a(T^j)=s_j$ by linear extension. Define the algebraic integer
```math
 w_a=W_a(\alpha),\qquad W_a(S)=l_a\!\left(\frac{P(T)-P(S)}{T-S}\right),
```
where the functional acts on $T$. Lagrange interpolation gives
```math
                 s_j=\mathop{\mathrm{Tr}}_{F/\mathbb Q}
                     (w_a\alpha^j/P'(\alpha))\qquad (0\le j\lt n).
```
Indeed the equality for $j<d$ follows by evaluating the power basis in the Lagrange representation. Both sequences then satisfy the same monic recurrence throughout the word. Reduction of the defining polynomial gives $W_a(S)\equiv aP(S)/(S-x)\bmod p$. [Common recurrence for every surviving start](../../solved-conjectures/research/lehmer-mahler-measure/recovering-a-common-integer-recurrence-from-one-narrow-orbit.md#one-survivor-supplies-the-polynomial)

For a conjugate $\alpha_i$, the coefficients of $P(T)/(T-\alpha_i)$ have sum of absolute values at most $2^{d-1}M(P)$. Applying the interpolation identity to the first and last $d$ readings gives
```math
 |\sigma_i w_a|\le M_i,\qquad
 M_i=\frac{p}{2K}\,2^{d-1}M(P)\max(1,|\alpha_i|)^{-(n-d)}.          \tag{3}
```
Indeed the last window replaces $w_a$ by $w_a\alpha^{n-d}$. Conjugate embeddings are counted separately in all norm products.

The discriminant satisfies $`|\mathop{\mathrm{disc}}P|\le d^d M(P)^{2d-2}<p`$ for large $p$ by Hadamard's inequality on the Vandermonde matrix. Thus $p$ is unramified in $F$ and prime to the index of $O$ in $O_F$. Let $\mathfrak p$ be the degree-one prime corresponding to $x$, and set $J=(p)/\mathfrak p$ in $O_F$, of norm $p^{d-1}$. The polynomial $aP(S)/(S-x)$ is zero on every other residue factor and has value $aP'(x)\ne0$ at $x$. Consequently $w_a\in J$, with $w_a(\mathfrak p)=aP'(x)$ in the residue field. This also proves injectivity of $a\mapsto w_a$.

## The product residue and the doubled word

For every counted pair put $z=w_h w_g$. All such $z$ lie in $J^2$, and all give the same value $uP'(x)^2$ at $\mathfrak p$. The difference of two products therefore lies in $\mathfrak p J^2$ and, if nonzero, has absolute norm at least $p^{2d-1}$. The product coordinates satisfy $|\sigma_i z|\le M_i^2$, with
```math
                  \prod_i M_i^2\le p^{2d}\exp(-2E+O(d^2)).
```
Divide each coordinate by $M_i^2$. Distinct points in the resulting unit box are separated in maximum embedding modulus by at least $(p^{2d-1}/\prod_i M_i^2)^{1/d}$, since their coordinate product has that lower bound before taking the $`d`$th root. Packing disjoint half-radius balls gives at most
```math
                  \exp(O(d^2))\max(1,p e^{-2E})                      \tag{4}
```
different products. If their minimum separation exceeds two there is at most one. This gives the asserted sufficient condition involving $2E$.

For the assertion about actual progressions, fix one product $z_0$. Because $W_h(S)W_g(S)$ modulo $(p,P(S))$ depends only on $hg$, we have $z-z_0\in pO$. Hence $t=(z-z_0)/p\in O$. At primes dividing $J$ its valuation is at least one by the stronger congruence modulo $J^2$. Consequently the reduction of $t$ modulo $pO$ is $bP(S)/(S-x)$ for some $b\in\mathbb F_p$. Indeed all components except the degree-one component vanish. For every $j\ge0$ the rational integer
```math
                   v_j=\mathop{\mathrm{Tr}}(t\alpha^j/P'(\alpha))
```
reduces to $bx^j$. To see this, the trace is the coefficient of $T^{d-1}$ in the remainder of $t(T)T^j$ on division by $P$, by Lagrange interpolation. This remainder modulo $p$ is $bx^jP(T)/(T-x)$.

Uniformly in $i$, $|P'(\alpha_i)|^{-1}\le\exp(O(d\log(2d)))$. In fact the product of all pairwise conjugate differences in absolute value is at least one, and its quotient by $|P'(\alpha_i)|$ is the Vandermonde product on the other $d-1$ conjugates, at most $(d-1)^{(d-1)/2}M(P)^{d-2}$ for $d\ge2$. Using (3) on $z,z_0$ gives
```math
               |v_j|\le p K^{-2}\exp(O(d\log(2d)))
                      \quad (0\le j\le 2(n-d)).
```
These readings are centered for large $p$, since $\log K\gg n^{2/3}$ and $d=O(n^{1/3})$. Two products with the same $b$ therefore have identical first $d$ integer readings. The power-basis trace pairing is nondegenerate, so the products agree. The base product supplies $b=0$. This proves (2).

## Exact valuations and the product lift modulo the prime squared

Every nonzero narrow start satisfies $p^{d-1}\mid N(w_h)$ but $p^d\nmid N(w_h)$. In fact $(w_h)\subset J$ while (3) gives $|N(w_h)|<p^d$, since $K\gg 2^dM(P)$. Its valuations are therefore exactly zero at $\mathfrak p$ and one at **every** other prime above $p$. The same proof applies to $w_h-w_{h'}$ for distinct starts, since the extra factor two in (3) still leaves all embedding moduli below $p$. For distinct products with the same residue $u$, the element $t=(z-z')/p$ is also a nonzero member of $O\cap J$ and has $|\sigma_i t|\le 2M_i^2/p<p$ for all $i$. Consequently
```math
                               v_p(N(z-z'))=2d-1
```
exactly. Its valuation is one at $\mathfrak p$ and two at every other prime above $p$.

Let $X\bmod p^2$ be the unique Hensel lift of the simple root $x$. Then $L(h)=W_h(X)/P'(X)\bmod p^2$ is a canonical lift of $h$. For fixed $hg=u$, two pairs have the same product $L(h)L(g)$ modulo $p^2$ if and only if their algebraic products $w_hw_g$ coincide: distinct products have exact valuation one at the selected prime. For any other prime $\mathfrak q\mid p$, the locally defined residue $w_h/p\bmod\mathfrak q$ belongs to its multiplicative residue group. Distinct starts give distinct residues there, and the products of two such residues at fixed $u$ also agree if and only if the algebraic products coincide, by exact valuation two at $\mathfrak q$. Thus the equivalence holds separately at every other residue component, including components of higher degree.

## The number of factorizations of one product

For a fixed $z$, write $A_z=(z)/J^2$. It is an integral ideal and its norm is at most $p^2\exp(O(d^2))$ by (3). Each first factor supplies the integral ideal $A_h=(w_h)/J$ dividing $A_z$. There are at most $\exp(O(n/\log n))$ possible ideal divisors. Indeed at most $d n^{1/3}=O(n^{2/3})$ prime ideals have norm at most $n^{1/3}$, since at most $d$ lie over each rational prime. Their exponents are $O(n)$, giving a log divisor count $O(n^{2/3}\log n)$. The sum of exponents from the remaining prime ideals is $O(n/\log n)$ by the norm budget. For them use $e+1\le2^e$.

With $A_h$ fixed, the generators $w_h$ differ by units of $O_F$. Let $V=(\prod_i M_i)/p^{d-1}\le p\exp(O(d^2))$. Since $p^{d-1}\le|N(w_h)|$ every coordinate satisfies $M_i/V\le|\sigma_i w_h|\le M_i$. The log absolute embeddings of a ratio are therefore bounded by $\log V=O(n)$. Distinct log vectors of units are separated in sup norm by $(\log2)/(4d)$, by applying Dimitrov's house theorem to any nontorsion ratio. The kernel has at most $2d^2$ roots of unity by the totient estimate. Packing gives at most $\exp(O(d\log(2n)))$ possible ratios, since $d=O(n^{1/3})$. The second start is fixed by the first. Combining this factorization count with (4) proves (1). [Dimitrov, The Schinzel–Zassenhaus conjecture](https://annals.math.princeton.edu/articles/22975)

## A second residue digit at the inverse root

If $P$ is nonreciprocal, Smyth's bound $M(P)\ge\vartheta$ for the plastic number $\vartheta$ gives $T_x(y)\le p^{1-2\log_2\vartheta+o(1)}$ by (1), an exponent below $1/5$. Consequently a source with $T_x(y)\ge p^{1-2\log_2\vartheta+\epsilon}$ must be reciprocal, at every sufficiently large prime. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

For a reciprocal $P$, let $X$ be the unique lift of $x$ modulo $p^2$ with $P(X)=0\bmod p^2$. The inverse $X^{-1}$ lifts a different simple root because the order of $x$ exceeds two. For any narrow start define
```math
             l_h= W_h(X^{-1})/p\pmod p .                              \tag{5}
```
For $h=0$ use $W_0=0$. The map (5) is injective on the full narrow set. Furthermore, on pairs satisfying $hg=h'g'=u$, one has the exact equivalence
```math
     l_h l_g=l_{h'}l_{g'}\pmod p
          \quad\Longleftrightarrow\quad
           w_h w_g=w_{h'}w_{g'}\quad\text{in }F.                       \tag{6}
```
Thus hyperbola counts $T_x(y)\ge p^{1-o(1)}$ require $p^{1-o(1)}$ distinct products of the second digits (5) at the inverse root, while all first-coordinate products $hg$ agree. The definition uses only the recovered polynomial, the prime and the centered first $d$ readings of each start.

Here is the arithmetic behind these assertions. Put $\theta=\alpha+\alpha^{-1}$, $F^+=\mathbb Q(\theta)$ and $O^+=\mathbb Z[\theta]$. The involution $\iota(\alpha)=\alpha^{-1}$ has fixed field $F^+$, of degree $e=d/2$. We have $O=O^+\oplus\alpha O^+$ by the quadratic relation for $\alpha$, the unit property and linear independence; hence $O^\iota=O^+$. There is a monic minimal polynomial $Q$ with $P(T)=T^e Q(T+T^{-1})$. Reduction of $Q$ modulo $p$ is separable: the $d$ distinct roots of $P$ form inverse pairs, and two nonzero scalars have the same sum with their inverses only if they coincide or are inverses. The roots $\pm1$ cannot occur for large $p$, as $P(\pm1)$ is a nonzero integer of magnitude at most $2^d M(P)<p$.

More generally let $w=W_h(\alpha)\ne0$ arise from a word of width $N\ge2d$ whose $N$ readings have absolute values at most $p s$. Apply the preceding interpolation arguments with the same $P$ and suppose $s^2\exp(Cd\log(2d))<1/4$ for a sufficiently large absolute $C$. The residues of $w$ and $\iota(w)$ are supported at the distinct components $x,x^{-1}$ of $O/pO$. Hence $v=w\iota(w)/p$ belongs to $O^+$. It vanishes modulo $p$ on all components of $O^+/pO^+$ except possibly $x+x^{-1}$. Indeed both factors have valuation at least one at each prime of $F$ other than the two selected primes; $p$ is unramified and coprime to the order indices (for $O^+$ this follows from the separability of $Q$). At each embedding of $F^+$, use either of the two corresponding conjugates $\alpha_i$ to get
```math
     |\sigma v|\le p s^2 \exp(O(d))
        \max(|\alpha_i|,|\alpha_i|^{-1})^{-(N-d)} .
```
Differentiation of the reciprocal identity yields $1/|Q'(\sigma\theta)|=|\alpha_i|^e|1-\alpha_i^{-2}|/|P'(\alpha_i)|\le\exp(O(d\log(2d)))$, since both $|\alpha_i|$ and its reciprocal are at most $M(P)<2$. Thus the rational integers
```math
   \mathop{\mathrm{Tr}}_{F^+/\mathbb Q}
       \left(v(\alpha^j+\alpha^{-j})/Q'(\theta)\right),
                \qquad 0\le j\le N-d ,
```
have magnitude at most $p s^2\exp(O(d\log(2d)))$. The integrality follows from the power-basis coefficient formula in $O^+$. Their residues are $b(x^j+x^{-j})$ for one scalar $b$, by the same coefficient formula at the unique supporting component. If $b=0$, their first $e$ readings must vanish over the integers. But $2$, $\alpha+\alpha^{-1},\ldots,\alpha^{e-1}+\alpha^{1-e}$ form a rational basis of $F^+$ by the triangular Chebyshev recurrence. The trace pairing would give $v=0$, impossible. Hence $v$ is nonzero modulo the trace-field prime below $\mathfrak p$, and
```math
                  \mathop{\mathrm{ord}}_{\iota(\mathfrak p)}(w)=1 .
```
In particular a single surviving start already forces a nonzero dilation of the entire list $x^j+x^{-j}$, $0\le j\le N-d$, at the squared aperture above.

The inverse prime has degree one and is unramified, so evaluation there uses $X^{-1}$ and (5) is the residue $w_h/p$ at that prime. Its injectivity and (6) now follow from the exact valuations above. The factorization bound gives the claimed number of distinct products of second digits.
