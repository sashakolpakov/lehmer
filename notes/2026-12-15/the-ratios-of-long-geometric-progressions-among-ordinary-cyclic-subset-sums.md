# The ratios of long geometric progressions among ordinary cyclic subset sums

Let $`p`$ be an odd prime, $`n=\lceil\log_2 p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Let $`S`$ consist of the distinct subset sums of $`1,x,\ldots,x^{n-1}`$, and put $`Y=|S|`$ and $`g=(\log Y)/n`$. All logarithms without a subscript are natural.

Fix $`A>0`$. There exist $`g_A,C_A>0`$ and a set of primes of relative density one such that the following holds at every sufficiently large prime in the set. Suppose $`g\le g_A`$. Take any distinct $`e_0,\ldots,e_{m-1}\in S`$ with $`m\ge n g^A`$. Suppose a fractional linear map $`\psi`$ over $`\overline{\mathbb F}_p`$ sends these endpoints, in the given order, to a geometric progression $`s,sy,\ldots,sy^{m-1}`$ with $`s,y\ne0`$ and no infinite term. Then $`y\in\mathbb F_p^\times`$ and there are integers $`U,V`$ such that

~~~math
                 y^V=x^U,\qquad
 1\le V\le C_A\log^{14}(2n),\qquad
 1\le |U|\le C_A\log^{3A+15}(2n).                                     \tag{1}
~~~

In particular a long orbit of a nonsplit fractional linear transformation among the endpoints forces $`Y>\exp(g_A n)`$. Here nonsplit means that the transformation is defined over $`\mathbb F_p`$ and its two fixed points are conjugate over the quadratic extension. A split orbit whose ratio fails (1) gives the same growth conclusion. For $`A=1`$ the required number of terms is just $`\log Y`$. The original powers themselves give an unavoidable example of the relation, with $`y=x`$ and $`U=V=1`$.

The bound (1) also holds **at every sufficiently large prime** if each selected endpoint has a binary representation on at most $`k`$ sites and

~~~math
                   \log(2k)\le c\,\frac{\log(1/g)}{g}                  \tag{2}
~~~

for a sufficiently small absolute $`c>0`$. In particular, for every fixed $`k`$ the failure of (1) on such a progression forces a positive full-width growth rate at every large prime, with the rate allowed to depend on $`A,k`$. For unrestricted endpoints at every sufficiently large prime, a nonsplit orbit or a ratio failing (1) along such a progression implies $`g\gg_A(\log\log n)/\log n`$. Indeed $`k=n`$ satisfies (2) whenever $`g`$ lies below a sufficiently small multiple of that quantity.

## Recovering the projective transformation of the endpoints

For sufficiently small $`g`$ the full-width inverse supplies a nontorsion algebraic unit $`\alpha`$ with minimal polynomial vanishing at $`x`$, degree $`d`$ and log Mahler measure $`H`$ satisfying

~~~math
                     H\ll g,\qquad d\ll\frac{ng}{\log(1/g)}.            \tag{3}
~~~

Write $`K=\mathbb Q(\alpha)`$. Evaluation at $`x`$ gives a residue map on $`\mathbb Z[\alpha]`$. It extends to reduction at a prime of $`K`$ over $`p`$ after including the residue field in $`\overline{\mathbb F}_p`$. At each embedding a word $`W`$ on at most $`k`$ sites satisfies $`|W(\alpha)|\le k\max(1,|\alpha|)^{n-1}`$ with the embedded value of $`\alpha`$ on the right. Its absolute logarithmic height is at most $`B=\log(2n)+nH/d`$. Voutier's lower bound gives $`H\gg1/\log^3(2d)`$. In particular, as $`g\to0`$ one has $`d\to\infty`$ and $`g^{-1}\ll\log^3(2d)`$. Also $`ng^A\gg_A n/\log^{3A}(2n)`$, so sufficiently large $`n`$ gives at least four distinct endpoints. [Full-width inverse, equation (1)](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

The transformation $`T=\psi^{-1}\circ (z\mapsto yz)\circ\psi`$ maps $`e_j`$ to $`e_{j+1}`$. Three successive pairs determine it uniquely because the three sources are distinct and their three targets are distinct. In particular $`T`$ is defined over $`\mathbb F_p`$, even when $`\psi`$ is not. For $`T(z)=(a z+b)/(c z+d_0)`$ the condition that it maps $`u`$ to $`w`$ is the vanishing of the dot product of $`(a,b,c,d_0)`$ with

~~~math
                       R(u,w)=(u,1,-uw,-w).
~~~

The first three such rows have rank three. Indeed the unique map between the two projective triples is invertible. A nonzero singular matrix satisfying the same three equations would have to send at least two distinct source points outside its kernel to the same target, which is impossible.

Choose word lifts $`U_j=W_j(\alpha)`$ of the endpoints. Distinct reductions guarantee distinct lifts. The signed cofactors of the first three native rows define a matrix $`\widetilde T`$ with entries in $`\mathbb Z[\alpha]`$. Their reductions represent the invertible $`T`$, so the native determinant is nonzero and the reduced determinant is nonzero. For $`j\ge3`$ the remaining condition is the vanishing of the determinant with rows

~~~math
 R(U_0,U_1),\ R(U_1,U_2),\ R(U_2,U_3),\ R(U_j,U_{j+1}).              \tag{4}
~~~

Each determinant uses at most six endpoints. As a polynomial in them it has total degree four and bounded coefficient one-norm, by expanding in the four columns of degrees $`1,0,2,1`$. All the determinants vanish in the residue field. Once they vanish in $`K`$, the single native projective map takes every $`U_j`$ to $`U_{j+1}`$.

Under (2), take one sparse word for each selected endpoint. A nonzero determinant (4) then has absolute norm with logarithm at most $`C(d\log(2k)+nH)`$ by the embedding bound, for an absolute $`C`$. Equations (2) and (3) make this strictly less than $`\log p`$ when $`c`$ and $`g_A`$ are sufficiently small. Since its reduction vanishes, the determinant must be zero. This proves the lifting assertion at every prime under (2).

For unrestricted words, take a dyad $`X=2^{n-1}<p<2X`$ and a stopping threshold $`B_0=X^{1/8}`$. List all monic irreducible nontorsion unit polynomials of degree below $`n`$ and Mahler measure at most $`2^{1/32}`$. This includes (3) for $`g_A`$ small enough. The Dubickas–Konyagin polynomial count gives at most $`X^{1/16}`$ labels for all sufficiently large dyads. Indeed their inequality (5) bounds the count at degree $`j`$ and fixed measure bound $`T>1`$ by $`T^{(1+o(1))j}\exp(O(\sqrt j))`$ as $`j\to\infty`$. For each label stop at the first width through $`n`$ with more than $`B_0`$ native endpoints, or at width $`n`$ if there is no crossing. The stopped set has at most $`2B_0`$ elements. Delete prime divisors of nonzero native endpoint differences there and of nonzero determinants (4) on all its ordered choices of six elements. Each nonzero log absolute norm is $`O(n\log(2n))`$ by the embedding bound with $`k=n`$. The total deletion costs at most $`X^{1/16}(2B_0)^6 n^{O(1)}=o(X/\log X)`$ primes. At retained primes, if $`g_A`$ is sufficiently small then $`Y\le B_0`$, so a crossing was impossible by endpoint injectivity. The full native set maps bijectively onto $`S`$, and all the required determinants vanish in $`K`$ simultaneously, for any choice of progression or coordinate. The dyadic deletions give relative density one. [Dubickas and Konyagin, inequality (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4) · [Endpoint stopping argument](one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve)

## Bounding the native ratio

The matrix $`\widetilde T`$ has projective height $`O(B)`$ because its cofactor coordinates are bounded-degree polynomials in four endpoints of height at most $`B`$. Its characteristic polynomial has distinct roots modulo the chosen prime, since its reduced map is conjugate to multiplication by $`y\ne1`$. Thus its two fixed points in $`\mathbb P^1`$ are distinct, lie in a common extension $`L/K`$ of degree at most two, and have projective heights $`O(B)`$. For the last bound their homogeneous quadratic has projective coefficient height $`O(B)`$. After normalizing its leading nonzero coefficient, the quadratic formula gives the same estimate for every finite root, and the linear case has the same bound.

Extend the chosen prime to $`L`$. Scale the two fixed points in local integral coordinates with at least one unit coordinate each. Their reductions are distinct because the fixed-point quadratic has nonzero discriminant modulo the prime and factors over $`L`$ into their primitive linear factors up to a local unit. They reduce to the fixed points of $`T`$. Order them to match the zero and pole of $`\psi`$. The ratio $`\widetilde\psi`$ of their two vanishing linear forms has good projective reduction in these local coordinates. Its reduction is a nonzero scalar multiple of $`\psi`$. Hence $`\widetilde\psi(U_j)`$ is finite and nonzero for every $`j`$, and these values form a geometric progression with native ratio $`\beta\in L^\times`$ reducing to $`y`$. The common scalar in either choice of coordinate cancels from

~~~math
 \beta^{m-1}=
 \frac{\widetilde\psi(U_{m-1})}{\widetilde\psi(U_0)}.
~~~

The right side is a cross ratio of the two extreme endpoints and the two native fixed points. Its height is $`O(B)`$, independently of how the fixed points were scaled locally. This follows directly by expressing it as a ratio of products of two-by-two minors in the four homogeneous point coordinates. Therefore

~~~math
 h(\beta)\ll \frac{B}{m-1}
 \ll_A g^{-A}\frac{\log(2d)}{d}
 \ll_A\frac{\log^{3A+1}(2d)}{d}.                                       \tag{5}
~~~

Here $`d\le n`$, $`\log(2n)/n\ll\log(2d)/d`$, and $`H`$ is bounded. Both this height and $`h(\alpha)=H/d`$ are $`o_A(d^{-3/4})`$ as $`d\to\infty`$. The Amoroso–David theorem gives $`\max(h(\alpha),h(\beta))\gg [\mathbb Q(\alpha,\beta):\mathbb Q]^{-3/4}`$ for a multiplicatively independent pair, by taking dimension two and error exponent $`1/4`$. The joint degree is at most $`2d`$. Choosing $`g_A`$ small ensures $`d`$ exceeds the threshold in this comparison, proving dependence. [Amoroso, Theorem 1.4, citing Amoroso–David](https://www.numdam.org/item/JTNB_2007__19_1_27_0.pdf#page=5)

## Removing the root of unity from the ratio

For a root of unity $`\zeta\in L`$ of order $`w`$, put $`F=\mathbb Q(\zeta)`$. Every nontorsion $`\tau\in L^\times`$ satisfies the relative height bound

~~~math
 h(\tau)\gg\frac{1}{D\log^{13}(2D)}
          \gg\frac{\varphi(w)}{d\log^{13}(2d)},\qquad
 D=[F(\tau):F]\le \frac{2d}{\varphi(w)}.                              \tag{6}
~~~

The first inequality is the relative Dobrowolski theorem over the abelian extension $`F/\mathbb Q`$. Its constant depends only on the fixed base $`\mathbb Q`$, and $`\log\log(5D)`$ is bounded below by a positive absolute constant. The second uses $`[L:\mathbb Q]\le2d`$. [Amoroso and Zannier, relative height theorem](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0/) · [Degree and exponent in the authors' statement](https://iris.unito.it/retrieve/handle/2318/1944877/1212225/AbelianoLMS2.pdf#page=2)

First $`\beta`$ is nontorsion for all sufficiently large $`p`$. Otherwise take $`\zeta=\beta`$ and $`\tau=\alpha`$ in (6). Then $`\varphi(w)\ll H\log^{13}(2d)`$ and $`w\le2\varphi(w)^2\ll\log^{26}(2n)`$. But its reduction $`y`$ has order at least $`m\gg_A n/\log^{3A}(2n)`$ because the progression terms are distinct.

The dependence of $`\beta`$ on the nontorsion unit $`\alpha`$ makes $`\beta`$ a unit, by applying each finite valuation to a multiplicative relation. In the free abelian group of units of $`L`$ modulo its roots of unity, the rational line through the two classes has a primitive generator $`[\gamma]`$. Write $`[\alpha]=v[\gamma]`$ with $`v>0`$ and $`[\beta]=u[\gamma]`$ with $`u\ne0`$. Let $`\zeta=\beta^v\alpha^{-u}`$ and let $`w`$ be its order. Apply (6) with $`\tau=\gamma`$. Since $`h(\alpha)=v h(\gamma)`$ and $`h(\beta)=|u|h(\gamma)`$, equations (3) and (5) give

~~~math
        v\varphi(w)\ll H\log^{13}(2d),\qquad
        |u|\varphi(w)\ll_A\log^{3A+14}(2d).
~~~

In particular $`w\le2\varphi(w)^2\ll\log^{26}(2d)`$. Order the distinct prime factors of $`w`$. The $`j`$th is at least $`j+1`$, giving $`w/\varphi(w)\le1+\log_2 w`$. Also $`\varphi(w)^2/w\ge1/2`$ since each odd prime power contributes at least one to the product and a power of two contributes at least $`1/2`$. Thus $`w/\varphi(w)\ll\log(2d)`$. Put $`V=vw`$ and $`U=uw`$. The exact native identity $`\beta^V=\alpha^U`$ gives $`y^V=x^U`$ on reduction, with the bounds in (1).

Finally the two eigenvalues of the matrix of $`T`$ lie in $`\mathbb F_{p^2}`$ and their ratio is $`y`$ or $`y^{-1}`$. If $`T`$ is nonsplit, Frobenius interchanges the eigenvalues, so $`y^p=y^{-1}`$. But $`y^V=x^U\in\mathbb F_p^\times`$ implies $`y^{2V}=1`$ in that case. This contradicts $`\operatorname{ord}(y)\ge m>2V`$ for sufficiently large $`p`$. The transformation must therefore split over $`\mathbb F_p`$, and its eigenvalue ratio belongs to $`\mathbb F_p`$. This proves the same conclusion under either lifting hypothesis. A positive lower bound for all multipliers whose long orbits obey (1) remains open.

## Scattered visits to a projective orbit

There are absolute $`C,c_0>0`$ and a relative-density-one set of primes with the following property. Take any $`J\subseteq\{0,\ldots,n-1\}`$ and any fractional linear coordinate $`\psi`$. Suppose there are **distinct** endpoints $`e_j\in S`$, $`j\in J`$, with $`\psi(e_j)=z y^j`$ for $`z,y\ne0`$. If $`|J|\ge C\log Y`$ and $`g\le c_0`$, then the zero and pole of $`\psi`$ both belong to $`\mathbb P^1(\mathbb F_p)`$, and

~~~math
             y^{V'}=x^U,\qquad 1\le V'\ll\log^{17}(2n),\qquad
                              1\le |U|\ll\log^{18}(2n).                 \tag{7}
~~~

Thus **$`C\log Y`$ visits anywhere in the first $`n`$ steps of a nonsplit orbit force $`Y>e^{c_0 n}`$**. The selected visits can have arbitrary gaps. For every fixed word-weight bound $`w`$, the same assertion holds at every sufficiently large prime when the selected endpoints use words of weight at most $`w`$, with $`c_0`$ allowed to depend on $`w`$. Only the selected endpoints need sparse representations in that version.

Write $`k=|J|`$. Equations (3) and the height lower bound give $`g^{-1}\ll\log^3(2n)`$. In particular $`k\gg n/\log^3(2n)`$ in our small-rate range. In the increasing enumeration of $`J`$ at least $`(k-1)/2`$ consecutive gaps are at most $`2n/(k-1)`$. Some gap $`t`$ therefore occurs at least three times for all sufficiently large $`n`$. The map carrying the three chosen $`e_j`$ to $`e_{j+t}`$ is the conjugate of multiplication by $`y^t`$. Since $`\operatorname{ord}(y)\ge k`$ and $`t=O(n/k)`$, this map has distinct fixed points, precisely the zero and pole of $`\psi`$. Construct its native matrix from these three pairs as above. Order its two native fixed points compatibly with reduction. Let $`F`$ be their ratio coordinate, normalized to be one at one of the chosen source endpoints. This gives a cross ratio, defined over an extension $`L/K`$ of degree at most two, with good reduction on the observed points. In particular $`F(U_j)`$ reduces to $`z' y^j`$ with a common nonzero $`z'`$. Each such native value has height $`O(B_w)`$, where $`B_w=\log(2w)+nH/d`$ for words of weight at most $`w`$. This follows from the cofactor and cross-ratio height bounds above, also for the six sparse anchor words. For unrestricted words take $`w=n`$.

Set $`D=\gcd\{j-\min J:j\in J\}`$, $`I=(J-\min J)/D`$, and $`l=\max I`$. Thus $`D\le n/(k-1)`$, $`l\ge k-1`$, and $`I`$ has gcd one. With $`h=2\lceil(l-1)/(k-2)\rceil+3\le 12n/k`$ for large $`k`$, Lev's theorem gives $`h(k-1)+1`$ consecutive integers in the ordinary integer sumset $`hI`$. If $`l=k-1`$ this is immediate since $`I`$ is already an interval. Select an $`h`$-term representation for each integer in the block. Replace its indices by the corresponding $`h`$ values $`F(U_j)`$ and multiply to obtain successive values $`P_1,\ldots,P_{h(k-1)+1}`$ in $`L`$. Their reductions form a geometric progression with ratio $`y^D`$. Its ratio has order at least $`k`$ since the original $`k`$ observed powers are distinct and lie in a single coset of $`\langle y^D\rangle`$. The longer progression may repeat values. [Lev, *Consecutive integers in high-multiplicity sumsets*, Corollary 1](https://arxiv.org/pdf/0806.4580#page=4)

We next justify lifting every identity $`P_iP_{i+2}=P_{i+1}^2`$. Its difference has height $`O(h B_w)`$, by the product and sum inequalities. If it is nonzero and vanishes at a reducing prime, $`p`$ divides the absolute norm of its numerator ideal in $`L`$. The log of that norm is at most $`[L:\mathbb Q]`$ times the height, by the product formula applied to its inverse. For bounded $`w`$ this is at most a constant times

~~~math
        h(d\log(2w)+nH)\ll \frac{n}{C}
                      \left(1+\frac{\log(2w)}{\log(1/g)}\right).
~~~

Choosing $`C`$ sufficiently large absolutely and then $`c_0`$ sufficiently small for the fixed $`w`$ makes this less than $`\log p`$. This proves the lift at every prime in the sparse version.

For the density-one version start with the same catalogue, stopping threshold, and endpoint-injectivity sieve used above. For a noncrossing label let $`Y_0`$ be its full native endpoint count. It suffices to consider $`2\le Y_0\le e^{c_0n}`$, since on a retained small mark $`Y_0=Y`$. Before observing the prime, enumerate the six native endpoints for the anchor matrix, both orders of the two fixed points, and every product difference with $`h\le 12n/(C\log Y_0)`$. Degenerate anchors or undefined coordinates can be skipped. For each $`h`$ there are at most $`2Y_0^{6+4h}`$ choices. The normalization uses one of the anchor endpoints. The log numerator norm is $`n^{O(1)}`$ at unrestricted weight. Consequently even after summing over the catalogue of at most $`X^{1/16}`$ labels, the number of dyadic primes excluded is at most

~~~math
       X^{1/16}\exp(6c_0 n+48n/C)n^{O(1)}=o(X/\log X)
~~~

for the indicated choices of constants. All remaining equalities lift simultaneously, regardless of the index set or projective coordinate chosen at the prime.

The nonzero $`P_i`$ now form an exact native progression of ratio $`\beta`$ reducing to $`y^D`$. From its extreme terms,

~~~math
 h(\beta)\ll\frac{h B_w}{h(k-1)}
       \ll \frac{\log(2d)}{d g}\ll\frac{\log^4(2d)}d .
~~~

Here $`k\ge Cng`$, $`w\le n`$, and $`\log(2n)/n\ll\log(2d)/d`$. The height argument in (5)–(6) now applies with the exponent of (5) corresponding to $`A=1`$. The reduction of $`\beta`$ has order at least $`k`$, excluding torsion as before. Thus $`(y^D)^V=x^U`$ with $`1\le V\ll\log^{14}(2n)`$ and $`1\le |U|\ll\log^{18}(2n)`$. Multiplication of $`V`$ by $`D\ll1/g\ll\log^3(2n)`$ gives (7). Frobenius either fixes or interchanges the two fixed points of the map recovered from the three pairs. In the latter case it interchanges the zero and pole of $`\psi`$ and, since $`e_j`$ are rational over $`\mathbb F_p`$, gives $`(y^t)^p=(y^t)^{-1}`$. Equation (7) would then give $`y^{2tV'}=1`$, contradicting $`\operatorname{ord}(y)\ge k`$. In the split case the ratio coordinate normalized at an anchor has reduction defined over $`\mathbb F_p`$, so $`y^{j-\min J}\in\mathbb F_p`$ for every $`j\in J`$, hence $`y^D\in\mathbb F_p`$.

Only the powers at exponent differences are intrinsic to the scattered data. If $`D>1`$, multiplying $`y`$ by a $`D`$th root of unity and adjusting $`z`$ can give exactly the same visits. The field conclusion concerns the fixed-point pair and $`y^D`$.

Consequently, uniformly on the retained primes, every $`n`$-step nonsplit orbit visits $`O(\log Y)`$ **distinct** elements of $`S`$. For $`g>c_0`$ this follows from $`n<(\log Y)/c_0`$, and for $`g\le c_0`$ it follows from the splitness just proved. The same bound at every sufficiently large prime holds for visits to endpoints with a representation on at most $`w`$ sites, with the constant allowed to depend on fixed $`w`$. In particular any fixed fraction $`\theta n`$ of distinct visits forces $`\log Y\gg\theta n`$ in the corresponding prime range.

The order of this upper bound is attained. At $`x=2`$ the ordinary sums cover $`\mathbb F_p`$ by binary expansion, and $`\operatorname{ord}_p(2)\ge n`$ since $`p\mid 2^r-1`$ implies $`2^r>p`$. Multiplication by a generator of $`\mathbb F_{p^2}^\times`$ acts on the one-dimensional $`\mathbb F_p`$-subspaces as a single cycle of length $`p+1`$. This is a nonsplit projective transformation. Starting just after the point at infinity yields $`n`$ consecutive distinct finite endpoints. Thus the visit count can be $`n=\lceil\log_2 Y\rceil`$.

## Exceptional-prime count for a fixed fraction of visits

For every $`\epsilon>0`$ and $`0<\theta\le1`$ there is a $`\delta>0`$ such that only $`O_{\epsilon,\theta}(X^\epsilon)`$ primes up to $`X`$ admit an $`x`$ of order at least $`n`$ with $`Y\le p^\delta`$ and $`\theta n`$ distinct visits by an $`n`$-step nonsplit orbit. The visit condition is an extra assumption on the finite-cyclic problem. [Quantifiers for the unrestricted problem, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

Indeed let $`0<\epsilon<1`$ and work on $`Q<p<2Q`$. Choose $`T>1`$ so close to one that the bounded-measure count used above gives at most $`Q^{\epsilon/4}`$ labels of degree below $`n`$ for all sufficiently large dyads. Then choose $`\delta`$ small enough that (3) puts the required source below $`T`$ and the preceding small-rate height argument applies. Stop at $`(2Q)^\delta`$ and remove the prime divisors of the nonzero endpoint differences as above. Since $`k\ge\theta n`$ gives $`h\le12/\theta`$, now use that fixed bound for all labels. The number of primes deleted in both sieves together is at most $`Q^{\epsilon/4}(2(2Q)^\delta)^{6+48/\theta}n^{O(1)}`$. Reducing $`\delta`$ further makes this $`O(Q^{3\epsilon/4})`$ and ensures $`k\ge C\log Y`$. No surviving mark has a nonsplit orbit with so many visits. Summing over dyads proves the assertion.
