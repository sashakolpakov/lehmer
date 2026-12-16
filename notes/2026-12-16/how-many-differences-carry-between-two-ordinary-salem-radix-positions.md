# How many differences carry between two ordinary Salem radix positions

Fix a Salem number $1<\beta<\sqrt2$ of degree $d$. Write $u=d-2$, $H=\log\beta$ and $V_w=\beta^w w^u$. At a root $x$ of its minimal polynomial modulo a prime $p$, put

~~~math
 A=S_w(x)=\left\{\sum_{i=0}^{w-1}\epsilon_i x^i:
                   \epsilon_i\in\{0,1\}\right\},\qquad D=A-A .
~~~

For a nonzero radix $q\in\mathbb F_p$ count the common differences $K_w(q)=|D\cap qD|$. The map from $A^2$ taking $(v,z)$ to $v+qz$ has a collision between distinct pairs exactly when $K_w(q)>1$.

For each **integer radix** $q\ge2$ with $q^d\le\sqrt p$, every $w\ge1$ satisfies

~~~math
              K_w(q)\asymp_\beta
              \min\left\{p,\ 1+\frac{V_w}{q^d}+\frac{V_w^2}{p}\right\}.
              \tag{1}
~~~

The constants are independent of $p,x,q,w$. The same estimate holds for $q=a/b\bmod p$ in lowest terms, with $q^d$ on the right and in the size hypothesis replaced by $L^d$, where $L=\max(|a|,|b|)$ and $p\nmid ab$. The two contributions have equal size at $V_w=p/L^d$. For comparison, averaging $K_w$ over all nonzero field radices gives a quantity of order $\min(p,1+V_w^2/p)$.

At every sufficiently large reducing prime there is also a formula for **every** nonzero field radix. Replace $q^d$ in (1) by the least relative projective height of a lift of $q$ in $\mathbb Q(\beta)$. This height is always $O_\beta(\sqrt p)$. The number of radices with a nonzero common difference is $\asymp_\beta\min(p,V_w^2)$.

The first width with a nonzero common difference obeys, as $L\to\infty$ with $L^d\le\sqrt p$,

~~~math
             w_{\rm first}=
             \frac{d\log L-(d-2)\log(d\log L)}{\log\beta}
             +O_\beta(1).                                             \tag{2}
~~~

For a power-of-two radix $q=2^{\lfloor B/(d\log2)\rfloor}$ with $B\to\infty$ and $B\le\frac12\log p$, the center in (2) is $(B-(d-2)\log B)/\log\beta+O_\beta(1)$. In particular the eight unit-circle conjugates give the correction $-8\log B/\log\beta$ for the degree-ten benchmark. This uses only two radix positions. [Earlier threshold for a growing number of positions](ordinary-binary-radix-collisions-at-arbitrarily-slowly-growing-widths.md#the-first-collision-at-a-small-salem-unit)

## A counting bound from the norm

Let $R=\mathbb Z[\beta]$ and $I$ be the kernel of evaluation at $x$ in $\mathbb F_p$. The norm of each nonzero element of $R$ has absolute value at least one. For a nonzero element of $I$ this bound is at least $p$. Indeed multiplication by that element on $R/pR$ has image in the kernel of the surjection onto $\mathbb F_p$, so its determinant vanishes modulo $p$.

Native signed words have expanding real absolute value $O_\beta(\beta^w)$, contracting absolute value $O_\beta(1)$, and absolute value at most $w$ at every neutral embedding. Denote this product of intervals and complex discs by $\mathcal B_w$, choosing it symmetric and convex. In any translate of $T\mathcal B_w$ for $T>0$, the number of elements of any coset of $I$ is bounded by

~~~math
                       1+C_\beta T^d V_w/p .                            \tag{3}
~~~

Two distinct such elements have difference with product of all its nonexpanding absolute values at most $C_\beta T^{d-1}w^u$, counting each member of a complex conjugate pair. By the norm bound, their expanding real projections differ by at least $p/(C_\beta T^{d-1}w^u)$. That real interval has length $O_\beta(T\beta^w)$, proving (3). The same bound with denominator one holds for every translate and the whole order $R$.

The support estimate for ordinary bits at fixed Salem sources gives $|A|\asymp_\beta\min(p,V_w)$. It comes from covering a real interval of length comparable to $\beta^w$ and a neutral ball of radius comparable to $w$ to bounded error, followed by a bound on the size of each reduction fiber. This is the input supplying the lower bound throughout $1<\beta<\sqrt2$. [Native and all-prime Salem support theorem](../../research/lehmer-mahler-measure/many-distinct-binary-sums-at-every-prime-reduction-of-a-salem-number-below-the-square-root-of-two.md#the-native-box-and-the-finite-error-set)

## Lower and upper bounds for the intersection

Write $q=a/b$. Distinct pairs in any one fiber of $(v,z)\mapsto bv+az$ give distinct values of $b(v-v_0)=-a(z-z_0)$ on subtracting a reference pair. The intersection $bD\cap aD$ has size $K_w(q)$. The range $bA+aA$ lifts to native elements in $2L\mathcal B_w$, so the whole-order version of (3) bounds its size by $\min(p,C_\beta L^d V_w)$. Consequently

~~~math
 K_w(q)\ge\max\left\{1,\frac{|A|^2}{|bA+aA|}\right\}.
~~~

For $V_w\le p$ this is at least a fixed multiple of $\max(1,V_w/L^d,V_w^2/p)$. For $V_w\ge p$ it is at least a fixed multiple of $p$.

For the upper bound, each common difference supplies two native signed words $y,z\in\mathcal B_w$ with $t=by-az\in I$. By (3) at scale $2L$ there are at most $1+C_\beta L^d V_w/p$ possible $t$. For any fixed such $t$, select one solution $(y_0,z_0)$. All others have $y-y_0=ae$ and $z-z_0=be$ for an $e\in R$. In fact $e=(y-y_0)/a=(z-z_0)/b$ belongs to $R$ by Bézout's identity for $a,b$. The coordinate with multiplier of absolute value $L$ restricts $e$ to a translate of $L^{-1}\mathcal B_w$. Thus at most $1+C_\beta V_w/L^d$ solutions occur at each $t$. Together these estimates prove

~~~math
 K_w(q)\le
 \min\left\{p,\ (1+C_\beta L^d V_w/p)(1+C_\beta V_w/L^d)\right\}.
~~~

If $V_w\ge L^d$, the extra term $L^d V_w/p$ is at most $V_w^2/p$. If $V_w<L^d$ and $L^d\le\sqrt p$, it is at most one. This proves (1).

When $C_\beta L^d V_w<p$ for a sufficiently large constant, reduction preserves the entire common-difference set bijectively. Indeed every $t$ above has norm less than $p$ and hence vanishes. Distinct native signed words as elements of $R$ also have distinct reductions, since their difference lies in $2\mathcal B_w$. In characteristic zero the same fiber lower bound and the upper count at $t=0$ give $K_w(a/b)\asymp_\beta 1+V_w/L^d$ at every width.

The finite-group average follows by double counting. Each pair of nonzero elements of $D$ determines a unique ratio. Hence

~~~math
 \frac1{p-1}\sum_{q\ne0}K_w(q)
   =1+\frac{(|D|-1)^2}{p-1}.
~~~

Here $A\subset D$ and $D$ lifts to $\mathcal B_w$, giving $|D|\asymp_\beta\min(p,V_w)$. In particular, when $V_w=o(\sqrt p)$ a uniformly random radix has no nonzero common difference with probability $1-O_\beta(V_w^2/p)$. An integer radix with $q^d=o(V_w)$ already gives an unbounded number of common differences in the same range.

## The first nonzero carry

The lower bound in (1) forces $K_w(q)>1$ once $V_w\ge C_\beta L^d$ for a sufficiently large constant and sufficiently large $L$. For the opposite direction, suppose $V_w\le c_\beta L^d$ for a sufficiently small constant. Every possible nonzero $t=by-az\in I$ would satisfy

~~~math
                     p\le |N(t)|\le C_\beta L^d V_w<p,
~~~

where the strict inequality uses $L^{2d}\le p$. Hence $t=0$ and $y=ae,z=be$ for some $e\in R$. If $e\ne0$, one of $y,z$ has absolute norm at least $L^d$, whereas the signed-word box gives both norms at most $C_\beta V_w<L^d$. Thus only the zero common difference occurs.

The sets $D$ increase with $w$, and $V_{w+1}/V_w$ lies between $\beta$ and $\beta 2^u$. These two thresholds give $Hw_{\rm first}+u\log w_{\rm first}=d\log L+O_\beta(1)$, whose inversion gives (2). All the estimates here fix the Salem source. A degree-independent lower bound on $\log\beta$ remains open.

## All field radices using the projective height

Write $k=\mathbb Q(\beta)$, let $\mathcal O$ be its ring of integers, and take $p$ sufficiently large in terms of $\beta$. Then $p$ is prime to the index of $\mathbb Z[\beta]$ in $\mathcal O$, so the scalar reduction extends to $\mathcal O$ with kernel an ideal $\mathfrak p$ of norm $p$. For a projective point $(a:b)\in\mathbb P^1(k)$ take integral coordinates and set

~~~math
 J=a\mathcal O+b\mathcal O,\qquad
 T(a:b)=\frac{\prod_{\sigma:k\hookrightarrow\mathbb C}
                         \max(|\sigma a|,|\sigma b|)}{N(J)} .
~~~

Scaling both coordinates preserves this height. Let $T(q)$ be its minimum over points reducing to $(q:1)$ modulo $\mathfrak p$. Points of bounded height in this fixed field form a finite set. Coordinates of a given lift can be chosen integral with both entries nonzero modulo $\mathfrak p$. Indeed $v_{\mathfrak p}(a)=v_{\mathfrak p}(b)=v_{\mathfrak p}(J)$, and a scaling element in $J^{-1}\setminus\mathfrak p J^{-1}$ has exactly the required valuation. [Schanuel's fixed-field projective height theorem](https://www.numdam.org/article/BSMF_1979__107__433_0.pdf#page=2)

Uniformly over all $q\in\mathbb F_p^\times$,

~~~math
 T(q)\ll_\beta\sqrt p,\qquad
 K_w(q)\asymp_\beta
  \min\left\{p,\ 1+\frac{V_w}{T(q)}+\frac{V_w^2}{p}\right\}.           \tag{4}
~~~

For the first bound use a fixed integral basis of $\mathcal O$. Take pairs of elements with all $2d$ basis coefficients between zero and $\lceil p^{1/(2d)}\rceil$. Two pairs have the same value of $a-qb$ in $\mathbb F_p$. Their difference is a nonzero pair $(a,b)$ satisfying this congruence, and all its archimedean coordinates are $O_\beta(p^{1/(2d)})$. Both entries have absolute norm $O_\beta(\sqrt p)<p$. If either entry vanished modulo $\mathfrak p$, both would vanish there and the norm bound would force both to be zero. Thus this pair lifts $q$, with height $O_\beta(\sqrt p)$.

Use a minimizing lift for the second bound. The spacing proof of (3) works for every fractional ideal $J_0$ and every product box: if $U$ is the product of the radii over the embeddings, with conjugate complex embeddings counted twice, the count in a translate is at most $1+C_d U/N(J_0)$. Indeed $e\in J_0\setminus\{0\}$ satisfies $|N(e)|\ge N(J_0)$ since $(e)J_0^{-1}$ is integral. Put $m_\sigma=\max(|\sigma a|,|\sigma b|)$. If the radii of $\mathcal B_w$ are $B_\sigma$, the possible lifts of $bA+aA$ lie in $J$ inside the box of radii $2m_\sigma B_\sigma$. This gives at most $1+C_\beta V_w T(q)$ images. The possible $t=by-az$ belong to $\mathfrak p J$, since $J$ is prime to $\mathfrak p$. In the same box there are at most $1+C_\beta V_w T(q)/p$ of them. At fixed $t$ any two solutions differ by $(ae,be)$ with $e\in J^{-1}$, since $ea,eb$ are both integral. The bound $|\sigma e|\le2B_\sigma/m_\sigma$ gives at most $1+C_\beta V_w/T(q)$ solutions by spacing. The fiber argument now proves (4), since $T(q)^2/p=O_\beta(1)$.

These same counts locate the first carry at $V_w\asymp_\beta T(q)$ as $T(q)\to\infty$. For the lower cutoff a nonzero $t\in\mathfrak pJ$ would require $C_\beta V_w T(q)\ge p$. At $t=0$ a nonzero $e\in J^{-1}$ would require $C_\beta V_w\ge T(q)$. Both are excluded for $V_w<c_\beta T(q)$ using $T(q)^2\ll_\beta p$. Above $C_\beta T(q)$ the fiber lower bound forces a nonzero carry. Thus the numerator of (2) for an arbitrary radix becomes $\log T(q)-u\log\log T(q)$.

Finally, projective reduction is injective on points of height $\le R$ whenever $2^dR^2<p$. Two distinct points reducing to the same point have nonzero determinant $ab'-a'b\in\mathfrak p JJ'$. This follows by dividing by local generators of $J$ and $J'$ at $\mathfrak p$. Its norm has upper bound $2^d R^2N(J)N(J')$ by the triangle inequality and lower bound $pN(J)N(J')$. In this range only the projective points zero and infinity can reduce to zero or infinity, respectively, since both have height one. Schanuel's theorem gives $\asymp_k R^2$ projective points of relative height $\le R$ as $R$ grows. Taking $R=c_\beta\min(V_w,\sqrt p)$ with sufficiently small $c_\beta$ yields that many distinct field radices with $K_w(q)>1$ by (4). For bounded $R$ the radix one already has a nonzero common difference. The reverse bound is immediate by counting ordered pairs of nonzero elements of $D$. Hence

~~~math
            \#\{q\in\mathbb F_p^\times:K_w(q)>1\}
                         \asymp_\beta \min(p,V_w^2).
~~~

## Multiplicative energy of the signed differences

Put $D^\times=D\setminus\{0\}$ and $m=|D^\times|$. Counting quadruples of nonzero elements with equal ratios gives

~~~math
 E_\times(D^\times)=\sum_{q\ne0}(K_w(q)-1)^2
         \asymp_\beta m^2\log(2+m)+\frac{m^4}{p}.                      \tag{5}
~~~

For $V_w\le p$ write $V=V_w$ and $R_0=\min(V,\sqrt p)$. Each radix with a nonzero common difference is the reduction of $y/z$ for two signed words with nonzero reductions. The bound on their embeddings gives $T(q)\le C_\beta V$. The field-wide bound in (4) thus places all such radices at $T(q)\le C_\beta R_0$. The number with $T(q)\le R$ is $O_\beta(R^2)$ for every $R\ge1$ by Schanuel's theorem. Summing $T(q)^{-2}$ in dyadic intervals up to $C_\beta R_0$ gives $O_\beta(\log(2+R_0))$. Squaring (4) and summing over the participating radices now gives the upper bound $O_\beta(V^2\log(2+R_0)+V^4/p)$, using $O_\beta(R_0^2)$ radices for the constant term and at most $p$ for the last term.

For the lower bound, every radix with $T(q)\le c_\beta R_0$ has $K_w(q)-1\gg_\beta V/T(q)$ by (4) for sufficiently small $c_\beta$. The number $N(R)$ of radices of height at most $R$ is $\gg_\beta R^2$ from a fixed lower cutoff through $c_\beta R_0$, by injectivity of reduction there. Partial summation, integrating $2N(R)/R^3$, therefore supplies $\gg_\beta V^2\log R_0$ when $R_0$ is large. At bounded $R_0$ the radix one supplies the $m^2$ bound directly. The exact mean of $K_w-1$ gives the other lower bound $m^4/(p-1)$ by Cauchy–Schwarz. Here $m\asymp_\beta V$ and $\log(2+R_0)\asymp\log(2+V)$ since $V\le p$. If $V_w>p$, then $m\asymp_\beta p$, and the mean lower bound and the elementary upper bound $E_\times\le m^3$ give (5).

In particular the nonzero signed differences determine $\asymp_\beta\min(p,m^2)$ distinct ratios, and Cauchy–Schwarz gives $\gg_\beta\min(p,m^2/\log(2+m))$ distinct products.

## A uniform binary exponent outside natural alternating blocks

Let $\beta>1$ be any Salem number of degree $2N$. On the $N$ inverse pairs of its conjugates the Galois group acts transitively, equivalently on the roots of its trace polynomial. Let $B$ be an inclusion-minimal nonsingleton block in this action, possibly the entire set. Put $m=|B|$ and let $P$ be the permutation group induced on $B$ by its setwise stabilizer. Then $P$ is primitive. Suppose some such block has $m=2$ or $P$ does not contain the natural alternating group on $B$. We include $m=2$ separately since $A_2$ is trivial. For every $\epsilon>0$ one has

~~~math
                           \log\beta\gg_\epsilon N^{1/2-\epsilon}.
~~~

Thus this class contains only finitely many Salem numbers below any fixed bound. In particular there is an absolute $c>0$ such that every scalar reduction $x$ of any such $\beta<\sqrt2$, at every prime $p$, has $|S_{\lceil\log_2p\rceil}(x)|\ge p^c$. The earlier reduction excludes nonalternating blocks for bounded-measure sequences and treats rational lines with possible multiplicative relations. Here the independence specific to Salem numbers gives the stronger exponent. The case of growing natural alternating blocks remains open. [Reduction to natural alternating blocks](../../research/lehmer-mahler-measure/reduction-to-natural-alternating-blocks.md) · [Independent alternating actions on all blocks](../../research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md) · [Christopoulos and McKee on the trace action](https://pure.royalholloway.ac.uk/ws/files/4543610/SalemGaloispsp.pdf#page=2)

**A small conjugacy class with many moved points.** If $P$ does not contain $A_m$, there exists $1\ne g\in P$ with at most $m^6$ conjugates in $P$, moving more than $(\sqrt m-1)/2$ points. For the class bound choose a nontrivial minimal normal subgroup $M$ of $P$. An abelian $M$ is transitive by primitivity and regular by commutativity and faithfulness, so any of its nonidentity elements has at most $m$ conjugates. Otherwise $M=T^k$ with $T$ nonabelian simple. Seress shows that $T$ has a nonidentity element whose orbit under $\operatorname{Aut}(T)$ has size less than $\nu(T)^5$, where $\nu(T)$ is its least faithful permutation degree. Place that element in a single factor. Conjugation by $P$ permutes the factors and acts between them by isomorphisms, giving at most $k\nu(T)^5$ images. Here $\nu(T)\le m$ and $k\le m$ since, for a prime $s\mid|T|$, $s^k$ divides $m!$ and $v_s(m!)\le m$. Babai's minimum-degree theorem gives the stated support bound for every nonidentity element of $P$. [Seress, proof of Lemma 6.2.24](https://www.cambridge.org/core/books/abs/permutation-group-algorithms/library-of-nearly-lineartime-algorithms/DECEE3D1055851B20A953AB09409B9D2) · [Babai's bound, Theorem 3.1 in the survey](https://link.springer.com/article/10.1007/s00013-023-01905-7)

**Independent pairs of labels.** Fix an integer $r>6$. If $m$ is sufficiently large in terms of $r$, the nontrivial cycles of $g$ contain $r$ disjoint arrows $i_j\mapsto g i_j$. Indeed a cycle of length $l\ge2$ supplies $\lfloor l/2\rfloor\ge l/3$ disjoint arrows. The ordered tuple of their $2r$ endpoints has at most $m^{r+6}$ images under $P$, since its image is determined by the conjugate of $g$ and the $r$ initial images. The translated blocks partition all $N$ labels. Allowing the target block and selecting a conjugate of $\beta$ above each trace gives a tuple of degree over $\mathbb Q$ at most

~~~math
                  2^{2r}\frac{N}{m}m^{r+6}\le 2^{2r}N^{r+6}.
~~~

Representatives from distinct inverse pairs are multiplicatively independent. For each chosen member there is a Galois automorphism sending it to $\beta$. All the other selected members then have modulus one, since none can go to $\beta$ or $\beta^{-1}$. Taking absolute values of a multiplicative relation isolates the exponent of the chosen member.

Each selected conjugate has absolute logarithmic Weil height $(\log\beta)/(2N)$. For $j$ independent entries whose joint degree over $\mathbb Q^{\rm ab}$ is $D$, Delsinne's bound gives a height product of at least $c_j/[D(\log(16D))^{\kappa_j}]$. Use $j=2r$ and the preceding joint degree bound to obtain

~~~math
            \log\beta\gg_r
             \frac{N^{1/2-3/r}}{(\log(2N))^{\kappa_{2r}/(2r)}} .
~~~

If $m$ is bounded in terms of $r$, including $m=2$, choose any two distinct labels in $B$. Their lifted joint degree is at most $4(N/m)m(m-1)=4N(m-1)$. The two-height estimate gives $\log\beta\gg_r \sqrt N/(\log(2N))^{\kappa_2/2}$. First choose $r$ so that $3/r<\epsilon$ and then absorb the power of the logarithm. This proves the claimed bound throughout the class. [Delsinne's bound in the required form, Theorem 2.1](https://iris.unito.it/retrieve/handle/2318/1944882/1212251/LacGal12.pdf#page=4)

At bounded $\beta$ the resulting degree bound also bounds the integer coefficients of the minimal polynomial, proving finiteness. For each source below $\sqrt2$ the all-prime support estimate gives $|S_{\lceil\log_2p\rceil}(x)|\gg_\beta p^{\log\beta/\log2}$. Take the minimum exponent over the finite list and reduce it to absorb the constants for large primes. At the finitely many smaller primes the set contains zero and one, giving a positive exponent there as well.
