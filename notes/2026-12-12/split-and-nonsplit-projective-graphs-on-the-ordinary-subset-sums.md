# Split and nonsplit projective graphs on the ordinary subset sums

Let $A\subseteq\mathbb F_p$ for an odd prime $p$. A graph on $A$ may use multipliers after moving *both* fixed points of the multiplicative group, even to conjugate points over $\mathbb F_{p^2}$. It can also use translations in a reciprocal coordinate. The following many-target estimate prevents an exceptional affine symmetry of $A$ from contributing the entire spectral bound.

## How many different large product fibers an eigenvector forces

In any finite abelian group $G$, write $r(t)$ for the number of ordered pairs from $B\subseteq G$ with product $t$. Take $k\ge1$ directions with distinct subset products, and let $\rho$ be the largest eigenvalue of their symmetric averaging operator compressed to $B$. Set
```math
 J(v)=\tfrac12((1+v)\log(1+v)+(1-v)\log(1-v)),\qquad
 L=\exp(kJ(\rho))\ge\exp(k\rho^2/2).
```
Extend the nonincreasing rearrangement $r_1\ge r_2\ge\cdots$ by zeros. For every $j\ge1$,
```math
                    r_j\ge L-j+1 .
```
In particular, deleting any $s$ products from consideration costs at most $s$ in the lower bound on the largest remaining multiplicity.

Take a nonnegative normalized top eigenvector $f$ extended by zero. Write $a_i=\sum_u f(u)f(uz_i)$ for its correlations, so $k^{-1}\sum_i a_i=\rho$. On the character group with uniform probability put $F=|\widehat f|^2$, where the transform uses the unnormalized sum. Then $\int F=1$ and $\int F\Re\chi(z_i)=a_i$. For completeness the positive product $R=\prod_i(1+s_i\Re\chi(z_i))$ has integral one for $0\le s_i<1$ by dissociation. Relative entropy gives $\int F\log F\ge\int F\log R$. Bounding each log factor below by its chord on $[-1,1]$ and optimizing at $s_i=a_i$ gives $\int F\log F\ge\sum_i J(a_i)\ge kJ(\rho)$, with a limit if $a_i=1$. Jensen under the probability $F$ gives $\int F^2\ge L$. Parseval now gives
```math
 L\le\sum_t c_t^2,\qquad c_t=\sum_u f(u)f(t/u).
```
Put $w_t=\sum_u f(u)^2f(t/u)^2$, so $\sum_t w_t=1$. By two applications of Cauchy–Schwarz, $c_t^2\le1$ and $c_t^2\le r(t)w_t$. After deleting the $j-1$ products of largest multiplicity, the deleted terms contribute at most $j-1$ and all the others together contribute at most $r_j$. This proves the assertion. In fact the linearly interpolated partial sum of $1/r_j$ up to index $L$ is at most one. Indeed $\sum_{r(t)>0} c_t^2/r(t)\le1$ and each $c_t^2\le1$, so allocating total weight $L$ first to largest $r(t)$ minimizes this reciprocal sum. [One-step Cayley graph and its compression](a-multiplicative-cayley-graph-test-for-large-ordinary-product-fibers.md)

## Coordinates and the one exceptional reflection

Choose any of the following coordinates on the projective line. Only the indicated images of ordinary endpoints are graph vertices.

- For distinct $a,b\in\mathbb F_p$ take $w(u)=(u-a)/(u-b)$, delete $a,b$ from $A$, and use $G=\mathbb F_p^\times$.
- For $a\in\mathbb F_{p^2}\setminus\mathbb F_p$ take $b=a^p$ and the same formula. It bijects $\mathbb P^1(\mathbb F_p)$ with the group $G$ of norm-one elements of $\mathbb F_{p^2}^\times$. Indeed $w^p=w^{-1}$, and the injective projective map takes all $p+1$ points into that group of order $p+1$.
- If one split fixed point is infinity, use $w(u)=u-a$ on $`A\setminus\{a\}`$ in $G=\mathbb F_p^\times$.
- For a finite $a$, use $w(u)=1/(u-a)$ on $`A\setminus\{a\}`$ with the *additive* group $G=\mathbb F_p$. Here use distinct subset sums of the directions.

In each case set $B=w(A)$ after the specified deletions. In the multiplicative cases each product $t$ yields the involution $g_t=w^{-1}\circ(z\mapsto t/z)\circ w$; in the additive case each sum $t$ yields $g_t=w^{-1}\circ(z\mapsto t-z)\circ w$. These are distinct projectivities defined over $\mathbb F_p$. In the nonsplit case Frobenius in the $w$ coordinate acts by reciprocal on the rational points, and $t^p=t^{-1}$; equivalently the projectivity permutes $\mathbb P^1(\mathbb F_p)$ and is determined by three rational images. The number of matched pairs is $r(t)\le |A\cap g_t A|$. For two finite multiplicative fixed points $w(\infty)=1$, so precisely $t=1$ gives an affine involution. In ordinary coordinates this is $u\mapsto a+b-u$. The coordinate $w=u-a$ has no affine involution among the $g_t$. In the additive reciprocal coordinate $w(\infty)=0$, so precisely $t=0$ is exceptional. Since one affine involution can already preserve the whole ordinary endpoint set by reflecting each word to its complement, removing this candidate matters.

Consequently the $j$-th largest multiplicity among the *nonaffine* reflections in any one such family is at least $L-j$, extending by zeros. For instance, when $L\ge4$, at least $\lfloor L/2\rfloor$ different nonaffine involutions each match at least $L/2$ endpoints. This allows the coordinate and the graph directions to depend arbitrarily on $p$ and $A$.

These coordinates exhaust the large commuting families of projective directions on $\mathbb P^1(\mathbb F_p)$, except for ordinary translations fixing infinity. Indeed, if an abelian subgroup contains an element of order greater than two with two distinct eigenlines over $\mathbb F_{p^2}$, every element commuting with it preserves those eigenlines individually. Interchanging them would invert its eigenvalue ratio. The ratio coordinate gives precisely the split or nonsplit multiplication above. If the element has just one eigenline then it is conjugate to a nonzero translation. A projectivity commuting with this translation must fix its unique fixed point and, in that chart, have slope one. If every element has order at most two, take any nonidentity involution and its two eigenlines. Its centralizer acts on the unordered pair. The part fixing the two lines individually lies in a cyclic torus and has at most two elements in a subgroup of exponent two; the quotient on the two lines has order at most two. Thus such an abelian group has at most four elements, while three dissociated directions already require eight. Even commutation of two directions can be tested on just three distinct points, since projectivities agreeing there coincide everywhere.

## A sharper arithmetic upper bound for all nonaffine involutions

Fix a nontorsion algebraic unit $\beta$ with $H=\log M(\beta)>0$ and $3H<\log2$. For every sufficiently large degree-one reduction $x$ of this source at $p$, take $n=\lfloor\log_2p\rfloor$ and let $A$ be the set of ordinary binary sums of the first $n$ powers of $x$. Simultaneously for every nonaffine involution $`g\in\mathop{\mathrm{PGL}}_2(\mathbb F_p)`$,
```math
   \log\max(1,|A\cap gA|)\le (2\log2+o_\beta(1))\frac{nH}{\log n}.
```
Every nonaffine involution has a trace-zero representative with nonzero lower-left entry; after scaling, its matched finite points $u,v$ obey $uv-a(u+v)+c=0$. When there are fewer than two different unordered matched pairs, the bound is immediate. Otherwise choose two. In the residue field their sums $s_1,s_2$ are distinct: equality of sums would give equality of products by the displayed relation and hence equality of the unordered pairs. Every endpoint has a unique arithmetic lift as a field element among the ordinary sums, by the degree-one norm comparison. For the two chosen pairs and any further matched pair use these lifts, putting $s_i=u_i+v_i$ and $h_i=u_i v_i$. The determinant of three rows $(1,s_i,h_i)$ vanishes modulo the prime and is of total degree three in the endpoints. Its absolute norm is at most $(12n^3)^{[K:\mathbb Q]}e^{3(n-1)H}$ for $K=\mathbb Q(\beta)$, by bounding each word at each embedding by $n\max(1,|\beta_v|^{n-1})$. This is less than $p$ eventually. Thus it vanishes in $K$ as well.

Put $d=s_1-s_2$, $e=h_1-h_2$ and $f=s_2h_1-s_1h_2$. Every pair now satisfies
```math
 (du-e)(dv-e)=e^2-df
        =(u_1-u_2)(u_1-v_2)(v_1-u_2)(v_1-v_2).
```
The two different unordered pairs cannot share an endpoint, since a projectivity is a bijection and an involution. The right side is therefore nonzero even modulo the prime, and $d$ is nonzero. Its absolute norm is at most $(16n^4)^{[K:\mathbb Q]}e^{4(n-1)H}$. After dividing both factor ideals by $\gcd((d),(e))$, the common divisor of any two first-factor ideals divides the difference of their ordinary endpoints. The same holds on the second side. The divisor allocation estimate applied with difference log norm budget $(n-1)H+[K:\mathbb Q]\log(2n)$ gives the claimed coefficient $2\log2$. This also gives the coefficient $2\log2$ for all nonaffine maps when $4H<\log2$. [Divisor allocation bound and its determinant-dependent refinement](how-the-common-divisors-of-two-matches-bound-all-projective-overlaps.md)

It follows that Lehmer is equivalent to finding absolute $a_0,b_0>0$ such that for all sufficiently large primes and all $x$ of order above $p^{1/3}$, the ordinary width-$`n`$ subset sums either satisfy $|A|\ge e^{a_0 n}$ or support one of the graphs above with $kJ(\rho)\ge b_0n/\log n$. The forward implication is the ordinary all-prime support criterion. For the converse, failure of Lehmer would supply a fixed nontorsion unit of arbitrarily small $H$ and arbitrarily large degree-one reductions with the stated high order. At those reductions $|A|\le\exp(nH+O_\beta(\log n))$, while the involution bound gives $kJ(\rho)\le(2\log2+o_\beta(1))nH/\log n$ in *every* permitted coordinate. Choosing $H<\min(a_0,b_0/(2\log2),(\log2)/3)$ contradicts the dichotomy. The uniform lower bound over slow marks remains open. [High-order reductions and the ordinary criterion](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#a-finite-target-for-the-full-gap)
