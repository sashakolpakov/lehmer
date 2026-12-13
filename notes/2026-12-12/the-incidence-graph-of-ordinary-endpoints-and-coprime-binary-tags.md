# The incidence graph of ordinary endpoints and coprime binary factors

Let $A$ be the nonzero binary subset sums of the first $n$ powers of $x\in\mathbb F_p^\times$. Take $k\ge2$ binary polynomials $F_1,\ldots,F_k$ of degree less than $n$, pairwise coprime in $\mathbb Q[T]$, whose distinct evaluations $\gamma_i=F_i(x)$ belong to $A$. Suppose $2\le q_0\le F_i(1)\le q_1$. On $A$, choose ordered $i\ne j$ uniformly, move by $\gamma_i/\gamma_j$, and kill an exit. Distinct choices of the pair are allowed to yield the same direction. Let $\rho$ be the top eigenvalue. One nonzero $t$ has at least
```math
  1+(k-1)\rho
```
ordinary ordered factorizations $t=\gamma_i u$, $u\in A$. For any choice of word representatives $W_u$ for the endpoints $u$, at least
```math
          \big(1+(k-1)\rho\big)\frac{\log q_0}{\log(nq_1)}
```
different integer polynomial products $F_i(T)W_{t/\gamma_i}(T)$ occur at the same target. This assertion fixes the representatives of the first factors to be the selected tags; the second factors may use any section. In particular a spectral estimate above the simple logarithmic threshold forces distinct formal products there.

Form the rectangular incidence matrix $L$ with rows $u\in A$ and columns $t\in \Gamma A$, where $`\Gamma=\{\gamma_1,\ldots,\gamma_k\}`$, putting a one where $t/u\in\Gamma$. Each row has $k$ ones. The diagonal of $`LL^*`$ is $k$; off diagonal, its entries count the common columns for two endpoints. The averaging matrix is $`(LL^*-kI)/(k(k-1))`$. If the greatest column degree is $M$, the row and column norm bound gives $`k+k(k-1)\rho=\|L\|^2\le kM`$. At such a column every tag gives a distinct endpoint pair. Each fixed formal product $V$ realized by these pairs is divisible by all its incident monic tags in $\mathbb Z[T]$, and hence by their product, by coprimality and monic polynomial division. At $T=1$ each factor is at least $q_0$, while $V(1)\le nq_1$ is a positive integer. Thus at most $\log(nq_1)/\log q_0$ of the tag pairs can have the same formal product. This proves the two claims. It also bounds the walk in any situation where each column is exhausted by at most $J$ formal product polynomials, giving
```math
          \rho\le\frac{J\log(nq_1)/\log q_0-1}{k-1}.
```

For the raw symmetric walk using multiplication and division by the individual $\gamma_i$, write $\rho_0$ for its top eigenvalue. An analogous bound gives at least $k\rho_0^2$ tagged factorizations at a *target in $A$*. Indeed the oriented adjacency from $u$ to $u\gamma_i$ has maximum outdegree at most $k$ and greatest indegree $M'$. Its symmetric average has norm at most $\sqrt{M'/k}$. The same divisor-at-one estimate gives $k\rho_0^2\log(q_0)/\log(nq_1)$ different formal products at that endpoint. If only edges satisfying $F_iW_u=W_{u\gamma_i}$ are kept, then $M'\le\log n/\log q_0$ and the formal part has norm at most $\sqrt{(\log n)/(k\log q_0)}$.

## A family available at every high-order mark

At every sufficiently large prime take $n=\lfloor\log_2p\rfloor$ and a multiplier of order greater than $p^{1/3}$. For $b=\lceil\log_2 n\rceil$ choose a free binary stride $h$ for width $b+1$, with $hb<n$. Take as tags $F(T)=f(T^h)$ for the binary coefficient lifts $f$ of monic degree-$`b`$ irreducibles over $\mathbb F_2$ having at least $b/4$ nonzero coefficients. The usual count of irreducibles is asymptotic to $2^b/b$ by Möbius inversion, and the total number of binary polynomials with fewer than $b/4$ nonzero coefficients is at most $2^{(1-\delta)b}$ for an absolute $\delta>0$ by the binomial entropy bound. Thus $k\asymp n/\log n$. Each polynomial has constant term one. The endpoint evaluations are distinct and nonzero by the free stride. The different lifts are coprime over $\mathbb Q$ by reduction modulo two, and substitution of $T^h$ preserves the absence of common complex roots. We may therefore take $q_0=b/4$ and $q_1=b+1$. The average on the resulting ratios is always the incidence walk above, regardless of any extra coincidences in the evaluation of ratios. [Free binary strides](../../solved-conjectures/research/lehmer-mahler-measure/one-stride-for-independent-binary-choices-in-a-prime-cycle.md)

The formal-product count divided by the number of tagged factorizations thus loses a factor only of order $(\log n)/(\log\log n)$ in this graph. For comparison, for arbitrary ordinary factors of width $n$ the known uniform loss from one formal product can be as large in the available upper bound as $\exp(O(\sqrt n))$. The smaller loss here comes from requiring one factor to be a member of the prescribed coprime set. Making the incidence walk produce an absolute $\exp(cn/\log n)$ number of ordinary factorizations remains open; with only polynomially many tags this example itself has at most $k$ tagged choices per target.

## A two-site family with a constant formal multiplicity bound

There is a larger family defined directly in the ordinary word, with a bounded loss in counting different formal products. Fix $n=\lfloor\log_2p\rfloor$ and a multiplier of order above $p^{1/3}$. In $n/4\le j<n/2$ select all indices with $\varphi(j)\ge c n$ for a sufficiently small absolute $c>0$. There are $k\asymp n$ such indices. Indeed
```math
  \sum_{j\le N}j/\varphi(j)
       \le N\prod_{q\ {\rm prime}}(1+1/(q(q-1)))=O(N),
```
by expanding the finite prime factors of $j/\varphi(j)$. Thus at most $O(cn)$ indices in the interval can have $\varphi(j)<cn$. Put $F_j=1+T^j$. Their reductions $1+x^j$ are distinct and nonzero by the order bound. Each $F_j$ has the monic factor $\Phi_{2j}$, of degree $\varphi(2j)\ge\varphi(j)\ge cn$. These marked factors are distinct irreducibles. Any fixed polynomial product of two width-$`n`$ binary words has degree at most $2n-2$, so at most $2/c$ different tags can occur as its first factor. This estimate uses marked irreducible degree and works even though two tags might share smaller factors.

Use the ordered-pair ratio walk and its top eigenvalue $\rho$ for this family. At one nonzero target at least $1+(k-1)\rho$ tagged endpoint pairs give at least $(c/2)(1+(k-1)\rho)$ distinct full integer polynomial products, with the two-site words as the tag representatives. Moreover
```math
                     \Gamma A_{\lfloor n/2\rfloor}
                       \subseteq (A\cup\{0\})+(A\cup\{0\}) .
```
This tests a linear number of genuine ordinary multiplication directions using two-site words. A growing lower bound for $n\rho$ on this packet forces a growing number of different formal products. The estimate alone supplies no such lower bound at every slow mark.

## What containment in an additive sumset would give

The ratios can also be used with a prescribed subset $B\subset A$ as the test-vector support. If each tag has at most $s$ occupied sites in the first $j$ positions, and $B\subseteq A_{n-j+1}$, then
```math
                   \Gamma B\subseteq s(A\cup\{0\}).
```
Indeed multiplication shifts a single realizing binary word for $u\in B$ by each occupied tag position, and every resulting word fits in the original width. Thus there is a target with at least $`k|B|/|s(A\cup\{0\})|`$ tagged factorizations. With the unit vector uniform on $B$, Cauchy–Schwarz on the columns of $L$ gives the accompanying spectral bound
```math
     \rho\ge \frac{k |B|/|\Gamma B|-1}{k-1}.
```
This supplies an explicit test using actual endpoints whenever the measured additive or mixed product set is sufficiently small. The upper bound on ordinary binary support alone does not give the required bound on these cardinalities by this argument.

## A source obstruction for all two-site tags in the last half of the prefix

Even using every $n/4\le j<n/2$ gives boundedly many tagged factorizations of any one target at a fixed small arithmetic source. Fix a nontorsion algebraic unit $\beta$, with $H=\log M(\beta)>0$ and $K=\mathbb Q(\beta)$. Write $U_j=1+\beta^j$ and let $A_n$ be the nonzero ordinary endpoints. The maximum number of these different tags in one product $U_j u$, $u\in A_n$, is bounded by an absolute constant for all sufficiently large $n$ at the fixed source. Consequently their ordered-pair ratio walk has $\rho\asymp 1/n$. The lower bound holds at every mark where the tags are distinct, since on their own $k$ vertices each ordered pair of different tags gives one step between its entries. The same bounds apply in every sufficiently large degree-one prime reduction at natural width if $3H/2<\log2$.

In fact $\log|N U_j|=jH+O_\beta(\log(2j))$. For an expanding embedding this follows by factoring out $\beta_v^j$; at a contracting embedding the term is bounded. At a neutral conjugate $z$, which is algebraic and nontorsion, the fixed-number logarithm bound gives $|1-z^{2j}|\gg_z (2j)^{-C_z}$. Division by $|1-z^j|\le2$ suffices; the corresponding upper bound is two. [Stewart, logarithm estimates for cyclotomic values](https://uwaterloo.ca/pure-mathematics/sites/default/files/uploads/documents/aa155-4-05.pdf)

The common ideal divisor of $(U_i)$ and $(U_j)$ divides $(\beta^{2\gcd(i,j)}-1)$: each original ideal divides the corresponding $\beta^{2i}-1$ or $\beta^{2j}-1$, and the Euclidean algorithm on the exponents gives the gcd ideal of the latter two. Its log norm is at most $2H\gcd(i,j)+[K:\mathbb Q]\log 2$. Fix $R=1000$. A given index $i$ has at most $R^2$ neighbors $j$ in this range with $\gcd(i,j)>n/R$, since both numerator and denominator of the reduced fraction $j/i$ then are at most $R$. From more than $10(R^2+1)$ labels at any target one can select ten with pairwise gcd at most $n/R$. The ideal least common multiple of their tags has log norm at least the sum of the ten individual log norms less the sum of the 45 pairwise gcd log norms. This follows one prime at a time from the analogous inequality for the maximum of ten valuations. The result is at least $(10/4-90/R)nH-O_\beta(\log n)$. But this ideal divides the common product ideal, whose log norm is at most $(3/2)nH+O_\beta(\log n)$ by the ordinary word bound. This contradiction proves the assertion. The same selection argument on polynomial degrees gives an absolute formal multiplicity bound for the entire unfiltered interval too, using $\gcd(1+T^i,1+T^j)\mid T^{2\gcd(i,j)}-1$.

At a reducing prime, a comparison $U_i u=U_j v$ has degree below $3n/2$ in the original power. Its archimedean norm bound if nonzero is at most $\exp((3/2)nH+O_\beta(\log n))$, so every such equality lifts in the stated range. The tag count, the endpoint set and the incidence graph therefore transfer. The small-source obstruction concerns the chosen tags individually: there are fixed Salem sources where the same $A_n$ supports ordinary product multiplicity exponential on the $n/\log n$ scale. [Sharp ordinary product count](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md)
