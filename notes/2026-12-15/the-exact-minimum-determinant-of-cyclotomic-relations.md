# The exact minimum determinant of cyclotomic relations

Let $q\ge2$ and let $C_q$ consist of the coefficient vectors of integer polynomials of degree below $q$ vanishing at a primitive $`q`$th root of unity. Equip the coefficient space with its usual Euclidean metric. For a lattice $L$ of positive rank write

~~~math
     \mu(L)=\min_{0\ne U\subseteq L}\frac{\log\det U}{\mathop{\mathrm{rank}} U}.
~~~

Here $\det U$ is covolume in the real span of $U$. Let $p_1<\cdots<p_s$ be the distinct prime factors of $q$. Then

~~~math
  2\mu(C_q)=\min_{1\le j\le s}
        \frac{\displaystyle\sum_{i=1}^j\frac{\log p_i}{p_i-1}}
             {\displaystyle\prod_{i=1}^j\frac{p_i}{p_i-1}-1}
            \ \ge\ \frac12.                                        \tag{1}
~~~

This is an exact formula in every degree, independent of the exponents in $q$. The sharp lower bound over all conductors is $0.2802609550591\ldots$. It is attained when $q$ is the product of the primes through 4373. The minimizing prime prefix was certified by exact integer interval arithmetic below an explicit analytic cutoff. [Certificate for the sharp constant](the-prime-prefix-attaining-the-cyclotomic-cut-constant.md) In particular every rank-$`k`$ integral lattice of relations among **any subset** of the distinct $`q`$th roots of unity has covolume at least $e^{k/4}$. Extend its relations by zero on the unused coordinates and apply (1). For example $2\mu(C_6)=(\log2+(\log3)/2)/2$, and exactly the same answer holds for every $2^a3^b$ with $a,b\ge1$.

There is an exact prime-group version. If $x$ has order $q$ in $\mathbb F_p^\times$ and $L_{p,x,q}$ is the modular relation lattice on one full orbit, then

~~~math
         \mu(L_{p,x,q})=\min\left(\mu(C_q),\frac{\log p}{q}\right).
                                                                    \tag{2}
~~~

For any subset of this orbit of size $n$, the right side is a lower bound on the same statistic on those $n$ positions. This gives a positive uniform exponent for the ordinary binary subset count whenever $q\le A\log p$ with $A$ fixed, even when the sampled exponents are arbitrary. For example, whenever $q\le4\log p$, every choice of $n$ distinct powers has at least $\exp(n/18)$ distinct binary subset sums, for every $1\le n\le q$. If $q\le A\log p$ for another constant $A>0$, take $\delta=\min(1/4,1/A)$ in the same bound for a lattice of minimum slope $\delta$. [Direct bound from the Gaussian mass of the relation lattice](ordinary-subset-counts-from-the-minimum-determinant-of-relations.md)

## Reduction to a cut in a finite graph

At any given rank, an integer exterior product has positive integral squared norm. Hence $\mu$ is attained. Choose a minimizing sublattice of largest possible rank, saturating in the ambient relation lattice. Its rational span is invariant under cyclic shift. Indeed all cyclic shifts are isometries preserving the ambient lattice. For two minimizers, the lattice determinant inequality

~~~math
            \det(U+W)\det(U\cap W)\le\det U\det W
~~~

and the lower bound $e^{\mu k}$ in each rank $k$ force their sum to minimize as well. The zero lattice contributes one in this inequality. Maximal rank then forces identical spans. [Proof of the determinant inequality for integer lattices](when-the-optimal-prime-determinant-has-a-common-polynomial-factor.md#shifting-the-whole-minimizing-lattice)

The rational cyclic shift has characteristic and minimal polynomial $T^q-1$. Its distinct irreducible factors $\Phi_v$ occur once each for $v\mid q$. Hence an invariant rational space is the direct sum of the Fourier spaces of some set $D$ of orders $v\mid q$. For $C_q$ the set $D$ is nonempty and omits $q$. Its dimension is $k=\sum_{v\in D}\varphi(v)$. Set $B=\prod_{v\in D}\Phi_v$ and $A=(T^q-1)/B$. The squared covolume of the saturated integer lattice in this active space is

~~~math
                  \frac{q^k}{|\mathop{\mathrm{disc}} B|}
                     =|\mathop{\mathrm{Res}}(B,A)|.                \tag{3}
~~~

To verify the first expression, the orthogonal integer lattice consists precisely of the multiples of $B$ in the window, by Fourier orthogonality. The remainder matrix modulo monic $B$ begins with an identity block. The covolume squared of its integral kernel is its row Gram determinant, by complementary minors. Primitive orthogonal lattices in $\mathbb Z^q$ have the same covolume. Multiplying the remainder matrix by the square Vandermonde matrix of the roots of $B$ gives the Fourier rows on those roots. Their row Gram matrix is $q I_k$. This proves the quotient in (3). At each root of $B$ the derivative of $T^q-1$ is $B'A$ with modulus $q$. Multiplication gives the resultant identity.

Form a graph on the divisors of $q$ with vertex weight $\varphi(v)$. For each pair $v,w$ of divisors with $w/v=p_i^a$, $a\ge1$, put an edge of capacity $\varphi(v)\log p_i$. The cyclotomic resultant formula and multiplicativity express the logarithm of (3) as the sum of capacities across the cut $D$. Thus $2\mu(C_q)$ is the minimum cut capacity divided by vertex weight over nonempty sets omitting $q$. [Cyclotomic resultant formula, including order one](https://arxiv.org/abs/1611.06783)

## Computing the cut exactly

Write $a_i=p_i/(p_i-1)$, $b_i=a_i-1$ and $c_i=\log p_i$. For each nonempty subset $S$ of the prime indices define

~~~math
          R(S)=\frac{\sum_{i\in S} b_i c_i}{\prod_{i\in S}a_i-1},
                  \qquad c=\min_{S\ne\varnothing} R(S).
~~~

The divisors whose exponent is below its maximum for at least one $i\in S$ form a cut. The total weight of its complement is $W=q/\prod_{i\in S}a_i$, since the weights factor over primes and $\sum_{h=0}^e\varphi(p^h)=p^e$. Its own weight is $q-W$. The edges crossing the cut change one deficient exponent directly to its maximum. For each $i\in S$ their total capacity is $W b_i c_i$, by summing $\varphi(p_i^h)$ over all $h$ below that maximum. The cut ratio is therefore $R(S)$.

For the opposite inequality, send $c\varphi(v)$ units from each proper divisor $v$ to $q$. For a fixed order of the prime indices, raise each deficient exponent directly to its maximum, in the specified order. Consider an edge from $v$ that raises the exponent at $i$. The preceding exponents must already be full there. Summing over all their possible starting values, the load is at most $c\varphi(v)\prod_{j\ {\rm before}\ i}a_j$. It remains to choose a probability distribution on orders so that the average load respects all capacities.

For an order $\pi$ put $y_i(\pi)=b_i\prod_{j\ {\rm before}\ i}a_j$. There is a convex combination of these vectors with each coordinate at most $b_i c_i/c$. To prove it, take arbitrary weights $h_i\ge0$ and consider $\min_\pi\sum_i h_i y_i(\pi)$. An adjacent exchange shows the minimum is attained in decreasing order of the $h_i$, since placing $i$ first instead of $j$ changes the sum by a positive factor times $h_j-h_i$. The unweighted partial sum through position $k$ in this order is $\prod_{i\le k}a_i-1$, using indices relabeled in that order. By the definition of $c$, this is at most $\sum_{i\le k}b_i c_i/c$. Multiplying by $h_k-h_{k+1}\ge0$ with the last $h_{s+1}=0$ and summing proves the desired inequality in every nonnegative linear functional. Separation of the convex hull plus the nonnegative orthant now gives the claimed combination. Send the corresponding proportions of the demands on these orders. Each edge load is at most $\varphi(v)c_i$. Every cut omitting $q$ must carry at least the demand originating inside it. This proves the exact minimum over $S$.

A minimizing $S$ can be chosen as a prefix of the primes in increasing order. For $T\ne\varnothing$ write $a_T=\prod_{i\in T}a_i$. Then $`R(T\cup\{i\})`$ is the weighted average of $R(T)$ and $c_i/a_T$ with weights $a_T-1$ and $a_T b_i$. In a minimizing set $`S=T\cup\{i\}`$ we must have $c_i/a_T\le R(T)$. Replacing $i$ with any smaller omitted prime lowers this second value and increases its weight, strictly improving the average. For a singleton $`R(\{i\})=\log p_i`$, giving the same conclusion. This proves the equality in (1). For the infimum over **all** conductors, take the finite universe of all primes up to the largest member of a candidate set. Minimizing in this universe can only lower its ratio and the same replacement argument gives a prefix of all primes. Conversely each such prefix is realized by its primorial conductor.

To obtain the uniform lower bound directly, use just the increasing order in the routing construction with demand $\varphi(v)/2$. The needed inequality is

~~~math
              \prod_{p<\ell,\ p\ {\rm prime}}\frac p{p-1}
                    \le 2\log\ell\qquad(\ell\ {\rm prime}).
~~~

For $\ell\ge23$, the Rosser–Schoenfeld upper bound for the product through $\ell$ is $e^\gamma(1+1/\log^2\ell)\log\ell<2\log\ell$, since $e^\gamma<1.79$ and $\log23>3$. For $\ell=2,3,5,7,11,13,17,19$ this is a direct finite comparison. Restricting the product to primes dividing $q$ only decreases it. The resulting flow proves the lower bound in (1). [Rosser and Schoenfeld, Theorem 8, equation (3.30)](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf#page=7)

## Reduction modulo a prime and the original width

For the full modular orbit the same largest-rank minimizer has invariant rational span. In the space active at orders $D$, the saturated integer lattice consists of multiples of $A=(T^q-1)/B$ in the window, by monic division and the description of the missing Fourier components. Since $q\mid p-1$, the roots of $T^q-1$ remain distinct modulo $p$. If $q\notin D$, $A(x)=0$ and the entire lattice lies in the modular kernel. If $q\in D$, $A(x)\ne0$ and its integer lattice maps onto $\mathbb F_p$, since it contains $A$. Its intersection with the modular kernel has index $p$. The normalized log determinant is then at least $\log p/k\ge\log p/q$. Both alternatives can be attained as candidates, by a minimizer for $C_q$ and by the full modular lattice of index $p$, proving (2).

For a generator of the full multiplicative group the sampled positions can realize the list of integers $1,2,\ldots,n$, which has only $1+n(n+1)/2$ sums when $p>n(n+1)/2$. At large order the restriction to consecutive exponents in the original problem therefore matters.

At natural width $n=\lceil\log_2 p\rceil$ a stronger consequence holds for the **first $n$ consecutive powers** whenever $\mathop{\mathrm{ord}}_p x\ge n$. Write $`h_*`$ for the infimum of the log Mahler measures of nontorsion algebraic units. Then every nonzero sublattice $U$ of the modular relations has $`\log\det U\ge h_*\mathop{\mathrm{rank}}U`$. Indeed, if its normalized log determinant were below $`h_*`$, choose $t$ strictly between them. The known degree-ten example gives $`h_*<\log(6/5)<1/4`$ and $nt<(\log p)/2$ for odd primes at natural width. The rank-penalized minimum with weight $e^t$ is below $nt$, so the common-factor theorem supplies a marked irreducible unit polynomial dividing every relation of that minimizing lattice. Its normalized log determinant is below $t$. If the factor is cyclotomic of conductor $Q$, the order at the prime divides $Q$, so $Q\ge n$. Padding to length $Q$ and applying (1) gives normalized log determinant at least $1/4$, a contradiction. A nontorsion factor would have log measure below $`t<h_*`$ by the same common-factor theorem, also impossible. This removes any totient qualification on the order. The positive uniform lower bound for the nontorsion contribution is open. [Common-factor theorem](when-the-optimal-prime-determinant-has-a-common-polynomial-factor.md) · [Exact dyadic limiting value and how the ordinary subset count enters](the-ordinary-subset-sum-determinant-at-a-reducing-prime.md#the-smallest-normalized-determinant-across-primes)

## The vertex weights for a nontorsion factor

The same graph gives a finite test when a common factor $P$ has no root of unity. Let $S$ be the cyclic shift on $q$ coefficient positions, and take any monic $P\in\mathbb Z[T]$ coprime to $T^q-1$. The image $P(S)\mathbb Z^q$ is a full-rank shift-invariant lattice. Its smallest normalized log determinant is exactly

~~~math
   \min_{\varnothing\ne D\subseteq\{v:v\mid q\}}
      \frac{\tfrac12\mathop{\mathrm{cut}}(D)
             +\sum_{v\in D}\log|\mathop{\mathrm{Res}}(P,\Phi_v)|}
           {\sum_{v\in D}\varphi(v)} .
~~~

Indeed $P(S)$ is invertible over the rationals and preserves each Fourier component. Inside an active space it takes the saturated coordinate lattice onto the saturation in its image lattice. Its absolute determinant on that space is exactly the product of the indicated resultants, by its eigenvalues. The minimizing-span argument and (3) give the formula. Any integral relation in a window of length $n\le q$ that is a multiple of $P$ extends by zero to the image lattice, by performing the same polynomial multiplication before cyclic reduction.

In particular suppose a nonzero lattice of such relations has normalized log determinant $a<1/4$. For every prime $q\ge n$, the set attaining the displayed minimum must contain $q$: the only other nonempty option is $`\{1\}`$, whose cut contribution alone is $(\log q)/2>1/4$. Since every listed resultant has nonzero integer magnitude, this implies

~~~math
                  \log|\mathop{\mathrm{Res}}(P,\Phi_q)|\le qa
                         \qquad(q\ge n,\ q\ {\rm prime}).
~~~

Thus a single larger prime period violating this inequality would exclude $P$ as a common factor of that lattice. The total vertex contribution when $D$ contains all divisors is $\log|\mathop{\mathrm{Res}}(P,T^q-1)|$. A uniform lower bound for the noncyclotomic case still requires control of these resultant terms.
