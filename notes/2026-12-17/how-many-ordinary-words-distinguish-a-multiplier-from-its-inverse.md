# How many ordinary words distinguish a multiplier from its inverse?

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$ with $`x^2\ne1`$. Write $`A=S_n(x)`$ for all sums of subsets of $`1,x,\ldots,x^{n-1}`$. Put $`Y=|A|`$ and $`s=\ln Y/\ln p`$. Read each ordinary binary word $`W`$ as the pair $`(W(x),W(x^{-1}))`$.

Choose $`k`$ such words. Starting from their pairs and the two diagonal constants zero and one, use addition, subtraction and multiplication coordinatewise. Intermediate results can be reused. A calculation distinguishes the readings if its output has exactly one zero coordinate. The words and the calculation may depend on $`p,x`$.

**Theorem.** At every such prime and multiplier a distinguishing calculation exists with at most $`12/s`$ word inputs and $`96/s`$ binary operations. All words use the original $`n`$ positions.

Conversely, on a set of primes of relative natural density one, the following holds simultaneously for every eligible multiplier (order at least $`n`$). Allow up to $`\lfloor\sqrt{\ln p}\rfloor`$ operations. If $`s\le2/5`$, every distinguishing calculation with $`k`$ words satisfies

~~~math
                             k\ln Y\ge (1-o(1))\ln p.                    \tag{1}
~~~

The error is uniform as $`p\to\infty`$. In particular any witness on a fixed $`k`$ words proves $`Y\ge p^{\min(2/5,1/k)-o(1)}`$. For this implication the operation budget may be replaced by any prescribed $`t\ge1`$ with $`t\ln(2t)=o(\ln p)`$.

With the square-root budget, the least number $`k_*(p,x)`$ of words in a distinguishing calculation is finite at all sufficiently large primes of this set, and

~~~math
                    1-o(1)\le s k_*(p,x)\le12 \qquad (s\le2/5).
~~~

Thus an exponential lower bound uniform on a density-one set is equivalent to a uniform bound on the number of words needed to distinguish the readings there. The operation budget grows. A positive original rate would also give a bounded operation count by the construction below. The uniform word bound is open.

## Finding the words in the prime field

For $`D\subseteq\mathbb F_p`$ with at least two elements write $`R(D)=(D-D)/(D-D)`$ with nonzero denominators. Start with $`D_0=A`$. If $`R(D_i)\ne\mathbb F_p`$, it contains zero and fails to be closed under adding one. Choose $`r_i\in R(D_i)`$ with $`t_i=1+r_i\notin R(D_i)`$ and set $`D_{i+1}=D_i+t_iD_i`$. Two representations of the same output with different second coordinates would put $`t_i`$ in $`R(D_i)`$. Hence $`|D_{i+1}|=|D_i|^2`$. Each $`D_i`$ contains zero, one and $`x`$. This is the finite-field pivot argument. [Tao, pivot arguments in the sum-product theorem](https://terrytao.wordpress.com/2012/02/05/254b-notes-5-product-theorems-pivot-arguments-and-the-larsen-pink-non-concentration-inequality/)

Stop at the first $`i`$ with $`R(D_i)=\mathbb F_p`$. Such a stage exists by the exact squaring, and $`M=2^i\le1/s`$ since $`Y^M=|D_i|\le p`$. Once the earlier $`t_l`$ are available, each specified element of $`D_l`$ has a representation using at most $`2^l`$ original words and $`2(2^l-1)`$ rational operations. These are the multiplications and additions in its expansion. Computing $`t_l`$ itself uses four such elements of $`D_l`$, two differences, one division and an addition of one. Compute it only once. Over all stages before $`i`$, the additional word cost is at most $`4(M-1)`$ and the additional rational operation count is at most $`8(M-1)`$.

At the last stage, represent every $`v\in\mathbb F_p`$ by a quotient of two differences of elements of $`D_i`$. For zero and $`x`$ use their original representations as a constant and as the single-site word $`T`$. Read the chosen expressions in both coordinates. If a denominator first vanishes only in the second reading, that denominator already distinguishes the readings. Otherwise all the choices give a function $`f:\mathbb F_p\to\mathbb F_p`$ with $`f(0)=0`$ and $`f(x)=x^{-1}`$. Some adjacent residues satisfy $`f(v+1)\ne f(v)+1`$. Indeed, agreement at every adjacent pair would give $`f(v)=v`$ starting from zero.

Only those two expressions are needed. Their first readings differ by one and their second readings differ by another value. They cost at most eight elements of $`D_i`$, hence at most $`8M`$ additional words. If the argument stops at a bad denominator, the cost is smaller. The total cost is at most $`12M`$ words and $`24M`$ rational operations. Each terminal expression costs at most $`8(M-1)+3`$ operations, and two final subtractions suffice. Replace each rational register by its numerator and denominator. An addition or subtraction costs at most four polynomial operations, and a multiplication or division costs two. The numerator of the first distinguishing value has exactly one zero reading. This proves the bound of $`96M`$ polynomial operations.

## Why a short calculation forces many original sums

Use dyads $`X=2^{n-1}<p<2X`$. Outside $`o(X/\ln X)`$ primes, every eligible mark with $`Y\le p^{2/5}`$ has a reciprocal nontorsion unit $`\alpha`$ reducing to $`x`$. Its degree $`d`$ is at most $`n`$, its log Mahler measure $`H`$ is bounded, and there are $`X^{o(1)}`$ possible minimal polynomials on the dyad. The native binary endpoints at width $`n`$ have exactly the modular equality partition, hence exactly $`Y`$ possible values. The cutoff $`2/5`$ is strictly below the nonreciprocal exponent $`0.40361289`$ used in this result. [Reciprocal catalogue and faithful partition](../2026-12-16/long-dilations-of-differences-of-symmetric-binary-blocks.md#source-and-size-of-a-difference-set)

The automorphism $`\iota:\alpha\mapsto\alpha^{-1}`$ makes the second reading of a native input $`u`$ exactly $`\iota(u)`$. This remains true after each operation. The same homomorphism $`\mathbb Z[\alpha]\to\mathbb F_p`$ reduces both coordinates. A distinguishing calculation therefore has a nonzero native output $`v`$ and $`p`$ divides $`|N(v)|`$, whichever coordinate vanishes.

At a conjugate $`a`$ bound each input modulus by $`n\max(1,|a|)^{n-1}`$. If every current modulus is at most $`B\ge2`$, the next is at most $`B^2`$. Thus after $`t`$ operations,

~~~math
                    \ln |N(v)|\le 2^t\big(d\ln(2n)+nH\big).
~~~

Fix $`\eta>0`$. Test native sources and word counts with $`Y^k\le(2X)^{1-\eta}`$, using the native support size for $`Y`$. Remove unused inputs. A calculation with $`t`$ binary operations and one output uses at most $`t+1`$ distinct words because its dependency graph is connected and has at most twice as many edges as operations. Include zero-operation outputs separately. At all these counts together there are at most $`\exp(O(t\ln(2t)))`$ possible programs on labeled input slots, by choosing each operation and its two operands. For every program and source there are at most $`(2X)^{1-\eta}`$ word-value tuples in the test. The sum of log norms of all nonzero outputs tested is at most $`X^{1-\eta+o(1)}`$. At most $`X^{1-\eta+o(1)}/\ln X`$ primes on the dyad can supply any such witness. The largest gate budget on the dyad still has $`t\ln(2t)=o(\ln X)`$.

Take $`\eta\downarrow0`$ on successively later dyadic tails, keeping the excluded fraction tending to zero. This proves (1). For the square-root budget, the same catalogue gives $`s\gg1/(\ln n)^3`$ at all the slow marks. The native Shannon entropy is at most $`\ln Y`$, and subadditivity bounds it below by $`n`$ times its asymptotic rate. That rate is at least a constant times $`\min(1,H)`$. The degree-height bound gives $`H\gg(\ln n)^{-3}`$ for $`d\le n`$. Thus $`96/s<\sqrt{\ln p}`$ eventually. For $`s>2/5`$ the operation count is already bounded. [Entropy estimate at the original width](the-decoding-threshold-for-separated-ordinary-subset-sums.md#a-weighted-collision-estimate-for-all-the-blocks) · [Breuillard and Varjú, entropy and Mahler measure](https://arxiv.org/abs/1510.04043) · [Voutier, degree-height bound](https://arxiv.org/abs/1211.3110)

## A graph test with eight words

Form a graph on $`R(A)\cup\{\infty\}`$ inside the projective line over $`\mathbb F_p`$. Keep an edge when both endpoints are present and one is obtained from the other by $`z\mapsto z+1`$ or $`z\mapsto-1/z`$, with their usual values at zero and infinity. These transformations generate the action of the modular group. If the connected component of zero contains $`x`$, then on the density-one set above

~~~math
                                Y\ge p^{1/8-o(1)} .
~~~

There is no bound on the length of the connecting path. To prove this, represent each direction as $`[a-b:c-d]`$ with $`a,b,c,d\in A`$, using any representing ordinary words. Constants give zero and infinity. For $`x`$ use $`[x:1]`$, with the word $`T`$ in the numerator. If the reversed pair of homogeneous coordinates vanishes in both entries, a single nonzero forward entry gives a distinguishing calculation on two words. Otherwise the reversed coordinates give a projective value at every vertex. These readings send zero to zero and $`x`$ to $`x^{-1}`$.

If the reversed readings respect every edge along the path, they must fix its endpoint, since they fix its start and each edge map is invertible. This contradicts $`x^2\ne1`$. At the offending edge, clear its projective equality by a two-by-two determinant. It vanishes forward and is nonzero backward. The entries use at most eight original words and a bounded number of operations, independent of the path. Equation (1) proves the claim.

There is also a test using only the edges $`z\leftrightarrow z+1`$ in the finite line. If one component contains three distinct elements among $`1,x,\ldots,x^{n-1}`$, the same bound holds. Indeed, use the single-site words at those three vertices. Along an edge-respecting component through them, the reversed reading must be translation by a constant $`c`$ (a value of infinity cannot intervene). Each of the three powers would satisfy $`z^{-1}=z+c`$, which has at most two solutions. The missing finite-group statement is a reason these paths, or other bounded-word witnesses, must exist for every remaining slow multiplier.

Two variants change the exponent. On the smaller vertex set $`\{[a:b]:a,b\in A,\ (a,b)\ne(0,0)\}`$ each edge needs at most four words. A path from zero to $`x`$ there gives $`Y\ge p^{1/4-o(1)}`$.

On the original larger graph one can improve $`1/8`$ to $`1/(4\log_2 3)`$. At a reciprocal source its signed endpoints form $`D=S_n(\alpha)-S_n(\alpha)`$, a translate of the sum of the binary set with itself. The binary-to-ternary comparison gives $`|D|\le Y^{\log_2 3}`$. An edge determinant needs just four elements of $`D`$ in total, two at each vertex. Their native values determine their native inverse readings, and their norms at each conjugate satisfy the same input bound as binary words. Sieve the finitely many edge formulas over at most $`|D|^4`$ native inputs. If both reversed homogeneous coordinates vanish, the witness needs only one element of $`D`$. The proof of (1) now excludes either witness when $`Y^{4\log_2 3}\le p^{1-\eta}`$. This applies also to the three-powers test on translation components. [Binary-to-ternary comparison](../../research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md#counting-the-larger-words)

## Counting all exceptional primes at a fixed small exponent

There are absolute $`c,C,\delta_0>0`$ with the following stronger exceptional-set estimate. Fix an integer $`k\ge1`$, $`0<\delta<\delta_0`$, and an operation budget $`t\ln(2t)=o(\ln p)`$. The number of primes $`p\le X`$ having any eligible multiplier with both $`Y\le p^\delta`$ and a distinguishing calculation on at most $`k`$ words is at most

~~~math
                       X^{\,k(\delta+C e^{-c/\delta})+o(1)}.             \tag{2}
~~~

Here the little-oh is for fixed $`k,\delta`$ and budget. In particular, for each fixed $`k`$ and each $`\epsilon>0`$, some fixed positive $`\delta`$ gives $`O_\epsilon(X^\epsilon)`$ such primes, the exceptional-set scale in the published finite-field formulation. The dependence on $`k`$ is implicit when it is fixed. [Finite-field formulation, Theorem 4](https://arxiv.org/abs/1810.13363)

For this estimate use the inverse theorem valid at **every** eligible prime for sufficiently small $`g=(\ln Y)/n`$. It supplies a marked nontorsion unit $`\alpha`$ of degree $`O(n)`$, log Mahler measure $`O(g)`$, and native support size at most $`\exp(n(g+C_1e^{-c_1/g}))`$. For small enough $`\delta_0`$ the measure bound excludes nonreciprocal units by Smyth's theorem. Exact agreement of the native and modular partitions is unnecessary: every possible modular input pair is the reduction of a pair $`(u,\iota u)`$ counted in the native support. [All-prime lifting and fiber estimate (4)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

On each dyad the bounded-measure census gives only $`X^{o(1)}`$ polynomial labels of this degree. Now apply the same nonzero norm count to the full native alphabet. Each $`k`$-tuple costs at most $`X^{k(\delta+C e^{-c/\delta})}`$ choices on changing the absolute constants. The gate and norm factors remain $`X^{o(1)}`$. Summing the dyads proves (2). This argument also gives the exceptional-set statement for the modular graph path test, since a failing edge uses a bounded number of words regardless of the path length. [Bounded-measure census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

## Allowing nearly one operation per logarithmic digit of the prime

The same density-one argument gives a joint bound with an absolute constant $`C`$. For $`s\le2/5`$, every distinguishing calculation after pruning unused registers, with $`k`$ distinct word inputs and $`t`$ operations, satisfies

~~~math
 k\ln Y+(t-k+1)\ln(2t+3)+C(t+1)\ \ge\ (1-o(1))\ln p .                \tag{3}
~~~

In particular, for fixed $`k`$ and fixed $`0<\lambda<1`$, a witness using at most $`\lambda\ln p/\ln\ln p`$ operations implies $`Y\ge p^{\min(2/5,(1-\lambda)/k)-o(1)}`$. Word inputs may be reused throughout.

To count shapes, number all reachable registers and inputs on their first visit in a depth-first traversal from the output, keeping the two operands in order. Each operation has two child slots. A slot either discovers a new node or refers to one already numbered. With $`r\le2`$ used constant nodes the number of discoveries after the root is $`t+k+r-1`$, leaving $`t-k-r+1`$ references. Each discovery records one of the three operation types, the next word input, or a specified constant. At a reference one of at most $`2t+3`$ existing labels suffices. Counting extra invalid encodings can only enlarge the bound. Including the root, the log shape count is at most $`(t-k+1)\ln(2t+3)+O(t+1)`$. The log of the log-norm bound contributes another $`O(t+\ln(2n))`$ and the source count contributes $`o(\ln p)`$. For violations of (3) one need test only $`t=O(\ln p)`$ and $`k\le t+1`$, so there are polynomially many pairs of sizes on each dyad. The previous prime-divisor argument with a fixed positive margin, followed by the same diagonal choice, proves (3).
