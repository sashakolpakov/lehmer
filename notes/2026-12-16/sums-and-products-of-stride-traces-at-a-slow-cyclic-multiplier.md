# Sums and products of stride traces at a slow cyclic multiplier

Let $`p`$ be an odd prime, $`n=\lceil\log_2 p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Let $`Y_n`$ count the distinct subset sums of $`1,x,\ldots,x^{n-1}`$ and put $`g=(\log Y_n)/n`$. For $`j\ge0`$ put $`t_j=x^j+x^{-j}`$, including $`t_0=2`$. Logarithms without a subscript are natural.

There is an absolute constant $`K`$ with the following property. If $`n\ge256`$ and $`Y_n\le e^{n/55}`$, take **any** set $`I\subseteq[0,\lfloor15n/2\rfloor]`$ of $`m`$ integral strides and write $`T=\{t_j:j\in I\}`$. Then $`|T|=m`$ and

~~~math
   |T+T|\ge\binom{m+1}{2}-K,\qquad
   |T T|\ge\binom{m+1}{2}-K.                                      \tag{1}
~~~

Both operations allow repeated entries. Deleting at most $`2K`$ indices makes every unordered pair sum and every unordered pair product unique. For sums alone one may take $`I\subseteq[0,15n]`$. In particular, excess collisions for either operation force more than $`e^{n/55}`$ ordinary binary endpoints at that very prime and multiplier. One can take $`K=56^{4\cdot7^4\cdot15}`$.

For any fixed $`k\ge2`$ and $`C>0`$ there is $`c(k,C)>0`$ such that at all sufficiently large primes, $`g\le c(k,C)`$ gives, for every $`m`$-element $`I\subseteq[0,Cn]`$,

~~~math
  |kT|\ge\binom{m+k-1}{k}-O_k(m^{k-2}).                          \tag{2}
~~~

Here $`kT`$ consists of sums of $`k`$ entries with repetition. All constants in the counting argument are independent of the dimension of an algebraic lift. The estimates apply simultaneously to arbitrarily selected subsets of the stride window.

## Lifting the trace readings at the given prime

If $`n\ge256`$ and $`g\le1/55`$, there is a monic irreducible reciprocal polynomial $`P`$ with a nontorsion unit root $`\alpha`$, with $`P(x)=0\bmod p`$, degree $`d\le(\log p)/12`$ and $`H=\log M(P)<3/160`$. A sum of signed powers of $`x`$ in $`[-M,M]`$ with at most $`w`$ terms, counted with multiplicity, lifts to the same equality at $`\alpha`$ whenever

~~~math
                    d\log w+2MH<\log p.                             \tag{3}
~~~

Indeed, multiply the Laurent polynomial by $`X^M`$. Unless $`P`$ divides the resulting polynomial, their nonzero integer resultant is a multiple of $`p`$ of absolute value at most $`w^d e^{2MH}`$. For $`w=8`$ and $`M\le15n`$, inequality (3) follows from $`\log p\ge(n-1)\log2`$ and $`\log(8)/12+(90/160)\,256/(255\log2)<1`$. As $`g\to0`$ one may choose $`H\le g+O(e^{-c/g})`$ and $`d/n=O(g/\log(1/g))`$. Hence (3) holds for every fixed $`w`$ and $`M\le Cn`$ when $`g`$ is sufficiently small. In fact for fixed $`w`$ it holds along any such sequence through $`M\le ((\log2)/2-\eta)n/g`$ for each fixed $`0<\eta<(\log2)/2`$. [Explicit inverse estimates](four-odd-coefficients-and-binary-growth-at-the-original-prime.md#applying-the-criterion-at-the-given-prime) · [Simultaneous bounds on degree and measure](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

Write $`u_j=\alpha^j+\alpha^{-j}`$. These readings are distinct on all nonnegative indices. Indeed $`u_i=u_j`$ implies $`\alpha^{i-j}=1`$ or $`\alpha^{i+j}=1`$, since the two roots of $`Z^2-u_iZ+1`$ are $`\alpha^i,\alpha^{-i}`$. Thus (3) with $`w\ge4`$ also gives injectivity of the modular trace readings in the specified window.

## A uniform bound for all exceptional pairs

Suppose $`u_a+u_b=u_c+u_e`$ for two different unordered pairs. Canceling a shared index would give two identical readings, so the two sides have disjoint index supports. Expand into eight signed powers of $`\alpha`$ and keep all eight labeled positions, also when $`a=b`$, $`c=e`$, or a stride is zero. No two terms are opposites. Equal exponents on opposite sides would require a shared index, and a nonzero power of $`\alpha`$ cannot be $`-1`$.

Any vanishing subsum of these signed powers has length at least five. In fact, the reciprocal embedding $`\alpha\mapsto\alpha^{-1}`$ sends each signed term $`v_i`$ to $`v_i^{-1}`$. Length one is impossible, and length two would give opposites. For three terms the elementary symmetric functions $`e_1,e_2`$ vanish, so all three cubes coincide. A quotient of two signed powers can be a root of unity only if their exponents agree, in which case their quotient is $`1`$ or $`-1`$. Equal cubes would therefore force all three terms equal, contradicting their vanishing sum. For four terms $`e_1=e_3=0`$ and $`\prod_i(Z-v_i)`$ is even, forcing an opposite pair. These arguments also cover repetitions. A proper vanishing subsum of the eight terms would leave another nonempty vanishing subsum, one of the two having length at most four. Thus the eight-term equation is nondegenerate.

Fix the labels in the order $`a,-a,b,-b,c,-c,e,-e`$ with signs $`+,+,+,+,-,-,-,-`$. Divide by minus the last signed term and transfer that term to the right. The seven resulting signed powers form a nondegenerate solution of $`z_1+\cdots+z_7=1`$ in $`\langle-1,\alpha\rangle^7`$, a group of rank seven. The number of ordered solutions is at most $`K`$. Moreover the normalized solution determines each original index: include the normalized eighth term $`-1`$ and divide the two entries carrying exponents $`j,-j`$ to recover $`\alpha^{2j}`$. This pins the common translation of all eight exponents even when an index is zero. The total number of exceptional **ordered** quadruples over the entire nonnegative sequence is at most $`K`$. [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27)

Thus the excess of the ordered additive energy over $`2m^2-m`$ is at most $`K`$. The sumset deficit is at most the number of distinct pairs of colliding unordered pairs, hence at most $`K`$. For products use

~~~math
              t_a t_b=t_{a+b}+t_{|a-b|}.                              \tag{4}
~~~

The map $`\{a,b\}\mapsto\{a+b,|a-b|\}`$ is injective on nonnegative index pairs: the larger output and the smaller output recover the larger input by their half-sum and the smaller input by their half-difference. The two output indices are at most $`15n`$ for the product window in (1). Thus the number of pairs of colliding unordered product representations is also at most $`K`$, and the excess of the ordered multiplicative energy over $`2m^2-m`$ is at most $`8K`$. Deleting one input index per exceptional pair of representations, over both operations, proves the simultaneous deletion assertion. More generally, every equality $`t_a t_b=t_i+t_j`$ in these windows comes from (4) apart from at most $`K`$ exceptions when the input pairs on each side are unordered.

## Higher sums and the number of free exponent translations

Consider two equal-size multisets of $`h`$ indices, with disjoint supports, giving equal sums at $`\alpha`$. Their $`4h`$ signed powers break into inclusion-minimal vanishing subsums. Every block has at least five positions by the opposite-pair argument above. For a given partition, the exponent differences inside each block belong to a bounded list: normalize one term as in the pair proof and apply the unit-equation theorem to the other terms. Once these differences are fixed, each exponent in a block $`v`$ has the form $`s_v+c_i`$ for a single unknown integer $`s_v`$ and specified integers $`c_i`$.

Join the blocks containing the two occurrences $`j,-j`$ of each labeled trace by an edge, allowing loops and parallel edges. This constrains $`s_v+s_w`$ to a fixed integer. On a connected component all translations are determined by one translation at a chosen vertex. An odd cycle (including a loop) pins that translation as well. A bipartite component has at least two vertices because every vertex has positive degree. It therefore contains at least ten positions. Its free translation has at most $`2m`$ possibilities since any one signed exponent must lie in $`I\cup(-I)`$. There are at most $`\lfloor2h/5\rfloor`$ such components.

Consequently the number of ordered disjoint equal-sum pairs is at most

~~~math
         \exp\!\big(C_1h^5\log(2h)\big) (2m)^{\lfloor2h/5\rfloor}       \tag{5}
~~~

for an absolute $`C_1`$. In detail the partition count is at most $`(4h)^{4h}`$. A block of $`b`$ terms contributes at most $`(8(b-1))^{4(b-1)^4(2b-1)}`$ normalized solutions. Their product has logarithm $`O(h^5\log(2h))`$ since $`\sum b=4h`$. The calculation applies to disjoint supports with arbitrary internal multiplicities.

Cancel the $`k-h`$ common entries of two colliding $`k`$-multisets. A nontrivial collision leaves $`2\le h\le k`$. There are $`O_k(m^{k-h})`$ choices for the common multiset. Since $`k-h+\lfloor2h/5\rfloor\le k-2`$, summing (5) proves (2), using (3) with $`w=4k`$ to transfer the count. In particular excess above the $`O_k(m^{k-2})`$ deficit forces positive exponential ordinary binary growth at the original multiplier.

One can also let $`k`$ grow. Suppose $`m\to\infty`$, $`k^4\log(2k)=o(\log m)`$, and (3) holds with $`w=4k`$ and $`M=\max I`$. Then a uniform random $`k`$-element subset of $`I`$ has probability $`1-o(1)`$ of giving a sum unique even among all $`k`$-multisets. Indeed, on cancellation the residual side of the sampled subset has $`h`$ distinct entries. The probability of containing any specified such side is at most $`(k/m)^h`$. Multiplying by (5) and summing over $`h`$ bounds the ambiguity probability by $`\sum_{h=2}^k m^{-3h/5+o(h)}=o(1)`$ with a uniform $`o(h)`$ in the exponent. Along $`g\to0`$, a sufficient choice is $`M\le Cn`$, $`k^4\log(2k)=o(\log m)`$ and $`g\log(4k)=o(\log(1/g))`$.

The sparse-stride test also involves sums of traces with integer coefficients of size as large as $`\lceil 2^D p^{b/D}\rceil`$. The pair bounds settle the unit-coefficient pair comparisons on all its stride windows at once. Extending them to that coefficient range is the remaining obstacle to full box injectivity. [The coefficient range in the sparse-stride criterion](sparse-strides-that-detect-every-small-measure-polynomial-of-bounded-degree.md#a-test-using-only-symmetric-pairs-of-powers)
