# The spectral norm of XOR endpoint labels in a largest prime fiber

For an odd prime $`p`$, use the first $`n`$ powers $`a_i=x^i`$ in $`\mathbb F_p`$ and let $`T(w)=\sum_{i=0}^{n-1}w_i a_i`$ on binary words. Let $`F`$ be a nonempty fiber of $`T`$, put $`e^{-r}=|F|/2^n`$, and write $`Y`$ for the total number of distinct endpoints. For each set $`S`$ of endpoint labels, form the symmetric matrix on $`F`$

~~~math
 K_S(u,v)=|F|^{-1}{\bf1}_{\,T(u\oplus v)\in S}.
~~~

Here $`\oplus`$ adds the bits modulo two. Each single-label matrix tests which pairs in the same fiber have a prescribed endpoint for their XOR. The largest single-label operator norm lies between $`1/Y`$ and one, since summing the matrices over the labels gives the constant matrix of norm one.

Put $`s_0=\pi^2/48`$. At every odd prime there is the bound

~~~math
 \|K_S\|_{2\to2}\le |S|e^r J_p(s_0)^2,\qquad
 J_p(s)=\frac1p\sum_{k\bmod p}\exp\left(-s\sum_{i\lt n}\|ka_i/p\|^2\right). \tag{1}
~~~

The bars inside the exponential denote distance to the nearest integer. There is also an all-prime positive-growth consequence. At $`n=\lceil\log_2p\rceil`$, suppose $`\mathrm{ord}_p(x)\ge n`$ and choose a largest fiber. Let $`b`$ be the largest number of positions with distinct binary subset sums. If along a sequence of growing primes some label has norm $`\exp(-o(b))`$, then $`\liminf (\ln Y)/n\ge(\ln2)/2`$. In particular a lower bound by an inverse polynomial in $`n`$ for one such norm suffices.

Indeed the squared Hilbert–Schmidt norm of a single-label matrix is the probability of that label for two independent uniform words $`U,V`$ of $`F`$. If $`T(U)=T(V)=y`$, a label $`c`$ requires $`\sum_i a_i U_iV_i=y-c/2`$. For every fixed $`\eta\in(0,1/2)`$ the two-source intersection bound makes this probability at most $`2\exp(-c_\eta b)`$ whenever $`2r\le n(\ln2-\eta)`$ and $`p`$ is sufficiently large. The operator norm is bounded by the Hilbert–Schmidt norm. The conclusion also follows if a set of $`\exp(o(b))`$ labels has combined operator norm $`\exp(-o(b))`$, by the triangle inequality. Finally $`r\le\ln Y`$ and $`b\gg n(\ln\ln n/\ln n)^3`$ for these multipliers. [Two-source theorem and dissociated-rank estimate](xor-doubling-and-bitwise-intersections-in-an-ordinary-prime-fiber.md)

## A cycle with both the vertex and edge labels prescribed

Let $`G`$ be either the additive group $`\mathbb F_p`$ or the free abelian group $`\mathbb Z[\alpha]`$ generated additively by all powers of an algebraic unit $`\alpha`$. Denote the character group with its Haar probability by $`\widehat G`$, writing characters as taking values in $`\mathbb R/\mathbb Z`$. In the second case take $`a_i=\alpha^i`$. Define $`J_G(s)`$ by replacing the finite average in (1) with the integral over $`\widehat G`$ of $`\exp(-s\sum_i\|\chi(a_i)\|^2)`$.

Choose independent uniform binary words $`W_1,\ldots,W_l`$, indexed cyclically, for any positive multiple $`l`$ of six. The probability of prescribing all $`l`$ ordinary endpoints $`T(W_j)`$ and all $`l`$ edge endpoints $`T(W_j\oplus W_{j+1})`$ is at most $`J_G(s_0)^{2l}`$.

For the proof, Fourier invert all $`2l`$ endpoint constraints. At a single site the independent bits have independent signs $`s_v=(-1)^{W_v(i)}`$. Write the character values on $`a_i`$ as real representatives $`t_v,t_e`$ at the vertices and edges. Up to a factor of modulus one the integrand at that site is

~~~math
 {\mathbb E}\exp\left(-\pi i\left(\sum_v t_v s_v+
                              \sum_{e=vw}t_e s_v s_w\right)\right).
~~~

Representatives differing by integers give the same absolute value. Color the edges $`0,1,2,0,1,2,\ldots`$ around the cycle. The length is divisible by three, so edges of the same color are at distance at least three in the line graph. Condition on all signs off the endpoints of the selected color. The selected edges form an induced matching. Their factors now separate, each with arbitrary additional linear phases at its two endpoints. The two-by-two matrix with entries $`e^{-\pi i t_e ab}/2`$ for $`a,b\in\{-1,1\}`$ has operator norm $`\sqrt{(1+|\cos(2\pi t_e)|)/2}`$. Pair it with the two unit vectors of linear phases divided by $`\sqrt2`$. Thus the original expectation is bounded in modulus by the product of these norm bounds over the selected edges.

Color the vertices periodically with the same three colors, so same-color vertices have disjoint closed neighborhoods. First integrate the signs at the selected vertices and take an absolute value. This leaves a product of absolute cosines, one for each vertex, depending on disjoint sets of neighbor signs. Its expectation factors. For a selected vertex $`v`$ with two independent neighbor signs $`a,b`$, Cauchy–Schwarz uses the identity

~~~math
 {\mathbb E}\cos^2\!\big(\pi(t_v+t_{e_1}a+t_{e_2}b)\big)
 =\tfrac12\big(1+\cos(2\pi t_v)\cos(2\pi t_{e_1})\cos(2\pi t_{e_2})\big).
~~~

This gives the same bound $`\sqrt{(1+|\cos(2\pi t_v)|)/2}`$ for each selected vertex. For any real $`t`$ this expression equals $`\cos(\pi\|2t\|/2)\le\exp(-\pi^2\|2t\|^2/8)`$, using $`\ln\cos z\le-z^2/2`$ for $`0\le z\le\pi/4`$. Take the geometric mean of the three vertex-color and three edge-color bounds. The result is at most $`\exp(-s_0\sum_{j}\|2t_j\|^2)`$ where $`j`$ ranges over all vertices and edges. Sites are independent. Doubling the characters preserves Haar probability on each of the character groups considered, so integration gives the claimed $`2l`$th power.

For independent uniform words in $`F`$, prescribing membership of all edge labels in $`S`$ has probability exactly $`\mathrm{tr}(K_S^l)`$. Removal of the conditioning costs $`e^{lr}`$. Sum the joint probability over the $`|S|^l`$ possible edge tuples, keeping every vertex endpoint fixed. The largest absolute eigenvalue to the even power $`l`$ is at most the trace. Taking $`l`$th roots proves (1) and the same inequality with $`J_G`$ for native endpoints.

## Small-measure units and the restricted prime problem

For a native nontorsion unit with sufficiently small $`H=\ln M(\alpha)`$, the Gaussian estimate at the fixed argument $`s_0`$ gives

~~~math
                \|K_S\|_{2\to2}\le |S|\exp\big(r-2nH(1-Ce^{-c/H})\big) . \tag{2}
~~~

The constants are absolute. More generally, if each prime endpoint corresponds to at most $`e^{n\delta}`$ native endpoints of the same binary words at a reducing unit, the right side of (2) is multiplied by at most $`e^{2n\delta}`$. For each prescribed tuple of prime endpoints there are at most $`e^{2ln\delta}`$ choices of the native tuple in the cycle argument. The small-atom inverse theorem supplies such lists with $`\delta=O_\gamma(e^{-c_\gamma/s_*})`$ at natural scales $`n=\lceil\gamma\ln p\rceil`$ and order at least $`\lambda n`$, for a sufficiently small negative log peak per site $`s_*`$ and sufficiently large $`p`$ depending on $`\gamma,\lambda`$. [Gaussian estimate at fixed argument and finite-prime lists](pinned-binary-cubes-and-the-degree-term-at-width-d-over-height.md)

Write $`g=(\ln Y)/n`$ at the natural binary width. In testing for a uniform positive lower bound on $`g`$ it suffices, on the density-one prime set and in the square-root order interval, to require for a largest fiber that

~~~math
          \max_{c}\|K_{\{c\}}\|_{2\to2}\le Y^{-1+\exp(-1/\sqrt g)}.       \tag{3}
~~~

This can be imposed together with the near-maximal XOR-doubling and pinned-cube conditions already available there. In fact failure of uniform positive growth gives fixed nontorsion units of arbitrarily small positive $`H`$. For each fixed such unit, at every sufficiently large scalar reduction and natural width its entire partition of binary words agrees with the native one. The nonzero norm of a signed word nonvanishing at the unit has size at most $`n^d e^{(n-1)H}<p`$ eventually, where $`d`$ is its fixed degree. Native packing gives $`r\le\ln Y\le nH+O_\alpha(\ln(2n))`$ for every largest fiber. The native peak bound gives $`g\ge H/2`$ at sufficiently small $`H`$. Thus (2) gives (3) for all sufficiently large such reductions: the relative exponent loss is $`O(e^{-c/H})+o_\alpha(1)`$, strictly smaller than $`\exp(-1/\sqrt g)`$ when $`H`$ is chosen small and then the prime large. A positive proportion of primes in every sufficiently large dyad realizes such a reduction of order between $`\sqrt p`$ and $`(p-1)/2`$. Taking $`H`$ below a proposed restricted growth exponent contradicts that lower bound on the stated density-one set. [Fixed-unit comparisons and positive-proportion transfer](xor-doubling-and-bitwise-intersections-in-an-ordinary-prime-fiber.md#a-restricted-case-sufficient-for-the-full-growth-bound)

For nonempty $`A,B\subset F`$ let $`S`$ contain the XOR labels on $`A\times B`$. Testing $`K_S`$ on the two subset indicators and summing (3) over its singleton matrices gives

~~~math
              |S|\ge Y^{1-\exp(-1/\sqrt g)}
                          \frac{\sqrt{|A||B|}}{|F|}.
~~~

This applies to every rectangle inside one fiber, including subsets chosen after all endpoint labels are known. A uniform positive lower bound for $`g`$ on the inputs satisfying (3) remains open.
