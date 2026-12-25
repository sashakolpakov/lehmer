# Simultaneous recovery from shorter prime periods

## Reading several periods on the same word

Use the [minimizing input and signed return](recovering-the-signed-positions-from-a-growing-number-of-residue-sums.md#recovery-for-every-selection-from-one-return) under failure of uniform exponential growth. In particular $n$ is the bit length of the prime $p$, $x$ the minimizing multiplier,

~~~math
       S=\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,\qquad
              s=S/n\to0,\qquad L=\ln(1/s).
~~~

Take $m/S\to t\in(0,\infty)$ with $m$ even. Let $P$ be the law of $m$ independent uniform positions in $[0,n)$ drawn with replacement, half assigned each sign, conditional on the total signed sum of their powers being zero. For a selection $G$ of slots, write $N^\pm(G)$ for the positive and negative count vectors and $c(G)=N^+(G)-N^-(G)$.

For a collection $\mathcal Q$ of periods read

~~~math
    R_{\mathcal Q}(c)=
      \left(\sum_{\substack{0\le i\lt n\\ i\equiv j\bmod q}} c_i x^i
                   \right)_{q\in\mathcal Q,\ 0\le j\lt q}.
~~~

Take either of the following collections, with a sufficiently large constant $`C_t`$.

* Use the primes in $[X,2X]$ with $`X=C_t s^{-1/4}\sqrt L`$.
* Use all integers in $[X,2X]$ with $`X=C_t s^{-1/4}`$.

In each case we read $`O_t(s^{-1/2})`$ residues in total, counting repetitions. For comparison the [single prime period estimate (1)](recovering-the-signed-positions-from-a-growing-number-of-residue-sums.md#recovery-for-every-selection-from-one-return) uses one period at least a constant times $s^{-1/2}$.

**Theorem.** For either collection put

~~~math
    B_{\mathcal Q}(c)=\#\{c'\in\mathbb Z^n:\ \|c'\|_1\le\|c\|_1,
                               \ R_{\mathcal Q}(c')=R_{\mathcal Q}(c)\}.
~~~

Then

~~~math
     \boxed{\displaystyle
           \ln\mathbb E_P\max_{G} B_{\mathcal Q}(c(G))
                                    \ll_t S\sqrt{s}.}                \tag{1}
~~~

The selections may depend on all the positions. For any law $Q$ with $D(Q\Vert P)=o(S)$ and any such selection, even randomized,

~~~math
   \mathsf H_Q(N^+(G),N^-(G)\mid R_{\mathcal Q}(c(G)))
              \ll_t S\sqrt{s}+\ln(2n)+D(Q\Vert P)=o(S).              \tag{2}
~~~

For the full return the joint entropy of the readings is

~~~math
    m\left(\ln(2n/m)+1\right)-S\phi(m/S)+o(S),
                    \qquad \phi(v)=\min(1,v)+v\ln(1/\min(1,v)).
~~~

In particular for $0\lt t\le1$ it is $m\ln(2/s)+o(S)$. The proof uses the joint set of roots detected by the periods. It does not assume independence between different readings.

## Combining the roots

Let $\alpha$ be the [lift at the minimizing pair](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands), of log measure $H\sim s$, and let $\mathcal A$ be its complex conjugates. Select a subcollection $\mathcal D\subseteq\mathcal Q$ for which, writing $`g=\mathop{\rm lcm}_{q\in\mathcal D}q`$, we have

~~~math
     [\mathbb Q(\alpha):\mathbb Q(\alpha^g)]=1,\qquad
                 B=H\sum_{q\in\mathcal D}\varphi(q)\asymp C_t^2\sqrt s .
                                                                        \tag{3}
~~~

Here $\varphi$ is Euler's totient and the constants in the comparison are absolute for each fixed $`C_t`$ and all sufficiently late inputs. The [height and exponent hypotheses](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#local-equidistribution-at-minimizing-inputs) hold at these inputs.

For prime periods use all of them. The [tiling argument](comparing-shift-laws-for-a-unit-and-its-powers.md#tiling-the-roots-over-each-conjugate) gives an extension degree dividing $g$, with $\mathbb Q(\alpha)$ contained in $`\mathbb Q(\alpha^g,\mu_g)`$, where $`\mu_g`$ denotes the group of $g$-th roots of unity. Hence the degree divides $\varphi(g)$ as well. Distinct odd primes in $[X,2X]$ cannot divide one another's predecessor, so these two integers are coprime. The prime number theorem gives $`\sum_{q\in\mathcal Q}\varphi(q)\asymp X^2/\ln X`$.

For integer periods take the members of the [multiplicatively closed set (2)](one-set-of-primes-for-the-degree-and-exponent-gcd-of-every-power.md#simultaneous-control-on-a-multiplicatively-closed-set) that lie in this interval. There are $\gg X$ of them, and their least common multiple belongs to the same set since it avoids the same primes. Their totients sum to $\gg X^2$ by Cauchy–Schwarz, since

~~~math
   \sum_{q\le2X}\frac q{\varphi(q)}
         \le 2X\prod_{\ell\ {\rm prime}}
                        \left(1+\frac1{\ell(\ell-1)}\right)\ll X .
~~~

This inequality follows by expanding the factors $1+1/(\ell-1)$ over the prime divisors of $q$. The reverse estimate for the totient sum follows from $\varphi(q)\le q$.

Define a monic polynomial $`P_{\ast}`$ by the roots

~~~math
      a\zeta,\qquad a\in\mathcal A,\qquad
           \mathop{\mathrm{ord}}(\zeta)\in\mathcal D.
~~~

They are distinct since taking $g$-th powers distinguishes the conjugates by (3). The root set is Galois invariant and consists of algebraic units. Thus $`P_{\ast}`$ is integral with constant term $\pm1$, and its log measure is $B$.

For a difference $v=c(G)-c'$ as in (1), every residue sum at every tested period lifts to zero at $\alpha$. Indeed $`\|v\|_1\le2m`$ and a nonzero lifted row has absolute norm at most $(2m)^{\deg\alpha}\exp(nH)\lt p$. The same vanishings hold at all conjugates. Multiplying the $j$-th row by $\zeta^j$ and adding shows that $`\sum_i v_i T^i`$ vanishes at every root of $`P_{\ast}`$. Consequently $`P_{\ast}`$ divides this polynomial.

## A quadratic moment for a product of factors

Here is the estimate needed for this product. More generally let $`P_{\ast}`$ be a squarefree monic integral polynomial with unit constant term and nontorsion roots, with log measure $0\lt B\le1/10$. Assume each irreducible factor has a root of the form $\alpha\zeta$ for a common nontorsion number $\alpha$ and some root of unity $\zeta$. This holds in (3) since one can send any conjugate back to $\alpha$ by an automorphism sending roots of unity to roots of unity. Write $\Gamma$ for the rank-one multiplicative group generated by $\alpha$ and all roots of unity.

Put $`\mathcal O=\mathbb Z[T]/(P_{\ast})`$, $`y=T\bmod P_{\ast}`$. With $\chi$ a Haar character of the additive group of $\mathcal O$, for absolute constants and every integer $N\ge1$ we claim

~~~math
       \ln\mathbb E\exp\left(u\sum_{j=0}^{N-1}\Re\chi(y^j)\right)
                       \le N\left(u^2/4+O(u^3)\right)
                           \qquad (0\lt u\le c B).                      \tag{4}
~~~

We give the modifications to the [proof of the quadratic moment (11)](quadratic-exponential-moments-by-reinserting-pairs.md#the-leading-coefficient-on-a-fixed-fraction-of-the-interval). In a product, a nonzero polynomial expression may vanish on some of the factors. We omit such expressions as soon as they arise and count their contributions. This requires a bound on the size cutoff at a finite value.

### Regular expressions and the cutoff

Call a Laurent polynomial regular if it vanishes at no root of $`P_{\ast}`$. Multiplication by its value in $\mathcal O$ is injective by squarefreeness. Keep the [ordered expressions with a center and up to four other children](quadratic-exponential-moments-by-reinserting-pairs.md#the-modified-expressions-and-budgets), requiring regularity at every node. More explicitly a leaf represents one power. An internal label is $e$ times the center label plus the other child labels with prescribed signs. Either $e=1$ and there are one to four other children, or $e=0$ and there are four. Size counts all leaves including those below a center omitted by the coefficient $e=0$. Positions are in $[0,N)$, with repetitions allowed. A shape retains the tree and relative leaf positions with minimum zero. A placement also specifies the common translation. Retain only shapes of size less than

~~~math
                         K=\lceil 10\ln(1/u)\rceil .
~~~

Take $c$ small enough that $K\ge3$.

Use the [scalar product construction (2)–(4)](quadratic-exponential-moments-by-reinserting-pairs.md#a-bound-in-both-time-directions) with $B$ in place of $H$. The embedding vector $U$ uses the strictly contracting roots of $`P_{\ast}`$ and multiplication by $y$ acts there by a matrix $A$ with $`|\det A|=e^{-B}`$. Every retained expression has a cyclic vector there because the roots are distinct and all its components are nonzero in complex eigenvector coordinates. This is precisely the cyclicity used to exclude a nonzero limiting head in a singular limiting metric. The construction applies to this finite family with all translates of its shapes as in that proof.

We recall the estimates to specify where the cutoff enters. Each shape $f$ has a weight $`\theta_f`$ equal to one at a leaf. At a node multiply the child weights by the average of the product of the squared edge readings $R^2$ on its star, with independent interpolated indices at the children and the same center index on all edges. The reading between two placed children is the absolute inner product of the earlier head with the later head propagated by the time difference. The indices shift head and time together, as in the cited construction. Each reading is bounded by $e^{2B}$. The [shape sum and placement bounds](quadratic-exponential-moments-by-reinserting-pairs.md#summing-shapes), with their [star version](quadratic-exponential-moments-by-reinserting-pairs.md#the-modified-expressions-and-budgets), give, for $1\le a\lt K$,

~~~math
 \begin{aligned}
      \sum_{|f|=a}\theta_f&\le C^a B^{1-a},
      \\ \sum_{|f|=a,\ j\in\mathbb Z}\theta_f R(v,(f,j))^2
                         &\le C^a B^{-a}.
 \end{aligned} \tag{5}
~~~

The second estimate is uniform in the fixed placement $v$ and its supported index. One may average over the other index or choose one of weight at least $1/2$. In particular it holds in both time directions. The proof sums against the positive matrix in the scalar product construction. Restricting the family to regular shapes only removes terms in the recursive upper bounds, and the averaging and the matrix are formed for this restricted family throughout.

Run the [deletion formula (12)](quadratic-exponential-moments-by-reinserting-pairs.md#a-derivative-of-order-eight) and its budget induction, deleting an earliest positive-weight placement at each step. The integrations by parts are on a torus since $\mathcal O$ is free abelian. They use the additive embedding vector and invertibility of $A$. A retained placement of size $a$ is assigned cumulatively at most $`2D^{a-1}u^a\theta_f`$ for an absolute constant $D$. Indeed an attached parent has designated ordered children, and using indices of weight at least $1/2$ bounds the product of their weights times the squared readings by $`2^5\theta_{\rm parent}`$. This proves the same budget induction and termination. At each parent that is too large or fails regularity charge the coefficient as an error, since its cosine mean is at most one.

For any such terminal parent with $l$ leaves, its cumulative charge is bounded by

~~~math
                   (Cu)^l\theta_f .                                 \tag{6}
~~~

Here define $`\theta_f`$ by the same star formula just at that parent, using the already retained children. No index for the terminal parent itself is needed. This follows from the child budgets by summing the removed center weight over all deletions of that placement and bounding each other child by its budget. The estimate allows repetitions of other children.

### Summing offsets with some leaf positions fixed

Fix a tree with signs, choices of centers and $l$ leaves, and mark $r\ge1$ leaves. Prescribe their positions relative to one of the marked leaves. The sum of $`\theta_f`$ over shapes with these data, allowing a terminal root, is at most

~~~math
                            C^l B^{-(l-r)}.                           \tag{7}
~~~

To see this, consider a node with marked descendants. First fix the shapes of all children containing marks. Their relative translations are determined by the prescribed differences, since each has at least one mark. Bound the readings between such children by an absolute constant. Sum the other children, including their relative translations, using the second bound of (5) with one incident edge per such child. If the center contains marks this sums all unmarked children separately. If it does not, first sum all unmarked arms at fixed center and center index, then sum the center against one marked arm. Other edges from the center to marked arms can be bounded by an absolute constant. These estimates are uniform in the indices on the marked children and so survive averaging. Normalizing the minimum leaf position removes the common translation. Each wholly unmarked child subtree of size $a$ thus costs $C^a B^{-a}$. Recurse only into children containing marks. Each unmarked leaf is charged in just one such subtree and there are at most $l-1$ internal nodes. This proves (7).

There are at most $C^l$ possible trees before specifying offsets, since they are ordered with bounded arity and finitely many node types. Apply (7) with one marked leaf, allowing at most $N$ translations. The total cost in (6) of sizes $l\ge K$ is at most

~~~math
                   C N u\sum_{l\ge K}(Cu/B)^{l-1}\ll Nu^3            \tag{8}
~~~

by reducing $c$ so that $Cu/B\le1/2$.

### Parents vanishing on some factors

First suppose the terminal Laurent polynomial is formally nonzero and fails regularity. It vanishes at a root $\beta=\alpha\zeta$ of some factor by the hypothesis on the factors. Cancel opposite pairs at the same exponent among the active signed leaves. A nonempty list remains, containing a primitive vanishing sublist of $r\ge3$ terms since $\beta$ is nontorsion. Primitive means there is no nonempty proper vanishing sublist.

For any choice of the $r$ marked leaves, divide the subrelation by one term. The [rank-one count with torsion](balanced-assignments-for-short-equations-and-half-matchings.md#the-same-count-in-a-group-of-rank-one) bounds the possible ordered tuples of ratios of powers by $(2r)^{Cr}$. This count is over the **whole group**. Each ratio determines its exponent difference uniquely even as $\zeta$ varies, since $\alpha$ has infinite order modulo torsion.

By (6) and (7) the charge for these failures below the cutoff is at most

~~~math
 \begin{aligned}
     N\sum_{r=3}^{K-1}\sum_{l=r}^{K-1}
           (Cu)^l B^{-(l-r)}(2r)^{Cr}
          &\ll N\sum_{r=3}^{K-1}(Cu)^r(2r)^{Cr}
           \ll Nu^3 .
 \end{aligned} \tag{9}
~~~

Choices of leaves cost at most $2^l$, already included. In the last inequality the consecutive term ratio is at most $C'u(2K)^{C'}$, which tends to zero.

For a formally zero parent the [third-order estimate for zero parents](quadratic-exponential-moments-by-reinserting-pairs.md#paying-zero-parents-at-third-order) applies at any **one** fixed root. We spell out the count. If the star has only two children they cannot both be singletons, since one was removed and the other is still active and distinct. Expand a nonsingleton into its own star, retaining its defining edge weights and discarding the outer edge at bounded cost. Otherwise keep the original star. This gives $3\le h\le6$ vertices, at most one outside the star. Each vertex represents a retained expression and is nonzero at the root. All active vertices obey a signed zero equation. Only the center can be absent, in which case $h\ge5$.

Partition the active terms into primitive zero blocks. Besides the center, choose a representative adjacent to the center for every block missing the center, possible since at most one vertex is outside the star and each block has at least two terms. The number $b$ of these representatives satisfies $b\le h-3$ by counting pairs, whether or not the center occurs in the equation. Given the shapes, center position and representative positions, all other translations have boundedly many possibilities by the [fixed-coefficient rank-one count](balanced-assignments-for-short-equations-and-half-matchings.md#counting-with-arbitrary-coefficients-and-varying-equations) in each block, dividing by its representative. Keep just the edges to representatives, bounding all others by a constant. For total size $l$ use the second bound of (5) for the $b$ representatives and the first for all other shapes. The resulting cost at this size, including the center translation and all size choices, is at most

~~~math
                    N(Cu)^l B^{-(l-h+b)}\le N(Cu)^l B^{-(l-3)} .
~~~

This sums to $O(Nu^3)$. It includes formal zero parents with a deleted center that does not occur in the equation.

### The quadratic term

The [Taylor costs](quadratic-exponential-moments-by-reinserting-pairs.md#taylor-costs) for nonsingletons are $O(Nu^4/B)=O(Nu^3)$ by the budget and (5), since $`\theta_f\le C^{|f|}`$. For a preliminary bound, at singletons use the Taylor error $O(u^2)$ per deletion. Each singleton is deleted just once, so (8)–(9) and the formal zero estimate give a log integral $O(Nu^2)$ at all $u\le c B$.

Now repeat at a sufficiently smaller absolute $c$. At a singleton deletion the mean of the cosine at twice its label in the remaining integral is $O(u)$. Indeed fill out all translates of every retained shape in a long interval to its budget, whose sum over shapes is $O(u)$ by (5). Add a common parameter at all translates of the doubled label. By monotonicity the derivative of the log integral at zero is at least the desired mean times the number of interior translates. Bound that derivative by the log integral at parameter $u$ divided by $u$. Hölder over the shapes and the doubled label bounds this log integral by that on ordinary consecutive powers at a coupling $O(u)$, because multiplication by every retained shape and by the doubled label is injective and so preserves Haar law on the dual. The preliminary estimate applies at every auxiliary length. Divide by the length and let it tend to infinity, as in the cited Taylor argument.

Thus at each singleton the quadratic Taylor term costs $u^2/4+O(u^3)$ using the cosine double-angle identity. Higher terms cost $O(u^3)$ there. All omitted parents still cost $O(Nu^3)$, which proves (4) for all the stated products.

## From the product estimate to recovery

Integrating the product of $`\sum_{k\in\mathbb Z}z^{|k|}\chi(y^i)^k`$ and using the [two-harmonic truncation following (7)](recovering-the-signed-positions-from-a-growing-number-of-residue-sums.md#integer-relations-of-small-total-weight) gives

~~~math
     \ln\!\sum_{\substack{v\in\mathbb Z^n\\P_{\ast}\mid \sum_i v_i T^i}}
                              z^{\|v\|_1}
                           \ll n z^3\qquad (0\lt z\le c'B).
~~~

Indeed the pointwise truncation at degree two costs an upper factor $\exp(O(z^3))$ per site, and the truncated Fourier coefficients are dominated by the normalized exponential at $u=4z$. Its constant term before normalization has logarithm $u^2/4+O(u^4)$, canceling the leading term of (4).

By the [occurrence estimate (5)](recovering-the-signed-positions-from-a-growing-number-of-residue-sums.md#the-cost-of-prescribing-occurrences) and [difference count](recovering-the-signed-positions-from-a-growing-number-of-residue-sums.md#a-single-list-of-differences-for-all-selections), a fixed difference $v$ is possible for some selection with probability at most $`(2\sqrt w)^{\|v\|_1}`$ where $`w\ll_t s`$. Take $z=2\sqrt w$ and choose $`C_t`$ in (3) sufficiently large. The preceding sum bounds the expected number of differences possible for at least one selection, proving (1). The [calculation for both signs](recovering-the-signed-positions-from-a-growing-number-of-residue-sums.md#recovering-both-signs) now gives (2) and the full-return entropy. These are consequences of assumed slow growth. They leave the uniform positive binary rate unresolved.
