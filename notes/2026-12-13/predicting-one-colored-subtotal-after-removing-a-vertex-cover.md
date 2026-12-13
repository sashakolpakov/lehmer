# Predicting one colored subtotal after removing a vertex cover

For a list of $a$ powers in a field, choose independent fair binary digits. Given a coloring of the positions into red and blue, let $Y_R,Y_B$ be the two subtotals and $Y=Y_R+Y_B$. Write $A_I$ for the support on a set of positions $I$, and $A$ for the whole support. The probability of correctly predicting the red subtotal from the total, using the best prediction at each total, is the finite quantity
```math
     G=\sum_y\max_r\Pr(Y_R=r,Y=y)
       =2^{-a}\sum_y\max_r n_R(r)n_B(y-r),
```
where $n_R,n_B$ are the binary word multiplicities. Write $b$ for the number of changes of color along the list.

Fix $0<\delta\le\ln2$, integers $1\le b_a<a$ tending to infinity, and $K_a\ge1$ with $\ln K_a=o(b_a)$. At a prime $p$ put $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$. The following conditions are equivalent at the specified $\delta$.

* Every multiplier of order at least $\lceil\log_2p\rceil$ satisfies $|A|\ge e^{\delta a}$ at every prime.
* At every sufficiently large prime in a set of relative prime density one, every multiplier of odd squarefree order above $\sqrt p$ has $|A|\ge e^{\delta a}$ or admits a coloring with $b\ge b_a$ and $G\ge1/K_a$.

The second condition can be checked on any prescribed unbounded sequence of the indicated prime widths. It can also use a bound of $K_a$ on the largest fiber of the addition map $A_R\times A_B\to A$ in place of $G\ge1/K_a$. A fiber bound implies the prediction bound by taking the largest conditional atom. Establishing either universal condition for any positive $\delta$ remains open. [Growth criterion and prime-width quantifiers](how-many-common-differences-an-interleaving-of-power-positions-must-have.md)

## Constructing the coloring from a separator

A minimal signed return is a nonempty zero sum on distinct positions with signs $\pm1$ having no proper nonempty zero subsum with the same signs. Choose a set $T$ of positions. Discard the minimal returns meeting $T$ and join any two surviving sites that occur in a common remaining return. Isolated sites are components too. Color $T$ red and give one color to each surviving component. The sum on the surviving sites determines its subtotals in every component, since a collision splits into disjoint minimal returns. For each total $y$ and each possible subtotal on $T$, the remaining total is fixed. Thus
```math
  \max_y\#\{r\in A_R:y-r\in A_B\}\ \le\ |A_T|\le 2^{|T|},
                         \qquad G\ge1/|A_T|.                                \tag{1}
```
In forming the graph one discards the entire return meeting a deleted site. A clique representing such a return in the original graph need not survive deletion of one of its vertices.

Count the adjacent pairs with ends in two different surviving components or with exactly one end in $T$. Call their number $L$. Independent fair component colors give an expected $L/2$ changes. Assign the colors one component at a time, taking each time a choice maximizing the conditional expected number of changes. The resulting coloring has at least $\lceil L/2\rceil$ changes. If there are $c$ surviving components, then $L\ge c-1$, by following the sites in order and contracting each component and, when present, $T$ to a vertex. In particular a set $T$ with $c\ge2b_a+1$ and $|A_T|\le K_a$ gives a coloring passing the second test. The sharper count $L$ also applies when just two components interleave many times. One may find $T$ as a vertex cover of the returns crossing a specified initial coloring. Keeping that coloring on surviving sites and recoloring $T$ red loses at most $2|T|$ changes.

There is a version for the signed common differences themselves. Use zero relations with integer coefficients of absolute value at most two. Split them into conformally minimal zero relations, meaning no nonempty smaller relation can be removed with signs preserved and without increasing any coefficient's absolute value. Form the survivor graph using the supports of these minimal relations. Now
```math
               |(A_R-A_R)\cap(A_B-A_B)|\le |A_T-A_T|\le3^{|T|}.             \tag{2}
```
Indeed fix the signed subtotal contributed by $T$ to a representation of a common difference. Subtracting two representations with that same subtotal gives a zero relation on the surviving sites with coefficients between $-2$ and $2$. Its subtotal in each color vanishes by decomposition along the components, so the two common differences agree.

## A power list distinguishing the two bounds

Take $e=2^s\ge8$, $d=e/2-1$, $1\le J<d$, and let $z$ be a root of
```math
          f(U)=\frac{U^e-2U^d+1}{U-1}
                =\sum_{i=d}^{e-1}U^i-\sum_{i=0}^{d-1}U^i .
```
The polynomial $f(U+1)$ is Eisenstein at two. It is monic, its reduction modulo two is $U^{e-1}$, and its constant is $e-2d=2$. Hence $z$ is a unit of degree $e-1$. It is nontorsion since this odd degree is greater than one.

On the first $N=e+J$ powers delete the single position $J$. The survivors have all binary sums distinct. To see this, every signed return has polynomial $Cf$ with $C$ integral of degree at most $J$. Let $u_i$ be the cumulative coefficient sum of $C$ through index $i$, and put $u=u_J$. Convolution gives the coefficient values on the five successive ranges
```math
 \begin{array}{c|ccccc}
 \text{indices}&0\le i\lt J&J\le i\lt d&d+i\ (0\le i\lt J)&d+J\le i\lt e&e+i\ (0\le i\lt J)
 \\ \hline
 \text{value}&-u_i&-u&2u_i-u&u&u-u_i .
 \end{array}
```
Vanishing at position $J$ forces $u=0$ and then every $u_i=0$ since $|2u_i|\le1$. On the other hand, for $u=1$ the choices $`u_0,\ldots,u_{J-1}\in\{0,1\}`$ are independent and every such choice gives a signed return.

Use the alternating coloring. In each triple $i,d+i,e+i$ the two ends have the same color and the middle has the other color, since $d$ is odd and $e$ even. Flipping $u_i$ from zero to one changes the red signed subtotal by $2z^{d+i}$ or $-2z^{d+i}$, using $z^{e+i}+z^i=2z^{d+i}$. The $J$ displayed powers are rationally independent, since $J<\deg z$. In fact the common difference count is exactly $1+2^{J+1}$. The upper plateau has length $e-d-J\ge3$ and contains both colors. The red part of a return with $u=1$ cannot have value zero, since its coefficients are one at red plateau sites and zero at blue sites, whereas every multiple of $f$ of degree below $N$ has constant coefficients there. The sum of the red parts of any two such returns likewise has coefficients two and zero on that plateau and cannot vanish. The $2^J$ values for $u=1$, their negatives and zero are therefore disjoint and exhaust the common signed differences.

Each single color is dissociated since every nonzero return meets both colors on the upper plateau. Every full binary fiber has size at most two by the single deletion. Each return with $u=1$ has exactly $J$ zero coefficients, one on each triple, and represents $2^J$ unordered collisions by the choices at its zero sites. This gives $4^J$ double fibers in total. Consequently the full support has size $2^N-4^J$ and the exact prediction probability is $1-2^{J-e}$. Taking $J=d-1$ gives $N-1$ color changes, exponentially many common differences, and a prediction probability tending exponentially to one. For each fixed $N$ the exact finite pattern persists at all sufficiently large scalar reducing primes, including a positive proportion with high order. This last statement tests the first $N$ powers there. [Finite-word transfer at growing primes](how-many-common-differences-an-interleaving-of-power-positions-must-have.md#passing-from-one-small-input-to-all-interleavings)

For one example at the prescribed prime width itself, take $e=8$, $d=3$, $J=2$ and $p=3961\cdot2^{1024}+1$. The congruence $3^{(p-1)/2}\equiv-1\pmod p$ certifies this Proth prime. The polynomial $f$ has a unique scalar root $x$ there since $\gcd(f,T^p-T)$ is linear. Modular powering gives $x^j\ne1$ for $1\le j<1036=\lceil\log_2p\rceil$, so this multiplier is eligible at $a=10$. The alternating colors have 32 sums each and 1,008 combined sums. The largest addition fiber has size two, the prediction probability is $63/64$, and the signed difference sets have nine common elements. Removing site two leaves all 512 survivor sums distinct. These counts follow by enumerating the $2^{10}$ binary words.

## Why prediction detects the same threshold

Suppose the first condition fails at one eligible input. Exact lifting and compression by the gcd of all minimal-return spacings give a fixed nontorsion unit $z$ with spacing gcd one and native growth rate $\lim_m m^{-1}\ln|\Sigma_m(z)|<\delta$. For each sufficiently large $m$ and every coloring with $b$ changes, there are at least $c_z b$ disjoint windows of fixed length $W_z$, each containing a mixed minimal return, such that their red signed subtotals have distinct binary subset sums. The construction translates a finite set of returns witnessing gcd one, fixes a repeated signed pattern, and separates the chosen starts in an expanding embedding. Both constants depend only on $z$. [Compression to one fixed source and the disjoint windows](how-many-common-differences-an-interleaving-of-power-positions-must-have.md#constructing-the-common-cube)

For each selected return, call its support active if its digits agree with the positive indicator of that signed word or with the negative indicator. These are disjoint equally likely patterns with the same total. Expose the active indicators, all digits outside the returns, and all digits on inactive returns. Given this information, the total is determined. If $j$ returns are active, their $2^j$ orientations give distinct red subtotals with equal probability. A predictor given only the total therefore succeeds with probability at most the mean of $2^{-j}$. The indicators are independent and each has activation probability at least $2^{1-W_z}$. Hence
```math
                   G\le(1-2^{-W_z})^{c_z b}.
```
For $b\ge b_a$ this is strictly below $1/K_a$ at all sufficiently large widths. The binary multiplicities, and therefore the prediction probabilities for all colorings, transfer together to positive proportions of odd-squarefree high-order reductions in every large prime dyad. On this family the support also remains below $e^{\delta a}$, which contradicts the second condition. The forward implication is immediate. [Same-prime transfer and the restriction to prescribed widths](how-many-common-differences-an-interleaving-of-power-positions-must-have.md#passing-from-one-small-input-to-all-interleavings)
