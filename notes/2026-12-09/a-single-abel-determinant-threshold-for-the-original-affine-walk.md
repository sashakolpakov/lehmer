# A single Abel determinant threshold for the original affine walk

On $\mathbb F_p$ consider the forward walk $v\mapsto yv+b$ with a fresh fair bit $b$. Let $P$ be its row transition matrix, $n=\lfloor\log_2 p\rfloor$, and $q=\mathop{\rm ord}_p(y)>p^{1/3}$. The endpoint from zero after $n$ steps is the ordinary binary subset sum in reverse digit order. Write $h_n$ for its Shannon entropy in nats. The following test uses one ordered list of vertices, two prescribed real arguments of the same spectral determinant, and the fixed rational threshold $3/2$.

Rank all the vertices, in decreasing order, by the local return score
$$
      W(v)=\sum_{j=1}^{2n}(P^j)_{vv}.
$$
Break ties by the least representative in $[0,p)$. Let $B_s$ consist of the first $s$ vertices and $P_{B_s}$ be the walk killed on leaving that set, i.e. its principal submatrix. The universal constant $c_*=0.62038322\ldots$ solves
$$
 \int_0^{c_*}\frac{e^{-u}-e^{-2u}}u\,du=\ln(3/2).
$$
Set $m=\lceil n/c_*\rceil$, $z=1-1/m$, and let $K$ be the least $s$ for which
$$
         \frac{\det(I-z^2P_{B_s})}{\det(I-zP_{B_s})}\ge \frac32 .      \tag{1}
$$
Both determinants at every tested set are rational. At every sufficiently large prime $K$ exists, and uniformly over all the indicated multipliers,
$$
      \ln K=h_n+O\!\left(\sqrt{h_n\ln(2n)}+\ln(2n)\right).
                                                                        \tag{2}
$$
The same estimate holds for the *minimum* cardinality over arbitrary vertex sets passing (1). The single ranking attains this accuracy without searching over sets. In particular $\ln K/h_n\to1$ uniformly, since the every-prime independent-position estimate gives $h_n\gg n(\ln\ln n/\ln n)^3$. It follows that Lehmer's conjecture is equivalent to finding $\delta>0$ and a density-one set of primes such that the ratio on the first $\lfloor p^\delta\rfloor$ vertices is strictly less than $3/2$ for every eligible $y$. One may decrease any fixed exponent to absorb the error in (2). Exponential support and linear Shannon entropy are equivalent here by Sauer–Shelah applied to the lexicographically first representatives and by conditioning on a largest dissociated set. [Precise finite-field criterion](https://arxiv.org/pdf/1810.13363#page=3) · [Independent positions at every prime, equation (4)](../../solved-conjectures/research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#a-tail-estimate-from-a-dissociated-subset)

## Why the determinant counts the right lengths

For any vertex set $B$ put $a_j=(z^j-z^{2j})/j$. The logarithm of the ratio is
$$
  D_B=\sum_{j\ge1}a_j\mathop{\rm tr}(P_B^j)
     =\int_{z^2}^{z}\mathop{\rm tr}\bigl(P_B(I-tP_B)^{-1}\bigr)\,dt.
                                                                        \tag{3}
$$
The eigenvalues have modulus at most one and $z<1$, so the convergent log-determinant expansion proves (3) even for a nondiagonalizable matrix. The determinants are positive. Each summand is nonnegative and increases with the vertex set. The total weight $\sum_{j\ge1}a_j=\ln(1+z)$ tends to $\ln2$.

A length-$j$ word fixes the unique point $v=b/(1-y^j)$ when $q\nmid j$, where $b$ is its endpoint from zero. Consequently $\mathop{\rm tr}(P_B^j)$ is the fraction of all such words whose entire closed walk stays in $B$. Its starting-point law is $\mu_j((1-y^j)v)$, where $\mu_j$ is the endpoint law. Every cyclic position has this same marginal. When $q\mid j$, the bound $\mathop{\rm tr}(P_B^j)\le p$ suffices: the sum of their contributions in (3) is at most $p z^q/[q(1-z^q)]$, smaller than $n^{-A}$ for every fixed $A$ at the stated orders. [Closed-tape trace at a single length](how-many-vertices-capture-half-of-the-closed-binary-walks.md)

For a fixed integer $C$ and $j\in[n-C,n+C]$ the weights satisfy $a_j\asymp1/n$. More precisely, the sum up to $n$ differs from $\ln(3/2)$ by $O(1/n)$. Indeed put $M=1/(-\ln z)=m+O(1)$. Each $a_j=M^{-1}f(j/M)$ with $f(u)=(e^{-u}-e^{-2u})/u$, extended by $f(0)=1$. The sum differs by $O(1/n)$ from the integral up to $n/M=c_*+O(1/n)$ by bounded derivative on this interval. The integral defining $c_*$ increases strictly from zero to $\ln2$. Hence one absolute $C$ gives, for sufficiently large $n$,
$$
 \sum_{j\le n-C}a_j\le\ln(3/2)-1/n,\qquad
 \sum_{j\le n+C}a_j\ge\ln(3/2)+1/n.                                \tag{4}
$$

## Recovering the entropy from the crossing

For an ordinary fair-word endpoint let $F_j=-\ln\mu_j(X_j)$, so $\mathbb EF_j=h_j$. Its binary information-content estimate gives
$$
    \Pr(|F_j-h_j|>u)\le 2\exp[-c\min(u^2/h_j,u)] .
$$
Convolution implies $h_j$ is increasing, and an additional bit raises it by at most $\ln2$. Thus $h_{n\pm C}=h_n+O(1)$. Fix $a=A(\sqrt{(h_n+1)\ln(2n)}+\ln(2n))$ with $A$ a sufficiently large absolute constant. [Information-content inequality and proof](concentration-and-decoding-for-two-geometrically-shifted-binary-words.md)

For the lower bound consider any $B$ with $|B|\le e^{h_n-2a}$. The total probability on its number of most likely endpoints at length $n-C$ is at most $n^{-3}$: the lower-tail event $F_{n-C}<h_{n-C}-a$ has this small probability after increasing $A$, and on its complement each atom is at most $e^{-h_{n-C}+a}$. This bound on the top atoms persists for every longer word, because convolution is an average of translations. At each $j>n-C$ not divisible by $q$, the probability of the closed start in $B$ is therefore at most $n^{-3}$. The traces below that length are at most one. Equations (3)–(4) and the bound for multiples of $q$ give $D_B<\ln(3/2)$.

For the upper bound, through every length $j\le n+C$ the vertices whose closed-start probabilities are at least $e^{-h_{n+C}-a}$ together have mass at least $1-n^{-4}$. Each such vertex has score $W(v)\ge e^{-h_{n+C}-a}$. Since $2n<q$ we have $\sum_v W(v)=2n$. Thus the first $\min(p,\lceil2n e^{h_{n+C}+a}\rceil)$ vertices include all these typical starts at every indicated length. At length $j$ the probability of leaving this prefix at any position of the closed word is at most $j n^{-4}$ by cyclic rotation and the union bound. Now (3)–(4) give $D_B\ge\ln(3/2)$. This proves (2), including monotonic crossing and the comparison with arbitrary choices of $B$.

## A finite combinatorial interpretation

Independently at every vertex of $B$, choose one of its two affine arrows uniformly and keep that choice fixed. Let $\mathcal C$ be the directed cycles of the resulting map that lie entirely inside $B$, including loops. Give this random choice of arrows the probability tilt proportional to $\prod_{C\in\mathcal C}(1-z^{|C|})$. Then the exact ratio in (1) is
$$
             \mathbb E_{\rm tilt}\prod_{C\in\mathcal C}(1+z^{|C|}).
$$
Indeed let $F_B$ be the matrix of the chosen arrows restricted to $B$, with a zero row for a chosen arrow leaving $B$. Independence of rows and multilinearity give $\mathbb E\det(I-tF_B)=\det(I-tP_B)$. For a fixed choice, the noncycle part contributes determinant one and each directed cycle contributes $1-t^{|C|}$. Taking the ratio and using $1-z^{2l}=(1-z^l)(1+z^l)$ proves the identity. It involves the positive weights of a finite family of maps. The unresolved bound concerns their aggregate on small prefixes at every eligible multiplier.

Both determinants can alternatively be computed by counting subsets on the ordinary additive circle. For a nonempty proper $S\subset\mathbb F_p$, split $yS$ into its maximal cyclic intervals of consecutive residues. Extend each interval by one site on the right. Define $\epsilon_y(S)=0$ unless each extended interval has exactly one site missing from $S$. When this condition holds, send the elements of the unextended interval in order to the remaining sites of the extended interval in order. Composing with $x\mapsto yx$ gives a permutation of $S$; let $\epsilon_y(S)$ be its sign. Put $\epsilon_y(\varnothing)=1$. At every proper $B$ we then have the finite signed polynomial
$$
        \det(I-tP_B)=\sum_{S\subseteq B}(-t/2)^{|S|}\epsilon_y(S).   \tag{5}
$$
Indeed a nonzero term in the principal minor on $S$ must match each site of $yS$ to itself or to its right neighbor. Along each interval the choices must consist of stays followed by moves: a move immediately followed by a stay uses one target twice. The extended intervals are disjoint and their unique holes determine all the choices. Conversely those choices land bijectively on $S$, since $|yS|=|S|$. This proves (5) by expansion in principal minors. In the Lehmer test at $s=\lfloor p^\delta\rfloor$ with $0<\delta<1$, the prefix is proper. Formula (5) gives a version of the remaining uniform inequality using only the local return scores and cyclic interval counts in the prime field.

Exact integer determinants verified the first threshold crossing for 88 prime/multiplier pairs at primes through 31 with $q>2n$. Reversing the tie order gave a second set of 88 crossing tests. All 352 inequalities immediately bracketing the crossings held, across 4,328 score-prefix sums. With increasing-residue tie order the threshold size was 15 at $(p,y)=(17,3)$ and 24 at $(31,3)$. Independent enumeration also verified the tilted random-map identity in 2,736 determinant comparisons. The cyclic-interval rule for signed principal minors also agreed with fraction-free integer elimination on 11,064 subsets and multipliers at primes 5, 7 and 11, including 1,724 nonzero minors.
