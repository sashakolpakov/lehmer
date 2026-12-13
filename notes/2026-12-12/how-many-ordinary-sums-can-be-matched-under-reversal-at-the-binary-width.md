# How many ordinary sums can be matched under reversal at the binary width?

For $x\in\mathbb F_p^\times$ let $S_n(x)$ be its ordinary binary subset sums on $1,x,\ldots,x^{n-1}$. Join $U(x)$ on the left to $x^{n-1}U(x^{-1})$ on the right for every binary word $U$. The two vertex sets are copies of $S_n(x)$. Let $\nu_n(x)$ be the maximum number of edges with pairwise distinct left and pairwise distinct right endpoints. Equivalently this is the chromatic number and clique number of the graph joining words $U,V$ when $(U(x)-V(x))(U(x^{-1})-V(x^{-1}))\ne0$. A color class in the latter graph is a family of pairwise intersecting bipartite edges and therefore lies in a star. A coloring corresponds to a vertex cover and König's theorem equates the minimum cover with the maximum matching. Repeated words on the same edge give the same chromatic number.

There is a strict difference in the two exponential rates at the original width. For a subset of primes of natural relative density $1/2$ there are two distinct marks $x$ of order greater than $p^{1/3}$ for which, with $n=\lfloor\log_2p\rfloor$,
```math
 \frac{\ln|S_n(x)|}{n}\longrightarrow\frac{\ln7}{3},\qquad
 \frac{\ln\nu_n(x)}{n}\longrightarrow\frac{\ln(4+2\sqrt2)}{3}.
                                                                    \tag{1}
```
Both limits hold uniformly at these marks. One can take all but a zero-density subset of the primes $p\equiv1,4\pmod5$. In particular the missing part of the exponent is the positive constant $\ln(7/(4+2\sqrt2))/3$. This happens at a positive support exponent. The small-exponent regime admits a much sharper comparison, proved below.

## A comparison at every prime and every width

Let $P$ be the set of sums of words fixed by reversal. It is itself a binary subset sumset, with one generator per orbit of the position involution: the sum of the two sites in a pair or the site at a fixed position. The diagonal in the bipartite graph gives $|P|\le\nu_n(x)$. For each edge $(u,v)$, its sum $u+v$ lies in $P+P$, by taking the bitwise union and intersection of the word with its reversal. For each fixed value of $u+v$, the edges form a matching. The graph has at least $|S_n(x)|$ edges since every left vertex occurs. Thus
```math
 |S_n(x)|\le\nu_n(x)|P+P|\le\nu_n(x)^{\log_2 6}.
                                                                    \tag{2}
```
The second bound uses the sharp ternary-to-binary support comparison $|P+P|\le|P|^{\log_2 3}$. This part holds for any additive list in an abelian group and any involution of the sites. For consecutive powers, assigning independent halves to the two readings gives the stronger bound $|S_n(x)|\le2\nu_n(x)^2$. [The disjoint-half matching](reading-ordinary-prime-subset-sums-from-the-matching-spectrum.md#one-common-set-of-ordinary-words)

The same midpoint identity gives an additive description for every minimum vertex cover. Identify the two sides and call the union of its chosen vertices $C$, so $P\subseteq C$ and $|C|\le\nu_n(x)$. On an edge either $u\in C$ or $u\in P+P-C$. Since $0\in C$ and $P\subseteq C$, all ordinary endpoints belong to $C+C-C$. [Sharp digit-alphabet comparison](../../solved-conjectures/research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md)

For definiteness take $n=\lfloor\log_2p\rfloor$ and $\mathop{\mathrm{ord}}_p(x)>p^{1/3}$. Write $Y=|S_n(x)|$, $b$ for the maximum number of sites with binary sums all distinct, and $u=n/b$. For sufficiently small $b/n$ and all sufficiently large primes put
```math
 w=\frac{\ln(p/Y)}{b}-\ln\ln(2u)-A,\qquad \epsilon=K(1+w)e^{-2w}
```
for the absolute constants of the measured-rank lift at this width. That lift supplies an integral nontorsion marked unit $\alpha$ with $\ln M(\alpha)=O(b/n)$ such that each modular fiber on any $s$ selected sites contains at most $e^{s\epsilon}$ distinct native sums. In particular its polynomial is reciprocal by Smyth for sufficiently small $b/n$. The conjugation taking $\alpha$ to $\alpha^{-1}$ takes a native sum at $\alpha$ to the corresponding sum at $\alpha^{-1}$. This can be reduced at the same prime place. Thus each first endpoint on the full graph has at most $e^{n\epsilon}$ possible second endpoints, including at primes where there is a genuine ambiguity. The reversal symmetry gives the same bound for right degrees. Choose one incident edge per left vertex. At most $e^{n\epsilon}$ such choices use each right vertex, so one can retain a matching of size at least $Y e^{-n\epsilon}$. Consequently,
```math
 0\le\ln Y-\ln\nu_n(x)\le nK(1+w)e^{-2w}.                          \tag{3}
```
The lift at natural width can equivalently be applied at the ceiling width, which differs by at most one bit. More directly its proof takes any $n$ with $n/\ln p$ in a compact subinterval of $(0,\infty)$; all constants use that interval. If $\ln Y=o(n)$, then $b\le\ln Y/\ln2=o(n)$ and $w\asymp n/b$. The right side of (3) is $o(b)$ and therefore $o(\ln Y)$. If $n\epsilon<\ln2$ the graph is a perfect matching. A fixed mask of $s$ sites obeys the same comparison with error $s\epsilon$, even if the reversal takes the mask to a different set: its left degrees follow from the original mask lift and its right degrees from the reflected mask lift. [Rank lift and per-mask projection count](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#a-lattice-cutoff-from-the-measured-rank) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

## One set of words distinguished at every low-entropy mark of a prime

There is a small absolute $c>0$ for which the following holds at all sufficiently large primes. At the original width $n=\lfloor\log_2p\rfloor$ form the set of marks of order greater than $p^{1/3}$ whose ordinary fair-word Shannon entropy $H_x$ is at most $cn$. Suppose this set is nonempty and let $h$ be its smallest entropy. There is a single collection of binary words distinguished **at each of the marks separately**, with logarithmic size at least
```math
             h-O\left(h\sqrt{h/n}+\sqrt{h\ln(2n)}\right).                \tag{7}
```
In particular a sequence with $h/n\to0$ retains $(1-o(1))h$ in this simultaneous code. The same conclusion holds if all cyclic rotations and reversals of the original sites are required at every mark. By itself a low individual entropy gives an upper bound on a typical output set, not on arbitrary code size; (7) uses an explicit lower estimate.

For the proof let $L$ be the number of prescribed site permutations, allowing the identity alone. Write $F=-\ln\mu(U(x))$ for the information content of a uniform word at one mark, where $\mu$ is its output law. A fixed permutation of the fair bits preserves that law. The binary information concentration inequality gives $\Pr(F<H_x-t)\le\exp(-t^2/(4H_x))$ when $0\le t\le 2H_x$: in its moment bound take $\lambda=-t/(2H_x)$. The rank is at most $H_x/\ln2$, by conditioning on all bits outside a largest dissociated mask. In an entropy bin $j\le H_x<j+1$ the number of marks is consequently at most $\exp[C(1+j^2/n)]$, by the high-order rank count. Also $h\gg n(\ln\ln n/\ln n)^3$ at these orders, using the lower bound for min-entropy. [Information concentration, equation (1)](../2026-12-09/concentration-and-decoding-for-two-geometrically-shifted-binary-words.md) · [Counting low ranks, equation (2)](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md) · [Every-prime min-entropy bound](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-geometric-binary-fibers-at-every-prime.md)

Put $B=\ln(2nL)$ and $t_j=A\sqrt{(j+1)(B+j^2/n)}$ with a sufficiently large absolute $A$. Take $c$ sufficiently small and $B/h$ sufficiently small that $t_j\le j/2$ on every occupied bin. After deleting words whose output at any specified reading has information below $H_x-t_j$, the union bound leaves at least half the fair word mass: the failure probability per mark and permutation is at most $\exp[-t_j^2/(4(j+1))]$. For each surviving word, the total mass of words agreeing with it at some marked reading is at most
```math
 L\sum_{j=\lfloor h\rfloor}^{\lfloor cn\rfloor}
           \exp\{C(1+j^2/n)-j+t_j\}.
```
This is at most $\exp[-h+O(h\sqrt{h/n}+\sqrt{hB}+B)]$. Indeed the exponent before the external factor is bounded by $-j+C'(1+j^{3/2}/\sqrt n+\sqrt{jB})$ for $j\ge h-1$. The latter has derivative at most $-1/2$ throughout the range, by the choices of $c$ and $B/h$, so the sum is bounded by a constant times its first bound. Select a remaining word and remove all words agreeing with it at any reading until the surviving set is exhausted. Each step spends at most the displayed mass, which proves (7) for $L\le 2n$ and more generally replaces $\ln(2n)$ there by $\ln(2nL)$ when this logarithm is $o(h)$. All constants are uniform in the prime and in the chosen permutations.

## Matching all the conjugate lanes

Set $\phi=(1+\sqrt5)/2$. The three weights $1,\phi,\phi^2=1+\phi$ give seven distinct ordinary endpoints. The bipartite graph on these endpoints is the union of four single edges, one $K_{1,2}$ and one $K_{2,1}$. Indeed the only repeated sum comes from the words supported on $`\{2\}`$ and $`\{0,1\}`$. Reversal sends those words to two distinct endpoints, neither of which is that common value. The reversed repetition has the opposite pattern.

For every odd $m$, put $\alpha=\phi^{1/m}>0$ and $K=\mathbb Q(\phi)$. The polynomial $T^m-\phi$ is irreducible over $K$. First $\phi$ is no odd prime $`q`$th power in $K$. A putative root $v$ is an algebraic integer and a unit. At the positive real embedding $1<v<\phi$, while $N_{K/\mathbb Q}(v)=-1$. Thus the integer trace $v-1/v$ would lie strictly between zero and one. For a prime $q$, reducibility of $T^q-y$ over a field of characteristic zero forces $y$ to be a $`q`$th power there: the product $a$ of the roots of a proper monic factor of degree $0<j<q$ lies in the field and satisfies $a^q=y^j$, so Bézout gives the root. Induct along the prime factors of $m$. Once $T^k-\phi$ is irreducible, the relative norm of its positive real root $y$ down to $K$ equals $\phi$ since $k$ is odd. A $`q`$th root of $y$ in $K(y)$ would yield a $`q`$th root of $\phi$ in $K$ by norm. This proves irreducibility at the next stage, hence $[\mathbb Q(\alpha):\mathbb Q]=2m$.

At width $3m$ the sites in each of the $m$ classes modulo $m$ give one three-site golden-ratio word. The powers $1,\alpha,\ldots,\alpha^{m-1}$ form a basis over $K$, so equality of native first readings holds separately on every class. The same statement at $\alpha^{-1}$ holds since the inverse powers are another basis. Reindex the second reading by the reversed lane order, or omit its overall nonzero factor $\alpha^{3m-1}$. The native bipartite graph is the tensor product of $m$ copies of the three-site graph: adjacency is required in every coordinate. In each component with $a$ left-centered stars and $b$ right-centered stars, the tensor product is a complete bipartite graph with matching number $2^{\min(a,b)}$. The native support and matching are therefore
```math
  7^m,\qquad
  N_m=\sum_{a+b\le m}\frac{m!4^{m-a-b}}{a!b!(m-a-b)!}2^{\min(a,b)} .
                                                                    \tag{4}
```
With $Z=4+2\sqrt2$ let $T_m$ be the sum of $m$ independent steps on $-1,0,1$ of probabilities $\sqrt2/Z,4/Z,\sqrt2/Z$. Then $N_m=Z^m\mathbb E 2^{-|T_m|/2}$ and
```math
 N_m\sim \frac{1+2^{-1/2}}{1-2^{-1/2}}
             \sqrt{\frac{Z}{4\pi\sqrt2\,m}}\ Z^m .
                                                                    \tag{5}
```
For a direct local limit proof the step characteristic function is $f(t)=(4+2\sqrt2\cos t)/Z$, positive on $[-\pi,\pi]$ and strictly less than one away from zero. Its expansion is $1-(\sqrt2/Z)t^2+O(t^4)$. Fourier inversion and $t=s/\sqrt m$ give $`\sqrt m\,\Pr(T_m=j)\to\sqrt{Z/(4\pi\sqrt2)}`$ for each fixed integer $j$: dominate $f(t)^m$ near zero by $e^{-cmt^2}$ and use geometric decay off that neighborhood. Since $f(t)^m\ge0$, the mass at any $j$ is at most the mass at zero, allowing the limit to be summed with the weights $2^{-|j|/2}$.

## Keeping the natural width at the reducing primes

Put $X=2^n$, $z=(\ln n)/10$ and $P_z=\prod_{q\le z}q$ over primes. Take the largest $m\le n/3$ satisfying $m\equiv1\pmod {P_z}$. It is odd for large $n$, and the prime number theorem gives $P_z=n^{1/10+o(1)}$. Hence $0\le s=n-3m\le3P_z=o(\sqrt m)$. At width $n$ exactly $s$ residue classes modulo $m$ give four-site golden words and the other $M=m-s$ classes give three-site words. Reversing the full word permutes lanes of each length. After relabeling the right vertices the graph is the tensor product of these lane graphs. The four-site golden graph has four single-edge components and four paths of length three, each a bipartite graph with a perfect matching. This is obtained by enumerating the subsets of $1,\phi,1+\phi,1+2\phi$, or by the linked exact check. Its total number of vertices on either side is twelve. Every component $J$ in its $s$-fold bipartite tensor product is balanced with a perfect matching: each choice of component types has the product of their perfect matchings, whose edges are contained in its own connected components. If the sides of $J$ have $v$ vertices each, then $K_{A,B}\otimes J$ has maximum matching of size $v\min(A,B)$ by using a fixed matching within $J$ and saturating the smaller side in each copy of $K_{A,B}$. Consequently the full-width native ordinary endpoint and matching counts are exactly
```math
                     A_n=12^s7^M,\qquad B_n=12^s N_M.
```

At primes in $X\le p<2X$ with $p\equiv1,4\pmod5$, the polynomial $T^2-T-1$ has two distinct roots $y$. Except for $O(X/(\ln X\ln\ln n))$ primes in the dyad we also have $\gcd(m,p-1)=1$. Apply Brun–Titchmarsh to $1\pmod q$ for each distinct prime $q\mid m$. Every such $q$ lies between $z$ and $m$, and $\sum_{q\mid m}1/(q-1)\ll (\ln m)/(z\ln z)\ll1/\ln\ln n$. There is then a unique $`m`$th root $x$ of each $y$ modulo $p$. Outside a further $O(X^{2/3})$ primes both have order greater than $p^{1/3}$. Indeed any exception divides one of the nonzero integer norms $N_{K/\mathbb Q}(\phi^j-1)$ for $j\le(2X)^{1/3}$. The sum of their log absolute values is $O(X^{2/3})$, since the two conjugates of $\phi$ have moduli $\phi$ and $1/\phi$. The order of $x$ is at least that of $y$. The standard prime number theorem in progressions gives the split primes relative density one half, including within these dyads. [Arithmetic progressions and the Brun–Titchmarsh inequality](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)

Choose one word for each distinct native endpoint, and separately one word per edge of a maximum native matching at width $n$. The minimal polynomial of $\alpha$ is $T^{2m}-T^m-1$ and its Mahler measure is $\phi$, by taking the two sets of $`m`$th roots of the roots of $T^2-T-1$. A difference $D$ of two chosen words that is nonzero at $\alpha$ has nonzero integer norm with
```math
 \ln |N(D(\alpha))|\le 2m\ln n+(n-1)\ln\phi .
```
The analogous bound at $\alpha^{-1}$ follows either by reversal or by its reciprocal polynomial, of the same measure. Each such norm has at most $O(\ln n)$ prime divisors in the dyad. For any reducing root $x$, a collision between the corresponding modular first endpoints makes $p$ divide this norm; a collision on the second coordinate uses the reciprocal norm. Thus summing the number of prime divisors over the ordinary representative pairs costs $O(A_n^2\ln n)$. Sum separately over both coordinates of the pairs of selected matching edges for a cost $O(B_n^2\ln n)$.

For some absolute $\eta>0$, apart from $O(X^{1-\eta})$ primes these two counts of colliding pairs at each prime are at most $A_n X^{-\eta}$ and $B_n X^{-\eta}$ respectively, simultaneously for every reducing root. Indeed $B_n\le A_n=X^{\log_8 7+o(1)}$, so choose $2\eta<1-\log_8 7$ and use averaging. From the ordinary representatives delete at most one word per colliding pair, and likewise from the matching representatives. Projection to residues cannot increase the matching number: preimages of distinct left and right endpoints remain distinct. Consequently, at every remaining eligible prime and both marks,
```math
 (1-X^{-\eta})A_n\le |S_n(x)|\le A_n,\qquad
 (1-X^{-\eta})B_n\le\nu_n(x)\le B_n .
```
At the prime $p=881$, the two marks $x=588,439$ have order 176 and satisfy $x^6-x^3-1=0$. At the actual binary width nine, both give exactly 343 ordinary endpoints and a maximum matching of size 246. The finite verification enumerates all 512 words, checks every component, and computes the regularized matching count at activity $1/512$ as approximately $0.99436578$. [Exact finite verification](verify_reversal_matching_at_golden_radicals.py)

This proves (1) at full width. The exceptional counts in dyads are $o(X/\ln X)$ and sum to zero relative density among the split primes. The same proof also allows $m$ odd prime at the widths $n=3m$; in this case (5) transfers without four-site factors. The estimates depend on explicit nonzero norms and require no splitting theorem in the varying degree-$`2m`$ field.

## The logarithmic annulus and its regularized count

For the actual modular graph write $Z_p(t)=\sum_j m_jt^j$, where $m_j$ is its number of matchings with $j$ edges. Denote by $\lambda>0$ the squared positive roots of its ordinary matching polynomial, with multiplicity. Thus $Z_p(t)=\prod_\lambda(1+t\lambda)$. There are $\nu_n(x)$ roots and $\sum\lambda$ is the number of edges. The matching-root theorem gives real roots, interlacing under vertex deletion, and $\lambda\le4\Delta$ when the maximum degree is $\Delta$. [Matching-polynomial identities and source](reading-ordinary-prime-subset-sums-from-the-matching-spectrum.md)

At both marks of the density-one family among split primes in (1), two different activities give the following limits. At $t=2^{-n}$,
```math
       \max_\lambda\frac{t\lambda}{1+t\lambda}\longrightarrow0,\qquad
       \frac{t Z_p'(t)}{Z_p(t)}=\sum_\lambda\frac{t\lambda}{1+t\lambda}
                         \longrightarrow1.                              \tag{8}
```
The binary width alone specifies this activity. For the main annulus put $q=\sqrt2/(4+2\sqrt2)$ and $\sigma^2=q(1-2q)/2$. For a uniform root with multiplicity,
```math
 \frac{\log_2\lambda-qM}{\sigma\sqrt M}\ \Longrightarrow\ N(0,1).
                                                                    \tag{9}
```
Writing $\Phi$ for the standard normal distribution function, every fixed real $b$ consequently gives
```math
 t=2^{-qM-b\sigma\sqrt M}\quad\Longrightarrow\quad
           \frac{t Z_p'(t)}{\nu_n(x)Z_p(t)}\longrightarrow 1-\Phi(b).
                                                                    \tag{10}
```
An interval of $b$ values of fixed positive length selects a positive proportion of the exponentially many roots. All exceptional sets in (8)–(10) are independent of $b$.

First consider the native graph. Both lane lengths are at most four, and the two minimal polynomials of $\phi$ and $\phi^{-1}$ are the distinct quadratics $T^2-T-1$ and $T^2+T-1$. Thus no nonzero signed difference of degree at most three can vanish at both. The per-lane representations show that every one of the $2^n$ full words gives a different native graph edge. For each native left vertex $u$ weight it by the proportion of words at that vertex. Its possible aliases with any other native left vertex cost altogether $O(A_n\ln n)$ prime divisors across all its partners by the norm bound. Sum with these weights, and likewise for right vertices. The resulting sum over dyadic primes of the mass of words with an alias on either side at some reduction is $O(A_n\ln n)$. Averaging as above leaves this mass $o(1)$ uniformly except at $O(X^{1-\eta})$ primes for some fixed $\eta>0$. After removing these words, the remaining native edges stay distinct after reduction. Hence $\sum\lambda=(1-o(1))2^n$. Also $\Delta\le A_n=o(2^n)$ at every reduction. Squeezing the sum in (8) between $t\sum\lambda/(1+t\max\lambda)$ and $t\sum\lambda$ proves both limits.

Next give every native squared positive root equal weight. In a tensor piece $K_{A,B}\otimes J$, orient the complete bipartite factor so $A\le B$. This piece contributes $vA$ roots. Their arithmetic mean is $`B|E(J)|/v\le B\,2^s`$, since the degree in each four-site lane is at most two. Their geometric mean is at least $B/e$. Indeed their product is the number of maximum matchings and this is at least $((B)_A)^v$ by a perfect matching in $J$, where $(B)_A=B(B-1)\cdots(B-A+1)$. The geometric mean of the largest $A$ integers in $[1,B]$ is at least that of all $B$, which is at least $B/e$ by integrating the logarithm. Thus the uniform root in each piece satisfies $\mathbb E|\ln(\lambda/B)|=O(1+s)$: its mean log ratio is at least $-1$ and its positive part has expectation at most $\ln(1+2^s)$ by concavity of $\ln(1+t)$. Since $s=o(\sqrt M)$, this is $o(\sqrt M)$ uniformly.

The root-weighted multiplicity of a component of the three-site lanes is proportional to $2^{\min(a,b)}$, independently of the four-site factors which supply the common total multiplier $12^s$. Here $\log_2 B=\max(a,b)$. Under this law $a-b$ is tight. Indeed it has probabilities proportional to $2^{-|j|/2}\Pr(T_M=j)$, and the mass at each $j$ before tilting is bounded by the mass at zero. Marking $a+b$ in (4) by $e^{u(a+b)}$ replaces $Z$ in the Fourier proof by $Z(u)=4+2\sqrt2 e^u$ and the single-step probabilities by $\sqrt2 e^u/Z(u),4/Z(u),\sqrt2 e^u/Z(u)$. That local limit proof is uniform for $u$ in a small closed interval around zero, as its Gaussian domination and decay off zero can be chosen uniformly. The marked sum is $Z(u)^M$ times $M^{-1/2}(c(u)+o(1))$ with $c(u)>0$ continuous. Set $u=t/\sqrt M$ for each fixed real $t$. The first and second derivatives of $\ln Z(u)$ at zero are $2q$ and $2q(1-2q)$. The ratio of the two marked sums therefore gives the normal moment generating function for the centered and scaled $a+b$. Since $\max(a,b)=(a+b+|a-b|)/2$, the estimate on $\ln(\lambda/B)$ proves (9) natively.

It remains to transfer an entire root count. Over the dyad the sum of the numbers of unordered pairs of native vertices on the same side that alias at some reduction costs $O(A_n^2\ln n)$. Here
```math
     \frac{A_n^2}{X B_n}
       =\exp\left[M\ln\frac{49}{8(4+2\sqrt2)}+o(M)\right],
```
which decreases exponentially. Thus, outside $O(X^{1-\eta'})$ primes, for some $\eta'>0$, the number of alias pairs on either side together is $o(B_n)$ uniformly. Deleting all their incident vertices in the native graph and all their images in the reduced graph leaves isomorphic induced graphs. At most twice the number of pairs native vertices are removed, and no more reduced vertices. By interlacing, the numbers of positive roots above any prescribed threshold in the two graphs differ by $o(B_n)$ simultaneously at all thresholds. Also $\nu_n(x)=(1-o(1))B_n$. This proves (9) at the prime. Finally $t\lambda/(1+t\lambda)$ tends uniformly to the appropriate zero or one outside $|\log_2\lambda-qM-b\sigma\sqrt M|\le\delta\sigma\sqrt M$ for each fixed $\delta>0$. Apply (9) and let $\delta\downarrow0$ to get (10).

## The spectrum of the unsigned matrix of actual word counts

At the same prime put $`W_p(a,b)=\#\{U:U(x)=a,\ x^{n-1}U(x^{-1})=b\}`$. This matrix uses every original binary word with positive weight one. For the preceding density-one set of split primes, after another exceptional set of zero density has been removed, put $R=6^M12^s$. Then
```math
 \mathrm{rank}\,W_p=(1-o(1))R,\qquad
 \frac{\log_2\lambda-M/3}{\sqrt{2M/9}}\ \Longrightarrow\ N(0,1),
                  \qquad \lambda\text{ uniform on the positive eigenvalues of }W_p^*W_p .
                                                                    \tag{11}
```
The sampling counts multiplicity. As in (10), with $t=2^{-M/3-b\sqrt{2M/9}}$ the normalized trace $`R^{-1}\mathrm{Tr}(t W_p^*W_p(I+t W_p^*W_p)^{-1})`$ tends to $1-\Phi(b)$. In particular the rank exponent for this individual unsigned operator is $\ln6/3$; the matching-root count has exponent $\ln(4+2\sqrt2)/3$. The matrices in (11) use the exact representation counts even at endpoints merged by reduction.

In characteristic zero the word count matrix is the zero-one adjacency already computed. Partition its left vertices into groups as follows. Choose a connected component in each of the $M$ three-site factors, thus choosing a bipartite tensor component $K_{A,B}$, and choose one vertex on the left of the four-site tensor product. Take the $A$ native rows above this choice as one group. Use the same partition on the right, with group size $B$. There are $R$ groups on each side. Write $U_0,V_0$ for the matrices of their normalized indicator columns; these are isometries since the groups partition each side. The native matrix is exactly $`U_0 D V_0^*`$ with $D$ block diagonal over the three-site component choices. Its block is $\sqrt{AB}$ times the biadjacency matrix of the $s$ four-site factors. In one four-site factor each of its four length-three paths has a matrix equivalent by row and column permutations to the two-by-two upper unitriangular matrix with its third nonzero entry one. This has singular values $\phi,\phi^{-1}$. A single-edge component has singular value one. Thus the four-site matrices are invertible and their tensor product has log singular values bounded by $s\ln\phi$. For three-site components, $AB=2^j$ when $j$ of the $M$ chosen factors are stars. Under uniform component choices, $j$ is binomial with parameters $M,1/3$. Each such block contributes the same $12^s$ nonzero eigenvalues. The binomial central limit theorem and $s=o(\sqrt M)$ prove (11) for $D$.

After reduction sum the rows with the same reduced index on each side, which is exact because $W_p$ counts words with multiplicity. Write $`W_p=L_p D T_p^*`$ where $L_p,T_p$ are the two compressed indicator matrices, padded to $p$ rows. We show that $L_p$ is within squared Frobenius distance $O(R X^{-c})$ of a matrix with orthonormal columns for some absolute $c>0$. The argument for $T_p$ is identical and applies simultaneously. Denote the native groups by $I_i$, of sizes $d_i$. For $u\in I_i$, give it weight $1/d_i$, so the total native weight is $R$. A vertex is aliased if another native vertex reduces to its residue. For each $u$ this can happen at at most $O(A_n\ln n)$ primes, summed over all other vertices. Hence the total aliased weight summed over the dyad, using any reducing roots or counting the union of possible aliases, is $O(RA_n\ln n)$. Also sum over the ordered pairs of distinct vertices in the same $I_i$ having equal reduction, giving each pair weight $1/d_i$. Across the dyad this costs $O(A_n\ln n)$ by the same norm bound. Since $A_n=X^{\log_8 7+o(1)}$, both amounts at an individual prime are together at most $RX^{-c}$ outside $O(X^{1-c})$ primes for small enough $c>0$.

Delete from $L_p$ the entries at all aliased images, giving $L_0$. The squared Frobenius norm of the removed entries equals the aliased weight plus the weighted same-group count of ordered distinct pairs, by squaring the number of sites from a group at each residue before dividing by $d_i$. The surviving columns are orthogonal and have squared norms at most one. The sum of their squared norm deficits from one is exactly the aliased weight. Normalize their nonzero columns, completing the zero columns to an orthonormal set since $p\ge R$. The resulting isometry $U$ satisfies $`\|L_0-U\|_F^2\le RX^{-c}`$, by $(1-a)^2\le1-a^2$ on $[0,1]$, whence $`\|L_p-U\|_F^2\le4RX^{-c}`$.

Split $L_p-U$ by its singular values at $\delta=X^{-c/4}$. Removing a matrix of rank $O(RX^{-c/2})$ leaves an operator of norm at most $\delta$. Apply the same construction to $T_p$. Dropping those two small-rank terms from the product changes $W_p$ by rank $O(RX^{-c/2})$. In the remaining product both outside maps have singular values in $[1-\delta,1+\delta]$. Polar decomposition and the min-max principle put each of its $R$ positive singular values within factors $(1\pm\delta)^2$ of the correspondingly ordered singular value of $D$. A rank perturbation of size $r$ changes any singular-value tail count by at most $r$, by taking the kernel of the perturbation in the min-max principle. This proves (11), including its rank assertion since $`\mathrm{rank}\,W_p\le R`$ exactly. The trace limit follows from the same threshold argument as (10).

## Vanishing terms in one annulus of the individual unsigned operator

The eigenvalue count and the squared-norm mass of $W_p$ emphasize different annuli. For fixed $a<b$ write $L_z=2^{M/2+z\sqrt M/2}$, take $t=2^{-n}$ and use the eigenvalues of $`W_p^*W_p`$. At the same two marks, except for a further zero-density subset of split primes,
```math
 \liminf\ \sum_{L_a<\lambda\le L_b}\frac{t\lambda}{1+t\lambda}
                         \ \ge\ \Phi(b)-\Phi(a)>0 .                       \tag{12}
```
Each summand is at most $tL_b=2^{-5n/6+o(n)}$. This conclusion uses a single prescribed range of the positive spectrum at the original word width. Equation (12) is a lower bound; the proof allows extra mass from simultaneous modular collisions.

To prove it, first weight the squared singular values of the native matrix by their magnitudes. The total is $2^n=X$. In a three-site factor, the four single edges contribute weight four at eigenvalue one, and the two stars contribute weight four at eigenvalue two. The $M$ independent factors therefore give a binomial variable with parameters $M,1/2$ for the base-two logarithm under this sampling. The $s$ four-site factors change that logarithm by $O(s)=o(\sqrt M)$ as above. For every fixed $u<v$ the native squared singular values between $L_u$ and $L_v$ thus have sum $(\Phi(v)-\Phi(u)+o(1))X$.

Delete all endpoints with aliases at the prime. The remaining native matrix is exactly a submatrix $C$ of $W_p$. Its entries count one word each, and by the word-weighted alias estimate used in (8), $`\|C\|_F^2=(1-o(1))X`$. Write $\lambda_i^0$ and $\lambda_i^C$ for the nonincreasing squared singular values of the native matrix and this submatrix, padded with zeros. Then $\lambda_i^C\le\lambda_i^0$ and $\sum_i(\lambda_i^0-\lambda_i^C)=o(X)$. In particular the same lower bound $(\Phi(v)-\Phi(u)-o(1))X$ holds for the sum of the $\lambda_i^C$ in $(L_u,L_v]$. To see this first retain the native values in $(L_{u+\delta},L_v]$. Dropping below $L_u$ from that interval costs at least $(1-2^{-\delta\sqrt M/2})\lambda_i^0$ in the total loss. Then let $\delta\downarrow0$.

Finally $`\|W_p\|_F^2-X`$ counts ordered pairs of different words agreeing in both readings. Each such pair has a nonzero native difference in at least one reading, so it can contribute at no more than $O(\ln n)$ primes in the dyad, summed even over the union of possible marks. Summing over all pairs costs $O(X^2\ln n)$. Except at $o(X/\ln X)$ primes this gives $`\|W_p\|_F^2\le X n^3`$ simultaneously at both marks. There are therefore at most $X n^3/L_b$ squared singular values above $L_b$ in $W_p$. In the sorted list of the clean matrix, discard these first indices. Their total cost from the energy in $(L_{a+\delta},L_{b-\delta}]$ is at most $Xn^3L_{b-\delta}/L_b=o(X)$. At every remaining index in the retained interval the actual eigenvalue dominates the clean eigenvalue by submatrix interlacing, and lies in $(L_a,L_b]$. This gives the lower bound for the sum of $\lambda/X$ there. Dividing by at most $1+L_b/X=1+o(1)$ and letting $\delta\downarrow0$ proves (12).

The location $\lambda=X^{1/6+o(1)}$ in (12) varies with the algebraic source. For example let $\beta$ be Lehmer's degree-ten Salem number, $1.17628<\beta<1.17629$. Infinitely many primes split completely in its field; on a positive density of primes splitting in the Galois closure the reducing marks have order $>p^{1/3}$. The latter claim follows by summing the $O(j+1)$ logarithms of the norms of $\beta^j-1$ through $j\le(2X)^{1/3}$, exactly as above. At all sufficiently large such primes, $n^{10}\beta^{n-1}<p$ identifies the native and reduced partitions. The ordinary support lies between $\beta^{n-1}$ and $O((1+n)^{10}\beta^{n-1})$ by the real embedding and integral packing. The rank of any matrix on these endpoints is at most $|S_n(x)|$. For each $\theta<1-\log_2\beta$ this forces
```math
     \sum_{\lambda\le X^\theta}\frac{\lambda/X}{1+\lambda/X}
             \le |S_n(x)|X^{\theta-1}=o(1)
```
throughout this family despite its exponential ordinary growth. In particular the same annulus that contributes positive limiting mass in (12) contributes zero in the limit here. [Salem embedding, support and norm bounds](how-many-colors-the-binary-trace-graph-at-a-salem-number-needs.md)

## The matching exponent of any fixed block graph

More generally take any finite bipartite graph $G$ with at least one edge. For a probability law $\pi$ on its edges, let $H(\pi_L)$ and $H(\pi_R)$ be the two marginal Shannon entropies in nats. The exponential rate for maximum matchings in independent copies is
```math
 \lim_{m\to\infty}m^{-1}\ln\nu(G^{\otimes m})
       =\max_\pi\min\{H(\pi_L),H(\pi_R)\}.                              \tag{6}
```
Group tensor edges by their counts of each component edge, giving at most $(m+1)^{|E(G)|}$ different types. A matching of any one type with normalized counts $\pi$ can use at most the smaller of its two marginal type class sizes. Each type class has size between $e^{mH}/(m+1)^C$ and $e^{mH}$ for the relevant marginal entropy, with $C$ depending only on the finite graph, by the multinomial coefficient bounds. For the lower estimate take a type tending to a maximizing law. The graph of just its edges between its marginal type classes is biregular since coordinate permutations act transitively on each class. Counting edges incident to a subset on the smaller side gives Hall's condition. It has a matching saturating the smaller side, which proves (6).

If $G$ is symmetric on two copies of the same finite set $S$ of non-isolated vertices, the right side is the maximum of $H(\mu)$ over the single marginal $\mu$ of symmetric edge laws. Symmetrizing any edge law and using concavity proves this assertion. Its exponential is also
```math
            \min\left\{\sum_{u\in S}w_u:w_u>0,\ w_u w_v\ge1
                                             \text{ on every edge }uv\right\}.
```
Indeed the inequality $H(\mu)\le\ln\sum w_u-\sum\mu_u\ln w_u$ puts every feasible marginal entropy below the log of this minimum. Conversely the maximizing marginal $\mu$ has all entries positive since every vertex occurs in an edge. The feasible marginals are the convex hull of the equally weighted edge endpoints, counting a loop twice at the same vertex. The directional derivative of entropy at $\mu$ towards each such vertex of the hull is nonpositive. It gives $\mu_u\mu_v\ge e^{-2H(\mu)}$ on every edge. The choice $w_u=e^{H(\mu)}\mu_u$ attains equality. In particular the tensor matching rate is $\ln |S|$ precisely when the uniform marginal is feasible, equivalently when $G$ has a perfect matching by Hall's theorem. Equations (4) and (5) compute the first strict example used above.

A uniform positive lower bound for the scalar support exponent at all high orders is still missing. Equation (2) transfers that question to a graph defined by the prime and the ordinary words. Equation (3) controls the size of the transfer loss precisely in the regime of a possible counterexample, and (1) quantifies how much can be lost at explicitly described positive rates.
