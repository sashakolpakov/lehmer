# Scalar multiplication and the Lipschitz norm of the ordinary endpoint graph

Let $p$ be prime, $y\in\mathbb F_p^\times$, $n=\lfloor\log_2p\rfloor$ and $A=S_n(y)$ the set of binary subset sums of $1,y,\ldots,y^{n-1}$. Give the additive group $C_p$ its Cayley distance with generating set $B_1=A-A$. Its radius-$k$ ball $B_k$ consists of sums on those same sites with integer coefficients between $-k$ and $k$. Write $\|x\|$ for distance to zero and define the Lipschitz norm of multiplication by $a$ by

$$
  \mathcal L_y(a)=\max_{x\in B_1}\|ax\|.
$$

Let $F$ be a fixed integer Laurent polynomial with $\rho=\max_{|z|=1}|F(z)|>1$. There is a density-one set of primes with the following property. Consider multipliers of order above $p^{1/3}$ with $\ln|A|=o(n)$. Choose the small-measure unit from the short ordinary collision catalogue, and suppose its degree $d$ satisfies $d\ln n=o(\ln p)$. For every integer sequence $t\to\infty$ with $\ln t=o(\ln p)$,

$$
  \ln\mathcal L_y(F(y)^t)
      =(1+o(1))\min\{t\ln\rho,(\ln p)/d\}.
$$

The second scale is the leading logarithm of the graph diameter. The operator can choose any single jump as its input. This permits the estimate even when $t$ grows more slowly than $\ln n$. [Short ordinary collision catalogue](which-short-ordinary-subset-sums-give-independent-power-lists-at-a-slow-prime.md#counting-nonnative-equalities-in-the-prime-field) · [Ball volumes and diameter](when-powers-of-two-three-term-sums-reach-the-diameter-of-the-ordinary-endpoint-graph.md#ball-volumes-and-the-diameter-at-every-reduction)

## Bounding shifts using only the finite graph

Decomposing a shortest path into jumps gives $\|ax\|\le\mathcal L_y(a)\|x\|$. This proves both the Lipschitz interpretation and submultiplicativity. The triangle inequality gives subadditivity, and symmetry gives $\mathcal L_y(-a)=\mathcal L_y(a)$.

For a positive stride $r$, put $m_0=\lfloor(n-1)/r\rfloor$. If $2^{m_0+1}>|A|$, two binary words on $1,y^r,\ldots,y^{r m_0}$ agree. Removing common digits and initial zero positions gives a signed relation on $z=y^r$ of degree $1\le m\le m_0$ with both end coefficients of modulus one.

Partition the $n$ original positions by their residues modulo $r$. Apart from its initial scalar each class has positions $1,z,\ldots,z^{L-1}$ with $L\ge m$. Multiplication by $z$ creates only the overflow $z^L$ on that class. Multiply the relation by $z^{L-m}$ to replace that term by a signed combination of the original class positions. For multiplication by $z^{-1}$, multiply the same relation by $z^{-1}$ and solve for its first term. In either direction each coefficient of the output has modulus at most two. Distinct classes have disjoint positions, so $\mathcal L_y(y^{\pm r})\le2$.

For a slow sequence take $r_0=\lfloor(n-1)/\lceil\log_2|A|\rceil\rfloor$. This tends to infinity and the test holds at every $1\le r\le r_0$. Decomposing $j$ into shifts of size at most $r_0$ gives $\mathcal L_y(y^j)\le2^{\lceil |j|/r_0\rceil}$, including $\mathcal L_y(1)=1$.

Choose $D\ge1$ with all exponents of $F$ in $[-D,D]$. Parseval's identity and Cauchy–Schwarz bound the sum of the absolute coefficients of $F^t$ by

$$
 C_t=\sum_j |[T^j]F^t|
       \le (2Dt+1)^{1/2}\rho^t.
$$

Consequently $\mathcal L_y(F(y)^t)\le C_t\,2^{\lceil Dt/r_0\rceil}$. Its logarithmic upper bound is $t\ln\rho+o(t)$ for $t\to\infty$. The diameter gives a second upper bound independently of $t$.

## Every reduction of a specified unit through the critical scale

Here the hypotheses concern a sequence of specified algebraic units $\alpha$, with minimal polynomial $P$, such that $P(y)=0\bmod p$. Write $H=\ln M(P)$, $d=\deg P$, $Q=\ln p$. Assume $H\to0$, $d\to\infty$ and $d\ln n=o(Q)$. The primes and reducing roots may otherwise be arbitrary. In particular, no ordinary partition transfer or multiplicative order cutoff is required in this section. The conjugate box estimate gives $\ln |A|\le d\ln(24n)+(n-1)H=o(n)$, so the finite upper bound applies. The diameter estimate at every such reduction gives the second upper bound $(1+o(1))Q/d$ for the logarithm. [Every-reduction estimates](when-powers-of-two-three-term-sums-reach-the-diameter-of-the-ordinary-endpoint-graph.md#ball-volumes-and-the-diameter-at-every-reduction)

The conjugates approach the unit circle in modulus since their moduli lie in $[e^{-H},e^H]$. Their angular measures tend to normalized arclength by Bilu's theorem, as the absolute height is $H/d\to0$ and the degrees tend to infinity. In particular, for fixed $1<R<\rho$ there is an embedding $\sigma$ with $|F(\sigma\alpha)|>R$ for all sufficiently large sequence members. This argument also covers roots of unity of unbounded degree. [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

Define $B_k(\alpha)$ using the same coefficient boxes evaluated at $\alpha$. Choose $b\in B_1(\alpha)$ maximizing $|\sigma b|$, and choose one of its signed representatives. Since $1\in B_1(\alpha)$ the maximum is positive. The maximum over $B_k(\alpha)$ is exactly $k|\sigma b|$ by the triangle inequality and the choice of $kb$. For $k<|F(\sigma\alpha)|^t$ every $E\in B_k(\alpha)$ therefore gives a nonzero algebraic integer

$$
 U_E=F(\alpha)^t b-E.
$$

If $\mathcal L_y(F(y)^t)\le k$, the image of this particular $b$ lies after multiplication in $B_k(y)$, so $p$ divides the norm of at least one $U_E$. This follows from the reduction homomorphism $\mathbb Z[\alpha]\to\mathbb F_p$ and also holds for Laurent polynomials because $\alpha$ is a unit.

For a finite sufficient test, take any embedding and the corresponding maximizing $b$ as above. Clearing negative exponents by $\alpha^{Dt}$ leaves the absolute norm unchanged and produces a polynomial of degree at most $n-1+2Dt$ with coefficient sum at most $n(C_t+k)$. Consequently

$$
  k<|F(\sigma\alpha)|^t,\qquad
  [n(C_t+k)]^d e^{(n-1+2Dt)H}<p
     \quad\Longrightarrow\quad \mathcal L_y(F(y)^t)>k.
$$

Fix $\epsilon>0$ and let $t\to\infty$ with $t\ln\rho\le(1-\epsilon)Q/d$. Take $k=\lfloor R^t\rfloor$. The logarithm of the norm bound is at most $dt\ln\rho+O_F(d\ln(2n)+(n+t)H)$, since $t=O_F(n)$ here. The error is $o(Q)$. Letting $R$ increase to $\rho$ proves $\ln\mathcal L_y(F(y)^t)\sim t\ln\rho$ at every such reduction.

Suppose now that $F$ has at least two nonzero terms and $dt\ln\rho/Q\to1$. Define $\psi(\theta)=\ln^+|F(e^{i\theta})|/\ln\rho$, with $\ln^+0=0$. This continuous function takes values in $[0,1]$ and is strictly below one on an open arc. Indeed the extreme exponents of $F$ give a unique nonzero coefficient at their positive difference in $|F|^2$ on the circle. Fix $0<\beta<1$, set $k=\lfloor e^{\beta Q/d}\rfloor$ and choose $R<\rho$ sufficiently close that $R^t>k$. In each embedding $\tau$,

$$
  |\tau U_E|\le 2n\max(1,|\tau\alpha|)^{n-1}
             \max\{k,\max(1,|F(\tau\alpha)|)^t\}.
$$

After summing logarithms and dividing by $Q$, the first factor contributes $o(1)$. Equidistribution and uniform convergence of the radial evaluations to their circle values bound the limit superior of the remainder by the mean of $\max\{\beta,\psi(\theta)\}$, which is strictly below one. Thus every nonzero test norm is smaller than $p$. Letting $\beta$ increase to one proves $\ln\mathcal L_y(F(y)^t)\sim Q/d$ at every such critical reduction. A monomial $cT^j$ has constant modulus on the circle and the strict integral bound used here requires a varying modulus.

## A density-one estimate through subpolynomial times

Return to the high-order slow multipliers of the first statement. On $X\le p<2X$ impose $|A|\le e^{sn}$ for fixed small $s>0$. The short ordinary collision catalogue has $X^{O(s)+o(1)}$ labels and at most two choices of $n$. One may choose a factor marking $y$ in a shortest signed collision. At the retained primes its algebraic unit reproduces the ordinary equality partition, and its $H$ tends to zero with the slow-growth threshold. These assertions are the inputs from the catalogue. [Construction and representative counts](which-short-ordinary-subset-sums-give-independent-power-lists-at-a-slow-prime.md#counting-nonnative-equalities-in-the-prime-field)

Fix $1<R<\rho$ and $0<\epsilon<1$. For each eligible label, choose an embedding with $|F(\sigma\alpha)|>R$ and one maximizing probe $b$ for each width. At each integer $1\le t\le T$ use

$$
 k_t=\left\lfloor\min\{R^t,X^{(1-\epsilon)/d}\}\right\rfloor .
$$

The native tests against $B_{k_t}(\alpha)$ are all nonzero. The number of distinct native ball elements is bounded by $[8n(2k_t+1)]^d e^{(n-1)H}$. Choose one representative for each. Impose $d\ln(2n)/\ln X$ and $H$ below sufficiently small fixed constants depending on $\epsilon$. Then there are at most $X^{1-3\epsilon/4}$ representatives per label and time for large $X$. The finite norm estimate bounds each log absolute norm by $(t+1)(\ln(2X))^{O_F(1)}$ on this range, using $\ln(1+k_t)=O(\ln X)$. A nonzero norm therefore has at most $(t+1)(\ln(2X))^{O_F(1)}$ distinct prime divisors in the dyad.

Summing over times costs $O(T^2)$. Choose $s$ sufficiently small and take $T=\lfloor X^{\epsilon/16}\rfloor$. The union of all divisibility exceptions has size $O_{F,\epsilon,R}(X^{1-\epsilon/3})$ for sufficiently large $X$. At every remaining mark, $\mathcal L_y(F(y)^t)>k_t$ for all included times. Each fixed exponent cutoff $\epsilon/16$ eventually includes any sequence with $\ln t=o(\ln p)$.

For one density-one prime set, impose successive fixed margins $\epsilon\downarrow0$ and $R\uparrow\rho$, with their respective constant catalogue and degree cutoffs. On each dyad enforce a finite number of these tests tending to infinity sufficiently slowly that their union of exceptions is $o(X/\ln X)$. Every qualifying sequence eventually meets the cutoffs for each fixed test. Since both $t$ and $Q/d$ tend to infinity, taking logs and then letting the margins tend to their endpoints proves the stated norm law. The argument measures multiplication on the graph built from the ordinary subset sums. It leaves open whether the original set $A$ must have uniformly exponential size.

## Recovering the generators and radius from an unweighted graph

Fix $\epsilon>0$. Let $z$ be a high-order slow multiplier on the density-one prime set for exact ball lifting, and suppose $\ell\ge1$ and $|B_\ell(z)|\le p^{1-\epsilon}$. Let $\gamma$ be its nontorsion algebraic unit from the short-collision catalogue. This section has no degree restriction. For any nonzero $y\in\mathbb F_p$, any $k\ge1$ and any $a\in\mathbb F_p^\times$,

$$
   a B_k(y)=B_\ell(z)
       \quad\Longrightarrow\quad
       k=\ell,\qquad y\in\{z,-z,z^{-1},-z^{-1}\}.
$$

All four choices occur. Independent changes of sign on the sites preserve a signed coefficient box, and reversing the list identifies $B_k(z^{-1})=z^{1-n}B_k(z)$. [Uniform lifting of ball inclusions](when-an-extra-symmetry-of-the-ordinary-endpoint-graph-forces-exponential-growth.md#the-same-symmetry-throughout-the-unsaturated-balls)

First consider any presentation $B_\ell(z)=\{\sum_i c_i g_i: |c_i|\le k_i,\ c_i\in\mathbb Z\}$ with $k_i\ge1$. Give each generator $g_i$ its unique lift $\beta_i\in B_\ell(\gamma)$. Every partial sum obtained by adding signed copies within the coefficient bounds also belongs to the presented ball. Its native lift is the sum of the lifts of these copies. Inductively, the sum of two intermediate native elements and the negative of the next one lies in $B_{3\ell}(\gamma)$ and reduces to zero, so the kernel condition forces it to vanish. Every target point occurs. Thus the enlarged digit box on the $\beta_i$ is exactly the finite set $B_\ell(\gamma)$.

Take convex hulls in $\mathbb Q(\gamma)\otimes_{\mathbb Q}\mathbb R$. The target zonotope has $n$ distinct edge directions, those of $1,\gamma,\ldots,\gamma^{n-1}$. Indeed the powers are rational vectors, and proportional rational vectors have rational ratio. A rational power of this algebraic unit would be $\pm1$, contradicting nontorsion. Every nonzero segment of a zonotope has an edge in its direction, as one sees by maximizing a linear functional that annihilates only the segments parallel to it. Hence each nonzero $\beta_i$ equals $m_i\gamma^{j(i)}$ for a unique $j(i)$ and a nonzero integer $m_i$. The ratio is rational, and it is integral because $\gamma$ is a unit.

For each $j$ maximize such a functional for the direction $\gamma^j$. Every coefficient on a different direction must be at its maximizing endpoint. On the resulting edge the two discrete subsets are therefore translates of symmetric one-dimensional digit sets. Their midpoints coincide because their convex hulls are the same edge. Subtract the midpoint and divide by $\gamma^j$. This proves

$$
  \left\{\sum_{i:\ j(i)=j} c_i m_i:
            -k_i\le c_i\le k_i,\ c_i\in\mathbb Z\right\}
      =\{-\ell,-\ell+1,\ldots,\ell\}.
$$

Conversely these one-dimensional conditions, together with $g_i=m_i z^{j(i)}$ for the nonzero generators, suffice by direct addition. In particular, if there are exactly $n$ generators of common radius $k$, each edge direction has exactly one generator. Its multiples must fill the integer interval, forcing $m_i=\pm1$ and $k=\ell$.

Apply this to the $n$ generators $a y^j$ and denote their unique lifts by $\beta_j$. There is a permutation $\pi$ of $\{0,\ldots,n-1\}$ such that $\beta_j=\pm\gamma^{\pi(j)}$. To compare successive positions natively, observe that $|S_n(y)|\le|B_k(y)|\le p^{1-\epsilon}<2^n$ for large $p$. A signed collision on these $n$ sites gives $yB_k(y)\subset B_{2k}(y)$ by replacing the unique overflow. Consequently $y B_\ell(z)\subset B_{2\ell}(z)$. The digit-division bound $|B_{2\ell}(z)|\le |B_\ell(z)|\,|S_n(z)|^2\le p^{1-\epsilon/2}$ allows the exact inclusion lift with slack $\epsilon/2$. We obtain $\eta$ reducing to $y$ with $\eta B_\ell(\gamma)\subset B_{2\ell}(\gamma)$. Since $\eta\beta_j$ and $\beta_{j+1}$ have identical residues, the kernel condition on $B_{3\ell}(\gamma)$ gives equality for $j+1<n$. Thus $\eta=\pm\gamma^{\pi(j+1)-\pi(j)}$ at every step. Nontorsion makes all successive exponent differences equal. Such a permutation has common difference $1$ or $-1$, which proves the claimed four possibilities on reduction.

The classification also holds if the two unweighted undirected graphs are given only up to graph isomorphism. Remove zero from both connection sets, or keep the loop in both. The spectrum at the character $x\mapsto\exp(2\pi i x/p)$ determines its connection set up to multiplication by a nonzero residue whenever the other graph has the same spectrum. In detail, the eigenvalue has modulus strictly below the degree for the symmetric nonzero jumps here. Isomorphism gives equal degrees, so this eigenvalue matches one at a nonzero frequency of the other graph. The indicator difference for the two sets after that dilation has degree below $p$ and vanishes at a primitive $p$-th root. It is a multiple of $1+T+\cdots+T^{p-1}$, and its constant coefficient is zero because the loop convention agrees. Thus the sets coincide after dilation. Composing the resulting scalar isomorphism with any other isomorphism gives an automorphism of the target, whose only possibilities are translations and reflections by the ball symmetry theorem. Every isomorphism is therefore affine. The cardinality assumption ensures the target is a proper graph.

The directed graph with uncentered binary connection set $S_n(y)$ uses a different symmetry test. For $\operatorname{ord}_p(y)>n$ the sum of the sites is nonzero. The proper binary set has unique reflection center equal to half this sum, and a scalar stabilizer must fix that nonzero center. Thus its scalar stabilizer is trivial. Deleting zero leaves the same scalar stabilizer because scalar multiplication fixes zero and one may reinsert it. The complex character eigenspace argument then gives translations as its entire automorphism group. Full support at other widths would give the complete directed graph, with or without all loops, whose automorphisms are all vertex permutations. At the present width $2^n<p$ for odd primes, so the binary set is always proper. [Eigenvalues and directed connections](when-an-extra-symmetry-of-the-ordinary-endpoint-graph-forces-exponential-growth.md#detecting-the-symmetry-in-the-graph)

## An explicit growth bound from equal adjacency spectra

On a density-one set of primes, let $\operatorname{ord}_p(z)>2n^2$. If the radius-one undirected endpoint graph at $z$ has the same adjacency spectrum as the radius-$k$ graph at $y\ne0$, and either $k\ne1$ or $y\notin\{z,-z,z^{-1},-z^{-1}\}$, then

$$
                      |S_n(z)|>p^{1/3}.
$$

Thus this spectral condition yields exponential growth for the ordinary binary sums on the original sites. Both spectra count distinct jumps once and use the same loop convention.

To prove the contrapositive, write $T=X^a$ on $X\le p<2X$, with $a$ slightly above $1/3$. For large $X$, the hypothesis $|S_n(z)|\le p^{1/3}$ gives $|S_n(z)|\le T$. Use the random signed collision list and the bound on collapses of distinct representatives from the symmetry note. Outside $X^{2a+o(1)}$ primes it gives a reducing root of a native polynomial $P$ with binary support $A_0$ of size at most $2T$. The order assumption gives a nontorsion unit $\gamma$ at this label. [Catalogue, native counts and degree estimates](when-an-extra-symmetry-of-the-ordinary-endpoint-graph-forces-exponential-growth.md#the-exponents-for-the-two-jump-sets)

For $d=\deg P$, the first $d$ power sites give $d/n\le a+o(1)$. Hence two disjoint consecutive $d$-site bases fit. The disjoint-basis count in the same note gives $|A_0|\ge3^d$, so $d/n\le a/\log_2 3+o(1)<1/4$. Four such bases now fit, giving $d\le(a\ln X+O(1))/\ln5$. To bound $H=\ln M(P)$, set $h_0=\ln(4/3)$. At $h_0$, $1-e^{-2h_0}=7/16$. The first two positive terms of the native binary entropy bound give

$$
  I(h_0)\ge\frac7{32}+\frac{49}{3072}
               =\frac{721}{3072}>\frac{\ln2}{3}.
$$

For $a$ sufficiently close to $1/3$, $I(H)\le n^{-1}\ln(2T)$ and monotonicity therefore give $H<h_0$. The Dubickas–Konyagin count bounds the number of eligible polynomial labels by $X^{a h_0/\ln5+o(1)}$. [Polynomial count, equation (3)](https://nyjm.albany.edu/j/2024/30-37p.pdf#page=2)

It suffices to exclude all nonzero native elements of $B_3(\gamma)$ from the reduction kernel. The ball is a translate of $6A_0$, so the sharp comparison of digit alphabets bounds its cardinality by $(2T)^{\log_2 7}$. Each element has a signed representative with coefficient magnitudes at most three and width $n$, so its nonzero norm has logarithm $O(d\ln(3n)+nH)$. The combined exponent of the exceptions is at most

$$
  \max\{2a,\;a(\log_2 7+h_0/\ln5)\}+o(1).
$$

At $a=1/3$ both entries are strictly below one. Indeed $7^{16}<2^{45}$ and $4^{16}<3^{16}5^3$ bound the two summands in parentheses by $45/16$ and $3/16$, both strictly. All required margins persist for some $a>1/3$. Summing the exceptional dyads leaves a density-one prime set. [Sharp signed-alphabet comparison](https://github.com/sashakolpakov/solved-conjectures/blob/2e2b2f7b6115b89260263207564c5e4388ceea84/research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#how-many-signed-differences-a-binary-support-can-have)

The target ball is proper since $|B_1(z)|\le |S_n(z)|^{\log_2 3}<p$. Equal spectra give equal degrees and a scalar $a_0$ with $a_0 B_k(y)=B_1(z)$ by the cyclotomic character argument above. The signed-box recovery uses only the kernel condition on $B_3(\gamma)$. It gives $k=1$ and $a_0y^j=\pm z^{\pi(j)}$ in $\mathbb F_p$ for a permutation $\pi$ of the $n$ sites. Squaring successive ratios shows that $\operatorname{ord}_p(z)$ divides twice the difference between any two consecutive increments of $\pi$. Its absolute value is at most $4(n-1)<2n^2$, so all increments agree. They are $1$ or $-1$, and hence $y\in\{z,-z,z^{-1},-z^{-1}\}$. This proves the corollary.
