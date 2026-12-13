# How an ambiguous end bit forces another at a later distance

Let $z$ be a nonzero mark in $\mathbb F_p$ for $p$ odd, or a nonzero algebraic number in characteristic zero. Take independent fair bits $D_i$ and put $X_k=\sum_{0\le i<k}D_i z^i$, $H_k=H(X_k)$ in nats and $`A_k=\mathop{\mathrm{supp}}(X_k)`$. Define
```math
       \kappa_j=I(D_0;D_j\mid X_{j+1})
                =2H_j-H_{j-1}-H_{j+1},\qquad j\ge1 .
```
The equality follows by conditioning on either or both end bits and using independence. Equivalently $\kappa_j=I(D_0;X_j)-I(D_0;X_{j+1})$, since $I(D_0;X_j)=H_j-H_{j-1}$. Thus the curvatures are nonnegative and their sum is at most $\log2$.

Let $s$ be the degree of any nonzero relation at $z$ with coefficients in $`\{-1,0,1\}`$ and nonzero constant coefficient. Write $w$ for its number of occupied sites. Let $L_k$ be the largest number of vertices in a component of $A_k$ under addition or subtraction of $z^k$. For a full cycle use its length $p$. Let $h_2^{-1}$ be the inverse on $[0,1/2]$ of binary entropy in nats. At every $k\ge1$,
```math
           \sum_{j=k+1}^{k+s}\kappa_j\ \ge
               \ 2^{-w}\left(\frac{h_2^{-1}(\kappa_k)}{L_k}\right)^2.       \tag{1}
```
Consequently after every positive curvature there is another within the next $s$ distances. If a native conjugate has modulus $R>1$, $L_k\le1+2/(R-1)$ independently of $k$: at that embedding every vertex lies in a disk of radius $(R^k-1)/(R-1)$ and consecutive vertices on the progression are distance $R^k$ apart.

## Coalescence of two future words

Write $f_i(v)=\Pr(D_0=1\mid X_i=v)$ on the support, and set $t=z^k$, $\mu(u)=\Pr(X_k=u)$. By conditional independence and Pinsker's inequality, the left side of (1) is at least
```math
    2\,\mathbb E\big|f_{k+1}(X_{k+1})-f_{k+s+1}(X_{k+s+1})\big|^2.
```
Take the two patterns on the $w$ occupied sites from the signs of the relation, shifted to start at $k$. They have different initial bits and the same total contribution. Given a prefix endpoint $u$ and all free tail bits, the two patterns each have probability $2^{-w}$. Their initial posteriors are $f_{k+1}(u)$ and $f_{k+1}(u+t)$, and their final posteriors agree. Using $(a-c)^2+(b-c)^2\ge(a-b)^2/2$ gives the lower bound
```math
           2^{-w}\sum_u\mu(u)|f_{k+1}(u+t)-f_{k+1}(u)|^2.               \tag{2}
```

Here is a version requiring no specified relation. For the law $\nu_s$ of $zX_s$ let $\omega_s=\sum_u\min(\nu_s(u),\nu_s(u-1))$. The right side of (2) holds with prefactor $\omega_s/2$. Indeed condition on the prefix $u$ and match the two distributions of the normalized added suffix $D_k+zX_s$ given $D_k=0,1$ at every common endpoint; each one has joint mass at least half the smaller of the two suffix probabilities. The same squared-distance inequality proves the claim. Also $\omega_s\ge1-\sqrt{2(H_{s+1}-H_s)}$, since the mutual information between the initial fair bit and the length-$`(s+1)`$ sum is the Jensen-Shannon divergence of these two laws and is at least half their squared total variation by Pinsker. In particular if $\log|A_{s+1}|\le a(s+1)$ then $\omega_s\ge1-\sqrt{2a}$ by concavity of $H_j$.

## Inverting one bit on an arithmetic progression

Put $K=\mathbb E|f_k(X_k)-f_{k+1}(X_{k+1})|$. The binary entropy continuity bound $|h_2(u)-h_2(v)|\le h_2(|u-v|)$ and Jensen's inequality yield $\kappa_k\le h_2(K)$. In particular $h_2^{-1}(\kappa_k)\le K$.

On a path component of $A_k$ write its vertices as $u_i=u_0+it$ for $0\le i<L$, with masses $\mu_i$. Let $v_i=f_{k+1}(u_i)$, including the additional state $u_L$. Set
```math
 b_i=\mu_i(f_k(u_i)-v_i),\qquad c_i=\mu_i(v_{i+1}-v_i).
```
The posterior at $u_i$ is the mass-weighted average from $u_i$ and $u_{i-1}$. Hence $b_0=0$ and $b_i=c_{i-1}-b_{i-1}$. In particular $\sum|b_i|\le(L-1)\sum|c_i|$. On a full odd cycle the same recurrence around the cycle gives $2|b_i|\le\sum|c_i|$ for each $i$, hence $\sum|b_i|\le (L/2)\sum|c_i|$. The contribution to $K$ is $\tfrac12\sum_i(|b_i|+|b_i-c_i|)$. In either case it is at most $L\sum_i|c_i|$. Summing components and applying Cauchy-Schwarz with the probability weights $\mu$ gives
```math
      h_2^{-1}(\kappa_k)\le K\le L_k
                  \left(\sum_u\mu(u)|f_{k+1}(u+t)-f_{k+1}(u)|^2\right)^{1/2}.
```
Combining this with (2) proves (1).

## What is seen at the first collision and at half the prime width

At the very first signed collision degree $b$, $A_b$ has $2^b$ elements. Every colliding pair at width $b+1$ differs in both end bits and has exactly two representatives. With $\rho=|A_b\cap(z^b+A_b)|/2^b$, a fair word lies in such a pair with probability $\rho$, and $\kappa_b=\rho\log2>0$. Thus (1) supplies infinitely many positive curvatures for a fixed algebraic source with a signed collision, with gaps bounded by $b$ from that point onward.

If $z^Q=\beta$ has full relative degree $Q$, the $Q$ residue classes of sites modulo $Q$ are independent additive coordinates over $\mathbb Q(\beta)$. At width $uQ+r$ with $0\le r<Q$ the fair entropy is $(Q-r)H_u(\beta)+rH_{u+1}(\beta)$. In particular
```math
   \kappa_j(z)=\begin{cases}\kappa_{j/Q}(\beta),&Q\mid j,\\0,&Q\nmid j.\end{cases}
```
The first collision degree becomes $Qb$, with exactly the original ambiguity probability $\rho$.

Suppose Lehmer fails, and fix $a>0$. Use the square-primitive small-measure unit $\beta$ from the simultaneous two-dilate construction, with log measure strictly below $\min(a,(\log2)/2)$. There are arbitrarily large $v$ such that $\kappa_v(\beta)>0$ and either $v$ is odd or $\kappa_{v/2}(\beta)=0$. Otherwise all sufficiently large positive indices could be halved repeatedly down to one of finitely many starting indices, with positivity at every stage. Such a union of finitely many geometric progressions has density zero, whereas (1) gives bounded gaps.

Choose one such $v$ sufficiently large that all seed ordinary rates $j^{-1}\log|A_j(\beta)|$ for $j\ge\lfloor v/2\rfloor$ lie below a fixed $a'<\min(a,(\log2)/2)$. For infinitely many dyads with $n=2vq$ and $q$ prime tending to infinity, a positive proportion of primes in $[2^n,2^{n+1})$ have slow high odd-order marks $x,x^2$ with
```math
             \kappa_{n/2}(x)=0,\qquad \kappa_{n/2}(x^2)=\kappa_v(\beta)>0.
```
Indeed reduce the $`2q`$th and $`q`$th radicals of $\beta$ simultaneously using the norm and positive-density prime selection of the two-dilate proof. The two native endpoint lists have sizes $|A_v(\beta)|^{2q}$ and $|A_{2v}(\beta)|^q$, both below $2^{(1/2-\epsilon)n}$. Exact equality partitions of all binary words through width $n$ transfer, hence so do their probability laws. Both total supports are below $e^{an}$. For every sufficiently large dyad the same separation holds at a distance $j=(1/2-o(1))n$: choose the largest prime $q\le n/(2v)$ and measure at $j=vq$; the incomplete coordinate blocks cost only $e^{o(n)}$ in the two endpoint lists. [Prime selection and both radical degrees](comparing-two-dilates-of-the-same-subset-sums-at-one-prime.md)

## An exact test on the two end bits of the full natural-width word

One can instead use $n=vq+1$. At the full natural width and each endpoint $t$ form the two-by-two integer table $M_z(t)$ whose $(i,j)$ entry counts the words with first bit $i$, last bit $j$, and endpoint $t$. For the same hypothesis of failure, every $a>0$ admits a constant $\eta>0$ and infinitely many dyads such that at least a proportion $\eta$ of their primes have slow marks $x,x^2$ of the same odd order above $p^{1/3}$ satisfying
```math
    \det M_x(t)=0\quad\hbox{at every endpoint},\qquad
    2^{-n}\!\sum_{t:\,\det M_{x^2}(t)\ne0}\!\sum_{i,j}M_{x^2}(t)_{ij}\ge\eta .
```
Indeed the distance between the first and last bits is $n-1=vq$. At the $`2q`$th radical the bits lie in different independent coordinates if $v$ is odd. If $v$ is even their common coordinate has seed curvature $\kappa_{v/2}=0$. In both cases the bits are conditionally independent in every fiber. At the $`q`$th radical the bits belong to the same seed coordinate of width $v+1$. The other coordinates are independent and uniquely read from the total, so the weighted fraction of words with a nonzero determinant is exactly the corresponding fixed positive fraction at the seed. The positivity is equivalent to $\kappa_v>0$. The native coordinate supports through width $n$ have lengths $\lfloor v/2\rfloor,\ldots,v+1$, all with rate at most $a'$. Thus both lists have at most $e^{a'n}$ points, allowing simultaneous reduction as before. Decrease $\eta$ to serve both as the fraction of primes and as the fraction of words.

It would therefore suffice to establish the following finite implication for some fixed small $a>0$ on a density-one set of primes: when both supports have size below $e^{an}$ and $x$ has odd order above $p^{1/3}$, vanishing of all full-window determinants at $x$ implies their vanishing at its square. Even an $o(1)$ bound for the fair probability of a nonzero determinant at the square would suffice. The implication remains open in the needed small-rate range. The examples above already occur unconditionally for every $a>\log(1.1762808\ldots)$ using Lehmer's Salem number.

## Rectangles behind the zero determinants

Write $u=1$, $v=z^{n-1}$ and let $U$ be the support of the interior sum over sites $1,\ldots,n-2$, with count $w(a)$ at $a$ and zero weight elsewhere. Vanishing of every determinant is precisely the system
```math
               w(a)w(a+u+v)=w(a+u)w(a+v)\qquad(a\in\mathbb F_p).
```
The support is automatically proper. Otherwise $w(a+u)/w(a)$ would be invariant under the nonzero shift $v$, hence constant; cycling around the prime field would make that constant one. The resulting constant weight is impossible because $p$ does not divide the total $2^{n-2}$. Every component of $U$ under steps $\pm u,\pm v$ is then a proper rectangle in those directions. More precisely, each component is an injective image of a product of two finite integer intervals. Its positive weights factor as a row weight times a column weight. Extending each rectangle by one site in each positive direction still gives injective images, disjoint for different components.

To prove this, lift the support to $\mathbb Z^2$ by $(i,j)\mapsto iu+jv$. In any square two diagonally opposite positive weights force both other weights positive. Consecutive horizontal and vertical steps on a support path can therefore be interchanged, with the same conclusion for either sign of the steps. Given any two sites in a component, reorder a connecting path to obtain both other corners of their coordinate rectangle in the same component. Coordinate projections are intervals, so each component upstairs is their Cartesian product. Unboundedness of one such interval would project a whole row or column onto the prime field, contrary to the assumption. Distinct sites of the same component cannot project to the same residue: this would give a nonzero period translating the finite component to itself. Paths lift, so the projected components are exactly the desired ones. The identity of the products of weights gives their factorization by successive squares inside the rectangle.

If two sites obtained by extending projected rectangles by $`\{0,u\}+\{0,v\}`$ coincide, their two original sites differ by at most one horizontal and one vertical step after choosing a lift of the first. For a diagonal step the opposite-corner condition puts the two sites into the same lifted component; an axial step or zero does so directly. Hence the second rectangle lifts to the first one. Injectivity on that component shows the two sites of the extension were identical. This proves the disjointness and uniqueness assertions.

Let $h_R,k_R$ denote the two side lengths. Writing $Y_j=|A_j|$, one obtains exact counts
```math
      Y_{n-2}=\sum_R h_R k_R,\quad
      Y_{n-1}=\sum_R(h_R+1)k_R=\sum_Rh_R(k_R+1),\quad
      Y_n=\sum_R(h_R+1)(k_R+1).
```
In particular $Y_n-2Y_{n-1}+Y_{n-2}$ counts these components.

There is a quantitative constraint on their word masses $\mu(R)$. With $E=H_{n-1}-H_{n-2}$,
```math
 \sum_R \mu(R)\left[1-\cos\frac{\pi}{h_R+1}
                     +1-\cos\frac{\pi}{k_R+1}\right]
                       \le \frac{2E}{\log 2}
                       \le \frac{2\log Y_n}{(n-1)\log2}.
```
Indeed adding either outside bit to the interior walk gives it mutual information $E$ with the resulting endpoint. Different components remain distinguishable after adding that bit. On a component with $h$ columns let $p_i$ be the horizontal marginal of its probability law. The Jensen-Shannon divergence from its unit shift is at least $(\log2)(1-\sum_i\sqrt{p_i p_{i+1}})$. To see the scalar inequality, put $j(t)=((1+t)\log(1+t)+(1-t)\log(1-t))/2$, $\phi(t)=1-\sqrt{1-t^2}$. Then $j'/\phi'=s/\sinh s$ at $t=\tanh s$, decreasing on $0<s<\infty$, so $j/\phi$ decreases to $\log2$. Summing the pointwise bound $j\ge(\log2)\phi$ gives the divergence bound. The quadratic form $\sum\sqrt{p_i p_{i+1}}$ is at most $\cos(\pi/(h+1))$ by the symmetric path spectrum. Apply the same argument vertically, then entropy concavity. It follows, for instance, that when $\log Y_n\le an$, all but $O(aD^2)$ of the interior word mass lies on proper rectangles with both side lengths greater than $D$.

At $p=5171$, $n=12$, the $1444$ endpoints at $x=27$ all have zero determinant. The three successive support sizes are $576,912,1444$, and the $576$ interior values divide into $1444-2\cdot912+576=196$ rectangles. At $x^2=729$, $88$ of the $402$ endpoints have a nonzero determinant, carrying $2478$ of the $4096$ words. The endpoint zero has table $`\left(\begin{smallmatrix}19&7\\7&2\end{smallmatrix}\right)`$ of determinant $-11$.

## Cartesian factorization of the actual word fibers

The two-dilate construction can impose the following stronger condition. Every complete width-$`n`$ fiber at $x$ is a Cartesian product over a partition of the sites that separates the two end sites; the partition can depend on the fiber. At $x^2$ a fixed positive fair fraction of words have a fiber admitting no such partition. Both conclusions hold on the same dyads $n=vq+1$ after choosing the seed distance appropriately.

For a nonempty word fiber $\Omega$ form its multiaffine polynomial $F=\sum_{e\in\Omega}\prod_i T_i^{e_i}$. Every irreducible factor over $\mathbb Q$ uses a set of variables disjoint from those of every other factor: degrees in an individual variable add under multiplication and each is at most one. Since $F$ has only coefficients zero and one, its support is the Cartesian product of the monomial supports on these disjoint sets. Sites fixed to zero can be inserted as singleton factors. Conversely a Cartesian decomposition gives the corresponding product of polynomials.

Write $i,j$ for the two end sites. For arbitrary positive odds on the other sites, the conditional two-bit count table is obtained by evaluating the four coefficient polynomials with respect to $T_i,T_j$. Its determinant vanishes at every such evaluation if and only if $F\partial_i\partial_jF-(\partial_iF)(\partial_jF)=0$ identically, by expansion in the two end variables. This happens exactly when the ends lie in separate factors, including deterministic end sites. Indeed if an irreducible factor $P$ contains both variables, both partial derivatives of $P$ are nonzero and of degree smaller than $P$. In $\partial_j(\partial_iF/F)$ the term $-(\partial_iP)(\partial_jP)/P^2$ then has a double pole along $P$ that other factors cannot cancel. The converse follows directly by differentiating the product. Thus Cartesian separability is equivalent to conditional independence at all interior product biases. When separability fails, some choice of biases strictly between $1/3$ and $2/3$ witnesses the failure, since a nonzero polynomial cannot vanish on an open box.

Let $J$ be the distances at which some fiber is inseparable at its ends. The first collision belongs to $J$. For $k\in J$, use witnessing interior biases and keep the first and last bits fair, since endpoint biases only rescale rows and columns. Append $s$ additional fair bits. For these fixed independent bits one still has
```math
   I(D_0;X_j)-I(D_0;X_{j+1})=I(D_0;D_j\mid X_{j+1})
```
by conditioning on the added bit; homogeneity of its bias with the earlier ones is unnecessary. The coalescence and inversion proof of (1) applies because $D_k,\ldots,D_{k+s}$ are fair and the earlier prefix mass was arbitrary. It gives a positive information loss at some $j$ from $k+1$ through $k+s$. Hence $J$ also has bounded gaps. Choose arbitrarily large $v\in J$ with $v$ odd or $v/2\notin J$ by the same halving argument.

At the $`2q`$th radical, when $v$ is odd the two end sites are in different independent coordinates and each fiber is already a Cartesian product across coordinates. For $v$ even, the common coordinate has distance $v/2\notin J$, and its fiber has a separating partition as just proved. At the $`q`$th radical the common coordinate has distance $v\in J$. On every word whose projection onto that coordinate belongs to a chosen inseparable seed fiber, the irreducible factor linking the two end variables persists after multiplication by the polynomials of every other coordinate. This event has a fixed positive fair probability. Exact full-window fiber transfer proves the stronger condition. In the finite example above, the even and odd sites already separate every fiber at $27$, and the nonzero fair determinants at $729$ certify inseparability.

[Exact checks of the propagation, rectangle decomposition, and finite example](verify_end_bit_tables.py)

There is a direct description of the partition using signed subset sums. In one fiber make a hypergraph on the sites. A hyperedge is the support of a switch between two words of that fiber that changes a set of zero bits to ones and ones to zeros, with total change zero and no nonempty proper subcollection of the changed sites having signed total zero. Every pair of words in the fiber can be joined by such switches: take a minimal zero subsum of their signed difference, switch those bits, and repeat on the remaining differences. Each hyperedge lies in one connected component, so the sum contributed by each component is constant throughout the fiber. Conversely any recombination of component restrictions preserves the endpoint and therefore belongs to the fiber. These components give its finest Cartesian partition. Indeed a primitive switch meeting two parts of any Cartesian decomposition could already be made in just one of the parts, contradicting minimality. The finite criterion can therefore be read as connectivity between the first and last sites through primitive switches within a single ordinary-word fiber.
