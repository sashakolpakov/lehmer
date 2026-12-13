# Realizing the worst weighted subset masks in every prime dyad

Fix $X=2^{n-1}$, so that $n=\lceil\log_2p\rceil$ for primes $X<p<2X$. For the first $a$ powers of a scalar $x$, let $D_a(x,2)$ be the largest number of positions one can retain when, at every endpoint, the sum of $2^{-|S|}$ over its nonempty subset representations must be at most one. Put $u_a=\inf_\alpha D_a(\alpha,2)/a$ over nontorsion algebraic units. This rational number is computable from signed polynomials of degree below $a$. [Definition and exact census algorithm](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md)

For every integer schedule $a\to\infty$ with $a\ln(2a)=o(n)$, at all sufficiently large $n$,
```math
       \min_{X\lt p<2X}\ \min_{\mathop{\mathrm{ord}}_p(x)\ge n}
                          D_a(x,2)/a=u_a .                                     \tag{1}
```
In fact **every individual native endpoint partition** at width $a$ occurs at $X^{1-o(1)}$ primes in this very dyad, at a mark of order at least $p^{1/2-o(1)}$. The error terms are uniform over the choice of partition. This includes every minimizing partition. The primes realizing one partition may differ from those realizing another. Thus as the dyad changes, its exact minimum converges to $\inf_\alpha b_2(\alpha)$, since $u_a$ converges to that constant. Whether the constant is positive remains open.

At the width $a=\lfloor\log_2 n\rfloor$ one can in addition choose **one prime** in each dyad realizing the exact native minima at every smaller power-of-two width simultaneously. The marks may depend on the width. Choosing a shorter width permits even the complete census of colliding nontorsion algebraic roots and their multiplicities to appear in one prime field.

## An effective count of degree-one reductions

Write $\Delta_K$ for the absolute discriminant of a field $K$, $d=[K:\mathbb Q]$, and
```math
                         B=\ln(3\Delta_K)+d\ln(2d).
```
Uniformly for $B=o(\ln X)$, the number of rational primes in $(X,2X)$ with a degree-one prime of $K$ above them is at least
```math
                   \frac{X}{d\ln X}\exp(-O(B))=X^{1-o(1)}.                    \tag{2}
```
If $B=o(\ln\ln X)$ the lower bound improves to $(1-o(1))X/(d\ln X)$.

Apply effective Chebotarev to the trivial extension $K/K$ to count the prime ideals of $K$. The relative-error theorem of Thorner and Zaman gives uniformly at $v=X,2X$ the main term $`A(v)=\mathop{\mathrm{Li}}(v)-\theta\mathop{\mathrm{Li}}(v^\gamma)`$ times $1+o(1)$ when $B=o(\ln X)$. Here $\gamma$ is a possible exceptional real zero and $`\theta\in\{-1,0,1\}`$. The two relative error terms are $O(\exp(-c\ln X/B)+\exp(-c\sqrt{\ln X/d}))$ with an absolute $c>0$. Both tend to zero uniformly in the stated range. Their cited Stark bound gives $1-\gamma\ge\exp(-O(B))$ when such a term occurs. The rational field itself follows from the prime number theorem. [Thorner and Zaman, Theorem 1.1 and (1-4)](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf#page=3)

For clarity, those relative errors remain small after taking the dyadic difference, even for $\theta=1$. Writing $\delta=1-\gamma$, the derivative of $A$ for that sign is $(1-v^{-\delta})/\ln v$. Throughout $[X,2X]$ it is comparable to $\min(\delta,1/\ln X)$. Also $A(X)\ll X\min(\delta,1/\ln X)$ uniformly: on $[\sqrt X,X]$ the derivative satisfies this upper bound up to an absolute factor, and below $\sqrt X$ it is at most $\delta$. One may start the integral at 4, where $A(4)=O(\delta)$ when $\gamma$ is close to one. An exceptional zero bounded away from one contributes a lower-order term directly. The other signs give the same dyadic comparison with the ordinary logarithmic integral. Thus the ideal count is $\gg X\exp(-O(B))/\ln X$. There are $O(d\sqrt X)$ prime ideals of residue degree at least two below $2X$, and at most $d$ degree-one ideals per rational prime. This proves (2). In its stronger range $\delta\ln X\to\infty$, so the dyadic main term is asymptotic to the ordinary dyadic logarithmic integral.

## One prescribed partition at the actual width

A nontorsion source with a collision is a root of a monic irreducible polynomial $P$ dividing a signed word of degree below $a$, after removing a monomial and adjusting the leading sign. Its degree $d<a$, its constant coefficient is a unit, and Jensen's inequality with Parseval gives $M(P)\le\sqrt a$. For $K=\mathbb Q(\alpha)$ with $P(\alpha)=0$, one has $B=O(a\ln(2a))$. Indeed with $V(z)=(1,z,\ldots,z^{d-1})$ the Vandermonde determinant and Hadamard's bound give
```math
         |\Delta_K|\le|\mathop{\mathrm{disc}} P|
                    \le d^d M(P)^{2(d-1)} .
```
Consequently (2) applies uniformly to every such $P$.

At each counted prime a degree-one place sends $\alpha$ to a scalar $x\in\mathbb F_p^\times$. A signed word $W$ on the first $a$ sites with $W(\alpha)\ne0$ has nonzero integral resultant of magnitude at most $a^d M(P)^{a-1}\le a^{3a/2}<X$. Thus its reduction stays nonzero at every such place. Equalities at $\alpha$ always reduce. This gives the exact binary endpoint partition and the weighted mask size on every submask.

To enforce large order, discard prime divisors of
```math
                      \prod_{j=1}^T |N_{K/\mathbb Q}(\alpha^j-1)|.
```
Each factor is nonzero. Its logarithm is at most $d\ln2+j\ln M(P)$. Among primes in the dyad the deletion therefore costs $O((dT+T^2\ln(2a))/\ln X)$. In (2) an absolute constant $C$ suffices to put its lower bound above $X e^{-CB}/(C d\ln X)$. For example, put $T=\lfloor\sqrt X\exp(-A(B+\ln\ln X))\rfloor$ with a sufficiently large absolute $A$. Then $T=X^{1/2-o(1)}$, and the deletions cost $o(1)$ times the lower bound. All remaining degree-one reductions have order above $T$. When $a\ln(2a)=o(\ln n)$ the stronger bound $(1-o(1))X/(d\ln X)$ holds here as well.

If the native partition is discrete, at most $a3^a$ scalars at a prime are roots of any nonzero normalized signed word. At most $T^2$ scalars have order at most $T$, by summing the degrees of the polynomials $Z^j-1$ for $1\le j\le T$. Choosing $T=\lfloor\sqrt X/\ln X\rfloor$ leaves a high-order, collision-free mark at every prime in the dyad.

For the lower inequality in (1), the deterministic resultant lifting for the short prefix shows that every mark of order at least $n$ has either a discrete partition or the partition of one nontorsion unit. Its range $a\le n/(4\log_2 n)$ holds eventually because $a\ln(2a)=o(n)$: for $a\ge\sqrt n$ one has $\ln n\le2\ln a$, and smaller $a$ are already within range. The converse follows from realization of a minimizing source. The finite census includes the discrete partition if it gives the minimum. [Every-prime lifting bound](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md#a-choice-of-prefix-that-works-at-every-prime)

## Several minimizing widths on the same prime

Consider any $k$ prescribed native sources, with a colliding signed word of width at most $a$ for each, where $a=n^{o(1)}$ and $k\ln(2a)=o(\ln n)$. Embed their fields in one compositum $E$. Its degree $d_E\le a^k=n^{o(1)}$. Each source and all its conjugates have modulus at most two by the root bound for a monic signed word. In a tower adjoining a root of relative degree $e\le a$, the relative field discriminant divides the discriminant of its power basis. Under every embedding into $\mathbb C$, that basis discriminant has magnitude at most $4^{e(e-1)}$ by the difference-of-roots formula. The tower discriminant identity therefore adds at most $(e-1)\ln4$ to $\ln |\Delta_E|/d_E$ at this step. In particular $B_E=O(d_E(1+\ln(2d_E)+ka))=n^{o(1)}$.

Apply (2) to $E$. Every degree-one prime of $E$ reduces all chosen sources to the same prime field. Uniform resultant control applies to each. Apply the order deletion to each minimal polynomial, choosing the previous cutoff with $B_E+\ln(2ka)+\ln\ln X$ in its exponent. The union bound still leaves $X^{1-o(1)}$ primes, and all the specified marks have order $p^{1/2-o(1)}$ or larger. A discrete partition at another width can always be represented separately at the same prime.

For each width $2^j\le a$ choose a minimizing source for $u_{2^j}$, using the discrete case separately. Then $k=O(\ln(2a))$. Consequently whenever $(\ln(2a))^2=o(\ln n)$ there are $X^{1-o(1)}$ primes in the dyad at which *every* such minimum is attained, each at its own eligible mark. This includes $a=\lfloor\log_2 n\rfloor$.

## A prime carrying the complete census

Fix $\varepsilon>0$. At every width $a\to\infty$ satisfying $a\le(1-\varepsilon)\log_3\ln n$, one can use **every complex root of every colliding nontorsion factor** in the preceding argument. Indeed there are at most $a3^a$ such roots, so $k\ln(2a)=o(\ln n)$. Adjoin all of them and choose one of the degree-one primes of their compositum. At this prime all their reductions are distinct. The nonzero difference of any two of these algebraic integers has norm, in their compositum $E$, of magnitude at most $4^{d_E}<X$ since $d_E=n^{o(1)}$. No two reductions can therefore coincide.

There are no other eligible colliding marks: every signed word factors over the integers, all its noncyclotomic factors split completely here, and its cyclotomic factors give orders below $n$ by the short-prefix bound. Thus for every $m\le a$, the exceptional eligible scalars at width $m$ are in bijection with the colliding nontorsion complex roots in its finite census. Under this bijection all subset equalities and all passing masks coincide, including their integer multiplicities by mask size. Other eligible marks have the discrete partition. This assertion determines the full distribution over the colliding marks on one cyclic group in each dyad. A uniform positive lower bound on the resulting worst densities would prove the Mahler gap.
