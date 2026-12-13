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

## Quadratically many low-density multipliers at the natural width

Let $a=\lfloor\log_2 n\rfloor$ and fix $0<\delta\le1$. Suppose $b_2(\alpha)<\delta$ for one fixed nontorsion algebraic unit $\alpha$. For **every** $\eta>0$ and $\kappa>0$ there is $c_0>0$, depending on $\alpha,\delta,\eta,\kappa$, such that in every sufficiently large dyad at least
```math
                        \frac{X}{n^\eta\ln X}
```
primes each have at least $c_0a^2$ distinct multipliers $x$ satisfying
```math
          D_a(x,2)<\delta a,\qquad
          \mathop{\mathrm{ord}}_p(x)>\frac{\sqrt p}{(\ln p)^\kappa}.              \tag{3}
```

Choose a fixed tile width $m$ with $B_m(\alpha,2)/m<\delta$, where $B_m$ includes the empty subset in its weighted bound. If a mask in this tile is too large, some native endpoint has full weight at least $1+\epsilon$ for fixed $\epsilon>0$, by the finiteness of its submasks and fibers. Let $R$ be fixed with $(1+\epsilon)^R>2$. If $y$ is any reduction of $\alpha$ and $x^k=y$, partition the first $a$ exponent positions by their classes modulo $k$. Tile each class by consecutive blocks of $m$ class sites, leaving fewer than $km$ unused sites in total. The readings on each tile are the first $m$ powers of $y$ times a nonzero scalar. All native equalities on a tile persist there. Given $R$ violating tiles, multiply their full witness weights, add their rescaled targets and then omit the empty subset. The resulting mass exceeds one at the combined target since the tiles have disjoint sites. Every mask passing the nonempty test therefore satisfies
```math
                     D_a(x,2)\le a B_m(\alpha,2)/m+km+Rm .
```
Choose a sufficiently small fixed $c>0$. For all $k\le ca$ this implies $D_a(x,2)<\delta a$ when $a$ is large.

It remains to arrange for all the roots of $x^k=y$ to exist at the same primes. Write $F$ for the fixed normal closure of $\mathbb Q(\alpha)$ and $\alpha_1,\ldots,\alpha_d$ for the conjugates. Put $`L=\mathop{\mathrm{lcm}}(1,\ldots,\lfloor ca\rfloor)`$. The field
```math
       E=F\big(\zeta_L,\alpha_1^{1/L},\ldots,\alpha_d^{1/L}\big)
```
is Galois over $\mathbb Q$ since it contains all the roots of the indicated radical equations and these equations are permuted by Galois. Writing $g=[E:\mathbb Q]$ and $\mathrm{rd}(E)=\Delta_E^{1/g}$, we have
```math
       g\le [F:\mathbb Q]L^{d+1},\qquad
       \mathrm{rd}(E)\le \mathrm{rd}(F)L^{d+1}.
```
For the second inequality adjoin one unit $u$ at a time, each satisfying $u^L=v$ for a unit $v$ of the preceding field (including $v=1$ for $\zeta_L$). Its monic minimal polynomial divides $Z^L-v$ over the preceding ring of integers. Its derivative at $u$ divides $Lu^{L-1}$, and the relative different divides the ideal of that minimal-polynomial derivative. Taking norms and applying the tower discriminant formula costs at most a factor $L$ in root discriminant per step. Since $\ln L=O(ca)$ by the elementary Chebyshev bound, decreasing $c$ ensures $g\le n^\sigma$ and $\mathrm{rd}(E)\le n^\sigma$ for any preassigned $\sigma>0$ and all sufficiently large $n$. Fix $\sigma<\min(1,\eta,2\kappa)$.

The primes splitting completely in $E$ between $X$ and $2X$ now number $(1+o(1))X/(g\ln X)$. Here $\ln(\Delta_E g^g)=O(n^\sigma\ln n)=o(\ln X)$ as required by the relative Chebotarev theorem above for $E/\mathbb Q$ and the identity class. We explain why an exceptional term has negligible size in this application. A real exceptional zero $\gamma$ is simple. By Heilbronn's theorem it descends to the zeta function of the compositum of the quadratic subfields of $E$. That field is multiquadratic, so factorization into Dirichlet $L$-functions and the absence of a real zero of $\zeta_{\mathbb Q}$ in $(0,1)$ give a quadratic subfield $J$ with $\zeta_J(\gamma)=0$. Its discriminant satisfies $\Delta_J\le\mathrm{rd}(E)^2$ by the tower formula. The degree-two Stark bound (1-4), or the ordinary zero-free bound if $\gamma$ is outside the exceptional range for $J$, gives $1-\gamma\gg(\ln(3\Delta_J)+\sqrt{\Delta_J})^{-1}$. In particular $(1-\gamma)\ln X\to\infty$ independently of which $J$ occurs. The secondary logarithmic integral is $o(X/\ln X)$ at both dyadic endpoints. [Heilbronn, theorem on real simple zeros in a normal extension](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/C5957B0EA95C11C03686CE62D407E1DC/S0008414X00050926a.pdf/on-real-zeros-of-dedekind-functions.pdf) · [Thorner and Zaman, Theorem 1.1 and equation (1-4)](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf#page=3)

Put $T=\sqrt{2X}/(\ln X)^\kappa$. Delete the primes dividing the fixed-source product $\prod_{1\le j\le T}|N_{\mathbb Q(\alpha)/\mathbb Q}(\alpha^j-1)|$. The order-deletion estimate above now costs $O_\alpha(X/(n^{2\kappa}\ln X))=o(X/(g\ln X))$. In particular more than $X/(n^\eta\ln X)$ splitting primes remain. At each of them reduce at one place of $E$ and put $y=\bar\alpha$. All $k$ roots of $x^k=y$ are available for every $1\le k\le ca$, since $k\mid L$ and $p\nmid L$. All have order at least $`\mathop{\mathrm{ord}}_p(y)>T`$. The lists for different $k$ are disjoint: a common root would have order at most the difference of the two exponents. Their total size is $\sum_{k\le ca}k=(c^2/2+o(1))a^2$. This proves (3).

Consequently the uniform-positive-density question is unchanged if one allows $o(a^2)$ failing multipliers per retained prime. One can even test only multipliers of order above $\sqrt p/(\ln p)^\kappa$ and discard $O(X/(n^\nu\ln X))$ primes from each dyad for any fixed $\nu>0$. Here the $o(a^2)$ bound must be uniform on the retained primes. If the Mahler gap holds, a single sufficiently small $\delta>0$ gives zero failing marks by the short-prefix theorem. If it fails, every fixed $\delta>0$ admits a source with $b_2(\alpha)<\delta$. Applying (3) with $0<\eta<\nu$ supplies more failing primes than the allowed deletion and more failing marks per prime than the allowance.

## Smooth dilation indices and the frequency of quadratic amplification

The dyadic prime frequency and the order bound in (3) can both be sharpened. For every fixed $\epsilon>0$, at least an $\exp(-a^\epsilon)$ fraction of the primes in **each** sufficiently large dyad have $c_1a^2$ distinct failing marks of order exceeding $\sqrt p\exp(-a^\epsilon)$. Here $c_1>0$ can depend on $\alpha,\delta,\epsilon$. In particular, in testing the criterion with a uniform $o(a^2)$ allowance per retained prime, the discarded fraction may be $O(\exp(-a^\nu))$ for any fixed $\nu>0$, and the order cutoff may be $\sqrt p\exp(-a^\kappa)$ for any fixed $\kappa>0$. Apply the sharpening with $\epsilon<\min(\nu,\kappa)$.

Keep the fixed $c>0$ required by the tile bound and set $A=\lfloor ca\rfloor$. Choose $0<r<\min(1,\epsilon)$, put $Y=A^r$, and in the splitting-field construction take
```math
        L=\prod_{\substack{\ell\le Y\\ \ell\ {\rm prime}}}
                           \ell^{\lfloor\ln A/\ln\ell\rfloor}.
```
Every integer $k\le A$ whose largest prime factor $P^+(k)$ is at most $Y$ divides $L$, with $P^+(1)=1$. The prime-counting bound $\pi(Y)\ll Y/\ln Y$ gives $\ln L\le\pi(Y)\ln A=O_r(A^r)$. Hence $\ln g$ and $\ln\mathrm{rd}(E)$ are $O_{\alpha,r}(A^r)=o(\ln n)$. The completely splitting prime fraction is $(1+o(1))/g$ by the preceding relative-error estimate and quadratic descent. To enforce the stronger order cutoff, delete primes dividing the same norm product with $T=\sqrt{2X}\exp(-a^\epsilon)$. When proving the assertion it suffices to use $\epsilon<1$, since increasing $\epsilon$ weakens both requirements. The number deleted is $O_\alpha(X\exp(-2a^\epsilon)/\ln X)$, which is negligible compared with the splitting count. The fraction that remains is at least $\exp(-O_{\alpha,r}(A^r))\ge\exp(-a^\epsilon)$ eventually.

Write $\rho_D$ for the Dickman function. Dickman's fixed-parameter estimate gives, by partial summation,
```math
              \sum_{\substack{k\le A\\ P^+(k)\le A^r}} k
                  =\big(\tfrac12\rho_D(1/r)+o(1)\big) A^2 .                   \tag{4}
```
Indeed for each fixed $0<s\le1$, the count up to $sA$ divided by $sA$ tends to $\rho_D(1/r)$ with the same smoothness cutoff $A^r$. Integrating this count using the bound $sA$ gives (4). This constant is positive at every fixed $r>0$. Taking the disjoint lists of $k$ roots for these indices at a surviving prime proves the stated amplification. [Fixed-parameter smooth-number estimate, equation (1.1)](https://www.cambridge.org/core/journals/proceedings-of-the-royal-society-of-edinburgh-section-a-mathematics/article/smooth-integers-and-de-bruijns-approximation-v/68FF9370894E1142B975BAC783DFF162) · [Hildebrand, uniform estimates for smooth integers](https://www.sciencedirect.com/science/article/pii/0022314X86900132)

There is an exact frequency exponent for the construction with a **prescribed** quadratic fraction. Fix $0<\theta<1/2$ and $\kappa>0$. Let $P_n(\theta)$ be the fraction of dyadic primes for which some degree-one reduction $y$ of the fixed unit $\alpha$ has order greater than $\sqrt p/(\ln p)^\kappa$ and
```math
          \left|\bigcup_{1\le k\le A}
                \{x\in\mathbb F_p^\times:x^k=y\}\right|\ge\theta A^2.
```
Let $r_\theta\in(0,1)$ be the unique solution of $\rho_D(1/r_\theta)=2\theta$. The function $\rho_D$ is continuous, positive, strictly decreasing above one and tends to zero at infinity. Then
```math
            \lim_{n\to\infty}
                 \frac{\ln(-\ln P_n(\theta))}{\ln A}=r_\theta .                 \tag{5}
```
For every fixed $r_\theta<r<1$, the smooth-index construction produces enough roots by (4) on a fraction at least $\exp(-O_{\alpha,r}(A^r))$ of the primes. Its degree is $g=\exp(O_{\alpha,r}(A^r))=n^{o(1)}$, so removing orders at most $\sqrt{2X}/(\ln X)^\kappa$ still costs $o(1/g)$ of the primes. This proves the upper limit bound in (5).

For the opposite inequality, **any** target $y\ne0$ yields at most $\sum_{k\le A}\gcd(k,p-1)$ roots, even if chosen separately at every prime. Fix $0<r<r_\theta$. For the $A^r$-smooth indices use $\gcd(k,p-1)\le k$. If a remaining index has a prime factor $\ell>A^r$ absent from $p-1$, its gcd is at most $k/\ell\le A^{1-r}$. Every other remaining index is a multiple of at least one prime factor $\ell>A^r$ of $p-1$. Charging all its possible multiples gives
```math
 \frac{1}{A^2}\sum_{k\le A}\gcd(k,p-1)
 \le \tfrac12\rho_D(1/r)+o(1)+A^{-r}
         +\sum_{\substack{A^r<\ell\le A\\ \ell\ {\rm prime},\ \ell\mid p-1}}
                       \frac1\ell .
```
Since $\rho_D(1/r)/2<\theta$, a prime counted by $P_n(\theta)$ must have at least $j=\lfloor c_{\theta,r}A^r\rfloor$ distinct prime divisors of $p-1$ in this interval, for some $c_{\theta,r}>0$. For each set of $j$ primes their product $Q$ satisfies $Q\le A^j<\sqrt X$ eventually. The Brun–Titchmarsh inequality in the dyad bounds the fraction of primes congruent to one modulo $Q$ by $O(1/\varphi(Q))$. Summing over the sets bounds $P_n(\theta)$ by
```math
        O(1)\frac{1}{j!}
             \left(\sum_{A^r<\ell\le A,\ \ell\ {\rm prime}}\frac1{\ell-1}\right)^j
                  \le \exp(-c'_{\theta,r}A^r\ln A).
```
The sum over primes is bounded in terms of $r$, by partial summation from $\pi(v)\ll v/\ln v$. Taking $r$ up to $r_\theta$ proves the lower limit bound. Equation (5) applies to multipliers obtained by these radical equations. Other sources of failing multipliers can occur at the same primes. [Montgomery and Vaughan, the Brun–Titchmarsh bound in *The Large Sieve*](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf)
