# Exponential accuracy for predicting a bit of a binary sum

## A polynomial predictor with a growing degree

Let $\beta$ be a nontorsion algebraic unit of degree $d$, $h=\ln M(\beta)>0$ and $a=1-e^{-2h}$. Take independent fair signs $`X_j`$. For each $n\ge1$ put

~~~math
     Y_n=\sum_{j\lt n}\frac{1+X_j}{2}\beta^j,\qquad
     M_n=\mathbb E[X_0\mid Y_n].
~~~

**Theorem.** There are absolute $c,C>0$ such that, for all sufficiently small $h$ and integers $1\le N\le c/a$, there is an explicit polynomial $g$ of degree at most $2N$ in the signs, constant on every fiber of $`Y_n`$, with

~~~math
 \boxed{\displaystyle
   \mathbb E|M_n-g|^2\le C\left((CNa)^{N/16}
                                  +\frac{d\ln(6n)}n\right).}          \tag{1}
~~~

In particular a degree $O(1/h)$ gives error $O(e^{-c'/h}+d\ln(6n)/n)$ for an absolute $c'>0$. The polynomial uses the projected finite sum defined below. The result transfers to every reduction preserving binary equalities. It makes the order dependence in the [fixed-order approximation](../2026-12-20/predicting-the-first-binary-digit-to-every-fixed-order.md) quantitative.

For entropy alone an [exponential error](../2026-12-21/entropy-above-the-limiting-rate-and-a-stationary-carry.md#two-applications) is already available. Here the aim is to approximate the conditional mean itself. The [cubic calculation](a-cubic-predictor-for-binary-sums-with-missing-positions.md) gives a low-order example of a polynomial score. We use growing degrees, cancelling scalar entropy terms by stationarity before estimating the errors. We need no regularity for the law of the infinite sum without Gaussian noise.

## A stationary sum

Use the real span $V$ of the real and imaginary parts of the sequences $`(z^j)_{j\ge0}`$ for contracting conjugates $z$, with projection $\Pi$ in real $`\ell^2(\mathbb N_0)`$. Set $`r_j=\Pi e_j`$, $`v=r_0`$ and let $T$ be the adjoint in $V$ of the restricted left shift. Then

~~~math
 \begin{gathered}
   r_j=T^j v,\qquad |\det T|=e^{-h},\qquad
   \sum_{j\ge0}r_j r_j^*=I,\qquad TT^*=I-vv^*,
       \\ \|v\|^2=a,\qquad \|r_j\|^2\le a .
 \end{gathered}                                                       \tag{2}
~~~

Indeed the left shift has the contracting conjugates as eigenvalues, counting each once by Vandermonde independence. Their product in modulus is $e^{-h}$ by the unit norm. Projecting an orthonormal basis gives the frame identity, and shifting the identity gives $`TT^*=I-vv^*`$. Taking determinants gives $`\|v\|^2=a`$.

Let $`X_j`$ be independent fair signs and $G$ an independent standard normal vector on $V$. Put

~~~math
     U=\sum_{j\ge0}r_j X_j,\qquad
     U_s=sU+\sqrt{1-s^2}\,G,\qquad |s|<1.
~~~

At each fixed unit $`\sum\|r_j\|<\infty`$ by the spectral radius of $T$. In particular $U$ is bounded at that unit. We will eventually evaluate **polynomials** at $U$ with $s=1$. All differentiations in $s$ below take place at zero.

Let $`p_s`$ be the density of $`U_s`$ and $`q_s`$ the density of $`U_s-sv X_0`$. Write $\mathsf h$ for differential entropy. With $v'=T^{-1}v$, an independent standard normal scalar $Z$ and $0\le t\le1$, define

~~~math
 \begin{aligned}
       G_*(s,t)&=\mathsf h(U_s+\sqrt t\,v'Z)-\mathsf h(U_s),
       \\ F_s(y)&=\tfrac12\{\ln q_s(y-sv)-\ln q_s(y+sv)\}.
 \end{aligned}
~~~

The information about the first sign satisfies two identities,

~~~math
 \begin{aligned}
      I(s)&=I(X_0;U_s)
        =\mathbb E[X_0 F_s(U_s)-\ln\cosh F_s(U_s)],
      \\ I(s)&=h-G_*(s,1-s^2).
 \end{aligned}                                                       \tag{3}
~~~

The first identity follows by conditioning on the sign. For the second, $`U_s-svX_0`$ has the law of $`T U_s'+\sqrt{1-s^2}\,vZ`$ for an independent copy $`U_s'`$ by (2). Subtract its entropy from that of $`U_s`$.

For clarity, every finite Taylor coefficient used in (3) exists. At fixed dimension and $`|s|\le1/2`$ the densities are Gaussian mixtures with bounded centers and uniformly positive, bounded covariances. Each finite derivative of the integrand defining a density is bounded by a polynomial in the argument times that integrand, with constants allowed to depend on the unit and derivative order. Thus the logarithmic derivatives grow at most polynomially. The logs themselves grow at most quadratically and the densities have Gaussian tails. This also holds in a neighborhood of $0\le t\le1$ by varying the covariance, so differentiation under the integrals is justified. The bounds that must be dimension independent concern the resulting coefficients only.

## A bound on contractions with one distinguished vertex

We give the elementary tensor estimate used to bound those coefficients. Suppose vectors $`r_i`$ satisfy $`\sum r_i r_i^*\preceq I`$ and $`\|r_i\|\le\sqrt a`$. Consider a finite connected multigraph in which every degree is even, with loops counted twice. At each ordinary vertex of degree $2l$ place a tensor

~~~math
                 \sum_i c_i r_i^{\otimes 2l},\qquad |c_i|\le1 .
~~~

The coefficients and the vector list may differ between vertices. At a distinguished vertex of degree $b$ put a product of $b$ fixed vectors of norms at most $\sqrt{2a}$. An edge contracts its two legs by the inner product. We claim that the absolute value of the resulting scalar is at most

~~~math
                     (2a)^{b/2}\prod_{\rm ordinary}a^{l-1}.           \tag{4}
~~~

The assertion applies to the absolute value **after** summing the indices. One may first truncate all lists. In the application each list has summable squared norms, so passage to the limit is immediate.

When at least one leg is on each side of a tensor viewed as a linear map, its operator norm is at most $a^{l-1}$. In fact the map with columns $`r_i^{\otimes d}`$ has norm at most $a^{(d-1)/2}$ for $d\ge1$, since

~~~math
          \sum_i (r_i r_i^*)^{\otimes d}
             \preceq a^{d-1}\sum_i r_i r_i^*\otimes I^{\otimes(d-1)} .
~~~

Factor the map through the diagonal matrix of coefficients. Loops at an ordinary vertex are absorbed into its coefficients at cost at most $a$ apiece. Loops at the distinguished vertex cost at most $2a$ each.

If there is a cut vertex, contract a branch off that vertex first, treating it as the distinguished vertex of the branch. Each branch uses an even number of legs there by the degree sum on its other vertices. When the cut vertex is ordinary, choose a branch avoiding the original distinguished vertex and fix the index of the cut vertex first. Its $2l'$ legs in the branch contribute at most $a^{l'}$ since these fixed vectors have norm at most $\sqrt a$ (by multilinearity in the fixed vectors in (4)). The normalized scalar is a new coefficient of modulus at most one at the cut vertex, whose remaining exponent is $l-l'-1$. This proves the induction step. If the cut vertex is distinguished, just multiply the branch estimates.

In a loopless block with no cut vertex, select an edge from the distinguished vertex to a vertex $t$. There are no bridges, so start with a cycle through that edge and order the vertices along the rest of this cycle, from the distinguished vertex to $t$. While vertices remain, a component off the ordered set has two distinct neighbors in it, as otherwise the sole neighbor would be a cut vertex. Insert a path between two such neighbors in order between them. Thus every internal vertex has an earlier and a later neighbor. Direct the edges by this order except that the selected edge goes from $t$ to a final copy of the distinguished vertex. This includes the case of parallel edges on two vertices. Now every ordinary tensor is used as a map with nonempty input and output. Composing in order, keeping the other open legs by tensoring with identities and permuting them, proves (4).

## Taylor coefficients of the entropy difference

We record the algebra behind the bounds, including the dependence on Taylor order. Write $[s^j]$ for a Taylor coefficient with the factorial divided out. For $j\ge0$ let $`g_j(t)=[s^{2j}]G_*(s,t)`$. There is an absolute $C$ such that for $l\ge1$, $0\le t\le1$ and $D=2j+2l\le c/a$ with sufficiently small absolute $c$,

~~~math
 \boxed{\displaystyle
      \frac{|g_j^{(l)}(t)|}{l!}
          \le (C D a)^{D/4}.}                              \tag{5}
~~~

Here is a direct expansion. To take the coefficient at $t$ introduce an increment $z$ and use the base Gaussian of covariance $`B=I+t v'(v')^*`$. Whiten it by $B^{-1/2}$, which has operator norm at most one. The Jacobian term in entropy is independent of $z$. In whitened coordinates the log moment generating function relative to the standard Gaussian has terms

~~~math
       \frac z2\langle b,\xi\rangle^2+
       \sum_{q\ge2}\frac{\kappa_{2q}}{(2q)!}s^{2q}
                  \sum_i\langle b_i,\xi\rangle^{2q},
  \quad b=B^{-1/2}v',\quad b_i=B^{-1/2}r_i .                         \tag{6}
~~~

Here $`\kappa_m`$ denotes the cumulant of order $m$ of one fair sign. Indeed the covariance of $`U_s`$ is constant, and its higher cumulants come only from the signs. The whitened vectors still satisfy the frame inequality and $`\|v'\|^2=a/(1-a)\le 2a`$.

To expand the density divided by the standard Gaussian density $\phi$, exponentiate (6) as a formal series and replace every monomial in $\xi$ by the corresponding Gaussian Hermite tensor in $y$. This follows by integrating against $\phi(y)e^{\langle y,\xi\rangle}$, or directly by differentiating the Gaussian density. More explicitly the Hermite tensors have generating function $`\exp(\langle x,y\rangle-\|x\|^2/2)`$ in $x$. The Taylor derivatives of the density at the base Gaussian are Gaussian times polynomials, so the moment generating identity determines them uniquely.

For the **log** of this ratio there is a useful cancellation. Regard each term in (6) as a vertex with one leg per factor in $\xi$. With vertices temporarily labelled, a density coefficient uses the joint Hermite tensor on all their legs. Expand that tensor by pairing any disjoint pairs of legs with a negative inner product, leaving a factor of $y$ on each unpaired leg. Taking the log retains exactly those pairings that connect the vertices. Indeed for a fixed collection of pairs the weight on unpaired legs and edges factors over components, and summing over set partitions of the labels gives the exponential of the connected sum. The same-vertex pairs are allowed, and an isolated single vertex is connected. Factorials for repeated vertices are those from the exponential expansion.

The entropy of the whitened density is the expectation of $-\ln\phi$ minus the expectation of this log ratio. The first term is a constant plus half the trace of the covariance, with nonconstant contribution $`z\|b\|^2/2`$. For the second, take moments of the remaining $y$ legs by the moment-cumulant formula, which follows by exponentiating the log moment generating function. Gaussian pairs join legs by inner products. Every other block gives one more vertex from (6), attached to those legs. All resulting graphs are connected. The coefficient sought has $l$ vertices from the $z$ term, each with two fixed vector legs. Merge them to form the distinguished vertex. The ordinary vertices of degrees $2q$, $q\ge2$, have $\sum q=j$, so (4) gives the power $a^{l+j/2}$ up to $2^l$. This also bounds the trace contribution at $j=0,l=1$.

We verify the numerical factors below along with another estimate using the same graphs.

Consequently, for $1\le N\le c/a$, decreasing $c$ as needed,

~~~math
  \left|\sum_{j=0}^{2N}[s^j] I(s)-h\right|
          \le (C N a)^{(N+1)/2}.                                    \tag{7}
~~~

Indeed odd coefficients vanish. For each $0\le j\le N$ the contribution of $`s^{2j}g_j(1-s^2)`$ to the sum of coefficients is the degree $N-j$ Taylor polynomial of $`g_j`$ about $t=1$ evaluated at zero. But $`g_j(0)=0`$. Apply the Taylor remainder bound (5) with $l=N-j+1$ and sum over $j$. This step never evaluates a Taylor series in $s$ at the boundary of its domain.

## A polynomial that can be used with no noise

Let $`f_q(y)=[s^q]F_s(y)`$ and $`P_s(y)=\sum_{q=1}^{2N}s^q f_q(y)`$. Only odd orders occur and $`f_1(y)=\langle v,y\rangle`$. We need the following coefficient bound. Take $m\ge1$, $`q_i\ge1`$, $p\ge0$, $e=0$ or $1$ and $`D=p+\sum_i q_i\le c/a`$. Then

~~~math
 \left|[s^p]\mathbb E\left[X_0^e\prod_{i=1}^m f_{q_i}(U_s)\right]\right|
           \le (C D a)^{D/4}.                                 \tag{8}
~~~

In fact the expectation is a polynomial in $s$ of degree at most $`\sum_i q_i`$. We verify the bound to control both truncations in the first identity of (3).

For $`q_s`$ the analogue of (6) at the standard Gaussian is

~~~math
    -\tfrac12s^2\langle v,\xi\rangle^2+
       \sum_{l\ge2}\frac{\kappa_{2l}}{(2l)!}s^{2l}
                  \sum_{i\ge1}\langle r_i,\xi\rangle^{2l}.
~~~

Again the log density ratio uses connected pairings. Evaluate at $y-sv$ and $y+sv$ and take half the difference. Each surviving term has at least one unpaired leg replaced by a fixed vector $v$ with one power of $s$. The base Gaussian itself contributes $s\langle v,y\rangle$. In particular each coefficient has polynomial degree at most its order. Each graph from a factor is attached to a fixed leg, also for the base term.

On evaluating the product at $`U_s`$, use the moment expansion as before. The covariance gives ordinary edges and higher cumulants add vertices of degree $2l$ and cost $s^{2l}$. If $e=1$, the unique block containing $`X_0`$ and $b$ other entries contributes $`\kappa_{b+1}s^b v^{\otimes b}`$, with odd $b\ge1$. This follows from independence of the signs and the Gaussian. Now merge all fixed legs into one root. Every factor is attached to it, so the graph is connected, with all degrees even including the root degree by parity. Each ordinary vertex of degree $2l\ge4$ contributes $a^{l-1}$ to (4), paying at least a quarter of its degree in the exponent. Fixed legs cost at least a half power per leg up to an absolute constant. The sum of degrees is $D$, since each occurrence of a fixed leg or a cumulant leg carries exactly one power of $s$. The degree bound on the expectation follows also by expanding the moments of $`U_s`$.

## Counting the contractions through order proportional to the reciprocal of the log measure

For either (5) or (8) let $`V_0`$ be the total number of ordinary vertices from the log density expansions, and $`V_1`$ the number from the moment expansion. By (4) the tensor cost is bounded by $2^D a^b$ where

~~~math
                         b=D/2-V_0-V_1\ge D/4.
~~~

We show that the numerical factors including the number of terms at given $`V_0,V_1`$ cost at most $C^D D^b$. This proves (5) and (8) after increasing $C$ and restricting $Da$ to a sufficiently small absolute constant. The number of choices of the two counts can be absorbed in $C^D$.

First $`|\kappa_l|/l!\le C^l`$ by the series for $\ln\cosh x$ near zero. In a factor $`f_q`$ other than $`f_1`$, let $`n_0`$ be the number of density vertices including the covariance vertices, $`e_0`$ the number of internal pairs, $`t_0\ge1`$ the number of shifted legs and $`d_0`$ the remaining slots for $y$. Then

~~~math
        q=d_0+2e_0+2t_0,\qquad e_0\ge n_0-1.
~~~

The latter follows from connectedness. With ordered vertex types the normalization $`1/n_0!`$ from the exponential formula remains in the connected sum for the log. The ordered degrees can be chosen in at most $2^q$ ways by compositions. The cumulant factors divided by their factorials, the choices of paired and shifted slots, and the signs cost at most $C^q$. Matching the paired slots costs at most $`q^{e_0}`$. Since $`q^{n_0}/n_0!\le e^q`$, we obtain a factor at most

~~~math
          C^q D^{e_0-n_0+1}\le C^q D^{(q-d_0)/2-n_0}.
~~~

The base term $`f_1`$ has just one slot, order one and cost one. For (5) there is only one log factor, with no shifts. Here take $q$ to be its total degree counting the $z$ term twice per occurrence. Use $`D^{e_0}/n_0!\le e^D D^{e_0-n_0}`$, giving the same final bound even for $`e_0=n_0-1`$. In both applications one may replace $`n_0`$ in the final bound by the number of ordinary vertices in that factor.

Let $d'$ be the total number of remaining slots and $p$ the number used by non-Gaussian blocks, including any mixed sign block in (8), or by non-base covariance blocks from $z$ in (5). Thus $D=p+\sum q$. In the moment expansion choose the $p$ slots and pair the others at cost at most $C^D D^{(d'-p)/2}$. For the $p$ slots the weights of all partitions with $`V_1`$ ordinary blocks total at most $`C^D p!/V_1!`$. Indeed order the ordinary blocks temporarily, use the multinomial count with factorial divisors for the block sizes, and divide by $`V_1!`$. The cumulants cancel the divisors up to $C^D$, also for a mixed block of size $l$ among the slots since $`|\kappa_{l+1}|/l!\le C^{l+1}`$. A fixed-vector covariance pair has weight one before tensor contraction. Choices of ordered block sizes and place of a mixed block cost at most $C^D$. Thus this step costs in total at most $`C^D D^{(d'+p)/2-V_1}`$. Combining the bounds gives $C^D D^b$. All integer splittings between factors used here cost at most $C^D$ by the same composition bound.

## Truncation without using moments of quadratic order

Set $`\rho=(C_0 N a)^{1/4}`$ for a sufficiently large absolute $`C_0`$. We can take the constant $c$ restricting $N$ so small that $\rho$ is as small as required below, and (8) gives a bound $\rho^D$ for $D\le16N$. Write $`[\,\cdot\,]_{\le 2N}`$ for truncation in $s$ at degree $2N$ followed by evaluation at $s=1$. Define three polynomials of $y$,

~~~math
      F(y)=P_1(y),\quad
      R(y)=[\ln\cosh P_s(y)]_{\le 2N},\quad
      g_*(y)=[\tanh P_s(y)]_{\le 2N}.
~~~

All have degree at most $2N$ since $`\deg f_q\le q`$. We claim

~~~math
 \begin{aligned}
   \mathbb E[X_0F(U)-\ln\cosh F(U)]&\ge h-O(\rho^{N/2}),
   \\ \mathbb E|\tanh F(U)-g_*(U)|^2&=O(\rho^{N/2}).
 \end{aligned} \tag{9}
~~~

First consider the polynomial in $s$ obtained by truncating $`X_0P_s(y)-\ln\cosh P_s(y)`$ through degree $2N$ at fixed $y$, then substituting $`y=U_s`$ and taking expectation. By (3) it agrees with $I(s)$ through degree $2N$. Its terms of larger degree have degree $D\le4N$. Their sum at one is bounded by $`\sum_{2N<D\le4N}(C\rho)^D`$ by (8). Indeed the series coefficients of $\ln\cosh$ are at most exponential, the ordered positive $`q_i`$ are counted by compositions, and the extra moment degree is at most their sum. Consequently (7) gives

~~~math
           \mathbb E[X_0F(U)-R(U)]=h+O(\rho^N).
~~~

For the nonlinear truncations, (8) implies that $`F(U),R(U),g_*(U)`$ have bounded fourth moments. Expand four factors before taking the expectation at $s=1$ in (8). The total order is at most $16N$ and, at any order $D$, the number of choices with coefficients included is bounded by $C^D$ by compositions and the two analytic series near zero. Here the evaluation of the moment at one uses just the polynomial identity for that moment.

For each $1\le q\le2N$ take $m=2\lceil N/q\rceil$. Then $2N\le mq\le6N$, so (8) summed over the moment degrees gives

~~~math
                    \mathbb E|f_q(U)|^m\le 2\rho^{mq}.
~~~

Except on an event of probability $O(N\rho^N)$ all $`|f_q(U)|\le\rho^{q/2}`$ simultaneously. On this good event $`|P_s(U)|\le\sum_{q\ge1}\rho^{q/4}`$ for complex $`|s|\le\rho^{-1/4}`$. The sum is small. Cauchy's coefficient estimate for $`\ln\cosh P_s(U)`$ and $`\tanh P_s(U)`$ on this disk bounds the two truncation errors at one by $O(\rho^{N/2})$. On the exceptional event use Cauchy–Schwarz, the fourth moment bounds, $`|\ln\cosh x|\le|x|`$ and $`|\tanh x|\le1`$ for real $x$. This gives an overall error $`O(\sqrt N\,\rho^{N/2})`$ in (9), which is $O(\rho^{N/2})$ after increasing the absolute constant $`C_0`$ in the definition of $\rho$ for the conclusion. This proves (9).

## Transfer to the actual finite posterior

Write $`U^{(n)}=\sum_{j<n}r_j X_j`$. It is determined by $`Y_n`$, since differences of equal readings vanish at every contracting conjugate. The omitted sum is independent of the first $n$ signs. Thus given $`Y_n`$ and the omitted signs, the conditional mean of $`X_0`$ is $`M_n`$ and $F(U)$ is known. For a mean $x$ of a sign, put

~~~math
           \phi(x)=\tfrac12[(1+x)\ln(1+x)+(1-x)\ln(1-x)].
~~~

Convexity with $\phi''\ge1$ gives $\phi(x)\ge xu-\ln\cosh u+\tfrac12(x-\tanh u)^2$ by tangency at $\tanh u$. Also, if $`H_n`$ denotes the entropy of $`Y_n`$, then

~~~math
         \mathbb E\phi(M_n)=H_n-H_{n-1}\le H_n/n
                       \le h+O(d\ln(6n)/n).
~~~

Indeed adding independent tail noise decreases information about the first bit. The final inequality follows by the [embedding boxes](../2026-12-19/excluding-every-fixed-power-collision-by-counting-over-the-powered-field.md#theorem-and-applications) when $d\le n$, and is trivial otherwise. Apply tangency with $`x=M_n,u=F(U)`$ and use both estimates in (9). This bounds $`\mathbb E|M_n-g_*(U)|^2`$ by the right side of (1), even with $N/8$ in the exponent up to constants. Average $`g_*(U)`$ over the independent omitted signs to obtain the desired polynomial $g$ in $U^{(n)}$. Conditional Jensen proves (1). The finite coefficients use just finitely many moments of the tail. They can be computed from geometric series in products of contracting conjugates using (2).

## A test in the prime cycle involving only the first bit

Suppose uniform exponential growth fails. Use any minimizing pair at a retained dyadic width from the [degree bound (4)](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) and the [lift and field index formulas (6)–(7)](a-lower-bound-for-random-deletions-from-two-binary-counts.md#the-upper-bound-on-the-number-deleted). Put $`s=n^{-1}\ln|\sum_{i<n}\{0,x^i\}|`$ and $L=\ln(1/s)$. For every prime stride

~~~math
                \frac1{sL^{100}}\le r\le\frac2{sL^{100}}
~~~

use the multiplier $x^r$ and write $M$ for the conditional mean of the first sign given the sum of the binary word there. Then with $N=\lceil L/\ln L\rceil$ and the usual uniform sign measure,

~~~math
 \boxed{\displaystyle
     \sum_{\substack{J\subseteq[0,n)\\ |J|>2N}}
                 \left(\mathbb E[M\prod_{j\in J} X_j]\right)^2
                                 \ll s^{13/12}/L.}                     \tag{10}
~~~

Indeed the original unit has log measure asymptotic to $s$ and degree $d$ with $d\ln(6n)\ll n s^{13/12}/L$. The field index at the odd prime $r$ divides $\gcd(r,2(r-1))=1$, so the powered log measure is $\asymp L^{-100}$. Binary equalities still lift since a nonzero difference has absolute norm at most $`n^d e^{nh}<p`$ for the powered log measure $h$. We have $N=o(1/a)$ and $(CNa)^{N/16}\le s^2$ eventually. Finally a polynomial of degree $2N$ on the signs uses only Walsh monomials of degree at most $2N$. Orthogonality proves (10).

With the [usual dyadic choice and small-rate alternative](the-number-of-small-binary-sumsets-below-the-growth-scale.md#a-sufficient-inequality-entirely-in-the-prime-cycle), obtaining a lower bound $s^{25/24}$ in (10) for **one** such stride would prove uniform growth. One may equally bound below the least squared error of a polynomial of degree $2N$ that is constant on every fiber. This latter error is at least the displayed tail and still satisfies the same upper bound by (1). These positive estimates remain open.
