# Binary word fibers at composite and nonmonic averages of powers

Fix integers $B\ge2$, $b\ge1$ and $c_1,\ldots,c_b$ with $L=|c_b|>0$, $\sum_i|c_i|\le B$ and $\gcd(B,c_1,\ldots,c_b)=1$. At a prime $p$ let $x\in\mathbb F_p^\times$ satisfy
~~~math
                         B=\sum_{i=1}^b c_i x^i .
~~~
Assume $\sum_i|c_i|<B$ or $x^i\ne\mathrm{sgn}(c_i)$ at some occupied site. Neither the spectral polynomial nor its leading coefficient needs to be invertible modulo $p$. For $t\ge1$ let $f_t(z)$ count the length-$t$ binary words ending at $z$. There is an absolute constant $C$ such that at **every** such prime,
~~~math
     \max_z f_t(z)\ \le\
       \max\!\left(1,\frac{B^t}{pL^{\min(t,b)}}\right)
       \exp\!\left(C b\,[\ln(2+B)+\ln(2+t/b)]\right).                  \tag{1}
~~~
The same assertion holds with every exponent negated by reversing the word and rescaling its endpoint.

For fixed $B$ and $b=o(\ln p)$, taking $t=\lceil\log_B p\rceil$ gives maximum probability $p^{-\ln2/\ln B+o(1)}$ as an upper bound. At the original width $\lceil\log_2p\rceil$ the same peak bound holds by convolution, giving at least $p^{\ln2/\ln B-o(1)}$ ordinary endpoints. At any widths $t\to\infty$ with $b=o(t)$ and $B^t\le pL^{\min(t,b)}$, the maximum word count is $\exp(o(t))$ for fixed $B$. At a nondegenerate signed midpoint one recovers $p^{1-o(1)}$ ordinary endpoints. The earlier midpoint proof used a single irreducible expanding factor. Composite constants allow several factors, including repeated ones; here a quotient of their joint coefficient space suffices. [Prime-weight midpoint theorem](nearly-full-binary-entropy-at-every-short-midpoint-of-powers.md)

## Removing the unit-circle roots

Let $R=B-\sum c_iT^i$, up to sign. All of its roots are outside the open unit disk by the strict triangle inequality. If it has unit-circle roots, then $\sum|c_i|=B$ and at any such root $z$ we have $z^i=\mathrm{sgn}(c_i)$ for every occupied site. With $c$ their gcd, Bézout gives $z^c=\epsilon$ for a common $\epsilon=\pm1$, and every solution of $z^c=\epsilon$ gives all the required signed powers. Each root is simple since $\sum i c_i z^i=\sum i|c_i|>0$. Remove their factor $T^c-\epsilon$ when present, writing $P$ for the remaining primitive integer polynomial and $d$ for its degree. The removed factor cannot vanish at $x$ by the nondegeneracy condition. When present, there are at least two occupied sites since $B\ge2$ and primitivity exclude a saturated single monomial. Hence $c\le b/2$ and $b/2\le d\le b$. We have $P(x)=0\bmod p$, $|\mathrm{lc}(P)|=L$ and $|P(0)|=B$.

Take the real coefficient space with basis $1,\ldots,T^{b-1}$ modulo $R$ and usual Euclidean norm. Let $A$ denote multiplication by $T$. Project to $E=\mathbb R[T]/(P)$ with the quotient norm, writing $\pi$ for the projection. The lattice $\mathcal O_b=\pi\mathbb Z^b$ satisfies
~~~math
                        (\det\mathcal O_b)^{1/d}\ge(4B)^{-1}.           \tag{2}
~~~
This is immediate if the projection is the identity. Otherwise the kernel lattice has basis $P,TP,\ldots,T^{c-1}P$. Divisibility over $\mathbb Q[T]$ for an integer polynomial implies divisibility by the primitive $P$ in $\mathbb Z[T]$, by Gauss's lemma. The basis functions have disjoint supports modulo $c$ and length at most $2B\sqrt{1+b/c}$ by division of $R$ by the binomial. Since projection and primitive-kernel covolumes multiply to one, (2) follows from $c/d\le1$ and $(1+b/c)^{c/(2d)}\le\sqrt3$. The last inequality follows because $\ln(1+y)/(y-1)$ decreases for $y\ge2$.

## The lattice at the actual word length

On the full coefficient space the inverse map takes positive site $j$ to $j-1$ and sends zero to $\sum_i(c_i/B)e_{i-1}$. Write $M=|A^{-1}|$ entrywise. Column sums are at most one. The positive vector $w_j=\sum_{i>j}|c_i|$, for $0\le j<b$, satisfies $Mw\le w$ and $L\le w_j\le B$. Hence row sums of $M^h$ are at most $B/L$ and column sums at most one for every $h\ge0$. It follows that $\|A^{-h}\|_{2\to2}\le\sqrt{B/L}$; the same bound holds on the quotient.

For $1\le j\le b$ define $K_j=\sum_{i\ge j}c_iT^{i-j}$. Its operator norm is at most $2B^{3/2}$, since modulo $R$ it equals $B T^{-j}-\sum_{i<j}c_iT^{i-j}$. The consecutive degrees and nonzero leading coefficients ensure that the $K_j$ span $\mathbb Q[T]/(R)$ over $\mathbb Q$, and hence also its quotients. They preserve the integer coefficient lattice by inclusion even if $L>1$. Indeed for $0\le l<b$, when $l<j$ the ordinary product $T^lK_j$ has degree below $b$. When $l\ge j$ write it as $B T^{l-j}-\sum_{i<j}c_iT^{i+l-j}$, also integral of degree below $b$. These identities descend to $E$.

Use the lattice $\mathcal O_m$ spanned by $1,T,\ldots,T^{m-1}$ in $E$ with $m=\max(t,b)$. It contains every length-$t$ word and is preserved by the $K_j$, since it is the sum of $A^h\mathcal O_b$ for $0\le h\le m-b$. Each new power enlarges the previous lattice by index at most $L$ using a shift of $P$. Evaluation at $x$ is well-defined on $\mathcal O_m$ by the primitive divisibility just proved, and is onto $\mathbb F_p$. Denote its kernel by $\mathcal L_m$, which is also preserved by every $K_j$ by the polynomial identities. Two normalized endpoints $A^{-t}\sum_{i<t}\eta_i T^i$ in the same modular fiber differ by a vector of $\Lambda=A^{-t}\mathcal L_m$. Since $|\det(A|_E)|=B/L$, (2) gives
~~~math
          \det\Lambda\ge
             \frac{p L^{\min(t,b)}}{B^t}\,(4B)^{-d}.                    \tag{3}
~~~
In particular one must include the lattice generated by the later word positions when $t>b$. Their index cost is what removes the apparent factor $L^t$ from the width gain.

## A stable quotient that still distinguishes the words

Work in the rational algebra underlying $E$ with its real extension. Write $M_0=2B^{3/2}$ and $\delta=(\det\Lambda)^{1/d}$. There is a nonzero rational quotient by an ideal such that the projected lattice has every positive-rank sublattice of normalized covolume at least $\delta/(2M_0)$. Here normalized covolume means covolume raised to the reciprocal of the rank. The quotient uses the orthogonal projection metric at every step.

To prove this, if the current lattice violates the stated lower bound, take a sublattice $\Gamma$ of rank $k$ of least normalized covolume $\lambda$. A minimizer exists by discreteness of the exterior power lattices. Form the rational span of all $K_j\Gamma$. This is the ideal generated by $\Gamma$ since the $K_j$ span the algebra. Its positive dimension is denoted by $r$. Its saturated lattice has covolume at most $(M_0\lambda)^r$. Indeed append the images one at a time. If an image adds $l$ dimensions, projection off the previous span has primitive kernel of rank $k-l$ on $\Gamma$, since all maps and spans are rational before orthogonal projection. The kernel lattice has covolume at least $\lambda^{k-l}$. Projecting $\Gamma$ orthogonally off this kernel in its own span therefore gives covolume at most $\lambda^l$. The composed map to the new directions kills the kernel and has norm at most $M_0$. Basis extensions supply $l$ new lattice vectors of projected volume at most $(M_0\lambda)^l$. Multiplying the successive volume bounds proves the claim for a full-rank sublattice of the ideal, and saturation can only lower covolume. [Flag argument for integral multipliers](../2026-12-09/covering-the-prime-cycle-from-a-short-rational-quotient-of-power-sums.md#the-leading-time-at-an-irreducible-rational-radical)

Pass to the quotient by this ideal. The $K_j$ still span its algebra, preserve its projected lattice and have the same uniform operator bound. The product of the saturated covolume just removed and the covolume of the projected lattice is the previous lattice covolume. Every removed piece has covolume strictly below $(\delta/2)^r$. The iterations cannot remove all $d$ dimensions, since their covolumes would then multiply to less than $\delta^d=\det\Lambda$. Thus the procedure stops in a nonzero quotient with the required bound.

Any trimmed difference $W$ of distinct binary words has leading and constant coefficients of magnitude one. Its roots are algebraic units, whereas every root of $P$ has modulus greater than one along with all of its conjugates. Hence $\gcd(W,P)=1$ in $\mathbb Q[T]$. Multiplication by $W$ is invertible even if $P$ is reducible or has repeated factors. So is multiplication by $T$. The normalized difference of two distinct words is therefore an invertible element of the rational algebra and lies in no proper ideal. Consequently all words remain distinct on the selected quotient.

## Counting the entire fiber

In the original coefficient space, all normalized words lie in the ball of radius $R_0=B\sqrt b(1+t/b)$. For completeness, add the missing column probability of $M$, if any, to its $0$ to $b-1$ transition. In the resulting stochastic walk each excursion from zero descends deterministically after its starting jump, and visits each site at most once counting the final zero and excluding the initial zero. The independent excursion durations are between one and $b$, with mean at least $bL/B$. Stop at the first excursion whose accumulated duration exceeds $t$. Its total elapsed time is at most $t+b$, and its expected elapsed time equals the mean duration times the expected number of excursions, by independence of each duration from the event that it was started. The expected visits to any site through time $t$ are thus at most $(B/L)(1+t/b)$. The absolute sum in each coordinate of $A^{-h}e_0$ over $1\le h\le t$ is bounded by the corresponding visit estimate. This proves the radius bound, which passes to each quotient by orthogonal projection.

Let $k\ge1$ be the final dimension. After scaling by $C_0=2M_0/\delta$ the projected lattice is weakly stable. For such a lattice the centered Gaussian mass with weights $e^{-\pi|v|^2/s^2}$ is at most $(1-e^{-1/(2es^2)})^{-k}$, and the same upper bound holds on each translate by Poisson summation. Take $s=\max(1,C_0 R_0/\sqrt k)$. For $\sigma\ge1$ and any lattice $\Gamma$, Gaussian duality gives $\rho_\sigma(\Gamma)=\sigma^k(\det\Gamma)^{-1}\rho_{1/\sigma}(\Gamma^*)\le\sigma^k\rho_1(\Gamma)$. Weak stability bounds $\rho_1(\Gamma)\le(1-e^{-1/(2e)})^{-k}$. The number of points in the ball is at most the translated scale-$s$ mass times $\exp(\pi C_0^2 R_0^2/s^2)$. Taking $\sigma=s$ therefore gives $\ln\#\le O(k)+k\ln^+(C_0R_0/\sqrt k)$. Now $C_0\le16 B^{5/2}\max(1,B^t/(pL^{\min(t,b)}))^{1/d}$ by (3). Since $k\le d\le b$, the determinant loss contributes at most $\ln^+(B^t/(pL^{\min(t,b)}))$. The remaining terms are $O(b[\ln(2+B)+\ln(2+t/b)])$, using $k\ln(b/k)\le b$. This proves (1) simultaneously for every translate and hence every endpoint. [Gaussian bound, Corollary 4.4 and (4.6)](https://arxiv.org/pdf/2610.29238#page=19)
