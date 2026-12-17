# Inverse-polynomial mass in short progressions of polynomial word values

Put $n=\lceil\log_2p\rceil$ for a prime $p$. Let $x\in\mathbb F_p^\times$ have order at least $n$, and let $Z=\sum_{i=0}^{n-1}e_ix^i$ with independent uniform bits $e_i$. Write $S=\operatorname{supp}Z$. Fix $C>0$, an integer $D\ge1$, and $0<\delta<1$. Suppose a polynomial $f\in\mathbb F_p[T]$ of degree $D$ maps $Z$ into an arithmetic progression of length $M\le p^{1-\delta}$ and nonzero step with probability at least $n^{-C}$. At every sufficiently large prime both conclusions below hold.

* The multiplier $x$ is a scalar reduction of a nontorsion algebraic number from a finite list depending only on $C,D,\delta$. In particular $|S|\ge\exp(c_{C,D,\delta}n)$ for some $c_{C,D,\delta}>0$.
* One scalar $v\in\mathbb F_p^\times$ satisfies $\max_{z\in S}|v z^D|_p\le M p^{o(1)}$, where $|\cdot|_p$ is the absolute value of the least representative. The error is uniform in $p,x,f$ and the progression for these fixed parameters.

For a translated progression on any fixed number of generators, there is a stronger conclusion on its original generators. If its parameter volume is at most $p^{1-\delta}$ and it carries the same probability, all bounded-digit sums of $1,x,\ldots,x^{D(n-1)}$ after one common dilation lie in a progression of parameter volume at most $p^{o(1)}$ times the original. The allowed digit bound can itself be $p^{o(1)}$. Precise coordinate bounds are given below.

Thus any fixed inverse power of the binary word length suffices for the complete-image interval exponent. The proof uses the discrete integer inverse Littlewood–Offord theorem, including for real intervals after rounding. The earlier argument for probabilities above $(\log n/n)^{1/2^D}$ gives a finite list depending only on $\delta$ in that range. [Earlier interval and finite-list estimates](short-intervals-hit-by-a-vanishing-fraction-of-binary-words.md)

## Two consequences of the discrete inverse theorem

For a list of $k$ integers whose fair binary sum has an atom of mass $\rho\ge k^{-A}$, all but $\lceil\sqrt k\rceil$ entries lie in one proper symmetric generalized arithmetic progression of rank $O_A(1)$ and cardinality $k^{O_A(1)}$. This is Nguyen and Vu's Theorem 2.5 with $\epsilon=1/3$ and $n'=\lceil\sqrt k\rceil$. Doubling a bit sum and subtracting the sum of its coefficients converts it to their fair-sign convention. A proper symmetric progression has the form $\{\sum_{j=1}^r c_j g_j: |c_j|\le L_j,\ c_j\in\mathbb Z\}$ and its cardinality bounds each $L_j$. In particular the representing coordinates are integers of polynomial size. The theorem allows repetitions and arbitrarily large entries. [Nguyen and Vu, *Optimal inverse Littlewood–Offord theorems*, Theorem 2.5](https://people.math.osu.edu/nguyen.1261/cikk/optimalILO-final.pdf#page=7)

**Short blocks in the prime field.** Set $m=\lfloor\sqrt n\rfloor$. For every fixed $A>0$, uniformly in eligible $x$, the fair sum of any contiguous $m$ original powers has largest atom less than $n^{-A}$ for all sufficiently large $n$. Extract its initial nonzero power of $x$ to start at index zero. If an atom has mass at least $n^{-A}$, lift each coefficient to its signed integer representative. The resulting integer sum ranges over an interval of length at most $mp$. One of the $O(m)$ possible lifts of the residue atom therefore has mass at least $n^{-A}/O(m)=m^{-O_A(1)}$. The discrete inverse theorem supplies a rank-$r$ progression with polynomially bounded coordinates containing a run of $\gg\sqrt m$ consecutive coefficients, since there are at most $\lceil\sqrt m\rceil$ exceptions. Rank zero is impossible since each coefficient is nonzero modulo $p$.

Take $j=1$ and $j=\lfloor m^{1/3}\rfloor$. The run contains $r+1$ terms at spacing $j$. Their $r$-dimensional coordinate vectors satisfy a nonzero integer relation of coefficient size $n^{O_A(1)}$ by maximal-rank minors. Reducing the relation modulo $p$ and canceling the initial power gives $Q_j(x^j)=0$ for a nonzero polynomial $Q_j$ of degree $\le r$ and coefficient one-norm at most $n^{O_A(1)}$. At large $p$ the content of $Q_1$ is prime to $p$. Take a primitive irreducible factor $P$ of $Q_1$ vanishing at $x$ modulo $p$. Its Mahler measure is at most $\|Q_1\|_1$ and its degree at most $r$. For the large $j$, a nonzero $\operatorname{Res}(P,Q_j(T^j))$ would be divisible by $p$, while its log magnitude is at most

~~~math
    (\deg P)\log\|Q_j\|_1+j(\deg Q_j)\log M(P)=O_A((j+1)\log n)=o(n).
~~~

Thus for a root $\alpha$ of $P$ we have $Q_j(\alpha^j)=0$. Its absolute logarithmic height satisfies $j h(\alpha)\le\log\|Q_j\|_1=O_A(\log n)$. The degree is bounded and this height tends to zero, so by Northcott and Kronecker every sufficiently late such $\alpha$ is zero or torsion. Zero cannot reduce to $x$, and the orders of torsion numbers of bounded degree are bounded. This contradicts $\operatorname{ord}_p(x)\ge n$ and proves the assertion. In particular two independent block sums agree with probability less than $n^{-A}$.

**Linear interval visits.** Suppose $k=n-o(n)$ consecutive sites have an affine function of their fair sum in an interval of length $M'\le p^{1-\delta'}$ with probability at least $n^{-A}$, for fixed $A,\delta'>0$ and nonzero slope $s$. Use signed representatives $a_i$ of $s x^i$ on these sites. Among $O(n)$ translates of the interval by multiples of $p$, one receives real integer sums with probability $\gg n^{-A-1}$, after absorbing the affine intercept. Write $a_i=M' b_i+u_i$ with $b_i\in\mathbb Z$ and $|u_i|\le M'/2$ by nearest-integer rounding. On that real event $\sum b_i e_i$ lies among $O(n)$ integers. It has an atom of mass $\gg n^{-A-2}$. The discrete inverse theorem gives a proper symmetric progression of rank $r=O_A(1)$ and polynomial size covering all but $o(n)$ of the $b_i$.

For $r\ge1$ choose $1\le q\le p^{\delta'/2}$ so that every $qM'g_j/p$ has distance $O(p^{-\delta'/(2r)})$ to an integer. This follows by subdividing each circle into $\lfloor p^{\delta'/(2r)}\rfloor$ intervals and pigeonholing the first $1+\lfloor p^{\delta'/(2r)}\rfloor^r$ points. At each covered coefficient the coordinate bounds and the rounding error give

~~~math
 |q s x^i|_p\le n^{O_A(1)}p^{1-\delta'/(2r)}+p^{1-\delta'/2}.
~~~

If $r=0$ use $q=1$ and $|a_i|\le M'/2$ at the covered sites. Hence $n-o(n)$ of the first $n$ powers have integer readings of a common nonzero multiple bounded by $p^{1-\delta''}$, for some $\delta''>0$ depending only on $A,\delta'$. The all-prime recovery theorem with erasures gives the finite list and uniform exponential growth at this multiplier. [Recovery and growth from dense integer readings](recovering-a-bounded-degree-multiplier-from-integer-readings-with-erasures.md)

## A finite list at every polynomial degree

Normalize the target to $[0,M)$ by an affine change of $f$ and call its leading coefficient $a_D$. The linear interval result covers $D=1$. For $D\ge2$ split off $D-1$ consecutive initial blocks of $m$ bits each, with independent sums $X_i$, retaining a long word $Y$ of $n-o(n)$ sites. Duplicate the block sums independently to $X'_i$. With $q_0=2^{D-1}$, the probability that all $q_0$ choices of one member of each pair give a hit after adding $Y$ and applying $f$ is at least $n^{-Cq_0}$. This is the product-space box inequality, obtained by conditional Cauchy–Schwarz at each duplication and Jensen over $Y$. By the short-block result the probability of any equality $X_i=X'_i$ is $o(n^{-Cq_0})$. Fix unequal pairs preserving simultaneous-hit probability at least $n^{-Cq_0}/2$ over $Y$.

The alternating sum of the $q_0$ values is an affine function of $Y$ with nonzero slope $D!a_D\prod_i(X'_i-X_i)$. On the simultaneous event it lies in an interval of length $O_D(M)$ modulo $p$. The linear interval result with any fixed $\delta'<\delta$ now proves the first assertion, including at the original prime. The finite list allows all its degree and coefficient bounds to be used uniformly below.

## Hyperplanes at a fixed algebraic source

Fix any nonzero nontorsion algebraic number $\alpha$, put $K=\mathbb Q(\alpha)$ and $d=[K:\mathbb Q]$. For $X=\sum_{i<m}e_i\alpha^i$, every nonzero rational linear form $\ell:K\to\mathbb Q$ and every $z\in\mathbb Q$ satisfy

~~~math
                   \Pr(\ell(X)=z)\le C_\alpha e^{-c_\alpha m},\qquad c_\alpha>0.       \tag{1}
~~~

The constants are uniform in the form and its target. Take $m\ge d$ and clear a common denominator in the coefficients $b_i=\ell(\alpha^i)$ through $i=m-1$, scaling $\ell,z$ together. If this atom has mass $\rho>0$, Fourier inversion and the triangle inequality give $\int_0^1\prod_{i<m}|\cos(\pi t b_i)|\,dt\ge\rho$. Consequently the set $E$ where the integrand is at least $\rho/2$ has measure at least $\rho/2$. Since $|\cos(\pi u)|\le\exp(-c\|u\|^2)$, on $E$ one has $\sum_{i<m}\|t b_i\|^2\ll\log(2/\rho)$. Here $\|u\|$ denotes distance to an integer.

The rational linear map

~~~math
 K\longrightarrow\mathbb Q^d,\qquad u\longmapsto
   (\ell(u),\ell(u\alpha),\ldots,\ell(u\alpha^{d-1}))
~~~

is injective because $u,u\alpha,\ldots,u\alpha^{d-1}$ span $K$ for every $u\ne0$. Thus the native probability $R$ that a sum with independent digits of law $(3/4,1/8,1/8)$ at $(0,1,-1)$ vanishes through width $m-d+1$ equals the corresponding return probability at the integer vectors $B_i=(b_i,\ldots,b_{i+d-1})$. The characteristic function of one digit is $3/4+(1/4)\cos(2\pi v)\ge\exp(-C\|v\|^2)$. On $E^d$ the triangle inequality and Cauchy–Schwarz give

~~~math
 \sum_{i=0}^{m-d}\|t\cdot B_i\|^2
 \le d\sum_{j=0}^{d-1}\sum_{i=0}^{m-d}\|t_j b_{i+j}\|^2
 \ll d^2\log(2/\rho).
~~~

Fourier inversion on the $d$-torus has a nonnegative integrand for these lazy digits. Restricting to $E^d$ proves $R\ge(\rho/2)^{d+O(d^2)}$. Conversely there is a place $v$ with $|\alpha|_v>1$ by Kronecker and the product formula. If it is archimedean choose a stride $s$ with $|\alpha|_v^s>3$ in the usual embedding modulus. If it is nonarchimedean choose $s$ with $|2|_v|\alpha|_v^s>1$. In both cases the largest differing term separates any two ternary words on sites $0,s,2s,\ldots$. Fixing the digits on the other sites bounds $R$ by $(3/4)^{\lceil(m-d+1)/s\rceil}$. The two estimates give (1), also for $m<d$ by increasing $C_\alpha$. Conditioning on an independent copy gives the same upper bound for any affine hyperplane and $X-X'$.

## Recovering all monomial values from a sparse set of windows

Choose $\alpha$ with marked polynomial $P(x)=0\bmod p$ and reduce $\alpha$ to $x$. At large $p$ the leading and constant coefficients on the finite list are invertible. From this point the argument also applies if $\alpha$ is given in advance, with any mass $\eta$ satisfying $\log(2/\eta)=o(n)$ and with no prescribed power deficit on $M$. Let $m=\lceil A_{D,\alpha}\log(2/\eta)\rceil$, with $A_{D,\alpha}$ large enough that $D C_\alpha e^{-c_\alpha m}<\eta^{2^D}/2$. The initial prime-field argument used $\lfloor\sqrt n\rfloor$ before reaching a finite list. In the present step $m=O_{C,D,\alpha}(\log n)$ when $\eta\ge n^{-C}$.

Select a window of $Dm$ sites starting at $i$. Fix its outside bits to make the conditional event density at least $\eta$. Split the window into $D$ consecutive blocks of length $m$. In each block take two independent samples and write $X_j,X'_j$ for their **native** sums using powers $1,\alpha,\ldots,\alpha^{m-1}$ within that block. Their reductions in the original word are multiplied by $x^{i+jm}$ for $0\le j<D$.

All $2^D$ modular corner values of $f$ hit the interval together with probability at least $\eta^{2^D}$. On that event form the native product $W=\prod_{j=0}^{D-1}(X'_j-X_j)$. Before conditioning on the event, the probability that $W$ belongs to any prescribed proper rational linear subspace of $K$ is at most $D C_\alpha e^{-c_\alpha m}<\eta^{2^D}/2$. Indeed (1) bounds the probability that any of the first $D-1$ differences is zero by $(D-1)C_\alpha e^{-c_\alpha m}$. Fix those differences nonzero. Multiplication by their product is a rational linear isomorphism of $K$, so the condition on the last difference lies in a rational hyperplane and (1) applies again. For $D=1$ use (1) directly. Therefore the successful products span $K$. Choose $d$ linearly independent ones.

Let $s_i=Di+\binom D2m$. The alternating sum of the $2^D$ corner values gives an integer reading of magnitude $\le2^D M$ for $D!a_D x^{s_i} W(x)$, for each selected product. Each $W$ is a polynomial in $\alpha$ of degree at most $D(m-1)$ and coefficient one-norm at most $m^D$. In the power basis $1,\alpha,\ldots,\alpha^{d-1}$ its entries have a common denominator and numerators $\exp(O_{D,P}(m))$. Indeed use the fixed rational companion matrix of $P$ to reduce successive powers, clearing a power of its leading coefficient. The resulting $d$ integer rows of numerators are independent. Their determinant $u_i$ is a nonzero integer of magnitude $\exp(O_{D,P}(m))$. Applying the adjugate, including the cleared denominators on the input readings, supplies $d$ consecutive readings at $s_i,\ldots,s_i+d-1$ with common scalar $|u_i|D!a_D$ and absolute sizes $M\exp(O_{D,P}(m))$.

Take $t=\lfloor\sqrt{n/m}\rfloor$ windows at starts $\lfloor j(n-Dm)/(t-1)\rfloor$, $0\le j<t$. With $U=\prod_i|u_i|$ over these starts, every local reading can now use the common scalar $UD!a_D$, by multiplying by $U/|u_i|$. The integer cost is $\exp(O_{D,P}(tm))=p^{o(1)}$. In particular $U<p$ for sufficiently large $p$. The distance of any $0\le k\le D(n-1)$ from one of the known runs is $H=O_D(m+n/t)=o(n)$, including both end regions and allowing $d$ extra propagation steps. Propagate the recurrence $P$ from that run in the required direction. A common power $|a b|^{\lceil H\rceil}$ of the leading and constant coefficients $a,b$ clears every new denominator, and the accumulated growth is $\exp(O_P(H))=p^{o(1)}$. All runs then give readings of the same scalar $v x^k$ modulo $p$, with $v\ne0$. The at most $n^D$ terms in $Z^D$ prove the second assertion. Since $tm+H=O_{D,P}(\sqrt{n\log(2/\eta)})$, the loss beyond $M$ is at most

~~~math
       \exp\!\big(O_{D,P}(\sqrt{n\log(2/\eta)})\big).                 \tag{2}
~~~

When $\eta\ge n^{-C}$ and the source was recovered above, this is $\exp(O_{C,D,\delta}(\sqrt{n\log n}))$. At a prescribed nontorsion source, (2) applies throughout $\log(2/\eta)=o(n)$. In particular let $M_{\rm all}$ be the least progression length covering $S^D=\{z^D:z\in S\}$ at the reduction in question. If $M\le M_{\rm all}p^{-\xi}$ for a fixed $\xi>0$, the hit probability is at most $\exp(-c_{D,P,\xi}n)$ at all sufficiently large such reductions. Otherwise a subsequence would have $\log(2/\eta)=o(n)$, forcing $M_{\rm all}\le M\exp(o(n))$ by (2), a contradiction.

## Bounded rank and the original progression generators

Fix $r\ge1$. Write the target as

~~~math
 B=b+\left\{\sum_{j=1}^r c_j g_j:0\le c_j<L_j,\ c_j\in\mathbb Z\right\},
 \qquad V=\prod_{j=1}^r L_j\le p^{1-\delta},
~~~

where the positive integer side lengths and the field generators can depend on $p$. Properness is unnecessary. Suppose $\Pr(f(Z)\in B)\ge n^{-C}$. There is a common nonzero $v$ and an integer $K_0\le\exp(O_{C,D,r,\delta}(\sqrt{n\log n}))$ such that

~~~math
 v x^k\in \left\{\sum_{j=1}^r c_jg_j: |c_j|\le K_0(L_j-1),\ c_j\in\mathbb Z\right\}
 \quad(0\le k\le D(n-1)).                                             \tag{3}
~~~

In particular $v$ is the same for every word on these sites. If its integer digits have magnitude at most $H_p\ge1$, replace $K_0$ by $K_1=K_0 H_p (D(n-1)+1)$ in (3) to contain **all** dilated word sums, rounding $K_1$ up. This is the $K_1$-fold sum of $B-B$. Its parameter volume is bounded by $(2K_1+1)^r V=p^{o(1)}V$ when $H_p=p^{o(1)}$. The same argument applies to $v z^D$, $z\in S$, since its expansion uses at most $n^D$ terms.

First compress a dilation of $B$ into an interval. Subdivide the $j$th circle into $\lceil L_jp^{\delta/r}/4\rceil$ equal arcs. Their product is at most $2^{-r}Vp^\delta<p$ for sufficiently large $p$ because each $L_j\ge1$. Two of the $p$ vectors $(t g_j/p\bmod1)_j$ lie in one cell. Their difference provides a nonzero dilation taking $B$ into a translated interval of length $O_r(p^{1-\delta/r})$. The interval result applied to the correspondingly dilated $f$ supplies the finite list for $x$ depending only on $C,D,r,\delta$.

Return to the **original** $f$ and $B$ for the sparse windows. The native hyperplane proof and its probability estimates use only the density of the event. The alternating sum on a successful $D$-cube belongs to the $2^{D-1}$-fold sum of $B-B$: its $2^{D-1}$ positive and $2^{D-1}$ negative terms cancel the translate $b$. Choose one original parameter representation at each corner, giving signed coordinates of magnitude at most $2^{D-1}(L_j-1)$ for every $j$. The independent products and their rational power-basis matrices are the same construction as above. Apply the adjugate and the cleared denominators to each coordinate separately. Their integer coefficient one-norms grow by at most $\exp(O_{D,P}(m))$ at one window and by $\exp(O_{D,P}(tm))$ after multiplying by $U/|u_i|$. The powers from each run have the common scalar $UD!a_D$ with $a_D$ the leading coefficient of the original $f$.

For propagation, apply the rational recurrence to the coordinate vectors of one run, forward or backward as needed. Taking their linear combinations commutes with evaluation against $(g_j)$ modulo $p$, since the denominators are powers of leading or constant coefficients prime to $p$. Multiply every resulting vector by the same $|ab|^{\lceil H\rceil}$ as above. All its entries are then integers and the $j$th entry is bounded by $\exp(O_{D,P}(tm+H))(L_j-1)$, even when $L_j=1$. This proves (3) on the given generators and proves the volume and word bounds. At a prescribed source the same proof gives the loss (2) at every subexponential mass, also without any volume deficit assumption.

## The interval exponent

For a prescribed mass $1\ge\eta(p)\ge n^{-C}$, let $m_{D,\eta}(p,x)$ be the least progression length attaining this mass for some polynomial of exact degree $D$. With $T_p=(\log_2p)(\log_2\log_2\log_2p)$,

~~~math
 \limsup_{p\to\infty}\max_{\operatorname{ord}_p(x)\ge T_p}
     \frac{\log(p/m_{D,\eta}(p,x))}{\log p}
     =\sup_P\frac{(1-D\log_2 M(P))_+}{\deg P},
~~~

where $P$ ranges over minimal polynomials of nontorsion algebraic units. Along any subsequence with positive limiting deficit, apply the second assertion at a smaller fixed $\delta$ to bound it by the complete-monomial-image exponent. The converse already holds with every word in the progression and $f(T)=T^D$. The shrinking-mass conclusion still assumes a short progression carrying the stipulated probability. The general binary growth problem also includes multipliers with no such measurement. [Exact exponent for complete monomial images](polynomial-images-of-ordinary-subset-sums-in-short-progressions.md#the-exact-exponent-for-fixed-positive-mass)
