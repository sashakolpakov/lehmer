# The multiplicative boundary of frequencies concentrated near zero

Let $p$ be an odd prime, $Q=\ln p$, $x\in\mathbb F_p^\times$, and $n\ge2$. Write $E$ for the negative log of the collision probability of the fair binary sum on the first $n$ powers of $x$. For a nonempty frequency set $A$ let
$$
 D(A)=\ln(p/|A|),\qquad \eta_y(A)=|A\mathbin\triangle yA|/|A|,\qquad
 u(A)=|A|^{-1}\sum_{h\in A}[1-\Re e^{2\pi i h/p}].
$$
A slow binary word produces an actual set with a small multiplicative boundary at scale $1/n$. At any fixed rational dilation one can compute the sharp cost in $D(A)$ of approaching this type of invariance while concentrating near zero.

## A set at the original word length

There are absolute constants such that every word as above gives a nonempty $A$ satisfying
$$
 D(A)\le E+\ln4,\qquad
 \eta_x(A)\le 16/n,\qquad u(A)\le 16E/n.                              \tag{1}
$$
Write $F_n(h)=\prod_{i<n}\cos^2(\pi hx^i/p)$, whose uniform mean is $e^{-E}$, and let $\nu_0(h)=e^E F_n(h)/p$. Its relative entropy with respect to the uniform law is $E+\mathbb E_{\nu_0}\ln F_n$, so $\mathbb E_{\nu_0}[-\ln F_n]\le E$. Let $l=\lceil n/2\rceil$ and average the pushforwards of $\nu_0$ by $1,x,\ldots,x^{l-1}$ to obtain $\nu$. Its maximum atom is at most $e^E/p$, and $\|\nu-x_*\nu\|_1\le2/l$ by cancellation of all intermediate translates. For every $0\le t\le n-l$,
$$
 \mathbb E_\nu[1-\Re e^{2\pi i hx^t/p}]\le 2E/l,\qquad
 \mathbb E_\nu\|hx^t/p\|^2\le E/(4l),                                  \tag{2}
$$
where the norm is distance to the nearest integer. These follow by summing the one-site inequalities $2\sin^2 u\le-2\ln(\cos^2u)$ and $4\|u/\pi\|^2\le-\ln(\cos^2u)$ over the $l$ translated sites. For $A_s=\{\nu>s\}$ use probability $|A_s|\,ds$ on levels $s\ge0$. The mean relative boundary is $\|\nu-x_*\nu\|_1$ and the mean angular cost is at most $2E/l$. The levels with $|A_s|<p e^{-E}/4$ have mass at most $1/4$ by the maximum-atom bound. Markov's inequality on the other two means gives (1).

Conversely, suppose $\Re\sum_{h\in A} e^{2\pi i h/p}\ge a|A|$ for $0<a\le1$. Let $b_m$ denote the largest number of labeled sites among the first $m$ powers whose binary sums are all distinct. Then
$$
 D(A)\ge a^2 b_m/8,\qquad
 m=\min\{n,1+\lfloor a/(2\eta_x(A))\rfloor\},                           \tag{3}
$$
using $m=n$ when the boundary is zero. Indeed each of the first $m$ powers has mean real character at least $a/2$ on $A$ by the triangle inequality on translates. On a dissociated subfamily of size $b_m$, the exponential moment at uniform frequency of $t$ times the sum of its real characters is at most $\cosh(t)^{b_m}\le e^{b_m t^2/2}$. Expand the product of the linear chord bounds for the exponentials; every nonconstant term integrates to zero by dissociation. Jensen on $A$ at $t=a/2$ proves (3). Since $b_n\le\lceil n/m\rceil b_m$ and the binary support has size at most $\sum_{i\le b_n}\binom ni$, existence of sets with $D(A)=o(n)$, $\eta_x(A)=O(1/n)$ and $1-u(A)$ bounded away from zero is sufficient for $E=o(n)$. See the [translated dissociated-mask estimate and support bound](the-fourier-weights-detected-by-one-binary-collision-rate.md).

## The sharp constant at a rational dilation

Fix coprime integers $a,b$, with $b>0$ and $a/b\notin\{0,1,-1\}$. Write $M=\max(|a|,b)$ and take the residue $y=a/b\bmod p$ at primes $p\nmid ab$. For arbitrary nonempty sets with $D(A)=o(Q)$, $u(A)\to0$ and $\eta_y(A)\to0$,
$$
 \liminf_{p\to\infty}D(A)\,\eta_y(A)\ \ge 2\ln M .                       \tag{4}
$$
Put $\rho=1/(2(|a|+b))$. The fraction $\delta$ of sites of $A$ with $\|h/p\|\ge\rho$ tends to zero by the angular hypothesis. Write $\omega=\eta_y(A)/2$, the fraction of one-step exits. For any integer $k\ge1$ with $k\omega\le1-\epsilon$, at least $\epsilon|A|$ starts stay in $A$ through steps $0,\ldots,k$. For each such start take centered integer representatives $z_i$ of $hy^i$. The carries $c_i=(b z_{i+1}-a z_i)/p$ are integers of magnitude at most $(|a|+b)/2$, and are zero whenever both sites have distance less than $\rho$ from zero on the circle. On the uniform law on the surviving starts, each carry is nonzero with probability at most $2\delta/\epsilon$ by bijectivity at each step. Its Shannon entropy is at most $h_2(2\delta/\epsilon)+(2\delta/\epsilon)\ln(2+|a|+b)$ when $2\delta/\epsilon\le1/2$, where $h_2$ is binary entropy in natural logarithms.

For any two starts with the same carry word, their centered differences obey $b(z_{i+1}-z_{i+1}')=a(z_i-z_i')$ over the integers. The first difference is $b^k t$ and the last is $a^k t$ for the same integer $t$. The set of possible $t$ relative to a fixed start therefore has diameter at most $p/M^k$. Each fiber has at most $1+p/M^k$ elements. Conditioning on the carries gives
$$
 D(A)\ge \min(k\ln M,Q)-\ln(2/\epsilon)
        -k\big[h_2(2\delta/\epsilon)+(2\delta/\epsilon)\ln(2+|a|+b)\big].
$$
Let $m=\min(1/\omega,Q/(2\ln M))$, interpreting $1/0=\infty$. Take $\epsilon=\max(\sqrt\delta,m^{-1/2})$ and $k=\lfloor(1-\epsilon)m\rfloor$. Then $m\to\infty$ and $D(A)\ge(1-o(1))m\ln M$. The alternative $m=Q/(2\ln M)$ contradicts $D(A)=o(Q)$ eventually, proving (4).

The constant is attained. For any integers $k\to\infty$ with $k=o(Q)$ let $B$ be the integers in $[t,2t)$ coprime to $ab$, where $t=\lfloor p/(4kM^k)\rfloor$. Take the union of $a^i b^{k-1-i}B$ for $0\le i<k$ modulo $p$. All representatives have absolute value $O(p/k)$. The levels are disjoint by comparing valuations at a prime dividing $ab$, and the outgoing last level has no return to the union: after clearing $b$ both sides have magnitude at most $p/(2k)$, so congruence implies integer equality, again ruled out by valuation. Thus $\eta_y=2/k$, $u=O(1/k^2)$ and $D=k\ln M+O_{a,b}(1)$. In particular $x=2$ has these sets at every $1\ll k\ll\ln p$ with $k/\ln p\to0$, although its natural-width binary sums cover the entire prime field and have collision exponent $\ln p+O(1)$. Qualitative near-invariance on an arbitrarily growing shorter scale does not imply the small-word conclusion of (3).

## A finite simultaneous bound for rational translates

Let a probability law $\nu$ on $\mathbb F_p$ have entropy deficit $D=Q-H(\nu)$. Label the vertices of any finite rooted tree by nonzero rationals $T_j$, with root label $1$ and all labels units at $p$. For a $\nu$-random input $h$ write $z_j$ for the centered lift of $hT_j\bmod p$. Suppose $\mathbb E(z_j/p)^2\le v'$ at every vertex. For an edge $e:j\to k$ put $T_k/T_j=a_e/b_e$ in lowest terms, $b_e>0$, $W_e=|a_e|+b_e$ and $c_e=(b_ez_k-a_ez_j)/p$. Define $\mathcal H=\operatorname{lcm}_j\operatorname{den}(T_j)\,\max_j|T_j|$. Then
$$
 \min(Q,\ln\mathcal H)\le D+\ln2+\sum_e H(c_e),\qquad
 H(c_e)\le \tfrac12\ln[2\pi{\rm e}(W_e^2v'+1/12)].                     \tag{5}
$$
For $t_e=W_e^2v'\le1/2$ one may also use $H(c_e)\le h_2(t_e)+t_e\ln(2+W_e)$. Two realizations with all the same carries have differences $T_j(z_0-z'_0)$ at every vertex. Integrality at all vertices forces the lcm of all denominators to divide $z_0-z_0'$, and the centered bounds hold at the vertex of largest absolute label. This gives a common fiber size at most $1+p/\mathcal H$, proving the first inequality by the entropy chain rule. The triangle inequality in $L^2$ gives $\mathbb E c_e^2\le W_e^2v'$. Adding independent uniform jitter on $[-1/2,1/2]$ preserves the entropy as differential entropy and adds $1/12$ to variance, proving the Gaussian upper bound. The second bound follows from integrality and the finite alphabet. In particular (5) applies with $D\le E$ and $v'=E/(4l)$ to every simultaneous system of rational lifts of powers at times in $[0,n-l]$ by (2), irrespective of the number of edges. The entropy bound in (5) for growing edge heights and the possible absence of small rational representatives are limitations on using this calculation to bound $E/n$ uniformly.

## The exact boundary cost at a fixed algebraic unit

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$, put $d=\deg P$ and $H=\ln M(P)>0$, and use any degree-one reduction $\alpha\mapsto x$ at $p$. As $p\to\infty$ through these reductions, every sequence of nonempty sets with $D(A)=o(Q)$, $u(A)\to0$ and $\eta_x(A)\to0$ satisfies
$$
 \liminf D(A)\eta_x(A)\ \ge\ 2H.                                        \tag{6}
$$
At **every** such reduction one can choose sets attaining the limit $2H$, with $D(A)\to\infty$. The following finite estimate also specifies where the dependence on a varying polynomial enters.

Write $W=\|P\|_1$ and assume $p\nmid\operatorname{disc}P$. For integers $k\ge d$ and $0<\epsilon<1$ with $k\eta_x(A)/2\le1-\epsilon$, put $\delta=W^2 u(A)/(8\epsilon)$. If $\delta\le1/2$, then
$$
 D(A)\ge \min(Q,(k+1-d)H)-C d(d+H+1)-\ln(1/\epsilon)
 -(k+1-d)\big[h_2(\delta)+\delta\ln(2+W)\big].                          \tag{7}
$$
Here $C$ is absolute. As above, at least $\epsilon|A|$ starts $h$ stay in $A$ through time $k$. For centered integer representatives $z_i$ of $hx^i$ associate the $k+1-d$ integral carries
$$
 c_i=p^{-1}\sum_{t=0}^d P_t z_{i+t},\qquad 0\le i\le k-d .
$$
At every site the expectation of $(z_i/p)^2$ on the surviving starts is at most $u(A)/(8\epsilon)$, since $1-\cos(2\pi t)\ge8\|t\|^2$ and multiplication is a bijection. Thus $\mathbb E c_i^2\le\delta$ by the triangle inequality in $L^2$, and $|c_i|\le W/2$. The last bracket of (7) bounds the entropy of each carry.

Fix a carry vector and subtract from every realization one fixed realization. Write $v_i$ for the resulting integer differences, with $|v_i|\le p$. They satisfy the native linear recurrence of $P$. In $K=\mathbb Q(\alpha)$ there is a unique $\gamma$ with $v_i=\operatorname{Tr}_{K/\mathbb Q}(\gamma\alpha^i)$ for $0\le i<d$ by the nondegenerate trace pairing, hence through $k$ by recurrence. For each root $\lambda$ of $P$ put $q_\lambda(T)=P(T)/(T-\lambda)$. Lagrange interpolation gives
$$
 \sigma_\lambda(P'(\alpha)\gamma)=\sum_{i=0}^{d-1}(q_\lambda)_i v_i .
$$
Indeed summing the trace expansion annihilates every root other than $\lambda$. Synthetic division makes the coefficients of $q_\lambda$ integer polynomials in $\lambda$; therefore $\xi=P'(\alpha)\gamma\in\mathbb Z[\alpha]$. The same interpolation on the final $d$ samples multiplies the left side by $\lambda^{k+1-d}$. Since $\|q_\lambda\|_1\le 2^{d-1}e^H$, these descriptions give
$$
 |\sigma_\lambda\xi|\le 2^{d-1}e^H p\,\min(1,|\lambda|^{-(k+1-d)}).
$$

For differences between any two realizations, $v_i\equiv (h-h')x^i\bmod p$. In the squarefree residue algebra $\mathbb Z[\alpha]/p$, the interpolation formula at any root $\lambda\ne x$ of $\bar P$ gives the value $(h-h')q_\lambda(x)=0$ in the algebraic closure of the residue field. Consequently multiplication by the difference of the corresponding $\xi$'s has rank at most one modulo $p$. Its integer determinant, the field norm, is nonzero for distinct starts and is divisible by $p^{d-1}$, by Smith normal form. Scale each embedding by its displayed upper bound. The product of these bounds, counting both complex embeddings in each pair, is $(2^{d-1}e^H p)^d e^{-(k+1-d)H}$. Thus the sup-distance of two scaled points is at least $(2^{d-1}e^H)^{-1}(e^{(k+1-d)H}/p)^{1/d}$. Packing in the product of intervals and disks gives at most
$$
 \exp[C d(d+H+1)]\,[1+p e^{-(k+1-d)H}]
$$
points in this carry fiber, since the norm-ball volume scales as the $d$th power of its radius. The map from a start to $\xi$ is injective by the first coordinate. The fiber bound, subadditivity of the carry entropies, and the number of surviving starts prove (7), adjusting $C$ for the factor two.

For fixed $P$, discard its finitely many ramified reduction primes. Put $m=\min(2/\eta_x(A),Q/(2H))$, $\epsilon=\max(\sqrt{u(A)},m^{-1/2})$ and $k=\lfloor(1-\epsilon)m\rfloor$. Equation (7) gives $D(A)\ge(1-o(1))mH$. As in (4), $D(A)=o(Q)$ excludes the second alternative and gives (6).

For attainment take any $k\to\infty$, $k=o(Q)$, and $\rho=1/k$. The finite frequency group embeds in the compact character torus of $\mathbb Z[\alpha]$ by $h\mapsto[f(\alpha)\mapsto e^{2\pi i h f(x)/p}]$. Parameterize that torus as the real embedding space of $K$ modulo the trace-dual lattice. Consider the symmetric embedding box with coordinate moduli at most
$$
 \frac{\rho}{4d}\min(1,|\sigma\alpha|^{-(k-1)}).
$$
Throughout it, all traces against $1,\alpha,\ldots,\alpha^{k-1}$ have absolute value at most $\rho/4$. For $k\ge d$ the box injects in the torus: if two points differ by the dual lattice, all their first $d$ traces are integers of modulus below one, hence zero. Its normalized Haar volume is at least $c_P\rho^d e^{-(k-1)H}$, counting two real dimensions per complex place. Some translate therefore contains at least $p c_P\rho^d e^{-(k-1)H}$ of the embedded frequencies, by Haar averaging. Subtract one of them. This gives a set $B$ of at least that size satisfying $\|hx^i/p\|\le\rho/2$ through the first $k$ positions. This is the same translate-and-subtract construction used for [measured power intervals](the-number-field-height-of-every-rich-dilation-of-a-measured-power-interval.md#a-lower-bound-for-each-lift).

Take $A=\bigcup_{i<k}x^iB$. Then $u(A)=O(\rho^2)$ and $D(A)\le kH+O_P(\ln(2k))$. On every multiplicative orbit each component of $A$ either fills that orbit or contains at least $k$ consecutive points, because it contains a full length-$k$ segment generating one of its points. Each proper component has one exit. Thus $\eta_x(A)\le2/k$, including the orbit at zero, and the upper bound for the product in (6) tends to $2H$. Applying its already proved lower bound yields equality in the limit. The finite loss in (7) shows explicitly why this exact fixed-source boundary cost alone does not supply a positive absolute growth rate as the unit varies.

## Sets contained in one arc

For the same fixed $P$, let $I_\rho=\{h:\|h/p\|\le\rho\}$, with $0<\rho<1/W$, and let $t\ge d$ be an integer. Put $Z_t=p\rho^d e^{-tH}$. Uniformly in the reduction $x$ at every $p\nmid\operatorname{disc}P$, whenever $Z_t$ exceeds a sufficiently large constant depending only on $P$,
$$
 \min_{\varnothing\ne A\subset I_\rho,\ \eta_x(A)\le2/t}D(A)
   =tH+d\ln(1/\rho)-\ln t+O_P(1).                                        \tag{8}
$$
Both the factor $t$ in the optimal cardinality and the dependence on the arc length can be seen by counting successive visits. Let $C_t=\bigcap_{0\le i<t} x^{-i}I_\rho$ be the set of starts with at least $t$ visits in a row. The translate-and-subtract box used above gives $|C_t|\ge c_P Z_t$. All centered lifts in such a run have absolute value at most $\rho p$. Every carry is zero since $W\rho<1$. Using zero as the reference in the trace interpolation, the embedding bounds in the proof of (7) now have $\rho p$ in place of $p$ and exponent $t-d$ in place of $k+1-d$. Packing therefore gives $|C_t|\le C_P(1+Z_t)$. In fact $C_t=\{0\}$ if $Z_t<c'_P$: a nonzero start would have nonzero integral norm divisible by $p^{d-1}$, and the product of the embedding bounds is at most $C'_P p^{d-1}Z_t$.

Choose a fixed integer $b=b(P)$ large enough that $C_Pe^{-bH}\le c_P/4$. When $Z_t\ge4C_P/c_P$, we have $|C_t|-|C_{t+b}|\ge c_P Z_t/2$. On each multiplicative orbit, a proper run of $I_\rho$ of length $j$ contributes $(j-t+1)_+$ to $|C_t|$, while a full orbit contributes the same number of starts to both counts. Consequently each proper run of length at least $t$ contributes at most $b$ to the difference. There are at least $c_P Z_t/(2b)$ such runs. The union of the first $t$ sites of each has boundary exactly $2/t$ and size at least $t c_P Z_t/(2b)$. Conversely, for every admissible $A$, at most $(t-1)\eta_x(A)|A|/2$ starting points of $A$ exit before the $t$th visit. Thus $|A|/t\le |C_t|$. These bounds prove (8). In particular, when $\ln(p\rho^d)\to\infty$, the longest run beginning at a nonzero frequency has length $H^{-1}\ln(p\rho^d)+O_P(1)$ by the two bounds on $C_t$.
