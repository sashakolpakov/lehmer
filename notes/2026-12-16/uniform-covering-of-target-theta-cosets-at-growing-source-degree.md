# Uniform covering of target theta cosets at growing source degree

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit, of degree $d$ and logarithmic Mahler measure $0<H\le A$. Write $u$ for the number of its roots on the unit circle, counting both members of a conjugate pair. Let $p$ be an odd prime, $P(x)=0\bmod p$, and $Q=\ln p$. For a target $y\in\mathbb F_p$, let

~~~math
 V_y(W)=\min\left\{\sum_{j=0}^{W-1}(2v_j-1)^2:
           v\in\mathbb Z^W,\quad \sum_{j=0}^{W-1}v_j x^j=y\bmod p\right\}.
~~~

Fix $\epsilon>0$ and an upper bound $E_0$ for $E$, and suppose $e^{2H}+\epsilon\le E\le E_0$. Let $J_{1/2}$ be the first width with $V_{1/2}(W)\le EW$, and $J_{\rm all}$ the first width with this bound for every target. As $p$ tends to infinity with $d\ln(2d)=o(\ln Q)$, **both widths** satisfy

~~~math
 HJ=Q-\frac{d+u}{2}\ln(Q/H)
          +O_{A,E_0,\epsilon}\!\left(d^2\ln(2d)\right).                 \tag{1}
~~~

The error is uniform in the polynomial, the prime and its residue root. One may replace $\ln(Q/H)$ by $\ln Q$ in (1). For fixed $P$ and $E>M(P)^2$, this gives an additive $O_{P,E}(1)$ error in the width. The statement also holds if widths are required to be even, since padding by a zero digit increases the cost by one. The definition of the energy comes from the [first Fourier index of the target theta series](the-first-fourier-index-of-a-target-theta-series-at-the-benchmark-width.md).

## A uniform bound for the projection

List all roots as $z_1,\ldots,z_d$. Put $S_i^2=\sum_{j<W}|z_i|^{2j}$ and $S=\prod_i S_i$. Write $\Delta_k$ for the Gram determinant of $P,TP,\ldots,T^{k-1}P$ in the coefficient norm, with $\Delta_0=1$, and put $r_k=\Delta_k/\Delta_{k-1}$. For $W\ge2d$, every target satisfies

~~~math
 V_y(W)\le \sum_{k=1}^{W-d} r_k
           +\exp\!\left(O_A(d\ln(2d))\right)(p/S)^{2/d}.               \tag{2}
~~~

Use the real space of conjugation-compatible vectors in $\mathbb C^d$ with the ordinary Euclidean norm on all $d$ entries. The normalized evaluation matrix has entries $L_{ij}=z_i^j/S_i$, $0\le j<W$. The image of $\mathbb Z^W$ is the embedding of the order $\mathbb Z[z_1]$ with its $i$th coordinate divided by $S_i$. The images of the relations modulo $p$ form the index-$p$ ideal given by $z_1\mapsto x$. The covolume of this normalized ideal is $p\sqrt{|\operatorname{disc}P|}/S$. Indeed the first $d$ columns before normalization are the Vandermonde matrix, and realifying a conjugate pair with coordinates $\sqrt2\operatorname{Re},\sqrt2\operatorname{Im}$ preserves that absolute determinant. Any nonzero element of the ideal has norm divisible by $p$, since the multiplication map on the order is singular modulo $p$. Its normalized Euclidean length is at least $(p/S)^{1/d}$ by the product of the coordinate moduli.

Hadamard's bound on the rows of the Vandermonde matrix gives $\sqrt{|\operatorname{disc}P|}\le d^{d/2}e^{(d-1)A}$. If $\lambda_i$ are the Euclidean successive minima of the normalized ideal, then $\lambda_1\ge(p/S)^{1/d}$. Minkowski's second theorem bounds $\lambda_d$ by $2^d$ times the covolume divided by the unit-ball volume and by $\lambda_1^{d-1}$. The unit ball contains the cube of side $2/\sqrt d$. Rounding coefficients along $d$ independent vectors of lengths at most $\lambda_d$ gives covering radius at most $d\lambda_d/2$. Consequently the covering radius is at most $\exp(O_A(d\ln(2d)))(p/S)^{1/d}$. [Minkowski's second theorem](https://live.ocw.mit.edu/courses/18-225-graph-theory-and-additive-combinatorics-fall-2023/mit18_225_f23_lec22-25.pdf#page=21)

To return to coefficient space we need the least singular value of $L$. Put $b_i=\max(1,|z_i|)^{d-1}$, and define $B_{ir}=z_i^r/b_i$ for $0\le r<d$. Its entries have modulus at most one, its operator norm is at most $d$, and

~~~math
 |\det B|=\sqrt{|\operatorname{disc}P|}\,e^{-(d-1)H}
     \ge e^{-(d-1)A}.
~~~

Thus $\sigma_{\min}(B)\ge e^{-(d-1)A}d^{-(d-1)}$. Split $L$ into blocks of $d$ consecutive columns. The complete blocks are $D_h B$, with diagonal factors $(D_h)_{ii}=z_i^{hd}b_i/S_i$ for $0\le h<\lfloor W/d\rfloor$. For each row, bounding the incomplete final block by $d\,e^{2dA}b_i^2|z_i|^{2(\lfloor W/d\rfloor-1)d}$ gives

~~~math
 \sum_h |(D_h)_{ii}|^2\ge \frac1{2d e^{2dA}}.
~~~

The positive-semidefinite inequality $LL^*\ge\sum_h D_h BB^* D_h^*$ now gives $\sigma_{\min}(L)\ge\exp(-O_A(d\ln(2d)))$. It also bounds the inverse on the real orthogonal complement of the coefficient kernel by conjugation symmetry.

Approximate the image of the center $\mathbf1/2$ by the desired coset of the normalized ideal. Choose an integral lift of that coset point. Its displacement from the center perpendicular to $\ker L$ has length at most $\exp(O_A(d\ln(2d)))(p/S)^{1/d}$. The integral kernel consists exactly of the integer combinations of the $W-d$ consecutive shifts of $P$, by monic polynomial division. Round successively in the reverse order along their Gram–Schmidt basis, subtracting integer multiples of the original shifts. Each orthogonal coordinate then has absolute value at most half its Gram–Schmidt length. The squared length along the kernel is at most $\frac14\sum_{k\le W-d}r_k$. The two displacements are perpendicular. Multiplying their squared sum by four proves (2).

## The cost of rounding in the kernel

For fixed $P$, the consecutive-shift basis has total squared Gram–Schmidt length

~~~math
 \sum_{k=1}^K r_k=M(P)^2 K+uM(P)^2\ln K+O_P(1).                       \tag{3}
~~~

Indeed $\Delta_K=\det(LL^*) S^2/|\operatorname{disc}P|$ at $W=K+d$. To see this, the matrix of ordinary evaluation factors into the square Vandermonde matrix times the $d$-by-$W$ matrix of polynomial remainders modulo $P$. The remainder matrix has complementary maximal minors equal up to sign to those of the shift basis, since the two row spaces are orthogonal and each has a unit maximal minor on complementary columns. Cauchy–Binet gives the claimed determinant. The normalized evaluation matrix has row norms one, and its least singular value has a positive lower bound for fixed $P$ by the complete-block argument. The geometric series for each row then gives $\Delta_K\asymp_P e^{2KH}K^u$. [Complementary-minor identity and determinant ratios](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

The number $\sqrt{r_k}$ is the least coefficient norm of $PF$ over real monic $F$ of degree $k-1$. Jensen and Parseval give $\sqrt{r_k}\ge M(P)$, and multiplying a previous minimizer by $T$ shows that $r_k$ is nonincreasing. Set $s_k=\ln(r_k/M(P)^2)$. Then $\sum_{k\le K}s_k=u\ln K+O_P(1)$, so subtraction of the corresponding partial sum at $\lfloor K/2\rfloor$ gives $s_K=O_P(1/K)$. Expanding $e^{s_k}$ with summable quadratic errors proves (3). Every ordered lattice basis has product $\Delta_K$ of its squared Gram–Schmidt lengths. By the arithmetic-geometric mean their sum is at least $K\Delta_K^{1/K}=M(P)^2K+uM(P)^2\ln K+O_P(1)$. Thus the shift basis achieves the optimal logarithmic correction for this rounding bound.

For the growing-degree statement we need a uniform leading term. The coefficient bound for a monic polynomial gives $r_1\le4^d e^{2A}$. Monotonicity gives $r_k\le\Delta_k^{1/k}$. Hadamard's bound on the evaluation rows and $|\operatorname{disc}P|\ge1$ yield

~~~math
 2H\le\ln r_k\le2H+\frac{2(d-1)A+d\ln(k+d)}{k}.
~~~

Use $r_1$ for $k\le\sqrt W$ and the displayed estimate after that. Uniformly when $d\ln(2d)=o(\ln W)$, the sum in (2) is at most $(e^{2H}+o_A(1))W$. In particular $S\ge e^{(W-1)H}$ gives $V_y(W)\le(e^{2H}+o_A(1))W$ at **every** residue root when $WH\ge Q$ in this degree range.

## The logarithmic correction to the hitting width

Uniformly for all $W\ge1$ one has

~~~math
 e^{(W-1)H}W^{u/2}\le S\le
 e^{(W-1)H}W^{u/2}\exp(O_A(d^2\ln(2d))).                               \tag{4}
~~~

For the upper bound, take the squarefree union of $P$ and its monic reciprocal. It has degree $D\le2d$ and measure at most $e^{2A}$. Distinct roots $z,z'$ of this polynomial have separation at least $\exp(-O_A(d\ln(2d)))$. Indeed subtract their rows in the Vandermonde determinant. The difference has norm at most $|z-z'|D^{3/2}\max(1,|z|,|z'|)^{D-2}$. Bound the other rows by $\sqrt D\max(1,|z_i|)^{D-1}$. Their product, including the maximum from the difference row, is at most $|z-z'|D^{(D+2)/2}e^{4AD}$, whereas the absolute determinant is at least one. For each nonneutral $z_i$ use $z'=1/\overline{z_i}$ and $e^{-A}\le |z_i|\le e^A$. The corresponding geometric sum has square root at most $\max(1,|z_i|)^{W-1}\exp(O_A(d\ln(2d)))$. Neutral rows give $\sqrt W$ exactly. Multiplication proves (4), and one expanding root also shows $|\ln H|=O_A(d\ln(2d))$.

If $F=\sum v_jT^j$ reaches $1/2$ at cost $R$, the algebraic integer $2F(z_1)-1$ has nonzero norm divisible by $p$. Its coefficient vector has length at most $\sqrt R+\sqrt{W-1}\le2\sqrt R$, by adding $(0,1,\ldots,1)$ to $2v-\mathbf1$. Therefore $p\le(2\sqrt R)^d S$. For $R\le EW$, (4) gives the necessary inequality

~~~math
 G(W):=WH+\frac{d+u}{2}\ln W
       \ge Q-O_{A,E_0}(d^2\ln(2d)).
~~~

In the range $Q/(2H)\le W\le 2Q/H$, the degree hypothesis and the bound on $|\ln H|$ give $d\ln(2d)=o(\ln W)$. The uniform rounding estimate leaves at least $\epsilon W/2$ of the allowed cost in (2) for all sufficiently large inputs along any such sequence. By the lower bound in (4), the projection fits this allowance whenever $G(W)\ge Q+C_{A,\epsilon}d^2\ln(2d)$ with a sufficiently large constant. This suffices simultaneously at all targets. The two bounding levels of the increasing function $G$ lie in the indicated range since $d\ln(Q/H)=o(Q)$. Rounding a width to an integer changes $G$ by $O_A(1)$ there. Padding preserves each covering condition, so both first widths satisfy $G(J)=Q+O_{A,E_0,\epsilon}(d^2\ln(2d))$. Finally $\ln J=\ln(Q/H)+O(1)$ in this range. This proves (1).
