# Counting large binary Fourier amplitudes at a fixed algebraic unit

Let $P$ be the minimal polynomial of a nontorsion algebraic unit $\alpha$, let $M=M(P)$, and let $u$ count the complex embeddings with $|\sigma\alpha|=1$, counting conjugates separately. Fix $0<t<1$. At a prime $p$ with $P(x)=0$ in $\mathbb F_p$, count the nonzero frequencies whose ordinary binary Fourier amplitude is at least $t$,

```math
 N_t(p,x)=\#\left\{h\ne0:
                 \prod_{j=0}^{n-1}|\cos(\pi h x^j/p)|\ge t\right\}.
```

For $Wf(z)=(f(xz)+f(xz+1))/2$, the operator $W^n$ sends each additive character to a scalar multiple of another additive character. The displayed amplitude is the modulus of that scalar. Its square is an eigenvalue of $`(W^n)^*W^n`$. At $n=\lceil\log_2p\rceil$ and $1<M<2$, uniformly over all reducing roots of this fixed polynomial, one has

```math
 N_t(p,x)=p M^{-n}\exp(O_{P,t}(\log(2n))).
```

If $u>0$, there is a two-sided estimate retaining the polynomial factor,

```math
                N_t(p,x)\asymp_{P,t}p M^{-n} n^{-u/2}.                 \tag{1}
```

Both conclusions apply as $p\to\infty$ through primes admitting such a root. More generally (1) holds for $u>0$ whenever $n\to\infty$ and $p M^{-n}n^{-u/2}\to\infty$. Constants depend on the fixed polynomial and threshold. For the paired Salem example with $u=4$, the counts at $x$ and $x^2$ therefore have ratio $\asymp_t\lambda^n$. The two multipliers obey the same three-position discrepancy estimate on a positive-density set of primes. [Paired example](ordinary-subset-sums-when-every-three-power-phases-are-uniform.md#two-growth-exponents-with-the-same-three-position-bounds) · [Singular values of the forward binary walk](../../solved-conjectures/research/lehmer-mahler-measure/how-many-singular-values-of-the-forward-affine-walk-can-be-large.md)

## The lower count

For each frequency $h$ write $\theta_j(h)$ for the centered real representative of $hx^j/p$ modulo one and use its first $d=\deg P$ readings. There are unique conjugation-compatible coefficients $c_\sigma(h)$ in the real Minkowski space such that $\theta_j(h)=\sum_\sigma c_\sigma(h)(\sigma\alpha)^j$ for $0\le j<d$. The fixed inverse Vandermonde bounds all these coefficients independently of $p$. Continuing this solution of the monic recurrence agrees with $hx^j/p$ modulo one at every later site.

Partition this bounded box of coefficients using side lengths a fixed small $\eta$ times
```math
 R_\sigma=
 \left(\sum_{j=0}^{n-1}|\sigma\alpha|^{2j}\right)^{-1/2}.
```

For a complex pair use one real and one imaginary side at the same scale. The product of the scales, in real dimension $d$, satisfies $V_n=\prod_\sigma R_\sigma\asymp_P M^{-n}n^{-u/2}$. If two frequencies are in one cell, subtract their continued recurrence solutions. Their squared sum through time $n$ is $O_P(\eta^2)$ by Cauchy–Schwarz and the definition of the scales. The centered phases of their frequency difference have no larger squared sum. Choose $\eta$ small enough for every such difference to have amplitude at least $t$, using $\log |\cos(\pi z)|\ge-C z^2$ for $|z|\le1/4$. There are $O_{P,t}(1/V_n)$ cells. Cauchy–Schwarz produces $\gg_{P,t}p^2 V_n$ ordered pairs in common cells. Each difference occurs at most $p$ times. Removing the zero frequency gives $N_t(p,x)\gg_{P,t}pV_n$ when $pV_n\to\infty$.

## The upper count

Every counted frequency satisfies $\sum_{j<n}\theta_j(h)^2\le A_t$ by $|\cos(\pi z)|\le e^{-2z^2}$ on the centered interval. Its recurrence errors $b_i=\sum_{j=0}^{d}P_j\theta_{i+j}(h)$ are integers on the complete windows, with $`\sum_i b_i^2\le\|P\|_1^2 A_t`$ by the triangle inequality in $\ell^2$. Thus there are at most $n^{O_{P,t}(1)}$ possible strings of errors. The following argument bounds the number for any one string. It includes repeated and ramified reductions of the fixed polynomial.

Choose one counted frequency in the string and subtract its phase sequence from each of the others. The differences satisfy the exact recurrence and have squared length at most $4A_t$. Each has the form $\mathop{\rm Tr}(c\alpha^j)$ for $c\in K=\mathbb Q(\alpha)$, since the first $d$ phases are rational and the power-basis trace pairing is nondegenerate. Inverting the same Vandermonde on every consecutive $d$-tuple and summing the squared bounds over these windows gives $|\sigma c|\ll_{P,t} R_\sigma$. The geometric sums ending at $n-d$ and at $n-1$ differ by at most a fixed factor once $n\ge2d$.

Let $O=\mathbb Z[\alpha]$, $I=\ker(O\to\mathbb F_p,\alpha\mapsto x)$ and $O^\vee$ be the trace dual of $O$. Every such $c$ belongs to $I^\vee$ because on the power basis its trace readings reduce modulo one to those of the frequency difference. Distinct frequencies give distinct $c$. For $0\ne c\in I^\vee$ the ideal property gives $c I\subset O^\vee$, and $[O:I]=p$. Taking lattice covolumes yields

```math
            |N_{K/\mathbb Q}(c)|\ge
            \frac{\mathop{\rm covol}(O^\vee)}
                 {p\,\mathop{\rm covol}(O)} .
```

The same inequality holds for nonzero differences. After rescaling by $R_\sigma$ the points occupy a bounded real box and are separated in its maximum norm by $\gg_P(pV_n)^{-1/d}$, since a field norm is a product over the embeddings. Their number is $O_{P,t}(1+pV_n)$ by packing. Summing over the polynomially many strings proves the general exponential rate at natural width.

When $u>0$, every sequence with energy at most $A_t$ has zero recurrence errors on a middle interval of length $n-2L$, with $L=L(P,t)$ fixed. Otherwise translate a nonzero integer error arbitrarily far from both endpoints to position zero, and pass to a bilateral limit. Fatou gives a centered $v\in\ell^2(\mathbb Z)$, whose recurrence errors $P(S)v$ are integral and square summable, hence finitely supported, with a nonzero error at zero. Their Fourier transform is an integral Laurent polynomial $D$. Square integrability of $D/P$ forces $D$ to vanish at any unit-circle zero of $P$ (using the forward-shift Fourier convention). Irreducibility and monicity give $D/P\in\mathbb Z[z,z^{-1}]$. Thus $v$ takes integral values, and centering forces $v=0$, a contradiction. This is the central-window lemma for bounded phase energy. Its dynamical interpretation is the absence of nontrivial points tending to zero in both time directions. [Central-window lemma and packing estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-best-spectral-gap-of-several-dilated-power-lists.md#neutral-conjugates-exclude-bounded-critical-energy) · [Lind and Schmidt, Example 3.4](https://sites.math.washington.edu/~lind/Papers/HomoclinicPoints.pdf#page=6)

Apply the single-string estimate to this one middle interval, replacing $h$ by $hx^L$, a permutation of the frequencies. Since $V_{n-2L}\asymp_{P,t} V_n$, this gives the upper bound in (1). When $u=0$, the same conclusion $N_t\asymp_{P,t}pM^{-n}$ holds at any threshold satisfying $`A_t\|P\|_2^2<1`$, which forces every integer error to vanish already on the full word.

## A fixed finite-group test

The following statement is equivalent to Lehmer's conjecture. There is a constant $\delta>0$ such that, on a set of primes of relative density one, every $x\in\mathbb F_p^\times$ satisfying the following three-position test obeys $N_{1/2}(p,x)\le p^{1-\delta}$. The test uses all triples of distinct positions of diameter at most $p^{1/10}$ and uniform $h\in\mathbb F_p$. On every product of three circular intervals, the probability of $(hx^{j_1}/p,hx^{j_2}/p,hx^{j_3}/p)$ must be within $p^{-1/12}$ of the product of the interval lengths.

For the forward implication, passing this test implies order greater than $\lfloor p^{1/10}\rfloor$ for large $p$. Any repetition of two positions in that range gives two identical circle coordinates and fixed positive discrepancy on a product of two semicircles and a full third circle. Under Lehmer's conjecture the finite-field theorem then gives $|S_n(x)|\ge p^c$ for some $c>0$ outside a density-zero set of primes. The largest dissociated subset of the $n$ sites has size $r\gg_c n$ by the following argument using representatives. Take the lexicographically least word of each sum. Any subset of sites shattered by these words is dissociated, since the representative carrying the lexicographically larger of two colliding patterns could otherwise be decreased by replacing just that pattern. The Sauer–Shelah lemma bounds the number of representatives by $\sum_{j\le r}\binom nj$ if $r$ is the maximum dissociated size. Choose a maximum-size subset. On its sites the fair binary sum is uniform on $2^r$ endpoints, so the mean squared amplitude of that subword is $2^{-r}$ by Parseval. The remaining factors have modulus at most one. Hence $N_{1/2}(p,x)\le4p2^{-r}$ as claimed. [Finite-field counting theorem](https://arxiv.org/pdf/1810.13363#page=3) · [Binary representatives and shattering](../../solved-conjectures/research/lehmer-mahler-measure/which-graph-measures-growth-of-binary-sums-in-a-prime-cycle.md#one-return-probability-at-exactly-the-word-length)

Conversely suppose that Lehmer fails, and fix a nontorsion algebraic unit with $1<M<\min(2^{\delta/2},\vartheta)$, where $\vartheta>1$ is the plastic number. This unit satisfies no nonzero two- or three-term rational relation among distinct powers, by the uniform factor gap for such polynomials. Its completely split primes have positive relative density. In a dyad use $T=Z=\lceil(2X)^{1/10}\rceil$. For each of the $O(T^2Z\log^2(2Z))$ normalized relations $F$ on at most three sites through span $T$ and with coefficient product at most $Z$, the integer $N(F(\alpha))$ is nonzero and its log absolute value is at most $d\log(3Z)+T\log M$. Excluding its dyadic prime divisors for all $F$ costs $O_P(X^{2/5+o(1)})$ primes. At the remaining split primes the three-coordinate box estimate gives discrepancy $O(\log^3 p/Z)<p^{-1/12}$. Yet the lower count above gives $N_{1/2}(p,x)\gg_P p M^{-n} n^{-u/2}>p^{1-\delta}$ at every one of their reductions for sufficiently large $p$. This contradicts the proposed density-one bound. The fixed polynomial is chosen after $\delta$, before the prime tends to infinity. The uniform power saving in this test remains open. [Trinomial factor gap and box estimate](ordinary-subset-sums-when-every-three-power-phases-are-uniform.md#a-count-of-short-integer-relations-among-three-powers) · [Split-prime construction](https://arxiv.org/pdf/1810.13363#page=4)

## A shrinking annulus with an asymptotic constant

Write $U(h)$ for the above product. Use fixed real Minkowski coordinates, taking real and imaginary parts at one embedding from each complex pair. Let $G_n$ be the real Gram matrix of $c\mapsto(\mathop{\rm Tr}(c\alpha^j))_{0\le j<n}$, extended to this real space. Let $\omega_d$ be the volume of its Euclidean unit ball in standard coordinates. Fix $0<\kappa<1$, let $L\to0$, and suppose $n\to\infty$ and $B=p V_n L^{d/2}\to\infty$. Then

```math
 \#\{h\ne0:\ \kappa L < -\log U(h)\le L\}
 \sim (1-\kappa^{d/2})
       \frac{p\,\omega_d(2L/\pi^2)^{d/2}}
            {\mathop{\rm covol}(O^\vee)\sqrt{\det G_n}} .              \tag{2}
```

The same formula without $1-\kappa^{d/2}$ counts all nonzero frequencies with $-\log U(h)\le L$. Both counts diverge under this hypothesis. The factor $1-\kappa^{d/2}$ measures the fraction in a genuine annulus with two moving boundaries.

For small $L$, the energy estimate forces every integer recurrence error to vanish even if $u=0$. All counted frequencies are then represented by $c\in I^\vee$. In the reverse direction each $c\in I^\vee$ defines a character of $O/I$ by the trace modulo one. Two such representatives in any of the small ellipsoids below giving the same character have integral differences of their first $d$ readings, all of magnitude less than one, hence are equal. For $q_n(c)=c^T G_n c=O(L)$ the individual readings are $O(\sqrt L)$, and Taylor's formula gives
```math
     -\log U(h)=\tfrac12\pi^2 q_n(c)+O(q_n(c)^2).
```

Consequently the counting region lies between the Gram ellipsoids of squared radii $(2L/\pi^2)(1\pm O(L))$, with an inner and outer relative error bounded by $C L$. Cauchy–Schwarz on the trace and the summed inverse Vandermonde estimate give $q_n(c)\asymp_P\sum_\sigma |\sigma c|^2/R_\sigma^2$, so $\sqrt{\det G_n}\asymp_P V_n^{-1}$.

The lattice $G_n^{1/2} I^\vee/\sqrt L$ has covolume $`\sqrt{\det G_n}\,\mathop{\rm covol}(O^\vee)/(p L^{d/2})\asymp_P B^{-1}`$. Its shortest vector has length $\gg_P B^{-1/d}$ by the field norm bound. Minkowski's second theorem thus bounds its largest successive minimum by $O_P(B^{-1/d})$. A parallelepiped of $d$ independent vectors of those lengths gives a covering of radius $O_P(B^{-1/d})$, including for the full lattice which contains that sublattice. Tiling by the full lattice's Voronoi cells therefore counts points of a fixed-radius ball with relative error $O_P(B^{-1/d})$. Applying this to both Taylor bounds yields the claimed cumulative asymptotic. Subtract the estimate at $\kappa L$ to obtain (2). [Minkowski's second theorem](https://mathweb.ucsd.edu/~jverstra/minkowski.pdf#page=3)

For example at natural width for the degree-six Salem unit in the paired example, $L=1/n$ satisfies the divergence hypothesis for both reductions. In each case the shell $L/2<-\log U\le L$ contains asymptotically $7/8$ of the nonzero frequencies with loss at most $L$. Their absolute numbers have different exponential rates as in (1). For a general fixed unit the shell fraction identifies the degree; the size involves $M$ and the neutral embeddings. A degree-independent upper bound which would force $M$ away from one is still missing.

For this paired example the relative count has an explicit leading constant. Write $b=\lambda$ or $\lambda^2$, and take $L=1/n$ or any common $L\to0$ for which the divergence hypothesis holds at both marks. In the trace coordinates use $a$ for the contracting real coefficient, $b^{n-1}$ times the expanding coefficient for the other real coordinate, and $\sqrt n$ times each real and imaginary neutral coordinate. The Gram matrix in these rescaled coordinates tends to a diagonal matrix with two entries $(1-b^{-2})^{-1}$ and four entries $2$. This follows by summing the geometric series at the two real places; the two real columns have inner product $n b^{1-n}$. The neutral squared sines and cosines average to $1/2$, distinct neutral cross terms average to zero, and inner products of normalized neutral columns with either real column are $O_b(n^{-1/2})$. The trace factor $2$ at each complex pair accounts for the diagonal entries $2$. Consequently
```math
   \sqrt{\det G_n(b)}\sim \frac{4b^{n-1}n^2}{1-b^{-2}} .
```

Both marks use the same order: the sextic equation gives $\lambda=\lambda^4-\lambda^2-1+\lambda^{-2}\in\mathbb Z[\lambda^2]$ since $\lambda^2$ is a unit. Hence the two trace-dual covolumes coincide; in particular there are four distinct neutral conjugates also for $\lambda^2$. With $`A_L(y)=\#\{h\ne0:L/2<-\log U_y(h)\le L\}`$ it follows that
```math
                 \frac{A_L(x)}{A_L(x^2)}
                   \sim \frac{\lambda^{n-1}}{1+\lambda^{-2}} .
```

This is a comparison of two counts in the same shrinking annulus at the same prime. It holds on every sequence of reducing primes growing to infinity, including the positive-density sequence on which both multipliers pass the simultaneous three-position test.

The normalized ratio of the Gram determinants’ square roots, after dividing by $\lambda^{n-1}$, is $0.64889415$, $0.66087715$ and $0.66235591$ at widths $128$, $1024$ and $8192$. The limiting constant is $0.66256720$. These checks form the Gram matrices in integral power bases and compute their determinants exactly. [Verifier](verify_log_fourier_covariance.py)
