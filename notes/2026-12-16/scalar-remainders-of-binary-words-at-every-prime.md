# Scalar remainders of binary words at every prime

At a prime where a given integer polynomial has no linear factor, the powers of a residue root can still specify a sequence of weights in the additive group $C_p$. The resulting test gives the following quantifier change. Exponential growth for every eligible recurrence at an **unbounded sequence of primes** suffices for a uniform positive binary growth rate over the nontorsion algebraic units. Conversely, a positive rate gives the recurrence bound at **every sufficiently large prime**.

Put $n=\lceil\log_2 p\rceil$ and choose any integer function $1\le D(p)\le n$ tending to infinity, however slowly. For each monic irreducible $Q\in\mathbb F_p[T]$ through degree $D(p)$, let $x=T\bmod Q$ and require that $x$ be nonzero and have multiplicative order at least $n$. For $t\in\mathbb F_p$ and $1\le m\le n$ set

~~~math
 v_j(Q,t)=(T^j\bmod Q)(t),\qquad
 Y_m(Q,t)=
 \left|\left\{\sum_{j=0}^{m-1}e_jv_j(Q,t):e_j\in\{0,1\}\right\}\right|.
~~~

Here the remainder is the representative of degree less than $\deg Q$. For $Q=T-x_0$ these are the ordinary powers of $x_0$, independently of $t$. In higher degree the weights follow the linear recurrence with characteristic polynomial $Q$ and initial values $1,t,\ldots,t^{\deg Q-1}$. All output sums are residues modulo $p$.

Let $S_m(y)$ denote the ordinary binary sums of the first $m$ powers of an element in its own field. Over the nontorsion algebraic units define

~~~math
 h_\alpha=\lim_{m\to\infty}\frac{\ln|S_m(\alpha)|}{m},\qquad
 h_*=\inf_\alpha h_\alpha .
~~~

Then $`h_*>0`$ if and only if there are $`c>0`$ and arbitrarily large primes at which **every** eligible $`Q`$ has $`\max_t Y_n(Q,t)\ge e^{cn}`$. Under $`h_*>0`$ the same statement holds at all sufficiently large primes, and for each $Q$ a proportion $1-o(1)$ of the readouts work, uniformly in $Q$. Both assertions hold with the maximum restricted to a common, deterministically selectable list of at most $3(D(p)+1)$ residues per prime. The proportion assertion concerns the full set of $p$ readouts.

There is also an unconditional limit. For any integers $m=m(p)\to\infty$ with $m=o(\ln p)$,

~~~math
 \lim_{p\to\infty}\ \min_{Q\ \mathrm{eligible}}
       \frac1m\ln\max_{t\in\mathbb F_p}Y_m(Q,t)=h_* .                 \tag{1}
~~~

The limit runs through **all** primes. A list of the same size works at the prescribed width $m$. At all sufficiently large widths $m$, every prime $p>m^{m-1}$ with $D(p)\ge\lceil m/4\rceil$ even gives the exact native minimum at that width, as proved below. Positivity of the limit is open. The corresponding minimum over only linear factors was known to recover $h_*$ as a limit inferior. The order threshold above stays at $n$ even in (1). [Linear-factor limit inferior](../../research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#comparing-the-finite-minima-directly) · [Native growth and Mahler measure](../../research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md#what-the-minimum-would-have-to-satisfy)

## A comparison in all residual degrees

Write $b_m=\min_\alpha |S_m(\alpha)|$ over the same units. Subadditivity gives $`\ln b_m/m\to h_*`$, and the degree-ten benchmark gives $`h_*\le\ln(1.1763)<1/5`$. There is an absolute constant $K$ such that, with $E(w)=K(1+w)e^{-2w}$, at every eligible $Q$ of degree $d\le m$,

~~~math
 \frac{\ln |S_m(x)|}{m}\ \ge
   \min\!\left(\frac{\ln b_m}{m},\frac15\right)
               -E\!\left(\frac{d\ln p}{3m+1}\right).                 \tag{2}
~~~

For $d>m$ the first $m$ powers are linearly independent over $\mathbb F_p$, so $|S_m(x)|=2^m$. Only (2) with $w=d\ln p/(3m+1)\ge1$ is needed below. For smaller $w$, enlarge $K$ to make (2) immediate. [Native minima](../../research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md) · [Degree-ten benchmark](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

Here are the details of the change in residual degree in the lattice comparison. At width $s\ge m\ge d$, the lattice $L_s$ of integral polynomials of degree below $s$ vanishing at $x$ modulo $p$ has determinant $p^d$. The powers $1,\ldots,x^{d-1}$ form a basis of its image. Let $V_s$ be the rational span of the part of the lattice filtration of slopes at most $w$, and $k_s=s-\dim V_s$. Padding at either end sends $V_s$ into $V_{s+1}$. Every positive-rank sublattice of the projection of $L_s$ perpendicular to $V_s$ has determinant strictly greater than $`e^{w\,\mathrm{rank}}`$. These are the filtration and padding inequalities of the integral-lattice proof. For $s\le3m$ the total log determinant $d\ln p$ exceeds $sw$, so $k_s>0$. [Filtration, padding, and the polynomial equality case](../../research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#following-the-congruence-lattice-as-the-word-grows)

If $V_m=0$, all binary words have different projections. Otherwise $k_s$ is nonincreasing for $s\ge m$ since $\dim(V_s+TV_s)\ge\dim V_s+1$, and $1\le k_s\le m-1$ through width $3m$. There is an equality $k_{s+1}=k_s$ at some $2m\le s<3m$. At this width the polynomial equality case gives $V_s=P\mathbb Q[T]_{<s-k_s}$ for a primitive integral $P$ of degree at most $k_s$. Crucially $s-k_s\ge d$. If $P(x)\ne0$, the values of $P,TP,\ldots,T^{d-1}P$ span the full residue field additively over $\mathbb F_p$. Then $L_s\cap V_s$ has index $p^d$ in $V_s\cap\mathbb Z^s$ and determinant at least $p^d$. The perpendicular projection has positive rank and determinant greater than one, contradicting $\det L_s=p^d$. Hence $P(x)=0$. This argument uses the residue field itself and applies to every irreducible $Q$ in the stated degree range. [Evaluation at a root in an extension field](../../research/lehmer-mahler-measure/testing-lehmer-on-the-nonsplit-norm-one-tori.md#lifting-a-small-support-in-any-finite-field)

Use the original width $m$ if $V_m=0$ and the plateau width $s$ otherwise. In each fiber of evaluation at $x$, the projections of the padded binary words lie in a ball of radius $\sqrt m/2$ on a translate of the projected kernel lattice. Its rank is at most $m$. The Gaussian estimate bounds the number of projected points by $\exp(mE(w))$. Indeed at Gaussian parameter $a^2=e^{2w}/(4e(1+w))$ their count is at most

~~~math
  \exp\!\left(\frac{\pi m}{4a^2}\right)
      \left(1-\exp\!\left[-\frac{e^{2w}}{2e a^2}\right]\right)^{-m}.
~~~

This uses the Gaussian mass bound for lattices whose nonzero sublattices have determinant at least one, after scaling the projection by $e^{-w}$. [Translated Gaussian bound](../../research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#how-many-algebraic-values-can-share-a-modular-sum) · [Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19)

If all the words project differently, this already gives $|S_m(x)|\ge2^m e^{-mE(w)}$. Otherwise a nonzero signed difference in $V_s$ is divisible over $\mathbb Q$ by $P$. After stripping its initial monomial, the difference has leading and constant coefficients $\pm1$. By Gauss's lemma, every nonmonomial irreducible factor of $P$ can be normalized to a monic integral unit polynomial. Since $P(x)=0$ and $x\ne0$, one such factor vanishes at $x$ in the residue field. Let $\alpha$ be one of its complex roots. Equal projections give equal values at $\alpha$, so $|S_m(\alpha)|\le e^{mE(w)}|S_m(x)|$. If $\alpha$ is a root of unity of order $r$, the factor divides $T^r-1$ integrally. Thus $x^r=1$, and $r\ge\mathop{\mathrm{ord}}(x)\ge n\ge m$, including in ramified characteristic. The first $m$ powers of $\alpha$ are distinct roots of unity. Their binary sums have Shannon entropy at least $m/5$ and hence at least $e^{m/5}$ distinct values. Every other $\alpha$ contributes at least $b_m$. This proves (2). [Entropy of distinct roots of unity](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md)

## Scalar evaluation and a common list of readouts

For any $Q$ and width $m\le n$, retain one remainder polynomial for each of

~~~math
             L_Q=\min\big(|S_m(x)|,\lfloor p^{1/4}\rfloor\big)
~~~

distinct vector values. For definiteness use the first $L_Q$ in lexicographic coefficient order with residues represented by $0,\ldots,p-1$. All have degree below $m$. Each nonzero difference vanishes at fewer than $m$ scalar readouts. Therefore at all but at most $m\binom{L_Q}{2}$ readouts the retained values remain pairwise distinct, which gives $Y_m(Q,t)\ge L_Q$. Uniformly in $Q$ the exceptional fraction is at most $n/(2\sqrt p)\le p^{-1/3}$ for large $p$. This argument avoids taking a $`d`$th root of the vector support size.

There are at most $\sum_{d=1}^{D(p)}p^d\le2p^{D(p)}$ candidate moduli. With $3(D(p)+1)$ independent readouts the union bound for missing even one candidate is at most $2/p$. A deterministic common list follows by choosing at each step the least residue that separates the retained values of the largest number of still-uncovered candidates. Averaging shows this leaves at most $p^{-1/3}$ of the preceding candidates at each step. The construction uses only finite-field arithmetic and $p,m,D(p)$, independently of $h_*$. It establishes the size of the list without an efficiency claim.

Suppose $`h_*>0`$. Choose a fixed $`\theta>0`$ small enough that $`E(\ln 2/(4\theta))<\tfrac12\min(h_*,1/5)`$ and $\ln 2/(4\theta)\ge1$. Apply (2) at $m=\lfloor\theta n\rfloor$. For large $p$ the actual cutoff $d\ln p/(3m+1)$ exceeds $\ln 2/(4\theta)$. At every eligible $Q$ this gives $|S_n(x)|\ge|S_m(x)|\ge e^{c_1n}$ for a fixed $c_1>0$. Applying the scalar estimate at the full width $n$ and decreasing $c_1$ if necessary proves the forward assertion.

For the converse it suffices to consider any fixed nontorsion unit $\alpha$ with $H=\ln M(\alpha)<\ln 2$. Let $P$ be its minimal polynomial of degree $d_0$, and take any monic irreducible factor $Q$ of $P\bmod p$. Its degree is eventually at most $D(p)$ and $x$ is nonzero. If $r=\mathop{\mathrm{ord}}(x)$, the algebraic norm $N_{\mathbb Q(\alpha)/\mathbb Q}(\alpha^r-1)$ is a nonzero integer divisible by $p$, since the reductions of $P$ and $T^r-1$ share $Q$. Taking absolute values over the embeddings gives

~~~math
             \ln p\le d_0\ln2+rH .
~~~

Thus $r\ge n$ at every sufficiently large prime. All binary equalities at $\alpha$ survive in the residue field and under every scalar readout. Consequently $Y_n(Q,t)\le|S_n(\alpha)|$ for every $t$ and every prime. If $h_*=0$ one can take $H$ arbitrarily small, and the native packing bound gives $h_\alpha\le H$. This contradicts the proposed exponential estimate on any unbounded prime sequence. In particular, using the extra recurrence moduli removes the need for a splitting-density hypothesis. Pure radicals of one power-stable unit still require a degree-one root of its original field on the density-one set in the ordinary-power test. [Native packing and splitting obstruction for radicals](../2026-12-09/which-primes-can-detect-powers-and-radicals-of-one-small-unit.md#one-splitting-condition-for-the-entire-family)

For (1), $w\to\infty$ uniformly when $d\le m=o(\ln p)$ and $2^m=p^{o(1)}$. The scalar estimate now retains the whole vector support. Formula (2), the independent case $d>m$ and the native benchmark give the lower limit $`h_*`$. For the upper limit choose a fixed $`\alpha`$ with $`h_\alpha`$ arbitrarily close to $`h_*`$ and less than $1/5$. Such units have $H<\ln2$. Indeed the native atom bound gives $h_\alpha\ge I(H)=v\mathop{\mathrm{arctanh}}v-H$ with $v=\sqrt{1-e^{-2H}}$, where $I$ is increasing. At $H=\ln 2$, using $\mathop{\mathrm{arctanh}}v\ge v+v^3/3$ gives $I(\ln2)\ge15/16-\ln2>1/5$. The norm estimate just proved makes a factor of $P\bmod p$ eligible at every large prime, and the native support bounds every scalar evaluation there. This proves the upper limit for the full set and for the selected list. [Native binary maximum-atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## Exact recovery of the finite minimum

For all sufficiently large $m$, suppose $p>m^{m-1}$ and $D(p)\ge\lceil m/4\rceil$. Then

~~~math
              \min_{Q\ \mathrm{eligible}}\ \max_{t}Y_m(Q,t)=b_m .         \tag{3}
~~~

The same common list of readouts at width $m$ works. Indeed $2^m<p^{1/4}$ for all sufficiently large $m$ in this range. Therefore it suffices to prove (3) with the vector cardinality $|S_m(x)|$ in place of the scalar maximum.

Here is the exact transfer at an arbitrary residual factor. When there is a collision, collect all nonzero signed differences of equal words at $x$, strip their initial powers of $T$ and normalize their leading signs. Call their largest degree $\ell\le m-1$ and their monic integral gcd $G$ of degree $g$. Form a coefficient matrix with $2\ell$ columns from all the monomial shifts of these polynomials of degree below $2\ell$. Its rank over $\mathbb Q$ is $2\ell-g$. Indeed, reduction modulo one monic member of degree $\ell$ gives the ideal generated by $G$ in dimension $\ell$, of dimension $\ell-g$, using multipliers of degree below $\ell$. Shifts of the monic member supply the whole $\ell$-dimensional kernel. Each row has norm at most $\sqrt m$. Thus a nonzero maximal minor has absolute value at most $m^\ell<p$, and the rank is preserved in characteristic $p$.

Every reduced row is divisible by $G\bmod p$ and by $Q$. If $G(x)\ne0$, these polynomials are coprime and the row space has dimension at most $\max(0,2\ell-g-\deg Q)<2\ell-g$. Hence a monic integral irreducible factor of $G$ vanishes at $x$. At a complex root $\beta$ of this factor the whole word partition is exactly the partition at $x$. Every collected difference is divisible by the factor over $\mathbb Q$, and divisibility over $\mathbb Q$ gives a modular equality by Gauss's lemma and reduction. The factor defines a unit by the endpoint coefficients of any normalized difference. If the unit is torsion, its order is at least $n$ and its native support is at least $e^{m/5}$. Since $\ln b_m/m\to h_*<1/5$, this exceeds $b_m$ for all large $m$. A nontorsion factor gives the lower bound $b_m$ by definition. The collision-free case gives $2^m$. [Rank and minor argument for a linear factor](../../research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md#transferring-all-equalities-at-one-multiplier)

For the upper bound take a minimizing unit $\alpha_m$ with $|S_m(\alpha_m)|=b_m$. Since $h_*\le\ln(1.1763)<(\ln2)/4$, for all sufficiently large $m$ we have $b_m<2^{m/4}$. The first $\min(m,\deg\alpha_m)$ powers are rationally independent, so $\deg\alpha_m<m/4$. Also $I(\ln M(\alpha_m))\le h_{\alpha_m}\le(\ln b_m)/m<1/5$. By continuity and strict monotonicity of $I$ and $I(\ln2)>1/5$, there is a fixed $\eta>0$ such that $\ln M(\alpha_m)\le\ln2-\eta$. Choose any irreducible factor of its minimal polynomial modulo $p$. Its degree satisfies the cutoff, and the norm inequality gives its root order

~~~math
              r\ge\frac{\ln p-(m/4)\ln2}{\ln2-\eta}
                   \ge \lceil\log_2p\rceil
~~~

for every sufficiently large $m$, uniformly for $p>m^{m-1}$. Thus the factor is eligible. Reduction gives $|S_m(x)|\le b_m$, proving (3). No primes need be removed for splitting, ramification, or collisions.

## Why fixed small integer readouts can lose the entire exponent

Take any sufficiently large prime $p\equiv5\bmod8$, choose a power of two $d$ with $\sqrt n/2<d\le\sqrt n$, and put $Q=T^d-2$. This is irreducible over $\mathbb F_p$. Indeed $2$ is a quadratic nonresidue and $v_2(p-1)=2$, so $`v_2(\mathop{\mathrm{ord}}_p2)=2`$. Any root $`x`$ of $`Q`$ has $`v_2(\mathop{\mathrm{ord}}(x))=2+\log_2d`$. If $`x`$ lies in $`\mathbb F_{p^k}`$ then $v_2(p^k-1)=2+v_2(k)$, by factoring the difference of powers and using $p\equiv1\bmod4$. Thus $d\mid k$, and the degree of $x$ is at once at least and at most $d$. Also $p\mid 2^{\mathop{\mathrm{ord}}_p2}-1$ implies $\mathop{\mathrm{ord}}(x)\ge\mathop{\mathrm{ord}}_p2\ge n$.

The $d$ coordinates in the power basis are independent. Each one encodes an ordinary binary integer with at most $\lceil n/d\rceil$ bits, and all these integers are smaller than $p$. Therefore $|S_n(x)|=2^n$. Any individual coefficient readout takes at most $2^{\lceil n/d\rceil}$ values. For an integer readout with $|t|\le B$ and $B\ge2$, the weights are

~~~math
             v_{ad+r}(Q,t)=2^a t^r\bmod p,\qquad 0\le r\lt d .
~~~

Before reduction, each weighted sum has absolute value at most $`n\,2^{\lceil n/d\rceil} B^d`$. Thus even the largest support across all integer readouts $|t|\le B$ has log size $O(\ln n+n/d+d\ln B)$. At every fixed $B$ this is $O_B(\sqrt n)$ along an infinite sequence of primes, while the vector log size equals $n\ln2$. This exhibits the loss for fixed bounded integer readouts (take $D(p)=n$). The common list above can use residues of growing size.
