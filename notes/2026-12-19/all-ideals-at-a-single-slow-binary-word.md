# All ideals at a single slow binary word

The size of a reduction can be obtained with one finite minimization over divisors of the common polynomial. At a minimizing word and a prime of order at least the word length the formula simplifies to the smaller of two log counts. No comparison with later minima is needed. The key is to count distinct readings in the actual order, allowing many auxiliary remainders to stand for the same reading.

## Statement

Let $\alpha$ be any nontorsion algebraic unit and $O=\mathbb Z[\alpha]$. Let $A$ be the set of sums of subsets of $1,\alpha,\ldots,\alpha^{n-1}$. Use

~~~math
 S=\ln|A|,\quad s=S/n,\quad V=\ln(1/s),\quad
 E=\frac{\ln(2+V)}{1+V},\quad
 Q=2S-\ln|A+\alpha^n A|.
~~~

Take $s$ sufficiently small. For any ideal $\mathfrak a$ of $O$ write $L=\ln|O/\mathfrak a|$ with infinity allowed, and $\pi$ for reduction.

Use the [full gcd](common-signed-returns-after-splitting-every-group-of-sites.md#notation-and-the-two-widths) $F$ for the word at $\alpha$, defined at threshold $\ln\sqrt 2$. For every monic divisor $G$ of $F$ let $S_G$ be the log number of binary remainders of width $n$ modulo $G$ in $\mathbb Z[T]$. Put

~~~math
          W=\min_{G\mid F}\left\{S_G+
                      \ln|\,\pi(G(\alpha))\,(O/\mathfrak a)\,|\right\}.
~~~

The second term is the log cardinality of an ideal in the quotient, with infinity allowed. The choices $G=1$ and $G$ the minimal polynomial of $\alpha$ give $W\le\min(L,S)$.

**Theorem 1.** Uniformly in all these data,

~~~math
 \boxed{\begin{aligned}
       W-O(EQ)\le\ln|\pi A|&\le W,
       \\ S-W\le\ln\max_y|A\cap\pi^{-1}(y)|
                     &\le S-W+O(EQ).
 \end{aligned}}                                                        \tag{1}
~~~

The fiber upper bound holds on every mask. More generally for all positive integers $m$ one has

~~~math
      \ln\max_y|mA\cap\pi^{-1}(y)|
             \le S-W+O\left(Q\frac{\ln(2+V)+\ln m}{1+V}\right).        \tag{2}
~~~

Here $mA$ uses digits $0,\ldots,m$. All constants are absolute. The error is relative to the log loss on doubling, which can be much smaller than $S$.

**Corollary.** Suppose $\alpha$ minimizes $S$ among nontorsion algebraic units. Then $W=\min(S,L)$ whenever every residue field of $O/\mathfrak a$ has the image of $\alpha$ of multiplicative order at least $n$. In particular at **every** prime $p$ and every root $x$ of the minimal polynomial of order at least $n$,

~~~math
           \ln Y_n(x)=\min(S,\ln p)+O(EQ).
~~~

Here $Y_n(x)$ counts the ordinary subset sums. This includes primes with $\ln p$ close to $S$, even at a sharp decrease. For arbitrary $\alpha$, in a prime field the formula uses $\min(\ln p,\min_{G(x)=0} S_G)$, with the inner minimum over monic divisors of $F$. In that minimum one can take just irreducible factors since passing to a divisor cannot increase the count.

## Two lattice costs in one metric

Use the [full gcd](common-signed-returns-after-splitting-every-group-of-sites.md#notation-and-the-two-widths) at threshold $\ln\sqrt2$ for the relation lattice of this word. Denote it by $F$, of degree $f$, log measure $H$, and put $X=S-nH$. We retain all factors, including cyclotomic ones. By the degree and two-block bounds (3) there,

~~~math
      F(\alpha)=0,\quad F\text{ monic},\quad |F(0)|=1,\quad
      f\ll X/V,\qquad E_F(n)\ll X,\qquad 0\lt X\ll Q.                     \tag{3}
~~~

Here $E_F(l)$ is the log covolume of $l$ coefficient shifts minus $lH$. Use the remainder basis for $R=\mathbb Z[T]/(F)$ and let $U$ denote multiplication by $T$. Set

~~~math
    \rho:R\to O,\qquad T\mapsto\alpha,\qquad
              I=\ker \rho,\qquad J=\rho^{-1}(\mathfrak a).
~~~

At widths $n\le w\le n+f$, equip $R$ with the [Lewis metric](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) for the entire width. Thus with $v_i$ the power basis coordinates of $T^i$, use the positive weights and matrices

~~~math
 B_w=\sum_{i=0}^{w-1}v_i v_i^{\mathsf T}/\omega_i,\qquad
 \omega_i^2=v_i^{\mathsf T} B_w^{-1}v_i,\qquad
 \|z\|_w^2=z^{\mathsf T}B_w^{-1}z,\qquad
 D_w=\tfrac12\ln\det B_w .
~~~

The weights are at most one and sum to $f$. Coefficients bounded by $m$ in absolute value give norm at most $m\sqrt f$. The identity and $U$ both contract from each width to the next. These facts use only that $T$ is a unit and the columns span.

Use covolumes $\det_w$ in this metric and for any sublattice $B$ set

~~~math
                  F_w(B)=\max_{K\subseteq B}(-\ln\det_w K).
~~~

Here the zero lattice contributes zero. In particular $F_w(R)=D_w$ since the first $f$ columns give a unimodular basis with lengths at most one. We need

~~~math
       D_n-F_n(I)\le S+O(EX),\qquad
       0\le D_{n+f}-D_n\ll EX .                                         \tag{4}
~~~

### Volume after identifying native readings

Use the centered remainder zonotope $\mathcal Z_w=\sum_{i<w}[-1/2,1/2]v_i$ with volume in the integral power basis. From the Lewis construction,

~~~math
                  D_w\le\ln\mathop{\mathrm{vol}}\mathcal Z_w
                                         \le D_w+O(f).                 \tag{5}
~~~

The first inequality is the weighted minor argument preceding (7) of the Lewis metric proof. The second follows since after applying $B_w^{-1/2}$ the zonotope lies in a ball of radius $\sqrt f$, whose volume is $\exp(O(f))$.

In the coordinates of $R$, the [projected volume formula after (12)](common-signed-returns-after-splitting-every-group-of-sites.md#shared-returns-at-a-cut) says

~~~math
           S=\ln\mathop{\mathrm{vol}}(\mathcal Z_n\bmod I)+O(EX).
~~~

Indeed the remainder map on the orthogonal complement of the fitting shifts has log Jacobian equal to the log covolume of those shifts, by the unimodular basis formed with the first $f$ coordinate vectors. It carries the projected relations onto $I$. The multiplicity within $\mathcal Z_n$ in any coset of $I$ is at most $\exp(F_n(I)+O(f))$. Subtract a fixed point in the coset, obtaining lattice points of norm at most $\sqrt f$, and apply the [Gaussian bound (4)](guessing-the-block-readings-from-their-total.md#a-gaussian-bound-controlled-by-a-single-threshold) at threshold zero and a sufficiently small fixed Gaussian width. Integration and (5) prove the first part of (4).

For the second, the log covolume of the fitting shifts increases by $O(f)$ from $n$ to $n+f$. Indeed the increments are nonincreasing by Gram–Schmidt, and the log covolume at $n$ is at most $nH+E_F(n)=O(S)$ with $f=o(n)$. By the [ordinary projected volume bound (23)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width), the remaining increase in log volume is at most

~~~math
        O\big(f(1+H+\ln(1+E_F(n)/f))\big)=O(EX).
~~~

Here the radial sum increases by at most $(f/2)\ln(1+f/n)$, and $y\ln(1+X/y)$ is increasing. Apply (5). The lower bound follows from contraction. In particular for any sublattice the change in minus its log covolume between these widths is between zero and $D_{n+f}-D_n$, by the singular values of the identity between the metrics.

## The contribution of an invariant subspace

For $B=J$ take a maximizing lattice $K_w$ of greatest rank at each width. The [two-contraction argument](lifting-masks-at-the-actual-log-support.md#growth-of-the-ranks) gives

~~~math
                K_w+UK_w\subseteq K_{w+1}.
~~~

For clarity, every orthogonal quotient of $K_w$ by a primitive sublattice has determinant at most one by maximality. Every nonzero sublattice of the projection of $J$ off the span of $K_{w+1}$ has determinant strictly greater than one by adjoining its lifts, using the rank rule in case of equality. The projected images under either contraction must therefore vanish, and the maximizing lattice is primitive in $J$.

There is some $w$ through $n+f$ at which the maximizing span is invariant under $U$. Otherwise the rank would have to increase at every step without reaching $f$. This includes zero as an invariant span. Such a rational span is an ideal over $\mathbb Q$ and equals the kernel of reduction modulo some monic $G\mid F$, integral by Gauss's lemma. Let $`K^*`$ be its intersection with $R$. As an ideal it is $GR$, by monic division. Primitivity gives $`K_w=K^*\cap J`$, so

~~~math
        \ln[K^*:K_w]=\ln|\pi(G(\alpha))\,(O/\mathfrak a)|.
~~~

In particular this term is finite for this $G$. Keeping the index here is important even when the ideal of $O$ is principal.

Let $\sigma$ be the matrix of the remainder map from $F$ to $G$, in power coordinates. It maps the full integral lattice onto the lattice of remainders modulo $G$. Taking the ratio of the ambient covolume to that of this image in the quotient metric gives

~~~math
       -\ln\det_w K^*=D_w-\tfrac12\ln\det(\sigma B_w\sigma^{\mathsf T}).
~~~

For $G=1$ the last determinant is one by convention. Write $a=\deg G$. The width-$`n`$ binary remainders modulo $G$ lie in the image of the ball of radius $\sqrt f$ in the Lewis metric. Add a disjoint unit cell to each such remainder. These cells fit inside the image of the ball of radius $2\sqrt f$ because the first $a$ columns give the power basis and coefficients in $[0,1]$ have lifts of norm at most $\sqrt f$. The ordinary volume of this image is at most $\exp(O(f))\sqrt{\det(\sigma B_w\sigma^{\mathsf T})}$ since an $a$-ball of radius $2\sqrt f$ has volume at most $\exp(O(f))$. It follows that

~~~math
 \begin{aligned}
        F_n(J)&\le F_w(J)=-\ln\det_w K^*-\ln[K^*:K_w]
              \\ &\le D_w-S_G-\ln|\pi(G(\alpha))\,(O/\mathfrak a)|+O(f)
                \le D_n-W+O(EX).
 \end{aligned}                                                         \tag{6}
~~~

Combining with (4) yields $F_n(J)-F_n(I)\le S-W+O(EX)$.

## Passing from remainders to distinct readings

Let $`\Theta(B)=\sum_{z\in B}\exp(-\|z\|_n^2/(2a_0^2))`$ for a sufficiently small fixed $a_0>0$. The same Gaussian bound as above and Poisson summation give

~~~math
       F_n(B)-O(f)\le\ln\Theta(B)\le F_n(B)+O(f).
~~~

For the lower bound retain just a maximizing sublattice and use the zero dual frequency there.

For any nonempty fiber in (2), choose one remainder per distinct native reading and subtract the same fixed representative from each. They give vectors of $J$ with norm at most $m\sqrt f$ and distinct classes modulo $I$. Divide the ball of this radius in dimension $f$ into at most $(1+2m)^f$ pieces of diameter at most $2\sqrt f$ by a maximal $\sqrt f$-separated net and volume comparison. Subtract a fixed vector in each nonempty piece. For each resulting vector $z$, the Gaussian mass of $z+I$ is at least $e^{-O(f)}\Theta(I)$ by pairing opposite vectors of $I$. Within a piece the cosets are disjoint and lie in $J$. Thus the log fiber size is at most

~~~math
       F_n(J)-F_n(I)+O(f\ln(2m))\le S-W+O(EX+f\ln(2m)).
~~~

This proves (2) by (3). Dividing $|A|$ by the largest fiber gives the image lower bound of (1). For each $G$, words with the same remainder modulo $G$ map into a single coset of $`\pi(G(\alpha))\,(O/\mathfrak a)`$. Counting these cosets gives the upper bound $W$, and averaging proves the other fiber inequality.

## Which factors can reduce the answer

At an ordinary minimum, if $G$ has a nontorsion root, then $S_G\ge S$ by evaluating there. Otherwise it is cyclotomic, allowing products and multiplicities. If $\pi(G(\alpha))$ is a unit, its ideal gives the entire quotient. If it is a nonunit, it vanishes in some residue field. There a factor $\Phi_v$ vanishes and hence the image of $\alpha$ has order dividing $v$. Under the order hypothesis this forces $v\ge n$.

The first $n$ powers of a primitive $v$-th root are then distinct. This is impossible here. Indeed the fitting shifts of $F$ annihilate their column, so by the [full cycle bound (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) their log covolume is greater than $(n-f)(\ln2)/3$. Yet the log covolume is $(n-f)H+E_F(n-f)=O(S)$ by (3) and monotonicity of the shift excess, contradicting small $s$.

These alternatives prove the corollary, with the zero ideal of $O$ handled directly by injectivity. The prime field simplification follows since a nonzero scalar generates the whole field as an ideal.

One can also apply the formula to a product of finite quotients, taking the image of the joint reduction for $O/\mathfrak a$. For instance for a simultaneous list of pairwise comaximal prime ideals with the stated order property, $L$ is the sum of the individual log sizes by the Chinese remainder theorem. All the counts are for one and the same binary word.
