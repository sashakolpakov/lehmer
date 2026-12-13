# How long a fractional linear dilation can keep an eigenvalue near one

Keep the selected prime $p$, multiplier $x$, native unit $\alpha$, width $N$ and degree $d\le\ln n$ from the explicit block matching. Write $X=\ln p$, $H=\ln M(\alpha)\le(25/44)\ln2$, and use the same matching eigenvalues $\lambda(h)$. Take
```math
        y=\frac{2+x}{1+2x}\in\mathbb F_p^\times,\qquad
        \theta=\frac{2+\alpha}{1+2\alpha}\in K^\times .
```
Both residues in the fraction are nonzero for large $n$ by their absolute norms $\le 3^d e^H<p$. Define $`B=\{h:1-\lambda(h)\le e^{-2\sqrt n}\}`$, the outer cutoff of the first band, and let $B_L$ consist of $h$ for which $y^i h\in B$ for **all** $0\le i\le L$. Put $`J_\theta=d\,h_{\rm Weil}(\theta)`$ with the absolute logarithmic height. Uniformly for all nonnegative integers $L$,
```math
   \ln |B_L|=[X-(N-1)H-d\sqrt n-LJ_\theta]_+ +O((\ln n)^3).            \tag{1}
```
In fact $`B_L=\{0\}`$ as soon as the expression inside the positive part falls below $-C(\ln n)^3$. For growing degree,
```math
                     J_\theta=(\ln2+o(1))d .                            \tag{2}
```
In particular at $L=\lfloor n/(4d)\rfloor$ the **relative** fraction of outer modes surviving the whole orbit is $\exp[-(\ln2/4+o(1))n]$. The choice of $L$ leaves linear slack in (1) under the stated upper bound on $H$. This gives an absolute exponential saving for modes satisfying the additional trajectory constraints. Those constraints discard an exponentially large factor even along a hypothetical sequence with $H\to0$, so that saving does not transfer to the whole first annulus. [Single-band count](reading-the-degree-and-mahler-measure-from-two-explicit-matching-gaps.md#two-actual-annuli-of-one-graph-suffice)

## The recurrence between two consecutive frequencies

Multiply all frequency indices by the fixed nonzero scalar $1-x^k$ to use the retained power readings, where $k=\lceil\ln n\rceil$. In the notation of the single-band overlap argument, the unique small lift $z_i\in\Lambda=I^\vee$ of $y^i h$ satisfies $`\|Sz_i\|\le e^{C(d^2+dk)}r`$ for $r=e^{-\sqrt n}/\pi$ and $S_\sigma=\max(1,|\sigma\alpha|^{N-1})$. At every pair of successive lifts
```math
                 (1+2\alpha)z_{i+1}=(2+\alpha)z_i .
```
Indeed their difference belongs to $O^\vee$, since its finite character is zero. Its first $d$ power readings are integral and have size $o(1)$, by the scaled bounds and $|\sigma\alpha|\le2$. Those readings determine the element. Consequently every run comes from an actual sequence $z_i=\theta^i z_0$. Conversely an initial lift for which all these points lie in $\Lambda$ and in a sufficiently small common observation box gives that finite run. Here the action agrees with the residue $y$ since the scalar $1+2x$ is invertible. [Lifts, mesh, and embedding norms](which-scalars-preserve-a-positive-fraction-of-the-first-matching-band.md#lifting-a-dense-intersection)

## Counting the allowed initial lifts

Let $O_K$ be the ring of integers, $g=[O_K:O]$, $V=O_K\Lambda$, and $D_{\rm fin}$ the integral denominator ideal of $\theta$ in $O_K$, so its valuation at a prime is $\max(0,-v(\theta))$. Since $gO_K\subset O$, one has $gV\subset\Lambda\subset V$, and $V$ is a fractional ideal. The lattice of initial lifts satisfying all $L+1$ integrality conditions therefore lies between $g V D_{\rm fin}^L$ and $V D_{\rm fin}^L$. This follows prime by prime in the maximal order. The index $`g\le|\mathop{\mathrm{disc}}P|^{1/2}\le e^{O(d^2)}`$ costs $O(d^3)$ in logarithmic covolume uniformly in $L$.

Scale further by $W_\sigma=S_\sigma\max(1,|\sigma\theta|^L)$. The initial and terminal bounds put every surviving initial lift in the $W$-ball of radius $e^{C(d^2+dk)}r$. Conversely, every initial lift in $g V D_{\rm fin}^L$ of $W$-norm at most $c r/\sqrt{nd}$ yields the required outer threshold at every step, since the intermediate moduli are bounded by the two endpoint scales. Those lifts give distinct frequencies: two such lifts differing by $O^\vee$ have integral first $d$ readings of magnitude less than one on their difference.

The covolume of $W V D_{\rm fin}^L$ has logarithm
```math
       -X+(N-1)H+L\!\left(\ln N D_{\rm fin}
                          +\sum_\sigma\ln^+|\sigma\theta|\right)+O(d^3).
```
Use $[V:\Lambda]\le g^d$, the known covolume of $I^\vee$, and count complex embeddings twice. The bracket equals $J_\theta$. A ball of radius $R$ in a lattice contains at least its half-radius volume divided by its covolume, by averaging a translate of the smaller ball and taking differences with one of its points. This proves the lower bound in (1) including the principal character. For the upper bound a nonzero element $z\in V D_{\rm fin}^L$ has $|N z|\ge N(V D_{\rm fin}^L)$ since its principal ideal lies inside that fractional ideal. Its $W$-norm is therefore at least $\exp[(-X+(N-1)H+LJ_\theta-O(d^3))/d]$, by the fractional ideal covolume formula and the product of the coordinate scales. Apply Euclidean packing to the upper ball using this same bound on separation. This proves (1) and the asserted cutoff for every nonzero start.

There is an exact order-level expression for the integrality cost. Write $P(1+T)=\sum c_jT^j$ and set $e=\min_j(j+v_3(c_j))$, ignoring zero coefficients. Then
```math
  [\Lambda:\bigcap_{i=0}^L\theta^{-i}\Lambda]
      =\frac{|N(1+2\alpha)|^L}{3^{\sum_{j=1}^L\min(j,e)}}.             \tag{3}
```
Indeed trace-dualizing gives the index of $I$ in $\sum_{i=0}^L\theta^i I=a^{-L}C^L I$ with $a=1+2\alpha$ and $C=(1+2\alpha,2+\alpha)O=(3,\alpha-1)$. The correction to $|N(a)|^L$ is therefore $[I:C^L I]=[O:C^L]$, since only the localization at $3$ contributes and $I$ agrees with $O$ there. If $C=O$ the exponent is zero. Otherwise localize $\mathbb Z_3[T]$ at $(3,T)$ and impose $P(1+T)=0$. The associated graded ring for the maximal-ideal filtration is $\mathbb F_3[U,V]$ before imposing the relation. The initial ideal of the principal relation is generated by its initial homogeneous form of degree $e$: orders add under multiplication since the graded polynomial ring is a domain. Consequently the dimension in degree $j$ of the quotient is $\min(j+1,e)$, by subtracting the multiples of that homogeneous form. Summing through degree $L-1$ proves (3). Comparing the slopes in $L$ with the preceding maximal-order sandwich gives $\ln N D_{\rm fin}=\ln|N(a)|-e\ln3$ exactly.

## Where the exponential loss occurs

In the maximal order put $a=1+2\alpha$, $b=2+\alpha$, and $J=(a,b)$. Then $N D_{\rm fin}=|N(a)|/NJ$. Since $a-b=\alpha-1$ is in $J$,
```math
                      1\le NJ\le |P(1)|.
```
Along any sequence of growing degrees here, the conjugate measures of $\alpha$ tend to Haar probability on the unit circle by Bilu's theorem, since $H/d\to0$ and the units are nontorsion. All conjugate moduli lie in $[e^{-H},e^H]$, a fixed annulus on which $1+2z$ has no zero. Thus $d^{-1}\ln |N(a)|\to\ln2$ by the circle integral. Truncating $\ln|1-z|$ from below before applying equidistribution gives $\limsup d^{-1}\ln|P(1)|\le0$; the positive integer norm gives the reverse bound. Finally, $|2+z|^2-|1+2z|^2=3(1-|z|^2)$ and both absolute values stay bounded away from zero on this annulus. Thus $|\ln|(2+z)/(1+2z)||\le C|\ln|z||$ there. The entire archimedean sum in $J_\theta$ is $O(H)$ since $\alpha$ is a unit. This proves (2): the denominator at the finite primes accounts for the linear-in-degree loss. [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

For an ordinary binary word there is a direct reading of this arithmetic. The quotient $O/(2+\alpha)O$ is the cyclic ring $\mathbb Z/(|P(-2)|)$ by substituting $T=-2$. Evaluating a binary word of width $w$ before reduction therefore reads it in base $-2$. These integer readings form an interval of $2^w$ consecutive integers, each attained once: inductively the new copy is translated by $(-2)^w$, exactly its current interval length in absolute value. Thus at width $\lceil\log_2 |P(-2)|\rceil$ the ordinary endpoints already represent the whole first quotient. The higher divisibility conditions in (1) apply simultaneously to one trajectory in the dual group. For fair ordinary words the successive congruences have a pointwise mixing bound and an entropy bound through the natural depth. [Ordinary words in the ideal tower](how-many-successive-congruences-an-ordinary-binary-word-fills.md)

For Lehmer's degree-ten Salem polynomial, $P(-2)=599$ and $P(1)=-1$. Reciprocity gives $|N(a)|=599$, and $J=O_K$. The denominator contribution to $J_\theta$ is exactly $\ln599$ per step. In the fixed-source prime limit, the fraction of the first annulus retained at a **single** step is
```math
       \frac{1}{599}\frac4\pi\arctan\!\left(\frac{2+\alpha}{1+2\alpha}\right).
```
Indeed $a,b$ are coprime already in $O$, because they generate $\alpha-1$, a unit here. In particular (3) has denominator one at every depth. The surviving lifts are in a sublattice of index $599$: locally the marked ideal and the trace dual are invertible, and for coprime $a,b$ one has $\Lambda\cap (a/b)\Lambda=a\Lambda$. The preceding one-step equation gives precisely the intersection with the ellipsoid and its inverse image there, up to the vanishing inner and outer boundary errors. Its real limiting volume fraction is the two-coordinate disk overlap, since $\theta$ has modulus one at the compact places and its two real values are reciprocal. [The fixed Salem overlap calculation](which-scalars-preserve-a-positive-fraction-of-the-first-matching-band.md#relative-units-in-reciprocal-signatures)
