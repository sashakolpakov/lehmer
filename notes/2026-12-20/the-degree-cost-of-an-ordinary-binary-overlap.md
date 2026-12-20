# The degree cost of an ordinary binary overlap

The [all-prime covering estimate](iteration-of-one-binary-overlap-at-every-prime.md) permits a width limit before taking a long shift. In that order of limits we can identify the degree cost to leading order. This uses the filling theorems for both types of unit and a refinement of the self-affine rounding bound.

## A formula for the log count

Use $u=(\ln2)/68$ and the ordinary binary sets $S=S_n(x)$ at the primes of bit length $n$. Define

~~~math
  B_{n,m}=e^{-um}+
       \mathbb E_p \sum_{\substack{\mathop{\rm ord}_p(x)\ge n
                                     \\ |S|^{68}\le2^n}}
             \left(\frac{|S|}{|2S|}\right)^5
                          \frac{|S\cap x^m S|}{|S|}.
~~~

Let $B_m^-$ and $B_m^+$ be the lower and upper limits as $n\to\infty$ at fixed $m$. For monic irreducible nontorsion unit polynomials $P$ write $H(P)=\ln M(P)$ and $d(P)=\deg P$. Set

~~~math
        L_m=\min\left(um,\ \inf_{H(P)\lt u}
                            \big(mH(P)+5(\ln2)d(P)\big)\right).
~~~

The infimum over an empty list is infinity. Only degrees at most $um/(5\ln2)$ need to be tested, and the list at those degrees is finite by bounding the coefficients.

**Theorem.** As $m\to\infty$,

~~~math
       \boxed{\displaystyle -\ln B_m^+\ \sim\ -\ln B_m^-\ \sim L_m .}  \tag{1}
~~~

This also holds with the largest translated intersection $|S\cap(z+x^m S)|$ over $z$ in place of the untranslated one. In particular the leading degree penalty for this statistic is explicit even if the infimum $h$ of positive log measures is zero. The proof does not give a positive lower bound for $L_m/m$ independent of $m$.

## A larger part of the convex hull

We first record a quantitative variant of [the determinant condition for binary self-affine sets](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md). In the notation of its Theorem 1 let $T$ be invertible of spectral radius below one, set $\lambda=|\det T|^{-2}-1$ and suppose $0<\lambda\le0.0051$. Then

~~~math
  \boxed{\displaystyle
       (1-4.5\lambda^{1/3})Z\subseteq\mathcal A,\qquad
       Z=\sum_{i\ge0}[-T^i b,T^i b],\quad
       \mathcal A=\left\{\sum_{i\ge0}s_i T^i b:s_i=\pm1\right\}.}      \tag{2}
~~~

Here the sum of segments denotes all convergent sums with one term in each. We supply the changes to the [rounding step](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#one-rounding-step). Set $r=\lambda^{1/3}$, $\alpha=1-4.5r$, $\delta=1.5r<0.26$ and

~~~math
  g(s)=\frac{\min(1,(3-|s|)_+/\delta)}
                  {\sqrt{6-4\delta/3}},\qquad
  L=3\delta-2\delta^2/3\ge2.8\delta .
~~~

Then $\int g^2=1$, $\int(g')^2=1/L$, $\int |s| g^2\ge(3-\delta)/2$ and $\int s^2g^2\le3$. For the moment bounds the law of $|s|$ is a mixture of uniforms on $[0,w]$ with $3-\delta\le w\le3$, by its superlevel intervals.

For a body admitting an energy matrix $P$ and a rounding direction $v$, use the same clipped intervals $`J_y=\{s\in(-3,3):y+sv\in K\}`$ as in the linked proof. If $q=v^{\mathsf T}P^{-1}v\le1.01\lambda/L$, the horizontal derivative calculation there gives the new matrix $P+Lvv^{\mathsf T}$ by minimizing with vertical cost $a^2/L$. The mean absolute height after rearranging is at least

~~~math
        (3-\delta)/2-3\sqrt q
            \ge 3/2-\left(0.75+3\sqrt{1.01/4.2}\right)r
            >1+\alpha/2 .
~~~

The section argument there therefore admits this new matrix on the symmetric convex set defined by $|J_y|>2+\alpha$. For $|t|\le\alpha$ the clipped interval for $y+tv$ has length greater than two, since translating and clipping loses at most $|t|$. Hence one of $1,-1$ belongs to it. This yields the rounding step for the whole offset interval $[-\alpha,\alpha]$.

For the [backward induction](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#backward-rounding) take a triangular matrix $A$ with unit diagonal and squared column tails at most $\lambda$. Start with $A(-R,R)^N$ where $(2R/\pi)^2\ge100L/\lambda$. The product cosine test gives the initial matrix $(100L/\lambda) AA^{\mathsf T}$. After processing the columns past $i$ the matrix is

~~~math
            L\left(\frac{100}{\lambda}AA^{\mathsf T}
                                 +\sum_{j>i}e_je_j^{\mathsf T}\right).
~~~

The column representation $e_i=Ae_i-\sum_{j>i}A_{ji}e_j$ gives $q\le(\lambda/100+\lambda)/L$ as required. The induction yields $`\|A^{-1}(s-v)\|_\infty\le R`$ for every $v\in[-\alpha,\alpha]^N$ with signs $s$ chosen for that $v$. Finally the power series built from the eigenvalues of $T$ in the [infinite expansion argument](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#from-a-finite-matrix-to-an-infinite-expansion) has squared tail exactly $\lambda$ by Parseval. The error bound $R$ is independent of $N$, so the same diagonal limit and Cayley–Hamilton calculation prove (2).

## The ordinary doubling constant for all signatures

Fix a nontorsion unit $\beta$ of degree $d$ and sufficiently small $H=\ln M(\beta)>0$. Write $A_n=S_n(\beta)$ in $\mathbb Z[\beta]$, and let $b$ count the neutral conjugates, counting both in a conjugate pair. Use the coordinate change

~~~math
      T_n(z_+,z_-,z_0)=(\beta_+^{1-n} z_+,z_-,z_0/n),
            \qquad v_n=\frac{e^{(n-1)H}n^b}
                                   {\mathop{\rm covol}(\mathbb Z[\beta])}.
~~~

The subscripts denote the expanding, contracting and neutral blocks. Let $C=C_+\times C_-\times C_0$ be the limiting convex body of $T_n A_n$, meaning the Hausdorff limit of their convex hulls. The first two factors are the binary endpoint convex hulls with generators $\beta_+^{-i}$ and $\beta_-^i$ for $i\ge0$ respectively, using segments from zero to the generator. The last factor is the limit of the neutral zonotopes normalized by $n$. These statements follow from the product argument in [the intersection estimate (10)](the-resolvent-of-two-repeated-subset-sums.md#intersecting-the-two-windows), translating the centered segments. The neutral midpoint tends to zero by geometric summation, and $C_0$ is invariant under multiplication by $\beta_0$ since this changes only the two end terms of the normalized sum.

There is an absolute constant $c$ such that, with $\eta=c H^{1/3}$,

~~~math
    e^{-\eta d}\le\liminf_n\frac{|A_n|}{v_n |C|}
            \le\limsup_n\frac{|A_n|}{v_n |C|}\le1 .                  \tag{3}
~~~

Indeed for $b=0$ the [full density theorem (2)](thickness-and-full-density-for-hyperbolic-units.md#statements) gives the whole product of the **binary** endpoint volumes. For $b>0$ the [neutral filling theorem](filling-the-embedding-body-with-a-neutral-conjugate.md#when-a-power-identifies-conjugates) gives at least a fraction $\exp(-O(b H^{2/3}))$ of the product of those volumes with $|C_0|$, by choosing $1/(400H)<Q\le1/(200H)$. Each endpoint contraction has absolute determinant $e^{-H}$. Applying (2) and changing signs to bits, each binary factor contains the homothetic copy of its convex hull about the midpoint with ratio $1-4.5(e^{2H}-1)^{1/3}$. Thus the combined loss is at most $\exp(O(dH^{1/3}))$ for small $H$, as claimed. The upper bound follows by counting cells since $T_n\mathbb Z[\beta]$ has covolume $1/v_n$ and [covering radius tending to zero](the-archimedean-bound-on-the-critical-coefficient.md#denominators-and-lattice-cells).

For $K_n=|2A_n|/|A_n|$ this implies

~~~math
     2^d\le\liminf_n K_n\le\limsup_n K_n\le 2^d e^{\eta d}.           \tag{4}
~~~

The upper bound follows by enclosing the normalized doubles in a vanishing neighborhood of $2C$ and again counting cells. The lower bound is [the discrete two-row bound (1)](../2026-12-14/the-sharp-degree-cutoff-for-bounded-two-row-growth.md), since $|A_n|\to\infty$. That lower bound even holds for the minimum over nonzero slopes. Since the minimum is at most $K_n$, both width limits of the $d$-th root of either quantity tend to two as $H\to0$, for every signature.

For fixed $m\ge0$ and either the original or the optimally translated overlap $\rho_{n,m}$ divided by $|A_n|$ we have

~~~math
   e^{-\eta d-mH}\le\liminf_n\rho_{n,m}
          \le\limsup_n\rho_{n,m}\le e^{\eta d-mH}.                  \tag{5}
~~~

The lower bound uses the common copy $\beta^m A_{n-m}$ and (3). For the upper bound take the expanding projection from the unshifted body $C$ and the remaining projection from the shifted copy $\beta^m C$. Their product has volume $e^{-mH}|C|$ since the determinant on the nonexpanding coordinates is $e^{-mH}$. Translates do not affect the cell bound, as the enlarged product has volume independent of the translation. For a translated finite intersection that is nonempty one can take the translation in the order. This proves (5). The bounds after the width limits are uniform in $m$. The required widths may depend on $\beta,m$.

## Summing over degrees

For any fixed polynomial in the list, all its roots at $n$-bit primes are retained for sufficiently large $n$. The counts agree with the native counts by the norm bound, including translated overlaps since equality of differences $a-\beta^m b$ also lifts for fixed $m$. The mean number of roots tends to one by the prime ideal theorem. The [degree tail after (5)](iteration-of-one-binary-overlap-at-every-prime.md#one-count-for-the-tauberian-test) bounds the sum from witnesses of degree at least $D$ by $O(e^{-0.044D})$ uniformly for $n\ge4m$. Thus, taking $n\to\infty$ for each fixed $m$, every individual lower bound contributes to $B_m^-$ and the individual upper bounds may be summed for $B_m^+$. As in [the resolvent proof](the-resolvent-of-two-repeated-subset-sums.md#passing-to-the-prime-average), first include every reduction on a fixed finite list before using the tail on what remains.

If $h>0$, both sides of (1) divided by $m$ tend to $\min(h,u)>0$, by retaining one fixed term arbitrarily close to the infimum and using the all-prime bound (1) of the covering estimate on the upper side. Suppose $h=0$. Then $L_m=o(m)$ by the fixed-polynomial comparison and $L_m\to\infty$ by positivity at every bounded degree. A minimizer eventually exists with $H(P)\to0$. Equations (4) and (5) give its contribution to $B_m^-$ at least

~~~math
           \exp(-mH(P)-5(\ln2)d(P)-6\eta d(P))
                               =\exp(-(1+o(1))L_m).
~~~

For the reverse bound fix $\epsilon>0$ small. The part with $H\ge\epsilon$ contributes $O(e^{-m\epsilon})$ for $\epsilon<u$. Indeed in the native quotient $F=P$, [the covering bound (2)](iteration-of-one-binary-overlap-at-every-prime.md#the-covering-step) and $|4A_n|\le K_n^4 |A_n|$ bound the weighted overlap by $K_n^{-1}e^{-mH}$. The discrete lower bound $\liminf_n K_n\ge2^d$ holds throughout $H<u$, and the number of polynomials at degree $d$ is $O(e^{0.0052d})$. For the other terms take $\epsilon=(\ln2)/R$ with $R$ a sufficiently large integer. By [the polynomial count (4)](the-total-contribution-of-large-degrees-to-binary-collisions.md#counting-the-candidate-degrees) there are at most $C_\epsilon e^{\epsilon d}$ of them at degree $d$. The upper bound from (4) and (5) per term is $e^{-mH-5(\ln2)d+c\epsilon^{1/3} d}$. Given $0<\tau<1$, choose $\epsilon$ so small that $c\epsilon^{1/3}+\epsilon<5\tau\ln2/2$. The contribution of this degree is then at most

~~~math
                  C_\epsilon e^{-(1-\tau)L_m}e^{-(5\tau\ln2)d/2}.
~~~

Sum the geometric series and let $\tau$ decrease to zero after taking $m\to\infty$. This proves (1).
