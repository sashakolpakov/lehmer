# A binary grid at slow rates by tensoring the rank comparison

## A covering bound for the relation lattice

Let $Q$ be monic integral of degree $k\ge1$ and unit constant term. Write $`T_i`$ for the lattice of integral multiples of $Q$ of degree less than $i$, in coefficient coordinates. Suppose $`k<j<m`$, $j/m\le1/2$ and $\lambda\ge0$ satisfy

~~~math
 \begin{aligned}
   &\det U\ge e^{-\lambda h}
       &&\text{for every rank-}h\text{ sublattice }U\subseteq T_j^\vee,
   \\ &\ln(\det T_{i+1}/\det T_i)\le\lambda
       &&\text{for }j\le i\lt m .
 \end{aligned}                                                         \tag{1}
~~~

Covolumes and duals use the respective real spans. Put $`L=T_m`$ in $`E=\mathop{\mathrm{span}} T_m`$ and, for $\delta\ge-\lambda$, put

~~~math
 \rho=\rho(\delta)=\min\left(1,
       \ 2\left(\sqrt{\delta+\lambda+j/m}+\sqrt\lambda\right)^2\right).
~~~

**Theorem.** The covering radius of $L$ in $E$ for the ambient sup norm satisfies

~~~math
 \boxed{\displaystyle
    \mu_\infty(L)\le
      \frac{\pi\mathrm e^{2/3}}{2^{1/3}\,2\Gamma(4/3)3^{1/3}}
      \sup_{\delta\ge-\lambda}
          e^{-\delta}
            \left(1+\tfrac38(2\rho-\rho^2)\right)^{2/3}.}              \tag{2}
~~~

Here $\delta$ stands for the log determinant per dimension of a sublattice of $L^\vee$, without rescaling. The first factor is about $1.88549$. A strict upper bound below two lets us fill an integral neighborhood of zero using digits $-1,0,1$. Indeed an integral point in the image of a sufficiently small real cube under the remainder matrix has a small real preimage and an integral preimage. The difference belongs to $E$. Subtract a relation from the integral preimage to get each coordinate strictly between $-2$ and $2$. This is the point relevant to [the common grid in ordinary differences](a-common-grid-in-the-differences-at-the-quadratic-width.md#all-the-small-fractions-on-one-step).

## Projections of small determinant use nearly coordinate directions

Consider a rank-$`h`$ sublattice $U$ of $L^\vee$ with determinant $\exp(h\delta)$ and denote the projection onto its span by $P$. We claim $\delta\ge-\lambda$ and there is an orthonormal basis $`u_1,\ldots,u_h`$ of the projected space and **distinct** coordinate indices $`s_1,\ldots,s_h`$ in the ambient $\mathbb R^m$ such that

~~~math
          \frac1h\sum_{\nu=1}^h(1-|\langle u_\nu,e_{s_\nu}\rangle|^2)
                   \le 2\rho-\rho^2.                                \tag{3}
~~~

Choose an interval of length $j$ with $`\sum\|Pe_i\|^2\le2hj/m`$ there, by averaging over starts and using $`\mathop{\mathrm{tr}}P=h`$. Grow the interval to all sites by adding neighbors. The nested relation spans have orthonormal increments $`z_i`$, one for each new site $i$, obtained by taking the unit vector in the new span orthogonal to the old one and positive at the new site. We have

~~~math
                   \|z_i-e_i\|^2\le2(1-e^{-\lambda})\le2\lambda.
~~~

Indeed the lattice quotient on adjoining the site has length at most $e^\lambda$ by (1), and a generator with entry one there exists by the unit endpoints. Its projection perpendicular to the old span has the same entry.

Project $U$ to each successive relation span. These projections are lattices since they lie in the respective duals. Their initial log determinant is at least $-\lambda$ times their initial rank by (1). Each rank increase is by one and costs at worst $-\lambda$ in log determinant, since the one-dimensional kernel lies in the dual of the quotient just considered.

At a step of unchanged rank the new lattice is the graph over the preceding lattice of a linear functional in the new direction $`z_i`$. If this functional has norm $a$, the log determinant increases by $\tfrac12\ln(1+a^2)$. The squared projection of $`z_i`$ to the graph span is $a^2/(1+a^2)$. This is at least $`\|Pz_i\|^2`$, because projecting a vector in the final span onto the current relation span preserves its inner product with $`z_i`$ and can only decrease its length. Thus

~~~math
                    \sum_{i\ \mathrm{of\ unchanged\ rank}}\|Pz_i\|^2
                                      \le 2h(\delta+\lambda) .
~~~

This also gives $\delta\ge-\lambda$. The initial relation span contributes at most $2hj/m$ to the trace. Let $S$ consist of all sites of rank increase and add arbitrary other sites to obtain $S'$ of size $h$. Then

~~~math
          h-|S|+\sum_{i\in S}\|(1-P)z_i\|^2
                           \le 2h(\delta+\lambda+j/m).
~~~

In the direct sum of $h$ copies of the ambient space, compare the list $`(1-P)e_i`$ for $i\in S'$ to the list using $`(1-P)z_i`$ for $i\in S$ and leaving the other entries unchanged. The two lists differ by at most $\sqrt{2h\lambda}$ in Euclidean norm. The preceding bound, the triangle inequality and the trivial bound give

~~~math
                        \sum_{i\in S'}\|(1-P)e_i\|^2\le h\rho .
~~~

The projected coordinate columns for $S'$ have singular values in $[0,1]$, whose sum is at least the sum of their squares. By polar decomposition one may choose the basis $`u_\nu`$ so the sum of the diagonal inner products in (3) equals that singular value sum. The mean diagonal inner product is therefore at least $1-\rho$. Squaring and applying Jensen proves (3).

## Repeating the comparison at a single minimizing test

We use [Letwin, Reis and Rothvoss, Sections 6–7 and Appendix B](https://hexagonmath.org/pdf/2612.01564v1#page=20), abbreviated LRR, and the [weighted variation inequality (4)–(5)](two-copies-for-the-quadratic-grid-by-variation-in-the-covering-argument.md#greedy-increments). Here we show how to run the **comparison** on an arbitrary number of independent copies after the minimizing test has been fixed. We do not assume a product test minimizes the objective on the product.

Work on the lattice $L$ in $E$. Take a finite list of convex bodies $`D_i\subset E`$ with nonnegative Lipschitz amplitudes $`g_i`$, positive on their interiors, zero outside and of squared integral one. Write $D$ for the Minkowski average. For a unit vector $u$ use

~~~math
     J_i(u)=\int_{D_i} g_i^2\,|\partial_u \ln(g_i^2)|^{3/2}.
~~~

The derivative is evaluated in the interior. We use amplitudes with finite such integrals.

We prove that if $L+T D\ne E$ for $T>0$, then for **some** rank-$`h`$ sublattice of $L^\vee$ of determinant $e^{h\delta}$ with $h>0$, every orthonormal basis of its span satisfies

~~~math
       \boxed{\displaystyle
           T e^\delta\, c_\infty
                \le\left(\frac1h\sum_{\nu=1}^h
                          \mathop{\mathrm{Avg}}_i J_i(u_\nu)\right)^{2/3},
        \qquad c_\infty=\frac{2\Gamma(4/3)3^{1/3}}{\mathrm e^{2/3}} .}  \tag{5}
~~~

In fact by LRR Section 6 we have minimizing tests of fixed positive dimension $h$ along a subsequence of finer and finer grids, say $L/M$ with $M\to\infty$. Use their cost, order and local coordinates and, for each finite set of lattice frequencies, the initial exponents $(\alpha,\beta)$ of Section 7.4. The $h$ tangential coordinates have exponents $\beta$ and the old order of a leading term is denoted by $\ell(\alpha)$. Initial exponents distinguish a basis. The dual stability bound one in LRR is used for their final count of projected points. Here we retain the actual determinant in that count, allowing $`\delta<0`$. The ordering first compares $\ell(\alpha)$, then $`|\beta|_1`$, then total degree, then uses a fixed lexicographic order. Products add initial exponents.

Use the corresponding weights $`w_i`$ from (6.2) of LRR, normalized as in their Section 7.1. Suppress $i$ temporarily. For decreasing weight order, including any choice of ties, let $`E_a`$ be the prefix ending at frequency $a$. The set of initials grows by exactly one when adding $a$, since the dimension increases by one and the old initials persist. Choose a polynomial $`F_a`$ with this new initial $`(\alpha_a,\beta_a)`$ and frequencies in $`E_a`$. Its coefficient at $a$ is nonzero. The increment of weighted rank is

~~~math
                         l_a=\exp(-T\ell(\alpha_a)/M).
~~~

Indeed the weighted rank is the sum of these exponentials over the initials, by LRR Section 7.4. Thus for this order the normalization and mean tangential degree use

~~~math
               Z=\sum_a w_a l_a,\qquad
               \frac1Z\sum_a w_a l_a|\beta_a|_1 .
~~~

Neither quantity depends on how ties are resolved, by grouping whole weight levels. The average of the second quantity over the bodies is at most $Mh/T$ by the variation of the **original** minimizing test, LRR (7.7). Also a convex mixture of greedy increments satisfies $`w_a\bar l_a=g(a/M)^2`$ by LRR (7.1).

### Product weights

Fix a positive integer $b$. Take all ordered $b$-tuples of bodies with equal weights in the average. For each tuple take the product grid, product amplitudes, product arrays and the product chart with independent variables and the sum order on the old weights of monomials. The priority list for the product initials uses the total tangential degree and total degree, then lexicographic order by blocks. Thus a tensor product of polynomials has as its initial the concatenated initial exponents. These assertions concern separate variables in each factor.

Resolve positive weight ties in decreasing product order consistently with the chosen orders on the individual factors, for example lexicographically on the factor indices in those orders. Each prefix is closed under replacing any entry by an earlier entry in the order of its factor. Hence the products $`\prod_j F_{a_j}`$ for tuples in the prefix are supported there, form a triangular basis and have distinct initials. These are all the initials since their number is the dimension. In particular the weighted ranks of all prefixes have greedy increments $`\prod_j l_{a_j}`$. The product of independent mixtures of the original orders now gives a mixture satisfying LRR (7.1) on the product grid. The weighted normalization is $`\prod_j Z_j`$. Since the tangential degrees add, writing $\mathbf a$ for the tuple of frequencies, we have

~~~math
     \mathop{\mathrm{Avg}}_{\text{tuples}}\,
      \frac{\sum_{\mathbf a}(\prod_{j=1}^b w_{a_j}l_{a_j})
                  \sum_{j=1}^b |\beta_{a_j}|_1}
           {\prod_{j=1}^b Z_j}\le\frac{M b h}{T}.                   \tag{4}
~~~

Each weight and increment in this formula is taken in its own factor.

These two conclusions suffice for the comparison in LRR Section 7. The upper estimate only uses the balanced marginal vectors, the translation bounds and the Lipschitz limits of the arrays. The limits of the product square roots are the products of the original limits for fixed $b$, and translation invariance and submodularity hold for the product chart as for any test. The lower estimate uses the mean degree inequality just proved and the independent restrictions on the free face. In particular no new minimization or estimate on the dimension of an optimizing product face is needed.

### The fixed quotient

For precision, LRR Appendix B supplies for the original tests rank-$`h`$ lattice quotients distinguishing independent restrictions of characters. Thus characters in any finite collection with distinct images under the quotient are independent on the free face. Identify each quotient with projection of $L$ on the span of a primitive rank-$`h`$ sublattice of $L^\vee$. We may pass to a subsequence with the **same** sublattice and hence the same projection.

Here are the details of this last point. If the determinants were unbounded, take a subsequence on which they tend to infinity and the projections converge. Use the ball with fixed positive thickness in LRR Lemma 7.2. In the first case of their Appendix B count, the reciprocal volume of a projected lattice cell equals the dual sublattice determinant. Thus the number of distinct images divided by $M^h$ tends to infinity, for each fixed positive erosion parameter and thickness. In the second case their count is already $\Omega(M^{h+1/2})$. Consequently the leading volume constant in LRR (7.8) could be taken arbitrarily large. Then (7.9) would contradict the finite upper bound from Section 7.3, already for one copy. Only finiteness of the average energy is needed here. Bounded determinant leaves finitely many primitive sublattices, by discreteness of exterior powers.

Use this fixed projection $P$ and let the corresponding dual determinant be $\exp(h\delta)$. For the product take the direct sum of the $b$ projections. In each factor fix one lattice lift for each projected point by rounding in a fixed basis of the kernel lattice. Use these same lifts every time that point occurs in the factor. Their products at distinct projected tuples restrict independently on the product face, since they are a subset of a tensor product of independent systems. The projected lattice has determinant $\exp(-bh\delta)$. All points of that lattice in a fixed projected body dilated by $Mt$ lift within any fixed positive thickness times $Mt$ for $M$ large and $t>0$ fixed. Indeed the displacement in each factor is bounded by a constant and $b$ is fixed.

### A different body for the loss comparison

Write $s=bh$ and identify the projected space with $\mathbb R^s$ using $b$ copies of a given orthonormal basis $`u_1,\ldots,u_h`$. Use the body

~~~math
        B=s^{1/3} B_3^s,\qquad
        V=\mathop{\mathrm{vol}}_s(B)
         =s^{s/3}\frac{(2\Gamma(4/3))^s}{\Gamma(1+s/3)},
~~~

where $`B_3^s`$ is the unit ball for the $\ell^3$ norm. The volume follows by integrating $`\exp(-\sum|x_\nu|^3)`$ in radial coordinates and as a product. Use $B$ with an added Euclidean ball of radius $\epsilon>0$ in the ambient space for the local minima of the weights, just as in LRR Section 7.3. The support function of $B$ at a vector $a$ is $`s^{1/3}\|\mathop{\mathrm{proj}} a\|_{3/2}`$ with projected coordinates in the specified basis.

In the lower estimate of LRR Sections 7.5–7.6 the independent-character volume is now $V e^{s\delta}$. For clarity, at an erosion parameter $t>0$, frequency sets obtained from positive levels of the eroded weights stay in the original level after adding all lattice frequencies of $`Mt(B+\epsilon B_2)`$, where $`B_2`$ is the ambient unit ball. For each fixed transverse exponent the original set of tangential initials therefore contains the sum of its eroded counterpart and at least

~~~math
                   (Mt)^s V e^{s\delta}(1-o(1))
~~~

distinct pure tangential initials coming from $`Mt(B+\tfrac12\epsilon B_2)`$. This uses independent restrictions as in LRR Section 7.4 and the fixed quotient count. The remaining thickness allows addition of $`\{0,1\}^s`$ by the same construction there from the tangential coordinate characters. Adding unit cubes and using Brunn–Minkowski gives the increment $Mt V^{1/s}e^\delta(1-o(1))$ in the $`s`$th root of the count, when the eroded set is nonempty. Thus the same simplex comparison and mean degree bound as in LRR (7.9) give a lower limit for the normalized loss of

~~~math
                  sT e^\delta c_s,\qquad
                    c_s=\frac{(s!V)^{1/s}}{s+1}.                    \tag{6}
~~~

Here the limits first take $M\to\infty$ with $b$ fixed and then $t\downarrow0$. The parameter $\epsilon$ can be arbitrarily small.

For the upper estimate we need the variation inequality with the support function of $B$. Write $f$ for a product of the densities $`g_i^2`$, $a$ for the limit of the square roots of the product weights and $l=f/a^2$ on the interior. By the [directional variation inequality](two-copies-for-the-quadratic-grid-by-variation-in-the-covering-argument.md#from-translated-weights-to-the-loss) in every direction $v$,

~~~math
                    \int l|\partial_v(a^2)|\le\int|\partial_v f| .
~~~

It follows that

~~~math
       \int l\|\mathop{\mathrm{proj}}\nabla(a^2)\|_{3/2}
                         \le \int\|\mathop{\mathrm{proj}}\nabla f\|_{3/2}.
                                                                         \tag{7}
~~~

Indeed the $\ell^{3/2}$ norm is a positive average of absolute linear forms up to a constant. Here is a direct verification. For $q=3/2$,

~~~math
    |u|^q=C_q\int_0^\infty (1-\cos(tu))\,t^{-1-q}dt
~~~

by substitution with a positive constant. Use independent symmetric compound Poisson sums with jump intensities $`C_q t^{-1-q}dt`$ on $[1/N,N]$ and fair signs for the jumps. Their characteristic functions are the exponentials of the negatives of these truncated integrals by summing the Poisson series. For a linear combination with coefficients $`b_i`$, the mean absolute value is given by the analogous cosine integral at exponent one, taking expectation by nonnegativity. Its integrand is bounded up to a constant by $`\min(1,t^q\sum_i|b_i|^q)t^{-2}`$. As $N\to\infty$ it gives a fixed positive multiple of $`\|b\|_q`$ by substitution, since the limiting characteristic function is $`\exp(-t^q\sum_i|b_i|^q)`$. This also bounds the means uniformly by a constant times $`\|b\|_q`$. Average the directional inequality using these random projected directions and pass to the limit by dominated convergence, proving (7).

Using (7) in the upper estimate in LRR Section 7.3, then letting $\epsilon$ decrease to zero, gives at most

~~~math
    s^{1/3}\mathop{\mathrm{Avg}}
                  \int f\|\mathop{\mathrm{proj}}\nabla\ln f\|_{3/2}
          \ \le\ s
           \left(\frac1h\sum_{\nu=1}^h\mathop{\mathrm{Avg}}_i
                              J_i(u_\nu)\right)^{2/3} .               \tag{8}
~~~

The first average is over tuples. The last inequality uses Jensen on the sum of the $3/2$ powers of the $s$ derivatives. Each derivative involves a single factor, and all other densities integrate to one. Comparing (6) and (8), and then letting $b\to\infty$, proves (5) by Stirling's formula. Throughout this comparison the selected quotient is independent of $b$.

## The cube section

Take $`B_0=[-1,1]^m`$ with probability density

~~~math
               f(x)=\prod_{i=1}^m\cos^2(\pi x_i/2)
~~~

on the cube and zero outside. Suppose $`\mu_\infty(L)>T`$. We apply (5) to lists of its fibers parallel to $E$, obtaining some rank-$`h`$ sublattice of $L^\vee$ with

~~~math
       T e^\delta c_\infty\le
         \left(\frac1h\sum_{\nu=1}^h\int f|\partial_{u_\nu}\ln f|^{3/2}
              \right)^{2/3}.                                          \tag{9}
~~~

To justify this, sample from the marginal on $E^\perp$ and use the fiber body in $E$ and square root of its conditional density, as in [the cube argument](two-copies-for-the-quadratic-grid-by-variation-in-the-covering-argument.md#applying-the-estimate-to-the-cube). Take finite lists tending to mean parameter zero and approximating the displayed derivative moments uniformly in unit directions. Indeed the moments are continuous with a Lipschitz constant bounded by $3/2$ times the corresponding moment of the full gradient norm, of finite mean. Apply the law of large numbers on a countable dense set and to the bound, then use finite nets. For large lists the Minkowski average dilated by $T$ still fails to cover by $L$, since the average is in the fiber above the mean parameter and each point has only finitely many possible lattice representatives in the compact dilated cube. Apply (5). Its right side is bounded uniformly, so only finitely many sublattices are needed, taking primitive ones as in the proof. Pass to a subsequence, choosing the basis in (3). This proves (9).

For a unit direction $u$ and **any** coordinate index $i$, the cube density satisfies

~~~math
       \int f|\partial_u\ln f|^{3/2}
          \le\frac{\pi^{3/2}}{\sqrt2}
                \left(1+\tfrac38(1-|\langle u,e_i\rangle|^2)\right). \tag{10}
~~~

Use the [Gaussian mixture calculation](two-copies-for-the-quadratic-grid-by-variation-in-the-covering-argument.md#applying-the-estimate-to-the-cube). After removing the factor $\pi$ the entries of the score are independent centered normal variables conditional on independent variances $`V_a=1/(2S_a)`$, where $`S_a`$ has density $2s^{1/2}e^{-s}/\sqrt\pi$ on the positive axis. Write $`w_a=|\langle u,e_a\rangle|^2`$. The moment in direction $u$ divided by that in direction $`e_i`$ is

~~~math
   \frac{\mathbb E(\sum_a w_a V_a)^{3/4}}{\mathbb E V_i^{3/4}}
     \le 1+\frac34(1-w_i)
                \left(\frac{\mathbb E V_i^{-1/4}}{\mathbb E V_i^{3/4}}-1\right)
     =1+\tfrac38(1-w_i).
~~~

Apply the concave tangent inequality at $`V_i`$, use $`\mathbb E V_a=1`$ and independence for $a\ne i$, then the gamma recurrence. The coordinate moment divided by $\pi^{3/2}$ is $`\frac4\pi\int_0^\infty t^{3/2}(1+t^2)^{-2}dt=1/\sqrt2`$ by the beta integral. Combining (10), (3) and (9), then taking the supremum over all $T$ below the covering radius, proves (2).
