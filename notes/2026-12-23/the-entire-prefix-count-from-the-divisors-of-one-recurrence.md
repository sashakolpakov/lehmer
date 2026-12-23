# The entire prefix count from the divisors of one recurrence

## A statement using only ordinary counts

Let $p$ be an $N$-bit prime, $x$ a multiplier of order at least $N$, and

~~~math
       P=\ln p,\qquad S_u=\ln\left|\sum_{i=0}^{u-1}\{0,x^i\}\right|,
                     \qquad S=S_N,\qquad s=S/N.
~~~

Use natural logarithms. Keep the prime and multiplier fixed when changing $u$. Call an input a winner at $N$ if it attains the least $S$ over all these pairs. At a winner measure one additional count at

~~~math
                w=\min\{u\ge1:2S_u\ge P\}.
~~~

The set is nonempty since each added nonzero element increases the size of a proper nonempty subset of a prime cycle when we take the union with its translate.

**Theorem.** Suppose uniform exponential growth fails. Outside a set of indices $i$ with $`\sum 1/i<\infty`$, at $N=2^i$ we have $s\to0$ and, simultaneously for every winner,

~~~math
 \boxed{\displaystyle
      w\sim\frac{P}{2s},\qquad
      \sup_{u\ge0}\left|S_u-\min\left(\frac{uS_w}{w},P\right)\right|
                     =o(S).}                                         \tag{1}
~~~

The error is small compared with **one initial block** of $N$ positions, even at the corner of the graph. In particular, every additional block lying entirely below the corner gains $S+o(S)$ in the log count. Beyond the corner the entire remaining gain is $o(S)$. The conclusion allows any input with $S$ within a factor $1+o(1)$ of the minimum. Here and below the supremum over widths uses integers.

We prove a finite estimate for **every** sufficiently small $s$, without assuming failure. Under the additional hypothesis in [the single-slope estimate](#a-single-slope-through-saturation), the best uniform error in fitting any line capped at $P$ is comparable with $`2S_N-S_{2N}`$, with absolute constants. The argument controls how many different integer polynomial remainders can have the same reduction in a prime cycle.

## A finite minimum at every later width

At width $v$ write $`\Lambda_v=\{z\in\mathbb Z^v:\sum_{j<v}z_jx^j=0\bmod p\}`$. Put $t=\ln\sqrt2$ and minimize

~~~math
             B_v=\min_{M\subseteq\Lambda_v}
                    (\ln\det M+t(v-\mathrm{rank}\,M)),
~~~

where the minimum includes the zero lattice of covolume one. Take a minimizer of greatest rank. At width $N$ let $k$ be its codimension and $G$ the primitive polynomial gcd of its rows, with positive leading coefficient. For a monic polynomial $F$ write $`H_F=\ln M(F)`$ for log Mahler measure, $`d_F=\deg F`$ and

~~~math
      f_F(u)=\tfrac12\ln\det\mathrm{Gram}(F,TF,\ldots,T^{u-1}F),
                    \qquad E_F(u)=f_F(u)-uH_F
~~~

using coefficient vectors. For sufficiently small $s$ the [common lift estimates (1), (5)–(7)](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) give $G$ monic with unit constant term, $G(x)=0$ modulo $p$, and every irreducible factor vanishing at $x$ is nontorsion. With $\ell=\ln(1/s)$ and $`Y=S-NH_G`$ they give

~~~math
       1\le d_G\le k,\quad k\ell\ll Y\ll 2S-S_{2N},\quad 0\lt Y\lt S,
       \qquad E_G(u)\ll Y(1+\ln^+(u/N)/\ell).                         \tag{2}
~~~

For all $u\ge N$ set

~~~math
   D_u=\min\big(\{P\}\cup
       \{f_F(u): F\mid G,\ F\text{ monic integral},\ F(x)=0\bmod p\}\big).
~~~

The following estimates are uniform, even when the width passes saturation.

~~~math
   \boxed{\begin{aligned}
      |S_u-B_u|&\ll Y\left(1+\frac{\ln(u/N)}{\ell}\right)
                                                      &&(u\ge N),
      \\ |B_u-D_u|&\ll k                                &&(u\ge N+k+1).
   \end{aligned}}                                                     \tag{3}
~~~

The second bound involves only the divisors of one fixed polynomial after width $N$.

To prove it, first test the lattice of fitting multiples of each $F$ in $`D_u`$. Its rank is $`u-d_F`$ and its log covolume is $`f_F(u-d_F)\le f_F(u)`$ by Jensen on the orthogonalized shifts. The full kernel has covolume $p$. Thus $`B_u\le D_u+tk`$.

Suppose $`B_u<P`$. By [nesting at consecutive widths](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), the costs are nondecreasing by intersection with an end coordinate hyperplane, and on $[N,u]$ the minimizing codimensions are positive and nonincreasing. Their last equal pair occurs at $v,v+1$ with common value $d\le k$ and $u-v\le d$. At $v$ the optimizer consists of the fitting multiples of a primitive integral polynomial $F$ of degree $d$ vanishing at $x$, by the same consecutive-width result and saturation since $`B_v\le B_u<P`$. It contains the original optimizer padded with zeros, so $F\mid G$ and we can take $F$ monic. Consequently

~~~math
           B_u\ge f_F(v-d)+td,\qquad
           f_F(u)\le\frac{u}{v-d}f_F(v-d).
~~~

The second inequality uses concavity from zero, by shifting a previous predictor when orthogonalizing each shift. As $v-d\ge u-2k$ and $`B_u\le tu`$ by testing zero, this gives $`D_u\le B_u+O(k)`$. If $`B_u=P`$, the same conclusion follows immediately.

## The number of different remainders at one residue

We prove the first bound of (3). Put $`d=d_G`$ and let $T$ be the lattice of fitting multiples of $G$ in width $u$. This is primitive in $\mathbb Z^u$ by Gauss's lemma. Write $`f=\ln\det T=f_G(u-d)`$, let $\pi$ project off its span, and use the projected cube $K=\pi[-1,1]^u$. The [recurrence volume estimate (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) gives

~~~math
                  \ln\mathrm{vol}_d K\ll d+E_G(u).
~~~

Indeed the remainder matrix and the orthonormal projection have the same row space, and the change of coordinates has absolute determinant $e^f$. Centering and doubling the cube introduces a further factor $2^d$ in volume.

Every projection of $K$ onto a $j$-dimensional subspace of its span has volume at most $`\binom dj\mathrm{vol}_d K`$. To see this let $`a_i=\pi e_i`$ in orthonormal coordinates, so $`\sum a_i a_i^{\mathsf T}=I_d`$. For each independent $j$-subset $I$ of columns, project the remaining columns perpendicular to their span. The new outer products still sum to the identity there. By Cauchy–Binet the squared complementary determinants sum to one, so their absolute values sum to at least one. Thus the $j$-volume of the parallelotope of $I$ is at most the sum of the absolute full determinants extending $I$. Projecting $I$ can only reduce its volume. Sum over $I$, counting each full determinant $\binom dj$ times, and apply the zonotope formula with the factors $2^j\le2^d$.

It also follows that in orthonormal coordinates at most $`\exp(O(d))\mathrm{vol}_d K`$ unit grid cubes meet $K$. Their union is contained in $K+[-1,1]^d$. Expanding the volume by the coordinate segments gives the sum over all coordinate projections of their volumes times $2^{d-j}$ in dimension $j$. Apply the preceding bound and $`\sum_j2^{d-j}\binom dj^2\le8^d`$.

For $u\ge N+k+1$, the optimizing span in width $u$ contains $T$. This is immediate at full rank. Otherwise the optimizer at the last equal pair used above contains all fitting shifts of $G$, since $F\mid G$. Both shifts embed at each subsequent width. Thus projecting the integer cube off the optimizing span gives a body of log volume at most $`O(d+E_G(u))`$. If the optimizer $M$ has codimension $r\le k$ and saturation $`M_0`$ in $\mathbb Z^u$, the projected integer lattice has covolume $`1/\det M_0`$ and at most $`[M_0:M]`$ residues occur per projected point. By the [projected cube argument](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube), the number of projected points is at most $`2^r\det M_0`$ times the projected volume. Therefore

~~~math
                       S_u\le B_u+O(k+E_G(u)).                       \tag{4}
~~~

For $N\le u\le N+k$, we have $`S_u\le S+k\ln 2`$ and $`B_u\ge B_N\ge(N-k)H_G`$. For the last inequality take an integer basis at $N$ in order of strictly increasing degree and orthogonalize. Each residual remains divisible by $G$ over the reals and has nonzero integer leading coefficient. Jensen gives norm at least $`e^{H_G}`$. Thus $`S_u\le B_u+O(Y)`$ on these short widths.

For the reverse bound two integer words have the same projection under $\pi$ exactly when their remainders modulo $G$ agree. In one residue modulo $p$ their projected differences belong to the rank-$`d`$ lattice $`\Gamma=\pi\Lambda_u`$.

Let $J\subseteq\Gamma$ be of least covolume, including the zero lattice in this minimization. Lifting $J$ and adjoining $T$ gives a trial in the definition of $`B_u`$, so

~~~math
              \ln\det J\ge B_u-f-td.
~~~

Every sublattice of the orthogonal quotient $\Gamma/J$ has determinant at least one, by adjoining $J$. The dual $`J^*`$ in its span has the same property, by comparison of $J$ with its primitive sublattices. Thus the [Gaussian estimate for the two lattices](one-short-recurrence-comparing-the-largest-atom-with-the-full-count.md#recovering-the-count-and-the-entropy) gives at every center $z$ in the projection space

~~~math
       \sum_{\gamma\in\Gamma}e^{-\|z-\gamma\|^2/2}
                            \le C^d/\det J .
~~~

Indeed one splits the Gaussian over the quotient and bounds the sums on translates of $J$ by the centered sum. Apply Poisson summation on $J$ and the [weakly stable bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) on the quotient and on $`J^*`$.

Apply this estimate at the center of each grid cube meeting $K$. Each point of $\Gamma$ in one cube contributes at least $e^{-d/8}$ there. Fix one binary word in a given residue. All its projected differences from the other binary words there belong to $\Gamma\cap K$. The log number of distinct remainders modulo $G$ in a single residue is therefore at most

~~~math
                       f-B_u+O(d+E_G(u)).                             \tag{5}
~~~

Before reduction the log number of different remainders is at least $`uH_G`$. Use the [contracting volume bound (5)](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) simultaneously at all contracting roots of $G$ with their multiplicities. In detail, the Taylor coordinates up to those multiplicities, with conjugate symmetry, give a real space on which multiplication by the variable is contracting in spectral radius. The vector of the constant polynomial one is cyclic by Hermite interpolation. The absolute determinant is $`e^{-H_G}`$ by the unit endpoints and $`H_G<s<1/50`$. Hence the binary attractor has positive volume. The translates indexed by the prefixes cover it, each of relative volume $`e^{-uH_G}`$. Distinct prefixes in those coordinates require different remainders modulo $G$.

Subtract (5) and use $`f\le uH_G+E_G(u)`$. This yields $`S_u\ge B_u-O(d+E_G(u))`$. Together with (4) and (2) this proves (3).

## A single slope through saturation

Let $`h_N`$ be the least log Mahler measure of a nontorsion unit of degree at most $N$. Suppose $`s<2h_N`$. There is exactly one nontorsion irreducible factor of $G$, with multiplicity one, since each would contribute at least $`h_N`$ and $`H_G<s`$. It is marked, meaning that it vanishes at $x$ modulo $p$. Every divisor in $`D_u`$ must contain it. Therefore $`H_F=H_G`$ for every such divisor. Jensen and the trial $G$ give

~~~math
              0\le D_u-\min(P,uH_G)\le E_G(u).
~~~

Write $`Z=2S-S_{2N}`$. We claim

~~~math
 \boxed{\displaystyle
   \sup_{u\ge0}|S_u-\min(P,uH_G)|
       \ll Y
       \ll Z.}                    \tag{6}
~~~

Indeed $`P/H_G\asymp N/s`$, so (2)–(3) give the first bound up to $`\lceil P/H_G\rceil`$ starting at $N+k+1$. Thereafter monotonicity and the upper bound $P$ suffice. Up to $N+k$ the [lifted upper estimate (7)](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) gives $`S_u\le uH_G+O(Y)`$. For $u\le N$ apply this also to $N-u$ and use $`S\le S_u+S_{N-u}`$. On $[N,N+k]$ use $`S_u\ge S`$ and $k\ll Y$. Finally $`0<Y\ll Z\le S`$ by (2) and monotonicity of the counts. This proves the second bound.

To estimate the slope from the counts, use the first crossing of half the target log size. The first passage at $w$ has $`P/2\le S_w\le P/2+\ln2`$ since each new bit can at most double the count. By (6) and $Y=O(S)=o(P)$ as $s\to0$, $`wH_G=P/2+O(Y+1)`$ and $`|S_w/w-H_G|\ll Y/w`$. The two clipped lines of slopes $`H_G`$ and $`S_w/w`$ therefore differ by $O(Y)$ uniformly, by considering widths up to the later saturation point, which is $O(w)$. Thus the same bounds (6) hold with $`S_w/w`$ replacing $`H_G`$.

This is the optimal order of the error. In fact

~~~math
 \boxed{\displaystyle
      \frac{Z}{3}\le\inf_{b\ge0}\sup_{u\ge0}|S_u-\min(ub,P)|
            \le\sup_{u\ge0}|S_u-\min(u S_w/w,P)|\ll Z.}              \tag{7}
~~~

If $2Nb\ge P$, the discrepancy at $2N$ is at least $P-2S\ge Z$ for small $s$. Otherwise use $`Z=2(S_N-Nb)-(S_{2N}-2Nb)`$. In particular $Y\asymp Z$. A measurement at just the first two block lengths determines, up to absolute factors, how closely a line capped at $P$ can fit the whole sequence.

## From the Abel coefficients to every winner

Apply the [comparison (3) for the original counts](one-abel-sum-for-two-binary-counts-and-two-determinant-tests.md#four-interchangeable-inputs). In that notation put $`\delta_i=(\ln i)^3/i`$ and let $\mathcal E$ be the set of large $i$ with $`|V_i-L_i|>\delta_i`$. Then

~~~math
       |\mathcal E\cap[1,y]|\ll y/\ln(2y),
                       \qquad \sum_{i\in\mathcal E}\frac1i<\infty .
~~~

Indeed the count follows from the cumulative error bound and eventual monotonicity of $`\delta_i`$. For the series use $`1/i<|V_i-L_i|/(\ln i)^3`$ on the exceptional set and partial summation with the same cumulative error bound. Under failure $`h_N\to0`$ and the rounded minimum rate tends to zero. At $i\notin\mathcal E$, for the exact minimum $`s_{\min}`$ at $N=2^i$ we get

~~~math
      h_N\le s_{\min}\le
       \frac{(\ln 2)\lceil\log_2 C_i\rceil}{N}
                       \le h_N \exp(\delta_i) .
~~~

The first inequality is the [one-in-sixty-eight bound](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime). Thus any of the inputs in (1) has $`s\sim h_N`$ and $`Y\le N(s-h_N)=o(S)`$. Hence $`H_G\sim s`$, proving (1). At an exact winner the error in (1) is in fact $`O(S\delta_i)`$ on the same indices.

This proves the stated profile under failure. No bound here prevents the slope from going to zero. Establishing a uniform positive slope at the initial length remains open.
