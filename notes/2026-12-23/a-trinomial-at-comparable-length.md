# A trinomial at comparable length

## A test on the original words

Take any sufficiently large integer $n$. For a monic integral polynomial $P$ of positive degree with constant coefficient $\pm1$, let $S$ be the log number of binary remainders in $n$ places. Suppose $s=S/n$ is sufficiently small. Use the [ordinary lattice minimum](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#a-bound-for-one-recurrence) at $u=\ln\sqrt2$. Write $G$ for the primitive gcd of its rows with positive leading coefficient, $k$ for its codimension and $`X=S-nH_G`$, where $`H_F=\ln M(F)`$ denotes log Mahler measure. Thus $P\mid G$, $G$ is monic with unit constant term, $`0\le H_G\le s`$, and $\deg G\le k\ll X$.

Use the following pairs of integers and trinomials,

~~~math
        3n/4\le N\le n,\quad n/4\le m\le n/3,\quad
        N\equiv m\equiv1\pmod3,\qquad B_{N,m}(T)=1+T^m+T^N .
~~~

For any monic $P\mid F\mid G$ define

~~~math
   L_F(N,m)=\ln\#\left\{\sum_{i=0}^{n-1}b_iT^i
                       \bmod (F,B_{N,m}): b_i\in\{0,1\}\right\},
             \qquad W_F=\max_{N,m} L_F(N,m)
~~~

in the integer polynomial ring. The input still has exactly $n$ binary positions.

**Theorem.** With $`d_F=\deg F`$, uniformly in the choice of divisor,

~~~math
   \boxed{\displaystyle W_F=nH_F+O(d_F+s^{1/20}X).}                   \tag{1}
~~~

One can restrict the maximum to $`n-C d_F\le N\le n`$ for an absolute constant $C$. There is no dyadic restriction. At an [ordinary minimum over nontorsion units](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial), $k\ll s^\rho X$ for some absolute $\rho>0$. Thus for some $\delta>0$,

~~~math
    S-W_G=X+O(s^\delta X),\qquad
    S-W_P=S-nH_P+O(s^\delta X).                                     \tag{2}
~~~

The [finite test at a winning multiplier](#the-test-at-a-winning-prime) can use the equality partition on the fixed digits $0,\ldots,8$, or just the binary partition if one factors an integer polynomial. First we prove that every trinomial quotient is filled to high precision in logarithms. Then we select trinomials whose determinants are large enough.

## Irreducibility and a bounded family of powers

Write $`B=B_{N,m}`$ and $`B^*(T)=T^N B(1/T)`$. They have no common root. Such a root $\zeta$ would satisfy $\zeta^{N-2m}=1$ and $\zeta^m$ would be a primitive cube root of unity. But $3\nmid N-2m$.

For completeness, if $`B=AB_1`$ is a monic integral factorization, replace $`B_1`$ by its coefficient reversal $`B_1^*`$. The new polynomial has unchanged absolute values on the circle. By Parseval its squared coefficient sum is three, and its value at one is three. Its extreme coefficients are nonzero, so it must be $1+T^j+T^N$. Equality of the squared absolute values gives $`\{j,N-j\}=\{m,N-m\}`$ by comparing nonconstant Fourier coefficients. Hence either $`B_1=B_1^*`$ or $`A=A^*`$. A nonconstant such factor would divide both $B$ and $`B^*`$, which proves irreducibility.

Let $U$ be multiplication by $T$ in the power basis modulo $B$. It is integral unimodular and

~~~math
                          \|U^i\|\le5\qquad(0\le i\lt N)                 \tag{3}
~~~

in Euclidean operator norm. Indeed multiplying a basis monomial by $T^i$ either stays within range or gives $T^{N+a}$ with $`0\le a<N`$. Replace it by $-T^a-T^{a+m}$. If $a+m\ge N$, the latter term is replaced by $T^{a+m-N}+T^{a+2m-N}$. Since $`2m<N`$, all terms now fit. For fixed $i$ each of these five output rules is a signed partial permutation matrix.

## The logarithmic cost of the finite quotient

The relation lattice in $N$ places is $\Lambda=F(U)\mathbb Z^N$, of determinant $`|\mathop{\mathrm{Res}}(F,B)|`$. It is full rank by irreducibility and $`d_F<N`$. We show that every rank-$`h`$ sublattice of its dual has determinant at least $c^h$ for an absolute $c>0$.

Choose a nonzero sublattice $\Gamma\subseteq\Lambda^\vee$ minimizing the determinant to the reciprocal rank and denote this minimum by $\tau$. Existence follows from discreteness of the exterior-power lattices. The map $U^{\mathsf T}$ preserves $\Lambda^\vee$ since $U\Lambda=\Lambda$. Adjoin $(U^{\mathsf T})^i\Gamma$ successively for $`0\le i<N`$ to the zero lattice. Whenever the rank increases by $h$, the determinant increases by a factor at most $(5\tau)^h$. Indeed the kernel in $\Gamma$ of the map followed by projection off the previous span has determinant at least $`\tau^{\mathrm{rank}\,\Gamma-h}`$. Its orthogonal quotient therefore has determinant at most $\tau^h$, and (3) bounds the volume expansion after projection. The new determinant is at most the previous one times that of the projected lattice, allowing for possible extra points in the previous span.

The resulting sum has full rank, since any nonzero rational vector generates the full rational space under $U^{\mathsf T}$ by irreducibility. Hence

~~~math
   (\det\Lambda)^{-1}\le(5\tau)^N,\qquad
         \ln\det\Lambda\le NH_F+d_F\ln3 .
~~~

The second inequality follows by evaluating $B$ at the roots of $F$. Since $`H_F\le H_G\le s`$ and $`d_F\ll ns`$, these inequalities give the desired absolute lower bound for $\tau$.

We claim uniformly at all the pairs,

~~~math
       0\le \ln|\mathop{\mathrm{Res}}(F,B)|-L_F(N,m)
                                      \ll s^{1/20}X .                 \tag{4}
~~~

It suffices for the lower count to keep the first $N$ digits. Write $`S_F(N)`$ for their binary log count before imposing $B$. The [full shift comparison](the-lattice-cost-above-the-fitted-measure.md#returning-to-the-full-shift-lattice) bounds the excess of the log covolume of the first $n$ shifts of $G$ above $`nH_G`$ by $O(X)$, using $`B_u(n)-nH_G\ll X`$ from the [binary estimate](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#the-early-lattice-and-the-error-scale). Thus by monotonicity of the excess and the [zonotope upper bound (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width),

~~~math
                     S_F(N)\le S_G(N)\le NH_G+O(X).
~~~

The ordinary optimizer at $P,N$ lies in the multiples of $G$ by nesting into the one at $P,n$. Thus it is also the greatest-rank optimizer at $F,N$ since $P\mid F\mid G$. Its fitted gcd is divisible by $G$. The rate $`s'=S_F(N)/N`$ is $O(s)$ and the fitted excess $X'$ at $F,N$ is $O(X)$.

Use the [zero-center estimate (2)](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#entropy-before-the-final-quotient) for $F,N$ with parameter $(s')^{-1/20}$. In the [final quotient calculation](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#raising-the-last-threshold) take the entire $\Lambda$ for the final lattice. It contains the early shift lattice because it contains all fitting multiples of $F$. Its projection off the early lattice has full rank in the projection space, and its dual is isometric to a sublattice of $\Lambda^\vee$. The lower bound $c$ just proved therefore supplies the fixed dual threshold in that calculation. There is no remaining orthogonal theta factor. Condition on the bit class modulo $\Lambda$ when using signs, since two sign words in the same bit class differ by an element of $2\Lambda$. The early sign projection determines the bit class by saturation of the early shift lattice. Thus the entropy lower bound is $\ln\det\Lambda-O((s')^{1/20}X')$. Counting all classes gives the other direction of (4).

## Averaging two exponents close to the desired width

Write $`d=d_F`$, $L=4096d$ and further restrict $n-L\le N\le n$. For small enough $s$, $L\le n/4$. There are at least $nL/192$ pairs for large $n$. At each root $\alpha$ of $F$, with multiplicities, normalize its factor by writing

~~~math
 \frac{|1+\alpha^m+\alpha^N|}{\max(1,|\alpha|)^N}
   = |1+z^a+z^b|,\qquad
 (z,a,b)=
 \begin{cases}
       (\alpha,m,N)& |\alpha|\le1,
       \\ (1/\alpha,N-m,N)&|\alpha|>1 .
 \end{cases}
~~~

For either choice the mapping to exponent pairs is one-to-one, $n/4\le a,b\le n$, and $b$ ranges in an interval of length $L$. For each root remove from consideration one pair minimizing the normalized factor at each fixed $a$, and one at each fixed $b$, using the original set of pairs for both operations. This removes at most $2nd$ pairs in total, leaving a set $\mathcal R$ of cardinality $\gg nL$.

We bound the sum over $\mathcal R$ and the roots of $`\ln^+(1/|1+z^a+z^b|)`$ by $O(nLd)$. For a fixed root and $t$ above a large absolute constant $`t_0`$, count the surviving pairs with factor at most $\epsilon=e^{-t}$. If even one pair qualifies then $`|z|^n`$ is bounded below by a positive absolute constant, since $`2|z|^{n/4}\ge1-\epsilon`$.

If $`n(1-|z|)>\sqrt\epsilon`$, compare any two qualifying pairs with the same $b$. The difference of the moduli $`|z|^a`$ is at most $2\epsilon$ and at least $`c|a-a'|(1-|z|)`$. Thus the diameter in $a$ is $O(n\sqrt\epsilon)$. Removing a minimizing pair at each fixed $b$ leaves at most $O(nL\sqrt\epsilon)$ pairs in this case, including when that diameter is below one.

Otherwise $`|z|^a,|z|^b=1+O(\sqrt\epsilon)`$. The points $z^a,z^b$ are within $C\sqrt\epsilon$ of the two different primitive cube roots of unity in some order. Indeed $`|1+z^a|=1+O(\sqrt\epsilon)`$ implies $\Re z^a=-1/2+O(\sqrt\epsilon)$, and the sum then determines $z^b$ up to the same error. At fixed $a$ the orientation is unique for large $`t_0`$.

Let $r$ be the least positive integer with $`|1-z^r|\le C_1 e^{-t/2}`$, using infinity if there is none. Choose $`C_1`$ sufficiently large. Within either orientation any two different $a$ values, or two different $b$ values, are separated by at least $r$, by subtraction and the lower bound on $`|z|^n`$. If $r>L$, there was at most one qualifying $b$ per $a$, already removed. Otherwise the number of pairs is

~~~math
                  O\big((1+n/r)(1+L/r)\big)=O(nL/r^2).
~~~

Those with $r>e^{t/8}$ thus cost $O(nL e^{-t/4})$. Both this bound and the radial bound integrate to $O(nL)$ per root.

## Short returns and shared roots

Call a finite return $r\le e^{t/8}$ active for the given root and $t$ if a pair still qualifies in the second case. An active return satisfies

~~~math
              0<|1-z^r|\le C_1e^{-t/2}\le c_2 r^{-3},                \tag{5}
~~~

with $`c_2`$ arbitrarily small by increasing $`t_0`$. Indeed if $z^r=1$, every $`r`$th root of unity distinct from a given cube root has distance at least $c/r$ from it by the spacing of angles of denominator $3r$. The two approximations to cube roots would then be exact. This contradicts the absence of unit-circle roots of $B$, since such a root of a real polynomial is also a root of the reversal.

For any fixed $z$, the different active $r$ as $t$ varies increase by factors at least two. Here are the details of the rational approximation. Write $`z=|z|e^{2\pi i\theta}`$ and let $p$ be the nearest integer to $r\theta$. Then

~~~math
     1-|z|^r\le c_2 r^{-3},\qquad
        |\theta-p/r|\ll c_2 r^{-4}.
~~~

The fraction $p/r$ must be reduced. If its denominator were $`h<r`$, put $l=r/h\ge2$. For $`0\le j<l`$, the two estimates give $`|1-z^{hj}|\ll c_2 r^{-3}`$ by comparison with the phase $e^{2\pi i p h j/r}=1$. Thus $`|1+z^h+\cdots+z^{(l-1)h}|\ge l/2\ge1`$, making $h$ a return at the same tolerance by factorization of $1-z^r$. This contradicts minimality. Two different reduced fractions with denominators $`r<r'<2r`$ differ by at least $1/(2r^2)$, which the approximation excludes for small $`c_2`$. Consequently, for the union $\mathcal D$ of all active denominators over all the roots,

~~~math
                      \sum_{r\in\mathcal D}1/r\le 2d .               \tag{6}
~~~

At each fixed $r$ remove from $F$ every irreducible factor dividing $T^r-1$, with its full multiplicity, obtaining $`F_r`$. The removed roots cannot be active by (5). All removed factors are cyclotomic, so $`H_{F_r}=H_F`$. The remaining resultant is a nonzero integer. Therefore

~~~math
   \sum_{\alpha:\ F_r(\alpha)=0} \ln^+\frac1{|1-z^r|}
       \le d\ln2+rH_F ,
~~~

counting multiplicities. This follows by taking logarithms of the normalized factors in the resultant and bounding every positive log by $\ln2$. By (5) the summed length in $t$ of the active sets at $r$ is $`O(d+rH_F)`$. Integrating the pair counts for active returns now costs at most

~~~math
       O\left(nL\sum_{r\in\mathcal D}
                      \frac{d+rH_F}{r^2}\right)=O(nLd)
~~~

by (6). The initial bounded interval of $t$ costs the same order. This proves the claimed average bound.

Some surviving pair therefore gives

~~~math
     \ln|\mathop{\mathrm{Res}}(F,B_{N,m})|
          \ge NH_F-O(d)\ge nH_F-O(d).
~~~

The upper bound $`nH_F+d\ln3`$ holds for every pair without restriction. Combining with (4) proves (1).

## The test at a winning prime

At any [binary winner](a-summable-doubling-bound-at-every-ordinary-minimum.md#the-finite-counts) $(p,x)$ at an $n^3$-bit prime, take the differences of distinct length-$`n`$ words on digits $0,\ldots,b$ giving the same reading at $x$. Regard the differences as integer polynomials and take their gcd over $\mathbb Q$, normalized to a primitive integral polynomial $F$ with positive leading coefficient. Use $`W_F`$ in the test. We show this works both for $b=n^2$ by a short basis argument and for the fixed choice $b=8$ by a covering theorem. Neither requires identifying the algebraic unit.

Indeed let $P$ be the lifted minimizing minimal polynomial. Every difference is divisible by $P$, since otherwise its nonzero resultant with $P$ would be divisible by $p$ but have log magnitude at most

~~~math
                     d_P\ln(n^3)+nH_P=O(n\ln n)<\ln p .
~~~

For $b=n^2$ the ordinary lattice minimizer $M$ at $P,n$ has a basis among the differences. Here are the details of the [short basis argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#extending-the-threshold-at-small-degree). Each rank-$`l`$ orthogonal quotient by a primitive sublattice has determinant at most $e^{ul}$ by testing its kernel at $u$. Minkowski's theorem on a cube gives a shortest nonzero vector of length at most $\sqrt n e^u$ in each successive quotient. Lift it to the original lattice and continue. Its primitive line ensures primitive partial spans. Reduce each new basis vector by the previous ones in reverse order, making its Gram–Schmidt coefficients at most $1/2$ in absolute value. Its squared length is at most $ne^{2u}(1+n/4)$, so each coordinate has magnitude below $n^2$ for large $n$.

For $b=8$, the lattice $M$ is generated by its vectors of supremum norm at most eight. Indeed the same quotient estimate says that every rank-$`l`$ sublattice of $M^\vee$ has determinant at least $e^{-ul}$. Apply [Letwin, Reis and Rothvoss, Corollary 4.2](https://hexagonmath.org/pdf/2612.01564v1#page=12) as in the [central section argument](the-doubling-cost-at-all-later-widths-and-alphabets.md#filling-the-inner-digit-box-for-five-or-more-copies). The centered product of normalized squared cosines on $[-\pi/2,\pi/2]^n$ gives directional Fisher information four in each unit direction. Smoothing the square root in an arbitrarily small enlargement and normalizing gives $4+o(1)$. Consequently the covering radius of $M$ in its span in supremum norm is at most $`\pi e^u<4.49`$. Join zero to any lattice vector by a segment. Open cubes of radius $4.49$ about the lattice points cover the segment, so there is a chain of overlapping cubes from the one at zero to the one at the endpoint. Consecutive centers differ by an integral vector of supremum norm below $8.98$, hence at most eight. Summing these differences proves the generation assertion.

For either choice every such generator vanishes at $x$ and can be split coordinatewise into a difference of two allowed words. Hence $P\mid F\mid G$ and (1) applies. The gcd and the maxima involve only finite integer operations, for instance by using a lattice basis in the power coordinates of each trinomial.

There is a third option using only the original binary partition. Take the primitive gcd of the binary word differences at equal readings and choose **any** irreducible nontorsion factor $Q$ of it, normalized to be monic. Such a factor exists since $P$ divides that gcd. A nonzero binary difference exists by $`s<\ln2`$, and after removing an initial power of $T$ its extreme coefficients are units. Thus $Q$ has integral coefficients and unit constant term. Every binary equality at $x$ persists at $Q$, so its binary log count is at most $S$. Equality follows from the [minimum over all nontorsion units](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial). Use this $Q$ as the minimizing polynomial in place of $P$, with its own $G$ and $X$, and take $F=Q$. This option uses integer polynomial factorization.

For the series specialize to $`n_i=2^i`$, put $`S_i=n_i s_i`$ for the ordinary minimum in logarithms and choose any winning input at each width. Use $`b_i=(S_i-W_{F_i})/S_i`$ for sufficiently large indices in the small-rate range, and $`b_i=0`$ elsewhere. Since $`H_P\le H_F\le H_G`$, the estimate (1) with $`d_F\le k`$ gives $`S-W_F\ge(1-O(s^\delta))X`$. The coefficients are therefore nonnegative for a sufficiently small cutoff. The error in replacing $`b_i`$ by $`1-H_{F_i}/s_i`$ on this range is absolutely summable, by $`X_i\ll n_i(s_i-s_{i+1})`$ and the [summation over the rate decreases](a-summable-doubling-bound-at-every-ordinary-minimum.md#the-summation-and-its-limit).

Uniform exponential growth is equivalent to boundedness of $`\sum_i b_i z^i`$ as $z\uparrow1$. Under failure $`s_i`$ decreases to zero and $`\sum_i X_i/S_i`$ diverges by the [previous-width comparison](a-summable-error-for-signed-cycles.md#the-series). This forces divergence here. With a positive limiting rate $h$, every fixed nontorsion unit polynomial $P$ satisfies $`H_P\ge h`$. Indeed [norm packing](../2026-12-22/from-the-first-covering-alphabet-to-a-summable-expansion-bound.md#interpolation-up-to-the-first-norm-obstruction) at a nontorsion root gives $`s_i\le H_P+O_P(\ln n_i/n_i)`$ for the minimum over units. Pass to the limit with $P$ fixed. If the small-rate range persists then $`H_G\le s_i<2h`$ eventually, so $G/P$ is cyclotomic and $`H_G=H_F=H_P`$. The two-block bound gives summability in this case. The boundedness of the series is still open.
