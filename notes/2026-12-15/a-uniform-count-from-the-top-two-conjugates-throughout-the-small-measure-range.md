# Binary sums from the two largest conjugate moduli throughout the small-measure range

Let $x$ be a nontorsion reciprocal algebraic unit of degree $d$ with $M(x)<1.177$. Order its conjugate moduli as $R_1\ge R_2\ge\cdots$, counting the two members of a nonreal pair separately, and set $m=R_1R_2$. Let $Y_n(x)$ count the distinct sums $\sum_{j=0}^{n-1}b_jx^j$ with binary digits $b_j$.

**Theorem.** For each fixed $k>0$ there is an effective $D_k$ such that

~~~math
                 Y_n(x)>2^{d/2} n^k (R_1R_2)^n
                 \qquad (d\ge D_k,\ n>18d).
~~~

For $k=10$ one can take $D_{10}=2^{4000}$. More precisely, for $d\ge2^{4000}$ and $n>18d$,

~~~math
          Y_n(x)> 2^{-3000}d^{-484}
               \left(\frac{6}{m^5}\right)^d m^n n^{10}.
~~~

## Short filters at all exterior radii

For a real polynomial $Q$ with $Q(0)=1$ write $L(Q)=\sum_{j\ge1}|[z^j]Q|$. We construct a filter of degree at most twelve with $L(Q)<1.952$ for any conjugation-closed list consisting of one or two noncontracting conjugates. The filter contains the factor $p(z)=\prod_{\rm list}(1-gz)$ and an extra factor $1-z$, $1+z$ or $1+z^2$ in the quotient by $p$. Reflection $z\mapsto-z$ preserves coefficient norms and reflects the seed phases.

For a positive real singleton $u$, use $Q=(1-uz)(1+z)$. Its tail is $2u-1<1.354$. For real $u,v$ of opposite signs take $Q=p(1+z^2)$. With $b=|uv|$ and $a=u+v$, we have $|a|\le b-1$ since $|u|,|v|\ge1$. Thus $L(Q)=2|a|+|1-b|+b\le4b-3<1.708$.

For two positive real roots or a complete nonreal pair, reflect as necessary to arrange nonnegative trace. Write $p=1-az+bz^2$ with $a\ge0$, $1\le b\le b_0=1.177$, and put $\lambda=\sqrt{b/b_0}$. Scaling both selected conjugates up by $1/\lambda$ gives $p_0(z)=p(z/\lambda)$. For the nonreal pair its trace after scaling is at most $2\sqrt{b_0}<2.17$. The rational quadratic certificate on $b=b_0$ provides $Q_0(0)=1$, $p_0(1+z)\mid Q_0$, $\deg Q_0\le 11$ and $L(Q_0)<1.9$ across this entire trace interval. For two positive real roots at product $b_0$, use the equal-sign real-pair filter with phase $-1$. It gives the same divisibility, $\deg Q_0\le12$, and $L(Q_0)<1.952$. [Quadratic rational certificate](verify_quadratic_binary_rounding.py) · [Real-pair filters](short-binary-rounding-filters-for-a-real-expanding-pair.md)

Put $F(z)=Q_0(\lambda z)$. Since $Q_0(-1)=0$, the triangle inequality term by term gives

~~~math
 L(F)+|F(-1)|\le
 \sum_{j\ge1}|[z^j]Q_0|\,\big(\lambda^j+1-\lambda^j\big)=L(Q_0).
~~~

Here $p$ divides $F$, and $`p(-1)=1+a+b=\|p\|_1`$. Consequently

~~~math
             Q(z)=F(z)+\frac{F(-1)}{p(-1)}\,z\,p(z)
~~~

has constant term one, has degree at most twelve, is divisible by $p$, vanishes at $-1$, and satisfies $L(Q)\le L(F)+|F(-1)|<1.952$. Since $p(-1)>0$, the quotient also vanishes at $-1$. This covers the entire closed radial range, including coalescing boundary parameters.

## Counting the prefixes and suffixes

Fix an even $j\ge2k$. For a closed strong list as above with product of moduli $V$, the filter can be enlarged to include $j$ distinct additional noncontracting conjugates. Briefly, for the seed factor $B=1-\sigma z^h$ with $h=1$ or $2$, put $D_N=N^{-1}\sum_{v=1}^N(\sigma z^h)^v$. Multiplication by $(1-D_N)^{j/h}$ adds a factor $B^{j/h}$ and changes the polynomial in coefficient norm by at most $78(2^{j/h}-1)/N$, using $`\|BD_N\|_1=2/N`$ and $`\|Q/B\|_1<39`$. Keep the complementary quotient fixed and move the $j$ linear seed factors to the selected conjugates. Polynomial continuity gives a common admissible perturbation radius, since the quotient norm is at most $3(1+\deg(Q(1-D_N)^{j/h}))^j$ once $N$ is sufficiently large. Baker–Masser angular discrepancy and the radial bound from $M<1.177$ put arbitrarily many conjugates in the required arc and annulus as $d$ grows. Reciprocity selects noncontracting representatives. All degree thresholds, filter lengths and margins are effective and uniform for fixed $j$. [Detailed conjugate selection and the twenty-root constants](explicit-high-degree-cutoff-from-twenty-additional-conjugates.md) · [Baker–Masser, Theorem 1.10](https://doi.org/10.1093/imrn/rnac197)

Put $\ell=5d$. The five successive power bases on the first $\ell$ positions give at least $6^d$ distinct full-field prefixes by the independent-sublist bound. Write $s\le j+2$ for the dimension of the strong and additional conjugates, $A$ for multiplication by $T$ in their monic polynomial quotient, and $v$ for the unit vector corresponding to the constant one. In inverse monomial coordinates every normalized difference between two signed prefixes has magnitude at most

~~~math
                 B_d=2^{s+1}\binom{\ell+s}{s}.
~~~

Indeed, after applying $A^{-\ell}$ it is a sum of $A^{-i}v$, $1\le i\le\ell$, with coefficients of magnitude at most two. Each vector has maximum norm at most $2^s\binom{i+s-1}{s-1}$. [Power bases and independent sublists](binary-subset-sum-minima-through-width-48.md#excluding-all-degrees-above-eight) · [Inverse-power and rounding estimates](uniform-binary-rounding-and-volume-for-companion-blocks.md#a-polynomial-cost-at-every-filter-length-for-exterior-roots)

At suffix width $n-\ell$, choose a maximal family of signed endpoints at pairwise maximum-norm distances greater than $B_d$, choosing one suffix word for each. Every projected endpoint is within $B_d$ of a chosen point. The continuous suffix zonotope for inputs bounded by the filter margin $\delta$ is covered by cubes of radius $B_d+E_-$ at these selected points, where the inverse-basis rounding estimate bounds $E_-$ independently of $d$ and $n$. Different suffixes cannot cancel normalized prefix differences. For a fixed suffix, all $6^d$ distinct full-field prefixes remain distinct. The affine equivalence of the two digit alphabets now gives

~~~math
 Y_n(x)\ge c_j\,d^{-(j+2)^2}
         \left(\frac{6}{V^5}\right)^d V^n n^j
~~~

for $d$ sufficiently large and $n>18d$. To see the factors explicitly, divide the zonotope volume by $(2(B_d+E_-))^s$, with $B_d+E_-\le C_j d^s$. The last terms in the strong geometric sums of the volume bound contribute at least $V^{n-\ell-2s}$. The remaining $j$ sums each contribute at least $(n-\ell)/(2s)$, since $n-\ell>n/2$ and $d$ is sufficiently large. The factor $V^{-2s}$ is bounded below using $V\le1.177$. [Volume from each root](uniform-binary-rounding-and-volume-for-companion-blocks.md#the-volume-contributed-by-each-root)

## The two largest moduli

By reciprocity there are at least two noncontracting conjugates when $d\ge4$. If a closed pair gives $m$, use $V=m$ in the preceding estimate. This includes any tie at the largest modulus attained by a nonreal pair. If only one root has modulus greater than one, it is real and its singleton gives $V=m$.

The remaining case consists of a real root of modulus $u$ and a nonreal pair of modulus $r>1$ with $m=ur$. Apply the prefix and filter estimate to the real singleton with the $j$ extra dimensions. For the three strictly expanding conjugates together set $V=ur^2$. Their dimension is three and $V^3\le M(x)^3<2$. The mixed-volume binary packing theorem therefore supplies at least $c V^{n-\ell}$ suffix words, whose projected differences avoid every normalized earlier binary difference. The constant $c$ can be taken as $1/250000$ by the dimension-three bound in that theorem. Appending these suffixes to $6^d$ distinct prefixes gives $Y_n(x)\ge c(6/V^5)^d V^n$. Taking the geometric mean with the real-singleton estimate replaces $u$ and $ur^2$ by $ur=m$ in **both** exponential factors and supplies $n^{j/2}$. [Mixed-volume packing and compatibility with unrestricted earlier words](../../research/lehmer-mahler-measure/mixed-volumes-and-independent-blocks-of-binary-powers.md#packing-words-and-keeping-the-whole-first-basis)

In all cases $6/m^5>2$ since $m\le M(x)<1.177$ and $1.177^5<3$. For fixed $j$ the factor $2^{d/2}$ absorbs the uniform constant and the power $d^{-(j+2)^2}$ once $d$ is sufficiently large. This proves the first assertion.

For $j=20$ the filters throughout this note meet the hypotheses of the explicit twenty-root construction at $d\ge2^{4000}$. It gives $\delta>1/64$, $s\le22$, $E_-<2^{1035}<d$ and $B_d+E_-<2^{90}d^{22}$. The prefix and volume estimate for the strong list consequently has coefficient greater than $2^{-3000}d^{-484}$. For the mixed triple $c=1/250000$ exceeds this coefficient, so the geometric mean retains it. This proves the second displayed bound. Finally $3000+484\log_2d<d/2$ throughout $d\ge2^{4000}$, giving the claimed $D_{10}$. [Explicit prefix packing and constants](explicit-high-degree-cutoff-from-twenty-additional-conjugates.md#keeping-the-contribution-from-the-first-five-power-bases)

## Varying the number of power bases

Let $j=2\lceil k\rceil$ and $B_k=(j+2)^2$. For all sufficiently large $d$, all $n\ge2d$, and every integer $1\le q\le n/(2d)$ there is a common $c_k>0$ such that

~~~math
       Y_n(x)\ge c_k\,n^k(1+qd)^{-B_k}m^n
                    \left(\frac{1+q}{m^q}\right)^d .
~~~

Indeed the independent-sublist estimate on the first $\ell=qd$ positions gives $(1+q)^d$ distinct endpoints. The normalized prefix radius is now at most $2^{s+1}\binom{qd+s}{s}$, so the covering loss is at most a constant times $(1+qd)^{s^2}$. The suffix has width $n-qd\ge n/2$. Each planted list consequently gives $(1+q)^d V^{n-qd}$ times the same polynomial factors as before. In the mixed case take the same geometric mean with the unrestricted-prefix triple packing, which gives at least $c(1+q)^d(ur^2)^{n-qd}$. All constants are independent of $q$.

For the given nontorsion reciprocal unit $m>1$ by Kronecker's theorem and $R_2\ge1$. Put $w=\min(n/(2d),1/\log m)$ and choose $q=\lfloor w\rfloor$. Since $1+q>w$ and $m^q\le e$, the factor raised to the degree is bounded below by

~~~math
                       \left(\frac{w}{e}\right)^d .
~~~

This retains a growing factor per degree whenever both $n/d$ and $1/\log m$ grow. The power $(1+qd)^{-B_k}$ in the bound above still applies.
