# An Abel degree cutoff from the first small binary subset count

A new polynomial of degree $d$ contributes at least $d/2$ to the difference of two values of an explicit generating function. This holds however late its binary subset count first falls below the target. Consequently, a uniform upper bound $C$ on these differences leaves only degrees through $\lfloor2C\rfloor$ to examine. The bound is proved below for a class of unbounded ordinary degree. For the full class it remains open.

## A series computed by finite integer tests

Fix a rational $1<\lambda<e^{1/5}$. Take monic irreducible integer polynomials $P$ of nontorsion units for which the positive exponents of the nonzero coefficients have gcd one. Call this last condition primitive under substitution. For a root $\alpha$ of $P$, let $K_n(P)$ count the distinct sums of subsets of $1,\alpha,\ldots,\alpha^{n-1}$. It can be calculated by polynomial remainders. Write $h(P)=\inf_{n\ge1}n^{-1}\log K_n(P)$. Block concatenation makes $\log K_n(P)$ subadditive, so $h(P)$ is also its limiting rate.

At $j=0,1,2,\ldots$, use width $n=2^j$. Let $a_j$ be the sum of the degrees of the polynomials that **first** satisfy $K_n(P)<\lambda^n$ at this dyadic width. If $\lambda=u/v$, the comparison is the integer test $v^n K_n(P)<u^n$. It persists at all subsequent dyadic widths by $K_{2n}\le K_n^2$. A polynomial enters at some stage exactly when $h(P)<\log\lambda$.

For any polynomial passing at width $n$, the first $m=\lceil n\log_2\lambda\rceil$ positions already contain a collision, since $K_n(P)<\lambda^n\le2^m$. On stripping the initial monomial, the difference of those two words gives a nonzero polynomial of degree less than $m$ with coefficients in $`\{-1,0,1\}`$ and nonzero constant term. Factor all such polynomials, deduplicate, test the gcd and the counts, and discard earlier entries. This enumerates the entire coefficient, with $d<n\log_2\lambda$ for every passing degree. The sum of the distinct factor degrees is at most the sum of the input degrees, so $a_j\le n3^n$.

Define the ordinary generating function and its samples by

~~~math
 G_\lambda(z)=\sum_{j\ge0}a_j z^{4^j},\qquad
 r_j=2^{-1/4^j},\qquad
 D_j=G_\lambda(r_j)-G_\lambda(r_j^2).
~~~

Squaring the width in the exponent ensures absolute convergence on $|z|<1$ by the elementary bound above. At every fixed interior radius that same majorant gives a computable truncation error. Nonnegative coefficients give the real boundary value

~~~math
 G_\lambda(1^-)=\sum_{P:\,h(P)<\log\lambda}\deg P
                 \quad\text{in }\mathbb Z_{\ge0}\cup\{\infty\}.       \tag{1}
~~~

Every summand in (1) comes with a distinct partner $P^-(T)=(-1)^dP(-T)$. Complementing the bits in odd positions translates the subset sums at $-\alpha$ onto those at $\alpha$. Thus the partner has the same first width. Equality of the polynomials in odd degree would contradict the nonzero constant term, and equality in even degree would make all exponents even.

## What one bound on the radial differences buys

If $P$ first passes at $j$, then its sign pair accounts for $2d$ in $a_j$. At $r_j$ the sampled monomial $z^{4^j}$ has value $1/2$, and at $r_j^2$ it has value $1/4$. Every other term has nonnegative difference. Therefore

~~~math
                       D_j\ge a_j/4\ge d/2.                            \tag{2}
~~~

Each sample also admits a uniform finite approximation. Keep only stages $i\le2j+1$. Every omitted width $n=2^i$ is at least $4\cdot4^j$, so $3^n r_j^{n^2}\le(3/16)^n$. The total omitted from $D_j$ lies between zero and $\sum_{n\ge4}n/5^n=17/2000<1/100$. The retained terms are real algebraic numbers and use exact integer subset counts. At a fixed scale this gives a finite check with an absolute error independent of the scale.

Suppose $D_j\le C$ for all $j\ge J$, with specified $C\ge0$ and integer $J\ge1$. Every polynomial in (1) then has degree at most

~~~math
 D=\max\left(\lfloor2C\rfloor,
              \ \lceil 2^{J-1}\log_2\lambda\rceil-1\right).             \tag{3}
~~~

One may replace the second entry by the actual largest degree in the finite prefix, taking zero if it is empty. An independent bound $G_\lambda(1^-)\le C'$ gives the stronger cutoff $\lfloor C'/2\rfloor$, since the total includes both partners. This latter bound needs no rate of approach to the boundary.

For the resulting finite calculation, enumerate monic noncyclotomic irreducible unit polynomials of degrees $d\le D$ with coefficient magnitudes at most $\lambda\binom di$ in position $i$. Take the minimum of $\lambda$ and the Mahler measures of this finite list. It is strictly greater than one. Indeed the embedding box gives $h(P)\le\log M(P)$. For any nontorsion input of measure below $\lambda$, remove its maximal substitution $P(T)=Q(T^b)$. The irreducible $Q$ has the same measure because the $`b`$th roots of each conjugate contribute precisely its original Mahler factor. Thus $Q$ occurs in (1) and its coefficients satisfy the indicated bounds. The finite minimum is a lower bound in every degree. [Embedding-box and native lower estimates](a-finite-degree-calculation-for-the-density-of-prime-root-indices.md)

There is a qualitative dichotomy even if the onset of an estimate is unknown. Either $G_\lambda$ is a polynomial and $D_j\to0$, or $\limsup_j D_j=\infty$. To prove it, the native bound $h(P)\ge(1-M(P)^{-2})/2$ bounds $M(P)$ on the entire passing list. Hence only finitely many entrants have any given bounded degree. Infinitely many entrants must have unbounded degrees, so (2) applies at arbitrarily late first widths. In that case the integer series has radius one, since it converges on the disk and has infinitely many positive integer coefficients. It is nonrational because its coefficient sequence has arbitrarily long zero blocks followed by a nonzero term, which precludes an eventual constant-coefficient recurrence. The Pólya–Carlson theorem then makes the unit circle a natural boundary. [Pólya–Carlson theorem](https://people.math.ethz.ch/~airibar/Polya_Carlson.pdf)

This also explains how a proved Wilf-style recurrence would yield a number. Let $c_k=[z^k]G_\lambda$. Suppose $\sum_{i=0}^s p_i(k)c_{k+i}=0$ for all $k\ge k_0$, with specified polynomial coefficients, $s\ge1$ and $p_s\ne0$. Choose $j$ with $4^j+1\ge k_0$, $4^j+1$ beyond the integer zeros of $p_s$, and $3\cdot4^j-1\ge s$. The coefficients at $4^j+1,\ldots,4^{j+1}-1$ vanish by construction. The recurrence forces all subsequent coefficients to vanish too. The remaining first widths are at most $2^j$, giving the explicit strict degree bound $d<2^j\log_2\lambda$.

## A logarithmic improvement would suffice for the full problem

For the purpose of proving a positive gap, the differences may even grow without bound. Keep just one pair of largest degree at each first width. More precisely let $d_i$ be the largest degree entering at width $2^i$, taking zero for an empty stage, and put

~~~math
 B_\lambda(z)=\sum_{i\ge0}2d_i z^{4^i},\qquad
 T_j=B_\lambda(r_j)-B_\lambda(r_j^2).
~~~

At $n=2^j$ there is an unconditional upper bound $T_j<2n\log_2\lambda$. Indeed $d_i<2^i\log_2\lambda$ for a nonempty stage. Through $i=j$ the kernel $u(1-u)$ is at most $1/4$, so this part is less than $n\log_2\lambda$. Above $j$, the rest is bounded by $2n\log_2\lambda\sum_{t\ge1}2^t 2^{-4^t}$. This series is at most $\sum_{t\ge1}2^{-2t}=1/3$, using $4^t\ge3t$. The diagonal still gives $T_j\ge d_j/2$.

Write $s=\log\lambda$. Suppose $P$ has $H=\log M(P)<s$, so its primitive-under-substitution polynomial of the same measure eventually enters. Write $d$ for that polynomial's degree, $n=2^j$ for its first width. Since $K_1=2$, we have $j\ge1$. At the preceding width the subset count was at least $\lambda^{n/2}$. In degree $d$, the embedding-box bound is $K_m\le(6m)^d e^{mH}$. In each real coordinate or real and imaginary component, partition the interval of radius $m\max(1,|\alpha_i|)^m$ into cells of length at most $1/2$. Two distinct algebraic integers in one cell would have nonzero absolute norm less than one. Counting the cells, with a complex embedding counted in two real dimensions, proves the bound. At $m=n/2$ we obtain

~~~math
           (s-H)n/2\le d\log(3n),\qquad
           \frac{\log(3n)}{n}T_j\ge\frac{s-H}{4}.                    \tag{5}
~~~

Thus an estimate $`T_j\le c\,2^j/\log(3\cdot2^j)`$ for all $j\ge J$, with a specified $c<s/4$, leaves a finite calculation for the unrestricted measure problem. Every input with $H<s-4c$ has a primitive polynomial entering before $J$. Factor the signed polynomials through that finite prefix and take the minimum of their nontorsion measures and $e^{s-4c}$, taking the latter when the prefix is empty. This is a uniform gap. A qualitative little-oh bound $T_j=o(2^j/j)$ gives existence of a gap even without an effective onset. Conversely, failure of every uniform gap forces $\limsup_j 2^{-j}\log(3\cdot2^j)T_j\ge s/4$. Take inputs with $H\to0$. Their first stages tend to infinity because every prefix contains only finitely many primitive polynomials. Estimate (5) is the logarithmic saving still needed over the proved $O_\lambda(2^j)$ bound. It does not require a bound on how many polynomials can first appear at one stage.

A volume estimate doubles the admissible asymptotic constant. At a first entry we have $d<n\log_2\lambda<n/2=m$. In the integral power basis of $\mathbb Z[\alpha]$, append the $d$ basis vectors to the $m$ power vectors. The zonotope of the resulting columns contains a translate of the unit basis cube at every endpoint, with disjoint interiors. Its volume is the sum of the absolute determinants of its $d$-column submatrices, by the zonotope volume formula. To bound a minor, change to all conjugate coordinates. Each row of this minor has Euclidean norm at most $\sqrt d\max(1,|\alpha_i|)^m$, since every exponent in it is below $m$. Changing coordinates multiplies the absolute determinant by $\sqrt{|\mathrm{disc}(P)|}\ge1$. Hadamard's inequality consequently gives

~~~math
 K_m(P)\le {m+d\choose d}\,d^{d/2}e^{mH}
             \le \left(\frac{en}{\sqrt d}\right)^d e^{mH}.
~~~

The function $u\log(en/\sqrt u)$ increases for $0<u\le n$. Put $v=\log(3n)$ and suppose $T_j\le cn/v$ with $c>0$. For $v\ge2c$, insert $d\le2T_j\le2cn/v$ in this increasing function. Failure at the preceding width yields

~~~math
             s-H\le 2c\left(1+
                 \frac{\log(v/(2c))+2-\log3}{v}\right).                \tag{6}
~~~

For any $0<c<s/2$ and $0<H_0<s-2c$, the right side is below $s-H_0$ from an effective stage onwards. The correction tends to zero and decreases once $\log(v/(2c))+2-\log3>1$. Compute through that stage and the specified onset of the radial bound. The resulting finite prefix contains a representative of every measure below $e^{H_0}$. In particular, failure of a uniform gap forces $\limsup_j 2^{-j}\log(3\cdot2^j)T_j\ge s/2$ for every such $\lambda$.

## Testing a finite set of growth targets together

Testing the same polynomial at several bases increases the admissible constant in (6). Take finitely many rational $\lambda_i$ in the stated range and put $s_i=\log\lambda_i$, $s_{\min}=\min_i s_i$. On the circle $\mathbb R/\mathbb Z$, let $\delta$ be the length of the largest gap between the points $\log_2(s_i)\bmod1$. Suppose, from specified starting stages, that

~~~math
       T_j(\lambda_i)\le c\,s_i\frac{2^j}{\log(3\cdot2^j)}
              \quad\text{for every }i,\qquad 0\lt c<2^{-\delta}.          \tag{7}
~~~

Here the argument of $T_j$ specifies the base in its generating function. For every $0<H_0<s_{\min}(1-c2^\delta)$, a computable finite degree list now contains a representative of every nontrivial measure with $\log M\le H_0$.

Indeed let $P$ be primitive under substitution with $H\le H_0$. It first enters at a width $n_i=2^{j_i}$ for each base. Earlier stages than the given onsets already have finite degree cutoffs. For the other stages set $x_i=n_i/d$. The zonotope inequality above and $d\le 2T_{j_i}(\lambda_i)$ imply

~~~math
 (s_i-H)x_i\le\log d+2\log x_i+2,\qquad
 \frac{d\log d}{n_i}\le 2c s_i.
~~~

The first bound gives $x_i=O(\log d)$ effectively, uniformly on this finite list. For example choose $X_0$ with $2\log x+2\le(s_{\min}-H_0)x/2$ for all $x\ge X_0$. Then $x_i\le\max(X_0,2\log d/(s_{\min}-H_0))$. Consequently $d\log d/n_i$ is also at least $s_i(1-H_0/s_{\min})/(1+e_d)$, where one may take

~~~math
 e_d=\frac{2+2\log\max(X_0,2\log d/(s_{\min}-H_0))}{\log d}.
~~~

All the numbers $\log_2(d\log d/n_i)$ have **exactly the same fractional part**, since the $n_i$ are powers of two. Thus the phases $\log_2(s_i)\bmod1$ all lie on an arc of length at most $\log_2(2c(1+e_d)/(1-H_0/s_{\min}))$, whenever these interval constraints are consistent. For all sufficiently large $d$ this length is strictly less than $1-\delta$, by (7). That is impossible since the complement of such an arc would be an empty interval longer than the largest gap. The bound on $e_d$ tends effectively to zero, so the contradiction starts at a computable degree. Taking the finite minimum below that degree as in (3) gives the gap.

For example take $\lambda_1=2049/2048$ and $\lambda_2=1449/1448$. The elementary estimates $1/(k+1)<\log(1+1/k)<1/k$ give $7/5<s_2/s_1<10/7$. Hence both $s_2/s_1$ and $2s_1/s_2$ are less than $10/7$, giving $2^{-\delta}>7/10$. At these two rational bases the coefficient $c=2/3$ in (7) would suffice, for instance with $H_0=s_1/22$. More generally a sufficiently fine finite set of phases permits any preassigned $c<1$. This improves the single-base coefficient $1/2$. The logarithmic saving in (7) remains unproved.

## A computed boundary value and the unrestricted alternatives

At $\lambda=59/50$ restrict first to units of stable degree at most 55, where stable degree means the least degree of a positive power. In this class (1) is **exactly 20**. The two polynomials are the signed degree-ten polynomials for Lehmer's number $\tau$. The uniform theta comparison at $M\ge1.188$ gives $h(P)\ge\log(1.1878)>\log(59/50)$. Below $1.188$ the stable-degree classification and the substitution condition leave just those two. They satisfy $h(P)\le\log\tau<\log(59/50)$. [Theta comparison and stable-degree classification](which-degrees-can-change-the-tail-of-the-minimum-subset-sum-series.md) · [Mossinghoff, Rhin and Wu, underlying degree census](https://doi.org/10.1080/10586458.2008.10128872)

The restricted series is the single monomial $20z^{4^{15}}$. The following bounds first put its index between 13 and 15. At $m=92$ the finite rank calculation gives $`K_m(\tau)\ge4\,420\,845\,441\,176`$. For $n>m$, the real binary sums on the last $n-m$ positions, before multiplication by $\tau^m$, have gaps at most one. Starting at zero, greedily select points at distance strictly greater than $t=(1-\tau^{-m})/(\tau-1)$ from the last selection. The distance to the next selection is at most $t+1$, and the last is within $t$ of the maximum. This gives at least $(\tau^{n-m}-1)/\tau$ selections because the span is $(\tau^{n-m}-1)/(\tau-1)$ and $t+1\le\tau/(\tau-1)$. The corresponding copies of the first $m$ sums are disjoint. At $n=4096$, rational cross-multiplication gives

~~~math
 4\,420\,845\,441\,176\left((117628/100000)^{4004}-1\right)
   >(117629/100000)(59/50)^{4096}.
~~~

The two bounds $117628/100000<\tau<117629/100000$ and dyadic persistence therefore exclude all stages through $j=12$. At $n=2^{15}$, the neutral-embedding volume estimate gives $K_n(\tau)\le C(n+0.7)^8(117629/100000)^n$ with the explicit $C<1$. Now $(n+0.7)^8<2^{128}$, whereas $\lambda/(117629/100000)>1+1/320$ and $(1+1/320)^{240}>2$ by its first three binomial terms. The growth factor to the power $n$ therefore exceeds $2^{136}$. This proves the upper endpoint. The [lower bound at width 16384](the-exact-first-width-series-through-stable-degree-55.md) now excludes every earlier dyadic width, giving the exact monomial stated above. [Width-92 rank count and real-gap packing](when-lehmer-subset-sums-become-fewer-than-plastic-subset-sums.md) · [Explicit volume estimate](when-lehmer-subset-sums-become-fewer-than-plastic-subset-sums.md#an-upper-bound-from-lattice-volume-in-the-neutral-embeddings)

No ordinary-degree or width tail remains in this class. In the unrestricted class the boundary value at this same base is either 20 or at least 132, because every additional sign pair has degree at least 56 in each member.

At $\lambda=2049/2048$ the first 85 coefficients $a_0,\ldots,a_{84}$ are zero. The all-width estimate covers $2^{84}<2.16\cdot10^{25}$ positions. Every potential entrant also has $d>2.75\cdot10^{19}$. Through that degree $H=\log M>1/2000$, giving $h(P)\ge(1-e^{-2H})/2>1/2002>\log\lambda$. Consequently the unrestricted boundary value is either zero or strictly greater than $5.5\cdot10^{19}$. In particular, the single estimate

~~~math
                 D_j\le1.375\cdot10^{19}\qquad(j\ge85)               \tag{4}
~~~

would imply $M\ge2049/2048$ in all degrees by (2), with no remaining polynomial enumeration. Alternatively, the weaker target $T_j\le (\log\lambda)2^j/[8\log(3\cdot2^j)]$ for $j\ge85$ would give $M\ge\sqrt{2049/2048}$, since the prefix in (5) is empty. Uniform boundedness of the $D_j$ by any finite constant would already imply some positive gap. Both upper bounds on the unrestricted tail remain open. [Degree and width estimates with their integer certificate](a-uniform-binary-width-from-paired-conjugates-and-radial-volumes.md)

## The same total degree in finite cyclic groups

Take integer $w\to\infty$, the two largest primes $q,r\le w/\log\log w$, and all primes $p\in(e^{w^2},2e^{w^2}]$. For each residue $x=y^q=z^r$ of order at least $w$ with $K_w(y),K_w(z)<\lambda^w$, the finite catalogue assigns a unique irreducible polynomial to $x$. Give $x$ weight equal to the polynomial's degree when it is primitive under substitution, and zero otherwise. Sum the weights over distinct $x$ at each prime. **The mean of this sum over primes tends to (1)**, including when that limit is infinite.

Indeed, at each width the weighted fixed-root formula gives the sum of the degrees of the primitive catalogue members up to an additive error tending to zero. Each catalogue member passes a short binary count at some width, hence belongs to (1). Conversely a fixed polynomial in (1) passes at every sufficiently large width, since its strict asymptotic rate is below $\log\lambda$. All the lane lengths at $q,r$ tend to infinity, so this polynomial occurs in every sufficiently late catalogue. If the set in (1) is finite this accounts for it simultaneously. If it is infinite, applying the argument to any fixed finite subset proves divergence. [Exact catalogue at each prime](the-exact-minimum-at-the-two-moving-prime-indices.md) · [Weighted prime mean, equations (5) and (7)](the-prime-distribution-of-common-values-at-the-two-moving-indices.md)
