# Bounded expansion or exponential growth at the original bit length

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, $q\ge1$ an integer and $x\in\mathbb F_p^\times$. Put $y=x^q$ and assume its order is at least $n$. Form the set of distinct ordinary binary readings

~~~math
 A=\left\{\sum_{j=0}^{n-1} b_j y^j:b_j\in\{0,1\}\right\},\qquad
 S=\ln|A|,\qquad \rho=S/n,\qquad t=\ln\frac{|A+xA|}{|A|}.
~~~

Assume $|A|^{68}\le 2^n$, that is, $\rho\le u=(\ln2)/68$. Write $H$ for log Mahler measure and $`H_*`$ for its infimum over nontorsion algebraic units. The [short word test](a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#the-dichotomy) required a prime with more than the cube of the word length in bits. Here the word uses the **entire** bit length. The stride can vary with the prime.

## The dichotomy at each fixed stride

For each fixed $q\ge1$ either

* $`qH_*<u`$ and, at every sufficiently large bit length, a positive proportion of primes admit an input with $t\le C_q$, or
* $`qH_*\ge u`$ and every input at sufficiently large bit length has $t\gg n/q$ with an absolute implied constant.

The question of proving divergence of $t$ at **one fixed stride** remains open. No numerical value of a positive gap is assumed in the quantitative implication below.

## A quantitative inverse theorem

There are absolute $c,C>0$ such that, for sufficiently large $n$, if

~~~math
                      t\lt c\min\{S,n/q\},                               \tag{1}
~~~

there are nontorsion algebraic units $\alpha,\beta$ reducing to $x,y$ at the same prime with

~~~math
 \boxed{\begin{aligned}
      \beta&=\alpha^q,\qquad
      \mathbb Q(\alpha)=\mathbb Q(\beta),\qquad
      d=[\mathbb Q(\beta):\mathbb Q]\le C t,
      \\ n qH(\alpha)&=nH(\beta)\le S-0.38d.
 \end{aligned}}                                                      \tag{2}
~~~

In particular $H(\alpha)<u/q$ strictly. There is also an exact lifting result for $y$ alone. When $t\le c n/\ln n$, there is a nontorsion unit reducing to $y$ at which **all** comparisons of words of length $n$ with digits $0,1,2$ agree with those in the field. This latter assertion needs no restriction on $qt$.

The expansion cost is positive since $1<|A|<p$. The key to (2) is a projection whose dimension $f$ is controlled by $t$. In each residue class its log count of different readings can be made smaller than $f/100$. Overlapping windows then supply a gain proportional to $f$ that absorbs the entire error.

For small enough $\rho$, (1) already implies (2) by [the proportional height estimate](a-height-bound-proportional-to-actual-dilate-expansion.md#simultaneous-roots-and-the-smallest-expansion), using its lift of $x$ (take $\alpha=\beta$ at $q=1$), (2) there and the measure bound $nH(\beta)+c_0d\ln(1/\rho)\le S$. Fix such an absolute cutoff $\rho_0>0$, and take $c$ sufficiently small depending on it. The projection argument below works for all $\rho\le u$. We use $\rho\ge\rho_0$ only when lifting the dilating scalar.

## First projection and the dimension bound

For width $w$ let $\Lambda_w$ be the kernel in $\mathbb Z^w$ of evaluation at $y$. For $s>0$ let $M_s(w)$ be the greatest-rank minimizer in

~~~math
 C_s(w)=\min_{M\subseteq\Lambda_w}
     \left(\ln\det M+s(w-\mathop{\rm rank}M)\right),
 \qquad D_s(w)=w-\mathop{\rm rank}M_s(w).
~~~

Determinants are Euclidean covolumes and $\det0=1$. We use the following [properties of the minimizing spans](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans).

* As $s$ increases the lattices are nested. Each orthogonal projection of $\Lambda_w$ off the minimizing span has all rank-$`j`$ sublattices of determinant at least $e^{sj}$.
* Once the minimizing lattice is nonzero, $D_s(w)$ is nonincreasing in $w$, since the next span contains the old span and its shift. Also $C_s(w+1)\le C_s(w)+s$ by padding.
* At an equality $D_s(w)=D_s(w+1)=f$ with nonzero minimizer and $C_s(w)<\ln p$, the minimizing lattice at $w$ consists of all the fitting multiples of one primitive integer polynomial $F$ of degree $f$, with $F(0)\ne0$ and $F(y)=0$. Indeed the sum of the span and its shift gains exactly one dimension. Saturation in the ambient integer lattice follows because the possible index divides $p$ and is smaller than $p$.

In particular starting at width $v$ with $D_s(v)<v$, the first such equality in codimension occurs at a width $w\le v+D_s(v)$. Its cost is at most $C_s(v)+sD_s(v)\le 2C_s(v)$. At every equality used below, $n\le w\le 2n$, $C_s(w)\le0.05 n$ and $1\le f\le0.002 n$. In this range $F$ can be taken monic with $|F(0)|=1$. Indeed

~~~math
                   (w-f)\ln M(F)\le\ln\det M_s(w)
~~~

by orthogonalizing successive shifts. At each step the residual is $F$ times a real monic polynomial, so its Euclidean coefficient norm is at least $M(F)$ by Parseval and Jensen. Thus $M(F)<2$, which gives both endpoint claims. Full rank would cost at least $\ln p$.

### How many remainders can one residue contain?

At such an equality with $s\ge10$, use the remainder ring $R=\mathbb Z[Y]/(F)$. In each modular fiber of length-$`n`$ words on the digits $0,1,2$, the log number of distinct remainders in $R$ is at most

~~~math
                         \epsilon_s=200ns e^{-2s}.                    \tag{4}
~~~

Pad to width $w$, subtract a fixed word of the fiber, and project off the minimizing span. Distinct remainders give distinct projections in the projected kernel. Their norms are at most $2\sqrt n$. After scaling by $e^{-s}$ the lattice has all subdeterminants at least one. As in the [Gaussian projection count](the-exact-stride-cutoff-for-one-affine-intersection-at-full-width.md#counting-the-exceptions-to-exact-lifting), the Gaussian mass at scale $(4\mathrm e s)^{-1/2}$ bounds the log count by

~~~math
          16\pi\mathrm e\,ns e^{-2s}-2n\ln(1-e^{-2s})\le\epsilon_s .
~~~

### Choosing the first threshold

Set $z=t/n$ and $s_1=\tfrac23\ln(1/z)$. For all sufficiently small $z$ we have $s_1\ge 10$, $\epsilon_{s_1}\le t/100$ and

~~~math
                           C_{s_1}(n)\le 0.02n.                       \tag{5}
~~~

For the last claim take $l=\lceil z^{-5/6}\rceil$. Plünnecke with base $xA$ and summand $A$ gives $\ln|lA|\le S+lt$, where $lA$ here denotes an iterated sum. The [finite alphabet estimate (6)](a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-error-for-smaller-alphabets) at scale $e^{s_1}$ gives

~~~math
            C_{s_1}(n)\le S+lt+C_1 n\exp(-c_1 l e^{-s_1}).
~~~

This proves (5) since $l e^{-s_1}\ge z^{-1/6}$ and $u<0.011$. Thus $D_{s_1}(n)\le0.002n$. At the first equality starting from $n$, write $w_1$ for the width and $f_1$ for the codimension. Its cost is at most $0.04n$.

### Deleting one block

At any equality as above with codimension $f$, divide $[0,n)$ into $k=\lfloor n/f\rfloor$ consecutive blocks of length at least $f$. Choose the lexicographically first binary representative of each reading in $A$, uniformly over the readings. Some block can be deleted leaving at least $\exp((1-1/k)S)$ different strings. This is Shearer's inequality on the block complements, or just the chain rule for entropy since dropping an earlier block can only increase later conditional entropies. The retained strings are distinct modulo $p$ as readings. Indeed each is the first representative on the retained sites for its own residue, by minimality before deletion.

Double each retained word and put arbitrary binary digits on the first $f$ sites of the deleted block, with zeros on the rest of that block. These ternary words have distinct remainders modulo $F$. Reducing in $R/2R$ first recovers the $f$ digits since $Y$ is a unit and any $f$ consecutive powers form a basis. Then equality of the doubled remainders would imply equality of the retained readings since $R$ is torsion free and reduces to the field at $y$.

By (4) and Plünnecke,

~~~math
    2t\ge\ln(|A+A|/|A|)\ge f\ln2-S/k-\epsilon_s
                    \ge (66\ln2/67) f-\epsilon_s .                    \tag{6}
~~~

Indeed $kf>n-f$ and $f\le n/68$. At $w_1$ this gives $f_1\le 3t$.

## Raising the threshold until the error is smaller than the dimension

Set $s=10^{-3}n/t$, larger than $s_1$ for sufficiently small $z$. Starting at $w_1$, the new codimension is at most $f_1$. The cost at $w_1$ increases by at most $s f_1$, and reaching the next equality at width $w\le w_1+f_1$ costs at most another $s f_1$. Thus

~~~math
                C_s(w)\le 0.046 n,\qquad f=D_s(w)\le f_1\le 3t .
~~~

If $f<n e^{-s/4}$, replace $s$ by $2s$ and again advance to the first equality in codimension starting at the current width. This increases the cost by at most $3sf$, since the new codimension at the current width is at most $f$ and the width increases by at most $f$. Repeat while the same test holds. Over the dyadic thresholds the total additional cost is bounded by $\sum_s 3ns e^{-s/4}<0.003 n$ for sufficiently small $z$ and the total width increase by $\sum_s n e^{-s/4}<0.01 n$. In particular the cost stays below $\ln p$, so the codimension remains positive and the procedure terminates. At the final equality we have

~~~math
       n e^{-s/4}\le f\le3t,\qquad C_s(w)\le0.049 n,\qquad
       \epsilon_s=200ns e^{-2s}\le f/100 .                            \tag{3}
~~~

Use $F$ and $R$ for this final equality. Every irreducible factor of $F$ vanishing at $y$ gives a nontorsion unit $\beta$. Indeed a cyclotomic factor of index $r$ vanishing there would imply $r\ge n$ since $y^r=1$. The initial minimizer $M_{s_1}(n)$ lies in this final span by inclusions. Its rows would be relations among the first $n$ distinct powers of a complex primitive $r$-th root. By zero padding to $r$, the [full cycle lower bound](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) gives log determinant per rank at least $(\ln2)/3$, contradicting (5).

At each such $\beta$ the log number of binary readings lies between $S$ and $S+\epsilon_s$ by (4). For $z$ sufficiently small,

~~~math
                   \epsilon_s/n=200s e^{-2s}\le \exp(-10^{-3}/z).
~~~

It follows that $H(\beta)\le\rho+\epsilon_s/n$. Indeed the [triangular Gaussian bound and the binary volume bound](a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#the-exact-cost-of-the-fixed-cutoff) apply with room to spare. In the notation there, $I(\tfrac12\ln(49/48))>u$. Choose $z$ small enough that even $u+\epsilon_s/n$ is strictly below this value. The collision estimate first gives $H(\beta)<\tfrac12\ln(49/48)$ and then the volume estimate bounds $nH(\beta)$ by the log count.

If $t\le c n/\ln n$ with sufficiently small $c$, then $\epsilon_s<\ln2$. Every ternary fiber has exactly one remainder when nonempty. Thus **all** binary and ternary comparisons agree between the field and each such $\beta$, by divisibility in one direction and reduction in the other. This exact lifting assertion for $y$ used only $t\le cn/\ln n$ and the original input hypotheses.

### Recovering more than the projection error by overlap

Let $B_j$ count the binary readings of length $j$ **in the full ring** $R$. We have $\ln B_n\le S+\epsilon_s$ by (4). Any $f$ consecutive powers of $Y$ give independent binary sums in $R$, since they form a basis. For $i,j\ge f$ we therefore have

~~~math
                      (3/2)^f B_{i+j-f}\le B_i B_j .
~~~

Here is the [mask splitting proof](../../research/lehmer-mahler-measure/bounded-degree-at-the-critical-binary-growth-rate.md#counting-the-ways-to-split-two-binary-masks). Fix a representative of each reading of the joined word, with bits $u$ on the overlap. Supply a second mask $v$ on those $f$ sites. Distribute the two bits at each shared site between the two windows in either order, counting one choice for equal bits. For each $v$ these give $2^{d_H(u,v)}$ distinct pairs of readings by independence on the overlap. A pair and $v$ recover the joined reading by subtraction. Summing over $v$ gives $3^f$ pairs per joined reading with multiplicity at most $2^f$, proving the inequality.

Iterate it on $j$ copies of the width-$`n`$ window. Evaluation at any of the allowed $\beta$ maps the ring readings onto its ordinary readings. By the same binary volume bound at this $\beta$,

~~~math
    \exp((f+j(n-f))H(\beta))\le B_{f+j(n-f)}
                \le (3/2)^f\big(B_n/(3/2)^f\big)^j .
~~~

Take logs, divide by $j$ and let $j$ tend to infinity. Since $H(\beta)<\tfrac12\ln(49/48)<0.011$,

~~~math
  S\ge nH(\beta)+f(\ln(3/2)-H(\beta))-\epsilon_s
     \ge nH(\beta)+0.38 f .
~~~

It is important to keep the entire remainder ring until this step. An irreducible factor alone could have degree much smaller than the dimension charged in (3).

## Lifting the dilating scalar

We now assume $\rho\ge\rho_0$. We use the determinant argument for [two copies of the same metric](the-height-of-a-dilate-from-the-loss-in-one-affine-intersection.md#two-copies-of-the-same-metric). Here the Euclidean quotient metric suffices. Only a rough height bound is needed before taking powers.

For $v\ge w$, equip $R$ with the Euclidean quotient metric on real coefficient vectors of length $v$ modulo the fitting multiples of $F$. Write $\pi:R\to\mathbb F_p$ for reduction, $I=\ker\pi$ and

~~~math
 J_a=\{(u_1,u_2)\in R^2:\pi u_1=a\pi u_2\},\qquad
 \mathcal F_v(L)=\max_{N\subseteq L}(-\ln\det_v N),\qquad
 D_v=-\ln\det_v R .
~~~

Use the orthogonal direct sum metric on copies of $R$. At $w$, $I$ is exactly the projected kernel in (4), so $\mathcal F_w(I)=0$. Also

~~~math
    \mathcal F_v(R)=D_v,\qquad
    D_w\le0.049n,\qquad 0\le D_{w+2f}-D_w\le f .                        \tag{7}
~~~

Indeed any primitive sublattice of $R$ has quotient generated by images of the coordinate vectors of length at most one, so that quotient has determinant at most one. Moreover $D_v$ equals the log covolume of the first $v-f$ shifts of $F$ by orthogonal projection of the ambient unimodular lattice. The increments are nonnegative and nonincreasing, by monicity and successive orthogonalization. Hence the increase over $2f$ steps is at most $2fD_w/(w-f)$. The identity and multiplication by $Y$ are contractions from width $v$ to $v+1$ by padding or shifting a representative. By singular values the increase of $\mathcal F_v(I)$ is at most the increase of $D_v$.

### A large intersection supplies a rational module

Consider every nonzero $a$ with $t(a)=\ln(|A+aA|/|A|)\le S/2$. By symmetry and averaging, some translate of $aA$ intersects $A$ in at least $\exp(S/2)$ points. Choose one pair of binary words for each of those points and subtract a fixed pair. Their remainders in $J_a$ are distinct, of norm at most $\sqrt{2n}$ at width $w$. Consequently

~~~math
              \mathcal F_w(J_a)\ge S/2-O(f\ln(\mathrm e n/f))>0 .       \tag{8}
~~~

For details, put $r=\sqrt{n/f}$. Each point contributes at least $e^{-2\pi f}$ to the Gaussian mass at scale $r$. At scale one the log mass is at most $\mathcal F_w(J_a)+O(f)$ by the [Gaussian lattice comparison](all-ideals-at-a-single-slow-binary-word.md#passing-from-remainders-to-distinct-readings). Poisson summation transfers that comparison from a fixed small scale to one at an extra cost $O(f)$, and bounds the further increase by $2f\ln r$. This gives (8) since $f\le3t$ and we can take $c$ sufficiently small compared to $\rho_0$.

Choose greatest-rank maximizing lattices $N_v\subseteq J_a$. By the two contractions, $N_v+YN_v\subseteq N_{v+1}$, by the same orthogonal quotient comparison as for the minimizing spans. At some $v$ from $w$ through $w+2f$ the rank stops increasing. Then $N=N_v$ spans a rational module over $\mathbb Q[Y]/(F)$. It contains $(u_a,v_a)$ with $\pi v_a\ne0$. Indeed otherwise $N\subseteq I\oplus I$, which would put $N_w$ in $I\oplus I$ in contradiction to (8). The functional $\mathcal F$ is additive on orthogonal direct sums, as seen by splitting a sublattice into the kernel and image of the first coordinate projection.

### The common factor and its height

For these modules the [common factor argument (11)](the-height-of-a-dilate-from-the-loss-in-one-affine-intersection.md#one-factor-for-all-the-graphs) applies verbatim. To verify its size hypothesis, each $N$ and each sum of two such lattices sharing the first copy has determinant at most one at width $w+2f$. For the sum, project off the span of the first lattice, using the quotient bound at the second lattice's chosen width and then contraction. The saturation index is therefore at most $\exp(3D_{w+2f})<p$ by (7). Thus ranks survive reduction. The ideals where the rational spans meet the first copy are generated by monic divisors of $F$. Their sets of irreducible factors vanishing at $y$ are nonempty and nested, since incomparable sets would decrease the degree of the pairwise lcm under reduction and change an intersection dimension.

Choose $\beta$ from a factor of the smallest set. For every indicated $a$ and every $(u_1,u_2)\in N$,

~~~math
                  u_1(\beta)=b_a u_2(\beta),\qquad
                  b_a=u_a(\beta)/v_a(\beta).
~~~

Indeed $(v_a u_1-u_a u_2,0)$ belongs to the rational module. Each $b_a$ reduces to $a$. The [determinant polynomial inequality (12)](the-height-of-a-dilate-from-the-loss-in-one-affine-intersection.md#a-determinant-polynomial-that-pays-for-the-height) gives, with $h$ absolute logarithmic Weil height,

~~~math
          d h(b_a)\le D_v+\mathcal F_v(I)+O(f)+\ln\det_v N
                       \le 0.06 n.                                    \tag{9}
~~~

Here $d=\deg\beta\le f$. The inequality uses just the common metric in the two copies, the bound $\mathcal F_v(R)=D_v$, and the rational module and graph properties. In particular it allows repeated factors of $F$. The numerical bound follows from (7), $\det_v N\le1$ and $f\le3cn$ for sufficiently small $c$.

### Dividing by the number of powers

Take $k=\lfloor S/(2t)\rfloor$. Ruzsa's triangle inequality and central symmetry give $t(x^i)\le it\le S/2$ for $1\le i\le k$. All lifts above use the same prime since their denominators are nonzero at $y$. As in the [repeated powers argument](a-height-bound-proportional-to-actual-dilate-expansion.md#repeated-powers), (9) forces $b_{x^i}=b_x^i$ for every such $i$. A nonzero difference at any multiplication step would give $\ln p\le 0.18n+d\ln2$ by the numerator ideal bound. Hence

~~~math
        d h(b_x)\le 0.06n/k\le 0.24t/\rho_0 .
~~~

Since $x^q=y$, a nonzero $b_x^q-\beta$ would similarly imply

~~~math
        \ln p\le (0.24/\rho_0)qt+H(\beta)+d\ln2 ,
~~~

impossible under (1) for sufficiently small $c$. Thus $\alpha=b_x$ is a $q$-th root of $\beta$ in its field. It generates that field and is a unit since $\beta$ is. This completes the proof of (2).

## Realizing bounded expansion at the original length

Suppose $`qH_*<u`$. Choose a nontorsion unit $\alpha$ of smallest degree $d$ with $H(\alpha)<u/q$. Then $\beta=\alpha^q$ generates the same field. Otherwise the relative norm of $\alpha$ to $\mathbb Q(\beta)$ would be a nontorsion unit of smaller degree and no larger log measure, by grouping conjugates. Put $H=H(\beta)=qH(\alpha)<u$.

For the binary set $A_n$ at $\beta$, the [count at a varying algebraic unit (2)](the-degree-detected-by-expansion-at-one-stride.md#counting-at-a-varying-algebraic-unit) gives

~~~math
     \ln|A_n|=nH+O_\beta(\ln(2n)),\qquad
     \ln(|A_n+\alpha A_n|/|A_n|)\ll d\ln(2d).
~~~

In every sufficiently large bit length $n$, a positive proportion of primes have a degree-one prime in this fixed field by the [prime ideal theorem](a-positive-proportion-of-root-degrees-in-the-same-prime-field.md#a-common-set-of-primes). Reduce at any such prime. No two distinct readings in $A_n$ coalesce, since the log absolute norm of a nonzero difference is at most $d\ln n+nH<\ln p$. The same holds for $\beta^j-1$ with $1\le j<n$, giving the order condition. The mixed sum can only shrink. This realizes (1) with bounded $t$ at the original bit length for all sufficiently large $n$. The same proof works for any smaller positive fixed cutoff in place of $u$.

## Consequences for fixed and varying strides

For $`qH_*\ge u`$, (2) is impossible. The [all-prime binary lower bound](the-full-small-measure-constant-for-binary-sums-at-every-prime.md) gives $`S\ge n\min(H_*,10^{-14}/144)`$, so $S\gg n/q$ with an absolute constant in this case. Thus $t\gg n/q$.

Together with the construction these prove the fixed-stride dichotomy. The same inverse theorem gives **unconditionally**, for all sufficiently large $q$,

~~~math
 \boxed{\displaystyle
          t\gg\min\{S,n/q,\exp(c_2 q^{1/3}\ln q)\}.}                  \tag{10}
~~~

Indeed under (1) we have $H(\alpha)<u/q$ by (2). The [Dobrowolski degree estimate](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs) forces $\ln d\gg q^{1/3}\ln q$. Now use $d\le Ct$. In particular $|A+xA|/|A|$ diverges uniformly for $q\to\infty$ with $q=o(n)$, since $S\ge\ln n$ by the order assumption. For $q\ge C_2(\ln n/\ln\ln n)^3$ with sufficiently large $C_2$, we have $t\gg\min(S,n/q)$.

For fixed $q$, failure of divergence would force a single pair of algebraic units along a subsequence. Indeed bounded $t$ gives bounded degree in (2) since (1) eventually holds, and the coefficients of the monic minimal polynomials are bounded by $2^d e^u$ by (2). This is exactly the possibility that moving strides do not rule out.
