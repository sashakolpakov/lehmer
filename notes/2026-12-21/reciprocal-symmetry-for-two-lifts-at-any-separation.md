# Reciprocal symmetry for two lifts at any separation

## Two norms for an arbitrary separation

Use the [finite rank test](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#a-finite-count-in-one-prime-cycle) at any sufficiently large width $n$. Write $G$ for the selected monic polynomial of degree $D$, $P$ for its irreducible factor vanishing at $x$ modulo the chosen prime and $\alpha$ for a root of $P$. Put

~~~math
 \mathcal O=\mathbb Z[X]/(G),\qquad
 \rho:\mathcal O\to R=\mathbb Z[\alpha],\qquad
 d=\deg P,\quad H=\ln M(P),\quad h=\ln M(G),\quad
 t=t_n,\quad Y=n(t-h).
~~~

Here $t_n$ is the minimum log volume per fitting shift. Multiplication by $X$ is invertible. Use the Euclidean quotient norm $`\|\cdot\|_m`$ on the real algebra from words of width $m\ge n$. Write $`z^*`$ for the automorphism given by replacing $X$ by $X^{-1}$, or $\alpha$ by $\alpha^{-1}$ in the field. We verify below that these are well defined.

For $b\in\mathbb Q(\alpha)$ with $`bb^*=1`$, put

~~~math
 \mathcal H_R(b)=\ln[R:R\cap b^{-1}R]
              +\sum_{\sigma:\mathbb Q(\alpha)\to\mathbb C}
                                \ln^+|\sigma(b)|.
~~~

This includes the denominator in the power order. It is at least the usual absolute logarithmic height times $d$. Indeed put $I_j=R\cap b^{-j}R$. The intersection of $R,b^{-1}R,\ldots,b^{-j}R$ has index at most $[R:I_1]^j$ by multiplying by $b^{i-1}$ at step $i$. Thus $[R:I_j]\le[R:I_1]^j$. In the maximal order $\mathcal R$ the corresponding index is the $`j`$th power of the norm of the denominator ideal of $b$, by the prime ideal valuations. This is at most $[\mathcal R:R][R:I_j]$. Take $`j`$th roots and let $j$ grow.

**Theorem.** For integers $L\ge0$ count pairs $u,v\in\mathcal O$ satisfying

~~~math
  \rho(v)=b\rho(u),\qquad
  \max\big\{\|u\|_n,\|v\|_n,\|X^L u\|_n,\|X^L v\|_n\big\}\le C\sqrt D
~~~

with $C\ge1$. Then uniformly in $L$ and $b$,

~~~math
 \boxed{\displaystyle
      \ln\#\{(u,v)\}\le
        (nt-Lh-\mathcal H_R(b))_+ + O(D\ln(2C)).}                   \tag{1}
~~~

The main term uses $nt$ before the height subtraction for $L=0$ and $Y$ for $L=n$. In particular $b=\alpha^l$ gives $\mathcal H_R(b)=lH$ for every integer $l\ge0$, with **no upper bound on the separation**. If $P$ has multiplicity $a$ in $G$, in this last case we may subtract a further $(a-1)H\min(L,l)$ inside the positive part.

The comparison is made in the full order of $G$, even though the equation is imposed only at $P$. Reversing and swapping the two entries gives the same quotient norm on the two sides of a graph. This permits an exterior power estimate without an angle loss from passing to $P$.

## The logarithmic shift

Let $Z=A$ denote the [set of compatible visits](a-convex-body-for-every-shift-at-every-width.md#a-subset-in-the-same-prime-cycle), or let $Z=W$ be the original visits $W_n(n)$. Use $S=\ln|Z|$, $r(Z)=\lceil S/\ln2\rceil$ and $\gamma(Z)=S^{-1}\ln(|Z+x^{r(Z)}Z|/|Z|)$ as in the [single shift test](one-shift-determined-by-the-size-of-the-set.md#a-single-sum-of-two-sets). Put

~~~math
               B_A=Y,\qquad B_W=n(t-H).
~~~

For every sufficiently large width and every tie choice,

~~~math
 \boxed{\displaystyle
 \begin{aligned}
           \gamma(A)&\gg H+d/\ln|A|,
           \\ \gamma(W)&\gg H+d/\ln|W|
                &&\text{if }G/P\text{ is cyclotomic or constant}.
 \end{aligned}}                                                     \tag{2}
~~~

For $A$ we allow **any number** of noncyclotomic factors and any multiplicities. More precisely along $t\to0$, for either set and every $0\le r\le n$ whenever $S\sim B_Z$, or at $r=r(Z)$ without that restriction,

~~~math
        \ln\frac{|Z+x^r Z|}{|Z|}
              \ge (1-o(1))\min\{S,rH S/B_Z\}.                        \tag{3}
~~~

For $A$, $S/B_A\to1$ always in this limit. For $W$ the same holds if $G/P$ is cyclotomic or constant. For all $1\le r\le n$ without any restriction on $S/B_Z$ the lower bound $(1-o(1)) S/\lceil B_Z/(rH)\rceil$ holds. When $G/P$ is cyclotomic or constant the [several dilations estimate](the-height-of-several-dilations-in-the-prescribed-shift-test.md#the-gain-for-the-actual-visits) also gives (3) by testing the single factor with its own shift volume. Here the bound for $A$ does not require control of that volume. The factor $H$ in (2) can still tend to zero, so this does not give uniform positive growth.

## The invariant lattice of pairs

Every irreducible factor of $G$ is reciprocal up to sign. Here is a short check using only the bound $h\le t<0.17$ for large $n$ from the [full fitting argument](the-full-fitting-lattice-at-twice-the-minimum.md#quotients-and-binary-relations). For an irreducible factor $Q$ with $Q(0)=\pm1$, let $`Q^*`$ be its reciprocal normalized to be monic. If these differ, $`Q/Q^*`$ starts at 1 with first nonconstant Taylor coefficient a nonzero integer at some index $k$. Multiply by a finite Blaschke product $B$ canceling the poles inside the unit disk, so $|B(0)|=1/M(Q)$. Both $B$ and $`BQ/Q^*`$ are bounded by one on the disk, by their boundary moduli and cancellation of any common boundary zeros. Their coefficients at $k$ have absolute value at most $1-|B(0)|^2$ each. Indeed average over rotations by the $`k`$th roots of unity and use Schwarz–Pick in the variable $z^k$. But their difference at $k$ has modulus at least $|B(0)|$, impossible for $|B(0)|\ge e^{-0.17}$. Consequently the reciprocal automorphism preserves every rational ideal of the algebra.

In $\mathcal O^2$ let $\mathcal L$ be the lattice subject to $\rho(v)=b\rho(u)$. On each copy of $\mathcal O$ take the metric

~~~math
           |z|_m^2=\|z\|_m^2+\|X^L z\|_m^2
~~~

and on the pair take the orthogonal sum. Let $J_m$ be a greatest-rank minimum determinant sublattice of $\mathcal L$ for this metric, allowing the zero lattice with determinant one. Such a minimizer exists by discreteness of exterior powers and is saturated. It is unique and

~~~math
                       J_m+X J_m\subseteq J_{m+1}.
~~~

Indeed each orthogonal quotient of a minimizing lattice by a primitive sublattice has determinant at most one by testing the kernel. Every positive-rank sublattice in the orthogonal projection of $\mathcal L$ off a greatest-rank minimizer has determinant strictly above one, by lifting. Thus any contraction from one metric to the next preserving the lattice must send its minimizer into the next minimizing span, by projecting the image and testing the quotient by the kernel. This proves uniqueness by the identity in the same metric. Both padding and shifting contract from $m$ to $m+1$. This is the [invariant sublattice argument](a-lower-bound-for-sums-of-shifted-full-orbits.md#a-minimizing-sublattice-becomes-an-ideal) on a lattice of pairs.

Take $n\le w\le n+2D$ at which consecutive ranks agree and write $J=J_w$. Its rational span $U$ is invariant under multiplication by $X$. Moreover the isometry

~~~math
                (u,v)\mapsto (X^{w-1-L}v^*,X^{w-1-L}u^*)
~~~

preserves $\mathcal L$ since $`bb^*=1`$, so it preserves $J$. Indeed reversal of a length $w$ word induces $`z\mapsto X^{w-1}z^*`$ and preserves the quotient metric. The given transformation therefore interchanges the two norm tests as well as the entries.

The projections of $U$ onto the two entries are ideals over $\mathbb Q$, exchanged by this isometry, hence identical since all ideals are reciprocal. The same applies to the two coordinate kernels, the spaces of $u$ with $(u,0)\in U$ and of $v$ with $(0,v)\in U$. Denote their integral lattices, obtained by intersecting the common rational spaces with $\mathcal O$, by $I$ for the projections and $N$ for the kernels. Write

~~~math
                I=F\mathcal O,\qquad N=F'\mathcal O,\qquad
                F\mid F'\mid G,\qquad P\mid F'.
~~~

These identities follow by lifting each ideal to $\mathbb Q[X]$ and using monic division. In particular $N\subseteq I$, and the second kernel of $J$ itself is $N$ by saturation. The first projection $I_0$ of $J$ may have finite index in $I$.

## The graph and its determinant

Modulo the two copies of $N$ the space $U$ is the graph of an automorphism $T$ on the rational space of $I/N$. Use the orthogonal quotient of $|\cdot|_w$ on this space. Writing $s_j$ for the singular values of $T$ in this one metric,

~~~math
            \det J=\det I\,\det N\,[I:I_0]
                                   \prod_j\sqrt{1+s_j^2}.             \tag{4}
~~~

Indeed project off the second kernel first. Over a first coordinate in $I_0$ the second coordinate is then uniquely prescribed by $T$ on the quotient. The volume multiplier of this graph on the first projection is the displayed product, since the map is zero on the first kernel. All determinants in (4) use the metric at $w$.

If $P\nmid F$, then $\rho(I)=F(\alpha)R$ and $\rho(I_0)\subseteq F(\alpha)(R\cap b^{-1}R)$, because both projections lie in $I$. Thus the index in (4) pays the denominator in $\mathcal H_R(b)$. Also $T$ induces multiplication by $b$ on the quotient given by $\rho$, so its eigenvalues include all $\sigma(b)$ with multiplicity. The product in (4) is at least the product of all eigenvalue moduli exceeding one. This follows by bounding the spectral radius of the corresponding exterior power by its operator norm. Hence the last two factors together are at least $\exp(\mathcal H_R(b))$.

For any monic divisor $Q$ of $G$ let $\ell_Q(w)$ be the log volume of its fitting shifts, with $\ell_1(w)=0$, and put $H_Q=\ln M(Q)$. In the single norm $`\|\cdot\|_w`$, the determinant of $Q\mathcal O$ is $\exp(\ell_Q(w)-\ell_G(w))$ by taking the orthogonal quotient modulo $Q$. In $|\cdot|_w$ the same exterior power argument for $X^L$ yields

~~~math
     \ln\det(Q\mathcal O)\ge
          \ell_Q(w)-\ell_G(w)+L(h-H_Q).                               \tag{5}
~~~

Indeed the characteristic polynomial of $X$ on this ideal is $G/Q$. By concavity $\ell_G(w)\le (w-D)t\le nt+Dt$. For $Q$ having a nontorsion root, $\ell_Q(w)\ge\ell_Q(n)\ge(n-\deg Q)t$, by the fitting minimum. Thus $\ln\det N\ge-2Dt+L(h-H_{F'})$, and if $F$ has a nontorsion root then $\ln\det I\ge-2Dt$ also. Otherwise $H_F=0$, $P\nmid F$ and $\ln\det I\ge-nt-Dt+Lh$. Together these give

~~~math
          \ln\det J\ge -(nt-Lh-\mathcal H_R(b))_+-O(D).
~~~

For the refinement at $b=\alpha^l$, only the case $H_F=0$ needs checking. Write $a'$ for the multiplicity of $P$ in $F'$, so $1\le a'\le a$. The space of $I/N$ is the cyclic $\mathbb Q[X]$-module modulo $F'/F$, identified by dividing by $F$. Since $U$ is invariant, $T$ commutes with $X$ and acts by multiplication by one polynomial congruent to $X^l$ modulo $P$. On the component modulo $P^{a'}$ its eigenvalues are the $\sigma(\alpha^l)$ each repeated $a'$ times, by the filtration by powers of $P$. The graph therefore gains $a'lH$, and (5) for $N$ gains at least $L(a-a')H$. This gives the extra term asserted after (1).

Finally the minimum determinant at $n$ is at least $\det J$ since padding contracts. The [Gaussian estimate used for (6)](covering-the-orbit-body-by-rounding-one-relation.md#the-ranks-seen-by-different-digit-ranges) bounds the log count in the ball of radius $2C\sqrt D$ in the pair metric by the negative log minimum determinant plus $O(D\ln(2C))$. Explicitly, divide lengths by $C$, losing at most $2D\ln C$ on log determinants. In the rescaled lattice the dual of a minimum determinant sublattice and the orthogonal projection off it are weakly stable. Poisson summation in the first component and the weakly stable Gaussian bound in the two components give the estimate, since each point in the ball contributes at least $e^{-4\pi D}$. This proves (1).

## From pair counts to expansion

The [lift to the power order](covering-the-orbit-body-by-rounding-one-relation.md#complete-residue-systems-inside-the-actual-set) maps each $Z$ bijectively to a symmetric set $\widetilde Z\subset R$. For $0\le r\le n$ it preserves the cardinality of the sum tested in (3). For larger separations we only use sums in the power order.

For $l\ge0$ bound the number of representations of any element of $\widetilde Z+\alpha^l\widetilde Z$. Subtract a fixed representation and reverse one sign, obtaining pairs $z,\alpha^l z$ from the difference set. Each representation is determined by $z$.

* For $A$ choose lifts in $\mathcal O$ using compatible representatives for the four terms in the two differences. Use (1) with $L=n$, $b=\alpha^l$ and $C=40000$.
* For $W$ lift $z$ at time zero, and take the other difference at time $n$, where it represents $\alpha^{n+l}z$. This time apply (1) with $L=0$, $b=\alpha^{n+l}$ and the same $C$. The two choices of representatives are independent. The identification at time $n$ follows by applying the lift to each orbit before using the equation in the power order.

In either case the log multiplicity is at most $(B_Z-lH)_++O(D)$. Hence, writing $g_Z(l)=\ln|\widetilde Z+\alpha^l\widetilde Z|-S$, we have

~~~math
                 g_Z(l)\ge S-(B_Z-lH)_+-O(D).                       \tag{6}
~~~

For $A$ one may replace $lH$ by $lH+(a-1)H\min(n,l)$. For every integer $m\ge1$, $m g_Z(r)\ge g_Z(mr)$ by the [sumset triangle inequality](expansion-of-consecutive-trajectories-by-a-dilation-and-a-shift.md#a-bound-on-the-multiplication-matrix) on consecutive dilates in the power order.

Along $t\to0$ we have $D=o(Y)$ by the [cube root bound](a-cube-root-bound-for-the-degree-of-a-near-minimizer.md#a-bound-with-the-actual-error-in-the-minimum). The [compatible set size](a-convex-body-for-every-shift-at-every-width.md#a-subset-in-the-same-prime-cycle) gives $\ln|A|\sim Y$, so $D=o(S)$ for both sets. Also $S\le B_Z+O(D)$ by the multiplicity bound preceding (6) applied to the zero sum at $l=0$, whose multiplicity is $|Z|$. If $B_Z=Y$ these bounds give $S\sim B_Z$.

To check (3), if $rH\ge B_Z$ use (6) directly, and $r=0$ is immediate. Otherwise for $B_Z\sim S$ one may take $m=\lfloor B_Z/(rH)\rfloor$ so $mrH>B_Z/2$ or equality holds. Then $g_Z(mr)\ge mrH-o(S)$, proving (3) in that case.

Without comparing $B_Z$ with $S$, take $m=\lceil B_Z/(rH)\rceil$ for $r>0$. This gives $g_Z(r)\ge (S-O(D))/m$. In particular at $r=r(Z)$ we have $rH/B_Z=O(t)=o(1)$, proving (3) there too. These arguments prove the asserted relative bounds with all indicated uniformities.

To finish (2), the [complete residue systems and addition bound (3)](one-shift-determined-by-the-size-of-the-set.md#a-lower-bound-from-addition-alone) give $\gamma(Z)\gg d/S$ independently of the heights. Along $t\to0$, (3) supplies the other term under the hypotheses of (2). If the limiting minimum is positive then eventually $G/P$ must be cyclotomic or constant, because each noncyclotomic factor has height at least that limit. In this case [the fitting comparison (8)–(9)](one-shift-determined-by-the-size-of-the-set.md#when-there-is-a-single-noncyclotomic-factor) gives $H+d/S\ll\gamma(Z)+1/\ln(n/D)$. The last term tends to zero while $H$ is bounded below by the positive limit, so it can be absorbed. This proves (2).
