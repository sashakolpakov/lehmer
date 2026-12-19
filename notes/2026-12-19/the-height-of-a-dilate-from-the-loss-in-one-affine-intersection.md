# The height of a dilate from the loss in one affine intersection

At every prime, one field contains lifts of all dilates giving sufficiently large translated intersections. We bound the height of each lift by the loss in that intersection, with leading constant one. The common error is smaller than the loss in joining two blocks. In particular a congruence $a^k=y$ can be tested directly, charging $k$ times the loss at $a$. There is no test on the intermediate powers.

## The height bound

Let $p$ be an odd prime with $n=\lceil\log_2 p\rceil$. Take $1\le m\le n$ and $y\in\mathbb F_p^\times$ of order at least $m$. Put

~~~math
 \begin{aligned}
  B&=\left\{\sum_{i=0}^{m-1}b_i y^i:b_i\in\{0,1\}\right\},
   & S&=\ln|B|,\qquad \rho=S/m,
  \\ U(a)&=\max_z|B\cap(z+a\cdot B)|,
   & Q&=2S-\ln|B+y^m\cdot B|,
  \\ T&=\ln(1/\rho),
   & E&=\frac{\ln(2+T)}{1+T}.
 \end{aligned}
~~~

Here $0\le Q\le S$ and $a\cdot B$ is scalar multiplication. Take $\rho$ below a sufficiently small absolute constant. Use $H$ for log Mahler measure and $h_{\rm W}$ for absolute logarithmic Weil height. Thus $H(b)=[\mathbb Q(b):\mathbb Q]h_{\rm W}(b)$, including the leading coefficient in the measure of the primitive minimal polynomial.

**Theorem 1.** There are absolute $C,c>0$ and a nontorsion algebraic unit $\beta$ reducing to $y$, with field $K=\mathbb Q(\beta)$ and degree $d$, such that

~~~math
       mH(\beta)+c d T\le S,\qquad d\ll Q/T.                           \tag{1}
~~~

For every nonzero scalar with $\ln U(a)>C Q/T$ there is a lift $b_a\in K^\times$, reducing to $a$ at the **same** prime of the order, with

~~~math
        \boxed{\displaystyle
                 d h_{\rm W}(b_a)\le S-\ln U(a)+C E Q .}              \tag{2}
~~~

Reduction here is on a localization of $\mathbb Z[\beta]$ with denominators nonzero at $y$. In particular the lifts are distinct. The result also holds for the native set at any given nontorsion unit $\beta$ of sufficiently small binary rate, replacing $y$ by $\beta$ throughout and taking $a=b_a\in K^\times$.

For a check on the scale of (2), take a fixed unit of sufficiently small positive log measure, use the native set and take $a=\beta^j$ with $0\le j<m$. Then $d h_{\rm W}(a)=jH(\beta)$ and there is an intersection containing the entire shifted word of length $m-j$. The [binary support and embedding bounds](one-binary-set-and-the-least-common-multiple-of-all-successful-strides.md#realizing-all-the-intersections) give $S=mH(\beta)+O_\beta(\ln(2m))$ and $Q=O_\beta(\ln(2m))$. Thus for $j$ a fixed fraction of $m$ the leading term is attained up to $O_\beta(\ln(2m))$.

### A consequence for all strides on the same word

Let $H_D$ denote the least positive log measure of a nontorsion unit of degree at most $D$, with infinity for an empty class. Write $d_0=\lfloor C_0 Q/T\rfloor$ for a sufficiently large absolute $C_0$. For $k\ge2$ let $U_k$ be the largest $U(a)$ over $a^k=y$, or one if there is no such root.

**Theorem 2.** There is one positive integer $L$ with $L H_{d_0}<\rho$ such that for every $k\ge2$ not dividing $L$,

~~~math
 \boxed{\displaystyle
       \ln U_k\le\max\{C Q/T,\ S-(\ln p)/k+C E Q\}.}                  \tag{3}
~~~

The constant $C$ may increase by an absolute factor. In particular, count a stride whenever

~~~math
            \ln U_k>S/2,\qquad
                 k(S-\ln U_k+Q)\le \tfrac12\ln p .                   \tag{4}
~~~

Every such stride divides $L$. This holds at $m=n$, with the same allowed range of $\rho$ for all finite lists. The loss $Q$ in (4) only needs a second binary count.

To prove this from (2), observe that for $a^k=y$ either $b_a^k=\beta$ or

~~~math
           \ln p\le d h_{\rm W}(b_a^k-\beta)
                    \le k d h_{\rm W}(b_a)+H(\beta)+d\ln2 .          \tag{5}
~~~

Indeed the numerator ideal of the nonzero difference in the ring of integers is divisible by a prime above the reduction, of norm at least $p$. Such a prime exists by lying over, and all chosen denominators are units there. The log norm of the numerator is bounded by the height times $d$, by the product formula. The upper estimate follows from the triangle inequality at the archimedean places and the ultrametric inequality elsewhere. Use (1) to absorb the last two terms into $O(EQ)$.

Take all $k$ for which some lift in (2) satisfies $b_a^k=\beta$. Such a lift is a unit generating $K$, with log measure $H(\beta)/k$, so these $k$ are bounded. Let $L$ be their lcm, using one for an empty set. For a nonempty list choose one lift $b_k$ per stride and integers $c_k$ with $\sum c_k L/k=1$. Then $\gamma=\prod b_k^{c_k}$ satisfies $\gamma^L=\beta$. For the empty list take $\gamma=\beta$. Hence $L H_{d_0}\le H(\beta)<\rho$. This proves (3) and (4) after shrinking the absolute rate cutoff.

More generally a modular relation $\prod a_i^{v_i}=y^j$ among scalars covered by (2), with integral exponents of either sign, holds on the lifts whenever

~~~math
        \sum_i |v_i|(S-\ln U(a_i)+CEQ)
                    +|j|H(\beta)+d\ln2<\ln p .                       \tag{6}
~~~

Apply the same argument to the difference from one. This allows different losses on the individual factors.

## Choosing a small native model

In the modular case choose a nontorsion unit $\alpha$ reducing to $y$ with the **least** log binary count $S_0$ at width $m$. Such a choice exists and $S\le S_0\le2S$. Here are details for the upper bound. In the [high threshold construction](the-exact-stride-cutoff-for-one-affine-intersection-at-full-width.md#a-much-higher-threshold-on-all-classes) take just one list of length $m$, at $y$, so the class count there is one. The proof of (10) uses only the disjoint copies of the small-threshold minimizer and $m\le n$. It gives a nontorsion unit reducing to $y$ annihilating the rows of the high-threshold minimizer. In any modular fiber subtract a fixed binary word and project off this minimizer. Equal projections give equal native values. The [projection count](the-exact-stride-cutoff-for-one-affine-intersection-at-full-width.md#counting-the-exceptions-to-exact-lifting) bounds the number of native values there by $\exp(S e^{-t})$ with $t=T/(100\rho)$. This suffices, and the possible finite counts are integers. In the native case take $\alpha=\beta$ and $S_0=S$.

Use the [full gcd and two-block bounds](all-ideals-at-a-single-slow-binary-word.md#two-lattice-costs-in-one-metric) for $\alpha$ at width $m$. Write $F$ for that gcd, $f=\deg F$, $H_F=\ln M(F)$ and $X=S_0-mH_F$. If $Q_0$ denotes the native two-block loss at $\alpha$, they give

~~~math
     F(\alpha)=0,\quad F\text{ monic},\quad |F(0)|=1,\qquad
     f\ll X/T,\qquad 0\lt X\ll Q_0,\qquad E_F(m)\ll X,                   \tag{7}
~~~

where $E_F(u)$ is the log covolume of the first $u$ shifts minus $uH_F$. The two rates give comparable $T,E$.

We need the sharper comparison

~~~math
              S_0-S\ll EX,\qquad X\ll Q.                              \tag{8}
~~~

In the modular case apply the [ideal reduction estimate](all-ideals-at-a-single-slow-binary-word.md#the-contribution-of-an-invariant-subspace) to the kernel of evaluation at $y$ in $\mathbb Z[\alpha]$. The error in its proof through (6) is $O(EX)$, including the $O(f)$ Gaussian cost. It is only enlarged to $O(EQ_0)$ in the final statement. The minimum there is $S_0$. Indeed $\ln p>S_0$, and any monic divisor $G$ of $F$ vanishing at $y$ has a nontorsion irreducible factor vanishing there. A cyclotomic factor vanishing there is excluded by the [cycle argument](all-ideals-at-a-single-slow-binary-word.md#which-factors-can-reduce-the-answer), since $y$ has order at least $m$. Evaluation at the nontorsion factor gives at least $S_0$ in log size by our choice of $\alpha$. The minimal polynomial of $\alpha$ attains it. This proves the first estimate in (8). Native count at width $2m$ dominates modular count, so $Q_0\le Q+2(S_0-S)$. Use (7) and absorb $O(EX)$ to get the second estimate. Both are immediate from (7) in the native case.

In particular any $\beta$ from a nontorsion irreducible factor of $F$ vanishing at the chosen reduction satisfies (1), since $mH_F=S_0-X\le S-X/2$ for sufficiently small rate.

## Two copies of the same metric

Put $R=\mathbb Z[Y]/(F)$ with the power basis. Let $\pi$ be evaluation at $y$ modulo $p$, or at $\beta$ in the native case. Put

~~~math
       I=\ker\pi,\qquad
       J_a=\{(u,v)\in R^2:\pi u=a\pi v\}.
~~~

Equip $R$ at width $w$ with the [Lewis metric](all-ideals-at-a-single-slow-binary-word.md#two-lattice-costs-in-one-metric) for the first $w$ powers of $Y$, and direct sums with its orthogonal sum. Write

~~~math
 D_w=-\ln\det_w R,\qquad
 \mathcal F_w(A)=\max_{N\subseteq A}(-\ln\det_w N)
~~~

over sublattices, with covolume in the real span. The empty basis has covolume one. We use

~~~math
 \begin{aligned}
   \mathcal F_w(R)&=D_w,\qquad D_m-\mathcal F_m(I)\le S+O(EQ),
   \\ 0\le D_{m+2f}-D_m&\ll EQ,\qquad D_{m+2f}\ll S .
 \end{aligned} \tag{9}
~~~

For the first line use [the volume comparison (4)](all-ideals-at-a-single-slow-binary-word.md#volume-after-identifying-native-readings) for the native kernel at $\alpha$, which lies in $I$, and then (8). The increment proof there works through $m+2f$. Indeed the log shift covolume increases by $O(f)$ by concavity, the radial sum increases by at most $(f/2)\ln(1+2f/m)$, and the error is $O(f(1+H_F+\ln(1+2E_F(m)/f)))=O(EX)$ since $E_F(m+f)\le2E_F(m)$. To see $D_m\ll S$ directly, the log volume of the power-basis zonotope dominates $D_m$ by that comparison. Its volume is the sum of absolute maximal minors of the integer remainder matrix, bounded by the sum of their squares. The latter is the squared shift covolume by [complementary minors](the-determinant-at-the-onset-of-many-signed-ratios.md#the-two-volume-bounds), so its log is at most $2(mH_F+E_F(m))=O(S)$.

Both the identity and multiplication by $Y$ contract from width $w$ to $w+1$. For the identity, the increase of minus log determinant on any sublattice between two widths is bounded by the increase of $D_w$, per ambient copy, by singular values. Also $\mathcal F_w(A_1\oplus A_2)=\mathcal F_w(A_1)+\mathcal F_w(A_2)$. For the upper bound split any lattice into the kernel of projection to the first copy and the quotient. Orthogonal projection contracts that quotient. Direct sums give equality.

### Counting pairs of distinct readings

Uniformly in $a$,

~~~math
           \ln U(a)\le \mathcal F_m(J_a)-2\mathcal F_m(I)+O(f).       \tag{10}
~~~

Choose one pair of binary words per intersection point at a maximizing translate, take remainders and subtract a fixed pair. The resulting points in $J_a$ have distinct cosets modulo $I\oplus I$ and norm at most $\sqrt{2f}$, since each list has coefficients of modulus at most one. At a fixed sufficiently small Gaussian scale the log mass of a lattice $A$ in either space is $\mathcal F_m(A)+O(f)$ by the [Gaussian comparison](all-ideals-at-a-single-slow-binary-word.md#passing-from-remainders-to-distinct-readings). The mass of each indicated coset is at least $\exp(-O(f))$ times that of $I\oplus I$, by pairing opposite points. Summing proves (10).

Choose a greatest-rank maximizing lattice $N_w$ for $J_a$ at each width. By the [two contractions](all-ideals-at-a-single-slow-binary-word.md#the-contribution-of-an-invariant-subspace), $N_w+Y N_w\subseteq N_{w+1}$. Indeed each orthogonal quotient of $N_w$ by a primitive sublattice has determinant at most one, and every positive-rank sublattice of the projection of $J_a$ off $N_{w+1}$ has determinant strictly above one. The assertion applies on both copies since $J_a$ is stable under $Y$. Thus at some $w=w_a\in[m,m+2f]$ the rational span of $N=N_w$ is invariant, since each noninvariant step increases rank. This span is a module over $\mathbb Q[Y]/(F)$.

If $N\subseteq I\oplus I$, the inclusion $N_m\subseteq N$ gives $\mathcal F_m(J_a)\le2\mathcal F_m(I)$ and $\ln U(a)\ll f$. For all the scalars in Theorem 1 we may therefore fix $(u_a,v_a)\in N$ with $\pi v_a\ne0$.

## One factor for all the graphs

In the native case $\beta$ is already fixed and $u(\beta)=a v(\beta)$ for $(u,v)\in N$. We show that in the modular case there is a **single** choice of $\beta$ such that for every indicated $a$,

~~~math
     u(\beta)=b_a v(\beta)\quad((u,v)\in N),\qquad
                    b_a=u_a(\beta)/v_a(\beta).                       \tag{11}
~~~

First, each of the lattices $N$, and the sum of any two of them with only their first copies of $R$ identified, has unchanged rank modulo $p$. Indeed in the metric at $m+2f$ each individual determinant is at most one. For a sum, project the second lattice off the first span. This contracts the orthogonal quotient by the intersection with that span. The quotient has determinant at most one at the second lattice's chosen width by maximality, and contraction to width $m+2f$ preserves this bound. Any enlargement inside the first span decreases its determinant. Hence the sum also has determinant at most one.

In at most three copies, the saturation of any such lattice has determinant at least $\exp(-3D_{m+2f})$ by (9) and additivity. Its index over the original lattice is at most $\exp(O(S))<p$ for sufficiently small rate. This proves the rank assertion and places every integral vector of the rational span in the reduced image on reduction.

For each $a$, intersection of the rational span with the first copy is an ideal generated by a monic divisor $P_a$ of $F$, integral by Gauss's lemma. We have $P_a(y)=0$ by the preceding index bound, including the case $P_a=F$. The sets of irreducible factors of $P_a$ vanishing at $y$ are nonempty and totally ordered by inclusion. Indeed the intersection of two rational spans on their shared copy has dimension $`f-\deg\mathop{\mathrm{lcm}}(P_a,P_{a'})`$. The dimension is unchanged after reduction by the three ranks. But the reduced intersection contains the ideal of the lcm of the reductions, since the multiples of each $P_a$ lift separately. If the two sets were incomparable, the monic rational gcd could be divided out and both remaining quotients would vanish at $y$ modulo $p$. The reduced lcm would have smaller degree, a contradiction. This is the [pairwise rank comparison](one-field-for-all-dilates-with-large-translated-intersection.md#why-pairwise-checks-give-one-common-factor) in the common metric.

Choose a factor from the smallest set and let $\beta$ be a root. For an empty list take $\alpha$. This gives (1) by (7)–(8). In the rational module the pair $(v_a u-v u_a,0)$ lies in the first copy, so $P_a$ divides the first entry. Evaluating and using $\pi v_a\ne0$ proves (11).

## A determinant polynomial that pays for the height

Fix $a$ and its lattice $N$ at $w$. Write $b=b_a$, $`r=\mathop{\mathrm{rank}}N`$. We prove

~~~math
      -\ln\det_w N\le D_w+\mathcal F_w(I)-d h_{\rm W}(b)+O(f).        \tag{12}
~~~

Apply the shear $(u,v)\mapsto(u+Zv,v)$ to a basis wedge of $N$. In its exterior expansion take the component with the largest number $j$ of first-copy factors that is not identically zero. Thus $j$ is the generic rank of $A_Z:(u,v)\mapsto u+Zv$ on $N$, and this component is a nonzero integral polynomial tensor $W(Z)$. For generic rational $Z$ a basis adapted to the kernel of $A_Z$ expresses $W(Z)$ as a simple tensor of two decomposable wedges. The vertical vectors in that kernel satisfy $u(\beta)=-Zv(\beta)=b v(\beta)$, whence $v(\beta)=0$ and, by reduction, $\pi v=0$ after clearing denominators.

Use the primitive lattice $I_\beta=\ker(R\to\mathbb Z[\beta])\subseteq I$. It follows by polynomial identity and primitivity that

~~~math
              W(Z)\in
        \left(\bigwedge^j R\otimes\bigwedge^{r-j} I_\beta\right)[Z].
~~~

### Rank loss at each conjugate

The rank of $A_Z$ at each conjugate of $-b$ drops by at least $e=[K:\mathbb Q(b)]$. To see the full loss, split the rational module over $\mathbb C$ by the primary factors of $F$. At a root $\lambda=\sigma\beta$ of multiplicity $\nu$, the local ring is $\mathbb C[t]/(t^\nu)$ with $Y=\lambda+t$. By (11) the pairs modulo $t$ lie on the line $(\sigma(b)v,v)$, and some $v$ is nonzero there since $v_a(\beta)\ne0$. For generic $Z$ the projected local module thus contains a unit and fills this entire ring. At $Z=-\sigma(b)$ it lies in $(t)$ and loses at least one dimension. There are $e$ such components for each conjugate of $-b$. No other component can increase its generic rank on specialization. This works with arbitrary multiplicities.

Every $j$-rowed minor of $A_Z$ on the chosen basis therefore vanishes to order at least $e$ there, by multilinearity in the columns expanded about the point. The same holds for the coordinates of $W(Z)$ by expansion along their first-copy rows. Let $P$ be the primitive integral minimal polynomial of $-b$. Gauss's lemma gives

~~~math
                              W=P^e W_0
~~~

with $W_0$ integral in the displayed tensor lattice.

### The size of the remaining coefficient

The leading coefficient $v_0$ of $W_0$ is still a simple tensor of decomposable wedges. This follows by taking the leading term at infinity, since the rank-one and Plücker equations are closed. Its two subspaces are rational, as recovered from the nonzero rational tensor by taking the factor lines and then the kernels of wedging with their generators. Primitive basis wedges in these subspaces give a primitive tensor, so $v_0$ is a nonzero **integer** multiple of it. By (9) and $I_\beta\subseteq I$,

~~~math
                     \ln\|v_0\|_w\ge -D_w-\mathcal F_w(I).
~~~

On $|Z|=1$ the complex shear has operator norm at most two, so $`\|W(Z)\|_w\le 2^r\det_w N`$. Project $W_0$ onto the unit vector in direction $v_0$. The mean log modulus of the resulting scalar polynomial on the circle is at least $`\ln\|v_0\|_w`$ by Jensen's formula. The factor $P^e$ contributes $e\ln M(P)=d h_{\rm W}(b)$. Consequently

~~~math
        r\ln2+\ln\det_w N
                    \ge d h_{\rm W}(b)-D_w-\mathcal F_w(I).
~~~

This proves (12). Now $\mathcal F_m(J_a)\le-\ln\det_w N$ and $\mathcal F_w(I)\le\mathcal F_m(I)+D_w-D_m$. Substitute (12) in (10) and apply (9) and $f\ll Q/T$. The result is (2).
