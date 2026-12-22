# Almost full entropy on every mask up to the square root logarithm

## The positive rate

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$ of degree $d$ with $H=\ln M(P)\to0$. Use

~~~math
 Z=(9/(4H))^{1/3},\quad L=\ln Z,\quad X=dZL,\quad
 n=\lceil dZ^4 L^2\rceil,\qquad M=dZ\sqrt L .
~~~

Let $`J_P(n)`$ be the log volume of the first $n$ coefficient shifts minus $nH$. Assume for some fixed $C$ that

~~~math
                       J_P(n)\le C X .                               \tag{1}
~~~

This holds under **either** a bounded [normalized Abel sum](recovering-the-ordinary-binary-count-from-the-angular-sum.md#passing-from-a-fourier-cutoff-to-the-shift-determinant) **or** a [discriminant defect](the-angular-correction-from-crowded-arcs.md#two-bounds-from-the-discriminant) $`\ln d-\ln|\mathop{\mathrm{disc}}P|/d=O(ZL)`$.

Use $x=\alpha$, or any $x$ with $P(x)=0$ modulo a prime $p$ satisfying, for fixed $\eta>0$,

~~~math
                \ln p\ge J_P(n)+\eta X .                             \tag{2}
~~~

For $`I\subseteq\{0,\ldots,N-1\}`$ put $`k=|I|`$ and let $F(I)$ be the largest number of subsets of $I$ with the same sum of the powers $x^i$.

**Theorem.** Uniformly over all nonempty choices of $I$,

~~~math
 \boxed{\begin{aligned}
       N=o(M)&\quad\Longrightarrow\quad \ln F(I)=o(k),
       \\ N\le A M&\quad\Longrightarrow\quad
                \ln F(I)\le(\ln2-c_A)k \quad(A>0\text{ fixed}).
 \end{aligned}}                                                       \tag{3}
~~~

Here $`c_A>0`$ may depend on $C,A,\eta$. Hence the count of distinct ordinary sums is at least $\exp((\ln2-o(1))k)$ in the first range and $`\exp(c_A k)`$ in the second. The lower bounds on the log count hold even for minus the log of the largest atom of the uniform subset sum. No upper bound on the Abel sum itself is needed once (1) holds.

The proof excludes a low-volume polynomial carrying the prescribed factor. The number of auxiliary primes is chosen so that a polynomial of degree $o(M)$ cannot pay for its simultaneous resultants with their powered lists. At primes (2) is important. In particular it does not follow just from $p$ having $N$ bits.

## A large class supplies a common polynomial

Consider a mask with $\ln F(I)\ge\epsilon k$ for fixed $\epsilon>0$. Let $\Lambda\subseteq\mathbb Z^k$ be the lattice of relations on the mask. For a sufficiently large constant $v=v(\epsilon)>0$ choose a greatest-rank sublattice $B\subseteq\Lambda$ minimizing

~~~math
                 \ln\det B-v\,\mathrm{rank}\,B.
~~~

The determinant is covolume in the span. The minimum exists by discreteness of exterior powers, includes the zero lattice as a trial, and is primitive inside $\Lambda$ by saturation. In the orthogonal quotient $Q$ of $\Lambda$ by $B$ every rank $r$ sublattice has determinant at least $e^{vr}$ by lifting into $\Lambda$. The number of its points of norm at most $\sqrt k$ is at most

~~~math
  e^{\epsilon k/4}\sum_{y\in Q}e^{-\epsilon\|y\|^2/4}
                   \le e^{\epsilon k/2}.                             \tag{4}
~~~

Indeed $e^{-v}Q$ is weakly stable, so use the [Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) at scale $\sqrt{2}e^{-v}/\sqrt\epsilon$ and take $v$ sufficiently large. In [Letwin, Reis and Rothvoss, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19) this corresponds to $s=2\sqrt{\pi}e^{-v}/\sqrt\epsilon$ for the weight $`\exp(-\pi\|y\|^2/s^2)`$ on the scaled lattice.

Subtract one word in the largest class from all words in that class. The differences lie in $\Lambda$ and have norms at most $\sqrt k$. By (4) at least $e^{\epsilon k/2}$ words have differences projecting to a single point. Thus their pairwise differences lie in $B$. In particular $B$ contains a nonzero signed word.

Pad back to width $N$ and regard the rows of $B$ as polynomials. Delete the common initial power of the variable and trim unused positions at both ends. Write $b\le N$ for the resulting width. Take the primitive polynomial gcd $G$ of these rows, with positive leading coefficient. It is monic with unit constant term because it divides the trimmed signed word after removal of any further initial zeros. Its degree $D$ is less than $N$.

We claim that for every fixed sufficiently large integer $a$,

~~~math
       D_G(aN)=O_{a,v}(N),\qquad H_G=O_v(1),                          \tag{5}
~~~

where $`D_G`$ denotes log volume before subtraction. Here is the [shift argument for the gcd](../2026-12-19/the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#passing-to-support-for-the-actual-gcd) in this setting. Sum the translates of $B$ by $0,\ldots,i$ steps in width $b+i$. Each rank increase costs at most $v$ times that increase in log determinant. Indeed each orthogonal quotient of $B$ has this bound by testing its kernel, and projecting the next translate off the previous sum contracts the quotient by its kernel. If the intersection of the enlarged lattice with the old span strictly contains the old lattice, its finite index can only decrease the covolume. The bound also holds for $B$ itself.

Each step adds at least one dimension by the new last position. For some $i\le b$ the next step adds just one, since otherwise the rank would exceed the ambient dimension. At this step let $U$ denote the rational span. Its sum with its one-step shift has dimension $\dim U+1$, so the shift of every member missing the last position belongs to $U$ by intersecting with the hyperplane of zero new last coordinate. Shifting a least-degree member and eliminating leading terms proves that $U$ consists of all fitting multiples of $G$. The gcd is unchanged because the translates include the original rows and all are multiples of $G$. Adding further translates preserves this description, since the degree increases by one and the last position occurs. At width $aN+D$ pass to the saturation. By monic division this is the lattice of the first $aN$ shifts of $G$, proving the first part of (5). Orthogonalization and Jensen give the second.

If the reading is complex then $P\mid G$. At a prime with $N=o(M)$ satisfying (2), the saturation index at width $aN+D$ is at most $`e^{O_{a,v}(N)}<p`$ since $N=o(X)$. All rows before saturation vanish at $x$ and trimming preserves vanishing since $x\ne0$. Thus $G(x)=0$. Take $N\ge d$ by enlarging the ambient width to $d$ if necessary. If $P$ and $G$ were coprime, the [shift index inequality](../2026-12-21/an-explicit-fourth-root-constant-at-every-degree.md#a-volume-bound-allowing-extra-factors) in width $aN$ would give

~~~math
  \ln p\le\ln|\mathop{\mathrm{Res}}(P,G)|
   \le D_P(aN-d)+D_G(aN-D)
   \le J_P(n)+O_{a,v}(N)<\ln p .
~~~

Hence $P\mid G$. All the words selected after (4) therefore agree also at $\alpha$. It suffices to prove the complex assertion for every fixed $\epsilon>0$.

In the complex problem remove any maximal pure substitution $`P(T)=P_0(T^r)`$ before choosing the mask lattice. The equality partition splits as a product on the $r$ residue classes since $1,\alpha,\ldots,\alpha^{r-1}$ are independent over the field of $\alpha^r$. The maximum class sizes multiply. At least one nonempty class of positions therefore has the same lower bound on $\ln F$ per bit. The new width is at most $\lceil N/r\rceil=o(M/r)$ and the new scale is $M/r$. The measure is unchanged, and (1) persists with a bounded constant by orthogonality of the shifts in the residue classes and subadditivity at the rounding step. Thus we may assume $P$ has no pure substitution.

## The correlation with the powered lists

Suppose $d\le N=o(M)$ and $G$ as in (5) is a multiple of $P$. We show this is impossible. At width $aN$ for a sufficiently large absolute integer $a$, use the [density formula (6)](recovering-the-ordinary-binary-count-from-the-angular-sum.md#passing-from-a-fourier-cutoff-to-the-shift-determinant) for $G$. Let $`m_G`$ be its folded measure and $\nu$ the optimizing density. In the notation there,

~~~math
   \int\nu=D,\quad 0\le\nu\le aN+D,\quad
   \mathcal E(\nu)=O_v(N),\qquad
   V*\nu\le V*m_G+O_v(1).
~~~

Set $Y=Z^2\sqrt L$ and take primes $Y/2\le q\le Y$. Their number is comparable to $Z^2/\sqrt L$ by the prime number theorem. Use the [powered lists and bounds (17)](recovering-the-ordinary-binary-count-from-the-angular-sum.md#the-powered-polynomials-at-their-own-widths). Thus $`U_q`$ has degree $`dh_q`$, log measure $`h_q qH`$ and

~~~math
        \ln|\mathop{\mathrm{Res}}(P,U_q)|\ge d h_q\ln q.
~~~

Write $`\rho_q`$ for the optimizing density there divided by $`h_q`$. It has mass $d$, energy $O(X)$ and potential at most $`V*m_{U_q}/h_q+O(1/(ZL^2))`$. Use the same vectors $`u_q=v_T(\rho_q)`$ at $T=\lceil dZ\rceil$ and put $`y=v_T(\nu)`$. By (17) and (19) there,

~~~math
 \|y\|^2\ll_v N/d,\qquad \|u_q\|^2\ll ZL,\qquad
       \langle u_q,u_r\rangle\le C_1\sqrt L/Z\quad(q\ne r).           \tag{6}
~~~

The last estimate uses $YH=O(\sqrt L/Z)$. The constants may depend on $C$ in (1).

Omit primes for which $G$ shares any degree $d$ factor with $`U_q`$. The lists are disjoint by height, so this omits at most $D/d\le N/d=o(Z\sqrt L)$ primes. We claim at every remaining prime that

~~~math
                         \langle y,u_q\rangle
                                 \le-\ln q+o(L).                     \tag{7}
~~~

Write $`P_q`$ for the minimal polynomial of $\alpha^q$ and $`e=d/\deg P_q`$. By the [factor calculation](the-binary-count-across-an-interval-of-widths.md#when-an-extra-factor-is-also-a-powered-factor) the only remaining possible common factor is a single $`P_q`$ when $e>1$, in which case $`h_q=q/e`$. If it occurs, remove it from $`U_q`$ to obtain $U'$. Otherwise set $`U'=U_q`$.

For $e>1$ the removed factor satisfies

~~~math
      J_{P_q}(aN)\ll X/e,\qquad
      \mathcal B(\nu,m_{P_q})
           \le O_v(\sqrt{NX/e}+X/e).                                \tag{8}
~~~

Indeed $`eJ_{P_q}(aN)\le J_P(2qaN)+dqH/e`$ by [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials), and $2qaN\le n$ eventually. Use the optimizer of $`P_q`$ at $aN$ with energy $O(X/e)$. Its potential differs from $`V*m_{P_q}`$ by a constant minus a nonnegative function of integral $O(X/(eN))$. The density bound on $\nu$ and Cauchy–Schwarz give (8).

The remaining list retains a proportion at least $1-1/q$ of the required log resultant. Indeed [the Frobenius argument for each irreducible factor](../2026-12-18/two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-forced-correlations) gives $`\ln|\mathop{\mathrm{Res}}(P,F)|\ge\deg(F)\ln q`$ separately for every factor $F$ of $`U_q`$. In the case $e>1$ each such $F$ has reduction dividing $P$ modulo $q$, since both reduce to powers of $`P_{q^2}`$ with the exponent for $F$ at most $e$. A removed factor has degree $`d/e=d h_q/q`$. As $P\mid G$ and $U'$ is coprime to $G$, multiplicativity and integrality now give

~~~math
               \ln|\mathop{\mathrm{Res}}(G,U')|
                        \ge (1-1/q)d h_q\ln q .
~~~

Apply the pointwise Fourier minorant, then the upper bound for the potential of $`\rho_q`$. Apply the potential bound for $\nu$ only on the part $U'$, followed by the folded resultant bound. Use (8) on any removed factor. The result is

~~~math
 \begin{aligned}
 \langle y,u_q\rangle\le{}&
    -(1-1/q)\ln q + (D/d)qH+H_G
    \\ &+O_v\left(1+\frac D T+\frac{D}{d Z L^2}\right)
       +O_v\left(\frac{\sqrt{NX/e}+X/e}{d h_q}\right)1_{e>1}.
 \end{aligned}
~~~

The term $(D/d)qH$ is $o(L)$ because $D=o(dZ\sqrt L)$. Also $D/T=o(\sqrt L)$, and the last error is $`O_v(ZL/\sqrt q+ZL/q)=O_v(L^{3/4})`$ since $N\le X$ and $e\le q$. This proves (7).

Let $u$ be the average of the retained vectors. The number retained is still comparable to $Z^2/\sqrt L$. From (6),

~~~math
       \|u\|^2\ll L^{3/2}/Z,\qquad
       |\langle y,u\rangle|^2
           \ll_v \frac Nd\frac{L^{3/2}}Z=o(L^2).
~~~

But (7) gives $\langle y,u\rangle\le-(2-o(1))L$. This contradiction proves the first assertion of (3).

For the second assertion, the first gives some fixed $b>0$ such that $\ln F(I)\le k(\ln2)/2$ for all masks at widths at most $b M$ and all sufficiently small $H$. Otherwise a diagonal sequence with $N/M\to0$ contradicts the first assertion. Partition a word of width at most $A M$ into a bounded number of such intervals and condition on all the bits outside one containing the most selected positions. Starting an interval at a different power merely multiplies by a nonzero scalar. At least a fixed positive proportion of the $k$ bits are inside this interval, giving the second assertion.

The proof leaves open both the general size of the determinant in (1) and the count at unrestricted primes. In particular the scale $M$ is smaller than $X$ by the unbounded factor $\sqrt L$, and the proof uses (2) to ensure that a large class modulo $p$ has a large subclass at the specified complex root.
