# The span of a sparse relation at a large fair binary atom

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and let $x\in\mathbb F_p^\times$ have order at least $n$. For independent fair bits put $Z=\sum_{j<n}\epsilon_jx^j$. Use natural logarithms and write
~~~math
  e=-n^{-1}\log\max_z\Pr(Z=z),\qquad g=n^{-1}\log|\operatorname{supp}Z|.
~~~
Thus $e\le g$. Suppose that a nonzero integer polynomial $Q$ vanishes at $x$ modulo $p$. Discard its initial monomial and put $D=\deg Q$, $L=\|Q\|_1$. Assume that along a sequence of such inputs the log Mahler measures of all the nontorsion unit factors of $Q$ are bounded below by a fixed $h_0>0$. This includes polynomials having no such factor. Then, along $e\to0$,
~~~math
            e\left(\frac Dn+\log_2 L\right)\ge\ln2-o(1).                 \tag{1}
~~~
In particular if $L$ stays bounded, the span of such a relation is at least $(\ln2-o(1))n/e$. A bounded number of terms and a unique noncyclotomic irreducible factor suffice for the measure hypothesis when $Q$ is monic of constant term $\pm1$. Thus for every fixed $K,s,L_0$, all inputs of this kind with $D\le Kn$, at most $s$ terms and $L\le L_0$ have $e\ge c(K,s,L_0)>0$ at every sufficiently large prime. This bounds every endpoint probability and the original ordinary support. The conclusion allows cyclotomic factors of $Q$ to vanish at $x$ too.

The earlier sparse single-factor theorem controls the peak for $D=o(n)$ at the larger published order cutoff. The two changes in (1) are the full linear range at order $n$ and the quantitative divergence of $D/n$ when the peak exponent tends to zero. [Previous sparse single-factor result](how-many-distinct-algebraic-word-values-can-merge-in-one-prime-residue.md)

## The arithmetic cost of a relation

Let $b$ be the largest number of sites whose binary sums are all different. Conditioning on all other digits gives $\Pr(Z=z)\le2^{-b}$, so $b\le ne/\ln2$. The finite-prime rank theorem supplies a monic irreducible nontorsion unit polynomial $P$ with $P(x)=0\bmod p$ and
~~~math
 d=\deg P\le b+O\big((b^2/n)\ln(2n/b)\big),\qquad H=\ln M(P)=O(b/n).
~~~
Its order condition $\operatorname{ord}_p(x)>C b$ is automatic here as $e\to0$. In each modular fiber the words take at most $\exp(n\eta)$ distinct values at a complex root of $P$, with $\eta=O(\exp(-c n/b))$ for an absolute $c>0$. This follows from the rank theorem's cutoff $w\asymp n/b$ and ambiguity bound $O((1+w)e^{-2w})$ in the exponent. [Rank, ambiguity and cutoff](../../research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#a-lattice-cutoff-from-the-measured-rank) · [Order condition in terms of the rank](../../research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#the-order-cutoff-in-terms-of-the-rank)

The native maximum probability is at most $\exp[-n I(H)]$, where $I(H)=\psi(\sqrt{1-e^{-2H}})$ and $\psi(v)=((1+v)\ln(1+v)+(1-v)\ln(1-v))/2$. As $I(H)=H+O(H^2)$ near zero, the ambiguity estimate gives $e\ge I(H)-\eta$, hence $H\le e+O(e^2)$. Also $d/n\le(1+o(1))e/\ln2$. For all sufficiently large inputs $P$ cannot divide $Q$ by hypothesis. Their nonzero resultant is a multiple of $p$. Evaluating $Q$ at every conjugate of a root of $P$ gives
~~~math
                        \ln p\le d\ln L+D H .
~~~
Divide by $n$ and use the two bounds with their relative errors tending to zero. Since $\ln p/n\to\ln2$, this proves (1), including when $D$ and $L$ both vary. [Native largest-atom bound](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md)

For the sparse application, Dobrowolski's theorem gives $\log M(Q)\ge c_s>0$ for a noncyclotomic integer polynomial with at most $s$ terms. If there is a single distinct noncyclotomic factor its multiplicity is at most $s-1$. Indeed the vanishing of the first $s$ logarithmic derivatives, starting at order zero, would give a homogeneous Vandermonde system on the distinct exponents, at a nonzero root. The coefficients times the corresponding powers of that root give a nonzero vector, a contradiction. All other monic factors have measure one. Thus the unique noncyclotomic factor has log measure at least $c_s/(s-1)$. [Dobrowolski, *Mahler's measure of a polynomial in terms of the number of its monomials*, Theorem 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=2)

## Gaussian mass in an entire Fourier carry record

There is a different finite inequality that keeps every factor of a given sparse relation. For this statement $p$ is arbitrary, $x\ne0$ and the positive integer width $m\ge2D$ is arbitrary. Suppose $Q$ is monic integral of degree $D\ge1$, with constant term $\pm1$ and $Q(x)=0\bmod p$. Let $h$ be the minimum of $\ln M(P)$ over its irreducible factors satisfying $P(x)=0\bmod p$, and let $H_Q=\ln M(Q)$. Let $\Delta_j(Q)$ be the Gram determinant of the shifts $Q,TQ,\ldots,T^{j-1}Q$ in the power coefficient basis. Put $\Delta_0(Q)=1$ and $\beta_i^2=\Delta_i(Q)/\Delta_{i-1}(Q)$. Write
~~~math
 A_m(a)=\prod_{j<m}|\cos(\pi ax^j/p)|,\quad
 C_{m,k}=p^{-1}\sum_{a\in\mathbb F_p} A_m(a)^{2k},\quad
 \vartheta(t)=\sum_{v\in\mathbb Z} e^{-t v^2}.
~~~
The quantity $C_{m,k}$ is the collision probability for the sum of $k$ independent ordinary words. With $C_0=(1-e^{-1/(2\mathrm e)})^{-1}$ one has for every integer $k\ge1$
~~~math
 C_{m,k}\le C_0^D\max\{p^{-1},e^{-(m-2D+1)h}\}
                   \prod_{i=1}^{m-D}\vartheta(\pi^2k/\beta_i^2).        \tag{2}
~~~
All centered phases are used here, irrespective of their energy. The proof combines a determinant estimate on the lattice of homogeneous trajectories with the Gaussian sum over the inhomogeneous records.

### The sublattice with smallest determinant

At width $m$ define $\Lambda_m$ as the real sequences $y$ satisfying the homogeneous $Q$ recurrence, with $p y_j\in\mathbb Z$ and $p y_j\equiv a x^j\bmod p$ for one $a$ common to all coordinates. This is a Euclidean lattice of rank $D$. The first $D$ coordinates determine the sequence and the same conditions hold throughout its infinite extension by the monic recurrence. For a monic divisor $B$ of $Q$ marked at $x$, the analogous degree-$b$ recurrence lattice at width $u\ge b$ has determinant $p^{-1}\sqrt{\Delta_{u-b}(B)}$. Indeed its first $b$ coordinates form the index-$p$ superlattice of $\mathbb Z^b$ obtained by adjoining $(1,x,\ldots,x^{b-1})/p$. Extension to width $u$ has squared volume multiplier $\Delta_{u-b}(B)$ by the complementary unit minors of the coefficient shifts and the residues of the first $u$ powers modulo $B$. Also $\sqrt{\Delta_j(B)}\ge M(B)^j$ by successive orthogonal projection, Parseval and Jensen. [Complementary-minor identity and determinant bounds](../2026-12-15/the-last-nonzero-frequency-in-a-near-maximal-power-sum.md#real-phases-and-the-volume-of-an-ellipsoid)

Choose a primitive sublattice $E$ of $\Lambda_m$ of smallest determinant $\delta$, including the zero sublattice with determinant one. Existence follows from discreteness of each exterior power. Every orthogonal quotient of $E$ by a primitive sublattice has determinant at most one, by the defining minimum. Every nonzero sublattice of the projection of $\Lambda_m$ off $E$ has determinant at least one, by taking its inverse image. Also $E^*$ has the same last property inside its own span, since its primitive sublattices are duals of orthogonal quotients of $E$.

Put $u=m-D+1$. Suppose $\delta<1$. Some vector of $E$ has nonzero frequency $a$, since the squared determinant of an integral sublattice is a positive integer. Restrict the $D$ consecutive shifts of $E$ to the window of length $u$. They all land in $\Lambda_u$, and each shift contracts Euclidean norm. Their rational span is the space of solutions of the recurrence of a monic divisor $B\mid Q$. To see this, extend each vector by its recurrence. The span of these shifts is shift invariant by $Q$, and restriction to the first $u\ge D$ coordinates is injective on all these sequences. The rational shift on the $D$-dimensional recurrence space is cyclic: its transpose on linear readings is generated by the first coordinate and its first $D-1$ translates. Equivalently the invariant subspace is annihilated by a divisor $B$ and has dimension $b=\deg B$, since a cyclic companion operator and its transpose each have one cyclic summand. Monicity and Gauss's lemma give $B\in\mathbb Z[T]$. Applying $B$ on the infinite extension of the vector with frequency $a\ne0$ gives $aB(x)=0\bmod p$. Therefore $B(x)=0$ and $\ln M(B)\ge h$.

Appending these shifted sublattices in order bounds the determinant of the lattice they generate inside their span by $\delta$. For the first shift the bound is $\delta$ by contraction and injectivity. At each later step, project off the real span already present. The kernel on $E$ is primitive, and its orthogonal quotient has determinant at most one. The projected shift is a contraction on this quotient. Adding its image as new directions therefore costs a factor at most one in determinant. This remains true when an overlapping shifted sublattice makes the intersections in the previous span denser. Saturating in $\Lambda_u$ can only decrease determinant. The saturated lattice is exactly the $B$-recurrence lattice at width $u$, by the extension and congruence description above. Hence, also for $\delta=1$,
~~~math
        \delta\ge\min\{1,p^{-1}\exp[(m-2D+1)h]\}.
~~~
This uses the determinant itself, without raising the prime index to a power depending on the degree of a factor. [Shift and exterior-volume argument in the primal lattice](how-many-distinct-algebraic-word-values-can-merge-in-one-prime-residue.md#selecting-a-quotient-while-preserving-the-marked-root)

### Summing the Gaussian

For a rank-$r$ lattice $J$ write $\rho(J)=\sum_{v\in J}e^{-\pi\|v\|^2}$. If all its nonzero sublattice determinants are at least one, the Gaussian estimate of Letwin, Reis and Rothvoss gives $\rho(J)\le C_0^r$. Apply this to $E^*$ and the projection of $\Lambda_m$ off $E$. Poisson summation gives $\rho(E)=\rho(E^*)/\delta$. Each translated Gaussian mass is at most the centered mass by positivity of the dual Fourier coefficients. Summing first along $E$ and then along its orthogonal quotient yields $\rho(\Lambda_m)\le C_0^D/\delta$. The same bound applies to every translate and to the narrower Gaussian with coefficient $\pi^2k$. [Letwin, Reis and Rothvoss, Corollary 4.4, equation (4.6)](https://arxiv.org/html/2610.29238v2#S4.SS4)

For the centered lifts $y_j$ of $a x^j/p$ the readings $c_i=(Q(S)y)_i$ are integers. All lifts with the same readings lie in one translate of $\Lambda_m$. Let $v(c)$ be the shortest real solution of these readings. It is perpendicular to the homogeneous subspace. The sum of $e^{-\pi^2 k\|y\|^2}$ in this record is therefore at most $(C_0^D/\delta)e^{-\pi^2 k\|v(c)\|^2}$. Orthogonalize the successive reading rows. The squared norm of the least real solution is a sum of $(c_i-t_i)^2/\beta_i^2$ where each center $t_i$ depends only on earlier rows. Sum backwards over the integers, bounding each translated one-dimensional Gaussian by its centered mass. As $|\cos(\pi v)|\le e^{-\pi^2 v^2/2}$ on the centered interval, this proves (2).

## A repeated-word estimate at sublinear sparse spans

If $Q$ has $s$ nonzero coefficients, the sparse Gram determinant estimate gives
~~~math
 0\le\ln\sqrt{\Delta_{m-D}(Q)}-(m-D)H_Q
                \le C(s-1)D\ln(2+m/D)
~~~
with an absolute $C$ and arbitrary coefficient heights. Each $\beta_i\ge e^{H_Q}$ by the projection formula. For $r\ge1$, Poisson gives $\vartheta(t/r^2)\le r\vartheta(t)$. Thus (2) gives
~~~math
 -\frac1m\ln C_{m,k}\ge
  \min\!\left\{\frac{\ln p}{m},\left(1-\frac{2D-1}{m}\right)h\right\}
  -\ln\vartheta(\pi^2 k e^{-2H_Q})
  -O\!\left(\frac{sD}{m}\ln(2+m/D)\right).                            \tag{3}
~~~
This covers arbitrary repeated factors and bounded sparsity throughout $D=o(m)$. At $m=n$, if $h\ge h_0>0$ and $H_Q\le H_0$ while $sD\ln(2+n/D)=o(n)$, a single fixed $k=k(h_0,H_0)$ gives a positive lower bound for the ordinary peak exponent. Indeed for a largest atom of mass $q$, its $k$-fold convolution has an atom at least $q^k$, and hence $C_{n,k}\ge q^{2k}$. For support the sharper estimate is $-\ln C_{m,k}\le\log_2(k+1)\ln|\operatorname{supp} Z_m|$ by Cauchy–Schwarz and the binary comparison with the $k$-digit box. All these estimates concern the original scalar root at the given prime. A uniform positive conclusion for unrestricted hosts with arbitrarily small marked measures remains open. [Sparse Gram estimate](a-uniform-mahler-estimate-for-the-gram-determinants-of-sparse-relations.md) · [Comparison of ordinary and wider digit supports](../../research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md)

## A matching lower moment from any selected factor

For any monic unit factor $P$ marked at $x$, write $d=\deg P\le m$. With an absolute $c>0$, for every $k\ge1$,
~~~math
             C_{m,k}\ge
       \max\!\left\{\frac1p,\frac{(c/\sqrt{k})^d}{\sqrt{\Delta_{m-d}(P)}}\right\}.
                                                                         \tag{4}
~~~
The exponent of $k$ pays for the dimension of the chosen factor. There is no additional $d\log d$ error.

Let $V$ be the real $d$-space of length-$m$ homogeneous $P$-trajectories. On $V$ take a centered Gaussian with covariance $k^{-1}I_V$. Its coordinate variances in the ambient power positions are $l_i/k$, where the diagonal entries $l_i$ of the orthogonal projection onto $V$ satisfy $0\le l_i\le1$ and $\sum_i l_i=d$. If $G$ is standard normal, the function $-t^{-1}\log\Pr(|\sqrt tG|\le1/8)$ is bounded on $0<t\le1$, since the numerator decays exponentially in $1/t$ at zero. Thus the Gaussian slab inequality gives
~~~math
      \Pr\big(\max_i |v_i|\le1/8\big)
          \ge\prod_i\Pr(|v_i|\le1/8)\ge e^{-C d}.
~~~
The ambient Gaussian may be singular. Apply the slab theorem in $V$, with each coordinate regarded as a linear reading of its nonsingular Gaussian. [Khatri–Šidák Gaussian slab inequality](https://projecteuclid.org/journals/annals-of-probability/volume-26/issue-1/On-the-Gaussian-measure-of-the-intersection/10.1214/aop/1022855422.pdf#page=2)

For a sufficiently large absolute $A$, Markov's inequality and $\mathbb E\exp(k\|v\|^2/4)=2^{d/2}$ show that $\Pr(k\|v\|^2>Ad)\le e^{-Cd}/2$. The symmetric convex body $B$ given by $\max_i|v_i|\le1/8$ and $\|v\|^2\le Ad/k$ therefore has volume at least $(c_1/\sqrt k)^d$, using the maximum Gaussian density $(k/(2\pi))^{d/2}$. Some translate of $B/2$ contains at least its volume divided by the recurrence lattice determinant $\sqrt{\Delta_{m-d}(P)}/p$. Subtracting one point gives this many distinct lattice points of $B$. They all yield distinct frequencies, since two at the same frequency differ by an integer vector and their coordinate differences are at most $1/4$. On this body $-\ln|\cos(\pi v_i)|\le C'v_i^2$, so the product at each such frequency, raised to $2k$, is at least $e^{-2C'Ad}$. Together with the zero frequency this proves (4).

In particular, take $Q=P$ irreducible with $s$ terms and bounded $H_Q$. If $k\to\infty$ and
~~~math
              s d\ln(2+m/d)+d\ln(k+1)=o(m),
~~~
then at every reduction and along any such sequence,
~~~math
        -\frac1m\ln C_{m,k}=\min\{\ln p/m,\ln M(P)\}+o(1).              \tag{5}
~~~
Apply (3) on one side and (4) with the sparse Gram upper bound on the other. For bounded sparsity this includes every sublinear degree provided $k$ tends to infinity slowly enough. When a degree is comparable to $m/\ln m$, the preceding error still tends to zero.
