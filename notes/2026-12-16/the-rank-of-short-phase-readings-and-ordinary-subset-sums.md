# The rank of short phase readings and ordinary subset sums

Let $z_1,\ldots,z_n$ belong to a finite abelian group $G$. Write $S$ for their set of binary subset sums. For a character $h\in\widehat G$, choose the real numbers $t_{hj}\in[-1/2,1/2]$ with $h(z_j)=e^{2\pi i t_{hj}}$. Either lift may be chosen at a tie. Consider any nonempty family $F\subseteq\widehat G$ on which $\sum_j t_{hj}^2\le R^2$. Let $r$ be the **real rank** of its matrix of phase readings. There are absolute constants $c>0$ and $K<\infty$ such that

~~~math
       |S|\ge \exp\!\left(\frac{c r}{1+R^2}\right),\qquad
       \frac{|F|}{|G|}\le K\exp\!\left(-\frac{c r}{1+R^2}\right).       \tag{1}
~~~

Both estimates apply to the entire Euclidean ball of characters, with its observed rank, in every finite abelian group.

## The highest Fourier values at the original prime

Take $z_j=x^{j-1}\bmod p$, $n=\lceil\log_2p\rceil$, and let $\mu$ be the fair binary sum law. For $C\ge0$ write $F_C=\{a:|\widehat\mu(a)|\ge e^{-C}\}$, and $r_C$ for the real rank of the rows $([ax^{j-1}]_p/p)_{j\le n}$ at those frequencies, with centered representatives. Since $-\log|\cos(\pi t)|\ge\pi^2t^2/2$ on $[-1/2,1/2]$, the product formula gives

~~~math
      \min\!\left\{\log|S|,\ \log\frac{Kp}{|F_C|}\right\}
                     \ge \frac{c r_C}{1+2C/\pi^2}.                       \tag{2}
~~~

For fixed $C$, rank at least $\rho n$ gives both $|S|\ge p^{c_{C,\rho}}$ and $|F_C|/p\le K p^{-c_{C,\rho}}$. If $C$ varies and $r_C/((1+C)\log n)\to\infty$, then $|F_C|/p=o(n^{-A})$ for every fixed $A$. These conclusions also hold with the rank and size of any specified subfamily of the bin. The estimates leave open the case where the bin has small rank. An earlier estimate uses the rank and covolume of short projected rows of a shorter power sum. [Projected rows of a near-maximal power sum](../2026-12-15/the-degree-cutoff-from-projecting-near-maximal-prime-frequencies.md)

For each fixed irreducible integral polynomial $P$ with a root on the unit circle, the entire ball of radius $R$ at a reduction $P(x)=0\bmod p$ has rank bounded by a constant depending only on $P,R$, at every word length. This includes the reductions of each fixed Salem polynomial. To see it, write $P=\sum_{i=0}^d c_iT^i$ and let $t_j=[ax^j]_p/p$. At each available position $j$ the defect $k_j=\sum_i c_i t_{j+i}$ is an integer. There is some $D=D(P,R)$ such that all nonzero defects of rows of norm at most $R$ lie within $D$ positions of a boundary. Otherwise translate an interior nonzero defect to the origin in successively longer two-sided windows. A coordinatewise convergent subsequence gives a real sequence $t\in\ell^2(\mathbb Z)$ of norm at most $R$, with entries in $[-1/2,1/2]$. Its integral defect sequence is in $\ell^2$ and hence has finite support, with nonzero entry at the origin by discreteness.

Write $K(z)$ for the Laurent polynomial of that defect sequence. On the circle $K(z)=P(z^{-1})\widehat t(z)$, where $\widehat t\in L^2$. At a unit-circle zero of $P(z^{-1})$ the numerator $K$ must vanish, since a pole there is not square integrable. Irreducibility and Gauss's lemma give divisibility by the reversed primitive polynomial over $\mathbb Z$. The quotient is an integral Laurent polynomial. Thus $t$ itself has integral entries and its centered range forces it to vanish, contradicting the defect at the origin. In a finite window all rows therefore satisfy the same homogeneous recurrence on the interior. The space of such rows has dimension at most $d+2D+2$, as follows by solving for successive entries using $c_d\ne0$. For these fixed sources the rank in (2) cannot grow with $n$ at a fixed Fourier height. [Bounded angular defects and unit-circle conjugates](../2026-12-14/counting-the-original-power-directions-with-bounded-total-angular-defect.md#why-nonzero-deviations-are-confined-to-the-ends)

## Selecting positions while preserving rank

Select $r$ independent rows and $r$ pivot columns, giving an invertible real matrix $A=(a_{ij})$. Put $q=(1+R^2)^{-1}$ and $m=qr$. Retain each of its columns with probability $q$, independently, and denote the index set by $J$. Let $P_J$ be orthogonal projection in $\mathbb R^r$ onto the span of the retained columns. Write $L_i(J)=(P_J)_{ii}$ and $X_i(J)=\sum_{j\in J}a_{ij}^2$. Then

~~~math
          \mathbb E\sum_i X_i(J)L_i(J)\le(qR^2+1/4)m.                    \tag{3}
~~~

For each fixed $j$, condition on retaining that column. Adding it to the other selected columns increases the projection by a positive projection of rank at most one. Its weighted diagonal sum with weights $a_{ij}^2$ is at most $1/4$, since $|a_{ij}|\le1/2$. The diagonal before adding it is bounded entrywise by $L_i(J)$ when coupled to an independent choice of whether $j$ is retained. Multiplying by $q$ and summing over $j$ gives at most $qr/4+q\sum_i (\sum_j a_{ij}^2)\mathbb E L_i(J)$. Use $\sum_i L_i(J)=|J|$ to obtain (3).

Delete every row with $X_i(J)>16$. The rank lost equals the dimension of the intersection of the column space with the coordinate subspace supported on the deleted rows. Its orthogonal projector is dominated by $P_J$ and vanishes on the other coordinates. Thus the loss is at most $\sum_{X_i>16}L_i$, of expectation at most $5m/64$. For any $h\in F$, the expected squared length on $J$ is at most $qR^2\le1$. Consequently the expected fraction of $F$ of squared length greater than 16 on $J$ is at most $1/16$.

For $m\ge100$, the probability that $|J|<m/2$ is at most $4/m$ by its variance. By Markov's inequality, the rank loss exceeds $m/4$ with probability at most $5/16$, and more than half of $F$ exceeds squared length 16 with probability at most $1/8$. Some choice therefore leaves at least $m/4$ independent rows of squared length at most 16 and at least $|F|/2$ characters with that same length bound. Fix such a choice.

Independently choose a sign for each retained generator. This translates the support of the retained binary sum, preserving its size. Multiply the phase columns by the same signs, including at ties, to record the new characters. In each of the independent rows there are at most 256 entries larger than $1/4$ in absolute value. The probability of orienting all these entries positively is at least $2^{-256}$. Some signing leaves at least $s\ge 2^{-256}m/4$ independent rows with entries between $-1/4$ and $1/2$. Restrict to $s$ pivot columns of these rows to get an invertible matrix $T$. All the squared length bounds survive the restriction. The binary support on the signed pivot columns is a translate of a subset of $S$.

## Controlling the integer carries in a real reading

Let $X$ be a vector of $s$ independent Bernoulli$(u)$ bits with $u>0$ a small absolute constant to be chosen below. The group endpoint on the signed pivot columns determines every entry of $Z=T(X-u\mathbf1)$ modulo one. In each row set $D_i=\lfloor Z_i+3/8\rfloor$. Given the endpoint and the integer vector $D$, the entries of $Z$ are uniquely recovered from $Z_i-D_i\in[-3/8,5/8)$. Invertibility of $T$ then recovers $X$ itself.

For a row $(t_j)$ of $T$, $b=1/2$ bounds $t_j$ from above, and $b'=1/4$ bounds $-t_j$ from above. If $v_j\le b$ for all $j$ and $\sum_j v_j^2\le16$, independence gives, for $s_0=b^{-1}\log(1/u)$,

~~~math
    \log\mathbb E\exp\!\left(s_0\sum_jv_j(X_j-u)\right)
       \le u\sum_j(e^{s_0v_j}-1-s_0v_j)\le 16/b^2 .
~~~

Indeed $(e^w-1-w)/w^2=\int_0^1(1-t)e^{tw}\,dt$ is increasing. Apply this estimate to the row and to its negative, with their respective upper bounds. For each $k\ge1$ the two carry tails satisfy

~~~math
    \Pr(D_i\ge k)\le e^{64}u^{2(k-3/8)},\qquad
    \Pr(D_i\le-k)\le e^{256}u^{4(k-5/8)} .
~~~

There is thus an absolute $A$ with $\mathbb E|D_i|\le A u^{5/4}$ for $0<u\le1/2$. Discard the outcomes with $\sum_i|D_i|>\tau s$, where $\tau=8A u^{5/4}$. The discarded probability is at most $1/8$. With $v=u^{9/8}$, summing the weights $v^{\sum_i|D_i|}$ over all integer vectors bounds the number of allowed carry vectors by

~~~math
       \exp\!\left(s\left[\tau\log(1/v)
                        +\log\frac{1+v}{1-v}\right]\right).
~~~

The exponent per coordinate is $o(u)$ as $u\downarrow0$. Fix $u$ small enough that it is at most $u/2$.

Let $\nu$ be the subprobability measure of the retained group endpoints. For a fixed endpoint each allowed carry vector determines at most one input. Every input has mass at most $(1-u)^s$. It follows that $\|\nu\|_\infty\le e^{-us/2}$ and $\nu(G)\ge7/8$. In particular $|S|\ge(7/8)e^{us/2}$.

For at least half the original characters the squared row length on the signed pivot columns is at most 16. At any such character the unrestricted biased word measure has Fourier magnitude

~~~math
       \prod_j\big(1-4u(1-u)\sin^2(\pi t_{hj})\big)^{1/2}
                     \ge \exp(-64\pi^2 u)
~~~

for $u\le1/8$, using $\log(1-z)\ge-2z$ for $z\le1/2$. Choose the same absolute $u$ small enough that this is at least $3/4$. Removing the discarded mass leaves $|\widehat\nu(h)|\ge5/8$. Parseval now gives

~~~math
         \frac{|F|}{2|G|}(5/8)^2
            \le \frac1{|G|}\sum_h|\widehat\nu(h)|^2
             =\sum_{z\in G}\nu(z)^2\le e^{-us/2}.
~~~

Since $s\gg m$, these two estimates prove (1) for large $m$. If $r>0$, there is a nontrivial generator and $|S|\ge2$, which handles bounded $m$ after adjusting the absolute constants. At $r=0$ the claims are immediate.

## A holomorphic theta coefficient at the exact dyadic score width

Let $m$ be a power of two and $P$ the monic minimal polynomial of a nontorsion algebraic unit, of degree $d$. Let $U$ be the signed cyclic shift on $\mathbb Z^m$, with $Ue_i=e_{i+1}$ for $i<m$ and $Ue_m=-e_1$. Set

~~~math
     L=P(U)\mathbb Z^m,\qquad \Lambda=L^*,\qquad
     N=[\mathbb Z^m:L]=|\operatorname{Res}(P,T^m+1)|
                     =|P^{[m]}(-1)|.
~~~

Here the star is the Euclidean dual and $P^{[m]}$ has the $m$th powers of the roots of $P$ with multiplicity. Diagonalizing $U$ gives the determinant identity. It is nonzero since $P$ has no root of unity. The inclusions $\mathbb Z^m\subseteq\Lambda\subseteq N^{-1}\mathbb Z^m$ give a holomorphic theta difference with nonnegative coefficients,

~~~math
  D_{P,m}(z)=\sum_{a\in N\Lambda} q^{\|a\|^2}
                    -\sum_{a\in N\mathbb Z^m} q^{\|a\|^2},
       \qquad q=e^{2\pi iz}.
~~~

Both terms are theta series of integral lattices with the even bilinear form $2\langle\cdot,\cdot\rangle$. They have weight $m/2$ on a common congruence subgroup. Their levels divide $4N^2$, since both lattices contain $N\mathbb Z^m$, so each bilinear dual lies in $(2N)^{-1}\mathbb Z^m$. The ordinary lattice theta transformation law applies, with the usual multiplier in half-integral weight. [Lattice theta modularity and the dual quadratic form](the-first-drop-as-a-ratio-of-two-theta-coefficient-counts.md#the-modular-generating-functions)

The normalization $D_{P,m}/(2m)$ still has integral coefficients. Every nonzero rational vector has a $2m$-element orbit under $U$, whose eigenvalues are all primitive $2m$th roots. Both lattices are $U$-invariant. Write $\Theta_L(z)=\sum_{a\in L}q^{\|a\|^2}$. Poisson summation gives the exact transformation

~~~math
       \frac{D_{P,m}(-1/(4N^2z))}{(-2iz)^{m/2}}
                 = N\Theta_L(z)-\Theta_{\mathbb Z^m}(z).
~~~

Use the positive square root on the positive imaginary axis to fix the branch. Here $\det(N\Lambda)=N^{m-1}$ and $(N\Lambda)^*=N^{-1}L$ for the Euclidean dual. If $N>1$, $L$ contains no coordinate vector, since its signed rotations would generate $\mathbb Z^m$. The series on the right divided by $2m$ consequently has constant term $(N-1)/(2m)$ and coefficient $-1$ at $q$. This cusp calculation is independent of which polynomial minimizes the score.

Write $R_m(P)^2=N^{-2}\min\{j:[q^j]D_{P,m}>0\}$, with value infinity if the form vanishes. This is the least squared norm of a vector of $\Lambda\setminus\mathbb Z^m$. For the exact score there is the unconditional bound

~~~math
   \frac{1}{m}\log\!\left(2^d\|P^{[m]}\|_1\right)
               \ge \frac{d\log2}{m}+\frac{c}{1+R_m(P)^2}.               \tag{4}
~~~

Indeed, take a shortest such vector when it exists, and center its entries by subtracting integers. It stays in $\Lambda\setminus\mathbb Z^m$ and its norm cannot increase. The $m$ signed rotations of this nonzero rational vector are linearly independent over $\mathbb Q$, since $T^m+1=\Phi_{2m}$ is irreducible and annihilates $U$. Thus they are independent over $\mathbb R$ as well. They belong to $\Lambda$ because $U$ is an integral isometry preserving $L$. In the quotient group $G=\mathbb Z^m/L$, take the images of the coordinate vectors as generators. The rotations give real phase readings for characters of $G$, each of squared length at most $R_m(P)^2$. At ties their signs might give different readings for the same character. The support bound in (1) allows repeated characters with separately chosen lifts: the proof uses only the fact that the endpoint determines each row modulo one. Hence $\log N=\log|G|\ge c m/(1+R_m(P)^2)$. The inequality $\|P^{[m]}\|_1\ge|P^{[m]}(-1)|=N$ proves (4), including the case $N=1$.

When $R_m(P)<1$, Hadamard's inequality gives the additional explicit bound $N\ge R_m(P)^{-m}$: the independent rotations span a sublattice of $\Lambda$ of determinant at least $1/N$ and at most $R_m(P)^m$. At any radius, combining the bound for $N$ with $N\le 2^d M(P)^m$ gives

~~~math
               R_m(P)^2\ge\frac{c}{\log M(P)+(d/m)\log2}-1.              \tag{5}
~~~

Thus along any putative sequence $\log M(P)\to0$ and any dyadic widths $m/d\to\infty$, the theta difference has an initial vanishing interval in rescaled squared length tending to infinity.

Let $G_m$ be the minimum of these scores over $P$ at width $m$. To deduce a uniform positive measure gap from (4), it would suffice that there are $\eta>0$ and **infinitely many** dyadic $m$ for which some minimizing $P$ satisfies

~~~math
                \max\!\left\{d/m,\ (1+R_m(P)^2)^{-1}\right\}\ge\eta.
~~~

Indeed $m^{-1}\log G_m$ converges to the infimum of $\log M(P)$ by the elementary bounds $2^dM(P)^m\le2^d\|P^{[m]}\|_1\le4^d M(P)^m$ and comparison with each fixed $P$. It suffices to force the stated subsequence under the hypothesis that $m^{-1}\log G_m\to0$, since (4) would then contradict that hypothesis. This remains open. A fixed Salem polynomial itself has $R_m(P)\to\infty$: otherwise extend bounded-length minimizing vectors with a minus sign every $m$ steps. There is a nonzero integral recurrence defect somewhere, since $P(U)$ and its transpose are invertible. Center at that defect and apply the bilateral argument above, using at most $2R_m(P)^2$ energy in any fixed window for large $m$. Thus a diverging radius alone cannot decide persistence. The sharp benchmark asks for $\inf_P\log M(P)\ge\log M(P_0)$ for the degree-ten polynomial $P_0$. [Dyadic minima and the first strict benchmark loss](a-level-eight-modular-function-for-the-dyadic-first-drop.md#the-dyadic-coefficients)
