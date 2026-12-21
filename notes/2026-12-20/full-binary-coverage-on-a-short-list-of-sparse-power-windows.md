# Full binary coverage on a short list of sparse power windows

Write $n=\lceil\log_2p\rceil$ for an odd prime $p$, $N=\ln n$, $L=\ln N$ and $`[m]=\{0,\ldots,m-1\}`$. For an exponent set $J$ define

~~~math
             S_J(x)=\left\{\sum_{i\in J}\epsilon_i x^i:
                                         \epsilon_i\in\{0,1\}\right\}
                         \quad\text{in }\mathbb F_p .
~~~

**Theorem.** For every sufficiently large $n$ there is a list of $O(N)$ sets $J$ depending only on $n$. Each consists of $O(nL)$ distinct positions in $[0,O(nN^6)]$. At every prime of that bit length and every multiplier of order at least $2e^\gamma(\ln2)n$, at least one of the sets satisfies

~~~math
                            S_J(x)=\mathbb F_p,
~~~

where $\gamma$ is Euler's constant. The successful set can depend on the multiplier. Each set is a union of $O(L)$ arithmetic progressions. We use a position at most once, including at intersections of progressions.

The number of selected positions is smaller than the [unconditional length for a consecutive interval](binary-coverage-from-blocks-of-ordinary-powers.md#a-missing-residue-at-one-prime). The largest permitted exponent is greater. A uniform linear bound on the largest exponent remains open.

## A unit of small degree at a prescribed multiplier

Write $H(\delta)=\ln M(\delta)$ for an algebraic unit and $d(\delta)$ for its degree. Call it marked at $y$ if its minimal polynomial vanishes at $y$ modulo $p$. Put $\kappa=(\ln2)/8$.

**Lemma.** Suppose a marked unit $\delta$ at $y$ satisfies

~~~math
        E=d(\delta)=o(n/N^2),\qquad \kappa/2\le H(\delta)\le2\kappa.
                                                                         \tag{1}
~~~

Then $S_{[1024\cdot 64 n]}(y)=\mathbb F_p$ eventually, along any sequence of such inputs with $n$ tending to infinity.

Suppose coverage fails. Use the [block argument through (6)](binary-coverage-from-blocks-of-ordinary-powers.md#applying-the-lemma-to-powers) with $m=64n$, $\lambda=\ln2$ and $K=1024$. No order hypothesis or cyclotomic exclusion is needed. With $b=\ln p$ we obtain a monic integer polynomial $F$ of degree $1\le D<n$, with $F(y)=0\bmod p$, log measure less than $b/m$, and

~~~math
          \ln V+D\ln2\lt b,
~~~

where $V$ is the volume of at least $m-2D$ consecutive coefficient shifts of $F$ starting at shift zero. In particular $F$ is coprime to the minimal polynomial $P$ of $\delta$ by the lower bound in (1). Their nonzero resultant is divisible by $p$.

If $D\le n/N$, take any irreducible factor of $F$ vanishing at $y$ and compare it with $P$ by the [discriminant bound (2)](../2026-12-18/joining-short-windows-of-ordinary-power-strides-at-every-prime.md#uniqueness-from-a-single-residue). This gives

~~~math
            b\le \tfrac12(D+E)\ln(D+E)+O(D+E)
                    \le (1/2+o(1))n,
~~~

contrary to $b\sim n\ln2$.

For $D>n/N$ use the Sylvester determinant. Its first $E$ rows can be taken to be the shifts of $F$, with volume at most $V$, since further shifts each introduce a fresh unit coordinate. Its other $D$ rows are shifts of $P$ in length $D+E$. Their volume is at most

~~~math
              (D+E)^{E/2}\exp((D+E-1)H(\delta)).
~~~

Indeed the matrix with rows $(1,z,\ldots,z^{D+E-1})$ at the roots $z$ of $P$ has complementary maximal minors proportional, up to signs, to the shift minors by orthogonality under the bilinear pairing. The proportionality factor is the Vandermonde determinant by the first $E$ columns and monicity. Its modulus is at least one by the discriminant. Apply Cauchy–Binet and Hadamard's inequality. Consequently

~~~math
       b\le \ln|\mathop{\mathrm{Res}}(F,P)|
            \le \ln V+2\kappa D+o(n/N)
            < b-(\ln2-2\kappa)D+o(n/N).
~~~

This contradicts $D>n/N$ and proves the lemma.

## The list of exponent sets

Let $Q=2^{\lceil5\log_2 N\rceil}$, $k=\log_2 Q$, $Q_j=2^j$ for $0\le j\le k$, and $T=2048 QN$. Fix $C=65536$ and $m=Cn$. Use the following sets.

* Include $[C_0 n]$ with a fixed sufficiently large integer $C_0$ as specified below.
* For every prime $\ell\in[32N,64N]$ form $I_\ell=\bigcup_{j=0}^k\ell Q_j[m]$. Include $J_\ell=I_\ell+[1024]$.
* At each $j$, for the first $\lceil16N/L\rceil$ primes $a$ in $[\kappa T/Q_j,2\kappa T/Q_j]$, include $Q_j a[m]$.

Here $q[m]$ means dilation, and the plus sign denotes a sum of sets of exponents. The [prime counts for these intervals](fewer-strides-for-ordinary-power-windows-at-every-prime.md#the-two-lists) apply since the lower endpoints in the last item are at least $2048\kappa N$. There are $O(N/L)$ selected primes per index and $k=O(L)$. This proves the asserted sizes, number of progressions and range of positions.

If the order of $x$ is at most $6n$, use the first set. Indeed the [bounded-period theorem](the-order-threshold-for-binary-coverage-in-boundedly-many-periods.md#the-threshold-and-the-exponent) in the stated order range supplies an absolute bound $B$ on the required number of periods. Take $C_0\ge6B$. We henceforth assume order above $6n$.

## What a failure of the second family gives

Keep the primes $\ell$ for which $x^\ell$ has order above $6n$. Each discarded prime divides the order of $x$ and forces it to be at most $384Nn$. Thus at most $(1+o(1))N/L$ are discarded by multiplying those primes, leaving more than $16N/L$.

Suppose every retained $J_\ell$ misses some residue. The $1024$ translates of $I_\ell$ are disjoint since $\ell>1024$ for large $n$. Multiplying all weights by $x^i$ preserves the integer relation kernel. Thus the [block lemma](binary-coverage-from-blocks-of-ordinary-powers.md#binary-sums-on-disjoint-blocks) with $\eta=1/2$ forces

~~~math
        B_\lambda(I_\ell)\lt b,\qquad \lambda=\ln2,\quad b=\ln p,          \tag{2}
~~~

where $B_\lambda$ is the minimum of log determinant plus $\lambda$ times codimension over sublattices of the integer relation kernel. Indeed a dual sublattice violating the normalized determinant bound gives (2) by complementary covolumes.

Fix such an $\ell$ and put $y_j=x^{\ell Q_j}$. All these multipliers have order above $6n$. Just before a first drop, the order $r$ would lie in $(6n,12n]$. But [the full-period bound](binary-coverage-from-blocks-of-ordinary-powers.md#a-full-period) gives coverage at length $384r\le m$ in that progression alone.

By monotonicity, (2) applies also to each progression $\ell Q_j[m]$. Use the [last equal pair argument](gaussian-expansion-from-one-binary-set-in-every-prime-cycle.md#a-determinant-criterion-at-all-ranks) at this same threshold. It gives widths $m-D_j\le w_j\le m$ where the greatest-rank minimizing lattice is generated by all fitting shifts of a monic unit polynomial $G_j$ with

~~~math
           1\le D_j=\deg G_j\lt n,\qquad
                    \ln M(G_j)< b/m.
~~~

The [common recurrence on overlaps](../2026-12-18/ordinary-binary-sums-at-overlapping-power-strides.md#a-common-recurrence-on-overlaps) uses only (2), these shifts, and $\min(w_{j+1},\lceil w_j/2\rceil)\ge D_j+D_{j+1}$, which holds here. In that argument take the word length to be $m$. It supplies a unit $\alpha_\ell$ satisfying

~~~math
     G_j(\alpha_\ell^{Q_j})=0\quad(0\le j\le k),\qquad
     \beta_\ell=\alpha_\ell^Q\ \text{marked at }x^{\ell Q}.
~~~

Only the terminal unit requires a marking. It is nontorsion by the [cycle exclusion (7)](binary-coverage-from-blocks-of-ordinary-powers.md#applying-the-lemma-to-powers) for the shifts of $G_k$ since the order at that endpoint exceeds $6n$. In particular $\alpha_\ell$ is nontorsion.

## Reaching the third family

We give the parameters for the [two-prime alignment and first crossing](fewer-strides-for-ordinary-power-windows-at-every-prime.md#aligning-two-terminal-readings). We have $d(\alpha_\ell)<n$ and $H(\beta_\ell)<(\ln2)/C$. By the [degree lower bound](../2026-12-18/the-first-derivative-to-reach-one-for-an-arbitrary-binary-collision.md#location-of-the-crossing), $H(\alpha_\ell)\gg(L/N)^3$. Using the identity $H(z^a)/d(z^a)=aH(z)/d(z)$ yields

~~~math
          d(\beta_\ell)\ll nN^3/(QL^3)
                                  =O(n/(N^2L^3)).                    \tag{3}
~~~

Choose two retained primes $\ell,h$ such that powering $\beta_\ell$ by $h$ preserves its degree, and conversely. As in the cited alignment, each prime excludes at most $(1+o(1))N/L$ others. The two powered units agree up to conjugacy by the discriminant comparison, since their degrees satisfy (3), their log measures are $O(N)$, and both are marked at $x^{\ell h Q}$. The discriminant of their common minimal polynomial has log modulus $o(n)$, so the markings are compatible on the common field. Bézout's identity gives a unit $\gamma_k$ marked at $x^Q$ with $\gamma_k^\ell=\beta_\ell$ and

~~~math
              H_k=H(\gamma_k)<(\ln2)/(32 C N).
~~~

Choose marked square roots backwards as in the [first crossing argument](fewer-strides-for-ordinary-power-windows-at-every-prime.md#the-first-crossing-on-a-marked-chain), obtaining units $\gamma_j$ at $x^{Q_j}$ with $H_j=H(\gamma_j)$ and $H_j\le H_{j+1}\le2H_j$. These choices do not require the earlier $\alpha_\ell^{Q_j}$ to be marked. We have $Q/H_k>T$ by the choice of $C$, while $1/H_0<T$ by $d(\gamma_0)\le Q d(\beta_\ell)<n^2$ and the degree lower bound. At the first index with $Q_j/H_j\ge T$ we have

~~~math
       T\le Q_j/H_j<2T,\qquad
       d(\gamma_j)=\frac{\ell d(\alpha_\ell)H_j}
                              {Q_j H(\alpha_\ell)}
            \ll nN^3/(QL^3)=o(n/N^2).
~~~

All but at most $(1+o(1))N/L$ primes in the third family at this index preserve the degree of $\gamma_j$. For each such prime $a$, the unit $\delta=\gamma_j^a$ is marked at $x^{Q_j a}$ with $\kappa/2\le H(\delta)=aH_j\le2\kappa$. This is (1). The lemma gives coverage on $Q_j a[m]$, completing the proof.
