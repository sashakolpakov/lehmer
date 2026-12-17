# Product collisions among residual roots with arbitrary multiplicities

Fix a rational prime $\ell$, for example $\ell=2$. Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit of degree $d$. Choose one of the $d$ roots of $P\bmod\ell$ uniformly **with algebraic multiplicity** in $\overline{\mathbb F}_\ell$. Denote its law by $\mu$. If $X_1,X_2,X_3,X_4$ are independent with this law, put
~~~math
      R_\ell(P)=
      \frac{\Pr(X_1X_2=X_3X_4)}{\Pr(X_1=X_2)}
      =\frac{\|\mu*\mu\|_2^2}{\|\mu\|_2^2}.
~~~
Convolution is in the multiplicative group of any finite field containing the roots. This ratio lies in $(0,1]$. For every fixed $\kappa>0$ there is $c(\ell,\kappa)>0$ such that
~~~math
                R_\ell(P)\ge\kappa
                   \quad\Longrightarrow\quad \log M(P)\ge c(\ell,\kappa).
                                                                         \tag{1}
~~~
For polynomials with no root-of-unity quotient of distinct conjugates there is also a [quantitative comparison simultaneous at every auxiliary prime](three-term-progressions-and-the-product-energy-of-residue-roots.md#normalizing-by-the-actual-multiplicity-distribution). The bound (1) holds in every degree, including when one residual root accounts for a large share of the degree. In particular any sequence with Mahler measure tending to one must have $R_\ell(P)\to0$ at **every** fixed prime. This rules out a positive proportion of product collisions relative to the probability of an ordinary equality. The absolute degree and the number of distinct residues can grow at unrelated rates. [Explicit bounds for a Frobenius-invariant set of small doubling](multiplicative-doubling-of-the-residual-roots-of-a-small-unit.md)

## An inverse theorem in the finite cyclic group

Let $G$ be a finite cyclic group of order coprime to $\ell$, write its operation additively, and let $\mu$ be any probability law invariant under $z\mapsto\ell z$. Write $s=1/\|\mu\|_2^2$. If $\|\mu*\mu\|_2^2\ge\kappa/s$, then some coset $a+H$ has
~~~math
               \mu(a+H)\ge\delta,\qquad |H|\le C s,                    \tag{2}
~~~
where $\delta>0$ and $C<\infty$ depend only on $\ell,\kappa$. Conversely, (2) gives $s\|\mu*\mu\|_2^2\ge\delta^4/C$, since two independent draws both in that coset have sum in $2a+H$. This characterizes the obstruction to a decrease in normalized collision probability under convolution.

To prove (2), keep only the middle range $a_0/s\le\mu(z)\le b_0/s$, where $a_0>0$ is sufficiently small and $b_0$ sufficiently large depending on $\kappa$. Write $S$ for its support and $\nu$ for the unnormalized restriction. The upper tail has total mass at most $1/b_0$ by the second moment, and the lower tail has squared two-norm at most $a_0/s$. Young's inequality gives
~~~math
 \|\mu*\mu-\nu*\nu\|_2\le 2(b_0^{-1}+\sqrt{a_0})/\sqrt s .
~~~
Thus $\|\nu*\nu\|_2^2\ge\kappa/(4s)$ for suitable choices. The additive energy of $S$ is at least $(s/b_0)^4\|\nu*\nu\|_2^2\gg_\kappa s^3$, and $|S|\le s/a_0$. As energy is at most $|S|^3$, one also has $|S|\gg_\kappa s$. By Balog–Szemerédi–Gowers there is $B\subset S$ with $|B|\ge\gamma |S|$ and $|B+B|\le K|B|$ for constants $\gamma>0,K\ge1$ depending only on $\kappa$. The ambient set $S$ is invariant under multiplication by $\ell$. The subset $B$ can be arbitrary. [Energy form of the Balog–Szemerédi–Gowers theorem](https://yufeizhao.com/gtac/fa17/gtac17.pdf#page=151)

We show that a coset of size $O_{\ell,\gamma,K}(|B|)$ contains a positive fraction of $B$. For an integer $m$, write $m\cdot B=\{mb:b\in B\}$. Let $T\ge4/\gamma$ be a fixed integer. For every positive integer $J$, all $T$ images $\ell^{iJ}\cdot B$, $0\le i<T$, lie in $S$ and have size $|B|$. Cauchy–Schwarz applied to their incidence counts on $S$ gives two distinct images intersecting in at least $\gamma|B|/2$ points. Undoing the earlier dilation, there is $m=\ell^{jJ}$, $1\le j<T$, with $|B\cap m\cdot B|\ge\gamma|B|/2$. If $W$ is this intersection, the Ruzsa triangle inequality with the intermediate set $W$ gives
~~~math
    |B+m\cdot B|\le |B-W|\,|W+m\cdot B|/|W|
                    \le 2 K^3|B|/\gamma =K'|B|.
~~~
Here $|B-B|\le K^2|B|$. Choose $J$ so $\ell^J>2K'+2$. All possible $m$ are still bounded solely in terms of $\ell,\gamma,K$.

Apply the proper coset-progression theorem to a translate of $B$. For this fixed $m$, the resulting containing progression is a translate of $H+P_0$ of size $O_{m,K}(|B|)$ whose dilation by $m+1$ is proper: all subgroup and progression coordinates within that box are unique. Write $B_v$ for the fiber of $B$ over each progression coordinate $v\in\mathbb Z^r$ modulo $H$, and $A_t=\{v:|B_v|\ge t\}$ for integer $t\ge1$. Each coordinate in $A_t+m\cdot A_t$ gives a distinct coset in $B+m\cdot B$ containing at least $t$ points. Summing the numbers of cosets meeting each population threshold gives
~~~math
             |B+m\cdot B|\ge\sum_{t\ge1}|A_t+m\cdot A_t|.
~~~
For each nonempty finite $A\subset\mathbb Z^r$, Bukh's sum-of-dilates bound implies $|A+m\cdot A|\ge m|A|-C_m$. Indeed a large-base linear functional embeds the relevant finite sumset into the integers without identifications. Bukh's asymptotic leading constant is $m+1$ for fixed $m$, so the displayed estimate with a constant $C_m\ge1$ follows for all sizes. The preceding sums give
~~~math
 K'|B|\ge m|B|-C_m\max_v|B_v| .
~~~
Some coset of $H$ therefore contains $\gg_{m,K,\gamma}|B|$ points of $B$. Since $B\subset S$, each of them has probability at least $a_0/s$. The progression size bounds $|H|$, proving (2). [Tao, proper Green–Ruzsa theorem, Appendix A.10](https://arxiv.org/pdf/0906.3535#page=31) · [Bukh, sums of dilates, Theorem 2](https://arxiv.org/pdf/0711.1610#page=2)

## Recovering an integral norm from the coset

Return to the multiplicative notation of the theorem. The residual law is invariant under Frobenius. Each distinct Frobenius image of the coset in (2) has the same mass, and different images are disjoint cosets of the same subgroup. Thus the orbit has length $v\le1/\delta$. All elements of the coset are killed by the exponent $h=|H|(\ell^v-1)\ll_{\ell,\kappa}s$.

Let $m_z=d\mu(z)$ be the multiplicity of a residual root. Choose $q$ as the smallest power of $\ell$ at least $d/(\delta s)$, noting $s\le d$. From $\sum_z m_z^2=d^2/s$ and $\min(q,u)\ge u-u^2/(4q)$ we obtain, on the chosen coset,
~~~math
       \sum_z\min(q,m_z)\ge\delta d-d^2/(4qs)\ge 3\delta d/4 .
~~~
In this display the sum on the left is only over roots in the coset. Put $k=hq$. Thus $k\ll_{\ell,\kappa}d$ and $\gcd(\overline P,T^k-1)$ has degree at least $\eta d$, where $\eta=3\delta/4$. Indeed $T^k-1=(T^h-1)^q$ in characteristic $\ell$.

For a root $\alpha$ of $P$, factor $\alpha^{k\ell^a}-1$ into $\alpha^k-1$ and $\Phi_{\ell^i}(\alpha^k)$ for $1\le i\le a$. Every corresponding polynomial reduces to a multiple of $T^k-1$ modulo $\ell$ (including in characteristic two). Therefore each multiplication matrix in the power basis has nullity at least $\eta d$ modulo $\ell$. Its nonzero integral determinant is divisible by at least that many powers of $\ell$. Taking their product and using the archimedean bound on the norm gives
~~~math
       (a+1)\eta d\log\ell\le
       \log|N(\alpha^{k\ell^a}-1)|
       \le d\log2+k\ell^a\log M(P).
~~~
Choose $a$ with $(a+1)\eta\log\ell>\log2$. The bound on $k/d$ proves (1).

## What this proves for the original prime cycle

Let $n=\lceil\log_2p\rceil$, let $x\in\mathbb F_p^\times$ have order at least $n$, and let $Y_n(x)$ count the distinct ordinary subset sums of its first $n$ powers. Fix $L,C,\ell,\kappa$. Suppose there is a nonzero integer polynomial $Q$ vanishing at $x$ with degree at most $Cn$ and coefficient one-norm at most $L$. Assume that every nontorsion monic unit factor $P$ of $Q$ that vanishes at $x$ has $R_\ell(P)\ge\kappa$. Then for some $c'>0$ depending only on the four fixed parameters,
~~~math
                         Y_n(x)\ge e^{c'n}
~~~
at every sufficiently large prime. In fact every individual endpoint has fair-word probability at most $e^{-c'n}$.

For proof by contradiction, along a sequence with normalized negative log largest-atom tending to zero, the all-prime inverse theorem gives a monic irreducible nontorsion unit $P$ marked at $x$ with $d=o(n)$ and $\log M(P)=o(1)$. If $P$ did not divide $Q$, the nonzero integer resultant would be divisible by $p$ and at most $L^d M(P)^{Cn}=\exp(o(n))$. Thus $P$ divides $Q$ and (1) contradicts its small measure. This argument allows different polynomials and multiplicity profiles at every prime. Only the factors vanishing at the observed multiplier enter. The missing unrestricted case admits marked units with vanishing product-collision ratios at every fixed auxiliary prime. [All-prime inverse at the largest atom and resultant bound](the-span-of-a-sparse-relation-at-a-large-fair-binary-atom.md#the-arithmetic-cost-of-a-relation)

## Reading the obstruction in the three logarithmic score sequences

The same condition is visible on the actual powered polynomials in the level-31 coefficient comparison. For $v=1,5,25$ and $j\ge0$, take any minimizer $P_j$ for $G_{v2^j}=2^{\deg P_j}\|P_j^{[v2^j]}\|_1$, and set $B_j=P_j^{[v2^j]}$. The ratio $R_2$ of this generally reducible polynomial is defined by its residual roots with multiplicity, exactly as above. If, for an unbounded sequence of $j$ and choices $v\in\{1,5,25\}$,
~~~math
                           R_2(B_j)\ge\kappa>0 ,
~~~
then the infimum of log Mahler measure is positive.

Indeed reduction commutes with taking all root powers with multiplicity, by the symmetric-polynomial identities defining the coefficients. Raising to $2^j$ permutes the residual multiset by Frobenius. On any finite group of residual roots the power map $z\mapsto z^v$ has fibers of size at most $v$. Pushing a nonnegative measure through that homomorphism multiplies its squared two-norm by a factor in $[1,v]$ by Cauchy–Schwarz, and commutes with convolution. Hence $R_2(P_j)\ge R_2(B_j)/v\ge\kappa/25$. Equation (1) gives $\log M(P_j)\ge c(2,\kappa/25)$ uniformly. Since $\log G_k/k\ge\log M(P_j)$ at such a minimizer and $\log G_k/k$ tends to the unrestricted infimum, the assertion follows. This identifies a sufficient condition on residues of the scores' minimizing polynomials. At power-primitive winners the quantitative comparison just cited permits any auxiliary prime $\ell$, chosen after seeing the polynomial: the map $z\mapsto z^{2^j}$ must then be accounted for, so test $R_\ell(P_j)$ on the underlying minimizer. Along any putative zero-gap sequence its supremum over all $\ell$ tends to zero. Proving a fixed positive lower bound along an infinite sequence of winners, or handling the family where the supremum vanishes, remains open. [The three logarithmic score sequences and their limit](two-fourier-coefficients-of-a-level-31-form-at-the-first-drop.md#the-value-recovered-from-the-unrestricted-scores)
