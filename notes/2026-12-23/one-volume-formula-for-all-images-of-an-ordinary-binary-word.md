# One volume formula for all images of an ordinary binary word

We give a common continuous model for the counts at one recurrence, every additive image of it, and every integer alphabet. The error in logarithms saves a power of the original binary rate relative to the excess over the fitted linear term. In particular there is no error proportional to the full dimension, even if the alphabet is arbitrarily large.

## A single projected cube

Let $P$ be monic integral of degree at least one with unit constant term. Let $`\Lambda_n`$ be the lattice of multiples of $P$ in $n$ coefficient positions, and $S$ the natural log of the number of binary remainders. Use the [lattice minimum](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#a-bound-for-one-recurrence)

~~~math
  B_u(n)=\min_{M\subseteq\Lambda_n}\big(\ln\det M+u(n-\mathrm{rank}\,M)\big),
  \qquad u=\ln\sqrt2,\quad s=S/n,\quad\ell=\ln(1/s).
~~~

Write $M$ for the greatest-rank minimizer, $k$ for its codimension, $G$ for its primitive polynomial gcd and $X=S-n\ln M(G)$, where $M(G)$ denotes Mahler measure. Take $s$ sufficiently small. Write $E$ for orthogonal projection off $M$ in $k$ orthonormal coordinates. Set

~~~math
 K=E[-1/2,1/2]^n,\qquad L=E\mathbb Z^n .
~~~

For **any** subgroup $`\Lambda_n\subseteq\Lambda\subseteq\mathbb Z^n`$ put $J=E\Lambda$. This includes further quotients with torsion. Let $`S_j(\Lambda)`$ be the log number of distinct classes of $`\{0,\ldots,j\}^n`$ modulo $\Lambda$. Write $`V_J(C)`$ for the volume of the image of a body $C$ modulo $J$, measured on a fundamental domain, with Euclidean volume perpendicular to the lattice span.

**Theorem.** Simultaneously for every such $\Lambda$ and every integer $j\ge1$,

~~~math
    \boxed{\displaystyle
      S_j(\Lambda)=\ln\det M+\ln V_J(jK)+O(s^{1/48} X).}              \tag{1}
~~~

In particular, with $`r=n-\mathrm{rank}\,\Lambda`$ and $b\ge a\ge1$ integers,

~~~math
 r\ln(b/a)-O(s^{1/48}X)
     \le S_b(\Lambda)-S_a(\Lambda)
     \le k\ln(b/a)+O(s^{1/48}X).                                    \tag{2}
~~~

The constants are absolute. The same theorem holds if the inclusion $`\Lambda_n\subseteq\Lambda`$ is weakened to $M\subseteq\Lambda$. In fact $M$ is saturated in $\mathbb Z^n$ by optimality and monic division, so $L$ is a lattice, $\det L=1/\det M$ and the integer kernel of $E$ is $M$. A further quotient is therefore visible on $L$.

We use the [dilation inequalities for quotient volumes](an-upper-bound-on-doubling-at-the-retained-lengths.md) for any origin-symmetric convex body and $t\ge1$,

~~~math
                   t^r V_J(C)\le V_J(tC)\le t^k V_J(C).
~~~

For the first, project to the $r$ directions perpendicular to $J$ and use inclusion of dilates on the corresponding fibers after a translation. For the second, the region closest to zero among the lattice points in the norm with ball $C$ is star shaped, with translation-equivariant lexicographic tie breaking. Intersecting $tC$ with this region gives the bound. This proves (2) from (1).

## The upper bound by small cells

Write $`p_i=\|Ee_i\|^2`$ for the coordinate vectors $`e_i`$. The [projection estimate (5)](a-projected-center-at-the-logarithmic-penalty.md#leverage-and-the-free-directions) gives $`p_i\le512s`$ and $`\sum p_i=k`$. Put $\epsilon=s^{1/4}$ and $`\sigma_*=s^{-1/8}`$. We claim

~~~math
                    V_L(\epsilon K)\ge(\det L)e^{-O(sk)} .           \tag{3}
~~~

Indeed take $g$ normal in $k$ dimensions with covariance $`\sigma_*^2 I`$ and mean zero. On the event $`\|E^{\mathsf T}g\|_\infty\le\epsilon/2`$ we have $g\in\epsilon K$. By the [Gaussian strip estimate](../2026-12-22/a-support-lower-bound-at-the-minimum.md#two-scales-of-random-means) the negative log probability is at most

~~~math
       C\sum_{p_i>0}\exp(-c\epsilon^2/(\sigma_*^2p_i))
             \ll (k/s)\exp(-c' s^{-1/4})\ll sk .
~~~

Use monotonicity of $e^{-a/p}/p$ for $`p<a`$. Periodizing the Gaussian density over $L$ gives a supremum at most $e^{O(sk)}/\det L$ by Poisson summation. Indeed $E^{\mathsf T}$ takes $L^\vee$ into $\mathbb Z^n$ isometrically, so the dual is weakly stable, meaning every sublattice has determinant at least one. The [Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) bounds the log of the dual sum by $`O(k e^{-c\sigma_*^2})`$. This proves (3).

Pick representatives inside $\epsilon K$ for its image modulo $L$. Translate this set by the projected digit readings, once per distinct class modulo $J$. They are disjoint modulo $J$ since the shifts are in $L$, and they fit in a translate of $(j+\epsilon)K$. This gives the upper bound of (1) with error $O(k\epsilon)$, since $k\ll X$ by the [early lattice estimate](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#the-early-lattice-and-the-error-scale) and its conclusion $Y\ll X$.

## Parameters for an arbitrary center

For the lower bound we use signs. A sum of $j$ signs at each site equals twice a digit from zero through $j$ minus $j$. Differences of sign words in one digit class therefore belong to $2\Lambda$ even for quotients with torsion.

Use [the early lattice and two Gaussian scales](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#the-early-lattice-and-the-error-scale) with

~~~math
 \begin{gathered}
 A=s^{-1/12},\quad \eta=A^{-1/4}=s^{1/48},\quad
 Y=B_u(n)-n\ln M(G),\quad 1\ll Y\ll X,
 \\ \lambda=s A^4=A^{-8},\quad
 L_0=\lceil Y/(s A^3)\rceil,\quad m=\lceil Y/(sA)\rceil,
 \\ \kappa=A^{-1/2}=\eta^2,\quad
 \sigma_0=\sqrt A,\qquad \sigma=s^{-1/2}A^{-3}=A^3 .
 \end{gathered}
~~~

At some $`L_0\le w<2L_0`$, the greatest-rank minimizing lattices at threshold $\lambda$ in widths $w,w+1$ are the fitting shifts $`T_w,T_{w+1}`$ of a monic unit polynomial $Q$ of degree $d\ll Y/\ell$. Use $`F_i=\ln\det T_i`$ and $`P_i`$ for projection off the fitting shifts in $i$ sites, in $d$ orthonormal coordinates. Then $`T_n\subseteq M`$, $k\le d$, every rank-$`l`$ sublattice of $`T_w^\vee`$ has determinant at least $e^{-\lambda l}$, and $`F_{w+1}-F_w\le\lambda`$. In particular the column norms squared of $`P_m,P_n`$ are at most $2\lambda$.

Split the sites into a prefix and a final block of length $m$. Use the box of centers

~~~math
   \mathcal C=[-j(1-\eta),j(1-\eta)]^{n-m}
                     \times[-j+\eta,j-\eta]^m .
~~~

For each point of $E\mathcal C$ use a vertex $`b=(b_0,b_1)`$ of its fiber in $\mathcal C$. At most $k$ coordinates are interior, by linear dependence. We show that there is a random sum $a$ of $j$ sign words such that $`Z=P_n a`$ satisfies, for every such center,

~~~math
 \begin{aligned}
  \mathbb E\|Z-P_nb\|^2&\le d\sigma^2(1+O(\eta)),
  \\ \mathsf H(Z)&\ge F_n-d\ln2+\tfrac d2\ln(2\pi e\sigma^2)-O(\eta Y).
 \end{aligned}                                                       \tag{4}
~~~

All choices below can be made measurably by taking first feasible vertices or first available words in fixed finite lists.

## Rounding the prefix and filling the last block

As in the [two-scale proof](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#entropy-before-the-final-quotient), write $`P_n=(P_0,R P_m)`$ with $`\|R\|\le1`$ and $`\ln|\det R|=F_m-F_n`$. Use independent centered normal vectors $`X_1,W`$ in dimension $d$ of respective scales $`\sigma,\sigma_0`$, conditioned on

~~~math
       \|P_n^{\mathsf T}X_1\|_\infty\le\kappa/4,\qquad
       \|P_m^{\mathsf T}W\|_\infty\le\kappa/4 .
~~~

Their differential entropies lose $O(d/A)$ from their unconditioned values and their second moments can only decrease, by the same strip argument since $\kappa^2/(\sigma^2\lambda)=A$.

Let $`b'=b+P_n^{\mathsf T}X_1`$. By [rounding the prefix (2)](rounding-all-prefixes-into-one-entropy-estimate.md#rounding-the-prefix), choose $j$ signs per prefix coordinate with sum vector $`a_0`$ such that

~~~math
                 \|R^{-1}P_0(b'_0-a_0)\|\ll\sqrt d .
~~~

Indeed divide the prefix entries by $j$, convert signs into bits and use cutoff $\eta/4$. They are in the required interval since $\kappa=\eta^2$. In the cited triangular matrix proof the early block has length $w$, the final block length $m$, and $\lambda=\eta^{32}$. The first-coefficient-one shift has squared tail at most $3\lambda$ by $`F_{w+1}-F_w\le\lambda`$. The bound per whitened row is $`O(\sqrt\lambda\,\eta^{-5/2})`$ with no factor of $j$. The whitened rows agree with those of $`P_m`$ up to an orthogonal change, which preserves the resulting Euclidean norm. This argument uses only $w\le m$ and the indicated tail bound, independently of the restrictions on the lengths in the older statement.

On the last block keep $j-1$ signs per coordinate deterministic. Arrange their sum vector $v$ so that we can write

~~~math
              b_1=v+c+e_0,\qquad
              |c_i|=1-\eta,\qquad \|e_0\|\le2\sqrt{k}.
~~~

Indeed use all equal signs of the requisite sign at every endpoint, with $`e_{0,i}=0`$. At the at most $k$ remaining sites, sums of $j-1$ signs have spacing two, so the error is at most two. The last random sign in each position will have conditional mean vector

~~~math
      \mu=c+(P_n^{\mathsf T}X_1)_{\rm last}+P_m^{\mathsf T}W .
~~~

For fixed $`X_1,W`$ one may replace $\mu$ by a vertex of the box $[-1+\eta/2,1-\eta/2]^m$ with the same $`P_m`$ projection, since $`\|\mu\|_\infty\le1-\eta+\kappa/2`$. Call the resulting vector $\mu'$. At most $d$ entries are interior. Use conditionally independent signs $\epsilon$ with these means and put $`a=(a_0,v+\epsilon)`$.

Set $p=\eta/4$ and $\rho=4p(1-p)$. We use

~~~math
         \mathsf H(P_m\epsilon\mid X_1,W)
              \ge F_m-d\ln2+\tfrac d2\ln(2\pi e\rho)-O(\eta Y).       \tag{5}
~~~

Here are the checks for applying the [tilted entropy estimate (3)–(4)](near-full-volume-for-binary-readings-of-a-stable-recurrence.md#entropy-with-most-probabilities-at-the-two-extremes) at these scales. The bit probabilities are in $[p,1-p]$ with at most $d$ exceptions to the endpoints. In the [Fourier estimate there](near-full-volume-for-binary-readings-of-a-stable-recurrence.md#the-largest-atom-for-varying-bit-probabilities) use $p$ for the small cutoff, $p^{-4}$ for the initial weight and $w$ early columns among $m$ sites. Then $m/w\gg A^2=\eta^{-8}$, $\lambda\ll p^{10}$, and the two exponential losses are

~~~math
           O(w e^{-c' p^{-3}}+m e^{-c' p^2/\lambda})=O(\eta Y),
~~~

since $m/Y=O(A^{11})$. The diagonal perturbation and the two moment errors in that entropy proof are $O(d(p+\lambda/p^2+\sqrt\lambda/p^4))=O(d\eta)$. These are all uses of its size assumptions. The log Gram volume is $`F_m`$, and transforming the bit variance $p(1-p)$ into sign variance gives exactly (5).

For $`\xi=P_m(\epsilon-\mu')`$ the conditional mean is zero and the conditional second moment is at most $d(\rho+2\lambda)$ by the column bounds and the $d$ exceptions. Thus

~~~math
    R^{-1}(Z-P_nb-X_1)=W+\xi-e,\qquad
           e=R^{-1}P_0(b'_0-a_0)+P_m e_0,\qquad \|e\|\ll\sqrt d.
~~~

This proves the first line of (4) by the triangle inequality in mean square. The conditional entropy given $`X_1,W`$ has the bound (5) since $R$ is invertible. Given $`Z,X_1`$ we can estimate $W$ with error $\xi$, since $e$ is known. Given $Z$ we can estimate $`X_1`$ with error whose image under $R^{-1}$ has second moment at most $`d(\sigma_0^2+O(1))`$ by independence of $W$ and $`X_1`$. Gaussian maximum entropy gives

~~~math
 \begin{aligned}
  I(W;Z\mid X_1)&\ge\mathsf h(W)-\tfrac d2\ln(2\pi e(\rho+2\lambda)),
  \\ I(X_1;Z)&\ge\mathsf h(X_1)-\ln|\det R|
                    -\tfrac d2\ln(2\pi e\sigma_0^2)-O(d/A).
 \end{aligned}
~~~

Adding to (5) cancels both the small variance and the intermediate Gaussian scale, up to $O(d(\lambda/\rho+1/A))$. This proves (4).

## Integrating over the same quotient

Use the [integrated entropy calculation (3)–(4)](a-projected-center-at-the-logarithmic-penalty.md#integrating-the-posterior-over-the-center) with $U$ uniform on $E\mathcal C$ modulo $2J$ and $b$ the chosen vertex for an available lift. With $`D_0`$ the digit class modulo $\Lambda$, the integer kernel $`T_n\subseteq M\subseteq\Lambda`$ ensures that $Z$ determines $`D_0`$ by saturation, since two sign vectors giving the same $Z$ differ by twice an element of $`T_n`$. At fixed $`D_0`$, $Z$ is in one coset of $`2P_n\Lambda`$. In the notation of that calculation the fiber lattice is $2\Gamma$ for $`\Gamma=P_n M`$, independent of $\Lambda$. It has log covolume before doubling $`\ln\det M-F_n`$ and $e^u\Gamma^\vee$ is weakly stable. These facts use only optimality in the original kernel.

For clarity the integral of the comparison weight $`\exp(-\|Z-P_nb(U)\|^2/(2\sigma^2))`$ over the center domain and the prescribed coset is at most

~~~math
        \frac{(\sqrt{2\pi}\sigma)^d}{2^{d-k}\det\Gamma}
                           \Theta_{\Gamma^\vee}(1/(\pi\sigma)).
~~~

Indeed sum in the fibers over $2J$ by the centered theta bound and unfold the remaining $k$ Gaussian directions. The theta convention is $`\Theta_B(t)=\sum_{v\in B}\exp(-\|v\|^2/(2t^2))`$, so the log of the last factor is $O(d e^{-c\sigma^2})$. Subtract from $\mathsf h(U)+\mathsf H(Z\mid U)$ the conditional entropy given $`D_0`$, which is at most the log integral plus $d/2+O(\eta d)$ by relative entropy and (4). This proves

~~~math
       S_j(\Lambda)\ge \mathsf H(D_0)
           \ge\ln\det M+\ln V_{2J}(E\mathcal C)-k\ln2-O(\eta Y).
~~~

Finally $E\mathcal C$ contains $2j(1-\eta)K$. Divide by two and use the quotient dilation inequality to lose at most $O(\eta k)$. As $k\ll Y\ll X$ this proves (1).

## The four counts of a pair

For two coprime monic unit polynomials $U,V$ use $P=UV$ at small joint log rate. Take $`J_0=E\Lambda_n`$ for the joint kernel and $`J_U,J_V`$ for the images of the two individual kernels. Write $`S_U,S_V,S_0`$ for the three binary log counts, and $`S_c`$ for the log count modulo the **sum** of the two kernels. Then (1) gives

~~~math
 S_U+S_V-S_0-S_c=
       \ln\frac{V_{J_U}(K)V_{J_V}(K)}
                      {V_{J_0}(K)V_{J_U+J_V}(K)}
          +O(s^{1/48}X).
~~~

All four bodies and both numerator and denominator dimensions agree. The number of common classes by itself gives the [discrete lower bounds by changing selected bits](overwriting-bits-to-count-missing-pairs-of-ordinary-readings.md#the-finite-bounds). For an individual minimizing input, (2) will instead be used with a [bound on the whole codimension](a-summable-doubling-bound-at-every-ordinary-minimum.md).
