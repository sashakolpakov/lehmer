# The square-root-normalized cost of reciprocal units

For a nontorsion reciprocal algebraic unit of even degree $d\ge8$, with minimal polynomial $F$ and conjugates $\alpha_i$, put

~~~math
Z_F(t)=\prod_{i=1}^d(1+|\alpha_i|^t),\qquad S_F(t)=\frac{\log Z_F(t)}{\sqrt t},\qquad t\ge1.
~~~

**Theorem.** Over all such units of degree at most 54, and also over all such units of arbitrary degree with exactly one exterior conjugate, the minimum at integer widths is

~~~math
\frac{\log\big(256(2+\lambda^{35}+\lambda^{-35})\big)}{\sqrt{35}}=1.89897578\ldots,
~~~

where $\lambda$ is Lehmer's degree-ten Salem number. Over real widths the same polynomial attains its minimum at $34.69299<t<34.69301$, with value between $1.89895$ and $1.89896$.

For the unrestricted minimum it suffices to compare this trial with a finite set of polynomials satisfying **all** of the following conditions. The degree is even and $56\le d\le154$. Distinct conjugates have no root-of-unity quotient. At least two conjugates lie outside the unit disk. The Mahler measure satisfies $1<M(F)<\exp(2.991/d)$ and $M(F)<1.055$. Only widths $t<10000$ need checking. The minimization over these surviving polynomials is open. This cutoff applies to the square-root normalization in the definition of $S_F$.

## A bound from the number of circle roots

Put $H=\log M(F)$. Remove $c$ conjugates of modulus one, where $c$ can be any integer up to the number of such conjugates, and put $v=d-c$. The sum of the absolute log radii of the remaining conjugates is $2H$. Unit norm and Jensen's inequality for the convex function $\log(2\cosh x)$ give

~~~math
\log Z_F(t)\ge c\log2+v\log(2\cosh x),\qquad x=tH/v.
~~~

The squared lower bound for $S_F(t)$ is $H$ times $v[(c/v)\log2+\log(2\cosh x)]^2/x$. This last factor has its unique minimum where $2x\tanh x-\log(2\cosh x)=(c/v)\log2$. Indeed the left side increases strictly on $x>0$ from $-\log2$ to infinity. At $c=0$ this gives $`S_F(t)^2>1.206\,dH`$. At $(c,v)=(8,2)$ it gives the exact minimum for the Salem trial since the two nonzero log radii are opposite. The real minimizer lies between 34 and 35, and comparison at those two integers gives the stated integer minimum. We use $1.899$ as a strict upper bound on both trial values. Any improvement must therefore satisfy $dH<1.899^2/1.206<2.991$. [Certified interval comparisons](verify_square_root_radius_cutoff.py)

## Degrees through 54

An exponent substitution $F(T)=G(T^k)$ with $k>1$ strictly increases the cost at every width by $(1+r^{t/k})^k>1+r^t$ for each root modulus $r$ of $G$. Also $M(F)=M(G)$. When $M(F)<1.3$ the descended polynomial still has degree at least eight by Boyd's exhaustive data and the elementary quadratic bound. Thus for this measure range it suffices to use the catalogues that omit exponent substitutions.

For $M<1.3$ in degrees through 44, the complete list has 941 rows with at least eight circle roots and $M\ge\lambda$. Pairing exterior radii with their inverses gives $Z_F(t)\ge2^c(M^t+2+M^{-t})$, so each costs at least the trial at every $t$. The three remaining rows have $c\ge6$ and $M>5/4$. Since $\log Z_F(t)\ge c\log2+tH$, they have $`S_F(t)^2\ge4c\log2\,H>1.899^2`$. The proved substitution-free minima in degrees 46 through 54 have $M>1.23$, hence $dH>2.991$. [Catalogue theorem](https://doi.org/10.1080/10586458.2008.10128872) · [Exact coefficient checks](the-first-switch-in-the-prime-stride-minimum.md#the-finite-catalogue-comparisons)

For $M\ge1.3$, the inequality $dH<1.899^2/1.206$ excludes every $d\ge12$. At $d=10$ it forces $M<1.36$, and at $d=8$ it forces $M<1.46$. Power-substituted reciprocal examples in these two degrees would descend to degree two, four or five, where reciprocal nontorsion measures exceed $1.46$. Boyd's Table 1 shows that the degree-ten rows with $1.3\le M<1.36$ have at least six circle roots. Its degree-eight rows with $1.3\le M<1.46$ have $M>1.35$ and at least four circle roots. The bound $`4c\log2\,H`$ suffices in degree ten. The earlier Jensen estimate with $(c,v)=(4,4)$ gives $S_F(t)>1.899$ in degree eight. [Boyd, Table 1, pp. 1373–1374](https://doi.org/10.1090/S0025-5718-1980-0583514-9)

## Removing the infinite tail

If $d\ge56$, a candidate that matches or improves the trial has $M<1.055$. Suppose two distinct conjugates have torsion quotient, and choose $k$ for which their $`k`$th powers coincide. Write $E=\mathbb Q(\alpha^k)$, $e=[\mathbb Q(\alpha):E]>1$, and $\gamma=N_{\mathbb Q(\alpha)/E}(\alpha)$. Over each embedding of $E$ the $e$ conjugates above it have equal modulus, with product of moduli $|\gamma_j|$. Thus their cost exceeds $1+|\gamma_j|^t$ and $Z_\alpha(t)>Z_\gamma(t)$. The norm is a nontorsion unit because $\gamma^k=(\alpha^k)^e$. Moreover $M(\gamma)^{[E:\mathbb Q(\gamma)]}=M(\alpha)$ by the same grouping. The norm has smaller degree and remains reciprocal by Smyth's theorem since $M(\gamma)<1.055$. Its degree is at least eight by the small-degree bounds. Iteration reduces to distinct conjugates with no torsion quotient. A unit with a unique exterior conjugate already has that property, since a Galois automorphism can take either member of a putative equal-modulus torsion pair to the unique exterior root. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

For such a unit all powers preserve degree. Voutier's determinant lower bound, equation (1) on page 12, applies without degree descent. With $p_i$ the $`i`$th prime, its lower bound for $H$ at parameters $k,s$ is

~~~math
V_d(k,s)=\frac{2k\sum_{i=1}^s\log p_i+(k^2+s)(3.108-8.6d^{-2/3}-\log(d(k+s)))+
\sum_{i=0}^{k-1}\log((2i+1)(i!)^2)}{2(k+s)(k+\sum_{i=1}^s p_i)}.
~~~

At every even $156\le d<700$, $dV_d(7,14)>1.899^2/1.206$. From $d=700$ onward Voutier's Corollary 2 gives $dH>2d/\log^3(3d)$, which increases and already exceeds the same threshold at 700. For every even $56\le d\le154$, setting $h_d=\max(V_d(6,11),V_d(7,14))$ gives both $h_d>0.019$ and $`4(d-2)\log2\,h_d>1.899^2`$. The latter comparison excludes all remaining units with exactly one exterior conjugate. The former gives $`S_F(t)\ge\sqrt{t}\,H>1.899`$ at $t\ge10000$. [Voutier, equation (1) and Corollary 2](https://arxiv.org/pdf/1211.3110) · [Arb interval certificate](verify_square_root_radius_cutoff.py)

The coefficient at index $i$ of any remaining monic polynomial satisfies $|a_i|<1.055\binom di$, so the polynomial list is finite. For integer $t$ each comparison with the trial is decidable. Both $Z_F(t)$ and $Z_\lambda(35)$ are positive algebraic numbers greater than one. If $\sqrt{t/35}$ is rational, clear its denominator and compare algebraic powers. If it is irrational, Gelfond–Schneider excludes equality with $Z_\lambda(35)^{\sqrt{t/35}}$, so refining log intervals eventually separates the scores. This exhibits the finite computation still needed to determine the unrestricted integer minimum.
