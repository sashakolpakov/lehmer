# Quadratic sums at the companion cusps of the binary support function

Let $p$ be an odd prime, $a_i=x^i$ for $0\le i<m$, and let $U=\sum_i\epsilon_i a_i$ for independent uniform signs. Write $\mu(u)=\Pr(U=u)$, $C=\sum_u\mu(u)^2$, $Y=|\operatorname{supp}\mu|$, and $e_p(u)=\exp(2\pi i u/p)$. Centering the ordinary binary words preserves both $C$ and $Y$. For each $r\in\mathbb F_p$ form the single prescribed number

~~~math
             Z_r=\left|\mathbb E e_p(rU^2+r^2U)\right|^2.
~~~

For any $0\le b<1/2$ and $\tau>0$, at **every prime and width**,

~~~math
 \#\{r: Z_r>\tau\}\le bp
 \quad\Longrightarrow\quad
 C\le\frac{\tau+p^{-1/2}+\sqrt b\,p^{-1/4}}{1-\sqrt{2b}},
 \qquad Y\ge1/C.                                                      \tag{1}
~~~

In particular when $\tau=p^{-\delta}$ this gives $Y\gg_b p^{\min(\delta,1/4)}$. Conversely, if $C=p^{-o(1)}$ along a sequence, at least $(1/2-o(1))p$ readings exceed any $\tau=o(C)$. If $H=\sum_i a_i^2\ne0$, these are the absolute squares of normalized components of the binary endpoint theta series, one specified component at each of the $p-1$ companion cusps. The cusp value of the symmetric support function itself is identically $p$ at all these cusps. The components retain information that this symmetric value loses.

## One quadratic path through the components

For $r,t\in\mathbb F_p$, put $Z(r,t)=|\sum_u\mu(u)e_p(ru^2+tu)|^2$. Independent uniform $r,t$ give the exact identities

~~~math
 \mathbb E Z(r,t)=C,\qquad
 \mathbb E Z(r,t)^2=2C^2-\sum_u\mu(u)^4.                              \tag{2}
~~~

In the first equality the linear character requires the two sites to agree. In the second both the sum and the sum of squares of an ordered pair must agree with those of a second pair. At an odd prime this implies equality of the unordered pairs, since it gives equality of their products as well. The coincident four indices contribute once.

Now restrict to $t=r^2$. In either moment each term in the expansion averages a phase $e_p(Ar+Br^2)$. Unless $A=B=0$ its mean has absolute value at most $p^{-1/2}$, by linear orthogonality or the quadratic Gauss sum. The weights of all terms are nonnegative and sum to one. Thus both moments along this prescribed path differ from (2) by at most $p^{-1/2}$, simultaneously for all laws $\mu$. Splitting the first moment at $\tau$ and using Cauchy–Schwarz gives

~~~math
 C-p^{-1/2}\le\tau+\sqrt b\,(2C^2+p^{-1/2})^{1/2}
                 \le\tau+\sqrt{2b}\,C+\sqrt b\,p^{-1/4}.
~~~

This proves (1) and the claimed lower fraction in the slow regime.

A sampling version needs only $O(\ln p)$ independent pairs chosen **before the multiplier**. At one specified width, with probability $1-O(p^{-2})$ the same sample gives a constant-factor estimate of $C$ for all $p-1$ multipliers. To see this take $r$ uniform nonzero and $t$ uniform and independent. At each $r$ the mean over $t$ is $C$. The second moment is at most $2pC^2/(p-1)\le3C^2$. Paley–Zygmund gives $\Pr(Z\ge C/2)\ge1/12$, and Markov gives $\Pr(Z>48C)\le1/48$. For $L=\lceil10000\ln(2p)\rceil$ samples, Hoeffding's inequality and a union bound over $x$ ensure that the $\lceil L/20\rceil$-th largest reading lies between $C/2$ and $48C$ for every multiplier with the stated probability. For instance the smaller gap between $1/20$ and either tail bound exceeds $1/40$, and $2p\exp(-2L/40^2)=O(p^{-2})$. This samples the signed words through quadratic phases. The deterministic result (1) needs no sampling assumption.

## The cusp calculation

Use $N=16p^2$, $\gamma_k=\left(\begin{smallmatrix}1&0\\16pk&1\end{smallmatrix}\right)$, and the normalized odd-vector endpoint components $T_s$ on the level cover. At infinity $T_s$ has constant term $\mu(s)$. The $p$ points $[\gamma_k\infty]$ for $k\bmod p$ are the cusps in the fiber of infinity under $X_0(N)\to X_0(16p)$. Indeed its index is $p$, the stabilizing translation at infinity already belongs to both groups, and conjugating it by $\gamma_k$ gives lower-left entry $-(16pk)^2$. Thus all the displayed cosets give unramified cusp branches for this map. [Support function and theta components](the-exact-ordinary-binary-support-as-a-cusp-value.md) · [Coset representatives and theta transformation](../2026-12-15/the-relative-trace-of-the-cyclic-collision-value-at-the-square-torus.md#the-finite-quadratic-fourier-transform-of-the-collision-law)

Under $\gamma_k$ the $v$-th finite Fourier component of $T_s$ acquires the phase $e_p(-4kHv^2)$. This follows by the same two Poisson transformations as for a collision list: for a single endpoint list the twist is $va/p$, whose squared length supplies $H$. Odd rank can be made even by adjoining an unrestricted odd coordinate with zero twist, which cancels in the normalized quotient. At $\gamma_k\infty$ the resulting $s$-component therefore equals

~~~math
  T_{s,k}=\frac1p\sum_v\widehat\mu(v)e_p(-4kHv^2-sv)
    =\frac{g(-4kH)}p\sum_u\mu(u)e_p\!\left(\frac{(u-s)^2}{16kH}\right),
 \qquad g(A)=\sum_v e_p(Av^2),                                         \tag{3}
~~~

for $kH\ne0$, with $\widehat\mu(v)=\mathbb E e_p(vU)$. This uses completion of the square. Every $T_{s,k}$ is nonzero: after multiplying its last sum by $2^m$ one gets a sum of $2^m$ roots of unity, congruent to $2^m$ modulo $1-e_p(1)$. In fact $v_p(T_{s,k})=-1/2$ for the valuation $v_p(p)=1$ since $g(A)^2=\left(\frac{-1}{p}\right)p$. As $j$ has a pole at each cusp, the symmetric function $\sum_s jT_s/(1+jT_s)$ takes the value $p$ there. Its trace down to level $16p$ consequently has value $Y+p(p-1)$ at infinity. For $H=0$ every phase is one and each branch gives the original value $Y$.

For the deterministic path take $r=(16kH)^{-1}$, $s=-r/2$. Expanding $r(U-s)^2$ shows $p|T_{s,k}|^2=Z_r$. In particular one component per cusp suffices in (1). For a power list with $x^2\ne1$ one has $H=0$ precisely when $x^{2m}=1$. Thus every order above $2m$ is covered by the modular reading. Inequality (1) itself includes the isotropic orders.

## Field degrees at these cusps

For $s\in\mathbb F_p$ write $G_s=\mathbb E e_p((U-s)^2)$, so the final sum in (3) is a Galois conjugate of $G_s$. If $p>3$ and $q$ is the order of $\bar x$ in $D=\mathbb F_p^\times/\{\pm1\}$, then for $q>m+1$ and $m\ge2$,

~~~math
                    \mathbb Q(G_s)=\mathbb Q(e_p(1))
                     \quad\text{for every }s.                         \tag{4}
~~~

More precisely, for $q>1$, a proper subfield at $s=0$ requires $q\mid m$. A proper subfield at $s\ne0$ requires $m\equiv\pm1\pmod q$.

Indeed if $e_p(1)\mapsto e_p(k)$ fixes $G_s$, the counts $2^m\Pr((U-s)^2=v)$ are invariant under multiplication by $k$. The difference of their two integer coefficient polynomials has degree below $p$, vanishes at $e_p(1)$ and has coefficient sum zero. Since the minimal polynomial is $1+T+\cdots+T^{p-1}$ that difference vanishes identically. Some nonzero square has positive mass because the first sign site is nonzero. A nonsquare $k$ is therefore impossible. Write $k=b^2$. The law of $U$ is symmetric, so the law of $U+\epsilon s$ for a further independent uniform sign is obtained by distributing the mass of each nonzero square of $U-s$ equally between its two square roots, with zero left at zero. It is invariant under multiplication by $b$. In particular the absolute Fourier magnitude of this signed list at frequency $1$ equals the magnitude at $b$.

Let $M$ be the multiset on $D$ of the $m$ original sign classes, with the one additional class $\bar s$ when $s\ne0$. Writing $\tau_u$ for index multiplication on its multiplicity function, the Fourier equality and Franz's independence lemma imply

~~~math
                    (\tau_{\bar b}-1)(\tau_{\bar 2}-1)M=0.
~~~

Indeed one sign site contributes $|1+e_p(2a_i)|/2$. Each such factor is a quotient of two values $|1-e_p(j)|$, at doubled indices. The common shift by $\bar2$ is invertible; Franz's lemma says an integral zero-sum relation between these absolute values over sign classes has all exponents zero. [Independence argument for binary Fourier magnitudes](../../research/lehmer-mahler-measure/one-singular-value-identifies-a-high-order-binary-affine-walk.md#from-one-magnitude-to-a-set-of-powers)

Take any faithful character $\chi$ of the cyclic group $D$. If $k\ne1$, both $\chi(\bar b)-1$ and $\chi(\bar2)-1$ are nonzero. With $z=\chi(\bar x)$ it follows that $\sum_{j<m}z^j$ is zero for $s=0$ and equals $-\chi(\bar s)$ otherwise. The first case requires $q\mid m$. In the second case $|1-z^m|=|1-z|$ forces $z^m=z$ or $z^{-1}$, yielding the stated necessities and (4).

The constant $p$ at the companion cusps and the full degrees in (4) hold irrespective of the ordinary collision rate. Positive growth on the family in (1) follows from its explicitly many small cusp components. Showing that the requisite fraction is small in magnitude for every eligible multiplier at a density-one set of primes remains open.
