# Counting binary Fourier shells across a gap in the dual minima

Let $p$ be prime, $x\in\mathbb F_p^\times$, and choose integral representatives $v=(1,x,\ldots,x^{m-1})$. The centered phase vectors $t_h$ of the $p$ frequencies $h$ represent the cosets of

```math
 \Lambda=\mathbb Z^m+\mathbb Z v/p,\qquad
 L=\Lambda^*=\{u\in\mathbb Z^m:u\cdot v=0\bmod p\}.
```

For the uniform binary block its Fourier loss is $D(h)=1-\prod_i\cos^2(\pi t_{h,i})$. We count residues with multiplicity one per frequency. For $0\le a<b$, let $N(a,b)$ count the frequencies with $1-e^{-\pi^2a^2}<D(h)\le1-e^{-\pi^2b^2}$. The zero mode is excluded even when $a=0$. [Binary block Laplacian](one-binary-word-list-for-the-laplacian-of-every-short-block.md#relative-error-at-every-frequency)

## Orthogonal section and covering radius

Suppose $j<m$ independent vectors of $L$ have norm at most $R$ and $S=\lambda_{j+1}(L)>R$. Let $V$ be their span, $B=L\cap V$ the saturated section of the dual, $K=V^\perp$, $k=m-j$, and $M=\Lambda\cap K$. If $S^2>jR^2/4$, put

```math
  S_0=\sqrt{S^2-jR^2/4},\qquad \delta=\frac{k}{2S_0}.
```

Then

```math
     \det M=\frac{\det B}{p},\qquad
     \lambda_1(M^*)\ge S_0,\qquad \rho(M)\le\delta .                   \tag{1}
```

Determinants and duals here use Euclidean measure in the respective spans, and $\rho$ denotes the covering radius. When $j=0$ take $B=0$, $\det B=1$, $S_0=\lambda_1(L)$ and omit the cutoff $1/R$. For $j>0$ every point of $\Lambda$ of norm strictly below $1/R$ is in $M$, since its integral pairings with the chosen short vectors all vanish. If $j=m$ the same argument leaves only the origin below that cutoff.

To prove (1), extend a basis of $B$ to a basis of $L$. The projections of the added vectors onto $K$ are a basis of the projected lattice, whose dual in $K$ is $M$ by the integral pairing. Orthogonal factorization gives $`\det L=\det B\det(M^*)=p`$. Every point in $V$ lies within $\sqrt j R/2$ of $B$. Indeed, independently round its coefficients in the *chosen short vectors* up or down with their original expectations. The expected squared error is at most the sum of their squared norms divided by four. Each nonzero projected lattice vector therefore has a lift whose squared norm is at most its own squared norm plus $jR^2/4$. This lift is independent of the $j$ short vectors and has norm at least $S$. Euclidean transference in $K$ gives $`\rho(M)\lambda_1(M^*)\le k/2`$. In particular $S\ge\sqrt j R$ suffices for a mesh of order $k/S$. [Euclidean transference bound](https://doi.org/10.1007/BF01445125)

## Counts for the exact loss

Take $b\le1/4$, with $b<1/R$ when $j>0$. Let $P$ be orthogonal projection onto $K$, let $\omega_k$ be the Euclidean unit ball volume, and put

```math
  C_K(a,b)=\frac{p\,\omega_k(b^k-a^k)}{\det B},\qquad
  E=\frac{(1+C\delta/b)^k-1}{1-(a/b)^k}
```

for an absolute constant $C$. Uniformly in the dimension, section, mark and shell thickness,

```math
 \frac{N(a,b)}{C_K(a,b)}
 =1-\frac{\pi^2}{4}\frac{\sum_i P_{ii}^2}{k+2}
       \frac{b^{k+2}-a^{k+2}}{b^k-a^k}
       +O(b^4+E).                                                       \tag{2}
```

There is also an estimate for growing $k$ that gives a limiting volume ratio at a fixed positive $b$. With $\eta_K=k^{-1}\sum_i P_{ii}^2\in[k/m,1]$,

```math
       \frac{N(a,b)}{C_K(a,b)}
          =\exp\!\left(-\frac{\pi^2}{4}\eta_K b^2\right)
             +O(b^2/\sqrt k+E).                                        \tag{3}
```

The mesh error is $o(1)$ whenever $`\delta=o(\min\{b/k,b-a\})`$. Thus for $S\ge\sqrt j R$ it suffices that $Sb/k^2\to\infty$ and $S(b-a)/k\to\infty$. Under these conditions a shrinking $b$ gives $N(a,b)\sim C_K(a,b)$ in arbitrarily growing dimension. For fixed $b$ and $k\to\infty$, (3) keeps the directional correction to the quadratic approximation. Both formulas concern the actual Fourier loss at the specified endpoints. Previous consecutive-shell estimates recover an algebraic degree under a small-energy hypothesis at the original width. Here the dimension is the codimension of the supplied dual section. [Consecutive shells and the marked recurrence](../2026-12-12/reading-the-degree-from-two-consecutive-energy-shells-at-one-prime.md)

To control the mesh, write $g(z)=-2\ln\cos(\pi z)$ on $|z|<1/2$ and let $A(s)$ be the centered convex body in $K$ where $\sum_i g(t_i)\le\pi^2s^2$. Since $g(z)\ge\pi^2z^2$, the ambient sublevel lies in the Euclidean ball of radius $s$. Its lattice points are all in $K$ at the radii in question and give distinct centered frequency representatives. Also $A(s)$ contains the ball of radius $c s$ for an absolute $c>0$, by the quadratic upper bound for $g$ on $[-1/4,1/4]$. A Voronoi cell of $M$ extends at most $\delta$ from its center. Expanding and contracting $A(s)$ by factors $1+\delta/(cs)$ and $(1-\delta/(cs))_+$ bounds the total volume of the cells centered in $A(s)$. The difference between this total and $`\mathop{\mathrm{vol}}_K A(s)`$ is at most $\omega_k[(s+C\delta)^k-s^k]$. At $s=0$ the one cell has volume at most $\omega_k\delta^k$. Subtracting the two cumulative estimates gives the error $O(E)$.

## Curvature of a thin shell

For a unit direction $u$ in $K$ let $r=r(s,u)$ solve $\sum_i g(ru_i)=\pi^2s^2$, and write $M_l=\sum_i u_i^l$ for even $l$. Set $c_4=\pi^2/12$. Taylor's theorem applied to $g$ and its derivative gives uniformly for $0<s\le1/4$

```math
   r/s=1-c_4s^2M_4+O(s^4M_6),\qquad
   \partial_s r=1-3c_4s^2M_4+O(s^4M_6).
```

Indeed $g(z)=\pi^2z^2+\pi^4z^4/6+O(z^6)$, $r\asymp s$, and $M_4^2\le M_6$ by Cauchy–Schwarz. For uniform $u$ on the unit sphere of $K$, the spherical moments give

```math
  \mathbb E M_4=\frac{3\sum_i P_{ii}^2}{k(k+2)},\qquad
  \mathbb E M_6=\frac{15\sum_i P_{ii}^3}{k(k+2)(k+4)}
                       \le\frac{15}{(k+2)(k+4)}.
```

The derivative of $`\mathop{\mathrm{vol}}_K A(s)`$ divided by $k\omega_k s^{k-1}$ is $\mathbb E[(r/s)^{k-1}\partial_s r]$. Since $r/s\le1$, the second-order remainder on expanding its power is bounded by $O(k^2(1-r/s)^2)$. The derivative ratio is therefore $1-(\pi^2/4)\eta_K s^2+O(s^4)$ with absolute error constant. Integration from $a$ to $b$ proves the volume term in (2), including shells of arbitrarily small thickness.

For (3) one has $`\mathop{\mathrm{Var}}(M_4)=O(k^{-3})`$. To verify this, for a standard Gaussian $Z$ in $K$, the covariance of $Z_i^4,Z_l^4$ equals $72P_{ii}P_{ll}P_{il}^2+24P_{il}^4$. Summation gives $`\mathop{\mathrm{Var}}(\sum_i Z_i^4)\le96k`$ since $\sum_{il}P_{il}^2=k$. The Gaussian radius is independent of its direction and its eighth moment is $k(k+2)(k+4)(k+6)$. Dividing bounds the angular variance as claimed. Now $\ln(r/s)=-c_4s^2M_4+O(s^4M_6)$. Both the exact logarithm and its leading term are nonpositive. The exponential is 1-Lipschitz there, so replacing $(r/s)^{k-1}$ by $\exp[-c_4(k-1)s^2\mathbb E M_4]$ costs $O(s^2/\sqrt k+s^4/k)$ in mean. The remaining derivative factor costs $O(s^2/k)$, yielding $\exp[-(\pi^2/4)\eta_K s^2]+O(s^2/\sqrt k)$ for the derivative ratio. Under the normalized radial weight $s^{k-1}$ on $[a,b]$, the mean of $b^2-s^2$ is at most $2b^2/(k+2)$. This proves (3).

## Where the gap hypotheses matter

In dimension two take $x=B_0\bmod p$ with $B_0\ge2$ fixed and $R=\sqrt{1+B_0^2}$. The dual contains $(-B_0,1)$, the orthogonal lattice has spacing $R/p$, and its next independent dual minimum is at least $p/R$ by the integral determinant. The affine slice with pairing one contains a lattice point within $R/(2p)$ along the slice of its perpendicular foot, by translating $(0,1)$ with the orthogonal lattice. Its norm is at most $\sqrt{R^{-2}+(R/(2p))^2}$. Hence the exact collapse radius $1/R$ cannot be increased by a fixed factor even with an arbitrarily wide gap.

Large order alone does not provide an internal gap. More quantitatively, let $m\to\infty$ with $p^{1/m}\to\infty$, as for $m=\lceil\ln\ln p\rceil$. At all but $o(p)$ marks,

```math
           \lambda_1(L)\ge c\sqrt m\,p^{1/m},\qquad
           (S/R)^{m-j}\le C_1^m\quad(1\le j\lt m) .                       \tag{4}
```

Indeed each nonzero integral vector of norm at most $`T=c\sqrt m\,p^{1/m}<p`$ excludes at most $m-1$ marks by the polynomial root bound. Surrounding lattice points with unit cubes bounds their number by $\omega_m(T+\sqrt m/2)^m\le 2^{-m}p$ for a sufficiently small absolute $c$ and large $p^{1/m}$. Minkowski's second theorem and $\omega_m\ge(2/\sqrt m)^m$ then give $\prod_i(\lambda_i/\lambda_1)\le C_1^m$. Each of the final $m-j$ factors is at least $S/R$, proving (4). For fixed $m\ge2$ the same proof leaves a positive fraction of marks where every ratio of successive minima is bounded in terms of $m$. Only $O((\ln p)^4)$ marks have multiplicative order at most $2\lceil\log_2p\rceil^2$.

In (4), the sufficient shell-resolution regime $Sb/k^2\to\infty$ with $b<1/R$ requires $k\ln k=O(m)$, hence $k=O(m/\ln m)$. The same marks have a full-dimensional estimate from $j=0$, since then $`\delta\ll\sqrt m\,p^{-1/m}`$. Whenever this upper bound is $`o(\min\{b/m,b-a\})`$, (3) gives $N(a,b)\sim p\omega_m(b^m-a^m)e^{-\pi^2 b^2/4}$. The count holds in particular at fixed radii for $m=\lceil\ln\ln p\rceil$. A uniform assertion over the remaining marks requires information on their successive minima or another counting argument.
