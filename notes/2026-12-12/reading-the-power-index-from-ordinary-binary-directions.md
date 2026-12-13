# Reading the power index from ordinary binary directions

Let $m=\lfloor(\log_2p)/2\rfloor$, $r=\lfloor\sqrt m\rfloor$, and write $A_l(y)$ for the sums of subsets of the first $l$ powers of $y\in\mathbb F_p^\times$, starting at 1. Suppose the ordinary counts satisfy

```math
 \log |A_r(y)|\le0.20r,\qquad
 0.16m\le \log|A_m(y)|\le0.20m .
```

Put $D=A_m(y)-A_m(y)$ and let $R$ consist of the ratios of two nonzero elements of $D$. Let $N$ be the maximum **number of terms** of a geometric progression of distinct elements of $R$. Let $N_y$ denote that maximum when the common ratio is required to be $y$.

At every sufficiently large prime the short prefix gives a nontorsion algebraic unit $u$ reducing to $y$. Write $K=\mathbb Q(u)$, $d=[K:\mathbb Q]$, and let $b$ be the largest integer for which $u=\zeta\eta^b$ with $\eta\in K$ and $\zeta$ a root of unity in $K$. There is an absolute $d_0$ such that

```math
 N_y=2m+O(d\log(2m)),\qquad
 N=2bm+O(bd\log(2m))\quad(d\ge d_0).
```

In particular $b$ is the nearest integer to $N/(2m)$ when $d\ge d_0$ and $p$ is sufficiently large, uniformly in the mark. The original step always has $N_y/(2m)\to1$. When $d<d_0$ one has the unconditional bound $N=O(m)$. The constants in this note are absolute. The estimates require neither an order condition on $y$ nor removal of a set of primes.

## What the short block certifies

Two binary words of length $r$ agree at $y$. Their difference, after trimming zero ends and normalizing sign, is a monic polynomial with coefficients in $`\{0,1,-1\}`$ and constant coefficient $\pm1$. Choose a monic irreducible factor vanishing at $y$ modulo $p$, with root $u$. Then $d\le r$, and $H=\log M(u)\le\tfrac12\log r$ by Jensen's inequality and Parseval. For any nonzero native difference at width $r$, its absolute norm is bounded by $r^d e^{(r-1)H}<p$. Accordingly both binary partitions at width $r$ agree. Here a nonzero algebraic integer reducing to zero has norm divisible by $p$. We may use any prime of the full ring of integers above the marked ideal to interpret reductions in its residue field.

For $s\ge0$ let $z=\sqrt{1-e^{-2s}}$ and $I(s)=z\mathop{\mathrm{arctanh}}(z)-s$. At every width $l$ the native binary support has size at least $e^{lI(H)}$ by the maximum-atom inequality. The function $I$ is increasing and concave, $I(0)=0$ and $I(0.30)>0.24$. Hence $H<0.30$. These numerical inequalities also follow from the positive series for $I$ in $z$, starting with $z^2/2+z^4/12$. [Maximum-atom bound and concavity](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For an embedding $\sigma$ set $Q_\sigma=m\max(1,|\sigma u|)^{m-1}$, which bounds the absolute value of each binary endpoint and each signed difference. Their log product is $L=d\log m+(m-1)H$. Now $4L+d\log2<\log p$ because $d\le\sqrt m$ and $4(0.30)<2\log2$. The norm test transfers the entire width-$`m`$ partition. Counting cubes of side $1/4$ in the embedding box gives $\log|A_m(y)|\le L+O(d)$, since two distinct algebraic integers in one cube would have difference of absolute norm less than one. Consequently $0.15\le H<0.30$ eventually, so $u$ is nontorsion.

Each slope has a unique lift to a ratio of native differences. Cross multiplication between two representations costs at most $2^d e^{2L}$ in absolute norm. Its lift has relative logarithmic height $H_K(t)=d h(t)\le L$ by the projective height formula on its two integral coordinates. The three-term identities $r_{i-1}r_{i+1}=r_i^2$ among slopes lift simultaneously by the four-factor bound $2^d e^{4L}<p$. For prescribed ratio $y$ the successive lifts differ by a factor of $u$, by the two-factor bound with an extra $e^H$. [Details of the ratio and product comparisons](geometric-progressions-in-the-directions-of-a-subset-sum-grid.md#small-differences-and-their-ratios)

## Counting a progression in either direction

Any $k+1$ distinct terms of a geometric progression therefore lift to $t,tw,\ldots,tw^k$ with $kH_K(w)\le2L$. In particular $N_y\le 1+2L/H$. The slopes contain $y^j$ for every $|j|\le m-1$, by taking ratios of single sites. These are distinct by uniqueness and nontorsion, which gives the assertion for $N_y$.

Write $u=\zeta\eta^b$ with the image of $\eta$ primitive in the free abelian group of units modulo roots of unity. It has $H_K(\eta)=H/b$. Every nontorsion $w$ multiplicatively dependent with $u$ is a unit and satisfies $H_K(w)\ge H/b$, by taking its coordinates in this free group. If they are independent, the two-height theorem gives

```math
 H H_K(w)\ge d\,(33600\log(3d))^{-36}.
```

In particular $H_K(w)>1$ for all sufficiently large $d$. For torsion $w$ of order $q$, distinctness limits the length to $q\ll d\log(2d)$. Indeed $\varphi(q)\le d$, $q\le2d^2$ and $q/\varphi(q)\le1+\log_2 q$, the last inequality obtained by ordering the distinct primes dividing $q$. This gives $N\le1+2bL/H$ for sufficiently large $d,m$. For $d$ bounded, Northcott finiteness gives an absolute positive lower bound for the height of a nontorsion step in that degree range. [Amoroso and Viada, Corollary 1.6](https://iris.unito.it/retrieve/0630f714-d1ca-4a2c-bf92-9b8e6623c880/Commentarii3.pdf)

## Realizing the primitive step with ordinary bits

Choose $l=\lceil C d\log(2m)\rceil$ for a sufficiently large absolute $C$, so $l<m$. For **every algebraic integer** $v\in K^\times$ with $H_K(v)\le H$, cube counting in the full ring of integers gives

```math
 \log |A_l(u)+vA_l(u)|
 \le d\log(C_1l)+(l-1)H+H_K(v)
 \lt 2l I(H)\le 2\log|A_l(u)|.
```

Here the coordinate radii are $2l\max(1,|\sigma u|)^{l-1}\max(1,|\sigma v|)$. The strict inequality follows from $2I(H)-H\ge c>0$ on $[0.15,0.30]$, by concavity and the bound at $0.30$. Two pairs collide. Thus $v$ is a ratio of two nonzero native differences at width $l$. This works for elements of the full integer ring even when their representatives in the power basis of $u$ have denominators.

For $j=bt+a$, $0\le a<b$ and $0\le t\le m-l$, take $v=\zeta^{-t}\eta^a$. Its relative height is at most $H$. Multiplying the numerator of its difference ratio by $u^t$ shifts all sites into the full width and supplies the slope $\eta^j$. Inversion supplies the negative exponents. Every denominator remains nonzero modulo the marked prime by the width-$`m`$ norm bound. All these residues lie in $\mathbb F_p$ because they are ratios of original differences. Uniqueness of lifting keeps the native slopes distinct, giving $N\ge2b(m-l)+1$.

Dobrowolski's bound gives $b\ll(\log(3d))^3$ from $H_K(\eta)=H/b$, since the degree of $\eta$ is at most $d$ and the relative height dominates its logarithmic Mahler measure. Thus $bd\log(2m)=o(m)$ uniformly, proving the rounding assertion. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

## What would prove the gap

Lehmer implies $`b\le0.30/H_*`$, where $`H_*`$ is the infimum of log measures of nontorsion algebraic units. Conversely, suppose $`H_*=0`$. Take a nontorsion unit $\alpha$ of arbitrarily small log measure $h$, normalized so every positive power generates the same field. This normalization can preserve log measure by taking products over conjugates whose quotients are roots of unity. Set $k=\lfloor0.195/h\rfloor$ and $u=\alpha^k$. For small enough $h$ we have $0.19\le H=kh\le0.195$. At fixed $u$ the width-$`s`$ binary rate lies between $I(H)$ and $H+O_u(\log(2s)/s)$ by the atom and box estimates. Since $I(0.19)>0.16$, both measured windows pass for all sufficiently large widths $r,m$. The power index in $K=\mathbb Q(u)=\mathbb Q(\alpha)$ is at least $k$. Along these choices the degree must become unbounded by Northcott finiteness for $\alpha$. [Power normalization](../../solved-conjectures/research/lehmer-mahler-measure/removing-every-bounded-signed-relation-from-a-small-mahler-measure-witness.md#a-prime-exponent-that-eliminates-all-sparse-relations)

For each fixed seed a positive fraction of primes in each sufficiently large dyad admits a degree-one reduction, for instance by complete splitting in the normal closure. The native binary counts at both widths survive there by the same norm bound. Thus the uniform finite-field estimate $N=O(\log p)$ for these ordinary grids is equivalent to Lehmer, and failure would give arbitrarily large recovered integers on a positive fraction of every large dyad for each prescribed threshold. The remaining bound concerns the divisibility of a single unit in its own field. All progressions with multiplicatively independent steps already satisfy a uniform $O(\log p)$ bound.

For an elementary illustration take $w=(1+\sqrt5)/2$ and $u=w^2$. The first power of $u$ missing from the native width-$`m`$ slope set is $u^m$. For $w$ the first missing exponent is $2m-1$. Even powers through $2m-2$ are single sites, and $w^{2t+1}=u^{t+1}-u^t$ for $0\le t\le m-2$. At the real embedding every nonzero signed difference has modulus at least one, since $u>2$ and its leading term dominates the lower terms. The maximum modulus is $(u^m-1)/(u-1)<w^{2m-1}$. These claims illustrate the change of step without the size hypotheses above. At the prime $2^{61}-1$, direct enumeration at widths 6, 8, 10 and 12 gives first missing exponents $(6,11),(8,15),(10,19),(12,23)$ for the two respective steps.
