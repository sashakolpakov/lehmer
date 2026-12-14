# How quickly one complex pair gives distinct subset sums

Let $z$ be any nonreal complex number of modulus $e^h>1$, and let $D_a(z)$ be the largest number of positions among the first $a$ powers on which all binary sums are distinct. There are absolute constants $C,h_0>0$ such that for $0<h<h_0$, writing $L=\ln(1/h)$, every width satisfies
```math
 D_a(z)\ \ge\ \left\lceil
 \frac{2ah}{\ln2}\left(1-C\frac{\ln L}{L}\right)\right\rceil .
```
One periodic set works at every width after allowing a translation. Its period is $O(L/h)$, uniformly in the angle, even if $z$ approaches the real axis arbitrarily fast. Only the displayed conjugate is needed to select the sites. They give the same distinct binary sums at any original prime input whose signed relations lift to that conjugate. [Signed equality transfer](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

If a nontorsion algebraic unit has just one exterior conjugate pair, then its logarithmic Mahler measure is $H=2h$. The limiting retained fraction is at most $H/\ln2$ by the Minkowski embedding count for its subset sums. The result above thus bounds the relative deficit by $O(\ln\ln(1/H)/\ln(1/H))$ as $H\to0$, with absolute constants and no dependence on the degree. The earlier bounded-dimensional theorem gives the leading coefficient by a compactness argument. Here the scale spacing, number of sites per period, period length and radial error are controlled simultaneously. An absolute positive fraction for all eligible inputs remains open. [Leading coefficient in all fixed exterior dimensions](../2026-12-13/entropy-optimal-dissociated-masks-at-finitely-many-expanding-places.md)

## A pair of short arcs with uniform estimates

Choose $q$ by Dirichlet approximation with $1\le q\le\lceil h^{-1/2}\rceil$ and write $\omega\in[-\pi,\pi]$ for $q\arg z$ modulo $2\pi$. Then $\max(qh,|\omega|)\le8\sqrt h$ for sufficiently small $h$. In suitable real coordinates there are two curves $\gamma_i:[0,1/10]\to\mathbb R^2$. Their centers $u_i=\gamma_i(0)$ form a basis and their tangents $v_i=\gamma_i'(0)$ form a basis. Both basis matrices and their inverses have uniformly bounded norms, and the curves have uniformly bounded first two derivatives. Each point is within $C_0\sqrt h$ of an actual power of exponent at most $4/h$. We use the following explicit choices, adapting the [one-pair phase coordinates](../2026-12-09/a-two-power-alphabet-for-all-complex-expanding-angles.md#uniform-local-coordinates-for-two-powers).

* If $0<|\omega|\le qh$, write $\kappa=\omega/(qh)$ and use coordinates $(\Re w,\Im w/\kappa)$. The curve
```math
                t\longmapsto e^t(\cos(\kappa t),\,\sin(\kappa t)/\kappa)
```
  is sampled by powers with exponents divisible by $q$ at mesh $qh$. Take its arcs starting at 1 and 2. The absolute determinants of the two center and tangent vectors are $e^3|\sin(\kappa)/\kappa|$ and $e^3(1+\kappa^2)|\sin(\kappa)/\kappa|$.
* If $|\omega|>qh$, use ordinary coordinates, the parameter $t$ with mesh $|\omega|$ and the curve $`e^{t/|\kappa|}(\cos t,\mathop{\mathrm{sgn}}(\kappa)\sin t)`$. Take arcs starting at 1 and 2. The determinants have magnitudes $e^{3/|\kappa|}\sin1$ and $e^{3/|\kappa|}(1+|\kappa|^{-2})\sin1$.
* If $\omega=0$, the exact angular order divides $q$ and is at least three. Choose $0<b<q$ with $|\sin(b\arg z)|\ge1/2$. Use the two straight arcs $e^{1+t}$ and $z^b e^{1+t}$ near $t=0$, sampled in residue classes $0,b$ modulo $q$ at radial mesh $qh$. Their centers and tangents have uniformly bounded norms and determinant bounded away from zero.

These descriptions also control the cost of going back $j$ periods. For any period $s$ divisible by $q$, multiplication by $z^{-js}$ in the chosen coordinates has norm at most $C_1(1+jhs)e^{-jhs}$. Only the first case needs more than the Euclidean rotation bound. In that case the lower off-diagonal entry of the conjugated rotation has magnitude $|\sin(js\omega/q)/\kappa|\le jsh$ and the other off-diagonal entry has magnitude at most one. Changing to the tangent basis preserves these uniform bounds up to an absolute factor.

## Separating an alphabet on actual positions

Take a large integer $k$, set $B=2+1/k$, and put $\tau=c/k$ for a sufficiently small absolute $c>0$. On each of the two arcs select the $k$ points with parameters
```math
                    u_j=\tau B^{-j},\qquad 0\le j\lt k .
```
In tangent coordinates each point on arc $i$ equals its center plus $u_j$ times the $`i`$th coordinate vector, with an error bounded by $C_2 u_j^2$. Every nonzero signed difference between binary words on these $2k$ slots has norm at least $c_1 k^{-2}B^{-k}$ for an absolute $c_1>0$.

Indeed if the signed counts on the two arcs do not both vanish, the center contribution is a nonzero integer combination of a uniformly conditioned basis. The remaining offsets have total norm $O(\tau)$, leaving a fixed positive gap. Otherwise let $j$ be the first scale with a changed digit. In one of the changed coordinates the absolute linear contribution is at least $u_j(1-1/(B-1))=u_j/(k+1)$. The Taylor errors in both coordinates have total norm at most $C_3u_j^2$, by the geometric series. Taking $c$ small gives at least $u_j/(2(k+1))$, which proves the asserted gap.

Now set $k=\lfloor L/(3\ln2)\rfloor$. Rounding every slot to the nearest power on its arc changes any difference by at most $2k C_0'\sqrt h$ in tangent coordinates. Since $B^k\le e^{1/2}2^k\le e^{1/2}h^{-1/3}$, this error is less than half the gap for all sufficiently small $h$. The rounded slots are therefore distinct and every nonzero binary difference has norm at least $\delta=c_1 k^{-2}B^{-k}/2$. Every such difference has norm at most $C_4 k$.

Put $T=k\ln B+6\ln(k+1)+C_5$ and choose $s=q\lceil T/(qh)\rceil$. The block lies inside one period because its largest exponent is at most $4/h$ and $hs\ge T>4$. In coordinates normalized at the last block with a changed digit, all preceding blocks together have norm at most
```math
     C_6 k\sum_{j\ge1}(1+jhs)e^{-jhs}
             \le C_7 k(1+T)e^{-T}<\delta .
```
The constants are absolute. The last inequality follows from the six logarithmic guard terms and a sufficiently large $C_5$. Hence **every finite selection of these periodically repeated positions** has distinct subset sums. Translating the mask preserves dissociation, and averaging the starting residue gives at least $\lceil 2ka/s\rceil$ sites at every width. Finally $hs\le k\ln2+O(\ln k)$ and $k$ is of order $L$. This proves the stated estimate.

## A shorter period when the angle returns near the real axis

There is also an exact two-site test that applies without an asymptotic estimate. For $s\ge2$ write $z^{-s}=u+vz$ with real $u,v$. In the basis $(1,z)$ the matrix of multiplication by $z^{-s}$ is
```math
              \begin{pmatrix}u&-v|z|^2\\v&u+2v\Re z\end{pmatrix}.
```
If its largest absolute row sum is at most $1/2$, the two positions $0,1\bmod s$ have distinct subset sums at all widths. A nonzero signed difference in the last block has coordinate sup norm one. The maximum possible contribution of finitely many earlier blocks is strictly below $\sum_{j\ge1}2^{-j}=1$. In particular one can keep $\lceil2a/s\rceil$ sites on some translate of the mask.

For example assume the angle $\theta/(2\pi)$ has all continued fraction partial quotients bounded by a fixed $A$, where $\theta=\arg z$ is taken in $[0,2\pi)$. Then one may take $hs=\ln2+O_A(\sqrt h)$ and retain at least $(2h/\ln2)(1-O_A(\sqrt h))$ of the positions. Indeed any interval of $O_A(1/\epsilon)$ successive powers has an exponent $j$ with $`\|j\theta/(2\pi)\|<\epsilon`$. To see this choose the first convergent denominator $q'$ at least $3/\epsilon$. It is $O_A(1/\epsilon)$, and the first $q'$ rotation points differ from a permuted regular $q'$-grid by at most $1/q'$. The same covering holds after every translate. Bounded partial quotients also keep $|\sin\theta|$ bounded below in terms of $A$, since these angles form a compact set of irrationals. Thus the norm of rotation through angle $O(\sqrt h)$ in the basis $(1,z)$ is at most $1+O_A(\sqrt h)$. Apply the covering with $\epsilon=\sqrt h$, starting at the first integer $s$ with $hs\ge\ln2+C_A\sqrt h$, and the two-site test follows. At an exactly rational angle of order $q\ge3$, the first multiple of $q$ with $hs\ge\ln2$ works, giving $hs<\ln2+qh$.

## An irreducible reciprocal input of gcd one

Take $P=X^{22}+X^{12}+X^{11}+X^{10}+1$. It is irreducible and has a root $z$ in the disk of radius $10^{-5}$ about $c=(1043351+308671i)/10^6$. At this root the two-site matrix for $s=11$ has absolute row sums below $47/100$. Hence at least $\lceil2a/11\rceil$ positions have distinct subset sums at every width. Once the width contains $P$ itself, its five sites form a minimal signed return, since any polynomial of degree at most 22 vanishing at the root is a scalar multiple of $P$. Their spacings have gcd one. At arbitrarily large eligible primes reducing this fixed mark the same statements hold. [High-order splitting reductions](../2026-12-13/the-worst-primitive-relation-count-at-high-order-prime-multipliers.md#why-the-sieve-threshold-disappears-from-the-final-equality)

The following exact PARI/GP calculation uses the linear Taylor term on the circle to isolate the root by Rouché's theorem. On the resulting disk the change in $w=z^{-11}$ is at most $11E$, where $E=10^{-5}$, since the whole disk has real part above one. The remaining rational bounds enclose both absolute row sums.

~~~gp
P=x^22+x^12+x^11+x^10+1; c=(1043351+308671*I)/10^6; E=1/10^5;
upper(v)=abs(real(v))+abs(imag(v));
lower(v)=max(abs(real(v)),abs(imag(v)));
T=subst(P,x,c+x);
if(!polisirreducible(P)||real(c)-E<=1,error("mark"));
if(E*lower(polcoef(T,1))<=upper(polcoef(T,0))+sum(j=2,22,E^j*upper(polcoef(T,j))),error("disk"));
w=c^(-11); v=imag(w)/imag(c); u=real(w)-v*real(c);
dv=E*(11+abs(v))/(imag(c)-E); du=11*E+(real(c)+E)*dv+abs(v)*E;
r1=abs(u)+du+(abs(v)+dv)*(norm(c)+2*upper(c)*E+E^2);
r2=abs(v)+dv+abs(u+2*v*real(c))+du+2*(real(c)+E)*dv+2*abs(v)*E;
if(max(r1,r2)>=47/100,error("absolute row sum"));
~~~

## Equally spaced angles in growing dimension

Let $z_0,\ldots,z_{m-1}$ be distinct conjugates of the same marked unit. Write $V_{jk}=z_j^k$ for $0\le j,k<m$. For any $s\ge m$ one finite criterion for retaining at least $\lceil ma/s\rceil$ original positions with distinct binary sums is
```math
       \left\|V^{-1}\mathop{\mathrm{diag}}(z_j^{-s})V\right\|_\infty\le1/2 .
```
The norm is the maximum absolute row sum. In the basis of the $m$ columns, the last differing block again has sup norm exactly one and the earlier blocks have combined norm strictly below one. The positions kept are $0,\ldots,m-1\bmod s$, or a translate.

This criterion can capture a growing set of conjugates even when every fixed number carries a vanishing share of the expansion. Suppose $mh\to0$ and, after ordering the $m$ places, there exist $\rho$ of modulus $e^h$ and $\epsilon=o(h/\sqrt m)$ with
```math
                 z_j=\rho e^{2\pi i j/m}e^{u_j},\qquad |u_j|\le\epsilon .
```
One may retain a fraction $(1-o(1))mh/\ln2$ at every width. Indeed put $W_{jk}=m^{-1/2}(z_j/\rho)^k$ and let $F$ be the unitary Fourier matrix with entries $m^{-1/2}e^{2\pi i jk/m}$. Expanding $e^{ku_j}$ gives
```math
 W-F=\sum_{l\ge1}\mathop{\mathrm{diag}}(u_j^l) F
               \mathop{\mathrm{diag}}(k^l)/l!,
       \qquad \|W-F\|_2\le e^{m\epsilon}-1 .
```
Here $`\|\cdot\|_2`$ is the Euclidean operator norm. Thus $W$ and its inverse have product of norms $1+o(1)$. Choose $s$ a multiple of $m$ with $hs=\ln2+o(1)$ from above. Then all $z_j^{-s}=\rho^{-s}(1+E_j)$, with $|E_j|\le e^{s\epsilon}-1$. Recovering $V$ from $W$ requires diagonal column scaling with condition number at most $e^{mh}$. The row norm in the criterion is consequently bounded above by
```math
       e^{-hs}\left(1+\sqrt m\,e^{mh}\|W^{-1}\|_2\|W\|_2
                                             (e^{s\epsilon}-1)\right).
```
Taking the first multiple with $`hs\ge\ln2+10\sqrt m\,\epsilon/h`$ makes this at most $1/2$ for sufficiently small parameters. If $\epsilon=0$ the estimate holds at equality as well. Rounding $s$ costs at most $mh=o(1)$ in $hs$. This proves the claimed fraction.

## A uniform positive percentage from clusters of powered conjugates

There is an arithmetic consequence when many conjugates have nearly equal powers. It applies to compact conjugates as well as expanding ones. Let a nontorsion unit $\alpha$ of degree $d$ have logarithmic Mahler measure $H$, and let $\beta=\alpha^s$ have degree $D=d/e$. In the $D$ **distinct** complex conjugates of $\beta$, choose disjoint clusters with sizes $r_i\ge2$ and positive diameters at most $\Delta_i$. Then
```math
 \frac{s}{e}(D-1)H\ \ge
 \ \sum_i\left\{\binom{r_i}{2}\ln(1/\Delta_i)
                  -\sum_{k=1}^{r_i-1}\ln\binom{D-1}{k}\right\}
                          -\frac D2\ln D .                               \tag{1}
```
There is no shape or location restriction on the clusters, and no loss from omitted conjugates. Keeping the exact binomial factor in the divided differences becomes important when the cluster size approaches the degree divided by its logarithm. [Earlier near-circle cluster bound](../2026-12-12/the-largest-norm-of-a-signed-witness-between-two-prime-cycles.md#a-degree-uniform-upper-bound)

To prove (1), take the Vandermonde matrix of the $D$ conjugates with columns $1,X,\ldots,X^{D-1}$. Within each cluster order the nodes by nondecreasing absolute value. Replace row $k$, starting with row zero in the cluster, by the order-$`k`$ divided difference on the first $k+1$ nodes. This divides the determinant by the product of all mutual differences in that cluster, up to sign. The divided difference of $X^j$ is zero for $j<k$ and otherwise is the complete homogeneous polynomial of degree $j-k$ in those $k+1$ nodes. This follows by taking divided differences in the geometric series $1/(1-Xt)$, giving $t^k/\prod_{\ell=0}^k(1-X_\ell t)$. At the last node $w$ the row norm is at most
```math
                \sqrt D\,\binom{D-1}{k}\max(1,|w|)^{D-1},
```
since that node has maximal modulus so far and there are $\binom{j}{k}$ monomials. Unclustered rows use $k=0$. Hadamard's inequality and the nonzero integral discriminant give (1), using $\ln M(\beta)=sH/e$.

For example suppose $s=m$, $\beta$ still has degree $d$, and at least $m$ of its conjugates lie in a disk of diameter $O(m^{-1/2})$. If $d\to\infty$ and $m\ge\delta d/\ln d$ for some fixed $\delta>0$, then
```math
                 H\ge(1/4-o(1))\,\frac{m\ln d}{d},
                 \qquad \liminf H\ge\delta/4 .
```
Indeed $\sum_{k=1}^{m-1}\ln\binom{d-1}{k}\le\binom m2\ln(d/m)+O(m^2)$, by $\binom{d-1}{k}\le(ed/k)^k$ and $\sum_{k<m}k\ln(m/k)=O(m^2)$. Substitution in (1) uses $\ln m=\ln d+O(\ln\ln d)$. In particular, for sufficiently large $d$ at least
```math
             \frac{0.67a}{\lceil5\ln(23)/(2\delta)\rceil}
```
original sites have distinct sums, since eventually $H\ge\delta/5$. Thus the gcd-one class has an absolute positive fraction under this cluster condition even when the proportion $m/d$ tends to zero. For Salem marks the degree of every positive power is the original degree because equality of distinct powered conjugates would, by transitivity, identify a power of the unique exterior conjugate with a power of another conjugate of the same exterior modulus. [Signed-support covering inequality at a given measure](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

For a Salem mark one can test the first condition on the original angles. If at least $m$ compact conjugates lie within angular distance $C m^{-3/2}$ of a rotated regular $m$-gon, all their $`m`$th powers lie in an arc of diameter at most $2C m^{-1/2}$. The original conjugates can occupy the grid windows with arbitrary multiplicities. Thus $m\ge\delta d/\ln d$ alone suffices for the positive fraction once these angular inclusions hold.

The same conclusion can use many small clusters. For example suppose $D=d$, $s\le d$, and at least a fraction $\lambda>0$ of the powered conjugates lie in at most $A\ln d$ clusters of diameter $O(d^{-1/2})$ for fixed $A>0$. Then $\liminf H\ge\lambda^2/(4A)$. Discard clusters of size below $d/(\ln d)^2$, costing $o(d)$ nodes. Each remaining cluster contributes at least $(1/4-o(1))r_i^2\ln d$ to the braces in (1) by the same binomial estimate. Cauchy–Schwarz gives $\sum r_i^2\ge(\lambda-o(1))^2 d^2/(A\ln d)$, as required. No such concentration for arbitrary gcd-one inputs has been established.

## A positive percentage from the change in angular energy at a single power

For a Salem mark of degree $d$, put $n=d-2$, $H=\ln\alpha$, and write $w_1,\ldots,w_n$ for the conjugates of modulus one. Set $S_k=\sum_i w_i^k$. For every integer $q\ge2$ the Abel limit exists and equals a finite sum over pairs.
```math
 L_q=\lim_{u\uparrow1}\sum_{k\ge1}\frac{u^k}{k}
                          \big(|S_{qk}|^2-|S_k|^2\big)
     =2\sum_{i\lt j}\ln\frac{|w_i-w_j|}{|w_i^q-w_j^q|} .
```
Indeed the diagonal terms cancel, the powered conjugates stay distinct, and summing the series for each pair gives the finite expression on the right. If $H\le1$, then, uniformly in all degrees and powers,
```math
              H\ \ge\ \sup_{q\ge2}\frac{L_q}{2(n+1)(q-1)}
                                  -O\!\left(\frac{\ln(2n)}{\sqrt n}\right).     \tag{2}
```
Thus a gain of $\eta d(q-1)$ in the angular energy at even one power gives $H\ge\eta/2-o(1)$ as $d\to\infty$. For fixed $q$ this tests an excess linear in the degree. Both energies in the Abel expression include all compact conjugates. The error in (2) is absolute even when the tested power varies with the degree.

For the proof let $V_c$ be the absolute Vandermonde determinant of the $n$ compact roots. For $0<r<1$ the ordinary angular energy satisfies
```math
 A(r)=\sum_{k\ge1}\frac{r^k}{k}|S_k|^2
 \ \le\ n\ln\frac1{1-r}-\binom n2\ln r+2(n+1)H+2n\ln4 .                 \tag{3}
```
In the pair expansion use $|1-rz|\ge\sqrt r|1-z|$ on the circle. The ordinary discriminant gives $1\le V_c4^n e^{(n+1)H}$ since the exterior and interior real conjugates contribute at most $e^H$ for their pair and $4e^H$ for their two differences from each compact root. These give (3). [Ordinary Abel energy and the discriminant](../2026-12-13/an-abel-sum-for-the-binary-growth-of-conjugate-powers-at-one-exact-order.md)

Let $X_q=\sum_i\ln|1+e^{-H}w_i+\dots+(e^{-H}w_i)^{q-1}|$. The absolute Vandermonde of all $d$ powered roots divided by its unpowered counterpart is a positive integer. It is the absolute determinant of the integral change-of-basis matrix expressing the first $d$ powers of $\alpha^q$ in those of $\alpha$. Full degree makes this determinant nonzero. Its compact-pair factor has logarithm $-L_q/2$. Each compact $w_i$ contributes $(q-1)H$ and twice its summand of $X_q$ from its differences to the real roots, since $|1-e^{-H}w_i|=|e^{-H}-w_i|$. The two real roots contribute at most $\ln q+(q-1)H$ by the finite geometric sum. Hence
```math
                  L_q/2\le(n+1)(q-1)H+2X_q+\ln q .                       \tag{4}
```

For any $|z|\le1$ the exact difference $|1-rz|^2-r|1-z|^2=(1-r)(1-r|z|^2)$ is nonnegative. Use this on each of the $q-1$ linear factors of $1+t+\dots+t^{q-1}$ at $t=e^{-H}w_i$. For a factor with unit phase $\zeta$, expand $\sum_i\ln|1-r\zeta e^{-H}w_i|$ and apply Cauchy–Schwarz to the sum over $k$, using $\sum r^k e^{-2kH}/k\le\ln(1/(1-r))$. This gives the finite estimate
```math
 \frac{X_q}{q-1}\le B(r),\qquad
 B(r)=-\frac n2\ln r+\sqrt{A(r)\ln(1/(1-r))} .                          \tag{5}
```
Taking $r=1-1/n$ in (3) gives $B(r)=O(\sqrt n\ln(2n))$ when $H\le1$. Equations (4) and (5) give the exact additive error $(2B(r)+\ln2)/(n+1)$ and prove (2). In particular a uniform lower bound on the normalized positive excess for one of finitely many tested powers would suffice for a uniform positive fraction in this signature. Such an excess has not been proved for every Salem mark.
