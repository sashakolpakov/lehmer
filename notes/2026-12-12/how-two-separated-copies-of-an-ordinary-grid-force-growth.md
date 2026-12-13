# How two separated copies of an ordinary grid force growth

Let $K_m$ count ordinary binary sums at a nontorsion algebraic unit $\alpha$ of degree $d$. Write $s=m^{-1}\log K_m$, $H=\log M(\alpha)$, and $`D_P=|\mathop{\mathrm{disc}}P|^{1/d}`$ for the root discriminant of the minimal polynomial. Let $T_L$ be multiplication by $\alpha^L$ in the integral power basis of $\mathbb Z[\alpha]$, with singular values $\sigma_i(T_L)$. These depend on the chosen basis, which is precisely the coordinate system occupied by the realized integer grid.

For sufficiently small $s>0$, set $R=2+\lfloor 1/(s\log(1/s))\rfloor$. Simultaneously at every integer shift $1\le L\le m-d$,
```math
 \log K_m\ \ge\ d\log R-O(d)
       +\max_{\epsilon=\pm1}\sum_{i=1}^d
         \min\{\log R,\log^+\sigma_i(T_L^\epsilon)\}.                  \qquad (1)
```
The error is linear in the degree. In particular, if $s\to0$ and $\log K_m=(1+o(1))d\log(1/s)$, then for each fixed $\delta>0$ all but $o(d)$ singular values of every such shift lie in $[s^\delta,s^{-\delta}]$. Here the exceptional proportion tends to zero uniformly over the shifts.

There is a direct bound using every conjugate. Write $F_R(t)=\min(\log R,\max(0,t))$, and put $v(z)=(1,z,\ldots,z^{d-1})$. With $`\Delta=\log(\prod_{P(z)=0}\|v(z)\|_2/\sqrt{|\mathop{\mathrm{disc}}P|})`$,
```math
 \log K_m\ge d\log R-O(d)-\Delta+
     \max_{\epsilon=\pm1}\sum_{P(z)=0} F_R(\epsilon L\log |z|),
 \qquad 0\le\Delta\le\tfrac d2\log(d/D_P)+(d-1)H .                     \qquad (2)
```
Suppose $s,H\to0$ and $\log K_m=(1+o(1))d\log(1/s)$. If a fraction at least $\gamma>0$ of all conjugates satisfy $m|\log |z||\ge\delta\log(1/s)$, for fixed $\delta>0$, then
```math
         \log(d/D_P)\ge[\gamma\min(\delta,1)-o(1)]\log(1/s).
```
Thus radial motion of a fixed positive proportion of roots at this scale forces a polynomial loss in the root discriminant in the extremal regime. Concentration of that motion at a few conjugates, as for a Salem number, remains possible. A separate modular estimate (4) below applies to all signatures. The comparison with the existing degree bound below identifies which of these restrictions goes beyond total Mahler measure.

## The largest overlap of two integer boxes

Take any nonempty subsets $G_1,G_2$ of the integer box $`\{0,\ldots,R-1\}^d`$, $R\ge2$, and an invertible integer matrix $T$. A representation of $x$ by $G_1+TG_2$ corresponds to a point $a\in G_2$ with $Ta\in x-G_1$. Take $X$ uniform on these $a$ in a nonempty fiber $E$. The coordinate ranges of $X$ and $TX$ are at most $R-1$, so with $`C=\mathop{\mathrm{Cov}}(X)`$,
```math
 \mathop{\mathrm{tr}}((I+T^*T)C)\le d(R-1)^2/2.
```
Let $U$ be independent uniform on the centered unit cube. The translates by the integer points of $E$ have disjoint interiors, so the differential entropy of $X+U$ is $\log |E|$. In the right singular basis of $T$ let $v_i$ be the variances of $X$ and $`w_i=\min\{R^2,1+\sigma_i(T)^2\}`$. The weighted sum $\sum_i w_i(v_i+1/12)$ is at most $7dR^2/12$. The Gaussian maximum-entropy bound in each of these orthonormal directions, subadditivity of entropy, and AM–GM give
```math
 |E|\le (\sqrt{7\pi e/6}\,R)^d\prod_i w_i^{-1/2}.
```
Dividing $|G_1||G_2|$ by this uniform bound proves
```math
 |G_1+TG_2|\ge\frac{|G_1||G_2|}{(C_0 R)^d}
      \prod_{i=1}^d \min\{R,\max(1,\sigma_i(T))\},
 \qquad C_0=\sqrt{7\pi e/6}.                                            \qquad (3)
```
For unimodular $T$ the cardinality also equals $|G_2+T^{-1}G_1|$, which supplies the inverse estimate.

## Two arbitrary target packets can share sites

Take the target intervals of $d$ consecutive powers starting at 0 and $L$. The binary sites actually used to realize either grid can be chosen away from both target packets. This permits even overlapping targets.

Partition the integer line into cells of length $3d$. Rotate the cell boundaries so both target packets fit inside individual cells. Indeed the two starting residues modulo $3d$ lie on an arc of length at most $3d/2$; choose its first residue as the common start of the cells. Its two starting offsets and the following $d-1$ positions all fit before the next boundary. For each target separately take all of its translates by multiples of $3d$ wholly within the observed width. Each family is an interval of $J_i\gg m/d$ successive translates, including its target, when $s$ is sufficiently small: the first $\min(d,m)$ independent powers give $d\log2\le ms$ in that case. Each family has at most one packet in any given cell.

Put $r=R-1$. Exclude the cells containing a target and independently give all other cells one of $2r$ labels, $r$ private labels per family. For each family and label its reservoir consists of the packets of that family in cells of that label. All $2r$ reservoirs use disjoint sites, even though the two candidate packets in a single cell can intersect. Sample virtual fair bits on each target and actual fair bits on the private reservoirs. For label $j$ of family $i$ take the subtotal on its virtual target and its reservoir. Let $B_{ij}$ be all binary settings on this target compatible with that subtotal by changing bits only on that reservoir. Set $a_{ij}=\log(2^d/|B_{ij}|)$.

For completeness, on a length-$`J_i`$ interval of translates consider the entropy $f(A)$ of the sum of fair bits on packets in $A$. A marginal is the mutual information of that packet with the newly formed subtotal. Adding independent noise decreases it, so $f$ is submodular. It is translation invariant and bounded by $\log K_m$. The same facts hold for the mean after thinning $A$ independently with retention $\theta=1/(2r)$. Its end marginal on an interval of length $t$ is at most $\log K_m/t$ by decreasing increments and translation invariance. A prescribed packet has marginal at most $2\log K_m/J_i$, using the longer interval from it to an end and submodularity. This marginal is $\theta$ times the expected mutual information of the unthinned target with its subtotal using the thinned other packets. Omitting the other target cell amounts to conditioning this sample on avoiding at most one more index and costs a factor at most $1/(1-\theta)\le2$ in that nonnegative expectation. The compatible-support entropy bound gives $\mathbb E a_{ij}$ no larger than the resulting mean information. Summing over labels, some realization has $\sum_{i,j}a_{ij}=O(r^2 d\log K_m/m)$.

For each $i$, set $G_i=\sum_{j=1}^r(\mathbf1-B_{ij})$. After a fixed translation its evaluation on the target is realized exclusively by the actual sites of its reservoirs: changing the compensating bits offsets the change in the virtual target for that one subtotal. Consequently one translate of $G_1+T_LG_2$ lies in the ordinary width-$`m`$ support. The sharp binary hypercube sum inequality applied to these $r$ summands gives
```math
 2d\log R-\log(|G_1||G_2|)
 \le \frac{\log R}{r\log2}\sum_{i,j}a_{ij}
 \ll r s\log R\,d=O(d).
```
Here $r<J_i$ for sufficiently small $s$, and both integer grids have side $R$. Formula (3) now proves (1), including shifts shorter than the degree. Since $\log R\sim\log(1/s)$, the exceptional singular-value count follows upon dividing the surplus in (1) by $\min(\delta\log(1/s),\log R)$. [Prescribed-packet entropy and sharp hypercube bound](a-large-integer-grid-inside-one-ordinary-prime-cycle-sumset.md)

## Comparing the full singular and eigenvalue distributions

Let $V$ be the square Vandermonde matrix with its row at $z$ divided by $`\|v(z)\|_2`$. Then $V T_L V^{-1}=\mathop{\mathrm{diag}}(z^L)$, $`\|V\|_{\mathrm F}^2=d`$, and $-\log|\det V|=\Delta$. Hadamard gives $\Delta\ge0$. Each row originally has norm at most $\sqrt d\max(1,|z|)^{d-1}$, giving the upper bound in (2).

For any invertible complex matrix $B$ let $b(B)$ be its decreasing vector of singular logarithms. For any invertible $A$,
```math
 \|b(AB)-b(B)\|_1\le\sum_i |\log\sigma_i(A)| .
```
Indeed the unitary factors in a singular-value decomposition have no cost, and the diagonal factor is a product of elementary dilations, each multiplying one coordinate by $e^t$. When $t\ge0$, left multiplication by that dilation increases every singular value by the variational principle. The sum of their logarithms increases by exactly $t$, by the determinant. When $t\le0$ the same reasoning gives a decrease of $|t|$ in total. The triangle inequality proves the assertion; taking adjoints gives the right-multiplication version. It follows that the $\ell^1$ distance of $b(T_L)$ from the decreasingly rearranged list of $L\log|z|$ is at most $2\sum_i|\log\sigma_i(V)|$. Their total sums agree. For an increasing 1-Lipschitz function, the difference of the two sums of its values in either direction is therefore at most **one half** this distance. Indeed all positive motion of the arguments adds up to half the distance, and decreases do not increase the function.

Apply this observation to $F_R$ and also to $T_L^{-1}$. The total error is at most
```math
 \sum_i |\log\sigma_i(V)|=\Delta+2\sum_i\log^+\sigma_i(V)
 \le \Delta+d/e ,
```
since $\log^+(t^2)\le t^2/e$ and $\sum_i\sigma_i(V)^2=d$. Formula (1) now gives (2). For its corollary take $L=m-d$: $d/m\le s/\log2$, so $L/m\to1$, and $\log R\sim\log(1/s)$. At least half the indicated roots move in the same radial direction; each contributes at least $(\min(1,\delta)-o(1))\log(1/s)$. Insert the extremal ceiling and the upper bound on $\Delta$ into (2).

## Separated roots yield independent large singular values

There are absolute $A_0,c_1,C_1>0$ with the following property. For $k$ roots with $|\log|z_i||\le 1/d$ and pairwise circular angular distance at least $A_0/d$, form the $k$ by $d$ matrix $V_{ij}=z_i^j$, $0\le j<d$. Its $k$ singular values lie in $[c_1\sqrt d,C_1\sqrt d]$.

For the lower bound weight the columns in the Gram matrix by the coefficients of $b^{-1}(1+x+\cdots+x^{b-1})^2$, where $b=\lfloor(d+1)/2\rfloor$. All weights are at most one and lie in the indicated range of columns. Each diagonal entry is at least $e^{-2}b$. At angular distance $t\in(0,\pi]$ an off-diagonal entry has absolute value at most $C/(d t^2)$, by the geometric sum with $x=z_i\overline{z_j}$ and $|1-x|\ge c t$. Along either half of the circle the $j$-th point after a given row has distance at least $jA_0/d$. The sum of the off-diagonal absolute values is therefore $O(d/A_0^2)$. Diagonal dominance proves the lower bound on choosing $A_0$ large. For the upper bound put $b=2d$ and use the Laurent weights of $x^{-d}b^{-1}(1+\cdots+x^{b-1})^2$. They are at least $1/2$ on $0\le j<d$, the full diagonal is $O(d)$, and the same off-diagonal estimate holds because $|x^{-d}|\le e^2$. This positive weighted Gram matrix dominates half the original Gram matrix. Bounded small degrees can be covered with one selected root.

Write $`Z=\mathop{\mathrm{diag}}(z_i)`$. The polynomial evaluation map gives $VT_L=Z^L V$. On the $k$-dimensional range of $`V^*`$ the adjoint $`T_L^*`$ therefore expands every vector by at least $(c_1/C_1)\min_i |z_i|^L$. By the min-max characterization, the first $k$ singular values of $T_L$ are at least this number. Applying the same argument to $T_L^{-1}$ treats roots inside the circle. Thus if $k$ separated roots all move with the same sign and $|\log |z_i||\ge h$, their contribution to the maximum in (1) is at least $k\min(\log R,Lh)-O(k)$.

## A finite-field lower bound at the same shifts

Let $2\le Q\le R$ be any integer. For $\lambda=\pm1$ put $D=T_L-\lambda I$. Its determinant is nonzero since $\alpha$ is nontorsion. The same realized grids give
```math
 \log K_m\ge d\log R-O(d)+
   \log\big|\mathop{\mathrm{coker}}(D\bmod Q)\big|.                     \qquad (4)
```
Indeed in a fiber of $x=a+T_Lb$, take $u=a+\lambda b$. Its coordinates lie in fixed integer intervals of length at most $2R-1$ points. Modulo $Q$ it belongs to $x-\mathop{\mathrm{im}}(D\bmod Q)$. Each residue vector has at most $\lceil(2R-1)/Q\rceil^d\le(3R/Q)^d$ lifts inside those intervals. Given the exact $u$, the equation $Db=x-u$ fixes $b$, then $a$. Dividing $|G_1||G_2|$ by this bound on the fiber proves (4).

At a prime $q$, the cokernel is the additive group of $\mathbb F_q[X]/(P,X^L-\lambda)$, of size $q^{k_q}$ with $k_q=\deg\gcd(P\bmod q,X^L-\lambda)$. This counts common factors with their shared multiplicities. For any squarefree product $Q\le R$ the lower bound therefore gains $\sum_{q\mid Q} k_q\log q$. In the extremal regime of (1) this sum is $o(d\log R)$ uniformly in $Q$ and $L$. In particular, for every fixed $a>0$ each prime $R^a\le q\le R$ must have $k_q=o(d)$. This condition applies also when almost all complex conjugates lie exactly on the unit circle.

More generally let $f\in\mathbb Z[X]$ have degree $b<d$ and satisfy $\alpha^L\ne f(\alpha)$. Put $`C=1+\|f\|_1`$ and $D_f=T_L-f(T_1)$. Then
```math
 \log K_m\ge (d-b)\log R+\log\big|\mathop{\mathrm{coker}}(D_f\bmod Q)\big|
          -d\log(C+1)-O(d).                                         \qquad (5)
```
Fix the final $b$ coordinates of the second grid in a most-populated slice, losing at most $R^b$ of its cardinality as a factor. Translate that slice so its polynomial representatives have degree below $d-b$. Now $u=a+fb'$ is an ordinary coefficient vector of degree below $d$ and each coordinate has at most $C(R-1)+1$ possibilities in a fixed integer interval. The integral multiplication $D_f$ is nonsingular, so the same count of lifts bounds every observed fiber. This proves (5). At $q$ the excess uses $\deg\gcd(P\bmod q,X^L-f)\log q$. In particular $b=o(d)$ and $\log(C+1)=o(\log R)$ imply the same uniform $o(d)$ degree bound at primes $R^a\le q\le R$. Exact native identities $\alpha^L=f(\alpha)$ must be excluded here because the equation used to recover the second grid point degenerates.

## Applying the bounds at an ordinary prime-cycle multiplier

On a dyad $X<p\le2X$ take the binary width $m$ of $p$, and the multipliers of order greater than $m^{4/3}$ with ordinary support size $K_m(y)$. Use $K_m(y)\le p^\delta$ and $T=(2X)^\delta$ for fixed sufficiently small $\delta>0$, or $K_m(y)\le T$ for $T\to\infty$ with $\log T=o(\log X)$. Then outside $T^{1+o(1)}$ primes each such mark has a marked nontorsion unit source with $K_m(y)\le K_m(\alpha)\le2K_m(y)$. Equations (1), (2), (4), and (5) hold with $s=m^{-1}\log K_m(y)$, the side $R$ computed from this observed $s$, and the observed $\log K_m(y)$ on the left, once $s$ is sufficiently small. The degree, singular values, and auxiliary-modulus factors on the right belong to the supplied source. Indeed $K_m(y)\ge2$ gives $m^{-1}\log K_m(\alpha)\le2s$, which is all the reservoir construction needs for $r s\log R=O(1)$ and $J_i\gg r$. The additive $\log2$ in passing back to the observed support is absorbed in $O(d)$. This uses cardinality comparison at the full width and permits every shift, auxiliary modulus, and short $f$ in the stated ranges for the same source. [Ordinary prime merger sieve and its ranges](how-many-primes-can-merge-the-ordinary-cube-at-a-slow-multiplier.md#recovering-all-partners-of-a-typical-input)


## Comparison with the existing degree estimate

The known ordinary packing bound is $\log K_m\ge d(\log(1/s)-C)+mJ$, where $J=(1-e^{-2H})/2$, for an absolute $C$ and small $s$. In the extremal regime $\log K_m\sim d\log(1/s)$ it already implies $J=o(s)$, hence $H=o(s)$. As $\sum_z |\log|z||=2H$, the positive-proportion radial hypothesis following (2) is then excluded even without a discriminant assumption. Likewise the order of the modular cokernel in (5) divides the absolute norm of $\alpha^L-f(\alpha)$, because the former is a quotient of the full integral cokernel. The logarithm of that norm is at most $`\max(L,b)H+d\log(1+\|f\|_1)`$. Thus the $o(d)$ modular degree consequence in the extremal regime also follows from the resultant bound. Formulas (2) and (4)–(5) give finite lower bounds and computable tests. These asymptotic consequences do not independently exclude additional extremal sequences. [Existing degree-sensitive native packing bound](how-many-primes-can-merge-the-ordinary-cube-at-a-slow-multiplier.md#a-growing-support-cutoff)

The additional information in (1) concerns directions that expand or contract in the power basis even if the eigenvalue moduli suggest little change. Writing $A_L$ for its capped singular-value sum maximized over the two signs, the lower bound from (1) exceeds the displayed packing bound, up to their absolute $O(d)$ margins, when $A_L-mJ-d\log\log(1/s)\gg d$. In the extremal regime (1) imposes $A_L=o(d\log(1/s))$ for **every** observed shift. No uniform lower bound forcing a violation for all nontorsion sources has been obtained.

The algebraic distinction between singular values and eigenvalue moduli already occurs in the power basis of a unit. For any even $d\ge2$, $(X-1)^d-2$ is monic irreducible by Eisenstein after translation and has constant term $-1$. Every conjugate has modulus at most $1+2^{1/d}$. The last column of its ordinary multiplication-by-$`X`$ matrix contains a central binomial coefficient, giving largest singular value at least $2^d/(d+1)$. This example checks the distinction in the specified basis; it does not furnish a slow source or exhibit an improvement over the packing bound in its small-$`s`$ regime.
