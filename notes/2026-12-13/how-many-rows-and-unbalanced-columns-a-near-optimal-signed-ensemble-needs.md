# How many rows and unbalanced columns a near-optimal signed ensemble needs

Let $\alpha$ be a nontorsion algebraic unit and $H=\ln M(\alpha)>0$. Take $k$ finite signed representations of one by strictly positive powers of $\alpha$. Write $c_j$ for the integer sum of their signs at position $j$, putting zero past the last occupied site. Set
```math
  M=e^H,\qquad E=k^{-2}\sum_{j\ge1}c_j^2,\qquad
  \Delta=E-(M^2-1),\qquad u=1-M^{-2}.
```
The earlier binary-fiber construction supplies finite ensembles with $\Delta=O(H^3)$ uniformly as $H\to0$. Three costs are forced on every such ensemble, independently of its width and the degree of the unit.

1. It needs $k\gg H^{-2}$ rows. If there is exactly one contracting conjugate, as for a Salem number, then $k\gg H^{-2}\sqrt{\ln(1/H)}$.
2. At least $(\ln(1/H)-O(1))/H$ distinct columns must have nonzero net sign. The positions of these columns can be chosen arbitrarily in applying the bound.
3. For every integer modulus $q\ge1$ let $m_q$ count columns with $q\nmid c_j$. Simultaneously,
```math
  \Delta\ge M^{-2(m_q+1)}
            \min\!\left(M^2-1,\frac{q^2}{4k^2u}\right).                    \tag{1}
```
For example, if $k\le C H^{-2}$ and $\Delta\le A H^3$, then throughout $2\le q\le1/H$ one has $m_q\ge(\ln q-O_{A,C}(1))/H$. This constrains all prime powers without any hypothesis on the degree or on the factorization of the minimal polynomial modulo those primes. These are necessary conditions for the integer ensembles which would accompany a failure of Lehmer's conjecture. [Finite ensembles from native binary fibers](one-sided-signed-representations-that-detect-the-full-mahler-measure.md#constructing-the-integer-ensemble-from-binary-fibers)

## The amount of energy outside any set of positions

Let $B$ be the finite Blaschke product with zeros at the contracting conjugates, with a real choice of phase. Put
```math
          B(T)/B(0)=1-\sum_{j\ge1}b_jT^j.
```
The product of the contracting radii is $M^{-1}$. The polynomial $F=1-k^{-1}\sum_jc_jT^j$ is divisible by the minimal polynomial of $\alpha$. Dividing by $B$ preserves the norm on the unit circle and gives constant term $1/B(0)$. Orthogonality of constants and positive powers therefore gives
```math
        \sum_{j\ge1} b_j^2=M^2-1,\qquad
        \Delta=\sum_{j\ge1}(c_j/k-b_j)^2.                                  \tag{2}
```
This identity uses the actual mean of the signed words and remains valid for rational polynomials with the same factors and constant term.

Write $T_j=\sum_{i\ge j}b_i^2$. The sequence from position one onward is a real linear combination of powers of the contracting roots. This follows by partial fractions from the simple poles of $B$ at their inverse conjugates. For each $j\ge1$ the stable-sequence inequality gives $T_{j+1}\ge b_j^2/(M^2-1)$. One direct proof uses $K(T)=1-\overline{B(0)}B(T)$. For each stable sequence $s_0,s_1,\ldots$, its coefficient inner product with $K$ is $s_0$ by evaluation at the zeros of $B$, and $`\|K\|_2^2=1-M^{-2}`$. Cauchy–Schwarz gives $|s_0|^2\le u\sum_i|s_i|^2$. In particular
```math
            b_j^2\le uT_j,\qquad T_{j+1}\ge M^{-2}T_j .                    \tag{3}
```
The same reasoning survives removal of arbitrary entries. Remove a specified set of $m$ entries from a tail in increasing index order. Immediately before deleting $b_i$, the remaining full energy is at least $T_i$. Hence deleting that entry costs at most a fraction $u$ of what remains. After all removals at least $M^{-2m}$ of the original tail energy is left. [Stable extremizer for the two Laplacians](the-mahler-measure-from-a-ratio-of-two-prime-cycle-laplacians.md#the-stable-sequences-and-the-two-constants)

In particular, if only $m$ columns have $c_j\ne0$, equations (2)–(3) imply $\Delta\ge (M^2-1)M^{-2m}$. This proves the asserted count of imbalanced columns. For (1) take the first $J\ge1$ with $T_J\le q^2/(4k^2u)$. The tails tend to zero and (3) gives
```math
       T_J\ge M^{-2}\min(M^2-1,q^2/(4k^2u)).
```
For $j\ge J$ one has $|kb_j|\le q/2$. At a column with $q\mid c_j$ this makes zero a nearest multiple of $q$ to $kb_j$, so the corresponding squared error in (2) is at least $b_j^2$. Delete the at most $m_q$ exceptional columns and use the preceding estimate on what remains. This proves (1). Taking $q=1$, for which $m_1=0$, gives $k\gg_A H^{-2}$ whenever $\Delta\le AH^3$ and $H$ is sufficiently small. For the displayed range of general $q$, use $q^2H^3\le H$, $M^2-1\asymp H$, $u\asymp H$ and $k\le C H^{-2}$ in (1), and take logarithms.

## The stronger integer obstruction for a single contracting root

If there is just one contracting root $\lambda$, it is real and $|\lambda|=M^{-1}$. Directly expanding its Blaschke factor gives $b_j=(1/\lambda-\lambda)\lambda^{j-1}$. Put $A=2k\sinh H$. By (2) every such ensemble satisfies
```math
   k^2\Delta\ge S(A,H)
     =\sum_{j=0}^{\infty}\mathop{\mathrm{dist}}(Ae^{-jH},\mathbb Z)^2.        \tag{4}
```
Let $f(t)=\mathop{\mathrm{dist}}(t,\mathbb Z)^2$ and $`J(L)=\int_0^L f(t)\,dt/t`$. For any upper endpoint $L>0$, the left Riemann sum on the logarithmic mesh has error
```math
          |H S(L,H)-J(L)|\le H\,\mathop{\mathrm{Var}}_{[0,L]}f\le HL.        \tag{5}
```
Indeed the error on each interval is at most its variation times the logarithmic width. The function $f$ is 1-Lipschitz. Also $J(L)=(\ln L)/12+O(1)$ for $L\ge1$, since $f$ is one-periodic with mean $1/12$ and the primitive of $f-1/12$ is bounded.

For $0<H\le1$ start (4) at the first index with $Ae^{-jH}\le\min(A,1/H)$. Dropping earlier terms only decreases the lower bound. Its new endpoint exceeds $e^{-H}\min(A,1/H)$, so for $\min(A,1/H)\ge2$, (5) gives the degree-free bound
```math
    k^2 H\Delta\ge \frac1{12}\ln \min(A,1/H)-O(1).                          \tag{6}
```
If $\Delta\le C_0H^3$ with a fixed error constant, the all-signature result already forces $k\gg H^{-2}$. Thus $\min(2k\sinh H,1/H)\gg H^{-1}$ and (6) forces $k\gg H^{-2}\sqrt{\ln(1/H)}$. Equivalently, at any putative sequence of Salem numbers tending to one there are no families of $O(H^{-2})$ rows attaining the cubic accuracy, even if their widths are arbitrarily large. This conclusion also transfers unchanged to radicals whose residue classes of powers are linearly independent over the original field: projecting every row to exponents divisible by the radical index leaves the target one and only lowers the energy. [Width-by-width projection for radical units](one-sided-signed-representations-that-detect-the-full-mahler-measure.md#disjoint-repairs-for-arbitrarily-many-targets-at-fixed-positive-measure)

At the intermediate scale $H\to0$ and $kH\to v\in(0,\infty)$, (5) instead gives
```math
        \liminf\frac{\Delta}{H}\ge
          \frac1{v^2}\int_0^{2v}\frac{\mathop{\mathrm{dist}}(t,\mathbb Z)^2}{t}\,dt.
```
For each fixed $v$ the right side is positive. In fact (1) with $q=1$ shows that $kH\to\infty$ is necessary for $E/H\to2$ in every signature.

## An integer variational bound before asymptotic averaging

The one-root constraint supplies another explicit lower curve when $kH\to v$. Absorb the alternating signs if $\lambda<0$, so that $m_j\in\mathbb Z$ now satisfies $\sum_{j\ge1}m_j e^{-Hj}=k$ and $E=k^{-2}\sum_jm_j^2$. For any $t>0$ put $g(y)=\max_{a\in\mathbb Z}(2ay-a^2)=y^2-f(y)$. Then
```math
     \sum_{j\ge1}m_j^2\ge 2tk-\sum_{j\ge1}g(te^{-Hj}).
```
For fixed $t$ the logarithmic Riemann sum times $H$ tends to $`\int_0^t g(y)\,dy/y`$. Optimizing after passage to the limit proves
```math
  \liminf\frac{E}{H}\ge\frac1{v^2}
       \sup_{t>0}\left(2tv-\int_0^t g(y)\,\frac{dy}{y}\right).              \tag{7}
```
For $0<v\le2/3$ the right side is $-\ln(1-v)/v^2$. In general choose $N\ge1$ with $N(N-1)/(2N-1)\le v\le N(N+1)/(2N+1)$, and put $t=N^2/(2(N-v))$. On $[N-1/2,N+1/2]$ one has $g(t)=2Nt-N^2$, so the derivative of the objective is $2v-2N+N^2/t$. It decreases across each interval and is continuous at the boundaries, proving optimality. Using $g(y)=\sum_{a\ge1}(2y-(2a-1))_+$ and this optimality equation gives the value
```math
                       v^{-2}\sum_{a=1}^N(2a-1)\ln\frac{2t}{2a-1}.
```
The bounds quantify how integer coefficients sample the contracting dynamics. They still allow arbitrarily small Mahler measure if the accessible ensemble sizes and column counts grow sufficiently fast.

## An integer obstruction at the prime itself

At an odd prime $p$ and any $x\ne0$, suppose the $k$ row identities hold in the additive prime cycle at width $n$. For every $h\ne0$ define $R(h)=\sum_{j=1}^{n-1}\sin^2(\pi hx^j/p)/\sin^2(\pi h/p)$. There is an exact finite-group inequality
```math
       E R(h)\ge \frac{\sin^2(\pi k h/p)}{k^2\sin^2(\pi h/p)}.                \tag{8}
```
Indeed, adding the row equations gives $k=\sum c_jx^j$ modulo $p$. Apply the character $h$ and telescope the product of unit phases to obtain $`|\sin(\pi kh/p)|\le\sum |c_j|\,|\sin(\pi h x^j/p)|`$. Cauchy–Schwarz proves (8). Thus a single observed frequency with small initial phase and bounded ratio certifies the energy of every $k$-row family. In particular, taking the minimum of $R(h)$ only over $`0<\|h/p\|\le\varepsilon/k`$, with $0<\varepsilon\le1/2$, gives a product lower bound $(\sin(\pi\varepsilon)/(\pi\varepsilon))^2$.

At the retained original-width marks from the graph criterion, suppose $`H_*>0`$, $k=k(p)\ge1$, $\varepsilon=\varepsilon(p)\to0$, and $k\sqrt{\ln(2n)/n}=o(\varepsilon)$. This phase restriction leaves the limiting maximum of the least graph ratio unchanged. The uniform approximation there perturbs the full vector of real phases by $O(\sqrt{\ln(2n)/n})$. Scale the stable functional to initial phase $\theta=\varepsilon/(2k)$, which dominates that error. Its approximating prime phase lies in the permitted range, and the same Lipschitz estimate gives the earlier upper bound $`1/(e^{2H_*}-1)+o(1)`$. The reverse follows since a restricted minimum is at least the unrestricted one. When $`H_*=0`$ the unrestricted limsup is already infinite. Combining the restricted character with (8) gives the original-width integer lower bound $`E\ge e^{2H_*}-1-o(1)`$ directly from characters whenever $`H_*>0`$. [Distance criterion and uniform character approximation](a-distance-and-two-laplacians-on-the-prime-cycle-for-the-full-mahler-gap.md#from-the-distance-to-an-approximating-character)
