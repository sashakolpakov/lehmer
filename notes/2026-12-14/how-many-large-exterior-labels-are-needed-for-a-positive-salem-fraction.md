# How many large exterior labels are needed for a positive Salem fraction

Let $b$ be a Salem number, $t=b+b^{-1}$, $x=t-2\in(0,1)$, and $s=[\mathbb Q(t):\mathbb Q]$. Use any odd pinned Pisot row of degree $m$ associated to $t$ in the [coefficient construction](one-low-coefficient-of-a-pisot-polynomial-with-trace-and-constant-term-equal-to-its-degree.md). Thus the rational function attached to the row has positive residues $\rho_v$ at all its trace nodes, including $t$. Fix $0<\eta\le1$. Among the $s$ conjugates of $t$, count those satisfying
```math
                 L(v)\ge\eta L(t),\qquad L(v)=\rho_v/(2-v)^2 .
```
The count includes $t$. Denote it by $f$ and its maximum over all such rows for this $b$ by $F_\eta(b)$. The maximum exists since the row construction realizes $t$ and there are only $s$ possible positive integer counts.

For any sequence with $s\to\infty$ and $x\to x_0\in[0,1]$,
```math
         \lim\frac{F_\eta(b)}{s^{2/3}}
             =\left(\frac{3x_0(1-x_0)}{\eta\pi^2}\right)^{1/3}.       \tag{1}
```
The upper bound uses every pinned row, regardless of its other trace factors. The lower bound prescribes positive interlacer weights to realize the required counts. In particular the scale $s^{2/3}$ and the constant in (1) are attainable.

**One joint gcd pattern suffices for the Salem infimum.** For every fixed Salem trace $2<t<3$, one may require the normalized exterior label to generate the entire trace field, all the other genuine conjugate labels to have arbitrarily small ratios to it, and their strict order to be specified in advance. These constraints hold on rows with the [prescribed gcd at two and at every odd prime through a logarithmic cutoff](one-odd-prime-gcd-through-a-logarithmic-cutoff.md). The normalized coefficient $(a_1+1)/m$ can still tend to $t-2$. Consequently the single joint pattern preserves the global limiting infimum. [Proof for the full label field](#the-full-label-field-together-with-all-the-modular-gcds)

For example, if even one row has $f\ge(2/5-o(1))s^{2/3}$ at $\eta=1$ along a sequence of growing degrees, then **all original positions eventually pass the weighted test and at least two positions in three have distinct ordinary subset sums**. It suffices for the exact equality fiber to have this size, or equivalently for $[\mathbb Q(L(t)):\mathbb Q]\le(5/2+o(1))s^{1/3}$. The approximate count can qualify even when all labels are distinct. The [signed Salem family](full-weighted-masks-with-no-trace-roots-in-any-field-up-to-a-growing-bound.md) has such rows in unbounded degrees, by (1).

## The smallest total deficit of a given number of conjugates

For the $s-1$ compact conjugates arrange their deficits $d_i=2-v_i$ in increasing order. If $j_s=\lfloor c s^{2/3}\rfloor$ for fixed $c>0$, then uniformly in the Salem polynomial with $2<t<3$,
```math
            d_{j_s}=O_c(s^{-2/3}),\qquad
            \sum_{i=1}^{j_s}d_i\longrightarrow \frac{\pi^2c^3}{3}.     \tag{2}
```

Indeed write $v_i=2\cos\phi_i$ with increasing angles $0<\phi_i<\pi$. The number of angles in $[0,u]$ differs from $(s-1)u/\pi$ by $O(\sqrt s\log(2s))$ uniformly in $u$. This is the [reciprocal-root angular discrepancy bound](../../research/lehmer-mahler-measure/one-salem-trace-power-forces-a-large-output-degree-or-denominator.md), applied at the first power and a fixed measure ceiling. One can also obtain it using just the $N=2s-2$ unit-circle roots $z_i$. The nonzero integer discriminant on the full set of conjugates gives $\prod_{i<j}|z_i-z_j|\ge\exp(-O(N))$ after removing the two real roots, since all distances are bounded by an absolute constant. At $r=e^{-1/N}$, expand the logarithmic disk kernel and use $|1-rz|^2\ge r|1-z|^2$ for $|z|=1$. This gives
```math
 \sum_{h\ge1}\frac{r^h}{h}\left|\sum_i z_i^h\right|^2
 \le -N\log(1-r)-\binom N2\log r-2\log\prod_{i\lt j}|z_i-z_j|
 =O(N\log(2N)).
```
Cauchy–Schwarz up to $h=N$ and the [Erdős–Turán interval discrepancy inequality](https://brandonhanson.github.io/Fourier_minicourse.pdf#page=41) give the stated bound. The symmetric arc of half-angle $u$ contains both unit roots for each counted compact trace.

Consequently $\phi_i=\pi i/(s-1)+O(\log(2s)/\sqrt s)$, uniformly. For $i\le j_s$ we have $d_i=\phi_i^2+O(\phi_i^4)$. The error in summing the squares relative to the exact grid is $O_c(s^{-1/6}\log(2s)+s^{-1/3}\log^2(2s))=o(1)$, and the sum of fourth powers tends to zero. Summing $\pi^2 i^2/(s-1)^2$ proves (2).

## The upper count on every row

Put $\ell=a_1+1$, with $a_1$ the linear coefficient of the pinned polynomial. The [positive residues and the endpoint identity](a-gcd-fiber-at-the-exterior-trace-gives-a-positive-percentage.md#the-endpoint-and-the-field-norm) give
```math
    xL(t)=m-1+\sum_{v\ne t}(2-v)L(v),\qquad
    \ell=\sum_v\rho_v\ge x^2L(t).
```
Here the sums extend over all trace nodes of the row. The selected compact conjugates therefore satisfy
```math
       \eta\sum_{i=1}^{f-1}d_i
          \le x-\frac{m-1}{L(t)}
          \le x-\frac{(m-1)x^2}{\ell}
          \le x(1-x)+O(1/m).
```
The last step uses the [coefficient estimate](one-low-coefficient-of-a-pisot-polynomial-with-trace-and-constant-term-equal-to-its-degree.md#from-one-integer-coefficient-to-a-salem-number), which implies $\ell\le m+2$ since the pinned exterior root lies in $(m,m+1)$. We have $m\ge2s-1$. Whenever $f-1\ge c s^{2/3}$ infinitely often, (2) gives $\eta\pi^2c^3/3\le x_0(1-x_0)$. This proves the upper bound in (1) and both endpoint cases.

## Realizing the count

Now let $0<x_0<1$. Fix $c>0$ with $D=\pi^2c^3/3$ satisfying $\eta D<x_0(1-x_0)$. Choose $z>0$ satisfying both
```math
                 \frac{zx_0}{1+zD}>\eta,\qquad x_0+zx_0D<1 .
```
The interval for $z$ is nonempty precisely by the strict inequality on $D$.

For each $t$ use the [odd two-block construction](two-short-end-blocks-and-pisot-generators-of-norm-two.md#making-the-two-blocks) with trace preparation $P$, compact factor $r=P/(Y-t)$, and degree-$`k`$ growing factor $g=2T_k(Y/2)$ with $I=g'/k$. We recall how to prescribe any strictly positive weights $w_v$ summing to one on the old compact nodes. The real monic $K=\sum_v w_v r/(Y-v)$ has degree $\deg P-2$. Since the sum of roots of $P$ is zero, $B_0=r+(m-t)K$ has top two coefficients exactly $1,m$. Round its lower coefficients to obtain $B\in\mathbb Z[Y]$. With the old preparation fixed and $k\to\infty$, $B(v)/(m r'(v))\to w_v$ on all old compact nodes. The interlacer $Bg-PI$ gives residues $(t-v)/k$ on the new nodes, with bounded total. Choose the parity of $k$ as in the construction. The resulting exterior root $\theta$ satisfies $\theta-m\to t+\sum_v w_v v$. When this limit lies strictly between zero and one the resulting odd rows are pinned for all sufficiently large such $k$.

At an old compact node $v$, the circle weight is $B(v)/((t-v)r'(v))$. The [circle-weight identity](one-low-coefficient-of-a-pisot-polynomial-with-trace-and-constant-term-equal-to-its-degree.md#a-gcd-that-certifies-a-positive-fraction-in-an-odd-degree-row) thus gives
```math
     \frac{L(v)}{m}\ \longrightarrow\ \frac{(2+v)w_v}{(2-v)(t-v)},
     \qquad \frac{xL(t)}m\ \longrightarrow\ 1+\sum_v\frac{(2+v)w_v}{t-v}.       \tag{3}
```
For the second limit use the endpoint identity. The new nodes contribute $(2+v)/k$ each to its unnormalized sum, and the additional trace zero has residue two. These terms have bounded total.

Among the compact conjugates of $t$, select the $j_s$ nearest to 2 and prescribe
```math
              w_v=z(2-v)(t-v)/(2+v)
```
there. By (2) their total $W$ tends to $zx_0D/4<1$. Put the remaining mass on the least old compact node, which tends to $-2$ by angular discrepancy for the original conjugates alone. Any other old nodes may be assigned arbitrarily small positive mass, subtracted from this least node. For each fixed $t$ take this perturbation small enough that its total mass and its contribution to the sum in (3) are at most $1/s$. The selected weights stay fixed.

In the two successive limits, first $k\to\infty$ for each original $t$ and then $s\to\infty$, we get $L(v)/m\to z$ at the selected sites and $xL(t)/m\to1+zD$. The normalized mean gives $\theta-m\to x_0+zx_0D$ since the selected nodes approach 2 and the remaining mass concentrates near $-2$. Both inequalities defining $z$ have strict margins, so for every sufficiently large $s$ one may choose a finite $k$ giving an actual pinned row with all the selected labels at least $\eta L(t)$. This proves the lower bound of (1).

## The exact attainable vectors for a fixed trace

The auxiliary Pisot polynomials can be eliminated from the joint limiting problem at each fixed $t$. Index all its compact conjugates $v_i$, let $d_i=2-v_i$, and form vectors of relative labels $h_i=L(v_i)/L(t)$. The set of all limits of such vectors along pins of degree tending to infinity is precisely the following polytope:
```math
 h_i\ge0,\qquad
 \sum_i h_i d_i(1+d_i)\le x(1-x),\qquad
 \sum_i\frac{h_i d_i}{4-d_i}\le\frac{x}{4+x}.                   \tag{5}
```
Thus simultaneous lower requirements on individual labels, including different requirements at different sites, have an exact limiting test.

For necessity, put $D=\sum_i h_i d_i$ and $E=\sum_i h_i d_i^2$. The positive endpoint identity and the mass bound give $m-1\le L(t)(x-D)$ and $\ell\ge L(t)(x^2+E)$. Using $\ell\le m+2$ and taking limits proves the first constraint. The other endpoint gives $\sum_v\rho_v/(2+v)=m+1$. Indeed $R(-1)/D_0(-1)=m+1$ for the reciprocal polynomials $`R,D_0=XA+A^*`$ defining the trace numerator and denominator, and their powers of $X$ differ by one. The positive partial fractions give the identity after passing to the trace variable at $-2$. Therefore
```math
     m+1\ge L(t)\left(\frac{x^2}{4+x}
                          +\sum_i\frac{h_i d_i^2}{4-d_i}\right).
```
Combine with $m-1\le L(t)(x-D)$ and take limits. Rearrangement gives the second constraint of (5).

For sufficiency, first take a target with both inequalities strict. Then $D<x$, and put $z=1/(x-D)$. Assign old weights
```math
             w_{v_i}=z h_i d_i(x+d_i)/(4-d_i)
```
to its genuine compact conjugates. Their total $W$ is strictly below one by the second inequality in (5). Add an auxiliary primitive odd-order cyclotomic trace node arbitrarily near $-2$, balancing the trace sum as before. Put the remaining mass there. For each fixed preparation arbitrarily small further redistributions make all weights strictly positive. First let the pin degree grow and then let the extra node approach $-2$ with these redistributions tending to zero. In (3) the normalized labels on the compact conjugates approach $z h_i$, and the normalized exterior label approaches $(1+zD)/x=z$. Thus the ratios tend to their targets. The limiting displacement is
```math
      x+\sum_i w_{v_i}(4-d_i)
          =\frac{x^2+E}{x-D}<1 .
```
It is positive, so these approximate targets by actual pinned rows. Boundary points of (5) follow by applying the construction to $(1-\epsilon)h$ and taking a diagonal sequence as $\epsilon\downarrow0$.

The same polytope is attained on the [prescribed logarithmic gcd class](one-odd-prime-gcd-through-a-logarithmic-cutoff.md), for any fixed $0<\lambda<1$. In that construction the preparation grows with the pin degree but the original $t$ is fixed. Keep the specified weights on its compact conjugates and spend the remaining mass on the least auxiliary compact node, tending to $-2$. Mix this weight distribution with a uniform distribution on all old compact nodes, with mixing coefficient $\epsilon_m=m^{-(1-\lambda)/4}$. The old preparation has degree $O((\log m)^2)$, and the absolute errors in its residues after imposing all congruences are $m^{\lambda+o(1)}$. Thus every intended mass exceeds the rounding loss for large $m$, and the normalized total error tends to zero. Since $t-v\ge x>0$ at every compact node, the extra mixture and errors also tend to zero in the normalized endpoint sum. Formula (3) and the displacement limit give the same target vector, while retaining the exact gcd at two and the common quartic at every odd prime up to $\lambda\log m$. Consequently (1) and (4) continue to hold if the maximization uses only these rows.

At $\eta=1$ one obtains an **exact finite count**. The largest number of labels at least $L(t)$ that can occur for arbitrarily high degrees of pins at this fixed $t$ equals
```math
    1+\max\left\{j:\sum_{i=1}^j(2-v_i)(3-v_i)<(t-2)(3-t)\right\},    \tag{6}
```
with deficits in increasing order. If the strict inequality holds, all selected $d_i<1/4$, and the first constraint with unit targets implies the second strictly: $x^2+E<x-D$ gives $(xD+E)/(x-D)<1-x$, so the total assigned weight is at most $(1-x)/\min_{i\le j}(4-d_i)<1$ for $j>0$. Both inequalities remain strict if unit targets are increased slightly, and the realization gives actual ratios greater than one. Necessity follows by taking a convergent subsequence of the bounded label ratios on the finite set of compact conjugates, using the positive endpoint identity. Equality in the prefix test is impossible. It would say that the sum of $(2-v)(3-v)$ over $t$ and the selected compact conjugates is zero. If this subset is proper, Galois transitivity gives an image omitting $t$, consisting entirely of strictly positive terms. If it contains every conjugate, each compact $d_i<1/4$ and the absolute nonzero integral norm of $2-t$ is $x\prod_i d_i<1$. These contradictions prove (6) without a boundary convention. This count uses unbounded pin degrees. The maximum in (1), which also allows individual small degrees, has the same leading asymptotic.

This also gives a test using only integer matrices. Let $T$ be the companion matrix of the minimal polynomial of $t$ and $H=(2I-T)(3I-T)$. On the $`k`$th exterior power let $H^{[k]}$ act by summing the $k$ operators that apply $H$ to one factor of a wedge product. This is the additive compound matrix in the integral exterior basis. Its eigenvalues are all sums over $k$ distinct conjugates of $(2-t)(3-t)$. The argument excluding equalities shows every such eigenvalue is nonzero: an image of each proper subset avoids $t$, and a zero total sum is impossible by the same norm bound. The count in (6) is the largest $k$ for which $H^{[k]}$ has a negative eigenvalue. Equivalently one may use certified intervals for the roots of the original degree-$`s`$ polynomial. Interval refinement terminates because no comparison in (6) can tie.

## The full label field together with all the modular gcds

Fix $t$, any $0<\lambda<1$, and any prescribed strict order on its $s-1$ compact conjugates. For any $\epsilon>0$, choose different positive $h_i<\epsilon$ in the prescribed order, all below one and strictly satisfying (5). Such choices exist as the zero vector satisfies both inequalities strictly. The growing modular construction just proved realizes the ratios arbitrarily closely for arbitrarily large $m$. Choose the approximation error smaller than one third of the minimum of the positive distances between distinct target values in $`\{1,h_1,\ldots,h_{s-1}\}`$ and smaller than $\epsilon$. Then the actual ratios are different, have the required order, and are less than $2\epsilon$ at every compact conjugate. In particular $L(t)$ has $s$ different conjugate values and generates $\mathbb Q(t)$. If the trace polynomials defining the label are $r_0,d_0$ and $Q$ is the minimal polynomial of $t$, the [native label gcd](a-gcd-fiber-at-the-exterior-trace-gives-a-positive-percentage.md#the-endpoint-and-the-field-norm) over $\mathbb Q(t)$ is exactly
```math
          \gcd\big(Q(Y),\ r_0(Y)-L(t)(2-Y)^2d_0'(Y)\big)=Y-t
```
with monic normalization.

For each fixed target the construction also gives a limiting displacement $(x^2+\sum_i h_i d_i^2)/(x-\sum_i h_i d_i)$. The least new auxiliary node tends to $-2$, the spare weights assigned by the positive mixture have total tending to zero, and the errors in the normalized residues have total tending to zero. These facts give precisely the same limiting displacement as in the unrestricted construction of (5). As $\epsilon\downarrow0$ the displayed expression tends to $x$. Choose a sequence of decreasing $\epsilon$ and increasing pin degrees so that the displacements approach $x$ and each finite row realizes the required strict order and the exact label gcd. Each row also has the prescribed dyadic gcd and gcd $X^4-1$ at every odd prime $p\le\lambda\log m$. The coefficient estimate gives $(a_1+1)/m\to x=t-2$ for this fixed trace. Finally choose traces with $t-2$ arbitrarily close to the Salem infimum. The general coefficient lower bound applies to all these rows, proving equality of the restricted and unrestricted limiting infima. This corollary uses strict inequalities and gives exact field membership in the full trace field, even with the modular gcd prescriptions.

## Which subfields actually occur as exact label fields

Fix the Salem trace $t$ and put $K_0=\mathbb Q(t)$. For a subfield $E\subseteq K_0$ let $I_E$ consist of the compact conjugates obtained from the embeddings of $K_0$ that fix $E$ pointwise. There are arbitrarily high odd pinned rows with **exactly** $\mathbb Q(L(t))=E$ if and only if
```math
              \sum_{v\in I_E}(2-v)(3-v)<(t-2)(3-t).                  \tag{7}
```
Here the pin degree may grow while the original Salem trace and its field stay fixed. This classifies all possible exact fields in the unbounded-degree problem by finitely many subfields and explicit sign tests. Necessity follows from the first constraint in (5) because the distinguished fiber has unit relative labels. The Galois argument for (6) excludes equality for this subset as well.

For the converse, include $t$ in the distinguished fiber and give it relative label one; use one on $I_E$. To every other real embedding $\tau$ of $E$ assign its own distinct small positive label $h_\tau<1$, shared by all conjugates above it. Use $h_i$ for these target labels at the compact conjugates. The argument for (6) shows both inequalities (5) remain strict for all sufficiently small choices. It also covers $I_E$ empty. Write $D=\sum_i h_i d_i$ and $H=\sum_i h_i d_i(x+d_i)/(4-d_i)$, so $H<x-D$.

Choose a fixed old preparation $P$ containing at least two additional trace nodes beyond the degree of $K_0$. On the auxiliary old compact nodes prescribe strictly positive proportions $p_v$ of total one, overwhelmingly concentrated on a node near $-2$. Its location and the proportions can be chosen to make both $c=\sum_v p_v(2+v)/(t-v)$ and $\sum_v p_v(2+v)$ arbitrarily small. Put
```math
     z=\frac{1+c}{x-D+cH},\qquad
     w_{v_i}=z h_i d_i(x+d_i)/(4-d_i),\qquad
     w_v=(1-zH)p_v \ \text{at auxiliary nodes}.
```
Then $zH<1$ since $H<x-D$. The compact weights are positive and sum to one. Their normalized exterior label in (3) is exactly $z$ because $xz=1+zD+(1-zH)c$. The normalized labels at compact conjugates are $zh_i$. As $c$ and the auxiliary mean deficit from $-2$ tend to zero, the prospective displacement approaches $(x^2+\sum_i h_i d_i^2)/(x-D)<1$. Fix a preparation and proportions already giving displacement strictly below one.

It remains to impose exact field membership on these real target values. For the odd two-block construction at **every** root $v$ of $P$, including $t$, the exact label is
```math
                 L(v)=\frac{(v+2)B(v)}{(v-2)P'(v)} .                  \tag{8}
```
Indeed the compact interlacer is $Bg-PI$, so at any old node its circle or exterior weight is $-B(v)/P'(v)$. The residue equals $(4-v^2)$ times that weight. This proves (8) also at the exterior by the same simple-root identity.

Let $q=(t-2)P'(t)/(t+2)\in K_0^\times$. There is a full rank lattice $\Lambda$ in $E$ over $\mathbb Z$ with $q\Lambda\subseteq\mathbb Z[t]$. Indeed one can multiply a rational basis of $E$ by a common integer clearing the denominators of its products with $q$ in the power basis of $t$. Under all real embeddings of $E$, $\Lambda$ has finite covering radius. Thus at each admissible large $m$ there is $\nu_m\in\Lambda$ whose embeddings differ by $O_{P,E,h}(1)$ from the target value $(m-t)z h_\tau$ at each embedding, taking $h_\tau=1$ on the distinguished embedding. These coordinates have mutually distinct limiting slopes. Hence $\nu_m$ generates $E$ for all sufficiently large $m$.

Form the real $B_0=r+(m-t)K$ from the prescribed weights as in (3), with $r=P/(Y-t)$ here. At every native compact node $v_i$, formula (8) applied to $B_0$ gives $(m-t)zh_i$ exactly. At $t$ it gives $(m-t)z+(t+2)/(t-2)$ since $K(t)/P'(t)=\sum_v w_v/(t-v)$. Round the lower coefficients of $B_0$ to integers, giving $\widehat B$ with leading two coefficients $1,m$ and bounded evaluation errors on this fixed preparation. The element $q\nu_m-\widehat B(t)$ lies in $\mathbb Z[t]$ and is bounded in **all** embeddings of $K_0$ by the preceding target estimates. Its unique representing polynomial of degree below $[K_0:\mathbb Q]$ therefore has bounded integer coefficients, by the inverse of the fixed Vandermonde matrix. Add this polynomial to $\widehat B$. The correction leaves the top two coefficients intact because $\deg P\ge[K_0:\mathbb Q]+2$. It changes compact residues by bounded errors, so all stay positive eventually and the displacement retains its strict upper bound. Equation (8) now gives $L(t)=\nu_m$ exactly, proving (7).

This last lattice correction establishes exact membership on fixed preparations. The preceding logarithmic congruence construction realizes the entire limiting polytope and strict inequalities between labels. Its rounding does not by itself establish simultaneous realization of a prescribed proper label field and the growing list of prime congruences.

For an exact finite check take the signed host $`X^{32}A-A^*`$ with $A=X^5-X^4-X^3-X^2+1$. Removing $X-1$ leaves an irreducible degree-36 Salem polynomial. Exactly **three** of its 18 conjugate trace labels, including the exterior label, can meet the unit threshold in arbitrarily large pinned rows. The following PARI/GP calculation verifies the relevant intervals for (6), using rational arithmetic throughout. The Sturm count at the largest compact sites also rules out an intervening conjugate.

```gp
A=x^5-x^4-x^3-x^2+1; B=(x^32*A-Polrev(Vec(A)))/(x-1); s=18;
Q=polcoef(B,s)+sum(i=1,s,polcoef(B,s+i)*2*polchebyshev(i,1,y/2));
if(!polisirreducible(B)||B!=simplify(x^s*subst(Q,y,x+1/x)),error("Salem factor"));
if(polsturm(Q,[-2,2])!=17||polsturm(Q,[1684/1000,2])!=3,error("compact traces"));
for(i=1,4,my(a=[2340,1966,1862,1684][i]/1000);if(polsturm(Q,[a,a+1/1000])!=1,error("ordering")));
cost(d)=d*(1+d);
if(cost(34/1000)+cost(138/1000)>=(340/1000)*(1-340/1000),error("two selected"));
if(cost(315/1000)<=(341/1000)*(1-341/1000),error("third exceeds budget"));
```

For the original positions in the example threshold, compactness and the upper bound give $x_0(1-x_0)\ge8\pi^2/375>5/24$ at every accumulation point, using $\pi>25/8$. Since $(49/170)(1-49/170)<5/24$ and $49/170<1/2$, eventually $t>2+49/170=17/10+10/17$. Thus $b>17/10$, and the [largest-term and weighted tests](quadratic-exterior-labels-force-quadratic-traces.md#the-sharp-trace-bound-and-the-original-positions) give the two stated fractions. For the examples $7/4<b<2$, every limiting $x_0$ lies in $[9/28,1/2]$, where $x_0(1-x_0)\ge171/784>8\pi^2/375$. This verifies that the lower construction really reaches the threshold in unbounded degree.

## A relative asymptotic for the small-gap branch

Uniformly when $0<x\le1/2$ and $s\to\infty$, the count is asymptotic to
```math
            J_s=s^{2/3}\left(\frac{3x(1-x)}{\eta\pi^2}\right)^{1/3},
            \qquad F_\eta(b)/J_s\longrightarrow1.                      \tag{4}
```
In particular there is a pinned row having at least
```math
           c_\eta s^{2/3}\left(\frac{\log\log s}{\log s}\right)^2
```
qualifying conjugates for all sufficiently large degrees in this branch, with an absolute $c_\eta>0$ for each fixed $\eta$.

For the proof it suffices by (1) and compactness to handle $x\to0$. In degree $2s$ the height lower bound gives $\log b\gg(\log\log s/\log s)^3$. Since $x=2\cosh(\log b)-2\ge(\log b)^2$, we have $J_s\gg_\eta s^{2/3}(\log\log s/\log s)^2$. In particular $J_s/(\sqrt s\log s)\to\infty$. [Voutier's quantitative height theorem](https://arxiv.org/abs/1211.3110)

For $j\asymp J_s$, the same grid comparison proving (2) now gives
```math
              \sum_{i\le j}d_i=(1+o(1))\frac{\pi^2 j^3}{3s^2},
              \qquad d_j=O(j^2/s^2)=o(x).
```
Indeed the relative error in summing squares is $O(\sqrt s\log(s)/j+s\log^2(s)/j^2)$, and $j=o(s)$ controls the fourth powers. Taking $j=\lfloor(1+\epsilon)J_s\rfloor$ in the universal deficit upper bound excludes $f-1\ge j$ eventually.

Conversely use $j=\lfloor(1-\epsilon)J_s\rfloor$ for $0<\epsilon<1$, put $\gamma=(1-\epsilon)^3$ and let $D_s=\sum_{i\le j}d_i$. Then $D_s/x\to\gamma/\eta$. In (3) and the weight construction use the variable $z=C/x$ for a fixed $C>\eta/(1-\gamma)$. The selected weights have total $(1+o(1))zxD_s/4=O(x)$, using $d_j=o(x)$. For each original trace choose any perturbation of the residual mass small enough to give $o(1)$ error in the normalized endpoint sum. The least compact node tends to $-2$, so (3) gives selected-to-exterior label ratios tending, after taking sufficiently large pins at each $s$, to $C/(1+C\gamma/\eta)>\eta$. The limiting displacement of the exterior Pisot root is below one for large $s$ since the selected mass tends to zero, $x\to0$, and the residual mass concentrates near $-2$. For each fixed $t$ that displacement is at least $t+\min v>0$. This supplies actual pinned rows and proves the lower bound of (4) after sending $\epsilon$ to zero.

Equation (1) leaves a single uniform counting question for the small Salem traces. On $0<x\le1/2$, does some absolute $c>0$ give $F_1(b)\ge c s^{2/3}$ for every sufficiently large $s$? An affirmative answer is equivalent to an absolute Salem gap by (1), compactness, and finiteness in bounded degree. The uniform lower bound for this count is open.
