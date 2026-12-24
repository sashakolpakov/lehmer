# Long progressions in many directions in the original binary sums

## One set of starting points for every step

Let $n=2^j$, let $p$ be an $n$-bit prime and let $x$ have order at least $n$ in the multiplicative group of the prime field. Put

~~~math
 A_v=\sum_{0\le i\lt v}\{0,x^i\},\qquad A=A_n,\qquad
 S_v=\ln|A_v|,\qquad S=S_n,\qquad s=S/n,\qquad L=\ln(1/s).
~~~

Let $`s_j`$ be the minimum of $s$ over these inputs. Take [retained indices and near-minimizers](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#the-bounds), so $`i^3s_i\ge j^3s_j`$ for $`j<i\le 2j`$, $`s_j\to0`$ and $`s\le(1+O(1/j))s_j`$. Write $d,H$ for the degree and log Mahler measure of the lifted unit $\alpha$, and put

~~~math
 X=S-nH,\qquad W=Xs^{1/3}/L,\qquad
 E=W\left(1+\frac{\ln(S/X)}{L}\right),\qquad
 h_0=\left\lfloor W/(sL^3)\right\rfloor .
~~~

Here $H\sim s$, $`0<X\ll S/j`$, $d\ll W$ and $d\ln n=o(S)$. In particular $`d=o(h_0)`$, $`h_0=o(n)`$ and $E=o(S)$.

**Theorem.** Fix $400\le r\le L$. There is a set $C\subseteq A$ with $`\ln|C|\ge S-O(W/r)`$ and an integer $D=d+a$ with

~~~math
        0\le a\ll d/L+\sqrt{dXs/L}+Xs/L\ll W/L .
~~~

For every integer $k\ge1$ and every integer $`0\le h\le h_0`$ there is a symmetric set $`F=F_{h,k}`$ containing zero such that

~~~math
 \boxed{\begin{aligned}
 \ln|F|&\ge S-D\ln(1+kr)-O(W/L),
 \\ \ln|F|&\ge S-d\ln(kr)-O(E),
 \\ c+\sum_{w\in F}\sum_{i=0}^h b_{w,i}x^i w&\in A
 \quad\left(c\in C,\quad b_{w,i}\in\mathbb Z,\quad
             \sum_{w,i}|b_{w,i}|\le k\right).
 \end{aligned}}                                                     \tag{1}
~~~

In particular $C+kF\subseteq A$ for $k$ independent additions. The same starting points work for every allowed linear combination. All the sums on the right are readings of the original binary word. Take $r=L$ for the most starting points, or $r=400$ for the strongest bound on long progressions.

For comparison, let $`\mathcal D_k`$ contain all steps $w$ for which $c,c+w,\ldots,c+kw$ belong to $A$ for **some** $c$, allowing a different start for each step and including zero. Then

~~~math
             \boxed{\ln|\mathcal D_k|
                           \le (S-d\ln k)_++O(W).}                  \tag{2}
~~~

Let $`k_*`$ be the largest $k$ allowing a nonzero step. Then

~~~math
           \boxed{\ln k_*\sim S/d,\qquad
            \ln|F|=(S-d\ln k)_++O(E+d\ln r).}
~~~

Moreover $A$ contains a proper progression of rank $d$ and log cardinality $(1-o(1))S$ at every center in $C$, with the same generators for all centers. The uniform positive lower bound for $s$ remains open.

## Reserving space around many centers

Use the [stable multiple and bounds (2)–(3)](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#a-test-at-one-length-and-its-double). The [retained comparisons](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#which-minima-satisfy-the-test) verify their hypotheses. The multiple $G$ of the minimal polynomial of $\alpha$ is monic with unit constant term and has degree $D=d+a$ as above. For the last estimate on $a$ use $d\ll W$ and $Xs/W=s^{2/3}L$. Let $`V_v`$ be the matrix of the first $v$ powers of the variable in the integral power basis modulo $G$. Let $\pi$ denote evaluation at $x$ on this lattice and $\Lambda$ its kernel. Put

~~~math
 V=V_n,\qquad Z=V[-1/2,1/2]^n,\qquad \mu=V\mathbf 1/2 .
~~~

Write $`V_\Lambda`$ for the volume of an image modulo $\Lambda$, measured on a fundamental domain. We recall the ingredients in the [proof of the uniform rounding estimate (12)](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#the-same-error-for-all-alphabets-and-additive-images) at alphabet one.

* There are an interval $I$ of length $O(X/s)$ and a decomposition $`Z=Z_{\rm out}+Z_I`$ into the corresponding sums of segments. With $\tau=1/100$ and $\gamma=1-O(s^{1/6})$, all lattice points of $`\mu+\gamma Z_{\rm out}+2\tau Z_I`$ are binary readings modulo $G$.
* For $`K=Z_{\rm out}+\tau Z_I`$ this choice of interval gives $`\ln V_\Lambda(K)\ge\ln V_\Lambda(Z)-O(D\sqrt{X/S})`$. There is a fundamental cell of $\mathbb Z^D$ in $2\omega Z$ for $\omega=O(s^{1/4})$. In particular $`|A|\le V_\Lambda((1+2\omega)Z)`$.
* For $t\ge1$ and a centered convex body $B$, [quotient scaling (8)](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#volume-on-the-quotient) gives $`V_\Lambda(tB)\le t^D V_\Lambda(B)`$.

Take $\rho=1/r$, $\sigma=\gamma-2\omega-2\rho$. For large indices $\sigma>0$ and $2\omega+2\rho\le\tau$. Use as $C$ the images of the lattice points in

~~~math
                 \mu+\sigma K+2\omega Z .
~~~

Adding any integral point of $2\rho Z$ keeps the result in the binary region by the two coefficient bounds on $I$ and its complement. In particular $C\subseteq A$. Subtracting the cell from points of $\mu+\sigma K$ rounds them to these centers before projection. The translated cells on the quotient have volume one, so $`|C|\ge V_\Lambda(\sigma K)`$. Scaling gives

~~~math
     S-\ln|C|\ll D\left(\rho+s^{1/6}+\sqrt{X/S}\right)\ll W/r.
~~~

Here $X/S\ll 1/j$ and $L=O(\ln j)$ by the degree lower bound used in the retained comparisons.

## Counting directions using the shorter word

Take $u=n-h$, $`Z_u=V_u[-1/2,1/2]^u`$ and set

~~~math
                 F=\pi\left(\mathbb Z^D\cap (2\rho/k)Z_u\right).
~~~

Choose a lift of each $w\in F$ in this body. Multiplying by the variable to power $i\le h$ shifts a real preimage with coefficients bounded by $\rho/k$ into the $n$ positions. The shifted vector is still integral in power coordinates, since multiplication by the variable preserves the integral lattice. Every combination in (1) therefore lifts into $2\rho Z$, as required.

Choose a maximal family of disjoint translates of $`(\rho/k)Z_u`$ centered on the binary readings modulo $G$ at length $u$, allowing boundary contact. They fit in a translate of $`(1+\rho/k)Z_u`$. The body is full dimensional by the first $D$ columns. Thus there are at most $(1+k/\rho)^D$ translates. Doubling their radii covers all these readings by maximality. After projection every covered reading differs from the corresponding center by a member of $F$. Consequently

~~~math
              \ln |F|\ge S_u-D\ln(1+k/\rho).
~~~

The [one missing interval estimate (1)](deleting-an-interval-from-the-ordinary-subset-sums.md#one-missing-interval) gives $`S_u\ge S-O(W/L)`$, proving the first bound in (1).

## Removing the extra degree from the exponent

Write $G=PQ$, where $P$ is the minimal polynomial and $Q$ is the cyclotomic product of degree $a$ from the stable multiple. Write $`Z_Q(v)`$ for the volume of the corresponding centered remainder body modulo $Q$ in length $v$, with $`Z_1(v)=1`$. We claim

~~~math
                         \ln Z_Q(u)\ll E .                           \tag{3}
~~~

Suppose $a>0$. At the width $m\asymp X/s$ of this multiple the [shorter volume bound (6)](the-affine-minimum-at-logarithmic-precision.md#the-cost-at-a-shorter-width) gives $`\ln Z_Q(m)\ll d+\sqrt{dXsL}+Xs\ll W`$. Let $`E_Q(v)`$ denote the log Euclidean volume of the first $v$ shifts of $Q$. The linear measure term vanishes. By complementary minors, the zonotope formula and Cauchy–Binet,

~~~math
      E_Q(v-a)\le\ln Z_Q(v)
            \le E_Q(v-a)+\tfrac12\ln\binom va\qquad (v\ge a).
~~~

We have $u\ge m$ eventually and $\ln((m-a)/a)\gg L$ since $a\ll W/L$. Thus the [angular width estimate (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
 E_Q(u-a)\ll
   \frac{\ln((u-a)/a)}{\ln((m-a)/a)}(E_Q(m-a)+a)
       \ll W\left(1+\frac{\ln(S/X)}{L}\right).
~~~

Also $a\ln(\mathrm e m/a)\ll W$ by $a\ll W/L$ and monotonicity in $a$. Hence $\ln\binom ua\le a\ln(\mathrm e m/a)+a\ln(u/m)\ll E$, proving (3).

In the power coordinates modulo $G$ use the integral basis

~~~math
       1,T,\ldots,T^{a-1},\quad Q,TQ,\ldots,T^{d-1}Q ,
~~~

omitting the first group if $a=0$. This change of basis is unimodular. Reduction modulo $Q$ now takes the first $a$ coordinates. Let $B$ be the section of $`Z_u`$ above zero, in the last $d$ coordinates. By central symmetry and Brunn–Minkowski this section has maximal volume. Hence Fubini gives

~~~math
        \mathop{\mathrm{vol}}_d B\ge
           \mathop{\mathrm{vol}}_D Z_u/Z_Q(u)\ge\exp(S_u-O(E)).
~~~

For the last step attach a centered unit cube at each binary reading modulo $G$ before projection. These cubes lie in a translate of $`2Z_u`$ by the first $D$ columns and have disjoint interiors, so $`\mathop{\mathrm{vol}}_D Z_u\ge 2^{-D}|A_u|`$.

The lattice points of $(2\rho/k)B$ have distinct images in $F$. Indeed add any one fixed lifted center to each such point. The resulting vectors are binary readings modulo $G$. If two agree in the prime field, their readings at $\alpha$ agree by exact lifting. Their difference reduces to zero modulo both $P$ and $Q$, and so vanishes modulo $G$ by coprimality over the rationals and monic division.

A translate of $(\rho/k)B$ contains at least its volume in integer points by averaging over a fundamental cell. Subtracting one of them gives that many distinct points of $(2\rho/k)B$. Thus

~~~math
            |F|\ge (\rho/k)^d\mathop{\mathrm{vol}}_d B .
~~~

This proves the second bound in (1) even when the dilation tends to zero arbitrarily fast.

## The opposite bound and properness

The partition of doubled binary sums lifts exactly to $O=\mathbb Z[\alpha]$ by the norm bound $`nH+d\ln(2n)<\ln p`$. If $`c_i=c+iw`$ for $0\le i\le k$, the unique algebraic readings above them satisfy the same identities $`c_{i+1}+c_0=c_i+c_1`$. Thus the difference of the last and first readings is $k$ times the lifted first difference. Distinct directions give distinct endpoint differences in $O$, since multiplication by $k$ is injective there and reduction of the first difference recovers $w$.

The lifted difference set is a translate of the sum of two copies of $`A_n(\alpha)`$ by complementation. All the endpoint differences lie in $kO$. Apply the [largest fiber bound (1)](one-saturation-threshold-for-every-ideal-and-every-alphabet.md#counting-every-residue-including-the-largest-fiber) with $q=2$, $v=n$ and ideal $kO$ of index $k^d$. Its length requirement follows from $X/S\to0$ and its error is $O(W)$. This proves (2).

Even one nonzero step implies $k^d\le\exp(nH+d\ln n)$ by taking the absolute norm of the lifted endpoint difference. Thus $d\ln k\le S+o(S)$. Conversely choose $`h=h_0`$ and

~~~math
           k=\left\lfloor r^{-1}\exp\left((S-\sqrt{SE})/d\right)
                  \right\rfloor .
~~~

Since $d\ln r=o(S)$ and $E=o(S)$, we have $\ln k\sim S/d$. The margin $\sqrt{SE}$ dominates the error $O(E)$ in (1), giving $`|F|>1`$. This proves the lower bound on $`k_*`$.

Take $0\ne w\in F$. Use the directions $x^i w$ for $`0\le i<d`$ and coefficients of modulus at most $\lfloor k/d\rfloor$. These choices all fit (1). They are distinct because a collision, after canceling $w$, would give a nonzero polynomial of degree below $d$ vanishing at $x$ with coefficients bounded by $2k$. Its value at $\alpha$ is nonzero of log absolute norm at most $dH+d\ln(2kd)=o(n)$, impossible upon reduction. Finally $d\ln d=o(S)$ gives $d\ln(2\lfloor k/d\rfloor+1)\sim S$, as claimed.

## Requiring all shifts of a direction

Here is a version valid even when the required shifts use almost the whole word. For $0\le h\le n$ let

~~~math
        \mathcal D_{k,h}=\bigcap_{i=0}^h x^{-i}\mathcal D_k .
~~~

Thus even the starting points witnessing membership may differ between shifts. Uniformly for these $h$ and every $k\ge1$,

~~~math
 \boxed{\displaystyle
       \ln|\mathcal D_{k,h}|=\big((1-h/n)S-d\ln k\big)_++O(X).}       \tag{4}
~~~

The same estimate holds for a single symmetric set of directions satisfying the simultaneous signed sum condition in (1) with the same $C$. In particular the error here is $O(S/j)$. For any fixed $\epsilon>0$, uniformly for $h\le(1-\epsilon)n$ the longest progression subject to the shift requirement has

~~~math
                  \ln k_*(h)\sim (1-h/n)S/d.                         \tag{5}
~~~

The same asymptotic holds with the simultaneous signed sum requirement. Neither (4) nor (5) requires a new choice of multiplier for any $h$.

For the lower estimate take $u=n-h$. Use the same definition of $F$ for $u\ge m$, with $m$ the construction width above. In the exceptional range $`u<m`$ we can just take zero since $uH=O(X)$. The proof that signed sums stay in $A$ uses only $u+h=n$. We improve the lower estimate for the central section at width $u$ by using a shorter section twice.

Let $`B_v`$ be that section at width $v$, identified by division by $Q$ with the real power space modulo $P$. At width $m$,

~~~math
        \ln|B_m|\ge (m-D)H-\ln Z_Q(m)\ge mH-O(W)
~~~

by the maximal-section argument and the Euclidean Gram lower bound for volume modulo $G$ (the shift excess is nonnegative). Write $`T_P`$ for multiplication by the variable modulo $P$. Both $`B_m`$ and $`T_P^{u-m} B_m`$ lie in $`B_u`$. Let $U$ be the invariant real subspace on which all eigenvalues have modulus at most one. The determinant in modulus on the quotient for $`T_P^{u-m}`$ is $e^{(u-m)H}$. Each fiber of the sum of the two bodies over the projection of the second contains a translate of $`B_m\cap U`$. This is a largest section of the first. Hence

~~~math
     2^d|B_u|\ge |B_m+T_P^{u-m}B_m|
                   \ge e^{(u-m)H}|B_m|.
~~~

The lattice point argument gives $`\ln|F|\ge uH-d\ln(kr)-O(W)`$. This proves the required lower bound, as $d\ln r\ll X$ and $S-nH=X$.

For the upper estimate take any $`w\in\mathcal D_{k,h}`$. Lift the successive step differences to $`z_i\in O`$ using their respective progressions. Then $`z_i=\alpha^i z_0`$ and $`kz_i`$ is a difference of two length-$`n`$ readings. Indeed the congruence $`z_{i+1}=\alpha z_i`$ lifts by the norm bound $`(n+1)H+d\ln(4n)<\ln p`$, and each progression lifts as above. In particular there are no nonzero directions unless

~~~math
                     d\ln k\le uH+d\ln n .
~~~

To see this, bound each conjugate of $`kz_0`$ by $n$ at nonexpanding roots and by $`n|\sigma\alpha|^{u}`$ at expanding roots, using the last difference there. This proves (5) with the preceding lower bound since $d\ln n=o(S)$.

For the count in (4), use the Lewis matrix $M$ for the first $n$ power columns modulo $P$ itself as in the [volume comparison](deleting-an-interval-from-the-ordinary-subset-sums.md#comparing-volumes-after-a-deletion). Then $`\ell(M)\le\ln Z_P(n)\le nH+O(X)`$ by the normalized volume lower bound and $`E_P(n)\ll X`$. The same one-step comparison as in [the two-block proof](deleting-an-interval-from-the-ordinary-subset-sums.md#a-choice-between-two-counts) bounds all exterior norm expansions of $`T_P`$ in metric $M^{-1}$ by $e^{O(s)}$. In detail the interval determinant minimum $`\phi_n=\ell(M)+d/2`$ is $O(S)$, and the increments from length $d$ on are nonnegative and decreasing.

Use the metric

~~~math
       R=M^{-1}+(T_P^h)^{\mathsf T}M^{-1}T_P^h .
~~~

It has the same exterior bound by restriction to the invariant graph of $`T_P^h`$ in the product. In $M^{-1}$ coordinates the product of singular values above one of $`T_P^h`$ is at least $e^{hH}$. Consequently

~~~math
                   \ell(R)\ge hH-\ell(M)\ge -uH-O(X).
~~~

Apply the [invariant span argument and Gaussian bound (13)](deleting-an-interval-from-the-ordinary-subset-sums.md#from-invariant-subspaces-to-every-lattice) to $\mathbb Z^d$ in metric $k^2 R$. By irreducibility the only invariant saturated lattices have rank zero or $d$. Thus the minimum log covolume is at least $`-(uH-d\ln k)_+-O(X)`$. The possible $`z_0`$ are distinct for distinct $w$ and have squared norm at most $8d$ in this metric, by the normalized radius bound for the two endpoint differences. Equation (13) at threshold zero and a fixed small Gaussian width bounds their log count by $`(uH-d\ln k)_++O(X)`$. This proves (4).

## A formula using only counts in the prime cycle

Write $kA$ for the sum of $k$ copies of $A$, and put

~~~math
                    q=\min\{k\ge1:|kA|\ge |A|^2\}.
~~~

This exists since $`2S<\ln p`$ eventually and $A$ contains $0,1$. The [saturation estimate (2)](one-saturation-threshold-for-every-ideal-and-every-alphabet.md#counting-every-residue-including-the-largest-fiber) gives $`\ln|kA|=\min(\ln p,S+d\ln k)+O(W)`$ simultaneously at all $k$. Applying it at $q-1,q$ gives $d\ln q=S+O(W)$, since the jump in $d\ln k$ is at most $d\ln 2$ there. Thus (4) yields

~~~math
 \boxed{\displaystyle
  \frac{\ln|\mathcal D_{k,h}|}{\ln|A|}
        =\left(1-\frac hn-\frac{\ln k}{\ln q}\right)_+
                   +O(1/j).}                                        \tag{6}
~~~

Indeed one need only substitute the estimate for $d$ when $\ln k\le2\ln q$, since above this both positive parts vanish. In particular $\ln q/\ln n\to\infty$ by $d\ln n=o(S)$. Equation (5) gives $`\ln k_*(h)\sim(1-h/n)\ln q`$ away from the right endpoint. One can eliminate the larger alphabet entirely by differencing (4) with its value at zero shifts.

~~~math
 \ln|\mathcal D_{k,h}|=
        \left(\ln|\mathcal D_{k,0}|-\frac hn\ln|A|\right)_+
                       +O(S/j).
~~~

For example, at a fixed fraction of the shift range, the number of surviving directions is determined, to this logarithmic precision, just by counting the ordinary sums and the original progression directions.

## What survives a full word of shifts

At $h=n$ the error in (4) can hide every nonzero direction. We now resolve the count at that scale. Use just the two ordinary counts

~~~math
             B=2S_{n/2}-S,\qquad \lambda=\frac{S-B}{n}.
~~~

For $k=1$ the set $`\mathcal D_{1,h}`$ is precisely $`\bigcap_{i=0}^h x^{-i}(A-A)`$. We have, uniformly over **all** integers $h\ge0$,

~~~math
  \boxed{\displaystyle
   \ln\left|\bigcap_{i=0}^h x^{-i}(A-A)\right|
                =(S-h\lambda)_++o(B).}                               \tag{7}
~~~

In particular there are $\exp((1+o(1))B)$ directions after $n$ shifts. Even a further $\lfloor tB/\lambda\rfloor$ shifts for fixed $`0<t<1`$ leave $\exp((1-t+o(1))B)$ directions. All the shifts of a set of this log size work in both signs at **every** point of the same $C$ in (1). For $t>1$ the upper estimate is $\exp(o(B))$, which need not exclude isolated directions.

More generally

~~~math
 \begin{aligned}
 (S-h\lambda-(d+3a)\ln k)_+-o(B)
       &\le\ln|\mathcal D_{k,h}|
          \le(S-h\lambda-d\ln k)_++o(B).
 \end{aligned} \tag{8}
~~~

The lower bound again works for a common set and all signed sums of cost at most $k$. Thus at $h=n$ one can still take $\ln k$ to be a small absolute multiple of $Ls^{-1/3}$ while retaining at least $\exp(B/2)$ directions, since $d+3a\ll W$. In the range $Xs=o(dL)$ the bounds agree to $o(B)$ at $h=n$ for every $k$.

For the proof the [two losses estimate (2)](../2026-12-23/the-loss-on-both-sides-of-a-retained-length.md#two-counts-from-the-same-multiplier) gives $B=X+o(X)$. Therefore $\lambda=H+o(X/n)$. The [preservation estimate (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) from $n/2$ to $v$ and from $v$ to $n$ shows

~~~math
                S_v=vH+X+o(X)\qquad(n/2\le v\le n).
~~~

In the upper argument for (4) we can use $`\ell(M)\le\ln Z_P(n)\le S+O(W)`$ by [the affine comparison (3)](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate) for the identity image. The argument with $R$ works for every $h\ge0$, because only one-step equalities have to lift. It gives

~~~math
               \ln|\mathcal D_{k,h}|\le(S-hH-d\ln k)_++O(W).
~~~

This proves the upper bound since for $h\ge3n/2$ both positive parts vanish eventually.

For the lower bound take first $0\le h\le n$, put $l=\lceil h/2\rceil$ and $u=n-l$. Group the pairs $`(b_0,b_1)\in A_u^2`$ by $`x^l b_0-b_1`$. The labels lie in a translate of $2A$ by complementation. Its log size is at most $S+O(W)$ by the [doubling estimate (1)](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#the-bounds). A largest class has log size at least

~~~math
                     2S_u-S-O(W)=S-hH+o(X).
~~~

Here $H=o(X)$, and the first coordinate determines the pair in this class.

For $`n<h\le 3n/2`$ put $u=n/2$, $v=h-n$. Group triples in $`A_u^3`$ by

~~~math
               (x^u b_0-b_1,\ x^v b_1-b_2).
~~~

The first label lies in a translate of $A$ since the blocks are disjoint. The second lies in a translate of $`2A_{u+v}`$, of log size $`S_{u+v}+O(W)`$ by the same affine comparison (3) with alphabets one and two. The algebraic upper bound suffices. A largest class now has log size at least

~~~math
              3S_u-S-S_{u+v}-O(W)=S-hH+o(X).
~~~

Again the first coordinate determines the tuple.

Write $b=2$ or $3$ for the number of coordinates. Choose one integral binary representative modulo $G$ for each reading on $u$ positions. In either class subtract one fixed tuple of representatives. The differences lie in twice the central section $Y$ of $`Z_u^b`$ by the real subspace defined by the homogeneous label equations **modulo $P$**. Indeed each label equality lifts by the norm test on length $n$ with bounded coefficients. The first component modulo $P$ is free, determines all the others modulo $P$, and each component has $a$ free extra coordinates. Thus this subspace has dimension $d+ba$.

Pack disjoint translates of $(\rho/k)Y$ centered at these differences, allowing boundary contact. They fit in $(2+\rho/k)Y$, so at most $(1+2kr)^{d+ba}$ suffice in a maximal packing. One center has at least the size of the class divided by this number within $(2\rho/k)Y$. Subtract that center. The first-coordinate readings now give distinct steps $w$. In the pair case the components realize $w,x^l w$ in $`(2\rho/k)Z_u`$. In the triple case they realize $w,x^u w,x^{u+v}w$ there. Any one component can be shifted through $n-u$ more positions with its small real lift. The resulting intervals of shifts cover $[0,h]$ in either case. Every signed sum of cost at most $k$ therefore lifts into $2\rho Z$ as in (1). Include zero and negatives as well.

The log packing cost is $(d+ba)\ln k+O(W\ln L)$, where $W\ln L=o(X)$. This proves the lower bound in (8), taking just zero when it suffices. The case $k=1$ gives (7).

## Ruling out a last nonzero direction

A single nonzero step in $`\mathcal D_{k,h}`$ gives a matrix of signed coefficients. Put $m=h+1$ and suppose $m\ge d$. Write $`g_P(v)`$ for half the log Gram determinant of the first $v$ power columns modulo $P$ in its integral power basis. Then the following bound has **no unspecified constant**.

~~~math
 \boxed{\displaystyle
             d\ln k+g_P(m)-g_P(n)\le\frac d2\ln\frac{nm}{d}.}          \tag{9}
~~~

In particular $k\le n/\sqrt d$ at $h=n-1$.

To see this, let $`U_v`$ be the power matrix modulo $P$ and let $`M_z`$ be multiplication by the nonzero integral first difference $`z=z_0`$ above. For every $`0\le i<m`$ the endpoints of the corresponding progression give a signed reading equal to $k\alpha^i z$. Thus

~~~math
             U_n R=kM_z U_m,\qquad R\in\{-1,0,1\}^{n\times m}.
~~~

Left multiply by $`(U_n U_n^{\mathsf T})^{-1/2}`$. On the left the sum of squared entries is at most $nm$ since the normalized power matrix has orthonormal rows. Hence the product of the $d$ singular values is at most $(nm/d)^{d/2}$. On the right the same product is $`k^d|\det M_z|\exp(g_P(m)-g_P(n))`$ with $`|\det M_z|\ge1`$. This proves (9).

In the particular regime

~~~math
                s\sim\frac94\left(\frac{\ln\ln n}{\ln n}\right)^3,
~~~

the [degree and count comparison](../2026-12-23/the-first-injective-shift-of-ordinary-subset-sum-differences.md#the-native-count-fixes-the-logarithmic-size) gives $\ln d\sim\ln n$ and $B\sim X\sim(d/2)\ln n$. The argument there applies to this lift since $H\le s$ and its binary partition lifts exactly. Also $a=o(d)$ by the bound preceding (1) on the extra degree. It follows that

~~~math
 \boxed{\begin{aligned}
       k_*(n)&=n^{1/2+o(1)},
       \\ \max\{h:\mathcal D_{1,h}\ne\{0\}\}
                &=n+(1+o(1))B/\lambda .
 \end{aligned}}                                                     \tag{10}
~~~

In fact for fixed $t\ge0$ and $k=n^{\beta+o(1)}$ with $\beta\ge0$, at $h=n+\lfloor t B/\lambda\rfloor$ the log count is $(1-t-2\beta+o(1))B$ when $`t+2\beta<1`$. There is **no** nonzero direction when $t+2\beta>1$. The first assertion uses (8). For the second use $`g_P(m)-g_P(n)\ge(m-n)H`$ by nondecreasing shift excess, while the right side of (9) is $(1+o(1))B$. Nestedness in $h,k$ gives (10). The lower bounds continue to hold with the common starts and signed sums. At equality the estimates do not decide whether an individual direction survives.

The leading-rate regime is a hypothesis. At an arbitrary slow retained minimum, (8) and (9) leave a gap between the lower and upper estimates for the last nonzero direction.

## A lower bound for the binary count from one containment

Define $K$ entirely in the prime cycle. It is the largest integer $k\ge0$ for which there exist $c$ and $w\ne0$ with

~~~math
        c+w\left\{\sum_{i=0}^{n} e_i x^i:
                  e_i\in\mathbb Z,\ \sum_{i=0}^{n}|e_i|\le k\right\}
                  \subseteq A .
~~~

Here $A$ itself has just the original $n$ binary positions. Since $A$ is proper, $K$ is finite. At every slow retained near-minimum as in the theorem, $K\to\infty$ and

~~~math
       \boxed{\displaystyle
       \ln|A|\ \ge\ (9/32-o(1))\,n
                       \left(\frac{\ln\ln K}{\ln K}\right)^3 .}      \tag{11}
~~~

The same estimate holds with the weaker requirement of a separate progression for each shift, using $`k_*(n)`$ in place of $K$.

Indeed put $Z=(9/(4s))^{1/3}$. The [degree contribution (2)](../2026-12-23/the-loss-on-both-sides-of-a-retained-length.md#two-counts-from-the-same-multiplier) gives $d\le(2+o(1))X/(Z\ln Z)$. Since $a=O(W/L)=o(X/(Z\ln Z))$, the same holds for $d+3a$. Fix $`0<\epsilon<1`$ and take

~~~math
       k=\left\lfloor\exp\left((1-\epsilon)Z\ln Z/2\right)\right\rfloor .
~~~

The simultaneous lower bound in (8) at $h=n$ supplies $\exp((\epsilon-o(1))X)$ or more choices of $w$, with one common $c$. In particular $\ln K\ge(1-o(1))Z\ln Z/2$. Since $\ln u/u$ decreases at large $u$, we have $\ln\ln K/\ln K\le(2+o(1))/Z$. Cubing gives (11). At the leading rate in (10), $\ln K\sim(\ln n)/2$, so (11) recovers the leading coefficient $9/4$.

Consequently it would suffice to prove an **absolute upper bound on $K$** at one minimizing input per sufficiently large retained length whenever the minimum rate is sufficiently small. In fact for this implication one may even require the containment at $\exp(S-O(W/L))$ different centers with the same $w$, by taking $r=L$ in (1) and using the packing in (8). We do not know such an upper bound. The estimate $K\le n/\sqrt d$ from (9) still grows with the word length.
