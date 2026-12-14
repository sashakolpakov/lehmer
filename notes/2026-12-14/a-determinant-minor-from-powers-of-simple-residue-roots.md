# A determinant minor from powers of simple residue roots

Let $R$ be a monic integer polynomial of degree $d$ with unit constant term. For $a\ge d$ let $C$ be the $d$-by-$`a`$ matrix of coefficient columns of $1,T,\ldots,T^{a-1}$ modulo $R$, in its first power basis. Write $H_a=CC^{\mathsf T}$. Its determinant equals the Toeplitz determinant of the autocorrelations of the coefficients of $R$. In the factorial problem $d=D+1$, $a=D\lceil\ln D\rceil$, and the required lower bound is $\ln\det H_a\ge2ca$ with one absolute $c>0$. [The finite determinant criterion](which-finite-quotient-counts-the-surplus-in-the-factorial-annulus.md#when-one-integer-determinant-suffices)

Fix $t\ge1$ with $t(d-1)\lt a$. First suppose distinct complex roots of $R$ have distinct $`t`$th powers. For each rational prime $\ell$, take the simple roots of $\bar R$ over an algebraic closure of the field with $\ell$ elements and let $n_{\ell,b}$ count those with $`t`$th power $b$. Then

```math
 \tfrac12\ln\det H_a\ \ge
       \ \sum_\ell\ln\ell\sum_b\binom{n_{\ell,b}}2 .                     \tag{1}
```

Every prime contributes to the *same* integer minor. Its exponents are $0,t,\ldots,(d-1)t$. On distinct roots $z_i$ its absolute determinant is the ratio of the powered and original Vandermonde determinants. Equivalently it is the absolute value of the product, over $i<j$, of

```math
                \sum_{k=0}^{t-1}z_i^k z_j^{t-1-k} .
```

This latter identity is polynomial in the roots and extends to repeated roots, where an equal pair contributes $tz_i^{t-1}\ne0$. Every factor is an algebraic integer. Distinct simple roots modulo $\ell$ lift to roots of $R$ in a common finite unramified extension of $\mathbb Q_\ell$, by choosing its residue field to contain them and applying Hensel's lemma. Their difference is a unit. When their $`t`$th powers agree in the residue field, the displayed factor has valuation at least one with $v_\ell(\ell)=1$. Cauchy–Binet bounds the squared minor by $\det H_a$. This proves (1). The power-order index formula for irreducible polynomials uses the same Vandermonde quotient. Here the lower bound retains all colliding pairs in each residue fiber. [Power-order indices](../../research/lehmer-mahler-measure/common-divisors-of-two-power-order-indices.md#galois-conjugates-and-local-minima) · [Unramified extensions of local fields](https://math.ucla.edu/~sharifi/notes/algnum-ch06.html)

## A minor when the original powers coincide

Suppose now that $R$ is squarefree. Group its distinct roots into sets $X_i$ of equal $`t`$th power $y_i$. Order these sets by decreasing size $c_1\ge\cdots\ge c_m$. In place of the single stride choose the $d$ exponents

```math
       tj+k,\qquad 0\le j\lt m,\quad 0\le k\lt c_{j+1}.
```

They are distinct since $c_i\le t$. The largest is at most $t(d-1)$, since $d\ge m+c_m-1$. In the matrix evaluating $y^j z^k$ at $z\in X_i$, replace $y^j$ by $\prod_{l=1}^j(y-y_l)$. The lower $y$-degrees times the same $z^k$ are present by the ordering of the sizes, so the change has determinant one. The resulting matrix is block triangular with a Vandermonde block on each $X_i$, multiplied on that block by $\prod_{l<i}(y_i-y_l)$. Divide by the original Vandermonde on all roots. The selected minor has absolute value

```math
 \left|\prod_{i\lt j}\frac{(y_j-y_i)^{c_j}}
              {\prod_{u\in X_i,\ v\in X_j}(v-u)}\right| .               \tag{2}
```

Each pair factor is nonzero and integral over $\mathbb Z$. Indeed $\prod_{u\in X_i}(Z-u)$ divides $Z^t-y_i$ over the algebraic integers. Substitute each $v\in X_j$ into the complementary monic factor and multiply.

Fix an $\ell$-adic embedding of the splitting field. For every pair of true fibers $X_i,X_j$ for which all their roots have simple reduction modulo $\ell$ and $\bar y_i=\bar y_j$, the denominator in (2) is a unit and this pair contributes at least $\min(c_i,c_j)$ to the valuation. Summing these contributions with weight $\ln\ell$ over all primes bounds $\tfrac12\ln\det H_a$ below. In particular, in a packet of $n$ simple roots with the same $`t`$th power after reduction, if all their true fibers are contained in the packet and have sizes at most $g$, the gain in valuation is at least $n(n-g)/(2g)$. This follows from $\min(c_i,c_j)\ge c_ic_j/g$ and $\sum_i c_i^2\le gn$. Thus on the factorial schedule a positive fraction of the roots in full $t$-element packets at a fixed prime, with bounded true fiber sizes and $t\asymp\ln D$, gives the required positive exponent.

## A lower bound on the individual measure

For a fixed odd $\ell$, call a residue value $b$ eligible if **every** root of $R$ whose $`t`$th power reduces to $b$ has simple reduction. Let $S$ be $\ln\ell$ times the sum of $\min(c_i,c_j)$ over pairs of distinct true fibers in these packets. Put $h=\ln M(R)$. For every $k\ge0$,

```math
        (k+1)S\ \le\ \tfrac d2\ln d+t\ell^k(d-1)h .                    \tag{3}
```

Use (2) at stride $t\ell^k$, allowing a wider list of columns. Frobenius on residue values is injective, so an eligible packet can only receive roots from itself. For two different $y_i,y_j$ there, their ratio lies in $1+\ell\mathcal O$ in an unramified local field. For any $w\ne1$ in this group, binomial expansion gives $v_\ell(w^\ell-1)=v_\ell(w-1)+1$ because $\ell$ is odd. Thus the true fibers in this packet are preserved and each numerator difference has valuation at least $k+1$. All other pairs contribute nonnegatively. On the other hand (2) is a determinant of evaluations divided by the original Vandermonde. The latter has modulus $`\sqrt{|\mathop{\mathrm{disc}}R|}\ge1`$. Every exponent used is at most $t\ell^k(d-1)$. Hadamard on its rows gives the upper bound in (3).

For instance, if $S\ge\eta d\ln d$ and $t\le A\ln d$ for fixed $\eta,A>0$, then $`h\ge h_*:=((k+1)\eta-1/2)/(A\ell^k)`$ for any $k$ for which the numerator is positive. For $R=(T-1)P$ with $P$ irreducible, write $Y_N$ for the number of ordinary binary endpoints at a root of $P$. For **every** width $N\ge1$ this gives

```math
 \ln Y_N\ \ge\ N I(h_*),\qquad
 I(s)=\delta_s\mathop{\mathrm{arctanh}}(\delta_s)-s,\qquad
 \delta_s=\sqrt{1-e^{-2s}}.
```

Indeed $\ln M(P)=h$ and the Gaussian binary estimate bounds every fiber modulo $P$ by $2^N e^{-NI(h)}$. The function $I$ increases, since its derivative as a function of $\delta_s$ is $`\mathop{\mathrm{arctanh}}(\delta_s)`$. The same estimate holds for the original prime-field list whenever its binary equality partition lifts to $P$. With reducible $P$ it gives the count of residues of the binary words modulo the entire polynomial $P$. When $h\to0$, (3) forces the weighted number of extra pairs to be $o(d\ln d)$ uniformly at all $t=O(\ln d)$ for every fixed odd prime. [Gaussian estimate on every binary fiber](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Transfer of the binary equality partition](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

## A ten-term collision with an exact count of ordinary binary sums

Let $h=5^v$ with $v\ge1$. Put

```math
 f(Y)=-1+Y+Y^2+Y^3+Y^4,\quad g(Y)=Y^4f(1/Y),\quad
 F(X)=f(X^h)+Xg(X^h),\quad P(X)=-F(X)/(X+1).
```

The reciprocal polynomial $F$ has odd degree $4h+1$ and ten nonzero coefficients, all signed units. Its factor $P$ is monic of degree $4h$ and constant coefficient one. Modulo two, $P=1+X^h+X^{2h}+X^{3h}+X^{4h}=\Phi_{5^{v+1}}(X)$ is irreducible. Indeed $2$ has order four modulo five and $v_5(2^{4\cdot5^s}-1)=s+1$ by binomial expansion. Thus Frobenius acts transitively on the primitive roots. In particular $P$ is irreducible over $\mathbb Q$. Since $F(1)=6$ and its leading coefficient is negative, $P$ has a real root greater than one. Every root is therefore nontorsion.

At any root put $`Y_N=|\{\sum_{i<N}\epsilon_i X^i:\epsilon_i\in\{0,1\}\}|`$, with the sums evaluated at that root. The first width with a collision is $4h+2$. More generally, if $4h+1\le N\le5h$ and $m=N-4h-1$, then

```math
  Y_N=2^N u_m,\qquad u_0=1,\quad u_1=1023/1024,\quad
  u_m=u_{m-1}-u_{m-2}/1024\quad(m\ge2).                              \tag{4}
```

To see this, $P(-1)=-F'(-1)=8h+1$, using $f(-1)=g(-1)=-1$, $f'(-1)=-2$ and $g'(-1)=6$. Any signed difference at width $N\le5h$ has absolute value at most $N$ when evaluated at $-1$. If it is divisible by $P$, its cofactor therefore vanishes at $-1$. Thus every nonzero difference giving a collision is $FQ$ for an integer polynomial $Q$ of degree at most $m-1$. Below width $4h+2$ there is no such nonzero difference.

In $FQ$ the five blocks at $0,h,2h,3h,4h$ have lengths at most $m+1\le h$. Their two coefficient columns, before multiplication by $Q$, are $A=(-1,1,1,1,1)$ and $B=(1,1,1,1,-1)$. Thus the condition that $FQ$ is signed is exactly $|q_i+q_{i-1}|,|q_i-q_{i-1}|\le1$ at every index, with zero padding. Equivalently $|q_i|+|q_{i-1}|\le1$. All differences therefore consist of disjoint translated copies of $F$ with signs and nonadjacent starting indices. In the sign encoding $2\epsilon_i-1$ of the bits, each elementary move exchanges the adjacent column pairs $(A,B)$ and $(-A,-B)$. Because $A\ne\pm B$, this exchange preserves the availability of all other moves. Choosing the second orientation everywhere gives exactly one word in each endpoint fiber. The count of endpoints is the number of words avoiding the first orientation at all $m$ possible starts. At one start its probability is $2^{-10}$. Occurrences at adjacent starts are impossible, and those on any set of nonadjacent starts are independent. Inclusion–exclusion on a path gives (4), by splitting at its last possible start.

At width $4h+2$ exactly $2^{N-10}$ pairs coalesce. At $h=5$, enumerating all signed multiples of $P$ through width 25 and joining the colliding binary words gives $4190208$, $8372224$, $16728080$ and $33423456$ endpoints at widths 22 through 25, respectively. At $N=5h$, solving the quadratic recurrence gives

```math
 \lim_{v\to\infty}\frac{\ln Y_{5h}}{5h}
   =\ln2+\frac15\ln\!\left(\frac{1+\sqrt{255/256}}2\right)
   =0.69295158\ldots .
```

These counts occur in actual prime cycles at prescribed widths. For any choice $4h+2\le N\le5h$ tending to infinity, put $n=2^N$ and $X=2^{n-1}$. In each sufficiently large prescribed dyad $(X,2X)$ the degree-one realization theorem supplies $X^{1-o(1)}$ primes with a scalar mark of order at least $p^{1/2-o(1)}$ having this same binary equality partition. Here $N\ln(2N)=o(n)$ and the mark's prescribed width $\lfloor\log_2\lceil\log_2p\rceil\rfloor$ is precisely $N$. The two subsets from the ten-term relation coincide at each mark. [Uniform realization, including large multiplicative order](../2026-12-13/realizing-the-worst-weighted-subset-masks-in-every-prime-dyad.md)

### The integer stride minor and the all-width bound

The polynomials $f,g$ are coprime over $\mathbb Q$. Their difference $g-f=2(1-Y^4)$ and the values of $f$ on the fourth roots of unity give $`|\mathop{\mathrm{Res}}(f,g)|=48`$. Each root $x$ of $F$ is determined by its $`h`$th power $y$, since $x=-f(y)/g(y)$. In characteristic three every $`h`$th root of unity $z\ne1$ is a simple root of $P$: $F(z)=0$ and $F'(z)=hz^{h-1}(10+2z)\ne0$, and none of these roots is $-1$. Their one residue packet in (1) already gives $v_3(I_h)\ge\binom{h-1}2$ for the stride minor $I_h$ on $P$.

In fact its exact absolute value is

```math
        I_h=[\mathbb Z[\alpha]:\mathbb Z[\alpha^h]]
                  =48^{\binom h2},\qquad P(\alpha)=0 .                 \tag{5}
```

First compute the full index for $F$. Present the order $\mathbb Z[X]/(F)$ over $A=\mathbb Z[Y]$ by $X^h=Y$ and $f(Y)+Xg(Y)=0$. After quotienting additively by the image of $A$, the $A$-module generators $e_i=X^i$, $1\le i<h$, satisfy exactly

```math
             g e_1=0,\qquad f e_i+g e_{i+1}=0\ (1\le i\lt h-1),
                  \qquad f e_{h-1}=0.
```

These come from the multiples by $1,X,\ldots,X^{h-1}$ of the defining relation, which generate all relations over $A$. The annihilator of $e_1$ is $(g,f^{h-1})$. Indeed in a combination of relators supported on $e_1$, the coefficients on the last $h-1$ relators must cancel in pairs, satisfying $g a_{i-1}+f a_i=0$ at $2\le i<h$. Coprimality in the unique factorization domain $A$ forces $a_1$ to be a multiple of $f^{h-2}$, and every such choice occurs. Killing $e_1$ gives the same presentation with one fewer generator. The successive factors thus have orders $`|A/(g,f^i)|=|\mathop{\mathrm{Res}}(f,g)|^i`$ for $1\le i<h$, by the determinant of multiplication by $f^i$ modulo the unit-leading polynomial $g$. Their product is the full index on $F$. Removing its root $-1$ from the Vandermonde quotient changes that index by the absolute resultant of $P$ with $(X^h+1)/(X+1)$. This is one: $P(\zeta)=1$ at all $\zeta^h=-1$, $\zeta\ne-1$, since $f(-1)=g(-1)=-1$. This proves (5).

Hadamard on the $4h$ conjugates at stride $h$, divided by the original Vandermonde of modulus at least one, now gives

```math
 \ln M(P)\ \ge\ \frac{\binom h2\ln48-2h\ln(4h)}{h(4h-1)}
                               \ \longrightarrow\ \frac{\ln48}{8}
                         \quad\text{on the right}.
```

Thus the integer minor alone gives $\ln Y_N/N\ge I((\ln48)/8)-o(1)=0.35449458\ldots-o(1)$ at **every** width. The limiting measure gives a larger all-width bound. By the Boyd–Lawton limit theorem applied to $f(Y)+Xg(Y)$ at $(Y,X)=(T^h,T)$, $\ln M(P)$ tends to the two-variable logarithmic measure. Jensen in $X$ identifies it with $\ln M(f)$ since $|f(Y)|=|g(Y)|$ on the unit circle. The polynomial $-g(Y)=Y^4-Y^3-Y^2-Y-1$ has one exterior root $\tau=1.9275619754\ldots$. Indeed $(Y-1)(-g)=Y^4(Y-2)+1$. For any $0<c<1$, Rouché shows $Y^4(Y-2)+c$ has one exterior root. At $c=1$ only $Y=1$ can lie on the circle, and $-g$ has a positive root in $(1,2)$. Consequently $M(f)=\tau$ and $\ln Y_N/N\ge I(\ln\tau)-o(1)=0.43296369\ldots-o(1)$ uniformly in $N$. [Boyd–Lawton theorem and Jensen's formula](https://dms.umontreal.ca/~mlalin/Boyd-Lawton-gen-fv.pdf#page=1)

These scalar endpoints coexist with at least $2h-2$ noncyclotomic unit-circle conjugates. On $X=e^{i\theta}$ the real function $X^{-2h}e^{-i\theta/2}F(X)$ equals $2[(1+2\cos(h\theta))\cos(\theta/2)+2\sin(2h\theta)\sin(\theta/2)]$. Its signs alternate at $k\pi/h$ for $0\le k<h$; each intervening zero has a distinct conjugate in the negative-angle interval. Also, every exterior root satisfies $|X-1||X|^{h-1}\le8$ by comparing the two highest terms with the remaining eight. Hence the largest root modulus tends to one.

## Factorial degrees with noncyclotomic unit-circle roots

Take $D=j!$, $L=\lceil\ln D\rceil$ and $a=DL$. Choose an odd $t<L$ coprime to five with $t\mid D/2$ and $t/L\to1$. Explicitly, take the least $k\ge0$ with $(L-1)/3^k\le j$, and take the largest positive odd $u\le(L-1)/3^k$ coprime to five. Then $t=3^ku$ works for large $j$. The rounding costs $O(3^k)=O(L/j)$. The factors of $u\le j$ occur in $j!$, and $v_3(j!)\ge k+v_3(u)$ for large $j$. Set

```math
 P(T)=(1+T^t)(1+T^{D-t})+5T^{D/2}(T+T^{-1}-2),\qquad R=(T-1)P.
```

This monic integer input has unit constant term and $`\|R\|_1\le48`$. For $|z|=1$ the function $z^{-D/2}P(z)$ is real. It is positive at $1$ and negative at $i$, because the first term has modulus at most four. It therefore has a unit-circle zero. Every such zero has $0\le2-z-z^{-1}\le4/5$. At a root of unity the same bound holds for all conjugates, so the algebraic integer $2-z-z^{-1}$ must be zero by its norm. This would give $z=1$, whereas $P(1)=4$. Thus every unit-circle zero of $P$ is noncyclotomic. Kronecker's theorem guarantees an exterior root. If $P(z)=P(\zeta z)=0$ with $\zeta^t=1$, then $z+z^{-1}=\zeta z+(\zeta z)^{-1}$ since $t\mid D/2$. Either $\zeta=1$ or $z^2=\zeta^{-1}$, the latter excluded by the torsion calculation. No root of $P$ has $`t`$th power one. This establishes the separation needed for (1), including the extra root of $R$.

Modulo five, $P$ reduces to $(1+T^t)(1+T^{D-t})$. Since $D/t$ is even, the first factor divides the second. Both factors are separable since $5\mid D$ and $5\nmid t$. After removing their $t$ common roots, the second factor leaves $D-2t$ simple roots. They come in full $t$-element packets because the polynomial is in $T^t$. The extra root $1$ of $R$ is disjoint from them. Thus this explicit family has

```math
    \frac{\ln\det H_a}{2a}\ \ge
           \ \frac{(D-2t)(t-1)\ln5}{2DL},\qquad
     \liminf_{j\to\infty} \frac{\ln\det H_a}{2a}\ge\frac{\ln5}{2}.                                 \tag{6}
```

For $D=24$, $a=96$ and $t=3$, exact polynomial division and an integer determinant give the stride minor $396668910980224609375$. Its valuation at five is $25$, compared with the lower bound $18$ from the simple packets.

The same family has $\liminf \ln M(P)\ge(\ln5-1)/2$. To apply (3), check squarefreeness at the double residue roots. Each is lifted by a root $w$ of $T^t+1$ in an unramified extension at five. Then $P(w)=5w^{D/2-1}(w-1)^2$ has valuation exactly one. Modulo five, $P(w+X)$ has $X^2$ as a factor coprime to the remaining factor. The Hensel lift of $X^2$ is a monic quadratic with constant valuation one, so it is Eisenstein and separable. Outside these packets all residue roots of $P$ are simple. Finally $P(1)=4$, so $R$ is squarefree. In (3) take $k=0$ and use $S\ge(D-2t)(t-1)\ln5/2$. Dividing by $tD$ gives the asserted lower limit.

The example belongs to the coefficient formulation, which allows reducible $P$. On every width $N$ the ordinary binary residues modulo this entire polynomial have count at least $\exp((I((\ln5-1)/2)-o(1))N)$, with $I((\ln5-1)/2)=0.2497914\ldots$ and the error uniform in $N$ as $j\to\infty$. A claim about a particular irreducible factor requires the pair criterion for that factor or an independent bound for its measure. For an arbitrary factorial input the existence of enough such pairs at a suitable prime and stride remains open.

## Irreducible examples with an all-width bound at every root

Fix a prime $\ell\ge5$. Let $k$ grow through multiples of the multiplicative order of $3$ modulo $\ell$, and put $t=3^k$, $b=2t^2$, $M=t^2$. Consider the monic reciprocal unit polynomial

```math
 P=(1+X^t)(1+X^{b-t})+\ell(X^t+X^{b-t}+X^M)
                 +6\ell X^M(X+X^{-1}-2).
```

These degrees vary independently of the factorial schedule. Modulo two, $P=X^{2M}+X^M+1=\Phi_{3^{2k+1}}(X)$ is irreducible. Indeed $v_3(4^{3^s}-1)=s+1$ by binomial expansion and induction, so the order of two modulo $3^{2k+1}$ is $2\cdot3^{2k}=b$. The primitive roots therefore form one Frobenius orbit. In particular $P$ is irreducible over $\mathbb Q$. At a unit-circle zero $z$ one has $0\le2-z-z^{-1}\le (4+3\ell)/(6\ell)<1$. If $z$ were torsion, the norm of $2-z-z^{-1}$ would force $z=1$, whereas $P(1)=4+3\ell\equiv4\pmod\ell$. Since only $X+X^{-1}$ can change under multiplication of a root by a $`t`$th root of unity, the rotation argument above gives distinct $`t`$th powers for all distinct roots of $R=(X-1)P$.

There are at least $2\lfloor(M-t)/(2\pi)\rfloor$ noncyclotomic unit-circle roots. The real function $e^{-iM\theta}P(e^{i\theta})$ equals

```math
 2\cos(M\theta)+2(1+\ell)\cos((M-t)\theta)
                              +\ell+12\ell(\cos\theta-1).
```

For $0\le\theta\le1/2$ the absolute value of the last two terms $\ell+12\ell(\cos\theta-1)$ is at most $\ell$. At the successive mesh points $n\pi/(M-t)$ in this interval the signs therefore alternate. Each intervening root also has its distinct conjugate in the negative-angle interval. The resulting lower bound is asymptotic to $b/(2\pi)$. Meanwhile every exterior root satisfies $|z|\le(3+27\ell)^{1/t}$, by comparing the leading term with the sum of the other terms, whose degrees are at most $b-t$.

Modulo $\ell$ the factors $1+X^t$ and $1+X^{b-t}$ are separable since $t\equiv1\pmod\ell$ and $b-t=t(2t-1)$. The former divides the latter since $2t-1$ is odd. Their $b-2t$ simple roots form full $t$-element packets. These packets stay disjoint from $1$. Equation (3) at $k=0$ now gives

```math
 h=\ln M(P)\ \ge\ h_t:=
     \frac{(b-2t)(t-1)\ln\ell-(b+1)\ln(b+1)}{2tb}
                         =\tfrac12\ln\ell-o(1).
```

For every root $\alpha$ and every width $N$ this proves $\ln Y_N(\alpha)\ge N I(\max(0,h_t))$. It also counts ordinary sums at every prime-field root $x$ of $P$ for which the signed equality partition is preserved. For instance $p>N^b M(P)^{N-1}$ suffices by the norm bound for a nonzero signed difference. At $\ell=5$ the limiting lower bound is $I((\ln5)/2)=0.4865078666\ldots$ nats per site. Already $t=81$, $b=13122$ gives $h_t>0.72643$ and an exponent greater than $0.45972$ at every width. Taking successively larger fixed $\ell$ makes the limiting lower bound tend to $\ln2$, while all exterior root moduli tend to one for each fixed $\ell$.
