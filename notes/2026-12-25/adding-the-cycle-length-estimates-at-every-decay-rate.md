# Adding the cycle length estimates at every decay rate

## How many traces suffice

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit of degree $d$. Assume no quotient of distinct conjugates is a root of unity. Write

~~~math
 H=\ln M(P)\to0,\qquad L=\ln(1/H),\qquad B=\ln\ln d,\qquad
 W=\max\{B/L^{1/6},B^{6/7}\}.
~~~

For its conjugates $z$ put $x_z=z/\max(1,|z|)^2$ and

~~~math
 s_k=\sum_z x_z^k,\qquad r_k=\sum_{|z|>1}(z^k-\bar z^{-k}),\qquad
 \|v\|_N^2=\sum_{k\le N}|v_k|^2/k,\qquad S=\|s\|_N^2 .
~~~

Let $\Lambda_N$ consist of all sequences $u_k=\sum_{m\mid k}m\lambda_m$ for $1\le k\le N$ with arbitrary integers $\lambda_m$.

**Theorem.** Uniformly for $d\exp(CW)\le N\le d^2$ with $C$ sufficiently large and absolute,

~~~math
 \boxed{\displaystyle
  \min_{u\in\Lambda_N}\|r-u\|_N^2
   =\min_{u\in\Lambda_N}\|s-u\|_N^2
   =\left(1+O\left(\frac W{\ln(N/d)}+e^{-c\min(L,B^{6/7})}\right)\right)S
   \gg d H^{-1/3}L .}                                                  \tag{1}
~~~

Here $c>0$ is absolute. In particular a fixed fraction of $S$ survives at $N=\lceil d\exp(CW)\rceil$, and a fraction tending to one survives at $N=\lceil d\exp(\sqrt{BW})\rceil$. Both lengths are $d(\ln d)^{o(1)}$ since $W=o(B)$. The [earlier unrestricted estimate](the-distance-of-the-expanding-powers-from-all-integer-cycle-counts.md#the-bound-with-no-restriction-on-the-correction) used $d^{1+C/L}$ for a fixed fraction. When $L\gg B$ we [save a fixed power of the logarithm below the degree](#saving-a-power-of-the-logarithm-below-the-degree) and [force a large conjugate](#a-necessary-large-conjugate).

The key is to pay for all ranges of cycle lengths with one squared norm. An input at $k$ only affects cycles of length at least $k$. In the other direction, its effect on much longer cycles decays on a logarithmic scale. The two facts together let us add the estimates even if $H$ tends to zero arbitrarily slowly.

## One sum over primitive roots

Take a large integer $N$, $b=\ln\ln N$, $u\in\Lambda_N$ and $`E=\|u\|_N^2\le N(\ln N)^2`$. Put $v_j=\ln(N/j)$ for $1\le j\le N$. For $0<\eta\le1$ there exist real $a_q$, $1\le q\le N$, satisfying

~~~math
 \begin{aligned}
     u_k&=\sum_{q\le N}a_q c_q(k) \qquad(k\le Ne^{-\eta b}),
     \\ M+V^2&\le \exp(C_1\eta^{-6}) E,\qquad
     M=\sum_q\phi(q)|a_q|,\qquad
     V^2=\sum_q\phi(q)(b+v_q)a_q^2 .
 \end{aligned} \tag{2}
~~~

Here $c_q(k)$ is the sum of the $`k`$th powers of the primitive roots of unity of order $q$ and $\phi$ is Euler's totient. The weight in $V^2$ will control the positive and negative parts separately.

Use the [smooth interval construction](a-local-estimate-for-the-orders-in-an-integer-cycle-count.md#two-bounds-on-one-range-of-cycle-lengths) to take $\psi$ equal to one on a neighborhood of $[0,1]$, zero on $[2,\infty)$ and compactly supported. Put $U_i=2^i b$ for $i\ge0$. For $t\ge0$ set

~~~math
 f_0(t)=\psi(t)-\psi(2t/\eta),\qquad
 f_i(t)=\psi(t)-\psi(2t)\quad(i\ge1)
~~~

and extend by zero to negative $t$. These are smooth, with transforms bounded by $C\exp(-c(\eta|t|)^{2/3})$. Indeed take $\psi$ from an interval smoothed by convolution as there. On the positive half-line its derivative is a single translated smoothing density with a minus sign. The derivative of $f_i$ is a difference of two such densities at the indicated scales, giving the claimed estimate by integration by parts for $|t|\ge1$. Define

~~~math
 a_{i,q}=\sum_{q\mid m,\ m\le N}\lambda_m f_i(v_m/U_i),\qquad
 A_i=\sum_q\phi(q)|a_{i,q}|^2,\qquad a_q=\sum_{i\ge0}a_{i,q}.
~~~

Only finitely many terms occur. The cutoffs sum to $1-\psi(2v_m/(\eta b))$, equal to one for $v_m\ge\eta b$. The identity $\sum_{q\mid m}c_q(k)=m\mathbf1_{m\mid k}$ proves the first line of (2).

## Decay from the input to the selected rows

Fix $i$, put $U=U_i$ and let $\alpha=1/2$ for $i>0$, $\alpha=\eta/2$ for $i=0$. We will show

~~~math
       U A_i\ll \exp(C_2\eta^{-6})
            \sum_{v_k\ge\alpha U}e^{-v_k/(2U)}|u_k|^2/k .              \tag{3}
~~~

The [sparse support estimate (4)](a-local-estimate-for-the-orders-in-an-integer-cycle-count.md#the-inverse-on-the-selected-rows) applies with absolute constants since $U\ge b$ and $E/N\le e^{2b}$. There are at most $e^{O(U)}$ active lengths $m\ge Ne^{-3U}$. Thus the [estimate on divisors (3)](a-local-estimate-for-the-orders-in-an-integer-cycle-count.md#how-far-the-primitive-orders-can-fall) gives

~~~math
                  \sum_q \phi(q)e^{v_q/U}|a_{i,q}|^2\ll A_i.          \tag{4}
~~~

For a sufficiently large fixed $D$ the nonzero rows with $v_q\le DU$ therefore carry at least half of $A_i$. There are at most $e^{O(U)}$ such rows, since $m/q\le e^{DU}$.

Use the [inverse matrix and Fourier inversion in (5)](a-local-estimate-for-the-orders-in-an-integer-cycle-count.md#the-inverse-on-the-selected-rows), with $s=(1-it)/U$ and

~~~math
 B(s)_{qk}=\sqrt{\phi(q)/k}
      \sum_{r\ge1,\ q\mid kr}\frac{\mu(r)}r(kr)^{-s}.
~~~

The vector with entries $\sqrt{\phi(q)}a_{i,q}$ is the superposition of $N^s B(s)$ applied to $u_k/\sqrt k$ using the Fourier transform of $e^{-y} f_i(y)$. We can first set the inputs $v_k<\alpha U$ to zero. Indeed in Möbius inversion $k\mid m$, so $v_k\ge v_m$ whenever the cutoff is nonzero.

On the selected rows we claim that inserting the factor $(q/k)^{1/(4U)}$ in the matrix leaves the same operator bound

~~~math
 \left\|\left((q/k)^{1/(4U)}N^s B(s)_{qk}\right)_{q,k}\right\|_{\rm op}
          \ll U^{-1/2} T^2 \exp(O(T^{0.53})),\qquad T=1+|t| .         \tag{5}
~~~

Here the columns run through all $k\le N$. To verify this, normalize as in the inverse estimate by passing to $`\zeta(1+s)\mathop{\mathrm{diag}}(q^s) B(s)`$ with the same inserted factor. At a prime $p$ set

~~~math
 v=p^{-1/2},\quad x=p^{-s},\quad w=p^{1/(4U)},\quad y=x/w,
 \qquad h_0=1,\quad h_a=\sqrt{1-v^2}\quad(a>0).
~~~

In row $a$ and column $j$ of the local matrix the entries become

~~~math
 h_a(vy)^{j-a}\quad(j\ge a),\qquad
 -h_a v w/(1-v^2 x)\quad(j=a-1),
~~~

and are zero otherwise. Extend the columns to all valuations at the primes through $N$ before taking the row Gram matrix, which gives an upper bound in quadratic form order. Its local entry between $a<l$, up to conjugation, is

~~~math
      \frac{h_a h_l(vy)^{l-a-1}v(y-w)}
           {(1-v^2|y|^2)(1-v^2\bar x)}
~~~

by $y\bar x=w|y|^2$. The diagonal is

~~~math
  h_a^2\left(\frac1{1-v^2|y|^2}
        +\mathbf1_{a>0}\frac{v^2w^2}{|1-v^2x|^2}\right)
    \le (1+v^2|y|^2+C_3v^4)
       (1+C_3\mathbf1_{a>0}v^2(w^2-1)).
~~~

Divide rows and columns of the Gram matrix by the square roots of these upper bounds. The first factors have product $O(U)$ by $\zeta(1+5/(2U))$. The second factors have bounded product **on each row**. Indeed through $P_0=\exp(D_0 U)$ for fixed $D_0$ we have $\sum_{p\le P_0}(w^2-1)/p\ll_{D_0}1$ by $\sum_{p\le X}(\ln p)/p\ll\ln X$. Above $P_0$ only prime divisors of $q$ contribute and there are at most $(\ln N)/\ln 2\ll e^U$ of them, each contributing $O(p^{-1+1/(2U)})$ to the logarithm.

For $p\le P_0$, $|y-w|\ll_{D_0}\min(1,T\ln p/U)$, so the [sparse matrix comparison (2)](a-local-estimate-for-the-orders-in-an-integer-cycle-count.md#a-comparison-on-a-sparse-set-of-integers) applies to the normalized Gram matrices with identity as comparison. For larger primes each off-diagonal entry is $O(p^{-1/2+1/(4U)})$, with all normalized entries bounded by one. Discarding pairs differing at any such prime costs $o(1)$ in operator norm on the selected rows by taking $D_0$ sufficiently large. Apply the comparison on each remaining block. Restoring the row factors costs $O(\sqrt U)$ in the norm of the original operator. Now $|(N/q)^s|\le e^D$ and $|1/\zeta(1+s)|\ll T^2/U$ as in the inverse estimate. This proves (5).

Apply (5) to $e^{-v_k/(4U)}u_k/\sqrt k$ on the indicated input range, then multiply the output by $e^{v_q/(4U)}\le e^{D/4}$ to undo the inserted factor. Integrate against the tilted Fourier transform as in the [proof of the local bound (5)](a-local-estimate-for-the-orders-in-an-integer-cycle-count.md#the-inverse-on-the-selected-rows). The cost is at most $\exp(O(\eta^{-6}))$, since for $T\ge C_4\eta^{-6}$ the decay $\exp(-c(\eta |t|)^{2/3})$ absorbs $\exp(O(T^{0.53}))$ with half the decay left. This proves (3).

## Adding the bounds

For each $v\ge0$,

~~~math
 \sum_{i\ge1,\ U_i\le2v}e^{-v/(2U_i)}\ll1 .
~~~

So (3), counting the initial term just once, gives $\sum_i U_i A_i\ll e^{C_2\eta^{-6}} E$. For a fixed $q$ let $I_q$ consist of $0$ and the positive indices with $U_i\le2v_q$. All other coefficients vanish. Likewise

~~~math
        (b+v_q)\sum_{i\in I_q}\frac{e^{-v_q/U_i}}{U_i}\ll1 .
~~~

In fact the term $i=0$ is bounded by $(1+v_q/b)e^{-v_q/b}$, and in the remaining terms $v_q\ge b$ and $v_q/U_i$ doubles successively starting at a value at least $1/2$. Cauchy–Schwarz and (4) give

~~~math
     V^2\ll\sum_i U_i\sum_q\phi(q)e^{v_q/U_i}|a_{i,q}|^2
                    \ll\sum_i U_i A_i\ll e^{C_2\eta^{-6}} E.          \tag{6}
~~~

For the mass, use the [iteration on divisors of active lengths](a-local-estimate-for-the-orders-in-an-integer-cycle-count.md#using-the-integers-without-a-loss-from-the-totient) with $\chi=1$. Here $j/\phi(j)\ll b$ for all $j\le N$. To include the first interval, start with $I_0'=[\alpha,2]$ and enlarge at step $j\ge0$ by $\delta_j=\eta/(10(j+1)^2)$ at both ends. The intervals stay in $[\eta/4,3]$. The proof of (3) works verbatim for the interval cutoff equal to one on $I_j'$ and supported in $I_{j+1}'$, using $\delta_j$ in the transform bound and the left endpoint of $I_{j+1}'$ in the input restriction. Dropping the latter restriction and the decay gives a squared bound $e^{O(\delta_j^{-6})} E/U$.

Explicitly, let $Z_j$ denote the sum of $\phi(q)$ over divisors of active lengths in $I_j'$ in the variable $v_m/U$. For any such divisor $q$, at an active multiple $m$ the cutoff gives the nonzero integer $\lambda_m$. Inverting over multiples, one has $1\le\sum_{q\mid l}|b_l|$ with $b_l$ the primitive coefficients for this cutoff. Summing with weights $\phi(q)$ gives

~~~math
        Z_j\le\sum_l l|b_l|
            \ll b\sqrt{Z_{j+1}}\ e^{O(\delta_j^{-6})}\sqrt{E/U}.
~~~

Since $Z_j\le N^2$ and $\sum 2^{-j}\delta_j^{-6}\ll\eta^{-6}$, we get $Z_0\ll e^{O(\eta^{-6})}b^2 E/U$. The mass at scale $U$ is at most $\sqrt{Z_0 A_i}\ll e^{O(\eta^{-6})}b E/U$. Sum the geometric series over $i$ to finish (2).

## Applying the estimate once

In this section allow either one polynomial as in (1) or two distinct such polynomials $P_1,P_2$. In both cases set $d$ equal to the largest degree and $H$ equal to the largest log measure, and define $L,B,W$ as above. Use subscripts on $s,r,S$ for individual polynomials and write $`S_*=\sum_j S_j`$. We have

~~~math
              d H^{-1/3} L\ll S_*\ll d\ln N .                         \tag{7}
~~~

For the lower bound use the [short angular bound (3)](../2026-12-22/which-multiples-must-carry-the-angular-energy.md#partial-sums-and-abel-weights) at the largest degree. For the upper bound use the [damped discriminant (2)](../2026-12-21/an-abel-sum-and-a-cutoff-below-the-degree.md#an-almost-constant-sum-of-positive-densities) at damping $1/N$ on each polynomial.

Put $b=\ln\ln N=B+O(1)$ and

~~~math
 X=\min(L,B^{6/7}),\quad \eta=A X^{-1/6},\quad
 T=\lfloor Ne^{-\eta b}\rfloor,\quad h=H+d/T .
~~~

Take $A$ sufficiently large and absolute, and then the constant in $N\ge d\exp(CW)$ sufficiently large compared with $A$. We have $\eta\le1$ eventually, $\eta b\asymp A W$ and $h\ll e^{-X}$ since $W\ge X$. For $u\in\Lambda_N$ with $`E\le 8S_*`$ we may use (2). Choose $A$ so that $M+V^2\le e^{X/100} E$.

Use the [positive averaging kernel (5)](the-distance-from-integer-cycle-counts-below-the-degree.md#a-positive-averaging-kernel-of-finite-support) at width $T$, with Fourier coefficients $F_k$. For each polynomial let $\nu$ have Fourier coefficients $F_k s_{j,k}$ at positive indices as in the [power averaging argument (10)](the-distance-from-integer-cycle-counts-below-the-degree.md#averaging-the-powers-before-summing-the-parts). The estimates there hold with $`S_*`$ in place of the individual energy, $d$ as a degree upper bound, and $h$ as above. In particular, for the logarithmic pairing $\mathcal B$, primitive counting measures $C_q$ and power pushforwards $\nu_i$,

~~~math
 \mathcal B(\nu_i,\nu_l)\le\mathbf1_{i=l}S_*+O((i+l)dh),\qquad
 \mathcal B(\nu,C_q)\le O(\phi(q)h).
~~~

Split the coefficients from (2) by sign. For either nonnegative part $a^{(0)}_q$ and prime $p$, extend the coefficients by zero and put

~~~math
          C_0=\sum_q a^{(0)}_q C_q,\qquad D_p=\sum_q a^{(0)}_{pq} C_q.
~~~

Write $C_0(k),D_p(k)$ for the power sums. For $p\le e^b$ the [cyclotomic discriminant calculation (9)](the-distance-from-integer-cycle-counts-below-the-degree.md#the-cost-of-each-remaining-part) at width $K=\lceil N e^{4b}\rceil$ gives

~~~math
 \|C_0(\cdot)\|_N^2+p\|D_p(\cdot)\|_N^2
        \ll V^2+M^2/K\ll e^{X/100} E .
~~~

Indeed the diagonal weights are $O(b+\ln(N/q))$, the distinct orders have nonpositive log kernel sum, and for $D_p$ one uses $\ln p\le b$ and $\phi(pq)\ge(p-1)\phi(q)$. The last inequality uses (7).

Average over the $m\gg R/\ln R$ primes in $[R,4R]$ with $R=e^{X/4}$. For each part the [pullback inequality](the-distance-of-the-expanding-powers-from-all-integer-cycle-counts.md#pairing-the-compressed-cycles-with-the-folded-roots) gives

~~~math
 -O(M h)\le -\mathcal B(\nu,C_0)
      \le -\mathcal B(\nu_p,C_0)-\mathcal B(\nu_p,D_p)+O(R M h).
~~~

Use Cauchy–Schwarz with the average of $\nu_p$ for $C_0$ and with individual $\nu_p$ for $D_p$. Adding the bounds for the two signs and using the exact agreement through $T$ gives

~~~math
  |\langle F s_j,u\rangle_N|
    \ll R M h+ e^{X/200}\sqrt{E(S_*/m+Rdh)}
         +e^{X/200}\sqrt{E(S_*+Rdh)/R}
    \ll e^{-X/16} S_* .                                              \tag{8}
~~~

Here we used $`S_*\gg d`$ and $`E\le8S_*`$. There is only one prime average for all the lengths.

Finally $1-F_k\ll\min(1,k/T)$. The [translated Fejér estimate (10)](the-distance-of-the-expanding-powers-from-all-integer-cycle-counts.md#returning-from-the-damped-sum), using $d$ as a degree upper bound, yields

~~~math
  \|(1-F)s_j\|_N^2\ll S_*\frac{1+\ln(N/T)}{\ln(T/d)}
                      \ll S_*\frac W{\ln(N/d)} .                    \tag{9}
~~~

Indeed from $\sqrt{Td}$ to $N$ each doubled interval costs $`O(S_*/\ln(T/d))`$ before weighting. The weights sum geometrically below $T$ and the smaller indices together cost $`O((d/T)S_*)`$. Combining (8) and (9) gives

~~~math
   |\langle s_j,u\rangle_N|
       \ll e^{-X/16} S_*+\sqrt{E S_* W/\ln(N/d)} .                    \tag{10}
~~~

For one polynomial apply Young's inequality in $`\|s-u\|_N^2=S+E-2\langle s,u\rangle_N`$. A minimizer has $E\le4S$ since zero is an option. The ordinary traces $s+r$ belong to $\Lambda_N$ by [integral series factorization](the-distance-of-the-expanding-powers-from-all-integer-cycle-counts.md#the-bound-with-no-restriction-on-the-correction), proving (1).

## Two different polynomials

For the two-polynomial case one obtains

~~~math
  \boxed{\displaystyle
     \min_{u\in\Lambda_N}\|r_1-r_2-u\|_N^2\gg S_1+S_2
                            \gg d H^{-1/3}L .}                        \tag{11}
~~~

Indeed the nonzero integral resultant of the two polynomials and the kernel at $T$ give $\langle F s_1,s_2\rangle_N\le O(dh)$. Each pair of roots costs at most the sum of their positive log moduli minus the log distance of the original pair, plus $O(1/T)$, by folding and the kernel bound. Thus (9) gives

~~~math
  \|s_1-s_2\|_N^2\ge
   (1-O(e^{-X}+\sqrt{W/\ln(N/d)})) S_* .
~~~

The minimum in (11) equals that for $s_1-s_2$, and a minimizer has $`E\le4\|s_1-s_2\|_N^2\le8 S_*`$. Use (10) twice and take $C$ sufficiently large. No lower bound on the smaller of the two degrees is needed.

In particular, let $\beta,\gamma$ be distinct Salem numbers, $H=\max(\ln\beta,\ln\gamma)\to0$, and $d$ the larger degree. The quotient condition holds because a root of unity quotient could be sent by a Galois automorphism to a quotient with the unique root of largest modulus in the numerator. The minimal polynomials are distinct. For $N=\lceil d\exp(CW)\rceil$,

~~~math
    \boxed{\displaystyle
    |\beta-\gamma|\gg
     \sqrt{\frac{d\,H^{2/3} L}{N}}\,e^{-NH}.}                         \tag{12}
~~~

In fact use $u=0$ in (11) and differentiate $e^{kt}-e^{-kt}$ on $[0,H]$. The upper bound on the squared difference is $4|\ln\beta-\ln\gamma|^2\sum_{k\le N} k e^{2kH}\ll|\beta-\gamma|^2 N e^{2NH}/H$. In particular if $L/B^{6/7}\to\infty$, then $NH=o(d)$ and the separation is at least $\exp(-o(d))$, using $L=O(B)$ from (7).

## Saving a power of the logarithm below the degree

Fix $0<c_0\le1$ and assume $H\le J^{-c_0}$ with $J=\ln d$. Use either one or two polynomials as above. There is $\delta=\delta(c_0)>0$ such that at

~~~math
               N=\lceil d J^{-\delta}\rceil
~~~

one still has

~~~math
 \boxed{\displaystyle
       \min_{u\in\Lambda_N}\|r-u\|_N^2\gg_{c_0} S_*
                        \gg_{c_0} dH^{-1/3}L ,}                      \tag{13}
~~~

where $r$ denotes the single sequence or the difference $r_1-r_2$, respectively. The same substitution for $N$ therefore works in (12), with a constant depending on $c_0$. This improves the earlier cutoff $C_{c_0}d/B$. The key is that after adding the estimates in (6), we can afford to use the kernel **past** the end of the prescribed traces. We pay for this extension by Cauchy–Schwarz.

Take $0<\delta<c_0/100$, to be decreased later. Put $b=\ln\ln N$, $\eta=c_0/100$, $T=\lceil d J^\delta\rceil$, $K=\lceil d J^4\rceil$. Constants in this section can depend on $c_0$ and are independent of $\delta$, with $d$ sufficiently large depending on both. The lower bound in (7) still holds, since $\ln(NH^{-1/3}/d)\gg L$ in the short angular estimate at the largest degree. The upper bound follows by using damping $1/d$.

We record for each $j$ the bounds

~~~math
 \begin{aligned}
  \sum_{N\lt k\le T}|s_{j,k}|^2/k&\ll(\delta+1/B)S_*,
       &\|s_j\|_K^2&\ll S_*,
  \\ \sum_{k\le N,\ m\mid k}|s_{j,k}|^2/k&\ll S_*/m+dH . &&
 \end{aligned}                                                       \tag{14}
~~~

These are the [shell and rotation estimates (4)](the-distance-from-integer-cycle-counts-below-the-degree.md#two-estimates-on-the-uncorrected-powers). Indeed average the translated Fejér bounds over integer widths from $d J^{-c_0/6}$ to $d J^{-c_0/12}$. Both are below $N$, and $`d J^{c_0/6}\ll S_*`$. Each doubled interval above $N$ costs $`O(S_*/B)`$, and there are $O(1+\delta B)$ through $T$, $O(B)$ through $K$. The rotation estimate at $K$ gives the last line since $d/K\ll H$ by (7).

Take $`E\le8S_*`$, so $E\le N(\ln N)^2$. Let $C(k)=\sum_q a_q c_q(k)$ be given by the construction of (2) with this fixed $\eta$. The same discriminant estimate at $K$ gives $`\|C\|_T^2\ll E`$, and the separate sign parts and $D_p$ satisfy the same bounds as before with constants depending only on $c_0$. We have $H+d/T\ll J^{-\delta}$. Consequently the prime averaging in (8) with $R=J^{\delta/4}$ gives

~~~math
              |\langle F s_j,C\rangle_T|=o(S_*).
~~~

This uses just the resultant bounds at $T$ with $`\|s_j\|_T^2\ll S_*`$ from (14). No identity with $u$ past $N$ is asserted. On $N<k\le T$ the pairing costs $`O(\sqrt{\delta+1/B}\, S_*)`$ by (14). Through $N$ replacing $F$ by one costs $`O((N/T)S_*)`$. Hence

~~~math
              |\langle s_j,C\rangle_N|
                         \ll(\sqrt\delta+o(1))S_* .                  \tag{15}
~~~

It remains to check the discrepancy $u-C$ through $N$. By the telescoping formula in (2), this consists of the cycles of lengths $m\ge Ne^{-\eta b}$ with coefficients $\lambda_m\psi(2v_m/(\eta b))$. If there are $a>0$ active lengths here, the [sparse inversion bound (4)](a-local-estimate-for-the-orders-in-an-integer-cycle-count.md#the-inverse-on-the-selected-rows) gives first $\ln a=O(B)$ and then

~~~math
      a Ne^{-\eta b}\le\sum_{m\ge Ne^{-\eta b}}m|\lambda_m|^2
                                          \le e^{o(B)} E .
~~~

The [common multiple estimate for the remainder](the-distance-from-integer-cycle-counts-below-the-degree.md#removing-the-last-cycle-lengths) gives $`\|u-C\|_N^2\le e^{o(B)}E`$. Indeed the Gram entries for the map from $\sqrt m\lambda_m$ are bounded in modulus by $(1+\eta b)\gcd(m,l)/\sqrt{ml}$, and the norm of the latter gcd matrix on $a$ indices is $O((1+B)\exp(O((\ln(2a))^{2/3})))$. By (14) the energy of $s_j$ on the support of $u-C$ is at most

~~~math
     O\left(a(S_*e^{\eta b}/N+dH)\right)
       \ll S_* \left(\frac{S_*}{N^2}e^{2\eta b+o(B)}
                    +J^{\delta+\eta-c_0+o(1)}\right) .
~~~

The first term in parentheses is $d^{-1+o(1)}$. Thus Cauchy–Schwarz changes (15) by $`o(S_*)`$ on replacing $C$ with $u$. For distinct polynomials the same use of (14) and $N/T=o(1)$ gives $`\langle s_1,s_2\rangle_N\le O(\delta+o(1))S_*`$ from the resultant estimate at $T$. Choosing $\delta$ sufficiently small proves (13).

## A necessary large conjugate

For one polynomial with $H\le J^{-c_0}$, (13) implies

~~~math
   \boxed{\displaystyle
        d\max_z \ln|z|\gg_{c_0} (\ln d)^{\delta(c_0)}\ln B .}              \tag{16}
~~~

To see this put $\theta_z=\max(0,\ln|z|)$, $\theta=\max_z\theta_z$. Let $\mu_z$ be the Poisson probability with moments $x_z^k$ on the circle, using a point mass when $|x_z|=1$. Write $\mu=\sum_z\mu_z$ and for $l\ge1$ put $\mu_l=\sum_z\theta_z^l\mu_z$. Then $0\le\mu_l\le\theta^l\mu$. Integrate the nonnegative Fejér kernel of width $2N$ on differences against the two copies of each measure. Its coefficients are at least $1/2$ through $N$, giving

~~~math
  \sum_{k\le N}|\widehat{\mu_l}(k)|^2
      \ll \theta^{2l}\left(d^2+\sum_{k\le2N}|s_k|^2\right)
      \ll_{c_0} \theta^{2l}NS/B
~~~

by the shell argument for (14). Indeed on doubled intervals down to $d J^{-c_0/12}$ the weighted sum costs $O_{c_0}(S/B)$ per interval. After removing the weights the costs sum geometrically. The smaller indices together cost at most $2d J^{-c_0/12} S=o(NS/B)$, and $d^2=o(NS/B)$ by (13). Here the hat denotes the $`k`$th moment. Since $r_k=\sum_{l\ge1}(2k)^l\widehat{\mu_l}(k)/l!$, the triangle inequality and $k^{2l-1}\le N^{2l-1}$ give

~~~math
             \|r\|_N\ll_{c_0}(e^{2N\theta}-1)\sqrt{S/B}.
~~~

Taking $u=0$ in (13) forces $N\theta\ge(\ln B)/4-O_{c_0}(1)$, proving (16).

In fact the roots with $\theta_z\le(\ln B)/(8N)$ together contribute $o(\sqrt S)$ to the norm of $r$. Restrict the measures above to those roots, keeping the same dominating $\mu$. Each remaining root contributes at most $O(e^{N\theta_z}\sqrt{\ln(2N)})$ by bounding each moment individually. Thus, if $d\theta=o(J^{1+\delta})$, there must be at least $d^{1/2-o(1)}$ roots with $\theta_z>(\ln B)/(8N)$, since $N\theta=o(\ln d)$ and $\sqrt S\gg\sqrt d$.

The conclusion about the largest conjugate extends to **all** nontorsion algebraic units with a change of exponent. Write $D$ for the original degree, $H\le(\ln D)^{-c_0}$ and $\theta_0$ for the original largest log modulus. Group conjugates whose quotients are roots of unity. By transitivity each class has the same size $e$. The products in the classes form a single orbit of degree $d=D/e$ since each is a root of unity times the $`e`$th power of any one member. Distinct products have no torsion quotient. Their log measure is $H$, their largest log modulus is $\theta=e\theta_0$, and $d\theta=D\theta_0$. As $H\to0$ these degrees $d$ tend to infinity by finiteness at bounded degree and measure. Apply (16), since $H\le(\ln d)^{-c_0}$, and use $\ln d\gg H^{-1/3}L$ by (7). In particular

~~~math
       \boxed{\displaystyle
          D\theta_0\gg_{c_0} H^{-\delta(c_0)/3}
                          \ge (\ln D)^{c_0\delta(c_0)/3}.}             \tag{17}
~~~

Thus a sequence with $D\theta_0=(\ln D)^{o(1)}$ cannot have $H\le(\ln D)^{-c_0}$ infinitely often for any fixed $c_0>0$.

## Ordinary sums

For an odd prime $p$, $n=\lceil\log_2 p\rceil$ and $x\in\mathbb F_p^\times$ of order at least $n$, put $`g=n^{-1}\ln|\sum_{i=0}^{n-1}\{0,x^i\}|`$. If $g\to0$, the [lift and class product](../2026-12-21/a-simultaneous-inequality-for-all-rational-power-ratios-and-rotations.md#transfer-to-the-original-prime-and-to-fixed-powers) give a polynomial as in (1) with $d\le n/40$ and $0<H\le g$. The degrees tend to infinity by finiteness at bounded degree and measure. With

~~~math
      W_g=\max\{B/(\ln(1/g))^{1/6},B^{6/7}\},\qquad
      N_g=\lceil d\exp(CW_g)\rceil ,
~~~

we have $W_g\ge W$, so

~~~math
       \frac1d\min_{u\in\Lambda_{N_g}}\|r-u\|_{N_g}^2
                       \gg g^{-1/3}\ln(1/g).
~~~

Thus the required divergence per degree already occurs through $d(\ln d)^{o(1)}$ positions for every rate of decay. If $g\le(\ln n)^{-c_0}$ with fixed $0<c_0\le1$, then $H\le(\ln d)^{-c_0}$ as well. In this case (13) gives the same lower bound at $\lceil d/(\ln d)^{\delta(c_0)}\rceil$, and (17) applies to the [original unit](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) of degree $D$ reducing to $x$ before taking class products. In particular $D\theta_0\gg_{c_0} g^{-\delta(c_0)/3}$ for that unit. This still permits a single expanding real conjugate carrying all of $H$. A positive absolute lower bound on $g$ remains open.
