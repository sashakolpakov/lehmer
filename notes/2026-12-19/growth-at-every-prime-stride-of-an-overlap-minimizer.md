# Growth at every prime stride of an overlap minimizer

The [fixed power result](degree-preservation-at-overlap-minima-by-mixing-the-power-classes.md#statement-at-one-prime) leaves open losses of degree at a growing exponent. At a prime stride the only possible losses through a range extending past the reciprocal rate are now **two and three**. The [concluding argument](#a-growing-interval-with-no-loss-at-any-integer-power) excludes every degree loss at all integer powers through a constant times $\ln(1/u)/\ln\ln(1/u)$. The multiplier stays the same throughout, and the selection uses no power tests.

## A simultaneous estimate at one multiplier

Use the [same hypotheses (1)](degree-preservation-at-overlap-minima-by-mixing-the-power-classes.md#statement-at-one-prime). Thus $n=2^k$, $p$ is an $n$-bit prime, $y$ has order at least $n$, $S=S_n(y)$ is the log binary count on the first $n$ powers, and $M=M_n(y)$ is the log maximum number of decompositions of a total $a+y^n b$ into two block values. Write $R(n)$ for the unrestricted minimum rate at this bit length. Assume

~~~math
             u=S/n\to0,\qquad M\ll nR(n)/k,
~~~

and that no eligible multiplier at the same prime improves both $S$ and $M$ strictly. Put $\beta$ equal to the [transport lift](transporting-small-overlaps-to-shorter-and-longer-binary-words.md#the-loss-and-the-maximum-overlap), $P$ its minimal polynomial, $d=\deg P$, $H=\ln M(P)$ its log Mahler measure and $X=S-nH$. We have $X\sim M$, $H\sim u$ and

~~~math
                 X/d\gg u^{-1/3}\ln(1/u)\longrightarrow\infty .
~~~

**Theorem.** With an absolute $c>0$, eventually for every prime $q$ simultaneously,

~~~math
 \boxed{\displaystyle
    r_q=[\mathbb Q(\beta):\mathbb Q(\beta^q)]\ge4
            \quad\Longrightarrow\quad
               \frac q{r_q}> c\frac X{dH}.}                          \tag{1}
~~~

In particular $r_q\le3$ through $c' u^{-4/3}\ln(1/u)$ with a sufficiently small absolute $c'$. The native readings at all prime strides satisfy

~~~math
        S_w(\beta^q)\ge w\min\{qH/3,(\ln2)/68\}
                        \qquad(w\ge1).
~~~

In the original prime field, uniformly for primes $q\le 1/(2u)$ and $1\le w\le n$,

~~~math
 \boxed{\displaystyle
            S_w(y^q)\ge w\min\{(1-o(1))qu/3,(\ln2)/68\}.}            \tag{2}
~~~

Thus every prime stride in $[1/(24u),1/(2u)]$ gives an absolute exponential bound even at the original multiplier. This still permits the unpowered rate to tend to zero.

Here and throughout we use $E_A(w),V_w(A),U_w(A)$ as in the [volume comparison](degree-preservation-at-overlap-minima-by-mixing-the-power-classes.md#the-scale-for-comparing-different-mixtures), respectively the excess of the log volume of $w$ coefficient shifts over $w h_A$ with $h_A=\ln M(A)$, the log volume of the remainder cube and the positive radial sum.

## The budget of the original unit

We need the leading coefficient

~~~math
                     X=E_P(n)+U_n(P)+o(X).                           \tag{3}
~~~

Indeed $E_P(n)\ll X$ by the fixed power argument, and the full gcd at width $n$ is $P$ times a cyclotomic product. Apply the [cubic tower proof (8)–(9)](degree-preservation-at-overlap-minima-by-mixing-the-power-classes.md#removing-cyclotomic-factors-with-powers-of-a-single-prime) directly to $P$ at scale $X$. Its inputs are $d=o(X)$, a bound $O(X)$ on the excesses of $P$, the full gcd and its cyclotomic part, full gcd degree $o(X)$ and a uniform bound on the degrees lost at powers of three. The excess and degree bounds follow from the [full gcd estimates (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) and [cyclotomic removal (1)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md). The degree losses are at most two, since a full cubic substitution is impossible. Thus the cyclotomic excess is $o(X)$ as in that proof, and the projected volume calculation there gives (3).

Any competing nontorsion unit $\eta\in\mathbb Q(\beta)$ with minimal polynomial $B$, $h_B\le H$ and $E_B(n)=O(X)$ satisfies

~~~math
 \begin{aligned}
    S_n(\eta)-nh_B&\le E_B(n)+U_n(B)+o(X),
    \\ M_n(\eta)&\le S_n(\eta)-nh_B+o(X).
 \end{aligned}                                                       \tag{4}
~~~

The first estimate follows from the volume formula since $\deg B\le d=o(X)$. For the second, the excess above the linear term of the full gcd is at most $S_n(\eta)-nh_B=O(X)$ using $U_n(B)\le E_B(n)+O(d)$. The rate tends to zero, so [the sumset estimate (25)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-coefficient-one-for-all-the-overlaps) gives log tripling cost $o(X)$. The [overlap injection (11)](guessing-the-block-readings-from-their-total.md#the-worst-overlap-and-one-count-at-zero) followed by the [continuation estimate (1)–(2)](counting-word-growth-at-all-integer-ratios.md#a-lower-bound-for-the-increase) proves the claim, the continuation error being $O(d)=o(X)$.

All comparisons with $\eta$ transfer to the original prime. Indeed $d\ln n=o(nR(n))$ by transport, so $p$ does not divide the discriminant of $P$ and $y$ gives a degree-one prime. Nonzero binary differences through width $2n$ at the competitor have log norm at most $d\ln(2n)+2nH=o(n)$. Thus the partition is preserved, giving order at least $n$.

We may exclude $r_q=q$ for all primes at once. This is [the full substitution argument (10)](the-cost-of-halving-a-maximum-overlap-and-of-splitting-even-and-odd-positions.md#no-full-power-substitution-at-any-winning-lift). Its proof uses just transport, strict improvement at the original prime and $(1+\ln q)/q=O(1)$. In fact the competitor $\eta=\beta^q$ satisfies $S_n(\eta)\le nH+(1/2+o(1))X$ and $M_n(\eta)\le(1/2+o(1))X$ along any sequence of full substitutions.

## An intersection bound for affine orbits

Fix a prime $q$ with $r=r_q$ satisfying $4\le r\le q-2$. Put $g=\beta^q$, $G$ its minimal polynomial and $U(T)=G(T^q)$. Let $\zeta$ be a primitive $q$-th root of unity. At each root $z$ of $U$ use the label

~~~math
                 A_z=\{i\in\mathbb F_q:P(\zeta^i z)=0\}.
~~~

Each label has the form $b+xJ$ for $x\ne0$ and the multiplicative subgroup $J$ of order $r$ in $\mathbb F_q^\times$. Indeed the stabilizer of $z^q$ in the splitting field acts transitively on the $r$ occupied positions by affine maps. It fixes their mean $b$, since $r<q$. Translating this mean to zero leaves a multiplicative group, and every orbit other than the origin has its full size.

We claim for distinct labels that

~~~math
                    |A\cap A'|\le r-2.                               \tag{5}
~~~

Suppose one point $s$ of $A$ is replaced by a point $t$ of $A'$. Write $b,b'$ for their respective means. For $j=1,2,3$ the sum of the $j$-th powers on $A$ is $rb^j$, by summing powers on $J$ since $j<r$. Therefore

~~~math
                 s^j-t^j=r(b^j-b'^j)\qquad(1\le j\le3).
~~~

We have $b\ne b'$. Divide the last two equalities by the first to obtain $s+t=b+b'$ and $st=bb'$. It follows that $r=\pm1\bmod q$, impossible in the stated range.

## A factor of two in the excess

The [first collision construction](splitting-a-single-density-to-contract-colliding-powers.md#a-quantitative-comparison) with $a=1$ gives $\eta\in\mathbb Q(g)$ satisfying $\eta^q=g$, $\deg B=d/r$ and $h_B=H/r$. We claim with absolute constants that for $n\ge C_0 qd/r$,

~~~math
                     2E_B(n)\le E_P(n)+C d(1+qH/r).                 \tag{6}
~~~

Use the [density splitting calculation (3)–(8)](splitting-a-single-density-to-contract-colliding-powers.md#charging-the-powered-polynomial-once) for the labels above. We give the changes to its coefficients. Here $D=qd/r$ is the degree of $U$, $h_U=qH/r$, and $C_A$ in the calculation consists of the single mean of the label. The product of the factors at one mean is a rotation of $B$. Subtract twice the upper estimate for these products at width $n$ from the lower estimate for the products of the occupied labels. In the cited (8) the pairing coefficients and mean cost become

~~~math
    b_{AA'}=|A\cap A'|-2\mathbf1_{C_A=C_{A'}},
               \qquad \frac{dr+2n}{q}(\bar h+\varepsilon).
~~~

The diagonal coefficient is $r-2$. By (5) all deficits $r-2-b_{AA'}$ belong to $[0,r]$ and vanish on the diagonal. Thus the same averaged resultant bound (6)–(7) there controls their total subtracted contribution by $d(h_U+\bar h+\varepsilon)$ in the smoothing limit. The constant matrix contributes $(r-2)/(2q)$ times the squared energy of the full density. With $j=n+d-D$, the resulting lower bound is

~~~math
 E_P(n)-2E_B(n)\ge \frac{r-2}q E_U(j)
       -O\left(\frac rq\frac{E_U(j)+D}{\ln(j/D)}+d(1+h_U)\right).
~~~

Since $r-2\ge r/2$, taking $C_0$ large gives (6).

If $q/r\le cX/(dH)$, then $D/n\le c X/(nH)=o(1)$. Thus (6) applies, and its additive error is at most $O(cX)+o(X)$. The moduli in each fiber agree and $\eta$ differs from $\beta$ by a root of unity. Hence

~~~math
               U_n(B)\le U_n(P)/r+(d/2r)\ln r\le U_n(P)/r+O(d).
~~~

Equations (3)–(4) now give

~~~math
                 M_n(\eta)\le S_n(\eta)-nh_B+o(X)
                     \le X/2+O(cX)+o(X).
~~~

Choose $c$ small. Both quantities improve strictly, a contradiction. This proves (1) except for the missing-point case $r=q-1$.

## When each fiber omits one point

We exclude $r=q-1$ altogether. By the fixed power result it is enough to work along a sequence with $q\to\infty$. Use $g,G,U$ as before, $f=d/r$, $m=\lfloor n/q\rfloor$ and $Y=E_G(m)$. The same construction gives the unit $\eta$ with $\eta^q=g$, generating $\mathbb Q(g)$ and of log measure $H/r$. The [two-block embedding estimate](the-cost-of-halving-a-maximum-overlap-and-of-splitting-even-and-odd-positions.md#how-low-the-constrained-minima-can-go) gives

~~~math
            S_n(\eta)\le nh_B+f\ln(2n),\qquad
            M_n(\eta)\le 2f\ln(4n).
~~~

Consequently $r\ll dk/X=o(k)$, since otherwise both quantities improve. We have $m\sim n/q$, $m/f\to\infty$, $h_G=qH/r\to0$ and

~~~math
                   f=o(Y),\qquad rY\ll X=o(S/r).                    \tag{7}
~~~

Indeed the first estimate is the [fourth root argument in (5)](degree-preservation-at-overlap-minima-by-mixing-the-power-classes.md#the-scale-for-comparing-different-mixtures) for $G$ with $m/f\to\infty$. All $r$ occupied layers in [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) are $G$, giving $rY\le E_P(2qm)+dh_G\ll X$. The last comparison follows from $X\ll S/k$.

We track the [mixed class comparison (7)–(15)](degree-preservation-at-overlap-minima-by-mixing-the-power-classes.md#mixing-the-classes-and-then-doubling) at scale $rY$. The error at one input class is $o(Y)$, whereas an error $o(X)$ on the full word could be too large.

### One class

The [cubic tower argument](degree-preservation-at-overlap-minima-by-mixing-the-power-classes.md#removing-cyclotomic-factors-with-powers-of-a-single-prime) gives

~~~math
                     S_m(g)=V_m(G)+o(Y).
~~~

Here are all changes for moving $q$. For each $i$,

~~~math
 [\mathbb Q(g):\mathbb Q(g^{3^i})]
      =\frac{[\mathbb Q(\beta):\mathbb Q(\beta^{3^i})]}{r}
                [\mathbb Q(\beta^{3^i}):\mathbb Q(g^{3^i})]
      \le 2q/r\le4 .
~~~

Thus the angular vectors of the summed powers $G^{[3^i]}$ have squared norms at most $8Y+o_i(Y)$ by interleaving, independently of $q$. The log rate at $g$ is $o(1)$ by the volume bound since $Y/m\ll X/n$. The full gcd and quotient excesses are $O(Y)$ and the full gcd degree is $o(Y)$ by the same proof. A nontorsion factor of the quotient would have degree $e=o(Y)$ and log measure $O(Y/m)$. Its degree-one reduction at an $n$-bit prime has log count at most $O(qY)+e\ln(2n)=o(nR(n))$ by (7) and $kX\ll nR(n)$, with the discriminant and order bounds as before. This rules it out. The rest of the cubic argument uses fixed powers of three only, so all its error terms are $o(Y)$.

### The product and its kernel

Put $n_0=qm$. For the product map from $\mathbb Z[g]^q$ to $\mathbb Z[\beta]$ the kernel has rank **exactly $f$**, since $q-r=1$. Thus the consecutive width argument in the [mixed class proof (10)](degree-preservation-at-overlap-minima-by-mixing-the-power-classes.md#mixing-the-classes-and-then-doubling) uses widths only from $m$ through $m+f+1$. At all these widths the minus log covolume of one input in the Lewis metric is $V_m(G)+o(Y)$ by (6) of that proof, concavity and $f=o(Y)$.

To make the dimension costs explicit, a fiber after subtracting a fixed tuple lies in a ball of radius $\sqrt{q f}$, and the [Gaussian lattice estimate (2)](linear-equations-on-several-binary-words.md#counting-in-balls) bounds its log size by the maximum minus log covolume of a kernel sublattice plus $O(qf)$. At an invariant maximizing span of full dimension in the kernel, the cube in the quotient metric lies in a ball of the same radius in dimension $d$, of log volume at most $O(d)$ since $qf\le2d$. This gives the fiber upper bound

~~~math
                    qV_m(G)-V_{n_0}(P)+o(rY).
~~~

The only other invariant dimension is zero. In this case the same bound holds since $qV_m(G)\ge n_0qH/r-O(qf)$ and $V_{n_0}(P)\le n_0H+O(X)$, leaving slack of order $S/r$ by (7). Here and below $qf=O(d)=o(rY)$. Subtracting the fiber bound from $qS_m(g)$ gives $S\ge V_{n_0}(P)-o(rY)$.

The [volume comparison (11)–(12)](degree-preservation-at-overlap-minima-by-mixing-the-power-classes.md#mixing-the-classes-and-then-doubling) now gives

~~~math
          M\ge X-o(rY),\qquad X\ge E_P(n)+U_n(P)-o(rY).               \tag{8}
~~~

Indeed $E_U(n_0)=qY$ and $E_U(2n)=qY+o(rY)$ since each class of shifts has length between $m$ and $2m+2$ and the width comparison costs $o(Y)$ per class. The volume ratio for $U$ and the central sections costs $O(qf)$ in dimension errors apart from $o(rY)$ in the volume formula. The $n-n_0<q$ omitted sites and the $d$ omitted shifts cost $O(q+d)+O(dE_P(n)/n)=o(rY)$ in (8).

### The improvement at the missing point

By the [single density contraction (1)](splitting-a-single-density-to-contract-colliding-powers.md#a-quantitative-comparison), since $qf=o(n)$,

~~~math
            E_B(n)\le E_P(n)-(r-1)Y/4+O(d).
~~~

The effective length argument for [the competing unit (9)](excluding-every-fixed-power-collision-by-counting-over-the-powered-field.md#a-competing-unit-in-the-smaller-field) gives $S_n(\eta)\le nh_B+E_B(n)+U_n(B)+o(rY)$. For uniformity, use $U$ itself as the ambient polynomial. The sum of errors in log effective lengths over its roots is $O(qf(1+\ln(1+qY/(qf))))=o(rY)$ by $f=o(Y)$. On the $f$ retained roots the dyadic grouping costs at most

~~~math
             O\left(f(1+\ln q+\ln(1+qY/f))\right)=o(rY).
~~~

In fact in the successive projections argument the ambient one-norm bound is $O(\sqrt{qf T})$ at effective length $T$, giving an extra $(f/2)\ln q$. For the entropy of the dyadic groups use geometric weights $e^{-\delta j}$ with $\delta=f/(qY)$ since the sum of all log effective lengths is $O(qY)$. This proves the stated error bound.

The [finite sumset argument (15)](degree-preservation-at-overlap-minima-by-mixing-the-power-classes.md#a-competitor-that-improves-both-quantities) gives $M_n(\eta)\le S_n(\eta)-nh_B+o(rY)$. Indeed the product now has $q$ classes of lengths $m,m+1$, each of log quadrupling cost $o(Y)$ by the one-class bound on the excess and the sumset estimate (25). The sum of those costs is $o(rY)$, and the continuation error is $O(f)$. Combining with (8) and $U_n(B)\le U_n(P)/r+O(d)$ improves both quantities by at least $(r-1)Y/4-o(rY)$. This excludes the missing-point case and proves (1).

## Returning to the prime

The log measure of $\beta^q$ is $qH/r_q$. By (1) it is at least $\min(qH/3,cX/d)$. Since $X/d\to\infty$, the [native lower bound (10)](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power) proves the assertion at every prime stride. For $q\le1/(2u)$ the log norm of a nonzero difference at $\beta^q$ through $n$ sites is at most $d\ln(2n)+nqH\le o(n)+n/2<\ln p$. Thus the partition survives at the original prime for all such $q$, proving (2).

## A growing interval with no loss at any integer power

There is a consequence for **all** positive integers $q$. Continue to use $r_q=[\mathbb Q(\beta):\mathbb Q(\beta^q)]$ and put $T=\ln(1/u)$. We claim for an absolute $c_0>0$ and all sufficiently large indices,

~~~math
           \boxed{\displaystyle
             r_q>1\quad\Longrightarrow\quad
                       q/r_q>c_0 T/\ln T.}                             \tag{9}
~~~

In particular every integer through $c_0T/\ln T$ preserves the degree, and throughout $1\le q\le1/(2u)$ and $1\le w\le n$,

~~~math
           S_w(y^q)\ge(1-o(1))wu\min(q,c_0 T/\ln T).
~~~

We prove (9) by making the mixed class proof quantitative. The growing prime range in (1) supplies the auxiliary powers. At these powers it suffices to have a bounded degree loss, even if the powered polynomial has repeated roots.

### Parameters of a first collision

For $v\mid q$ one has $r_q/r_v\le q/v$. Hence if (9) fails we may pass to a first collision $q$ and put

~~~math
        r=r_q,\qquad L=q/r\le c_0 T/\ln T,\qquad
        g=\beta^q,\quad G=\mathop{\mathrm{minpoly}}(g),\quad
        f=d/r,\quad h_G=LH,\qquad m=\lfloor n/q\rfloor,\quad Y=E_G(m).
~~~

All constants below are independent of $0<c_0\le1$. By (1) a prime $q$ in this range of $L$ has $r\le3$. At a composite first collision $r$ is at most the least prime factor by the invertible differences of positions within each fiber. Thus $q\le 4T^2$ in either case. Also $T=O(\ln k)$ by the unrestricted degree lower bound. We have

~~~math
  rY\ll X,\qquad qY=o(S),\qquad
     Y/f\gg e^{T/4},\qquad m/f\gg e^T,qquad Y/m\ll Tu.               \tag{10}
~~~

The first assertion follows by interleaving as in (7), and $qY\ll LX\ll TS/k$. For $m/f$ use $n/d\gg k u^{-4/3}T$ from the transport bounds and $m/f\sim n/(Ld)$. For $Y/f$ take $\lfloor f/h_G\rfloor\le m$ shifts in the fourth root argument, giving a lower bound of order at least $h_G^{-1/4}\ln^{3/4}(1/h_G)$ since $h_G\le Tu$. The final assertion follows from $qY\ll LX$.

### The quantitative estimate for one class

We will use

~~~math
                   S_m(g)=V_m(G)+O(Y\ln T/T).                       \tag{11}
~~~

The [quantitative projected volume estimate (8)](the-cost-of-every-cyclic-fourier-projection-of-a-binary-word.md#keeping-the-size-of-the-error-in-the-volume-comparison) applies. Indeed $S_m(g)\le m h_G+O(Y)$ by the volume bound, so $\ln(m/S_m(g))\ge T-O(\ln T)$. Write $F=GC$ for its full gcd and $D'$ for the codimension of the optimizing lattice. As in the one-class argument above we have

~~~math
        \deg F\le D'\ll Y/T,\qquad E_F(m)+E_C(m)\ll Y,
                  \qquad m h_C\ll Y.
~~~

Any nontorsion root of $C$ would give an eligible log count at an $n$-bit prime of size $O(qY+kY/T)=o(nR(n))$ by (10) and $kX\ll nR(n)$, using the same degree-one reduction as before. Thus $C$ is cyclotomic.

We show $E_C(m)\ll Y/T$ by adapting the [uniform pairing estimate (7)](a-uniform-divisor-law-for-growing-lists-of-powers.md#making-the-cyclotomic-error-uniform). Write $\mu_A$ for the sum of the folded Poisson measures of the roots of $A$, $\langle\ ,\ \rangle$ for the energy pairing with circle kernel $-\ln|2\sin\pi x|$, and $\nu$ for the optimizing density of $G$ at width $b=\lfloor m/2\rfloor$. Its mass is $f$, its cap $b+f$, and its potential is at most that of $\mu_G$ plus $\delta\ll Y/m$.

Put $R=\lceil e^{\sqrt T}\rceil$ and take the $s\gg R/\ln R$ primes $l$ in $[R,4R]$. For each, (1) gives $r_l\le3$. Thus for $H_l$ the minimal polynomial of $g^l$,

~~~math
     e_l=[\mathbb Q(g):\mathbb Q(g^l)]\le (q/r)r_l\le 3L,
              \qquad e_l E_{H_l}(m)\ll Y .
~~~

The last assertion follows by interleaving with all $e_l$ layers equal to $H_l$, using $E_G(2lm)\ll Y$ by the [width bound (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) since $\ln l=o(T)$, and $h_{H_l}\le l h_G=o(1)$.

Let $\sigma_l$ be pushforward by multiplication by $l$ on the circle. The potential of $\sigma_l\nu$ is at most the potential of $e_l\mu_{H_l}$ plus $l\delta$. In the variational formula for $H_l$ at width $m$, use the admissible trial $\sigma_l\nu/e_l$. Its mass is $f/e_l$ and the cap is sufficient since $b/e_l\le m$. Hence

~~~math
      \|\sigma_l\nu\|^2
          \ll e_l^2 E_{H_l}(m)+e_l f+l f\delta
          \ll L Y .
~~~

For distinct primes $l,l'$ the underlying powered polynomials are coprime by their different absolute heights. The [folded resultant bound (7)](the-cyclotomic-excess-at-a-slow-binary-minimum.md#a-density-shared-by-all-the-prime-strides) applies to $H_l^{e_l},H_{l'}^{e_{l'}}$, of degree $f$ and log measures at most $4R h_G$. Thus the cross pairings are at most $O(fR(h_G+\delta))$. Since $sR(h_G+\delta)=o(1)$ the sum of the pushed densities has squared norm $O(sLY)$.

Let $h=\deg C>0$, the case $C=1$ being immediate. As in the uniform pairing estimate, for each $l$ let $`C'_l`$ have multiplicity at $\Phi_j$ equal to that of $\Phi_{lj}$ in $C$. The middle $l-2$ interleaving layers of $C$ give $`E_{C'_l}(m)\ll E_C(m)/l`$ by $\ln(m/h)\gg T$. The quotient $`C(T^l)C'_l(T^l)/C(T)`$ is cyclotomic of degree $O(lh)$. Pair its measure with $\nu$ and bound above by the resultant and potential inequalities. This gives

~~~math
   \langle\nu,\mu_C\rangle\ge
       \langle\sigma_l\nu,\mu_C+\mu_{C'_l}\rangle-O(Rh(h_G+\delta)).
~~~

Replace the two right-hand measures by their optimizers at width $m$ using the potential bounds, then average and use Cauchy as in the cited estimate. The loss is at most

~~~math
           O\left(Rh(h_G+\delta)+fY/m
                     +Y\sqrt{L/s}+Y\sqrt{L/R}\right)=o(Y/T).
~~~

Thus the left side is at least $-o(Y/T)$. Test the variational formula for $F$ with $\nu$ plus the optimizer of $C$ at width $m-b$. The resulting lower bound is $E_F(m)\ge Y+E_C(m)/2-O(Y/T)$ by the width estimate, including $O(\deg F+h\delta)$ in the error. The reverse bound $E_F(m)\le Y+O(Y/T)$ comes from fitting multiples of $G$ and the [determinant comparison (14)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#passing-to-the-later-polynomial). This proves the required cyclotomic bound.

Now the [quantitative projection argument after (9)](the-cost-of-every-cyclic-fourier-projection-of-a-binary-word.md#the-extra-polynomial-and-the-projected-volume) gives (11). In fact $h\ln(m/h)\ll Y/T$ by the disjoint block determinant estimate, and the projection cost is $O(D'+h+h\ln(m/h))$. The radial volume error and the quantitative projected volume error are $O(Y\ln T/T)$. Changing the radial denominator from $\deg F$ to $f$ costs at most $h/2$.

### The loss of precision in mixing

We give the error sizes for the [product kernel and volume comparisons (10)–(12)](degree-preservation-at-overlap-minima-by-mixing-the-power-classes.md#mixing-the-classes-and-then-doubling). Write $n_0=qm$ and $\Delta=qY\ln T/T$. At the $q$ input classes (11) costs $O(\Delta)$ in total. The kernel has rank $(q-r)f$, so the Lewis metric argument uses widths up to $m+qf+1$. At every such width $w$ the minus log covolume is $V_m(G)+O(Y/T)$, by the metric volume comparison and the volume formula. Indeed $qf(1+h_G)=o(Y/T)$ by (10), the radial term changes by $O(f)$, the width estimate costs $O(Y/T)$ and $f\ln(1+Y/f)=o(Y/T)$. The lattice ball costs $O(qf)$ and the output ball of radius $\sqrt{qf}$ has log volume at most $O(d(1+\ln L))=O(qf)$. If the invariant maximizing span has dimension at most $q-r-1$ over $\mathbb Q(g)$, the projection argument still leaves slack of order $S/r$, since $qY+X=o(S/r)$ by (10) and $q\ll T^2\ll (\ln k)^2$.

Consequently $S\ge V_{n_0}(P)-O(\Delta)$. In the central section argument the ambient polynomial $G(T^q)$ has degree $qf$ and log measure $h_G$. The changes of its excess between the two widths cost $O(qY/T)$ by summing the single-class width estimates. Its volume errors are $O(qf(1+\ln(1+Y/f)))=o(\Delta)$. The dimension and rounding terms $O(qf+q+d E_P(n)/n)$ are $o(\Delta)$ too. We obtain

~~~math
              M\ge X-O(\Delta),\qquad
                 X\ge E_P(n)+U_n(P)-O(\Delta).                        \tag{12}
~~~

Take the [first collision competitor](splitting-a-single-density-to-contract-colliding-powers.md#a-quantitative-comparison) with $a=r$ when $r$ is the least prime factor of $q$, and $a=1$ otherwise. Its minimal polynomial $B$ has degree $f$, $h_B=aH/r\le H$ and $\eta^{q/a}=\pm g$. The same determinant contraction gives

~~~math
                  E_B(n)\le E_P(n)-(r-1)Y/4+O(d).
~~~

The [effective length and finite sumset argument (14)–(15)](degree-preservation-at-overlap-minima-by-mixing-the-power-classes.md#a-competitor-that-improves-both-quantities) gives

~~~math
         M_n(\eta)\le S_n(\eta)-nh_B+O(\Delta)
                      \le E_B(n)+U_n(B)+O(\Delta).
~~~

Indeed the ambient monic normalization of $G(\pm T^{q/a})$ has degree $(q/a)f$ and excess $O((q/a)Y)$ by the width estimate at ratios up to $O(q)$. As in the missing-point argument the effective length and grouping errors are bounded by

~~~math
  O\left(qf(1+\ln(1+Y/f))+f(1+\ln q+\ln(1+qY/f))\right)=o(\Delta).
~~~

The input classes for the competitor have widths within one of $an/q$. The rate there is at most $O(Tu)$ by the same volume bound and width comparison, and their individual excesses are $O(Y)$. The [quantitative projected volume estimate (8)](the-cost-of-every-cyclic-fourier-projection-of-a-binary-word.md#keeping-the-size-of-the-error-in-the-volume-comparison) and the corresponding cell upper bound with side five give an individual log quadrupling cost $O(Y\ln T/T)$. Thus the total cost in the finite sumset argument is $O(\Delta)$.

Finally $U_n(B)\le U_n(P)/r+(d/2r)\ln r$. By (12) the savings in both quantities are at least

~~~math
                    (r-1)Y/4-O(\Delta).
~~~

All constants are absolute, and $\Delta/(rY)=L\ln T/T\le c_0$. Choosing $c_0$ small gives a strict improvement at the original prime. This proves (9) and the stated finite bound by the native count and norm argument following (8).

## Counting the mixed classes at growing strides

Take any prime $q\le 1/(100u)$, or any integer $2\le q\le c_0 T/\ln T$. Then $r=r_q\le3$ and in the second range $r=1$. Choose **any** $a>r$ classes of exponents modulo $q$ in the original $n$ sites. Let $N_a$ count distinct tuples of signed values on these classes with total zero and every value nonzero. Let $F_a$ be the maximum multiplicity of a total on the ordinary binary class sets, counting values once. Uniformly,

~~~math
    \boxed{\begin{aligned}
       \ln N_a&=(a-r)S/r+O(a M/r),
       \\ \ln F_a&=(a-r)S/r+O(a M/r).
    \end{aligned}}                                                    \tag{13}
~~~

For $a\le r$ the signed count is zero and the ordinary sum is injective. Furthermore, for $1\le b\le a-r$ the min-entropy of **any** $b$ coordinates under the uniform distribution on a largest ordinary fiber is $bS/r+O(bM)$, independent of $a$. Thus all these counts and the rank $r$ itself are detected in the original prime.

Indeed take $g=\beta^q$ with minimal polynomial $G$ as before. At each class width $`w\in\{\lfloor n/q\rfloor,\lceil n/q\rceil\}`$ the binary and signed log counts are both $S/r+O(X/r)$. For the lower bound use $h_G=qH/r\le1/100<(\ln2)/68$, so the binary count at the unit has log at least $w h_G=S/r+O(X/r)$. For the upper bound, $rE_G(w)\le E_P(2qw)+d h_G\ll X$ by interleaving and $qw\le 2n$. Apply the volume bound with unit cells, taking side three for signed digits. The signed upper bound remains valid by reduction, and all binary partitions on the chosen sites are preserved.

Every $r$ distinct selected powers $\beta^i$, $0\le i<q$, are linearly independent over $\mathbb Q(g)$. This is immediate for $r=1$. For $r=2,3$ the stride is prime. Apply the $r$ embeddings over $\mathbb Q(g)$ and divide out the first image in each column. The resulting matrix has entries $\zeta^{ji}$ for distinct row indices $j$ modulo $q$, with $\zeta$ a primitive $q$-th root of unity. Two columns in the two-row case are independent. For three rows normalize the first row and column to ones by subtracting their indices. A zero determinant would give

~~~math
       \frac{\zeta^{hv}-1}{\zeta^{hw}-1}
          =\frac{\zeta^{jv}-1}{\zeta^{jw}-1}
~~~

for distinct nonzero $h,j$ and distinct nonzero $v,w$ modulo $q$. Dividing by the complex conjugates gives $\zeta^{(h-j)(v-w)}=1$, impossible. Thus on any $r$ classes the binary total is injective, also at the prime. A signed tuple summing to zero is a difference of binary words on the original sites, so it lifts. Fixing all but $r$ signed coordinates therefore leaves at most one completion in values at the prime. Here signed class values themselves lift uniquely, since the log norm of any nonzero difference of two signed words is at most $d\ln(2n)+nH=o(n)$.

Write $A_i$ for each ordinary class set. Then $F_a\ge e^{-S}\prod_i |A_i|$ by counting totals. Fixing any $b\le a-r$ coordinates leaves at most the product of sizes on the remaining classes after also omitting $r$ more classes. Thus the probability of the specified coordinates on a largest fiber is at most $\exp(-bS/r+O(bX))$, since only $b+r$ factors fail to cancel. Counting possible values gives the reverse estimate on the largest atom. Subtract a fixed tuple in that fiber from all its members. The fraction with any zero difference is at most $a\exp(-S/r+O(X))=o(1)$ by the single-coordinate bound and $a\le q=O(k^3)$. This gives the lower bound for $N_a$ even when $aM$ exceeds $S$. The matching upper bounds follow by specifying any $a-r$ class values. This proves (13).
