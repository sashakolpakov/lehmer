# No prime collisions up to and beyond the reciprocal rate

## A uniform statement about the minimizing polynomials

Use the [dyadic experiment](a-signed-abel-test-on-one-word-length-per-switch.md#one-ratio-with-no-positive-part). At $n=2^j$ let $`t=t_j`$ be the minimum normalized lattice cost. Choose any minimizing prime and multiplier, and take the monic polynomial $`G=G_j`$ at the last consecutive equal codimensions in $[n/2,n]$. It has unit constant term and a nontorsion root when $t$ is small. Write $`d_F=\deg F`$, $`H_F=\ln M(F)`$ and $`E_F(u)`$ for the log volume of the first $u$ coefficient shifts minus $`uH_F`$. Put

~~~math
 D=d_G,\qquad h=H_G,\qquad Y=n(t-h),\qquad \ell=\ln(1/t).
~~~

**Theorem.** There are absolute $c,\eta>0$ such that for all sufficiently small $t$ and **every** prime $q\le cn/D$ (in particular every prime $q\le t^{-1-\eta}$) the map $z\mapsto z^q$ is injective on the distinct nontorsion roots of $G$. In particular, the monic polynomial of least degree $P$ such that $G(T)$ divides $P(T^q)$ has

~~~math
                        H_P=qh .                                      \tag{1}
~~~

The statement includes repetitions in $G$. The maximum multiplicity above each image suffices for divisibility. At nontorsion images this retains the entire contribution to $qh$.

We use the [global comparison (5)](which-factors-can-change-the-doubling-loss.md#the-two-nested-polynomials). For some fixed $`0<\delta<1/10`$,

~~~math
 \begin{aligned}
   &0\lt h\lt t,\quad D\ell\ll t^\delta Y,\quad E_G(n)=Y+O(D),
   \\ &E_F(n)\ge n(t-H_F)-O(D)
 \end{aligned}                                                        \tag{2}
~~~

for every monic integer polynomial $F$ of degree at most $D$ with unit constant term and a nontorsion root. We also need the following consequence for the entire cyclotomic part $`C_0`$ of $G$,

~~~math
                         E_{C_0}(n)=o(Y).                            \tag{3}
~~~

Indeed [recovery of the full cost](which-factors-can-change-the-doubling-loss.md#recovering-the-cost-of-the-full-polynomial) proves a power saving for this quantity. Use just $(F,w)=(G,n)$ in that proof. The common nontorsion part is then the nontorsion part of $G$ alone, and the sole upper bound (7) there follows from concavity. The construction of the primes and equations (8) through (11) there apply with this single entry. The comparison to a second polynomial at $2n$ occurs after the bound for $`C_0`$.

## All the layers at one width

By (2) the degree range implies the rate range with $\eta=\delta/4$. If the degree range fails for every $c>0$, take collisions along a sequence with $t\to0$ and $qD/n\to0$. Write $`G_i`$ for the monic polynomial putting the $`i`$th largest multiplicity in $G$ over each image, including zeros among the $q$ preimages. Galois invariance and integrality give integer polynomials with unit constant terms. Write $`d_i=d_{G_i}, H_i=H_{G_i}, E_i=E_{G_i}`$. Then

~~~math
 \sum_{i=1}^q d_i=D,\qquad
 \sum_{i=1}^q H_i=qh,\qquad
 w=\lfloor n/q\rfloor,\qquad
 L=\ln(n/(qD))\to\infty.
~~~

Use [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at $w+D$ and concavity. Putting $X=Y+Dqh$ gives

~~~math
 \sum_i E_i(w)\le E_G(n+qD)+Dqh\le(1+o(1))X.                           \tag{4}
~~~

Here $qD=o(n)$ and $X=Y+o(nh)$. Each $`G_i`$ has cyclotomic part $`C_i`$ and remaining part $`N_i`$. Interleaving $`C_0`$ itself and using (3) gives $`\sum_i E_{C_i}(w)=o(Y)`$.

By [width comparison (7)–(8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error),

~~~math
 E_i(n)\le E_i(w)+O\left(d_i+
        \frac{1+\ln q}{L}(E_i(w)+d_i)\right).      \tag{5}
~~~

Indeed $`\ln(w/d_i)\gg L`$ for nonconstant layers. Let $r\ge2$ be the largest number of distinct nontorsion roots in a fiber. The first $r$ layers have nontorsion roots. For these trials sum (2) and use interleaving again, this time at $n+D$. Then

~~~math
 \begin{aligned}
       rnt &\le nqh+E_G(q(n+D))+Dqh+O(rD)
           \\ &\le nqh+O((1+\ln q)Y)+O(qD).
 \end{aligned} \tag{6}
~~~

The last line uses width comparison at $G$ from $n$. Pass to a subsequence where $q$ is fixed or tends to infinity. In the latter case $r=q$ is impossible since it would give $qY\ll (1+\ln q)Y+qD$. For fixed $q$ the same width comparison gives $`E_G(q(n+D))\le(1+o(1))Y`$ since $\ln(n/D)\to\infty$. This also rules out $r=q$.

All $`C_2,\ldots,C_{q-1}`$ are identical. For an image of order prime to $q$, one preimage has the same order and the other $q-1$ have order multiplied by $q$. Otherwise all $q$ have that multiplied order. Cyclotomic multiplicities depend only on order. In particular $`G_{r+1},\ldots,G_{q-1}`$ are identical whenever this list is nonempty.

## Comparing with a centered polynomial

Set $`U_i=G_i(T^q)`$, $`U=U_1`$, and choose a primitive $`q`$th root $\zeta$. Label each distinct root $z$ of $U$ by the vector

~~~math
             f(l)=\mathop{\mathrm{mult}}_G(\zeta^l z),
                             \qquad l\in\mathbb Z/q ,
~~~

together with a flag indicating whether $z$ is torsion. Write $`s_i(f)`$ for its entries sorted in decreasing order, $`m_f=s_1(f)`$ and $`\Delta_f=s_r(f)-s_{r+1}(f)`$.

When the gap is positive put weight $`\Delta_f`$ at the mean in $\mathbb Z/q$ of the top $r$ positions and zero elsewhere, obtaining a vector $`c_f`$. Take zero for a zero gap. Give $z$ multiplicity $`c_f(0)`$ in a monic polynomial $B$. This is the [centering construction (5)–(6)](injectivity-at-power-sized-primes-for-global-minima.md#a-center-in-each-fiber-with-a-strict-gap). The mean exists because $`r<q`$. Rotation selects a single center in each fiber with a gap, and Galois permutes these centers. Thus $B$ is integral with unit constant term and a nontorsion root, $`d_B\le D/r`$ and $`H_B\le h/r`$.

The increase on replacing the centered dot products is

~~~math
 e_{fg}=\sum_i s_i(f)s_i(g)-\Delta_f\Delta_g-f\cdot g+c_f\cdot c_g .
~~~

It vanishes on the diagonal, and satisfies the two bounds

~~~math
                 0\le e_{fg}\le \sum_i s_i(f)s_i(g).                 \tag{7}
~~~

For the first, write each multiplicity vector as a positive sum of indicators of top sets. When both gaps are positive and the means differ, the intersection of the two top $r$ sets loses at least one position. The second uses $`c_f\cdot c_g\le\Delta_f\Delta_g`$. Keeping this upper bound layer by layer is important at large $q$.

Write $`V_f`$ for the monic product on distinct roots with a given label. Apply [density splitting (7)](injectivity-at-power-sized-primes-for-global-minima.md#the-smaller-cap-and-the-average-of-the-means) to $`U=\prod_f V_f^{m_f}`$ at cap $b=n+D$, writing $`k=b-d_U\sim n`$. Here $`D\le d_U=qd_1\le qD`$. Use the densities $`\nu_f`$ and error means $`\bar h_f`$ per unit multiplicity. For a subproduct $`A=\prod_f V_f^{a_f}`$ use the corresponding sums $`\nu_A,\bar h_A`$ with weights $`a_f`$.

The pairing uses the kernel $`-\ln|2\sin\pi x|`$ in turns. Average over cyclotomic embeddings with labels held fixed, using the averaged pairing and squared norm. As in the cited proof first smooth the folded roots, send the splitting error to zero and then the smoothing to zero at each fixed input. One can take convergent subsequences of the finitely many pairings and means by the bounds below and Cauchy–Schwarz. Write $`\bar h=\bar h_U`$. The estimates apply in each embedding before averaging. In particular rotations of $G,B$ retain their respective excesses, as the embeddings merely permute the rotations. For rational subproducts we obtain

~~~math
 \begin{aligned}
    n\bar h&\ll (E_U(k)+d_U)/\ln(k/d_U),\qquad
                      0\le\bar h_A\le\bar h,
    \\ \|\nu_A\|^2/2&\le E_A(b-d_A)+d_A(\bar h_A+1/2),
    \\ E_A(v)&\le\|\nu_A\|^2/2+v\bar h_A\qquad(v\ge1).
 \end{aligned}                                                        \tag{8}
~~~

Set $`\omega_i=\nu_{U_i}`$ and $`Z=E_1(w)+D`$, where the index $1$ here means the first layer. Orthogonality of shifts by residue modulo $q$ gives $`E_{U_i}(qv)=qE_i(v)`$. Thus

~~~math
 \begin{aligned}
    n\bar h &\ll qZ/L,\qquad D\bar h=o(Z/L),
    \\ \|\omega_i\|^2/(2q)&\le(1+o(1))E_i(w)+d_i(\bar h+1/2)\ll X,
    \\ \|\omega_1\|^2/(2q)&\ge Z-D-O(Z/L),
    \\ \|\nu_{C_i(T^q)}\|^2&=o(qX).
 \end{aligned}                                                        \tag{9}
~~~

Indeed $`\ln(k/d_U)\gg L`$, and rounding $b$ up to a multiple of $q$ gives a divided width $(1+o(1))w$, where concavity applies. For the lower bound use $v=qw$ in (8). For the last line use the torsion flag and the estimate after (4).

We claim

~~~math
 \frac{nh}{2}+
 \frac{1}{2q}\left(\sum_i\|\omega_i\|^2-
                         \|\omega_r-\omega_{r+1}\|^2\right)
                   \le O(D(1+qh)+Z/L) .                             \tag{10}
~~~

Indeed (2) bounds $`E_G(n)-E_B(n)`$ above by $-nh/2+O(D)$. Bound the difference below by (8), averaging the rotations with respective multiplicities $`f(l),c_f(l)`$. The mean and degree errors are at most $D/2+(D+n/q)\bar h$ since $`\sum_l c_f(l)\le m_f`$. The quadratic term is the pairing sum with coefficients $`(f\cdot g-c_f\cdot c_g)/(2q)`$. Increasing those coefficients by $`e_{fg}/(2q)`$ gives exactly the quadratic expression in (10).

To bound the cost of the increase use the [folded resultant estimate (6)–(7)](../2026-12-19/splitting-a-single-density-to-contract-colliding-powers.md#estimates-for-subproducts) for distinct labels. The resultant is a nonzero algebraic integer, so its average log modulus is nonnegative. After dropping that term the upper bound for the pairing is

~~~math
       d_{V_f}(H_{V_g}+\bar h_g)+d_{V_g}(H_{V_f}+\bar h_f)
~~~

with measures averaged over embeddings. By (7) the cost is therefore at most

~~~math
  \frac1q\sum_i d_{U_i}(H_{U_i}+\bar h_{U_i})
         \le D(qh+\bar h).
~~~

This proves (10). In particular the $Dqh$ cost can be absorbed by $nh$ since $qD=o(n)$.

## Controlling the only cross term

If $Y=o(nt)$ along a subsequence, (9) and (10) give $nh\ll X=o(nt)$, impossible. Thus $X\sim Y\asymp nt$ along our sequence. If $q$ is fixed, $`G_{r+1}=C_{r+1}`$, so its squared norm is $o(Y)$ by (9). Expanding the square in (10) and applying Cauchy–Schwarz gives $nh=o(Y)$. Then the fixed-prime version of (6) gives $rnt\le(1+o(1))Y$, again impossible.

We can therefore take $q\to\infty$. By (6), $q-r\gg q$. Put $`W=\omega_{r+1}=\cdots=\omega_{q-1}`$ and $`V=\nu_{C_1(T^q)}`$. The interior cyclotomic parts agree, so $`\omega_r-W=\nu_{N_r(T^q)}`$. As $`N_r\mid N_1`$, the polynomial

~~~math
                       R=(N_1/N_r)(T^q)
~~~

is a subproduct, coprime to $`U_{r+1}`$. Its density is $`\omega_1-V-\omega_r+W`$. The folded resultant estimate gives

~~~math
 \langle\nu_R,W\rangle\le O(qD(qh+\bar h)),
~~~

since both degrees are at most $qD$, both log measures are at most $qh$ and the resultant is a nonzero integer. Thus

~~~math
 2\langle\omega_r,W\rangle
   \ge 2\langle\omega_1-V,W\rangle+2\|W\|^2-O(qD(qh+\bar h)).
~~~

In the parentheses of (10), expanding the square leaves $`\sum_{i<r}\|\omega_i\|^2+\|\omega_q\|^2`$, together with

~~~math
            2\langle\omega_r,W\rangle+(q-r-2)\|W\|^2 .
~~~

After the replacement, complete the square using half the $q-r$ copies of $`\|W\|^2`$. The loss besides the resultant error is at most

~~~math
      2\|\omega_1-V\|^2/(q-r)
                \ll \|\omega_1\|^2/q+o(Y).
~~~

The first layer occurs in the retained sum because $r\ge2$. Absorb its small fraction and use (9) to absorb $Z/L$ up to $O(D)$. We get

~~~math
       nh+Z+\sum_{i\ne r}\frac{\|\omega_i\|^2}{2q}
                       \ll D+o(Y/q).                                  \tag{11}
~~~

## Removing the degree error

First (11) gives $qh\ll qD/n+t=o(1)$. Take integers $m\to\infty$ slowly enough that $mqh+mqD/n\to0$. For each nonconstant layer take $`u_i=d_i m`$. The [disjoint block bound](../2026-12-21/removing-dense-fibers-at-one-prime-without-a-degree-cutoff.md#width-bounds) gives

~~~math
 E_i(u_i)\ge (d_i/2)\ln m-u_i H_i
                   \gg d_i\ln m
~~~

since $`H_i\le qh`$. Apply (8) at $`v=qu_i`$ and divide by $q$. The sum of the mean errors is at most

~~~math
 D m\bar h
       \ll \frac{qD}{n}mZ/L=o(Z).
~~~

As $`d_r\le D/r`$, the retained degrees sum to at least $D/2$. Hence (11) yields

~~~math
                         nh+Z+D\ln m=o(Y/q).
~~~

But the first layer is a global trial. Equations (2) and (5) now give

~~~math
         nt\le nH_1+E_1(n)+O(D)
            \le nqh+O((1+\ln q)Z)=o(Y),
~~~

contradicting $Y\le nt$. This proves the theorem.
