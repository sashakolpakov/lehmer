# The full index in ordinary binary sums at a power

## The comparison

Write $`A_n(z)=\sum_{i=0}^{n-1}\{0,z^i\}`$ and $`S_n(z)=\ln |A_n(z)|`$ in the indicated ring. Let $\alpha$ be a nontorsion algebraic unit of degree $d$ with log Mahler measure $H$. Put

~~~math
     J=\ln d,\qquad \ell=\ln J,\qquad \eta=\sqrt{HJ\ell},\qquad W=dJ^4/\ell^3.
~~~

Assume $d\to\infty$, $\eta\to0$ and $W=o(n)$. Fix an integer $t\ge2$, allowed to vary, and write

~~~math
 \begin{aligned}
    \beta&=\alpha^t,\qquad K=\mathbb Q(\alpha),\quad F=\mathbb Q(\beta),
        \qquad e=[K:F],\quad u=t/e,
    \\ O&=\mathbb Z[\alpha],\qquad
    L=\bigoplus_{h=0}^{e-1}\alpha^h\mathbb Z[\beta],
       \qquad I=[O:L],
    \\ m_i&=\#\{0\le a\lt n:a\equiv i\bmod t\}\qquad (0\le i\lt t).
 \end{aligned}
~~~

Here $e\le t$ and $\ln M(\beta)=uH$ by counting embeddings. The index is additive. The lattice $L$ need not be a ring.

**Theorem.** Uniformly for all $t$ with $uH\le J$,

~~~math
 \boxed{\displaystyle
 S_n(\alpha)\ \ge
      \ \frac{e}{t}\sum_{i=0}^{t-1} S_{m_i}(\beta)
                +d\ln u+\ln I
                -O\left(d\left[\eta+\frac{\ln\ell}{\ell}+\frac Wn\right]\right).}
                                                                      \tag{1}
~~~

The sum on the right is at least $`S_n(\beta)`$ by concatenation. At $n=tm$ its contribution including the prefactor is exactly $`eS_m(\beta)`$. When $e=t$ the rows are independent and the comparison holds with equality before the error. For $e=1$ this gives

~~~math
         |A_{tm}(\alpha)|\ \ge
              \ t^d[\mathbb Z[\alpha]:\mathbb Z[\alpha^t]]
                 \,|A_m(\alpha^t)|\,\exp(-o(d)).                     \tag{2}
~~~

This recovers the full index even for a cyclic quotient of arbitrarily large exponent within the hypotheses. The [earlier ordinary comparison](../2026-12-21/the-index-of-a-powered-order-in-ordinary-binary-sums.md) truncated each invariant factor. The error in (1) depends on the measure of $\alpha$ and stays the same even for powers of log measure as large as $\ln d$. For example, when $H=O((\ell/J)^3)$, it applies at every integer stride up to $J/H$, including primes.

If $\alpha$ reduces to $x$ modulo any prime $p>2^{n-1}$, (1) holds with $x,x^t$ in place of $\alpha,\beta$ in the counts. Indeed a nonzero difference of binary readings at $\alpha$ has log absolute norm at most $nH+d\ln n=o(n)$. Vanishing on reduction would make this norm divisible by $p$. Thus the entire partition agrees and $x$ has order at least $n$. For each row, reduction alone also gives the required direction.

## One ideal for all the residue classes

Let $f$ be the monic minimal polynomial of $\alpha$ over $F$ and $g$ that of $\beta$ over $\mathbb Q$. Put $b=d/e$ and $a=f'(\alpha)g'(\beta)$. With $`\mathcal O_K`$ the ring of integers, we have

~~~math
          a\mathcal O_K\subseteq L,\qquad
          |N_{K/\mathbb Q}(a)|=|\mathop{\mathrm{disc}}L|
               \le d^d\exp(2duH).                                    \tag{3}
~~~

For the inclusion, interpolate the polynomial of degree below $e$ giving any $`z\in\mathcal O_K`$ at $\alpha$ over $F$. Multiplication of its value by $f'(\alpha)$ gives the value at $X=\alpha$ of

~~~math
          \sum_{\sigma:K\hookrightarrow\overline F,\ \sigma|_F=1}
                 \sigma(z)\frac{f(X)}{X-\sigma(\alpha)} .
~~~

The coefficients are integral and fixed over $F$, hence lie in $`\mathcal O_F`$. The same interpolation over $\mathbb Q$ gives $`g'(\beta)\mathcal O_F\subseteq\mathbb Z[\beta]`$. This proves the inclusion.

For the equality take the matrix of the embeddings of the basis $\alpha^h\beta^k$, $0\le h\lt e$, $0\le k\lt b$. Group rows according to their restriction to $F$. In each group factor out the Vandermonde matrix on the $e$ corresponding roots of $f$ under that embedding. What remains, up to permutation, is $e$ copies of the Vandermonde matrix on the roots of $g$. Taking the squared absolute determinant proves the equality by the products of derivatives. Each original row at $\sigma$ has norm at most $`\sqrt d\max(1,|\sigma\alpha|)^{tb}`$, since $h+tk\lt tb$. Hadamard's inequality proves (3).

In particular $aO\subseteq L\subseteq O$ and $\ln[O:aO]\le3dJ$. Apply the [short version of the binary min-entropy bound](binary-min-entropy-modulo-small-ideals-and-the-frobenius-congruences.md#a-shorter-word-when-the-error-is-sublinear-in-the-degree) to the original unit modulo $aO$. Put $`A=A_n(\alpha)`$, $`l=\lceil C_3\ell\rceil`$ for the indicated absolute constant, and let $Z$ be a sum of $l$ independent fair binary readings from $A$. For every $r\ge0$, multiplication by $\alpha^r$ preserves $O$ and $aO$. Thus $`\Lambda_r=\alpha^rL`$ contains $aO$ with the same index as $L$ does. Summing the atom bound over the $[L:aO]$ classes in each $`\Lambda_r`$-coset gives

~~~math
       \max_y\Pr(Z\in y+\Lambda_r)\le I^{-1}\exp(O(d\eta)),\qquad
       |lA\bmod\Lambda_r|\ge I\exp(-O(d\eta)).                       \tag{4}
~~~

Here $hA$ means the sum of $h$ copies. We will use (4) many times with the **same** $lA$.

## Scaling at the width of the comparison

Put $j=\lceil\ell^2\rceil$, $\delta=(\ln\ell)/\ell+W/n$. At the original unit we need

~~~math
       \left|\ln|hA|-\ln|A|-d\ln h\right|\ll d\delta
                         \qquad (1\le h\le 5j).                       \tag{5}
~~~

Here are the width details since $n/W$ may grow arbitrarily slowly.

Use the [stable recurrence construction (1)–(2)](a-stable-recurrence-with-few-extra-roots.md#a-single-width-for-all-the-later-projections) with its $L=J$, $\lambda=\ell^{-10}$ and $\sigma=1$. Replace its initial width by $`M=\lceil C_0 W\rceil`$ with $`C_0`$ sufficiently large. The same proof gives a monic multiple of the minimal polynomial, with unit constant term and degree $`D=d+a_0`$, $`a_0\ll d/\ell`$, satisfying the two lattice bounds there at $m\in[M,2M]$. We check the changes.

* In the [width selection and comparison (5)](a-stable-recurrence-with-few-extra-roots.md#finding-a-stable-pair-of-widths), $`dJ/M\le C_0^{-1}(\ell/J)^3=o(\lambda)`$, so codimension remains $o(M)$. The extra degree is initially $O(dJ\ell^{10})$ and the extra log measure is $O(dJ/M)$. By increasing $`C_0`$ the latter is below the degree bound for any nontorsion factor of degree at most $dJ^2$, giving exactly the required cyclotomic quotient.
* In [the estimate of the extra degree](a-stable-recurrence-with-few-extra-roots.md#bounding-the-extra-degree), for $`a_0>0`$ now $`\ln(m/a_0)\ge(3-o(1))\ell`$. The block of length $\lfloor(m-D)/J\rfloor$ still has log ratio to $`a_0`$ at least half of $`\ln(m/a_0)`$. At primes $q\asymp J\ell$ we have $qH=o(1)$, $dJ/m\ll H$, $2qm\le dJ^{10}$ and $`\ln(2qm/a_0)\asymp\ln(m/a_0)`$. These give the same potential and width comparisons. In the final concavity bound $`dJ(a_0/m+1/J)=O(d)`$ already by the initial degree estimate. Thus the excess of the cyclotomic quotient is $O(d)$, giving $`a_0\ll d/\ell`$. The lattice bounds then follow from optimality as there.

Apply [rounding from both ends](rounding-from-both-ends-and-binary-doubling-at-every-decay-rate.md#an-interval-that-can-absorb-both-rounding-errors) with these lattice bounds. Use an interior block of length $`b_0=\lceil C_4 m\rceil`$ with $`C_4`$ large enough for the [covering estimate (3)](an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#a-covering-estimate). This only needs $`m/b_0`$ sufficiently small. The endpoint leverage is at most $e^{2\lambda}-1$ and the relative volume cost of choosing this block is $`O(Db_0/n)`$ in logs by the [minor average (4)](rounding-from-both-ends-and-binary-doubling-at-every-decay-rate.md#choosing-the-interval-by-volume). Consequently after [removing the extra directions](rounding-from-both-ends-and-binary-doubling-at-every-decay-rate.md#removing-the-extra-directions) the error in (5) is at most a constant times

~~~math
             D\big(\lambda^{1/3}+b_0/n\big)
                    +a_0\ln(\mathrm e hD/a_0)=O(d\delta),
~~~

with the last term zero for $`a_0=0`$. This proves (5).

## Grouping the rows

Let $k=\lfloor ju\rfloor$. List the residues modulo $t$ cyclically starting at a label $v$, and break the first $ke$ labels into $k$ consecutive groups of size $e$. Within one group starting at $r$ let

~~~math
         X_r=\sum_{i\ \mathrm{in\ the\ group}}\alpha^i A_{m_i}(\beta),
~~~

taking labels in $[0,t)$. A wrap only inserts a factor $\beta^{-1}$, a unit of $\mathbb Z[\beta]$. Thus $`X_r\subseteq\Lambda_r`$ and the powers indexing this group are independent over $F$. Consequently $`\ln|X_r|`$ is the sum of the corresponding row log counts. No label occurs more than $j$ times since $ke\le jt$, so the sum of all these $`X_r`$ lies in $j A$. Averaging over $v$, choose a starting label with

~~~math
       \frac1k\sum_{\rm groups}\ln |X_r|
                   \ge \frac et\sum_{i=0}^{t-1}S_{m_i}(\beta).         \tag{6}
~~~

For every group supply also the binary sums $`C_r`$ of a basis of $`\Lambda_r`$. In each of its $e$ rows use a block of $b=d/e$ consecutive positions in that row. These blocks may start at different columns since multiplication by any power of $\beta$ preserves $\mathbb Z[\beta]$. Each label needs at most $j$ blocks, so the sum of the $`C_r`$ lies in $`s_0 A`$ where

~~~math
     s_0=\left\lceil j/\lfloor n/(du)\rfloor\right\rceil
                   =O(1+jW/n).
~~~

Indeed each row can fit at least $\lfloor n/(tb)\rfloor$ disjoint blocks per copy, and $du\le dJ/H\ll W$ by the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution). The symbols $`C_r`$ distinguish separate occurrences of a label.

## Reusing the same residue count

Start with $`Y_0=\{0\}`$ and put $`Y_{i+1}=Y_i+X_r+C_r`$ for the next group. For integers $h\ge1$ let

~~~math
             F_i(h)=|Y_i+hA|^{1/d},\qquad V=|A|^{1/d}.
~~~

If a coset of $`\Lambda_r`$ contains $z$ points of $`Y_i+hA`$, translate these points by one representative of each class of $lA$ modulo $`\Lambda_r`$. The translates are disjoint inside $`Y_i+(h+l)A`$. By (4),

~~~math
               z\le F_i(h+l)^d I^{-1}\exp(O(d\eta)).
~~~

In this coset adding $`X_r+C_r`$ produces at least $`(z^{1/d}+|X_r|^{1/d})^d`$ points when $z>0$. Indeed attach a half-open basis cell to the $z$ points and to $`X_r`$, use Brunn–Minkowski, and observe that the sum of two such cells is $`C_r`$ plus one cell. This is the [basis cell argument](../2026-12-21/the-index-of-a-powered-order-in-ordinary-binary-sums.md#adding-a-row-while-counting-occupied-cosets). Factoring out $z$, using its upper bound in the remaining factor and summing gives

~~~math
     F_{i+1}(h)-F_i(h)
        \ge (I|X_r|)^{1/d}\exp(-O(\eta))
                                 \frac{F_i(h)}{F_i(h+l)}.             \tag{7}
~~~

Average over $j\le h\lt 2j$. The product of the ratios cancels except for $l$ factors at each end. As $`\{0\}\subseteq Y_i\subseteq(j+s_0)A`$, (5) bounds every numerator from below by $jV\exp(-O(\delta))$ and every denominator from above by $5jV\exp(O(\delta))$. The arithmetic-geometric mean inequality gives

~~~math
       \frac1j\sum_{h=j}^{2j-1}\frac{F_i(h)}{F_i(h+l)}
                           \ge \exp(-O(l/j)).
~~~

On the other hand, at each such $h$,

~~~math
       F_k(h)-F_0(h)
          \le \big((h+j+s_0)\exp(O(\delta))-h\exp(-O(\delta))\big)V
          \le j\exp(O(\delta))V .
~~~

Sum (7) over the groups and average in $h$. Since $l/j=O(1/\ell)$ we get

~~~math
         j\exp(O(\delta+\eta))V
              \ge I^{1/d}\sum_{\rm groups}|X_r|^{1/d}
              \ge I^{1/d} k\exp\left(\frac{e}{td}\sum_i S_{m_i}(\beta)\right)
~~~

by (6). Taking logs and using $\ln(k/j)=\ln u+O(1/j)$ proves (1).

## A consequence entirely in the prime cycle

Take a prime $p>2^{n-1}$ and $x$ of order at least $n$. With $`A=A_n(x)`$ put

~~~math
 \begin{aligned}
       S&=S_n(x),\qquad s=S/n,\qquad B=\ln|A+A|-S,
       \\ D_t&=S-\frac1t S_n(x^t),\qquad
       U_t=S-\frac1t\sum_{i=0}^{t-1}S_{m_i}(x^t).
 \end{aligned}
~~~

Thus $`D_t\ge U_t`$ by concatenation. As $n\to\infty$ we have the following implications.

* If $s\sim (9/4)(\ln\ln n/\ln n)^3$, then **simultaneously at every integer stride** $2\le t\le n$,

~~~math
             \boxed{\displaystyle D_t\ge U_t
                       \ge (1-o(1))B\log_2 t.}                       \tag{8}
~~~

* More generally, suppose $s(\ln n)\ln\ln n\to0$. For any varying $t\ge2$ with

~~~math
         \frac{s^{1/3}D_t}{\ln(1/s)}
                     =o\left(\frac{n(\ln\ln n)^3}{(\ln n)^4}\right), \tag{9}
~~~

(8) still holds. In this case a single unit $\alpha$ reducing to $x$ preserves degree under this power and gives the stronger estimate

~~~math
       U_t\ge d\ln t+\ln[\mathbb Z[\alpha]:\mathbb Z[\alpha^t]]
                        -o(d),\qquad B=(\ln2+o(1))d.                \tag{10}
~~~

For example, at $t=2$ the left side of (10) uses just the two rows of lengths $\lceil n/2\rceil$ and $\lfloor n/2\rfloor$. The index is available directly from the even and odd parts of the polynomial by the [finite quotient formula (9)](interleaved-binary-rows-and-the-index-of-the-squared-unit.md#the-finite-quotient-for-one-squaring). The [compression estimate (11)](interleaved-binary-rows-and-the-index-of-the-squared-unit.md#linear-growth-and-coverage-by-compression) gives a separate bound on the number of residues at every finite width.

To prove both assertions put $`T=2S-S_{2n}(x)`$. The [common lift (1)](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) gives a nontorsion unit $\alpha$ reducing to $x$ with degree $d$, log measure $H$ and a number $Y$ satisfying

~~~math
       0\lt H\lt s,\quad 0\lt Y\le S-nH,\quad
       Y\ll T\le 3D_t,\qquad
       d\ll s^{1/3}Y/\ln(1/s).
~~~

In particular $d\to\infty$ by finiteness at bounded degree and measure, $d\le n$ eventually and $\eta\to0$. In the first case the degree bound gives $H\sim s$, so $Y=o(S)$. Consequently $d=o(n(\ln\ln n)^3/(\ln n)^4)$. In the second case this same degree estimate follows from (9). Thus $W=o(n)$ in both cases. The doubled alphabet lifts by the norm argument since $nH+d\ln(2n)=o(n)$, so (5) gives $B=(\ln2+o(1))d$.

In the second case $`D_t=o(S)`$. Indeed, $s\ge H\gg(\ln\ln n/\ln n)^3$ implies

~~~math
           \frac{n(\ln\ln n)^3}{(\ln n)^4}
                  \ll \frac{n s^{4/3}}{\ln(1/s)}.
~~~

In particular $`S_n(x^t)/t>S/2`$, so $t\le 2\ln2/s$ and $uH\le2\ln2$. If $e\ge2$, (1) gives $`S\ge e(S-D_t)-o(d)`$, impossible since $d=o(S)$. Therefore $e=1$ and (1) proves (10), hence (8).

In the first case $`B\log_2 n=o(S)`$ by the degree estimate. For $t>2\ln2/s$ we have $`U_t\ge S/2`$ by counting bits. For the remaining strides $uH\le2\ln2$ so (1) applies uniformly. If $e\ge2$ it gives $`U_t\ge S/2-o(d)`$. Otherwise (10) holds directly. This proves (8).

The gain in (8) is measured in units of the log doubling of the actual binary set. It can still be $o(n)$. A large count at length $n$ and stride $t$ enters $`D_t`$ with coefficient $1/t$. A positive absolute rate at stride one remains open.
