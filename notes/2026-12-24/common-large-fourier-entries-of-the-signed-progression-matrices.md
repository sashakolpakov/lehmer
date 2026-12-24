# Common large Fourier entries of the signed progression matrices

## A matching on every translated grid

Use the [retained indices and near-minimizers](long-progressions-in-many-directions-in-the-original-binary-sums.md#one-set-of-starting-points-for-every-step). Thus $n=2^j$, $p$ is an $n$-bit prime, $x$ has order at least $n$ modulo $p$, and

~~~math
 A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad S=\ln|A|,\qquad s=S/n.
~~~

Write $`s_j`$ for the minimum rate at this length. We assume $`i^3s_i\ge j^3s_j`$ for $`j<i\le2j`$, $`s\le(1+O(1/j))s_j`$ and $`s_j\to0`$. Take the lifted unit $\alpha$ of degree $d$ and log Mahler measure $H$. In particular $d=o(ns)$, $d\ln n=o(S)$ and $H\le s$.

For any fixed integer $r\ge2$ take $r$ nonzero directions $`w_\nu`$ in the prime cycle, allowing repetitions. For each $`0\le i<n`$ suppose some progression of length $`k_\nu+1`$ in $A$ has step $`x^i w_\nu`$, where $`k_\nu\ge1`$. The starts may vary. Choose binary words for the last and first terms and subtract them, in that order, to obtain column $i$ of a signed matrix $`R_\nu`$. Form

~~~math
 f_\nu(X,Y)=\sum_{a,i=0}^{n-1}(R_\nu)_{ai}X^aY^i,
                   \qquad (R_\nu)_{ai}\in\{-1,0,1\}.
~~~

At the leading rate

~~~math
             s\sim\frac94\left(\frac{\ln\ln n}{\ln n}\right)^3,
             \qquad k_\nu=n^{1/2+o(1)}\quad(1\le\nu\le r),
~~~

the following holds for **every choice of the words**. On every grid

~~~math
   (X,Y)=(u\zeta^a,v\zeta^b),\qquad
   0\le a,b\lt M,\qquad M=rn,\qquad
   |u|=|v|=1,\qquad \zeta=e^{2\pi\mathrm i/M},
~~~

there is a matching of size at least $(1-o(1))d$ on which

~~~math
                 \min_{1\le\nu\le r}|f_\nu(X,Y)|\ge n^{3/2-o(1)}.   \tag{1}
~~~

A matching is a set of pairs with distinct first indices and distinct second indices. The same pairs work for all $r$ matrices. By Parseval even one matrix has at most $n^{1+o(1)}$ entries at this threshold. The [single-direction estimates (8)–(10)](long-progressions-in-many-directions-in-the-original-binary-sums.md#ruling-out-a-last-nonzero-direction) supply progressions on this scale under the leading-rate hypothesis.

## A finite inequality from the product

Write $`U_t`$ for the matrix of the first $t$ powers of $\alpha$ in the integral power basis of $\mathbb Z[\alpha]$, $`g(t)=\tfrac12\ln\det(U_tU_t^{\mathsf T})`$ for $t\ge d$, and $`M_z`$ for multiplication by $z$ in this basis. The [one-step lifting argument](long-progressions-in-many-directions-in-the-original-binary-sums.md#requiring-all-shifts-of-a-direction) gives nonzero algebraic integers $`z_\nu`$ such that

~~~math
              U_n R_\nu=k_\nu M_{z_\nu} U_n .
~~~

Indeed the first differences of the lifted progressions obey $`z_{\nu,i+1}=\alpha z_{\nu,i}`$ and the lifted endpoint differences are $`k_\nu z_{\nu,i}`$. Set $`z_\nu=z_{\nu,0}`$. These identities involve only bounded-digit comparisons at each step.

Put $N=r(n-1)+1$. For any integer $`0\le l<n`$ with $m=N-2l\ge d$, put

~~~math
  \Delta=\binom{l+r-1}{r-1}
      \exp\left(\frac{g(m)-g(N)}d\right)
             \prod_{\nu=1}^r k_\nu |\det M_{z_\nu}|^{1/d}.
~~~

Use any grid as above with $M\ge N$. At each point let $P$ be the product of the $r-1$ **smallest** of the numbers $`|f_\nu|`$. For $t>0$ let $q$ be the maximum matching size among points with $P\ge t$. If $`q<d`$, then

~~~math
 \boxed{\displaystyle
   \Delta^d\le n^{(2r-1)q}
             \left(\frac{\sqrt r\,n t}{\sqrt{d-q}}\right)^{d-q}.}   \tag{2}
~~~

To prove this, let $R$ be the coefficient matrix of $`\prod_\nu f_\nu`$, of size $N$ by $N$. Its column $i$ evaluates at $\alpha$ to

~~~math
    a_i\alpha^i\prod_\nu k_\nu z_\nu,\qquad
      a_i=[Y^i](1+Y+\cdots+Y^{n-1})^r .
~~~

On $l\le i\le N-1-l$ we have $`a_i\ge a_l=\binom{l+r-1}{r-1}`$. Indeed convolution with an interval preserves symmetry and unimodality, as is seen by writing a symmetric unimodal sequence as a nonnegative sum of indicators of nested centered intervals.

Multiply $R$ on the left by $`(U_NU_N^{\mathsf T})^{-1/2}U_N`$ and keep these $m$ columns. Both operations are contractions on every exterior power. The resulting matrix is

~~~math
    (U_NU_N^{\mathsf T})^{-1/2}
       M_{\alpha^l\prod_\nu k_\nu z_\nu}\, U_m
                 \mathop{\mathrm{diag}}(a_l,\ldots,a_{N-1-l}).
~~~

The product of its $d$ singular values is at least $\Delta^d$ by the Gram determinant and $`|\det M_\alpha|=1`$. Hence the largest $d$ singular values of $R$ have product at least $\Delta^d$.

Pad $R$ by zeros to size $M$ by $M$. Multiplying by unitary Fourier matrices on both sides and including diagonal phases gives the grid matrix $`B=M^{-1}\prod_\nu f_\nu(X,Y)`$, where the product is entrywise. Parseval gives $`\sum_{a,b}|f_\nu|^2\le M^2 n^2`$. Since $`|f_\nu|\le n^2`$, the Frobenius norm of $B$ is at most $n^{2r-1}$.

The part of $B$ supported on $P\ge t$ has rank at most $q$, since a nonzero minor supplies a matching. The complementary part has squared Frobenius norm at most

~~~math
        M^{-2}t^2\sum_{a,b}\max_\nu|f_\nu|^2\le r n^2 t^2.
~~~

Consequently the sum of the squared singular values after the first $q$ of $B$ is at most $r n^2 t^2$. Indeed project off the column space of the rank-at-most-$`q`$ part. This removes at most the sum of the first $q$ squared singular values. Bound the first $q$ individually by $n^{2r-1}$ and use the arithmetic-geometric mean inequality for the next $d-q$. This proves (2).

## Applying the inequality

Use $l=\lfloor d/s\rfloor=o(n)$, so $m\ge n$ eventually. For the minimal polynomial $`P_\alpha`$, $`g(v)=(v-d)H+E_{P_\alpha}(v-d)`$, with nondecreasing concave shift excess and $`E_{P_\alpha}(n)\ll S`$ by [the lift estimate (3)](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#paying-for-the-initial-lift). Thus the increments of $g$ from $n$ on are $O(s)$ and $g(N)-g(m)=O(d)$. In particular

~~~math
                 \Delta\gg_r (d/s)^{r-1}\prod_\nu k_\nu .            \tag{3}
~~~

At the leading rate, $d=n^{1+o(1)}$ by [the degree comparison](../2026-12-23/the-first-injective-shift-of-ordinary-subset-sum-differences.md#the-native-count-fixes-the-logarithmic-size). Hence $\Delta\ge n^{3r/2-1-o(1)}$. Take $t=n^{3(r-1)/2-\epsilon}$ with $\epsilon>0$ fixed. If $q\le(1-\delta)d$ for fixed $\delta>0$, the last factor inside parentheses in (2) is at most $n^{3r/2-1-\epsilon+o(1)}$. To conclude that $q\ge(1-o(1))d$ we sharpen the bound for the first $q$ singular values.

For any $q\ge1$ their product is at most

~~~math
  \left(\frac{M^{2-2/r} n^2}{q}\right)^{rq/2}.
~~~

Indeed the sum of their $2/r$ powers is at most $`\sum_{a,b}|B_{ab}|^{2/r}`$. To see this, the diagonal entries of $`BB^*`$ are convex combinations of its eigenvalues with a doubly stochastic matrix of weights. Use concavity of the $1/r$ power, then subadditivity of that power on each diagonal sum. Hölder and Parseval bound the entry sum by $M^{2-2/r} n^2$. Now apply the arithmetic-geometric mean inequality.

For $M=rn$ the sharper product bound is $n^{(3r/2-1)q+o(d)}$ as an upper estimate, uniformly for $0\le q\le d$, using $q\ln(d/q)=O(d)$ and the empty product at zero. The preceding bound for the other $d-q$ values would therefore contradict (3) for fixed $\epsilon,\delta$. This proves $q\ge(1-o(1))d$.

Delete from the matching all points where any $`|f_\nu|>n^{3/2+\epsilon}`$. This costs $`O_r(n^{1-2\epsilon})=o(d)`$ by Parseval. At each remaining point the smallest factor is at least $t/n^{(r-2)(3/2+\epsilon)}=n^{3/2-(r-1)\epsilon}$. Letting $\epsilon$ tend to zero sufficiently slowly proves (1).

## A sufficient obstruction at arbitrary retained rates

Let $K$ be the [largest simultaneous signed budget](long-progressions-in-many-directions-in-the-original-binary-sums.md#a-lower-bound-for-the-binary-count-from-one-containment) through shift $n$. Take two witnesses at this budget, possibly equal. Each supplies progressions from $c-Kx^i w$ to $c+Kx^i w$, so both $`k_\nu=2K`$. Use $M=2n$. On any translated grid let $q$ be the maximum matching size where both Fourier magnitudes are at least

~~~math
                        t=\frac{d^{3/2} K}{ns}.
~~~

If $K\ge1$ and $q\le d/2$, (2)–(3) give

~~~math
                    K^{1+q/d}\ll (n^3s/d)^{q/d},\qquad K\ll n^{3q/d}.                                  \tag{4}
~~~

Indeed $\Delta\gg (d/s)K^2$, whereas the right side of (2) to the power $1/d$ is $O(n^{3q/d}(dK/s)^{1-q/d})$.

It would therefore suffice for uniform exponential growth to find, at one binary minimizer per sufficiently late retained length with sufficiently small rate, a pair of such witnesses and one translated grid with $q\le d/\ln n$ whenever $K\ge1$. This would bound $K$ absolutely by (4), contrary to the proved divergence under failure. Establishing that small a matching for an actual minimizing input remains open.
