# The ratio count at a decrease of the selection score

We apply the [determinant estimate for many signed ratios](the-determinant-at-the-onset-of-many-signed-ratios.md) to the actual minima with a degree price. The degree can be much smaller than the width. We quantify the error at the original integer ratio equal to the width by a decrease of the finite score in a short future interval.

In particular the transition for obtaining exponentially many values at this ratio has an asymptotic formula outside a set of at most $O((\ln J)^2)$ indices through $J$. A weighted series over the exceptional set converges. At every index we can cancel the determinant term by measuring two crossing widths at the **same ratio**. On the exceptional set only the two target counts need to be raised. The resulting width difference gives a series test for uniform growth.

## The data and the bound

Use the [degree-priced experiment](a-binary-count-at-the-first-doubling-of-the-relation-length.md#finite-test) at every sufficiently large index $j$, including the first doublings. Put $n=n_j=2^j$ and $t_j=2\ln(2n)$. At a prime $p$ of bit length $n^2$, use a multiplier $x$ of order at least $n^2$. Let $A_b(x)$ be the binary sums on $1,x,\ldots,x^{b-1}$ and $`D_b(x)=A_b(x)-A_b(x)`$. Let $d(x)$ be the least degree $`1\le k<n`$ of a polynomial vanishing at $x$ with integer coefficients of absolute sum at most $2^{k+1}$, or $n$ if there is none. Minimize $`\ln|A_n(x)|+t_j d(x)`$, allowing arbitrary ties. Write

~~~math
  d=d_j=d(x),\qquad f_j=\frac{\ln|A_n(x)|+t_jd}{n},\qquad
  u_j=\frac{t_jd}{nf_j},\qquad T_j=\ln(1/f_j).
~~~

We study the case $f_j\to0$, the remaining case in the first doubling test. By [exact transfer](a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact) take the minimizing unit $\alpha$ of degree $d$ reducing to $x$. Let $P$ be its monic minimal polynomial and $H=\ln M(P)$. Use

~~~math
  Y=d\ln n,\qquad \kappa_j=\frac{\ln d}{2\ln n},\qquad
  m_\gamma=\left\lceil\frac{\gamma Y}{H}\right\rceil,\qquad
  e_\gamma=\frac{E_P(m_\gamma)}Y ,
~~~

where $E_P(l)$ is the log Euclidean volume of $l$ consecutive coefficient shifts of $P$ minus $lH$. Its value is nonnegative. The estimates below use $e_\gamma\le\kappa_j+o(1)\le1/2+o(1)$.

Set $d'=\lceil d\ln d\rceil$, $\ell_j=\lceil 8\log_2 j\rceil$ and put

~~~math
 \lambda_j=\max_{0\le l\le\ell_j}
    \left(\frac{f_{j+l}}{f_j}
                -\frac{3t_{j+l}d'}{2n_{j+l}f_j}\right)_+,\qquad
 \rho_j=\frac{f_{j+\ell_j}}{f_j}.
~~~

These are defined entirely by the selection scores and degrees. We have
$`0<\lambda_j\le1`$ eventually and $`\lambda_j\ge\rho_j-O(j^{-7})`$.

For a nonzero rational $a/v$ in lowest terms of height $M=\max(|a|,|v|)$ put

~~~math
 \gamma=\frac{\ln M}{\ln n},\qquad
 C_{a,v}(b)=vD_b(x)\cap aD_b(x),\qquad c=\frac{bH}{Y}.
~~~

**Theorem 1.** Uniformly for $1\le\gamma\le j^4$ and $\gamma/4\le c\le 2\gamma$,

~~~math
 \boxed{\displaystyle
   \left(c+e_\gamma-\gamma-2(e_\gamma-c\lambda_j)_+\right)_+-o(1)
    \ \le\ \frac{\ln|C_{a,v}(b)|}{Y}
    \ \le\ (c+e_\gamma-\gamma)_+ +o(1).}                            \tag{1}
~~~

In particular the difference between the main terms in (1) is at most $(1-\rho_j)+o(1)$. For **all** sufficiently late indices we have

~~~math
 \boxed{\displaystyle
       \frac{\ln|C_{a,v}(b)|}{Y}=(c+e_\gamma-\gamma)_++o(1)
   \quad\text{when}\quad
     \gamma\ge\max\{1,\kappa_j(1+1/\lambda_j)\}.}                      \tag{2}
~~~

We may also take any $1\le\gamma\le\tau\le j^4$ and $\tau/4\le c\le2\tau$ in (1)–(2), replacing $e_\gamma$ by $e_\tau$ throughout. Here $m_\tau,e_\tau$ refer to the same definitions with $\tau$ in place of $\gamma$. This will let us raise the counts while keeping the scalar fixed.

The threshold on the right of (2) is $O(j^3)$, so the range is nonempty. For example one can round the prescribed power of $n$ up to the next integer and use it as a scalar. The error in log size is $o(Y)$ even for growing $\gamma$.

### Proof

The [bounds on the selected lifts](disjoint-powers-and-a-joint-count-at-all-the-retained-widths.md#every-power-preserves-degree) and [degree and score estimates](the-first-signed-ratio-equal-to-the-width.md#lifting-and-a-norm-bound-for-a-short-reading) give

~~~math
 d\to\infty,\quad H\to0,\quad
    H+\frac{t_jd}{n}\le f_j\le H+\frac{3t_jd}{2n},\qquad
                    f_j\gg j^{-3}.
~~~

Every positive power of $\alpha$ preserves the degree. Also $H\gg j^{-3}$ by the [degree bound for the lifted units](simultaneous-signed-ratios-at-the-first-doublings.md#the-transition-in-width) since $d\le n$. If $g$ is the least positive log measure of any nontorsion algebraic unit through degree $d'$, testing it in the [native score formula and power basis bound (1)–(2)](a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact) gives

~~~math
                  f_{j+l}\le g+\frac{3t_{j+l}d'}{2n_{j+l}},
                  \qquad  g\ge f_j\lambda_j\ge H\lambda_j .           \tag{3}
~~~

The trial cost divided by $f_j$ at $l=\ell_j$ is $`O(2^{-\ell_j}u_j\ln d)=O(j^{-7})`$. Thus $`\lambda_j\ge\rho_j-O(j^{-7})\gg j^{-3}`$. Also $\lambda_j\le1$ by monotonicity of $f_j$. This proves the assertions about the score comparison.

All signed comparisons transfer exactly. We have $b\ll d j^8$, and each nonzero native value of a polynomial of width $b$ with coefficient magnitudes at most $4M$ has log absolute norm at most

~~~math
                  d\ln(4b M)+bH=O(nj^5)<\ln p .
~~~

Thus vanishing after reduction implies vanishing before reduction. In particular $a,v$ are invertible modulo $p$. This transfer includes the equality of the two signed readings and the distinctness of the common values.

For $b\ge d$ let $V_b$ be the matrix of powers in the integral power basis, with columns for exponents $0$ through $b-1$, and set $`D^*_b=\tfrac12\ln\det(V_bV_b^{\mathsf T})`$. The [remainder determinant identity (5)](lifting-masks-at-the-actual-log-support.md#estimates-from-the-minimum) and the embedding argument of [the short-reading norm bound (7)](the-first-signed-ratio-equal-to-the-width.md#lifting-and-a-norm-bound-for-a-short-reading) give

~~~math
       D^*_b=(b-d)H+E_P(b-d)\le (b-1)H+\tfrac d2\ln b .               \tag{4}
~~~

For the upper bound multiply by the embedding matrix of the basis, which has absolute determinant at least one, and apply Hadamard to the rows. Thus throughout $1\le l\ll d j^8$ we have $E_P(l)/Y\le \kappa_j+O((\ln j)/j)$. On widths within fixed factors of $m_\gamma$ we have

~~~math
                 E_P(l)/Y=e_\gamma+o(1),                              \tag{5}
~~~

since $\ln(m_\gamma/d)\gg\ln j$ and the [additive angular comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) costs $O(d+Y/\ln j)$ there.

When $\ln d\ge\sqrt j$, the range of (1) has $b/(d\ln d)\to\infty$ since $H\to0$, and $b\le d(\ln d)^{18}$ eventually. The [determinant estimate (2) at the onset](the-determinant-at-the-onset-of-many-signed-ratios.md#statement) therefore applies with the two coefficients $a,v$. Its main term before taking the positive part is $bH+E_P(b)-d\ln M$, the lower estimate can lose $`2(E_P(b)-bg)_+`$, and all other errors are $o(d\ln d)=o(Y)$. Use (3), (5) and the trivial lower bound zero to obtain (1).

When $`\ln d<\sqrt j`$, $d\ln(5b)=o(Y)$ and $e_\gamma=o(1)$. Use the elementary packing argument of [the simultaneous ratio count](simultaneous-signed-ratios-at-the-first-doublings.md#packing-and-a-common-fiber) on this single unit. Its norm transfer has already been checked in our range. Explicitly the binary support is at least $\exp(bH)$ by the [small-measure support bound](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums). Map two binary readings $u,w$ to $vu-aw$. Packing in the embeddings bounds the log image by $bH+d\ln M+d\ln(5b)$. Subtracting a fixed pair in a largest fiber gives the lower bound $bH-d\ln M-d\ln(5b)$ for $\ln |C_{a,v}(b)|$. Conversely a common signed value comes from readings $a z,v z$ for an algebraic integer $z$. Packing the possible $z$ gives an upper bound $(bH-d\ln M)_++d\ln(3b)$. This proves (1) in this range too.

Finally, where the upper main term is positive we have $c\ge\gamma-e_\gamma$. Thus the loss between the two main terms is at most

~~~math
  2\big((1+\lambda_j)\kappa_j-\gamma\lambda_j\big)_++o(1)
                                      \le 1-\rho_j+o(1).
~~~

This proves (2). The same argument with $m_\tau$ in (5) proves the wider range, since only the comparison of $b$ with the reference width uses the size of that width.

## An exponential number of values at the original ratio

Fix $`0<\eta\le1/4`$. Let $r_\eta(a,v)$ be the least positive width at which $|C_{a,v}(b)|\ge \exp(\eta Y)$. For large indices such a width exists in the range of (1). Write

~~~math
      c_0=\gamma-e_\gamma+\eta,\qquad
      z_j(\gamma)=\frac{2(e_\gamma-\lambda_j c_0)_+}{1+2\lambda_j}.
~~~

Uniformly in the ratios of Theorem 1,

~~~math
           \boxed{\displaystyle
        c_0-o(1)\le \frac{H r_\eta(a,v)}Y
                         \le c_0+z_j(\gamma)+o(1).}                   \tag{6}
~~~

Indeed the upper main term of (1) reaches $\eta$ at $c_0$, and the lower one reaches it at $`c_0+z_j(\gamma)`$. The latter function has slope at least one where positive. The two transition points are between $\gamma/2-o(1)$ and $\gamma+1/2+\eta+o(1)$, inside the tested range with room on both sides. Test just below and just above them with arbitrarily small fixed slack and use monotonicity in the width. Rounding costs at most $H/Y=o(1)$.

For the original scalar $a=n,v=1$, this gives

~~~math
          \frac{H r_\eta(n,1)}Y=1-e_1+\eta+o(1)                       \tag{7}
~~~

outside the explicit set

~~~math
              \mathcal B_\eta=\{j:\rho_j<1/(1+\eta)\}.
~~~

Indeed elsewhere $\lambda_j\ge1/(1+\eta)-o(1)$, while $e_1\le 1/2+o(1)$ and $c_0\ge1/2+\eta-o(1)$. This leaves a fixed margin. Also (7) holds **at any index** with $\lambda_j\ge1/(1+\eta)$, even if it belongs to this exceptional set.

The requirement of many values still makes a valid test for the original series. Use the capped width $`r_j^{(\eta)}=\min(n,r_\eta(n,1))`$, with default $n$ for an empty set. Now without assuming a vanishing rate,

~~~math
                 r_j^{(\eta)}/n\asymp u_j .                           \tag{8}
~~~

The lower bound follows from the [first nonzero ratio theorem (2)](the-first-signed-ratio-equal-to-the-width.md#the-finite-test). For the upper bound assume $u_j\le1/3$, since otherwise the cap suffices. Then $H\ge f_j/2$ by testing the power basis upper bound at the lift. The [binary lower bound (6)](the-first-signed-ratio-equal-to-the-width.md#lifting-and-a-norm-bound-for-a-short-reading) gives $\ln|A_b(x)|\ge0.54 bH$ through $b=n$. Apply the pair map used in the small-degree case above, with the upper bound on the image obtained at the lift even if different native image points reduce together. This gives

~~~math
            \ln|C_{n,1}(b)|
                    \ge0.08 bH-Y-d\ln(5b) .
~~~

At $b=\lceil 50Y/H\rceil$ this exceeds $\eta Y$ if $b\le n$ and $j$ is large. Otherwise use the cap. Since $Y/(nH)\ll u_j$ in this case, this proves (8). In particular one may replace the single nonzero witness by $n^{\eta d}$ distinct common values in either of the [first doubling series tests](a-binary-count-at-the-first-doubling-of-the-relation-length.md#finite-test).

### What the first nonzero value alone costs

There is a sharper lower bound on the first nonzero width $`r_*(a,v)`$ without a cap. In the regime of (1),

~~~math
            \frac{H r_*(a,v)}Y\ge\gamma-\kappa_j-o(1).                \tag{9}
~~~

It suffices to consider a nonzero witness at $b\le 2m_\gamma$. The signed reading $U(\alpha)$ on the side with the smaller coefficient is divisible by $M$ in the order, by coprimality and the transfer. Apply the [shifted matrix norm calculation before (7)](the-first-signed-ratio-equal-to-the-width.md#lifting-and-a-norm-bound-for-a-short-reading) directly at $m=m_\gamma$ without averaging. Namely, the multiplication matrix $N_U$ satisfies $`N_U V_m=V_{m+b} C`$, with the columns of $C$ equal to shifts of the signed numerator. Hence $`\|C\|_{\rm F}^2\le mb`$. Put $`G_l=V_lV_l^{\mathsf T}`$. Since $`G_{m+b}^{-1/2}V_{m+b}`$ has orthonormal rows, the squared Frobenius norm of $`G_{m+b}^{-1/2}N_U G_m^{1/2}`$ is at most $mb$. Taking the determinant by the arithmetic-geometric mean inequality gives

~~~math
      \gamma Y\le\ln|N(U(\alpha))|
           \le \frac d2\ln(mb/d)+D^*_{m+b}-D^*_m
           \le \kappa_j Y + bH + o(Y).
~~~

Here $N$ is the field norm. The last step follows from $m/d\ll j^8$ and (4)–(5), irrespective of how short the witness is. This proves (9). In particular on indices where $`e_1=\kappa_j+o(1)`$ and $\rho_j\to1$, the first nonzero ratio at $n$ satisfies $`H r_*(n,1)/Y=1-e_1+o(1)`$ by (6) and then letting $\eta$ decrease to zero.

## How much of the exception can be discarded

Return to $f_j\to0$. Put $W(t)=(1+t)\ln^2(2+t)$. We have both

~~~math
 \begin{aligned}
     \#\{j\le J:j\in\mathcal B_\eta\}&\ll_\eta (\ln J)^2,
     \\ \sum_{j\ge J}\frac{1-\rho_j}{(\ln j) W(T_j)}
                    &\ll\frac1{\ln(2+T_J)} .
 \end{aligned}                                                       \tag{10}
~~~

In particular the part of the degree price in the exceptional set with

~~~math
                u_j\le\frac1{(\ln j) W(T_j)}
~~~

has finite sum, including over **all** choices of first doublings. Indeed $1-\rho_j\ge\eta/(1+\eta)$ on $\mathcal B_\eta$ and (8) also makes the capped widths divided by $n$ summable there under this restriction.

For the first bound, monotonicity of $T_j$ and $T_j\ll\ln j$ imply

~~~math
  \sum_{j_0\le j\le J}(1-\rho_j)
             \le\sum_{j_0\le j\le J}(T_{j+\ell_j}-T_j)
             \ll (\ln J)(T_{J+\ell_J}-T_{j_0}).
~~~

Each individual increment is counted at most $\ell_J$ times. For the tail bound use the exact identity
$`1-\rho_j=\int_{T_j}^{T_{j+\ell_j}} e^{T_j-t}\,dt`$.
For $t\ge T_j$ we have $`e^{T_j-t}/W(T_j)\ll1/W(t)`$ since the quotient $W(t)/W(T_j)$ grows at most polynomially in $t-T_j$. For fixed $t$ use half-open intervals and take the last index $i$ with $T_i\le t$. Every contributing $j$ satisfies $`j\le i<j+\ell_j`$. Thus the sum of $1/\ln j$ over these indices is bounded by an absolute constant. Integrating from $T_J$ to infinity proves the second bound of (10).

## Two counts with the same scalar at every index

The following test uses only finite quantities. Fix a rational $`0<\eta\le1/8`$. At every sufficiently large $j$ put

~~~math
         a_j=\begin{cases}
           0,&\rho_j\ge1/(1+\eta),
           \\ \lceil 2/\rho_j\rceil,&\rho_j<1/(1+\eta).
         \end{cases}
~~~

For $s=\eta,2\eta$ let $R_j(s)$ be the first width $1\le b\le d j^9$ at which

~~~math
             |D_b(x)\cap nD_b(x)|\ \ge\ n^{(a_j+s)d}.                \tag{11}
~~~

Use $d j^9$ if there is no such width. Write $`B_j=R_j(2\eta)-R_j(\eta)`$. This is nonnegative by definition. The comparisons to determine $a_j$ use only ratios of log scores against rationals and hence can be made with integer powers. The threshold in (11) also uses just integer comparisons after clearing denominators.

**Theorem 2.** Under $f_j\to0$, both crossings in (11) occur, and

~~~math
               \boxed{\displaystyle
                      B_j=(\eta+o(1))\frac{d_j\ln n_j}{H}.}           \tag{12}
~~~

The error is uniform, even at an arbitrarily large relative decrease of the score. Without assuming a limiting rate of zero, uniform exponential growth in the original prime problem is equivalent to

~~~math
                    \sum_{j\in K} \frac{B_j}{2^j}<\infty,             \tag{13}
~~~

where $K$ is the set of first doublings. One can also sum over all sufficiently large indices.

To prove (12), take $\gamma=1$ and $\tau=1+a_j+\eta$. We have $1\le\tau\ll j^3$ by the score lower bound, so the wider range of (1) is available. For each of the two counts test the width given by

~~~math
                      c=1+a_j+s-e_\tau
~~~

with an arbitrarily small fixed slack on either side. These points lie inside $[\tau/4,2\tau]$ with room to spare, and the widths are $O(d j^7)$ since $H\gg j^{-3}$. At the displayed point $c\lambda_j$ exceeds $e_\tau$ by a fixed positive margin. Indeed if $a_j=0$ this follows from $c\ge 1/2+\eta-o(1)$ and $\lambda_j\ge1/(1+\eta)-o(1)$. If $`a_j>0`$, then $c\ge 2/\rho_j$ eventually and $`\lambda_j/\rho_j\ge1-O(j^{-4})`$ by (3). Thus both main terms in (1) coincide near each crossing. By monotonicity we get

~~~math
              H R_j(s)/Y=1+a_j+s-e_\tau+o(1).
~~~

The entire determinant contribution cancels on subtracting. This proves (12).

For (13), under failure of uniform growth the [first doubling theorem](a-binary-count-at-the-first-doubling-of-the-relation-length.md#finite-test) gives $f_j\to0$ and divergence of $`\sum_{j\in K}u_j`$. By (12) and $H\le f_j$,

~~~math
            \frac{B_j}{2^j}
                 =(\eta+o(1))\frac{\ln n_j}{t_j}
                              \frac{f_j}{H}\,u_j
                 \ge(\eta/2-o(1))u_j .
~~~

If uniform growth holds, $f_j$ has a positive limit and $`\sum_j u_j<\infty`$ by the same theorem. Then $\rho_j\to1$ and $a_j=0$ eventually. In the proof of (8) the upper witness width $\lceil 50Y/H\rceil$ is eventually at most $n$ and at most $d j^9$, since $u_j\to0$ and $H\ge f_j/2$ eventually. It suffices for both targets. Thus $B_j/n\le R_j(2\eta)/n\ll u_j$ in this case, proving (13).

This compares two counts of the same intersection at each index, including the exceptional indices in (10). It leaves the summability of these width differences open.
