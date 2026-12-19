# Radial widths and all powers of a minimizing digit set

In the [single-doubling test](one-sumset-doubling-at-the-near-maximal-minimum.md#finite-experiment), a potential obstruction is a degree reduction of two at an even composite power. The field norm then supplies a competitor of half the degree but potentially **the same** log Mahler measure. We exclude this case by keeping track of how far each conjugate lies from the unit circle in both digit counts.

## No loss at any power

Put $n=2^j$, $q=\lceil\sqrt n\rceil$, $v=\tfrac12\ln n$. Use either prime range of the [four experiments](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#four-finite-experiments), minimizing **the size of the support** $B$ of the first $n$ powers with digits $0,\ldots,q-1$. Take any minimizing pair and its [lift](one-sumset-doubling-at-the-near-maximal-minimum.md#the-dimension-at-the-selected-pair) to a nontorsion algebraic unit $\alpha$ with degree $d$ and log Mahler measure $H$. Set $R=n/d$.

**Theorem.** At every sufficiently large $j$, for every minimizing pair,

~~~math
         \boxed{\displaystyle
                \mathbb Q(\alpha^m)=\mathbb Q(\alpha)
                               \quad\text{for every integer }m\ge1 .}  \tag{1}
~~~

Equivalently no quotient of distinct conjugates is a root of unity. There is no restriction on the size or prime factors of $m$, and no lower bound on $d$ in terms of $n$. More generally, the norm to every proper subfield is a root of unity, as proved in (7) below.

For any unit $\gamma$ of degree $e\le n$ set

~~~math
       a_z=|\ln|z||,\qquad L_z=\min(n,1/a_z),\qquad
       U(\gamma)=\sum_z\ln^+(L_z/e),
~~~

over its conjugates, with $1/0=+\infty$ and $\ln^+ x=\max(0,\ln x)$. Write $H_\gamma=\ln M(\gamma)$ and $P_\gamma$ for its minimal polynomial. Note that

~~~math
        U(\gamma)\ge e\ln\frac{1}{e/n+2H_\gamma} .                    \tag{2}
~~~

Indeed each summand is at least $-\ln(e/n+e a_z)$ and $\sum_z a_z=2H_\gamma$. Use Jensen's inequality.

## Comparing radial widths at different degrees

For this section only assume $\ln |B|\le\eta n$ for a sufficiently small absolute $\eta>0$. Let

~~~math
    \Psi=\min\{R^{1/4}(\ln R)^{3/4},\ H^{-1/3}\ln(1/H)\}.
~~~

For every nontorsion algebraic unit $\beta$ of degree $e\le d$ and $H_\beta\le 0.3$, the following necessary inequality holds under the hypotheses above, with absolute $c,C>0$,

~~~math
 \boxed{\begin{aligned}
      &n(H-H_\beta)+v(d-2e)+U(\alpha)+c d\Psi
           +\tfrac e2\ln(n/e)+\tfrac12\ln|\mathrm{disc}(P_\beta)|
      \\ &\hspace{25mm}\le U(\beta)+\tfrac e2\ln(1+U(\beta)/e)+Cd .
 \end{aligned}}                                                       \tag{3}
~~~

In particular for each $\epsilon>0$ the right side is at most $(1+\epsilon)U(\beta)+O_\epsilon(d)$. No field relation is required for (3).

Write $S_b(\gamma)$ for the log support with digits from zero through $b-1$ at $\gamma$ in width $n$. By the transfer at the winning pair we have $S_q(\alpha)=\ln|B|$. Also $R\gg\ln n$, and $H$ can be made sufficiently small by the choice of $\eta$. Indeed the [dimension and pivot bounds](one-sumset-doubling-at-the-near-maximal-minimum.md#the-dimension-at-the-selected-pair) give $B_v(n)\ge nH+(v-H)d$, and [the estimate (10)](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#keeping-the-intermediate-dimension-in-four-estimates) with $l=10\ln j$ gives $B_v(n)\le (1+o(1))\ln|B|+o(n)$ since $k_{v/2}\le2B_v(n)/v$.

For a lower bound multiply the original binary words at $\alpha$ by $\lfloor q/2\rfloor$ and insert arbitrary digits below that integer on the first $d$ sites. Reduction modulo this integer in the power basis recovers all inserted digits, then the original binary value. Hence by [the binary lower bound (5) with all radial widths](a-uniform-cover-by-one-binary-progression-in-every-ideal-quotient.md#preserving-volume-and-earlier-counts-together),

~~~math
       S_q(\alpha)\ge S_2(\alpha)+d\ln\lfloor q/2\rfloor
                \ge nH+vd+U(\alpha)+c d\Psi-O(d).                     \tag{4}
~~~

The cited estimate for a single central cardinality applies since the unrestricted binary support contains that layer. All constants are absolute for $H$ sufficiently small and $R$ sufficiently large.

### Upper bound grouped by radial width

For $\beta$ the volume comparison gives

~~~math
 \begin{aligned}
     S_q(\beta)\le{}& nH_\beta+ve+\tfrac e2\ln e
                -\tfrac12\ln|\mathrm{disc}(P_\beta)|
         \\ &+U(\beta)+\tfrac e2\ln(1+U(\beta)/e)+O(e).
 \end{aligned} \tag{5}
~~~

Here is a direct proof. Use the matrix with entries $z^i$ over all conjugates $z$ and columns $0\le i<n$. In the power basis every output can be thickened by a half-open unit cell using the first $e$ columns. Their translates are disjoint and lie in a translate of the image of a cube of side $q$. By the [zonotope volume argument](a-uniform-cover-by-one-binary-progression-in-every-ideal-quotient.md#a-smaller-number-of-translates-using-the-discriminant), the count is bounded by $q^e$ times the sum of absolute maximal minors of this evaluation matrix divided by $|\mathrm{disc}(P_\beta)|^{1/2}$. This last factor is the determinant modulus of the change from real power-basis rows to all complex embedding rows.

Group the rows by the two cases $|z|>1$, $|z|\le1$ and the integer $b=\lfloor \ln^+(L_z/e)\rfloor$. For a group of size $a$ set $W=e\exp(b+1)$, so that $L_z\le W$ for every row there. After removing the factor $\max(1,|z|)^n$ from each row, every entry in column $i$ has modulus at most

~~~math
                   \exp(1-u_i/W),
        \qquad u_i=n-1-i\text{ or } i
~~~

respectively. This follows from $a_z\ge1/W$ when $L_z<n$, and $u_i\le W$ otherwise. Hadamard's inequality on columns bounds the sum of absolute minors of size $a$ on this row group by

~~~math
           a^{a/2}\frac{1}{a!}
                 \left(\sum_{i\lt n}\exp(1-u_i/W)\right)^a
                       \le (C W/\sqrt a)^a .
~~~

Expand the full minors by the row groups. Taking absolute values and allowing the column choices in different groups to overlap bounds the total by the product of the separate sums, times $\exp(nH_\beta)$. Now

~~~math
    \sum_g a_g\ln(W_g/\sqrt{a_g})
       \le \tfrac e2\ln e+U(\beta)+e+
                    \tfrac12\sum_g a_g\ln(e/a_g).
~~~

The probabilities $a_g/e$ on two copies of the nonnegative integers have mean index at most $U(\beta)/e$. Their entropy is at most $\ln(1+U(\beta)/e)+O(1)$ by nonnegative relative entropy against equal copies of the geometric distribution with that mean. At zero mean only the index zero occurs. This proves (5), since $\ln q=v+O(1)$.

The unit $\beta$ is available as a trial via [the large-prime reduction](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#transporting-a-low-cost-to-the-next-prime-range). Thus $S_q(\alpha)\le S_q(\beta)$, since reduction can only identify more outputs. Combining (4) and (5) proves (3).

## A uniform estimate at the determinant threshold

To prove (1) without a smallness hypothesis on the rate we replace (4) by

~~~math
         S_q(\alpha)\ge nH+vd+\tfrac12 U(\alpha)-O(d).                \tag{6}
~~~

We use the unconditional bounds $H<0.3$, $R\gg\ln n$ at a selected pair.

By the [digit-support lower bound (3)](the-nontorsion-factor-at-all-near-maximal-winners.md#the-lower-bound-for-digit-support), $S_q(\alpha)\ge B_v(n)-O(d)$ in the native reading. We recall the argument for taking a plateau **before** the given width. For all widths $w$ between $n/2$ and $n$, the codimension $k_v(w)$ is at most $5d$. Indeed the same comparison with the fitting shifts of $P_\alpha$ gives

~~~math
          wH+(v-H)k_v(w)\le B_v(w)\le wH+2vd .
~~~

The first inequality uses the native kernel and successive pivots, the second the complementary Vandermonde determinant and $\ln w\le2v$. Thus the minimizing lattices are nonzero. Their codimensions decrease weakly by nesting both translates. Among the last $5d+2$ widths some pair has the same codimension $D$, with first width $w=n-O(d)$. The [consecutive shifts argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) gives a primitive degree-$`D`$ multiple $F$ of $P_\alpha$ whose fitting shifts form a basis of the minimizing lattice at $w$. Saturation holds in the torsion-free reading. Both endpoints are used. Since $B_v(w)\le B_v(n)<0.21n$, Jensen gives $H_F=\ln M(F)<0.3$ for large $n$. Thus $F$ is monic after sign choice with unit constant coefficient. In particular $d\le D\le 5d$.

Let $T$ denote multiplication by the variable in its real power basis modulo $F$. The squared volume of the fitting shifts is the determinant of the Gram matrix of the first $w$ power columns in this basis. Indeed the two row lattices are primitive and orthogonally complementary, since the powers start with the identity and the shifts have a unit minor. Use just $m=\lfloor w/D\rfloor$ complete blocks. Then

~~~math
       B_v(n)\ge vD+\tfrac12\ln\det
               \left(\sum_{i=0}^{m-1}T^{iD}(T^{iD})^*\right)
          \ge vD+\tfrac12\sum_{F(z)=0}
                        \ln\left(\sum_{i=0}^{m-1}|z|^{2iD}\right).
~~~

For the last inequality put $T$ in complex upper triangular Schur form. In the Cauchy–Binet expansion keep all choices of one column of each index $1,\ldots,D$, independently choosing the block of that column. The resulting matrix in index order is triangular. This allows repeated roots.

Extract the largest term from each geometric sum. These terms contribute $(m-1)D H_F\ge nH-O(d)$ after the factor $1/2$. The remaining sum is at least a constant times $\max(1,\min(n,1/a_z)/D)$, by counting the terms with $2iD a_z\le1$, including $i=0$. Keeping just the conjugates of $\alpha$ and using $D\le5d$ proves (6).

## The norm to every proper subfield

We prove a stronger conclusion. Put $K=\mathbb Q(\alpha)$. For **every** proper subfield $E$ of $K$,

~~~math
                 \boxed{\displaystyle
                     N_{K/E}(\alpha)\text{ is a root of unity}.}       \tag{7}
~~~

Suppose instead that $\beta=N_{K/E}(\alpha)$ is nontorsion. Put $a=[E:\mathbb Q]$, $r=[K:E]\ge2$, $e=[\mathbb Q(\beta):\mathbb Q]\le a$ and $f=a/e$. Each embedding of $E$ has a fiber of $r$ conjugates of $\alpha$. For a fiber let $t_i=\ln|z_i|$ for these conjugates and put

~~~math
       s=\sum_i t_i,\qquad
       b=\frac{\sum_i |t_i|-|s|}{2}.
~~~

Thus $s$ is the signed logarithmic radius of the image of $\beta$, and $b$ is the smaller of the total positive and total negative magnitudes. Summing over all fibers gives

~~~math
                   \sum b=H-fH_\beta .
~~~

In particular $H_\beta\le H<0.3$. Each $|t_i|$ is at most $|s|+b$. Put $w(u)=\ln^+(\min(n,1/u)/d)$ for $u\ge0$. Then

~~~math
                     w(|s|)\le w(|t_i|)+\ln(1+nb).
~~~

Indeed $\max(1/n,|t_i|)\le(1+nb)\max(1/n,|s|)$, and taking the positive part of a log preserves this bound. Average over the fiber. Changing the denominator in $w$ from $d$ to $e$ costs at most $\ln(d/e)$. Since each image of $\beta$ occurs $f$ times, we obtain

~~~math
 \begin{aligned}
        U(\beta)
          &\le (e/d)U(\alpha)+e\ln(d/e)+f^{-1}\sum\ln(1+nb)
          \\ &\le (e/d)U(\alpha)+e\ln(d/e)+n(H-H_\beta).
 \end{aligned}                                                        \tag{8}
~~~

The last term accounts for arbitrarily close cancellation, even for a fiber whose product has modulus one.

Compare (6) and (5) using the trial at $\beta$. Drop the nonnegative discriminant term and use (8), $e\le d/2$ and $U(\beta)/e\le\ln(n/e)$. We get

~~~math
             v(d-2e)+\tfrac e2\ln(n/e)
                 \le \tfrac e2\ln(1+\ln(n/e))+O(d).
~~~

Here $e\ln(d/e)\le d/\mathrm e$. This is impossible. For $e\ge d/4$ the second term on the left alone dominates, since $n/d\to\infty$. For $e<d/4$ the first term is at least $vd/2$, while the right side is $o(vd)$. This proves (7).

If $E=\mathbb Q(\alpha^m)$ were proper, then with $r=[K:E]$ we would have $N_{K/E}(\alpha)^m=\alpha^{mr}$, which is nontorsion. This proves (1). In particular, if $P_\alpha$ is reciprocal, the involution taking $\alpha$ to $\alpha^{-1}$ is the only nonidentity automorphism of order two of $K$. Any such automorphism $\sigma$ gives $\sigma(\alpha)\alpha$ a root of unity by (7), so (1) identifies $\sigma(\alpha)$ with the conjugate $\alpha^{-1}$.

Both (7) and the exclusion of all torsion quotients apply to the actual support selection in the finite test. They leave open the summability of its doubling costs.
