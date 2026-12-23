# From one small doubling to every near-minimizer

We prove a consequence of a bound at the scale in the [local growth theorem](the-local-growth-profile-at-minima-of-ordinary-subset-sums.md#the-two-bounds). The hypothesis here concerns all bit lengths. It is enough to control the **smallest** doubling in the allowed window. The conclusion bounds the **largest** doubling at the same scale. At the threshold we obtain simultaneous asymptotics along a set of dyadic exponents of density one, with many distinct fields of comparable degrees inside one factor of two in length.

## The bound

At each integer $n\ge16$, take $n$-bit primes and multipliers of order at least $n$. Let $A$ be the distinct ordinary binary sums on the first $n$ powers, $`C_n`$ the least possible size, and $`s_n=(\ln C_n)/n`$. Put

~~~math
 \begin{gathered}
   a=\lceil\log_2 n\rceil,\qquad b=\lceil\log_2 a\rceil,\qquad
   \mathcal U_n=\{(p,x): |A|^{ab}\le C_n^{ab+1}\},
   \\ K=\ln(|A+A|/|A|),\qquad J=\ln n,\quad \ell=\ln J,\qquad
   L_n=(\ell/J)^3,\quad B_n=nL_n/J^2 .
 \end{gathered}
~~~

Take $`K_n^-`$ and $`K_n^+`$ to be the minimum and maximum of $K$ over $`\mathcal U_n`$. Write

~~~math
         M=\limsup_n K_n^-/B_n,\qquad
         C=\limsup_n s_n/L_n,\qquad c_*=9/4,\qquad M_*=6c_*\ln2.
~~~

**Theorem.** Suppose uniform exponential growth fails and $`M<\infty`$. Then

~~~math
 \boxed{\displaystyle
       c_*\le C\le\frac{M}{6\ln2},\qquad
       \limsup_n\frac{K_n^+}{B_n}
             \le M(C/c_*)^{1/3}.}                                   \tag{1}
~~~

If $`M=M_*`$, we have $`s_n\sim c_* L_n`$ on the full tail. For a set of integers $j$ of natural density one, **simultaneously for all** $2^j\le n\le2^{j+1}$, every input in $`\mathcal U_n`$ satisfies

~~~math
   K\sim M_*B_n,\quad d\sim 6c_* B_n,\qquad
                 H=s_n-(3+o(1))s_n/J .                              \tag{2}
~~~

Here $d,H$ are the degree and log Mahler measure of the lift constructed below. The section on equality gives the corresponding growth of the minimum on each interval. The theorem gives necessary conditions at equality. Whether any sequence can satisfy them remains open.

## One choice at every length

Work under the two hypotheses. We have $`s_n\to0`$ and $`s_n\ge(c_*-o(1))L_n`$ by [the minimum comparison](doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum), applied at all integer lengths. Choose the input realizing $`K_n^-`$. Its normalized log count is at most $`(1+\epsilon_n)s_n`$ with $`\epsilon_n=1/(ab)\ll 1/(J\ell)`$. Since $`K_n^-=O(B_n)`$, the same lifting argument there gives a unit of degree $`d=O(B_n)`$ with log measure $H$ and log binary counts $`S_m`$ satisfying

~~~math
        H\le S_n/n\le(1+\epsilon_n)s_n,\qquad
                   s_m\le S_m/m\quad (n/\sqrt J\le m\le n).
~~~

Both counts at $n$ lift exactly. These statements use $d\ln(2d)=o(n/\sqrt J)$ and prime realization. We also have $`K_n^-\ge(\ln2-o(1))d`$ by [deleting one consecutive basis](the-local-growth-profile-at-minima-of-ordinary-subset-sums.md#comparing-one-input-at-nearby-lengths).

Put $`X=S_n-nH`$. The [volume and preservation bounds](doubling-near-the-smallest-ordinary-binary-count.md#comparing-consecutive-lengths) give

~~~math
 \begin{aligned}
       0\le X &\le\tfrac12 dJ+O(d\ln(\mathrm e n/d))
                    \le\frac{K_n^- J}{2\ln2}+o(B_nJ),
       \\ S_m&\le mH+X+d\ln64.
 \end{aligned}
~~~

The error in the first line is uniform since $`d\le O(B_n)`$ and $`\ln(n/B_n)=O(\ell)`$. Consequently

~~~math
      s_m-s_n\le \epsilon_n s_n
             +\left(\frac nm-1\right)\frac Xn+O(d/m).              \tag{3}
~~~

For clarity, the freedom $`\epsilon_n`$ cannot simply be summed at consecutive dyadic lengths. Restrict first to $n=2^j$, with $`m=2^{j-\lfloor(\log_2 j)/2\rfloor}`$. The same realization applies since $m\ge n/\sqrt j$ and $d\ln(2d)=o(n/\sqrt j)$. Inequality (3) gives the [growing-step estimate (10)](doubling-near-the-smallest-ordinary-binary-count.md#handling-the-freedom-in-the-first-count) with additive error $O((\ln j)^3/j^{7/2})$. The summation there, first with these steps and then with $m=n/2$, gives $`s_{2^j}=O(L_{2^j})`$. For any intermediate length use (3) from the next power of two. This proves $`s_n=O(L_n)`$ everywhere and $`\epsilon_n s_n=o(L_n/J)`$.

For $n/2\le m\le n$ we therefore have

~~~math
        s_m-s_n\le
          \left(\frac nm-1\right)
               \frac{K_n^-}{2B_n\ln2}\frac{L_n}J+o(L_n/J).          \tag{4}
~~~

Partition $[m,n]$ at the nearest integers to $m(n/m)^{i/h}$ for $0\le i\le h$ with fixed integer $h$. Sum (4) and then let $h\to\infty$. The main coefficient uses $h((n/m)^{1/h}-1)\to\ln(n/m)$ uniformly over $1\le n/m\le2$. Thus, with $`A_0=M/(2\ln2)`$,

~~~math
          s_m-s_n\le\big(A_0\ln(n/m)+o(1)\big)L_n/J.                \tag{5}
~~~

Summing (5) from $n$ through its successive doublings to infinity gives $`s_n\le(A_0/3+o(1))L_n`$ since $`s_n\to0`$ and
$`\sum_{i\ge1} L_{2^i n}/\ln(2^i n)\sim L_n/(3\ln2)`$. This proves the first part of (1).

## All choices at each length

By iterating (5) we get $`s_v\ge s_n-O(L_n\ell/J)`$ whenever $n\le v\le n J^7$. Every nontorsion unit of degree at most $n$ has log measure at least $`s_n-O(L_n\ell/J)`$. Indeed for a putative smaller measure test it at $v=\lceil nJ^6\rceil$ by prime realization. Norm packing costs $`O(J^{-5})=o(L_n/J)`$ in the normalized count.

Take any input in $`\mathcal U_n`$. The [one-in-sixty-eight theorem](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives a nontorsion unit with degree $`d=O(nL_n)`$, log measure $`H\le S_n/n`$ and

~~~math
   H=s_n+O(L_n\ell/J)\sim s_n,\qquad
         d\ln n=o(n),\qquad X=S_n-nH=o(nH).
~~~

Here $`S_v`$ again denotes the log count at the unit. The bound $2nH+d\ln(4n)=o(n)$ proves exact transfer of binary and ternary counts to the original prime through length $2n$. We can also realize the unit at every length between $n$ and $2n$.

Use the gcd of the greatest-rank minimizing lattice at threshold $\ln\sqrt2$ in the kernel of evaluation at the unit. In the native kernel the minimizing sublattice consists of polynomial multiples of the minimal polynomial, so the gcd contains it. The [native comparison (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) bounds the log measure of this gcd by $`S_n/n`$. A second nontorsion factor would have degree at most $n$ and log measure at least $`(1-o(1))s_n`$, which is impossible. Thus the native gcd has log measure exactly $H$.

For each fixed $`1<t\le2`$, at $v=\lfloor tn\rfloor$ we have

~~~math
                         S_v\le vH+X+o(X).                           \tag{6}
~~~

Indeed the [native projected volume bounds (4)–(5) and (22)–(23)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) bound the change in log projected volume above by $O(f(1+\ln(1+X/f)))=o(X)$ for gcd degree $`f\ll X/\ln(1/s_n)`$. The shift determinant excess is $O(X)$ at $n$ and increases by $o(X)$ up to $2n$ by the [angular comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error), since $n/f\to\infty$. These are the same estimates giving the two-block bound, with the later width $v$.

By (5) with endpoints $n,v$, and (6),

~~~math
       (1-1/t+o(1)) X/n \le (A_0\ln t+o(1))L_n/J .
~~~

Let $t\downarrow1$ after the limit in $n$. We get

~~~math
                         X\le(A_0+o(1)) n L_n/J .                    \tag{7}
~~~

The [fourth-root lower bound (2)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) gives $`X\ge(1/2-o(1))d Z_n\ln Z_n`$ with $`Z_n=(9/(4s_n))^{1/3}`$. To see it applies, use it first at the least multiple $kn$ reaching the required width. With $Y=dH^{-1/3}\ln(1/H)$ we have $knH\le nH+O(Y)$ and $`Y\ll S_{kn}-knH\le kX=o(knH)`$ by concatenation. Thus $Y=o(nH)$ and $k=1$ eventually.

Since $`s_n=O(L_n)`$ we have $`Z_n\ln Z_n\ge((c_*/C)^{1/3}-o(1))J`$. This gives $`d=O(B_n)`$ from (7). The [shorter width estimate](binary-doubling-before-the-fifth-logarithmic-power.md) now gives $K=(\ln2+o(1))d$ since $H\ln d\to0$ and $n/d\gg J^5/\ell^3$. Substitution proves the second part of (1).

## Equality forces many different lifts

Suppose $`M=M_*`$, so $`A_0=3c_*`$ and $`s_n\sim c_* L_n`$. We claim that, on a set of $j$ of natural density one, uniformly for $2^j\le m\le n\le2^{j+1}$,

~~~math
                s_m-s_n=\big(A_0\ln(n/m)+o(1)\big)L_n/J.           \tag{8}
~~~

First use the two endpoints only. For $`r\le j<2r`$ the upper bounds in (5) at the endpoints sum to

~~~math
    (A_0/3)(L_{2^r}-L_{2^{2r}})+o(L_{2^r})
                        =s_{2^r}-s_{2^{2r}}+o(L_{2^r}).
~~~

For any fixed $\delta>0$ a shortfall of $\delta$ in the coefficient of $`L_n/J`$ costs at least a constant times $`\delta L_{2^r}/r`$. Thus only $o(r)$ of these intervals can have such a shortfall. Summing over dyadic ranges of $j$ gives density zero. Letting $\delta$ tend to zero by a diagonal selection proves (8) for the endpoints on a set of density one. In detail, take nested exceptional sets corresponding to shortfalls $1/k$. Use threshold $1/k$ only after a cutoff beyond which its exceptional proportion up to any index is at most $1/k$. Earlier discarded indices then belong to the current exceptional set as well.

On one such interval split the endpoint difference at arbitrary $m,n$. Use (5) on the two outside pieces and subtract from the endpoint equality. Since $`L_v/\ln v\sim L_n/J`$ uniformly over the interval, this gives the lower estimate in (8). The upper estimate is (5).

Require also that the preceding interval satisfies (8), which still leaves density one. For any fixed $`0<h<\ln2`$ and any length $n$ in the current interval, use $m=\lceil e^{-h}n\rceil$ in (8), splitting at $2^j$ if needed. Comparing with (4) gives uniformly

~~~math
              K_n^-/B_n\ge 2(\ln2)A_0\frac{h}{e^h-1}-o(1).
~~~

Taking $h\downarrow0$ and using (1) proves the first claim of (2) for all inputs in all these windows. The degree asymptotic follows from the shorter width estimate. The lower bound $X\ge(1/2-o(1))dJ$ and (7) give $`X\sim3n s_n/J`$, hence the log measure in (2).

For each fixed positive integer $h$, take the grid $`n_i=\lfloor t_i2^j\rfloor`$ with $`t_i=1+i/h`$ for $0\le i\le h$. For large $j$ in the density-one set, consecutive log measures are strictly decreasing for **any** choices from the respective windows, since their corrections $`3s_n/J`$ differ by $`o(L_n/J)`$ and the leading difference in (8) is positive. The degrees are asymptotically proportional to $`t_i`$. We may take $h\to\infty$ so slowly that the errors in the coefficients of (2) and (8) are $o(1/h)$. This gives a growing family with all degrees in a factor $2+o(1)$. All these lifts are reduced since passing to the class product at the same log measure would reduce $d$ by at least half. Indeed its upper volume estimate would give excess at most $(1/4+o(1))dJ$ in place of $(1/2+o(1))dJ$, contradicting the tolerance $`o(L_n/J)`$ by prime realization. Here one may use $d'\le d/2$ and monotonicity of $u\ln(\mathrm e n/u)$ in the error of the [volume bound (7)](doubling-near-the-smallest-ordinary-binary-count.md#comparing-consecutive-lengths).

These are therefore families in the [mixed resultant theorem](mixed-resultants-of-ordinary-minima-at-the-leading-rate.md#the-required-mixed-resultants) with $Z=J/\ell$ evaluated at the beginning of the interval. Distinct heights give distinct fields by the [common-field restriction](mixed-resultants-of-ordinary-minima-at-the-leading-rate.md#powers-twists-and-common-fields). The degree ratios here stay bounded even as the family grows.

## Two almost equal counts at one original bit length

Still under failure and $`M<\infty`$, there are arbitrarily large $n$ with two inputs at $n$-bit primes, possibly different primes, such that

~~~math
      |A|=C_n,\qquad |A'|^2\le 2 C_n^2,\qquad
      \ln Y_n\ge 2\ln C_n-O(n L_n/J).
~~~

Here $`Y_n`$ is the number of pairs obtained by reading the **same word** at the two inputs. Their lifts have different log measures and generate different fields. At $`M=M_*`$ the error improves to $`o(n L_n/J)`$ on a sequence of such pairs, and the number of distinct lengths giving these pairs in a density-one dyadic interval tends to infinity.

To prove this, choose an exact minimizer and its lift at each large length. Its log measure is positive and tends to zero, so there are infinitely many strict decreases between consecutive lengths $l,l+1$. For each such pair we can realize either unit at both lengths by the degree bound above, prime realization and the norm comparison. Both native log counts thus dominate the appropriate minima. As in [the consecutive comparison (8)](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-first-different-line), the sum of the two log gaps from using the opposite lift is at most $\ln2$. This proves the first two assertions at $n=l$ or $l+1$. The inputs belong to $`\mathcal U_n`$ since $`\ln C_n/(ab)\to\infty`$.

The two log measures $H,H'$ are each $`s_n+O(L_n/J)`$ by (7). For the two distinct polynomials $P,Q$ the joint reading is the remainder modulo $PQ$. The [rank bound (1)](partitioning-binary-positions-for-an-arbitrary-recurrence.md#results) gives $`\ln Y_n\ge n(H+H')`$. The lines of the roots modulo torsion are distinct. Otherwise the [class product and Bézout argument](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-first-different-line) produces a unit of degree at most $n$ and log measure at most $\max(H,H')/2$ since the measures differ. This contradicts the lower bound through degree $n$ above. Equality of fields of degree $d$ would now contradict the [product of heights inequality (3)](../2026-12-22/no-short-relations-between-distinct-lines-of-small-measure.md#passing-to-the-reduced-degree), since $d\to\infty$ and $HH'/d\ll1/d$.

At equality use the grid in the preceding section. Each grid interval contains a strict decrease at consecutive lengths, and each selected length can arise from at most two of those decreases. Both lifts are reduced and satisfy (2), so the [joint reading asymptotic (2)](joint-readings-and-fixed-powers-at-the-leading-rate.md#the-two-conclusions) at power one gives
$`\ln Y_n=\ln|A|+\ln|A'|+o(n L_n/J)`$ uniformly. In this last case the mutual information between the two readings of independent fair bits is also $`o(n L_n/J)`$.
