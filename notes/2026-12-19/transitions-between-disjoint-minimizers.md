# Transitions between disjoint minimizers

We bound how close the log count can come to a plateau, even if each successive minimum uses a polynomial disjoint from all the others. Two restrictions are a lower bound on the increase at **every** transition and an upper bound on lattice indices at **all** powers that fit between the two widths. The latter also charges a resultant when disjoint polynomials acquire a common root after powering.

## Growth at every transition

Use the [ordinary minimum and its lift](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths). For a nontorsion algebraic unit $\alpha$ let $L_v(\alpha)$ be the natural log of the number of binary readings on the first $v$ powers. At $n=2^j$ choose any minimizing lift $\alpha$ with

~~~math
        S_j=L_n(\alpha),\qquad s_j=S_j/n,\qquad
        z_j=1-2b_j=\frac{L_{2n}(\alpha)-S_j}{S_j}.
~~~

These are the values at the chosen finite minimizing pair. The counts through twice the chosen width agree with the native ones.

**Theorem 1.** If $s_j\to0$, uniformly over the choices at ties,

~~~math
 \boxed{\displaystyle
       z_j\ge \frac{S_{j+1}-S_j}{S_j}\ge\frac{2-o(1)}j .}              \tag{1}
~~~

Thus $b_j\le 1/2-(1-o(1))/j$. The lower bound on $z_j$ improves the direct individual measure estimate when $s_j\gg(\ln j)^3/j^2$ with ratio tending to infinity. In particular, for every $`k>j`$,

~~~math
                      S_k/S_j\ge(k/j)^{2-o(1)}
~~~

with error tending to zero uniformly as $j\to\infty$, by summing logarithms in (1).

### Deleting a basis before adding two copies

For any algebraic unit of degree $d\le n$ put $S=L_n(\alpha)$. We claim that

~~~math
        L_{2n}(\alpha)-S
           \ge d\ln\!\left(1+\exp\left(-\frac{S}{d\lfloor n/d\rfloor}\right)\right).
                                                                         \tag{2}
~~~

For every distinct reading fix the lexicographically first word representing it, and take the uniform distribution on these representatives. The entropy of the whole word is $S$. Restriction to any set of sites gives the lexicographically first representation of its restricted reading, since an earlier choice could be substituted into the whole word.

Split off $\lfloor n/d\rfloor$ disjoint consecutive blocks of $d$ sites. The sum of the conditional entropies of each block given everything outside that block is at most $S$ by the chain rule and conditioning. Thus some block can be deleted at a loss of at most $S/\lfloor n/d\rfloor$ in the log support. Indeed the entropy of the remaining word equals that of its reading by the representative property.

Use the whole first word and this restricted second word in width $2n$. Their sets of readings are $A,B$ respectively, with the shift by $n$ included in $B$. Here $B$ uses all binary words on the remaining sites. In the integer power basis of $\mathbb Z[\alpha]$ supplied by the deleted $d$ consecutive powers, the full sumset is $`A+B+\{0,1\}^d`$. The basis is unimodular since multiplication by the unit is invertible. Add the half-open unit cube to each of $A$ and $B$, then apply Brunn–Minkowski to their sum. Its volume is exactly the cardinality of the full sumset, giving

~~~math
                e^{L_{2n}(\alpha)/d}\ge |A|^{1/d}+|B|^{1/d}.
~~~

This proves (2). The deletion step recovers the coefficient $\ln 2-o(1)$ per dimension when $S/n\to0$, compared with the [fixed cube correction (4)](../2026-12-18/a-brunn-minkowski-deficit-for-interleaved-binary-powers.md#addition-with-independent-binary-steps).

### The degree forced by a small increase

For any nontorsion unit $\gamma$ of degree $d\le n$ and log Mahler measure $h$, let $P$ be its minimal polynomial. Then

~~~math
   L_n(\gamma)\le nh+\frac d2\ln n-\frac12\ln|\mathop{\mathrm{disc}}P|
                         +\frac d2\ln(e n/d)+d\ln2 .                  \tag{3}
~~~

Indeed thicken each distinct integer remainder in the power basis by a half-open unit cube. The union lies in the image of $[0,2]^n$ under the remainder matrix since its first $d$ columns form the identity. The volume is $2^d$ times the sum of the absolute maximal minors. Their squared sum is the determinant of the row Gram matrix. Evaluating those rows at the conjugates multiplies this determinant by $`|\mathop{\mathrm{disc}}P|`$ via the Vandermonde determinant. Each evaluation row has norm at most $`\sqrt n\max(1,|\sigma\gamma|)^n`$. Hadamard and Cauchy–Schwarz give (3).

To prove (1) it suffices to consider subsequences with $\Delta=S_{j+1}-S_j=O(S_j/j)$. Use a minimizing unit $\gamma$ at $2n$. Its width-$`n`$ log support $U$ belongs to $[S_j,S_{j+1}]$. It has degree $`d<n`$ since $U/n\to0$ gives a binary collision, and $h\to0$ by the [full gcd bound (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). Combining (2) with [the degree-free growth bound (11)](crossing-at-an-ordinary-minimum.md#a-degree-free-lower-bound-on-the-increase-even-near-a-plateau) gives

~~~math
                 \Delta\ge L_{2n}(\gamma)-U
                           \ge\max\{(\ln2-o(1))d,\ nh/2\}.
~~~

In particular $d=O(S_j/j)$ and $nh=o(S_j)$. We have $s_j\gg j^{-3}$ by the minimum comparison. Hence $d\ln(e n/d)=o(S_j)$ by monotonicity in $d$ and $\ln(1/s_j)=O(\ln j)$. Since the discriminant is a nonzero integer, (3) gives $d\ln n\ge(2-o(1))S_j$. Substituting back proves (1), because $\ln n=j\ln2$.

## Power indices across a change of multiplier

Use two minimizing widths $m=2^i$ and $n=2^j$ with $`i<j`$ both sufficiently large. Let $A,B$ be the polynomials at these widths in the [refined support formula (3)](what-one-common-root-forces-at-two-minimizing-widths.md#the-radial-term-in-the-support-count). Assume $s_j\to0$, $i\to\infty$ and $(n/m)s_j=o(1)$. This last condition permits a ratio of widths of order nearly $1/s_j$. Put $Z=b_jS_j$.

Let $f=\deg B$ and $x$ be the indeterminate in the quotient $\mathbb Z[T]/(B)$, represented in its power basis. For every integer $1\le q\le n/m$ let $B_q$ be the minimal polynomial of $x^q$ in this algebra. Its roots are the $q$-th powers of the roots of $B$, with the maximum multiplicity in each fiber. Indeed $B\mid W(T^q)$ exactly when $B_q\mid W$, by the nonzero derivative of the power map at every root. Put $g=\deg B_q$.

Define $I_q$ to be the largest absolute determinant from completing

~~~math
                 1,x^q,\ldots,x^{(g-1)q}
~~~

by $f-g$ columns $x^a$ with $`0\le a<n`$ and $q\nmid a$. In this range $f=o(m)$ by the refined formula, so these columns suffice. Indeed all powers with exponent divisible by $q$ lie in the span of the displayed columns and the first $f$ powers span the whole space. Thus $I_q\ge1$. Each nonzero such determinant is a multiple of

~~~math
            [\,\mathbb Q[x^q]\cap\mathbb Z[x]:\mathbb Z[x^q]\,],
~~~

by completing a basis of the saturated sublattice instead. When $g=f$ this index equals $I_q$.

**Theorem 2.** Uniformly for the indicated powers,

~~~math
       \boxed{\ln I_q\le S_j-S_i+o(Z).}                                \tag{4}
~~~

If $g=f$, the left side may be increased by $f\ln q$. If $C=\gcd(A,B_q)$ contains a nontorsion root, either version holds with the following additional nonnegative terms on the left, for $`R=\mathop{\mathrm{lcm}}(A,B_q)`$,

~~~math
       (L_m[C]-S_i)+(L_m[R]-S_i)
                        +\ln|\mathop{\mathrm{Res}}(A/C,B_q/C)|.         \tag{5}
~~~

Here $L_m[T]$ counts binary remainders on the logarithmic scale. This applies in particular when $A,B$ have disjoint nontorsion parts but a power of a root of $B$ meets $A$. If that happens, $L_m[R]$ bounds the joint log count at the older multiplier and the $q$-th power of the newer one, with both read on the same $m$ input bits. This count agrees with the finite count since $qm\le n$.

### A volume bound for the index

For any monic integral polynomial $P$ of degree $`d>0`$ with unit constant term, use the [radial cost](what-one-common-root-forces-at-two-minimizing-widths.md#the-radial-term-in-the-support-count)

~~~math
  \Phi_v(P)=v h_P+E_P(v)+U_P(v),\qquad
  U_P(v)=\tfrac12\sum_{P(z)=0}\ln^+\!
                   \left(\frac{\min(v,1/|\ln|z||)}{d}\right).
~~~

Here $h_P=\ln M(P)$, $E_P(k)$ is the log volume of $k$ consecutive shifts minus $k h_P$, and the sum counts multiplicities with $1/0=\infty$. Use zero costs for the constant polynomial one.

Write $Y_B=S_j-n h_B$, so $`0<Y_B\ll Z`$, $f\ll Y_B/\ln(1/s_j)$ and $E_B(n)\ll Y_B$ by the refined formula. We have $g\le f=o(m)$ and $h_{B_q}\le q h_B=o(1)$. Also

~~~math
               E_{B_q}(m)\le E_B(2qm)+f h_{B_q}\ll Z
~~~

by [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) with block width $2m$, monotonicity and subadditivity.

For $P=B,B_q$ at width $v=n,m$ respectively, let $K_v(P)$ denote the image of $[0,1]^v$ in the real remainder space in the power basis. Then

~~~math
         \ln\mathop{\mathrm{vol}} K_v(P)=\Phi_v(P)+o(Z).                 \tag{6}
~~~

Indeed the projected volume in [estimate (23)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) has log $U_P(v)+O(d(1+h_P+\ln(1+E_P(v)/d)))$. The change to power coordinates adds $(v-d)h_P+E_P(v-d)$ by [complementary minors (9)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space). All errors are $o(Z)$ since $d=o(Z)$ and $E_P(v)-E_P(v-d)\le(d/v)E_P(v)$ by decreasing increments.

Keep the input positions $0,q,\ldots,(m-1)q$ and the $f-g$ positions attaining $I_q$. This exhibits inside $K_n(B)$ a linear image of $K_m(B_q)\times[0,1]^{f-g}$ with determinant of absolute value $I_q$. For $g=f$, one can instead use all $q$ residue classes of the first $qm$ sites. They give $q$ summands of the same volume $`I_q\mathop{\mathrm{vol}} K_m(B_q)`$ since multiplication by $x$ has absolute determinant one. Brunn–Minkowski gives an extra factor of $q^f$. Thus

~~~math
                 \Phi_m(B_q)+\ln I_q\le S_j+o(Z)                     \tag{7}
~~~

with the stated improvement at full rank, by (6) and the refined formula for $B$. Since $B_q$ has a nontorsion root, $S_i\le L_m[B_q]\le\Phi_m(B_q)+o(Z)$ by minimality and [the cell upper bound (2)](what-one-common-root-forces-at-two-minimizing-widths.md#the-radial-term-in-the-support-count). This proves (4).

### Charging the unmatched resultant

We justify the earlier degree and excess bounds on the same scale $Z$ even for this wider range of $m$. Put $Y_A=S_i-m h_A$ and $a=n/m$. Testing $A$ at $n$ and $B$ at $m$ gives

~~~math
 \begin{aligned}
    S_j&\le a S_i-[a-1-o(1)(1+\ln a)]Y_A,
    \\ S_i&\le S_j/a+(1-1/a)Y_B+o(Y_B).
 \end{aligned}
~~~

For the first estimate the [additive width bound (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
       E_A(n)-E_A(m)\ll d_A+
                 (E_A(m)+d_A)(1+\ln a)/\ln(m/d_A),
~~~

with $d_A=\deg A=o(Y_A)$ and $E_A(m)=O(Y_A)$ by the refined formula. Also $U_A(n)-U_A(m)\le(d_A/2)\ln a$. The cell error $O(d_A(1+\ln(1+E_A(n)/d_A)))$ is $o(Y_A)(1+\ln a)$ by these bounds. For the second estimate use monotonicity at the shorter width and $f=o(m)$. Elimination gives $Y_A\le(1+o(1))Y_B$ since $(1+\ln a)/(a-1)$ stays bounded.

Apply the [shift volume inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) at common width $m$ to $A,B_q$. Their degrees sum to $o(Z)$ and $o(m)$ and their log measures tend to zero. As in the [comparison of two costs](what-one-common-root-forces-at-two-minimizing-widths.md#comparing-the-two-widths), this gives

~~~math
  \Phi_m(C)+\Phi_m(R)+\ln|\mathop{\mathrm{Res}}(A/C,B_q/C)|
                  \le \Phi_m(A)+\Phi_m(B_q)+o(Z).
~~~

In detail the shift inequality first gives $E_C(m-d_C)+E_R(m-d_R)=O(Z)$ after subtracting the linear terms, where $d_C,d_R$ are the two degrees. One may then use the common shift count $m$ at cost $o(Z)$ by decreasing increments. Common denominators in the radial terms cost $O(d_A+g)$ and give equality of their sums by root multiplicities. Thus (7) and $\Phi_m(A)=S_i+o(Z)$ prove the claim (5) using the cell estimate for $C,R$. Both remainder counts are at least $S_i$ because both have a nontorsion root.

## Consequences near a plateau

Suppose $S_j=(1+o(1))S_i$ along a sequence of pairs of widths as above. Then the condition $(n/m)s_j=o(1)$ is automatic, since the expression is $(S_j/S_i)s_i$. Every $I_q$ has log $o(S_i)$, and in every case of a common nontorsion root in (5) the log resultant and both excesses there are $o(S_i)$ simultaneously.

Moreover, for **every** $q\le n/m$ the power map is injective on the distinct nontorsion roots of $B$. Otherwise take two distinct such roots $v,w$ with $v^q=w^q=y$. The two independent sets of $m$ bits at positions $qk,qk+1$ for $`0\le k<m`$ give the two readings

~~~math
                          U(y)+v V(y),\qquad U(y)+w V(y).
~~~

These recover both length-$`m`$ readings $U(y),V(y)$, each with at least $\exp S_i$ possible values by minimality. Thus $L_n[B]\ge2S_i$, whereas $L_n[B]\le S_j+o(Z)$ by the refined formula and the cell bound. This same argument works whenever $S_j\le(2-\epsilon)S_i$ for a fixed $`\epsilon>0`$.

Here is a further restriction involving only the actual minimizing unit $\beta$ at the later width. Let $d=\deg\beta$. If $1\le q\le n/m$ then $\deg(\beta^q)=d$ by this injectivity, since $B(\beta)=0$. Let $P_q$ be its minimal polynomial. Write $\Delta=S_j-S_i$ and $t=j-i$. Applying (2) at each width $m,2m,\ldots,n/2$ at the **same** $\beta$ gives

~~~math
            d\le\frac{\Delta}{t(\ln2-o(1))},\qquad
            \ln M(\beta)\le\frac{4\Delta}{n}.                          \tag{8}
~~~

Indeed $`d<m`$ by $L_m(\beta)/m\le S_j/m=o(1)$, every rate here tends to zero uniformly and $L_m(\beta)\ge S_i$. For the measure bound use the degree-free increase at width $n/2$. Thus $m\ln M(\beta^q)\le4\Delta$. In particular (3) gives

~~~math
               \ln|\mathop{\mathrm{disc}}P_q|
                \le d\ln m-2S_i+8\Delta+d\ln(e m/d)+2d\ln2 .
~~~

Under the standing assumption $\Delta=o(S_i)$, if $\Delta\ln(1/s_i)=o(t S_i)$, then $d\ln(e m/d)=o(S_i)$ by (8) and monotonicity. Hence

~~~math
      \boxed{\displaystyle
        \ln\frac{d^d}{|\mathop{\mathrm{disc}}P_q|}
                           \ge(2-o(1))S_i\qquad(1\le q\le n/m).}        \tag{9}
~~~

No choice of a favorable power is needed. This applies for instance on a sequence with $\Delta/S_i=O(t/j)$, since $s_i\gg i^{-3}$. Near a small value of $z_i$, the [later-width estimate (13)](crossing-at-an-ordinary-minimum.md#a-large-loss-constrains-every-subsequent-minimizing-choice) supplies $S_j/S_i\le 1+(2^{t+1}-1) z_i$ for every subsequent choice, including every disjoint sequence of minimizing polynomials.

These tests restrict near-maximal losses and the possible powered intersections at changes of minimizer. They do not exclude recurrent losses bounded away from both zero and $1/2$.
