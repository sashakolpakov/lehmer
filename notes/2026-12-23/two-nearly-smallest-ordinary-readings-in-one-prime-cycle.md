# Two nearly smallest ordinary readings in one prime cycle

A change of minimizing polynomial forces two different multipliers at **the same prime**. The window in cardinality is an absolute factor. This works however slowly the minimum rate tends to zero, including the case of arbitrarily long waits between changes. No bound on doubling is assumed.

## A test using only ordinary subset sums

For an integer $m$ put $N=m^3$. Use all $N$-bit primes and all multipliers of order at least $N$. For a binary word $w$ of length $j$ write

~~~math
       R_x(w)=\sum_{i=0}^{j-1} w_i x^i\bmod p,\qquad
       A_j(x)=\{R_x(w): w\in\{0,1\}^j\},\quad
       D_m=\min_{p,x}|A_m(x)|.
~~~

The word in the minimum has length $m$, **shorter** than the bit length. Put $`s=(\ln D_m)/m`$. For two multipliers at one prime write

~~~math
       Y_m(x,y)=\#\{(R_x(w),R_y(w)): w\in\{0,1\}^m\}.
~~~

**Theorem.** Suppose uniform exponential growth fails for ordinary sums at the full bit length. Then $s\to0$. For arbitrarily large $m$, at each of at least $2^{N-O(m^2\ln m)}$ distinct primes there are multipliers $x,y$ as above with

~~~math
 \boxed{\begin{gathered}
       |A_m(x)|=D_m,\qquad |A_m(y)|^2\le 2D_m^2,\qquad
       Y_m(x,y)=D_m^{2+o(1)},
       \\ x^a\ne y^b\qquad(1\le |a|,|b|\le N^8)
       \end{gathered}}                                                 \tag{1}
~~~

Here the exponent approaches two in the sense that $`\ln Y_m/\ln D_m\to2`$. In addition, throughout $1\le j\le N$,

~~~math
 \begin{aligned}
      \ln|A_N(x)|,\ \ln|A_N(y)| &\le (1+o(1))Ns,
      \\ \ln|A_j(x^a y^b)| &\ge j\big(\ln 2-(2s)^{6/5}\big)
             &&(1\le |a|,|b|\le \exp(N(2s)^{6/5}/400)).
 \end{aligned}                                                         \tag{2}
~~~

The same pairs have a stronger property. For any positive integers $a,b$ with $(a+b)s\to0$ and signs $\epsilon,\eta$, put $z=\epsilon x^a$ and $w=\eta y^b$. Then

~~~math
       \boxed{\ln Y_m(z,w)=(1+o(1))
              \big(\ln |A_m(z)|+\ln |A_m(w)|\big).}                 \tag{1a}
~~~

In particular the two partitions of the binary words remain distinct even after these changes. For the original pair the mutual information between the readings of independent fair bits is $`o(\ln D_m)`$.

**Remaining inequality.** It would suffice to find fixed $\gamma>0$ and an integer $k\ge1$ such that every pair satisfying the two cardinality restrictions and the short power exclusions in (1), at sufficiently large $m$ and sufficiently small $s$, admits signs and $1\le a,b\le k$ with

~~~math
             Y_m(z,w)\le (|A_m(z)|\,|A_m(w)|)^{1-\gamma}.
~~~

At $a=b=1$ and positive signs this asks for a fixed saving in the exponent two. Allowing signs and powers accounts for symmetries of binary counts. For example replacing one multiplier by its negative preserves its count by complementing the odd bits, and a square eliminates this sign change entirely. This inequality is open.

## The minimum over units

For a monic integer polynomial $F$ with constant term $\pm1$ write $`S_F(v)`$ for the log number of distinct ordinary binary remainders modulo $F$ in length $v$, and $`H_F=\ln M(F)`$. Let

~~~math
     r_v=v^{-1}\min_P S_P(v)
~~~

where $P$ runs over irreducible polynomials of nontorsion units. The minimum is attained since the counts are integers. Under failure, the [unit criterion and norm packing bound](doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum) give $`r_v\to0`$ by taking fixed units of arbitrarily small log measure. In particular, for large $v$ every minimizer has a binary collision and hence degree less than $v$.

At any one unit with $`S_P(v)/v`$ sufficiently small we have $`H_P\le S_P(v)/v`$ by the [native gcd bound (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). The gcd there is divisible by $P$. Consequently

~~~math
   r_v\gg (\ln\ln v/\ln v)^3,\qquad v r_v\longrightarrow\infty,       \tag{3}
~~~

by the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution).

For all large $m$ we have $`\ln D_m=m r_m`$. Indeed a binary collision at an eligible input gives a monic ternary polynomial with nonzero constant term after shifting and changing sign. Choose an irreducible factor vanishing at that input. Its degree is below $m$, its log measure is at most $(\ln m)/2$, and its root is nontorsion since a cyclotomic order is at most twice the square of the degree. The [norm argument](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input) identifies the entire partition of words with that at a root of the factor. The reverse inequality follows by realizing any minimizing unit at an eligible prime, as proved in the last section.

## Starting before a change

Choose arbitrarily large $n$ such that

~~~math
                r_v\ge r_n(\ln n/\ln v)^3\qquad(v\ge n).             \tag{4}
~~~

Such indices exist by minimizing $`r_v(\ln v)^3`$ on each successive tail, using (3). Write $J=\ln n$. Every nontorsion unit of degree at most $m\ge n$ has log measure at least

~~~math
               (1-o(1)) r_n(J/\ln m)^3 .                             \tag{5}
~~~

Indeed, apply norm packing to its log count at $v=\lceil m(\ln m)^6\rceil$. The error after division by $v$ is $O((\ln m)^{-5})$, negligible uniformly by (3) and (4).

Fix a minimizer $P$ at $n$. For any polynomial $F$ used here, let $`G_F(v)`$ be the monic gcd of the rows of a greatest-rank minimizing lattice at threshold $\ln\sqrt2$ in the kernel of reduction modulo $F$ in width $v$. Precisely, we minimize

~~~math
          \ln\det L+(v-\mathop{\mathrm{rank}}L)\ln\sqrt2
~~~

over sublattices of that kernel, with covolume in their span. We only use the gcd at sufficiently small log rates, when the lattice is nonzero and the gcd has unit constant term. Always $`F\mid G_F(v)`$.

At $n$ the native gcd bound gives $`H_{G_P(n)}\le r_n`$. By (5) the only nontorsion factor is $P$, with multiplicity one. Thus $`H:=H_P\sim r_n`$. The [two-block bound (1)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) and (4) give

~~~math
   S_P(n)-nH\ll 2 S_P(n)-S_P(2n)\le 2n(r_n-r_{2n})\ll n r_n/J.
~~~

For a monic polynomial $F$ let $`J_F(v)`$ denote the log covolume of its first $v$ shifts in coefficient space less $`vH_F`$, and $`d_F=\deg F`$. The [comparison (2) at all later widths](the-exact-scale-of-the-excess-for-every-integral-recurrence.md#a-comparison-with-absolute-constants) gives, for $`G=G_P(n)`$,

~~~math
          d_G+J_G(m)\ll (n r_n/J)(1+\ln(m/n))\qquad(m\ge n).
~~~

Here $`d_G=o(n)`$, so the denominator $`\ln(n/d_G)`$ in the comparison is at least one. Using the upper bound in the same comparison with $P\mid G$ gives

~~~math
   0\le S_P(m)-mH\ll T_m:=(n r_n/J)(1+\ln(m/n)).                     \tag{6}
~~~

The key uniformity is

~~~math
       T_m=o\big(m r_n(J/\ln m)^3\big)\qquad(m\ge n).                 \tag{7}
~~~

Indeed the ratio is $O(e^{-t}(1+t)^4/J)$ with $t=\ln(m/n)$. In particular (6) remains useful even if the next change takes place beyond every fixed power of $n$.

## The first different line

Identify two irreducibles if some choice of their roots has nonzero powers agreeing up to a root of unity. This is an equivalence relation by Galois transitivity. We call an equivalence class a line, with the conjugates understood.

Every member of the line of $P$ has log measure an **integer multiple** of $H$. To see this, take the [reduced class products](../2026-12-22/no-short-relations-between-distinct-lines-of-small-measure.md#passing-to-the-reduced-degree) $\alpha,\beta$ of corresponding roots, preserving their log measures. The stabilizer of either reduced unit is the stabilizer of its class modulo torsion. The two classes are rational multiples, so their stabilizers agree and the two units generate the same field of degree $`d\le d_P`$. In the multiplicative group modulo torsion the subgroup generated by them is infinite cyclic. A generator lifts by Bézout to a unit $\gamma$ in that field. Write $[\alpha]=a[\gamma]$ and $[\beta]=b[\gamma]$. If $`|a|\ge2`$, the log measure of $\gamma$ is at most $d$ times its absolute log height, hence at most $H/2$, contradicting (5) at $n$. Thus $`|a|=1`$ and $\beta$ has log measure $`|b|H`$.

If there is another line attaining the minimum at $n$, take the two minimizers there. Otherwise take the first $l>n$ where a minimizer exists outside this line. Such $l$ exists since $`r_v\to0`$ and the native bound gives $`S_F(v)/v\ge H`$ for any minimizer on the line at large $v$. Let $U$ be an exact minimizer at $l-1$ and $V$ one on a different line at $l$. Write $`b_i=i r_i`$. Then

~~~math
   (S_V(l-1)-b_{l-1})+(S_U(l)-b_l)
        =(S_U(l)-S_U(l-1))-(S_V(l)-S_V(l-1))\le\ln2 .
~~~

Both terms on the left are nonnegative. The inequality uses only that one more binary position increases each count by a factor between one and two. Take $m=l-1$ or $l$ according to the smaller term. In the initial tie case take $U=P$, the other minimizer $V$, and $m=n$. In both cases

~~~math
      S:=m r_m=\min(S_U(m),S_V(m)),\qquad
            \max(S_U(m),S_V(m))\le S+\tfrac12\ln2 .                  \tag{8}
~~~

By (6), $`S_U(m)\le mH+O(T_m)`$, since $`T_m\to\infty`$. Its log rate is small, so $`mH_U\le S_U(m)`$, and $`H_U`$ is a positive integer multiple of $H$. By (7) we obtain

~~~math
          H_U=H,\qquad S\sim mH,\qquad S_U(m)-mH\ll T_m.
~~~

By the [comparison (2)](the-exact-scale-of-the-excess-for-every-integral-recurrence.md#a-comparison-with-absolute-constants) applied to $U$ the fitted polynomial $`G_U(m)`$ has excess log measure over $U$ at most $`O(T_m/m)`$. By (5) and (7) its quotient by $U$ is cyclotomic. In particular $V$ does not divide $`G_U(m)`$, even when $`H_V`$ is much smaller than $H$.

## The joint reading

The joint log count is $`S_{UV}(m)`$ by coprimality. Write $`B=G_U(m)`$ and $`F=G_{UV}(m)`$. Both are defined since $`S_{UV}(m)\le S_U(m)+S_V(m)=o(m)`$. We have $B\mid F$. Indeed the joint kernel is contained in the first kernel. If the greatest-rank minimizer in the joint kernel projects to positive rank $k$ off the span of the first minimizer, its projection has covolume strictly greater than $(\sqrt2)^k$ by adjoining it to the first minimizer and using greatest rank. Yet the corresponding orthogonal quotient of the joint minimizer has covolume at most $(\sqrt2)^k$ by testing the intersection with the first span, and projection only decreases covolume. This proves span containment and hence divisibility, as in the [minimizing spans lemma](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans).

Write $F=BR$. Since $B/U$ is cyclotomic and $V\mid F$, we have $V\mid R$. The [comparison (2)](the-exact-scale-of-the-excess-for-every-integral-recurrence.md#a-comparison-with-absolute-constants) gives $`J_B(m)=O(T_m)=o(S)`$. The [product estimate (1)](removing-one-factor-from-a-joint-binary-reading.md#the-product-estimate), with $B$ here as the factor to remove, now gives

~~~math
       S_{UV}(m)=S_U(m)+S_V(m)+o(S)=(2+o(1))S.
~~~

### A shorter argument for a fixed power gain

The following proof of $`S_{UV}(m)\ge (1+\delta)S`$ for some absolute $\delta>0$ avoids the projection estimate for the joint volume. Suppose along a subsequence that $`S_{UV}(m)=(1+o(1))S`$. Since $`mH_U\sim S`$, the excess over $`m(H_U+H_V)`$ is nonnegative and $o(S)$. Put $`L_A=d_A+J_A(m)`$ for any polynomial $A$. By the same comparison applied to $UV$ and $U$,

~~~math
          L_F+L_B=o(S),\qquad m(H_F-H_U)=o(S).
~~~

The [product comparison (10)](the-cost-of-all-substitutions-at-a-first-success.md#what-a-cancelling-factor-must-supply) gives $`L_R\ll L_F+L_B=o(S)`$. The [zonotope bound (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) therefore implies

~~~math
      S\le S_V(m)\le S_R(m)\le m(H_F-H_U)+O(L_R)=o(S),
~~~

a contradiction. Thus $`S_{UV}(m)\ge(1+\delta)S`$ for some absolute $\delta>0$ and all sufficiently late selected pairs.

## One prime for both readings

Let $\alpha,\beta$ be roots of $U,V$. The same argument with one root applies to realizing a single minimizer above. The rates in (8) tend to zero, so both degrees $d,f$ are below $m$ and $`H_U,H_V=o(1)`$. Write $E=\mathbb Q(\alpha,\beta)$ and $D=[E:\mathbb Q]\le df$. Then

~~~math
           \ln|\Delta_E|\le D\ln D+2D(H_U+H_V).
~~~

Indeed choose a rational basis among $\alpha^i\beta^j$ with $`0\le i<d`$ and $`0\le j<f`$. It is integral, so its absolute discriminant bounds the field discriminant from above. For each embedding $\sigma$ its row in the embedding matrix has norm at most $`\sqrt D\max(1,|\sigma\alpha|)^d\max(1,|\sigma\beta|)^f`$. Multiply over the rows and square. This gives the stated bound even when the fields intersect.

Thus $`\ln(|\Delta_E|D^D)=O(m^2\ln m)=o(N)`$. The [degree-one prime argument](one-prescribed-width-for-the-tauberian-rank-test.md#realizing-a-competitor-at-many-primes), using [Thorner and Zaman, Theorem 1.1 and (1.4)](https://arxiv.org/pdf/1803.02823#page=2) for $E/E$, supplies at least $2^{N-O(m^2\ln m)}$ distinct $N$-bit rational primes admitting a degree-one reduction of $E$. The proof there needs only the displayed discriminant bound and $D=o(N)$.

Delete primes dividing any norm from $E$ of $\alpha^a\beta^{-b}-1$ for $`|a|,|b|\le N^8`$ with $(a,b)\ne(0,0)$. These algebraic integers are nonzero by the distinct lines. Each log absolute norm is at most $`D(\ln2+|a|H_U/d+|b|H_V/f)`$, so the deletion costs only polynomially many primes. The remaining reductions satisfy the power restrictions and have order at least $N$. The norm bound for a ternary word difference $W$ at $\alpha$ in its own field is $`d\ln m+mH_U`$ in logarithms when $W(\alpha)\ne0$, far below $\ln p$. Similarly for $\beta$. Thus both partitions and their joint refinement transfer exactly. Name the exact minimizer $x$ and the other $y$. This proves (1).

Finally $N$ is a multiple of $m$, so concatenation gives the first line of (2) by (3) and (8). Apply the [product theorem (1)–(3)](../2026-12-22/ordinary-binary-growth-at-products-of-slow-multipliers.md#a-statement-entirely-in-the-prime-field) with bit length $N$, two inputs and rate bound $2s$. It gives the second line outside $O(2^N\exp(-cN/\ln^4 N))$ primes. Since $m^2\ln m=o(N/\ln^4 N)$ these exclusions preserve the claimed lower bound on the number of primes.

## Taking powers of the two multipliers

The [entropy estimate (6)](removing-one-factor-from-a-joint-binary-reading.md#entropies-of-the-two-readings) in the joint argument and exact transfer give the mutual information assertion, even for independent bits with biases in $[1/4,3/4]$.

Relabel the pair temporarily in the order $U,V$. Let $`U_a,V_b`$ be the minimal polynomials of $\epsilon\alpha^a,\eta\beta^b$. They are coprime since $U,V$ are on different lines. For either polynomial the log count is at least $S$ at width $m$. For the upper bound use

~~~math
              S_{U_a}(m)\le S_U(am)\le a S_U(m),
        \qquad S_{V_b}(m)\le b S_V(m).
~~~

Indeed one may restrict the bits to positions divisible by the stride. A negative sign is handled by complementing every other bit and translating the set. Thus $2S$ bounds the sum of the individual log counts from below, while their sum is $o(m)$.

By [cyclotomic removal (1)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison) for $`B=G_U(m)`$, we have $`J_U(m)\ll T_m`$ and also $`d_U\ll T_m`$. Apply [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) with stride $a$ and block width $2m$. The first layer is the minimal polynomial of $\alpha^a$, with each distinct powered root counted once. Reflection in zero preserves the shift covolumes. Thus

~~~math
       J_{U_a}(m)\le J_U(2am)+d_U H_{U_a}
           \ll T_m(1+\ln(2a))+d_U aH=o(S).
~~~

Here the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives the second inequality. For the last use $`T_m/S=O(1/J)`$, $`H\sim s\sim r_n`$ and $\ln(2a)=O(\ln J)$ by (3). Now the [product estimate (1)](removing-one-factor-from-a-joint-binary-reading.md#the-product-estimate) applies directly with factor $`U_a`$ removed from the joint gcd. This proves (1a) at the units. For exact transfer at the same primes the log norm bound for a nonzero evaluation at $\epsilon\alpha^a$ is at most $d\ln m+maH$ in the original field, and similarly for the other evaluation. These bounds are $o(N)$.
