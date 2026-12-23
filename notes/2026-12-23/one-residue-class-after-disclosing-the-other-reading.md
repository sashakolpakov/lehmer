# One residue class after disclosing the other reading

In the [ordinary transition](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#a-test-using-only-ordinary-subset-sums), two readings of one word are almost independent on the scale of their entropies. We can disclose one reading and almost all the input bits at once. It suffices to keep **one residue class** of the positions secret. The choice of that class is arbitrary, and the result works for every fixed stride. We also obtain a bound on the proportion of exceptional strides that is uniform over all cutoffs.

## Statement at one prime

Assume failure of uniform exponential growth of the ordinary binary support. Use the same pairs at the same primes as in the ordinary transition, or as in the [narrower window on separated intervals](a-narrow-window-for-two-ordinary-counts-on-the-same-positions.md#a-finite-question). For the former take $I=[0,m)$, and for the latter take the prescribed set $I$ of $t$ intervals of lengths $m$ or $m+1$. Put $t=1$ in the former case. Write

~~~math
     S=\ln D_m,\qquad s=S/m,\qquad
     Y(z)=\sum_{i\in I} b_i z^i\bmod p .
~~~

Here $`D_m`$ is the minimum number of ordinary readings on the first $m$ positions. Use independent bits, fair or with any biases in $[1/4,3/4]$. Label the two multipliers $x,y$ with $x$ from the initial algebraic line. Either multiplier can be the exact minimizer. For a fixed integer $K\ge1$ disclose the second reading together with the following powers of both multipliers

~~~math
              Z=\big(\ (Y(\epsilon y^b))_{\epsilon=\pm1,\ 1\le |b|\le K},
              \ (Y(\epsilon x^b))_{\epsilon=\pm1,\ 2\le |b|\le K}\ \big).
~~~

**Theorem.** There is a set of positive integers $\mathcal E$ depending on the old multiplier and the selected width with

~~~math
     \sup_{M\ge1}\frac1M\#\{q\le M:q\in\mathcal E\}=o(1).             \tag{1}
~~~

For any $q\notin\mathcal E$ with $qs\to0$, choose one residue class modulo $q$ in each interval, independently of the bits. Let $C$ be the union of the chosen positions. Then

~~~math
 \boxed{\displaystyle
    \mathsf H\big(Y(x)\mid Z,(b_i)_{i\in I\setminus C}\big)
                 =(1+o(1))tS .}                                    \tag{2}
~~~

All entropies use nats. The error is uniform in the choices, including the bit biases. The conditional entropy in (2) has this same estimate if one fixes the disclosed bits to any prescribed pattern and averages only over the remaining bits. The entropy of $Y(x)$ itself is at most $t(S+O(1))$. Thus the information about $Y(x)$ supplied by all the disclosed quantities together is $o(tS)$. One can take $q\to\infty$, or any fixed $q$, by (1).

For the counts alone, without disclosing $Z$, the range extends to all $q\notin\mathcal E$ with $qs\le1/500$. Keeping only the bits on $C$ gives $\exp((1+o(1))tS)$ distinct readings at $x$. A formula for arbitrary unions of residue classes, including the exceptional strides, is given below. None of these estimates proves the required uniform growth.

## No full substitution near the minimum

For a monic irreducible polynomial $P$ of a nontorsion algebraic unit $\beta$ let $`S_P(m)`$ be the log count of ordinary binary remainders modulo $P$ of length $m$, $`H_P=\ln M(P)`$ and $`d_P=\deg P`$.

**Lemma.** Let $`B_m=\min_R S_R(m)`$ over all nontorsion units. Suppose $`B_m/m\to0`$ and $`S_P(m)\le B_m+O(1)`$. Then eventually the positive exponents in $P$ have gcd one. In particular if $L=\mathbb Q(\beta)$ and $F$ is the field of its reduced class product, then

~~~math
         L=F(\mu(L)),\qquad
         [L:F]\ll H_P\left(\frac{\ln d_P}{\ln\ln d_P}\right)^3,     \tag{3}
~~~

where $\mu(L)$ denotes the roots of unity in $L$. If $P$ is on the same algebraic line as a unit of degree $`d_0`$, then

~~~math
                          d_P\ll d_0\ln^3(3d_0).                     \tag{4}
~~~

In (4) being on the same line means that some nonzero powers of a choice of conjugates agree up to torsion. In fact for any full substitution with $`S_P(m)/m\to0`$ the following stronger gap holds,

~~~math
                     S_P(m)-B_m\gg d_P\ln(m/S_P(m)).
~~~

Suppose instead that $P(X)=R(X^u)$ with $u\ge2$. Then $R$ is the minimal polynomial of $\beta^u$. By the degree ratio, the $u$ residue classes are independent directions over $\mathbb Q(\beta^u)$, so for $j=\lfloor m/u\rfloor$ and $r=m-uj$,

~~~math
                S_P(m)=(u-r)S_R(j)+rS_R(j+1).
~~~

We have $`u\le d_P<m`$ by a collision for large $m$. Hence $uj\ge m/2$, giving $`S_R(j)/j\to0`$ and $j\to\infty$. The [two-block estimate (1), (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) gives

~~~math
                2S_R(j)-S_R(2j)\gg d_R\ln(j/S_R(j))\gg d_R\ln(m/S_P(m)),
~~~

since the codimension in (3) there is at least $`d_R`$ and $`S_R(j)/j\le2S_P(m)/m`$. Concatenating all the lists at $R$ gives an upper bound on $`S_R(m)`$. First group them into $\lfloor u/2\rfloor$ disjoint pairs with at most one leftover. Each combined log count is at most $`S_R(2j)+2\ln2`$, whereas the separate costs sum to at least $`2S_R(j)`$. Summing these savings and using $`d_P=u d_R`$ gives the asserted gap, contradicting $`S_P(m)\le B_m+O(1)`$.

The [class product](../2026-12-22/no-short-relations-between-distinct-lines-of-small-measure.md#passing-to-the-reduced-degree) is the product of the conjugates differing from $\beta$ by a root of unity. Its stabilizer is the stabilizer of the class of $\beta$ modulo torsion. Thus $F\subseteq L$ and $`[F:\mathbb Q]\le d_0`$ in (4), since rationally proportional nonzero classes have the same stabilizer. Put $A=F(\mu(L))$ and $v=[L:A]$. The relative norm of $\beta$ to $A$ divided by $\beta^v$ is a root of unity in $L$, hence in $A$. Therefore $\beta^v\in A$, and the minimal polynomial of $\beta^v$ composed with $X^v$ is divisible by $P$ and has degree at most $`d_P`$. This forces $v=1$ by the substitution exclusion.

The [native bound (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) gives $`H_P\le S_P(m)/m\to0`$, so $`d_P\to\infty`$ by finiteness at bounded degree and measure. Apply the [abelian subfield bound (1)](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) to $\mathbb Q(\mu(L))$ inside $L$ to prove (3). In particular $`d_P\ll d_0\ln^3 d_P`$. First use $`\ln^3 d_P\ll\sqrt{d_P}`$ to get $`d_P\ll d_0^2`$, then substitute this logarithmic bound to obtain (4).

## The degrees at all strides

Let $U,V$ be the old and new polynomials lifting $x,y$. Write $n\le m$ for the starting width on the initial line, $`d=d_U`$, $`H=H_U`$. For a monic polynomial $A$ write $`E_A(j)`$ for the log covolume in the span of its first $j$ coefficient shifts, less $`jH_A`$. The [ordinary transition estimates](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-first-different-line) and [the same estimates on separated intervals](a-narrow-window-for-two-ordinary-counts-on-the-same-positions.md#the-same-words-at-two-multipliers) give

~~~math
 \begin{gathered}
      B_m=S,\qquad S_U(m),S_V(m)\in[S,S+O(1)],\qquad
      H\sim B_n/n\sim S/m,
       \\ E_U(m)+d=o(S),\qquad
      H_A\ge(1-o(1))\frac{B_n}n
                 \left(\frac{\ln n}{\ln v}\right)^3
                \quad(d_A\le v,\ v\ge n)
 \end{gathered}                                                       \tag{5}
~~~

in the last line for any irreducible $A$ of a nontorsion unit. The height comparison is [the initial tail bound (5)](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#starting-before-a-change). For the shift excess use cyclotomic removal as in the joint reading proof at either transition.

The initial minimizer has degree below $n$, so (4) gives $d\ll n\ln^3 n$, even when $m$ is arbitrarily large relative to $n$. Thus the height comparison in (5) with $v=\max(n,d)$ shows $H$ is strictly below twice the least positive log measure of a unit through degree $d$. All the hypotheses of the [fixed-power exclusion (1)–(2)](../2026-12-19/excluding-every-fixed-power-collision-by-counting-over-the-powered-field.md#theorem-and-applications) now hold at $U$. In particular the global error $O(1)$ in log count is $o(d)$.

For a root $\alpha$ of $U$ set

~~~math
     e_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)],\qquad
                   \mathcal E=\{q\ge1:e_q>1\}.
~~~

We have $`e_q=1`$ eventually for each fixed $q$. To pass to (1), use the [subgroups for powers (5)–(8)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#many-degrees-stay-unchanged). The extension of the reduced class product field inside $\mathbb Q(\alpha)$ is abelian by (3). The subgroup fixing $\alpha^q$ has order $`e_q`$. Indeed each automorphism of the algebraic closure fixing $\alpha^q$ fixes the class of $\alpha$, hence fixes the class product. For each prime-order subgroup $J$, let $`b_J`$ be the order of $\sigma(\alpha)/\alpha$ for a generator $\sigma$. This does not depend on the generator since $J$ fixes $\alpha^q$ exactly for $`b_J\mid q`$. Consequently

~~~math
                   \mathcal E=\bigcup_J b_J\mathbb Z_{>0}.
~~~

By the subgroup bounds at the cited link there are at most three such subgroups of order two. For each odd prime $p$ there is at most one of order $p$, and its period is divisible by $p$ times a prime greater than $p$. For any fixed $R$ the terms for primes up to $R$ therefore give $o(1)$ in the sum $`\sum_J 1/b_J`$ by fixed-power exclusion, and the others contribute at most $`\sum_{p>R}1/p^2`$. This proves (1).

## All unions of classes at one interval

Work on one of the intervals, numbering its sites locally from zero. For a set $T$ of residues modulo $q$ let $`Y_T`$ be the contribution from those classes to the old reading, and put

~~~math
  r_T=\dim_{\mathbb Q(\alpha^q)}
                   \mathop{\mathrm{span}}\{\alpha^i:i\in T\},
       \qquad h_q=\frac{qH}{e_q}.
~~~

The residues are represented in $[0,q)$. Let $`L_T`$ be the log support of $`Y_T`$. Uniformly for all $T$, including at exceptional strides,

~~~math
 \boxed{\begin{aligned}
             L_T&=\frac{r_T}{e_q}S+o(S)
                            &&(h_q\le1/400),
         \\ \mathsf H(Y_T)&=\frac{r_T}{e_q}S+o(S)
                            &&(h_q\to0).
 \end{aligned}}                                                       \tag{6}
~~~

The entropy also equals the conditional entropy of the interval total given all bits on the omitted classes. In particular for $q\notin\mathcal E$ and nonempty $T$ the leading term is $S$. Because $H\sim s$, $qs\le1/500$ is sufficient for the first line.

Here is an estimate with relative precision for one class. Let $`U_q`$ denote the minimal polynomial of $\alpha^q$, with degree $`d/e_q`$ and log measure $`h_q`$. By the [degree divisor formula (5)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#when-the-original-log-measure-is-less-than-twice-the-minimum), $`e_q`$ divides $q$ and is at most $`2q/e_q`$. Thus $`h_q\le1/400`$ implies $q=O(H^{-2})$. Since $s\gg(\ln\ln m/\ln m)^3$, all the classes have lengths $j=m/q+O(1)\sim m/q$.

In the [interleaving estimate (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) the nonconstant layers are exactly $`e_q`$ copies of $`U_q`$. Use block width $2m$ to get

~~~math
          e_q E_{U_q}(j)\le E_U(2qm)+d h_q=o(S).                     \tag{7}
~~~

Indeed $`2m-d/e_q\ge j`$ for large $m$ by $d=o(m)$. By the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error),

~~~math
 E_U(2qm)\ll(E_U(m)+d)
                \left(1+\frac{\ln(2q)}{\ln(m/d)}\right)=o(S)
~~~

since $d=o(mH)$ and $\ln(2q)=O(\ln(1/H))$. Also $`d/e_q=o(m/q)`$ since $`q/e_q\le1/(400H)`$.

Apply the [rank lower bound (1)](partitioning-binary-positions-for-an-arbitrary-recurrence.md#results) and the [recurrence volume bound (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) at $`U_q`$. They give

~~~math
       jh_q\le S_{U_q}(j)\le jh_q+O(E_{U_q}(j)+d/e_q)
                      =(1+o(1))S/e_q .
~~~

Here $`jh_q\sim S/e_q`$. If $`h_q\to0`$, the log support per site tends to zero, so the [peak lower bound (1)](../2026-12-19/the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md) with divisor $`U_q`$ also gives Shannon entropy $`(1+o(1))S/e_q`$ for every allowed bit law in this class.

Choose $`r_T`$ independent directions among the classes in $T$. Their sum determines the individual readings, so their costs add. Freezing all other bits gives the lower bounds in (6). For the upper bounds, complete the chosen directions to a basis by $`e_q-r_T`$ classes outside $T$. This is possible since the first $`e_q`$ powers already span the extension. The sum of $`Y_T`$ and the readings on the completing classes determines $`Y_T`$ and each of those readings. Its cost is bounded by the log count of the entire interval, at most $S+O(1)$. Subtract the costs on the completing classes to prove (6).

All these arguments apply in the lifted field. The interval partitions transfer to the prime by the [norm comparison](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#one-prime-for-both-readings), hence so do the restrictions obtained by freezing bits.

## Keeping the other reading available

Assume now $q\notin\mathcal E$ and $qs\to0$. First take just one interval and one chosen class. After fixing the bits outside that class, translations and invertible scalings reduce the old reading to the reading at $\alpha^q$ on $j=m/q+O(1)$ bits. They reduce the disclosed list to readings on those same bits at

~~~math
                       (\epsilon\beta^b)^q\quad(1\le|b|\le K),\qquad
       (\epsilon\alpha^b)^q\quad(2\le|b|\le K),\qquad \epsilon=\pm1,
~~~

where $\beta$ is a root of $V$ giving $y$. Use the monic product $R$ of the distinct minimal polynomials of these units, once each. It is coprime to $`U_q`$. For powers of $\beta$ this follows from distinction of the two lines. For the indicated powers of $\alpha$, their absolute logarithmic heights $`|b|qH/d`$ differ from $qH/d$. Each single reading in the list has log support $`O_K(S)`$. Indeed after reversing the order of the bits for a negative power and complementing alternating bits for a negative sign, one may embed the count in the ordinary interval at $\beta$ or $\alpha$ of length $`1+|b|q(j-1)\le K(m+1)+1`$. Use concatenation and (5).

The list modulo $R$ and the old reading have joint log support between $(1+o(1))S$ and $`O_K(S)`$ by the one-class bound. The rate per site is $`O_K(qs)=o(1)`$. By (7) one can remove $`U_q`$ itself in the [joint entropy estimate (6)](removing-one-factor-from-a-joint-binary-reading.md#entropies-of-the-two-readings), which gives mutual information $o(S)$. Thus the chosen class has old conditional entropy $(1+o(1))S$ even after disclosing the list. This argument is independent of the values of the fixed bits. The same conclusion holds with any fixed number of other readings in place of the list if their restricted moduli are coprime to $`U_q`$, their individual log counts are $O(S)$ and their partitions transfer.

For transfer of the specified list, any nonzero difference at $(\epsilon\beta^b)^q$ on a single class has log absolute norm in $\mathbb Q(\beta)$ at most $`d_V\ln(m+1)+K(m+1)H_V`$, using the unit condition for negative powers. This is below $\ln p$, and the same estimate holds with $U$ in place of $V$. At a collection of intervals, disclose even the separate list on each interval. These data determine $Z$. Given the fixed bits outside $C$, the remaining bits are independent across intervals. At $x$ the full sum determines the tuple of interval readings by [separation of the intervals](a-narrow-window-for-two-ordinary-counts-on-the-same-positions.md#when-do-all-the-intervals-separate). Hence the conditional entropies with the separate lists add. Keeping only $Z$ cannot decrease the result, proving (2). The log support assertion follows in the same way from (6) by separation at $x$ alone.
