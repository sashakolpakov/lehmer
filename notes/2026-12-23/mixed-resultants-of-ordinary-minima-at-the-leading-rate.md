# Mixed resultants of ordinary minima at the leading rate

Suppose two different irreducible polynomials occur at the leading coefficient $9/4$ of the ordinary binary growth bound. We obtain a prescribed total for the logarithms of their mixed resultants at prime exponents, including a correction for individual pairs of extraordinarily close roots. The formula holds in mean absolute error over the first prime. Within one polynomial the corresponding total at **different** primes is negligible. With many polynomials, even the contribution from a prescribed sparse relation between the two primes is negligible in the mixed formula, on average over polynomial pairs.

We first state the comparison and then prove that a sequence attaining the leading coefficient throughout the dyadic tail would supply the required large families. The estimates do not exclude the possibility of such a sequence.

## The required mixed resultants

Let $Z\to\infty$, $L=\ln Z$, $W=ZL$ and $Y=4Z^2L/3$. Consider monic irreducible polynomials of nontorsion algebraic units. For a polynomial $P$ write $d=\deg P$ and $`H_P=\ln M(P)`$. Assume uniformly in the family

~~~math
          \ln d\sim W,\qquad H_P\sim9/(4Z^3).
                                                                         \tag{1}
~~~

Call $P$ reduced if no quotient of distinct roots is a root of unity. For reduced $P$ and any integer $p\ge1$ write $`P_p`$ for the monic polynomial on the $`p`$th powers of the roots. We use **odd** primes $p,q\le Y$, with weights

~~~math
          u_p=\frac{3}{2Z}(1-p/Y).
~~~

Choose $D$ at least the largest degree with $\ln D\sim W$, and put $\delta=D^{-1}e^{-\sqrt W}$. For complex numbers $z,y$ write

~~~math
     \Delta(z,y)=\frac{|z-y|}{\max(1,|z|)\max(1,|y|)}.
~~~

For any two disjoint monic root lists $A,B$ define

~~~math
     R(A,B)=\ln|\mathop{\mathrm{Res}}(A,B)|
           +\sum_{A(z)=B(y)=0}\ln_+\frac{\delta}{\Delta(z,y)} .
                                                                         \tag{2}
~~~

In all uses here the resultant is a nonzero integer. Equivalently $R$ replaces each factor $`|z-y|`$ in the absolute resultant by its maximum with $`\delta\max(1,|z|)\max(1,|y|)`$ before taking the logarithm.

**Theorem.** For distinct reduced $P,Q$ satisfying (1), with degrees $d,f$ respectively, the powered lists $`P_p,Q_q`$ are disjoint for all the indicated primes and

~~~math
   \boxed{\displaystyle
     \sum_p u_p
        \left|\sum_q u_q R(P_p,Q_q)
               - L\left(\frac d2+\frac{3fp}{2Y}\right)\right|
                            =o((d+f)W).}                              \tag{3}
~~~

In particular,

~~~math
 \begin{aligned}
    \sum_{p,q}u_pu_q R(P_p,Q_q)&=(1/4+o(1))(d+f)W,
    \\ \sum_{p\ne q}u_pu_q R(P_p,P_q)&=o(dW).
 \end{aligned}                                                        \tag{4}
~~~

The proof allows unbounded ratios of degrees. In any fixed closed subinterval of $`0<p/Y<1`$ of positive length, all but a vanishing proportion of primes have the inner sum in (3) equal to its main term up to $o((d+f)L)$. Thus a shortfall of the ordinary log resultants on such rows must be supplied by pairs with $`\Delta<\delta`$.

## Powers, twists and common fields

First consider any unit $\alpha$ satisfying (1), allowing unreduced polynomials. Put $K=\mathbb Q(\alpha)$. Its polynomial discriminant has log absolute value $o(dW)$ by [the original discriminant bound (1)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution). Indeed the defect $`\ln d-d^{-1}\ln|\mathop{\mathrm{disc}}P|`$ is at least $(1-o(1))W$ there. For any abelian subfield $E$ of degree $k$, its log root discriminant is at most that of $K$, hence $o(W)$. The [relative bound (5)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#retaining-the-original-discriminant-over-abelian-fields) applies since $`(k/H_P)^{1/3}\ln(k/H_P)\gg W`$. Its left hand defect is at most $\ln(d/k)$ by integrality, while its lower bound is at least $(1-o(1))k^{1/3}W$, using $`I_\beta\le2/3`$. Hence $k=1$ eventually. In particular the only roots of unity in $K$ are $1,-1$.

Let $a$ be the size of the class of $\alpha$ among conjugates modulo roots of unity, and let $\beta$ be the product of the members of this class. The [class product argument](../2026-12-22/no-short-relations-between-distinct-lines-of-small-measure.md#passing-to-the-reduced-degree) gives a reduced unit of degree $d/a$ and the same log measure. The stabilizer of $\alpha$ fixes $\beta$, so $\beta\in K$. Now $\alpha^a/\beta$ is a root of unity in $K$. Thus $P(X)=B(X^a)$, where $B$ is the minimal polynomial of $\beta$ or $-\beta$. Equality follows from the degrees. The [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives $\ln(d/a)\sim W$, so $a=\exp(o(W))$.

For two reduced units $\alpha,\xi$ satisfying (1), suppose some nonzero powers agree up to a root of unity. The stabilizer of each unit equals the stabilizer of its class modulo torsion by reducedness. The two classes are nonzero rational multiples of each other, so the fields are equal and $d=f$. Replacing $\xi$ by its inverse if needed, write $b[\alpha]=c[\xi]$ for coprime positive integers $b,c$, in additive notation modulo torsion. Bézout gives an element of the common field, a product of integer powers of the units, of class $[\alpha]/c=[\xi]/b$. It is a nontorsion unit of degree at most $d$, so its log measure is at most $`\min(H_P/c,H_Q/b)`$ by homogeneity of absolute logarithmic height. The degree bound forces $b=c=1$. Hence only signs and inversion are possible. In particular if $\alpha^p=\xi^q$ with positive odd primes, then $p=q$ by equality of heights, and the sign must be positive. This proves the disjointness in (3), including when $Q$ is a sign twist of $P$.

For units on distinct lines modulo torsion the [product of heights bound (3)](../2026-12-22/no-short-relations-between-distinct-lines-of-small-measure.md#passing-to-the-reduced-degree) gives

~~~math
     [\mathbb Q(\alpha,\xi):\mathbb Q]
           \gg \frac{df}{H_P H_Q\,\ln^{36}(3df)}.
~~~

Indeed use $`H_P/d,H_Q/f`$ as the heights and $df$ as the upper bound on the joint degree in the logarithm. In particular they cannot generate the same field, since the joint degree exceeds both individual degrees for large $W$. This holds for every choice of conjugates on distinct lines.

## A positive kernel for the log distances

Write $z=e^{r+i\theta}$, $y=e^{s+i\phi}$ and set

~~~math
  \mu=\min(r_+,s_+)+\min((-r)_+,(-s)_+),\quad
  w=e^{-|r-s|+i(\theta-\phi)},\qquad x=|1-w|.
~~~

Then $\Delta=e^{-\mu}x$. For $\tau>0$ use the real kernel

~~~math
     K_\tau(z,y)=\mu-\ln |1-e^{-\tau}w|
       =\mu+\sum_{l\ge1}\frac{e^{-l\tau}}{l}
                    e^{-l|r-s|}\cos(l(\theta-\phi)).
~~~

It is positive semidefinite. The minimum kernel on nonnegative numbers is the Gram kernel of indicators of intervals starting at zero. Also $`e^{-l|r-s|}`$ is the Gram kernel on the real line of the functions $`\sqrt{2l}e^{-l(r-t)}\mathbf1_{t\le r}`$ in variable $t$. The cosine factor is a Gram kernel as well, so their product is positive semidefinite. The difference $`K_\tau-\mu`$ is therefore positive semidefinite too.

For distinct $z,y$ put

~~~math
   C_\tau(z,y)=\ln\frac{e^{\tau/2}|1-e^{-\tau}w|}{x}
      =\frac12\ln\left(1+
         \frac{(e^\tau-1)(1-e^{-\tau}|w|^2)}{x^2}\right)\ge0.
~~~

Thus $`K_\tau=-\ln\Delta+\tau/2-C_\tau`$ off the diagonal. Let $v(A)$ sum the Gram vectors of the roots of $A$, and for disjoint lists put $`R_\tau(A,B)=\ln|\mathop{\mathrm{Res}}(A,B)|+\sum C_\tau(z,y)`$ over the cross pairs. For degrees $a,b$ and log measures $`H_A,H_B`$ this gives

~~~math
   \langle v(A),v(B)\rangle
          =bH_A+aH_B+\tau ab/2-R_\tau(A,B).                         \tag{5}
~~~

For a single squarefree unit polynomial the sum of $`|r|`$ is $`2H_A`$, and $`K_\tau(z,z)=|r|-\ln(1-e^{-\tau})`$. Consequently

~~~math
    \|v(A)\|^2\le
      a\ln\frac1{1-e^{-\tau}}+2aH_A+\tau a^2/2
                                   -\ln|\mathop{\mathrm{disc}}A|.        \tag{6}
~~~

## The cancellation at one polynomial

Use either $\tau=\delta$ or $\tau=\delta'=D^{-1}e^{-\sqrt W/2}$. Include index one with weight one only where indicated. Write

~~~math
  U=\sum_p u_p\sim Z/2,\quad V=\sum_p p u_p\sim 2Z^3L/9,\quad
  \sum_p u_p^2\sim1/2,\qquad
  \sum_p u_p\ln p\sim W .                                            \tag{7}
~~~

These follow from the prime number theorem by partial summation. For reduced $P$ set $`P_1=P`$ and $`T_P=v(P)+\sum_pu_p v(P_p)`$. All $`P_p`$ have degree $d$ and log measure $`pH_P`$. These polynomials and $P$ are pairwise disjoint by their different log measures. The polynomial $`P_p`$ agrees with $P$ modulo $p$ by Frobenius, hence $p^d$ divides $`\mathop{\mathrm{Res}}(P,P_p)`$ by taking a norm. Applying (5) and (6), retaining the nonnegative terms with distinct primes, gives

~~~math
   \begin{aligned}
    \|T_P\|^2+\sum_{p\ne q}u_pu_qR_\tau(P_p,P_q)
      &\le d\left[
        (1+\sum_p u_p^2)\ln\frac1{1-e^{-\tau}}
        +2H_P(1+U)(1+V)-2\sum_p u_p\ln p
        +\tfrac12\tau d(1+U)^2\right]
      \\ &=o(dW).
   \end{aligned}                                                      \tag{8}
~~~

Indeed the first three terms inside the bracket are asymptotic to $3W/2,W/2,-2W$ respectively, and $\tau d\le e^{-\sqrt W/2}$. Dropping all the resultant savings in this calculation shows that $`\|\sum_p t_p u_p v(P_p)\|=O(\sqrt{dW})`$ for $`0\le t_p\le1`$, and hence also for $`|t_p|\le1`$ by splitting signs. The same bounds hold at $Q$.

## The mixed calculation

Testing $`T_P`$ against $v(Q)$ in (5) and using (8) gives

~~~math
      R_\tau(P,Q)+\sum_pu_p R_\tau(P_p,Q)=o((d+f)W).                 \tag{9}
~~~

In fact the radial terms are $`fH_P(1+V)+dH_Q(1+U)=O((d+f)L)`$, and the damping cost is at most $\tau df(1+U)/2=o((d+f)W)$. Now pair $`T_Q`$ with $`\sum_p t_pu_pv(P_p)`$ for arbitrary $`|t_p|\le1`$. Its inner product is $o((d+f)W)$ by (8). The terms involving $v(Q)$ are negligible uniformly by (9) and nonnegativity. The damping error for the remaining terms is $O(\tau df U^2)=o((d+f)W)$. Choosing the signs of the row differences yields

~~~math
     \sum_pu_p\left|\sum_q u_q R_\tau(P_p,Q_q)
                      -fpH_P U-dH_Q V\right|=o((d+f)W).             \tag{10}
~~~

By (1) and (7), this is (3) for $`R_\tau`$. Its weighted sum over both primes is $(1/4+o(1))(d+f)W$.

## Restricting the correction to exceptionally close pairs

We justify replacement of $`C_\delta`$ by the correction in (2), with total weighted absolute error $o((d+f)W)$. This argument also applies to the distinct-prime sum within one family. All pair sums below use weights $`u_pu_q`$.

First, the sum of $\mu$ over cross pairs is $o((d+f)W)$. Indeed the full quadratic form of the weights including index one for $\mu$ on $P$ is bounded by $`\|T_P\|^2`$ since $`K_\delta-\mu`$ is positive semidefinite, and likewise for $Q$. Use Cauchy–Schwarz for $\mu$ and its pointwise nonnegativity. Hence replacing $`\ln_+(\delta/\Delta)`$ by $`\ln_+(\delta/x)`$ costs at most this error.

The sum of $`C_{\delta'}`$ is $O((d+f)W)$ by (10) or (8) and integrality. For $`x<\sqrt{\delta\delta'}`$, the bound $`e^{\delta'/2}|1-e^{-\delta'}w|\ge\delta'`$ gives $`C_{\delta'}\ge\sqrt W/4`$, so these pairs have total weight $o((d+f)W)$. On each of them

~~~math
           0\le C_\delta-\ln_+(\delta/x)\le\ln 2+\delta/2
~~~

by the same lower bound and $`|1-e^{-\delta}w|\le x+\delta`$.

For the remaining pairs $`\ln_+(\delta/x)=0`$. Put $`a_\tau=(e^\tau-1)(1-e^{-\tau}|w|^2)/x^2`$. We have $`a_\delta\ll\delta/\delta'`$ times $`a_{\delta'}`$ and $`a_\delta\ll\delta(\delta+x)/x^2\ll\sqrt{\delta/\delta'}`$ since $`1-|w|^2\le2x`$. If $`a_{\delta'}\le1`$ use the ratio bound, and otherwise the absolute bound, to obtain $`C_\delta\ll\sqrt{\delta/\delta'} C_{\delta'}`$. Summing proves the replacement. This finishes (3) and (4).

## Many competitors

Let $`P_1,\ldots,P_m`$ here denote distinct reduced polynomials satisfying (1) uniformly, with $m\to\infty$. In this section use $`P_{i,p}`$ for the powers of $`P_i`$, $`d_i=\deg P_i`$ and $`B=\sum_i d_i`$. Let $\mathcal E$ be any set of ordered pairs of the chosen primes with

~~~math
                       |\mathcal E|=o(Z^2\min(m,Z^2)).
~~~

Then

~~~math
       \boxed{\displaystyle
       \sum_{i\ne l}\sum_{(p,q)\in\mathcal E}
                 u_pu_q R(P_{i,p},P_{l,q})=o(m B W).}                \tag{11}
~~~

In comparison, summing over all ordered prime pairs gives $(1/2+o(1))m B W$ by (4). The set $\mathcal E$ may be chosen after seeing the entries. It is the same for all polynomial pairs. The conclusion includes $p=q$ and any prescribed $o(\min(m,Z^2))$ choices of $q$ per $p$.

For the proof use $\tau=\delta$ and put $`V_p=\sum_i v(P_{i,p})`$. By (5), (6) and nonnegativity of $`R_\delta`$,

~~~math
        \|V_p\|^2\ll BW+m B L/Z+\delta B^2
                         \ll BW(1+m/Z^2).
~~~

Here $`pH_{P_i}\ll L/Z`$ and $\delta B\le m e^{-\sqrt W}$. For $p\ne q$ apply (5) to all pairs $i,l$, discarding the nonnegative terms with $i=l$ after summation. For $p=q$ sum only over $i\ne l$ and use the upper bound on $`\sum_i\|v(P_{i,p})\|^2`$ from (6). In both cases

~~~math
                 \sum_{i\ne l} R_\delta(P_{i,p},P_{l,q})
                             \ll BW(1+m/Z^2)
~~~

by Cauchy–Schwarz. Multiply by $`u_pu_q\ll Z^{-2}`$ and sum over $\mathcal E$. The total correction in passing to (2) is $o(m B W)$ by uniformity of the preceding estimates. This proves (11).

## Actual minima at nearby binary lengths

Take $n=2^j$ and use the [ordinary minimum](doubling-near-the-smallest-ordinary-binary-count.md#a-question-with-integer-comparisons) $`C_j`$ over $n$-bit primes and multipliers of order at least $n$. Write $J=\ln n$, $\ell=\ln J$. Suppose the ordinary support at an input has log size $S$ with

~~~math
                         S/n\sim (9/4)(\ell/J)^3.                   \tag{12}
~~~

The [one-in-sixty-eight theorem](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives a nontorsion unit of degree $d\le n/40$ reducing to that multiplier, with $H\le S/n$ and $0.38d\le S$. Its binary partition agrees with the given one since $`nH+d\ln(2n)=o(n)<\ln p`$ by (12), using the [norm test (3)](the-doubling-cost-at-all-later-widths-and-alphabets.md#uniform-bounds). The degree bound gives $H\sim S/n$ and $\ln d\sim J$, as required in (1) with $Z=J/\ell$.

In fact

~~~math
              S=nH+(1/2+o(1))dJ.                                    \tag{13}
~~~

For the upper bound use [the volume comparison (7)](doubling-near-the-smallest-ordinary-binary-count.md#comparing-consecutive-lengths) at width $n$ with $\ln(n/d)=o(J)$. For the lower bound put $R=n/d\to\infty$. The [additive gain (1)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md) implies $R/(H^{-4/3}\ln(1/H))\to\infty$. Otherwise on a subsequence both $R^{1/4}(\ln R)^{3/4}$ and $H^{-1/3}\ln(1/H)$ are $\gg RH$, contradicting $S-nH=o(nH)$. Now [the fourth-root estimate (2)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) gives the lower bound in (13), since

~~~math
        \frac{12^{-1/3}}{2}H^{-1/3}\ln(1/H)\sim J/2.
~~~

If the torsion class has size $a\ge2$, the reduced unit of degree $d/a$ and log measure $H$ is a competitor at the original length by [the prime realization argument](doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum), since $d\ln(2d)=o(n)$. Its log count is at most $nH+(1/2+o(1))(d/a)J$ by the same upper bound. Thus

~~~math
                 S-\ln C_j\ge (1/4-o(1))dJ .
~~~

In particular exact minimizers are reduced. This also holds for any input satisfying (12) with $`S-\ln C_j=o(dJ)`$.

Finally suppose $`s_j=(\ln C_j)/2^j\sim(9/4)(\ell/J)^3`$ throughout the dyadic tail. Arbitrarily large families as in (11) then occur within intervals of indices $[j,j+o(j)]$. Indeed choose any exact minimizer and lift at each index $i$. Put $F(t)=(9/4)(\ln(t\ln2)/(t\ln2))^3$. Let $`\eta_j\to0`$ majorize both $1/j$ and the supremum of $`|H_i/F(i)-1|`$ for $i\ge j$, using (12). Take indices from $j$ through $`j+\eta_j^{1/4}j`$ spaced by $`\lceil\sqrt{\eta_j}\,j\rceil`$. Their number tends to infinity. The relative drop of $F$ per step is asymptotic to $`3\sqrt{\eta_j}`$ by differentiation, so the heights strictly decrease. They satisfy (1) uniformly with the common $Z=J/\ell$. By the preceding rigidity argument, no two of these lifts lie on the same line or generate the same field. Consequently (3) holds simultaneously, and the aggregate mass in (4) must occur outside any sparse set as in (11). Proving that these required interactions cannot occur remains open.

## Separated degrees and individual pairs

In the preceding family we can insist on $d/f$ growing faster than every fixed power of $W$ whenever $d$ is a later degree and $f$ an earlier one. Indeed increase $`\eta_j`$ in that construction to majorize $`\sup_{i\ge j}|\ln d_i/(i\ln2)-1|`$, where $`d_i`$ denotes the chosen degree at $i$. The log degree then increases by at least $`(1-o(1))\sqrt{\eta_j}\,j\ln2`$ per step, and $`\sqrt{\eta_j}\,j\ge\sqrt j`$.

For these pairs there is a stronger conclusion even for individual powers. Put $T=(d/f)^{1/3}$ and $`\delta_*=e^{-T}`$. For every pair of integers $1\le p,q\le T$, the lists are disjoint by the distinct-line conclusion. Uniformly in these powers, we have

~~~math
   \boxed{\displaystyle
     \ln|\mathop{\mathrm{Res}}(P_p,Q_q)|
        +\sum_{P_p(z)=Q_q(y)=0}\ln_+\frac{\delta_*}{\Delta(z,y)}
                   =(1+o(1))d q H_Q.}                               \tag{14}
~~~

Thus if the log resultant is below the main term by any fixed proportion, pairs at normalized distance below $e^{-T}$ must contribute the missing amount.

For the proof use (5) and (6) at $\tau=e^{-T},e^{-T/2}$. Here $T$ dominates every fixed power of $W$, $\ln d\sim W$, and $`pH_P,qH_Q=O(T)`$. The squared norms are $O(dT)$ and $O(fT)$, respectively. Hence

~~~math
       R_\tau(P_p,Q_q)=d q H_Q+f p H_P+O(\sqrt{df}\,T+\tau df)
                        =(1+o(1))d q H_Q ,
~~~

since $`\sqrt{f/d}\,T=T^{-1/2}=o(H_Q)`$ and $`fpH_P/(dqH_Q)\ll T^{-2}`$. The sum of $\mu$ over these pairs is $`O(\sqrt{df}\,T)`$ by Cauchy–Schwarz and the same norm bounds. The sum of $`C_{e^{-T/2}}`$ is $`O(d q H_Q)`$ by integrality. Repeat the replacement argument for (2) with $\delta=e^{-T}$ and $\delta'=e^{-T/2}$. Now the number of pairs with $`x<\sqrt{\delta\delta'}`$ is $`O(dqH_Q/T)`$, and the error on the remaining pairs is $`O(e^{-T/4}d q H_Q)`$. This proves (14).

## A restriction at twice a prime

A single reduced $P$ satisfying (1) supplies the distinct reduced polynomial $Q(X)=(-1)^d P(-X)$. Equality of the polynomials would contradict reducedness. For odd primes $p$ one has $`Q_p(X)=(-1)^d P_p(-X)`$. Put $t=p/Y$. On every fixed closed subinterval of $(0,1)$ of positive length, all but a vanishing proportion of the primes with $t$ in that interval satisfy

~~~math
  \boxed{\begin{aligned}
     \frac{\ln|\mathop{\mathrm{disc}}P_{2p}|}{dW}
           &\le\min\left(1,\frac{1+3t}{3(1-t)}\right)+o(1),
     \\ \frac1{dL}\sum_{q\ne p}u_q R(P_p,Q_q)
           &\ge (3t-1)_+-o(1).
  \end{aligned}}                                                       \tag{15}
~~~

Thus the discriminant estimate improves on the direct bound for $`t<1/3`$. For $t>1/3$ a positive part of the mixed row is forced off the diagonal even for this sign twist.

Indeed (8) remains valid with $`\sum_pu_p^2\ln|\mathop{\mathrm{disc}}P_p|`$ added to its left side by (6). On the specified interval $`u_p\gg 1/Z`$ and there are $\asymp Z^2$ primes. Hence $`\ln|\mathop{\mathrm{disc}}P_p|=o(dW)`$ with the stated exceptions. For every odd prime the diagonal product satisfies

~~~math
     \ln|\mathop{\mathrm{Res}}(P_p,Q_p)|
       =d\ln2+\ln|\mathop{\mathrm{disc}}P_{2p}|-\ln|\mathop{\mathrm{disc}}P_p|.
~~~

In fact the diagonal root pairs contribute $2^d$ in absolute value since the roots are units, and every unordered pair of distinct roots $z,y$ of $`P_p`$ contributes $`|z+y|^2=|z^2-y^2|^2/|z-y|^2`$. By (3) and nonnegativity,

~~~math
          u_p\ln|\mathop{\mathrm{Res}}(P_p,Q_p)|
            \le u_p R(P_p,Q_p)\le dL\big((1+3t)/2+o(1)\big)
~~~

outside a vanishing proportion. This gives the fraction in the first line of (15). For the bound by one, use (6) for $`P_{2p}`$ at $\tau=\delta$ and $`2pH_P=o(W)`$.

For the second line we need an upper bound on the diagonal **including** the correction. The inequality $`\ln_+(\delta/\Delta)\le C_\delta+\mu`$ holds for each pair, and the sum of $\mu$ on these pairs is at most $`2dpH_P=o(dW)`$ since $`\mu\le|r|`$. Equations (5)–(6) at $\tau=\delta$ and Cauchy–Schwarz give $`R_\delta(P_p,Q_p)\le(1+o(1))dW`$ uniformly. Therefore $`u_pR(P_p,Q_p)\le(3(1-t)/2+o(1))dL`$. Subtract this from the row estimate (3) and use nonnegativity to obtain (15).
