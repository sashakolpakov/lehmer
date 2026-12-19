# A single power and a Tauberian bound for the minimum ordinary support

We use only counts of distinct subset sums. The main estimate controls a decrease of the minimum between **different** bit lengths by the loss in concatenating blocks at **one** multiplier. That loss can in turn be bounded using one fixed power of the same multiplier.

## The finite experiment

Write

~~~math
      Y_l(x)=\#\left\{\sum_{i=0}^{l-1}\epsilon_i x^i:
                                  \epsilon_i\in\{0,1\}\right\}.
~~~

Fix an integer $k\ge2$. At $n=2^j$ take all primes $p$ of bit length $n^2$ and all $x$ of order at least $n^2$ in their multiplicative groups. Choose any pair minimizing $Y_n(x)$. Define

~~~math
 \begin{aligned}
     S_j&=\ln Y_n(x),\qquad s_j=S_j/n,
     \\ b_j(k)&=1-\frac{\ln Y_{kn}(x)}{kS_j},\qquad
     d_j(k)=1-\frac{\ln Y_n(x^k)}{kS_j}.
 \end{aligned}
~~~

The two losses satisfy $0\le b_j(k)\le d_j(k)\le1$ since the stride-$`k`$ positions are among the $kn$ positions, and $k$ consecutive blocks give at most $Y_n(x)^k$ sums.

The desired conclusion concerns **all** sufficiently large odd primes $p$, $m=\lceil\log_2 p\rceil$, and every multiplier of order at least $m$. It asks for $Y_m(x)\ge\exp(c m)$ with an absolute $c>0$. The longer prime bit length in the test allows exact comparison of different widths.

## Bounds and the two series

**Theorem.** For every sufficiently large fixed integer $k$ put $l=\lceil\log_2 k\rceil$. Eventually $s_j$ is nonincreasing. Whenever $s_j\le1/(100k)$ and $j$ is sufficiently large in terms of $k$,

~~~math
   \boxed{\displaystyle
     c\,\frac{s_{j-1}-s_j}{s_j}\ \le\ b_j(k)
                  \le\ \frac{2^l}{k}\frac{s_j-s_{j+l}}{s_j}.}                      \tag{1}
~~~

Here $c>0$ is absolute. In particular the following estimates hold unconditionally for $J$ large, with any fixed starting index at which the choices are available,

~~~math
     \sum_{j\le J} b_j(k)\le 2l\ln(1/s_{J+l})+O_k(1)
                    \le 6l\ln J-6l\ln\ln J+O_k(1),
       \qquad \sum_j s_j b_j(k)<\infty .                              \tag{2}
~~~

The first inequality in (2) uses only the upper bound in (1), which holds without the size condition on $s_j$.

For every sufficiently large fixed **odd prime** $k$, each of the following two bounds is equivalent to the desired uniform exponential growth.

~~~math
 \boxed{\displaystyle
      \sup_{0\lt z<1}\sum_j b_j(k)z^j<\infty,\qquad
      \sup_{0\lt z<1}\sum_{j:\ s_j\le 1/(100k)} d_j(k)z^j<\infty .}        \tag{3}
~~~

The first equivalence works also for composite $k$ and with arbitrary choices among the ordinary minimizers. The second needs only the counts at width $n$. The size restriction there avoids asking for $k$ times the original rate when that would exceed the capacity of one binary word.

A sufficient estimate allowing a divergent weighted sum is

~~~math
        \sum_j j^3 s_j b_j(k)e^{-tj}
                       =o\big((\ln(1/t))^4\big)\qquad(t\downarrow0).    \tag{4}
~~~

It also suffices with $d_j(k)$ in place of $b_j(k)$ on the restricted indices. The convergence in (3) and the upper bound in (4) remain open.

## Lifting the counts and comparing widths

Use the [finite and algebraic minimization argument (4)](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md). It applies to log support in place of Shannon entropy. For clarity let $S_m(\alpha)=\ln Y_m(\alpha)$ in the algebraic model. Eventually

~~~math
                    n s_j=\min_\alpha S_n(\alpha)
~~~

over nontorsion algebraic units. Moreover the **same** partition of all words of length $kn$ can be used at the chosen prime and some minimizing unit, and conversely every minimizing unit admits such a reduction.

Indeed there are only finitely many partitions at width $n$. The fixed degree-ten example has log support per bit below $0.17$ eventually by the embedding upper bound in the cited proof. Each native minimizer therefore has a collision and degree below $n$, and log measure below $0.4$ by the collision estimate there. The same uniform prime estimate as there gives a reducing root of order at least $n^2$ in the indicated prime interval. Conversely a modular minimizer has a collision. A monic irreducible factor of its trimmed difference vanishing at $x$ has constant coefficient of modulus one and degree below $n$. A cyclotomic factor would have order at least $n^2$ and degree greater than $n$. Each unit obtained in either direction has measure at most $\sqrt n$ by the binary difference. Every nonzero difference at that unit through width $kn$ has absolute norm at most

~~~math
                     (kn)^n(\sqrt n)^{kn}\lt p
~~~

eventually for fixed $k$. This follows by bounding the difference at each conjugate. Hence reduction preserves the full partition and also the stride-$`k`$ restriction.

For each unit, subadditivity at doubled widths shows its normalized log support decreases along the dyads. This proves monotonicity of the minima. At the lifted minimizing unit $\alpha$ split $2^l n$ into one block of length $kn$ and $2^l-k$ blocks of length $n$. Then

~~~math
       2^l n s_{j+l}\le S_{kn}(\alpha)+(2^l-k) S_j.
~~~

This proves the upper bound in (1), including for $k$ that do not divide $2^l$.

Let $`H_*`$ denote the infimum of positive log measures of nontorsion algebraic units. By the fixed-unit embedding upper bound $`\lim s_j\le H_*`$. For the reverse near zero, the [common polynomial estimate](the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#passing-to-support-for-the-actual-gcd) gives, whenever $s_j$ is sufficiently small, a monic polynomial $F$ of degree $D<n$ with unit constant term, divisible by the minimal polynomial of $\alpha$. Write

~~~math
             H=\ln M(F),\qquad X=S_j-nH .
~~~

Then $`H_*\le \ln M(\alpha)\le H\le s_j`$ and

~~~math
                         E_F(n)+D\ll X,                               \tag{5}
~~~

where $E_F(r)$ is the log volume of the first $r$ coefficient shifts minus $rH$. Here $\ln M(\alpha)$ denotes the log measure of the minimal polynomial. In particular $\lim s_j=0$ exactly when $`H_*=0`$, equivalent to failure of the [uniform growth assertion](../2026-12-18/the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md). Also the [degree bound (4)](../2026-12-18/the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#comparing-consecutive-minima) gives $s_j\gg(\ln j/j)^3$, since $\deg\alpha<n$ in the small range. This proves (2) by telescoping and $1-u\le-\ln u$ for $0<u\le1$.

## How one multiplier pays for the preceding drop

The same polynomial controls both a shorter and a longer word. By the [recurrence volume bound (8)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space), for $m\ge D$,

~~~math
                    S_m(\alpha)\le mH+C(E_F(m)+D).                     \tag{6}
~~~

Indeed the remainder modulo $F$ determines the reading at $\alpha$, and the excess is nondecreasing. We have $D\ll X\le ns_j$. For sufficiently small $s_j$, take $m=n/2$ in (6) and use (5) to obtain

~~~math
                 n(s_{j-1}-s_j)\ll X.
~~~

Next the [logarithmic comparison of widths (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
       E_F(kn)+D\ll(E_F(n)+D)
               \left(1+\frac{\ln k}{\ln(n/D)}\right).
~~~

Consequently

~~~math
     S_{kn}(\alpha)\le knH+C'X\left(1+\frac{\ln k}{\ln(n/D)}\right).
~~~

For all sufficiently large $k$ the multiplier of $X$ on the right is at most $k/2$, uniformly since $n/D\ge2$. Taking $k$ large enough also ensures that $1/(100k)$ is below all fixed smallness thresholds. We have proved

~~~math
            b_j(k)\ge X/(2S_j)\gg (s_{j-1}-s_j)/s_j .                 \tag{7}
~~~

This proves (1). In the case $s_j\to0$ the sum of the rightmost ratios diverges by $\ln u\le u-1$. More precisely the partial sums of $b_j(k)$ are then bounded above and below by positive multiples depending on $k$ of $\ln(1/s_J)$ for large $J$, since $s_{J+l}\ge 2^{-l}s_J$ by monotonicity of the unnormalized minima. In the case $\lim s_j>0$, (2) gives convergence of the block series. Nonnegativity makes boundedness at the Abel boundary equivalent to convergence.

## Why one fixed prime stride suffices

Suppose $\lim s_j>0$. If the cap in (3) eventually excludes all terms there is nothing to prove. Otherwise $s_j\le1/(100k)$ eventually by monotonicity. We have $`s_j\to H_*>0`$ by (5) and the fixed-unit upper bound.

Every minimizing unit $\alpha$ has gcd one among the positive exponents of its minimal polynomial. Indeed if the polynomial is $Q(X^a)$ with $a>1$, put $\beta=\alpha^a$. The sum at $\alpha$ splits into the $a$ residue classes of the positions, independently over $\mathbb Q(\beta)$ since $1,\ldots,\alpha^{a-1}$ are linearly independent over this field. Hence the product of the counts at $\beta$ for these class lengths equals the original count. Splitting a consecutive word at $\beta$ into blocks of precisely those lengths gives at most that product. By minimality equality must hold.

But $S_n(\beta)<n\ln2$, so there is a nonzero polynomial with coefficients in $`\{-1,0,1\}`$ of length at most $n$ vanishing at $\beta$. Take one of shortest length, which is at least two. Place it across the first interior block boundary by shifting within the word of length $n$. This is possible since $a\le\deg\alpha<n$. Its part in the first block gives a nonzero value by minimality of length. Thus two distinct tuples of block values give the same sum, contradicting equality.

For this minimizer $H=\ln M(\alpha)$ eventually. Otherwise $F$ would contain at least two nontorsion factors counted with multiplicity, giving $`s_j\ge H\ge2H_*`$. Also $\alpha^k$ has the same degree as $\alpha$. To see this write $K=\mathbb Q(\alpha)$, $L=\mathbb Q(\alpha^k)$, $e=[K:L]\le k$. If $e=k$, the minimal polynomial of $\alpha^k$ evaluated at $X^k$ would be the minimal polynomial of $\alpha$, already excluded. If $1<e<k$, choose integers $v,w$ with $ev+kw=1$ since $k$ is prime. Then

~~~math
          \gamma=\mathrm{Norm}_{K/L}(\alpha)^v (\alpha^k)^w\in L,
                          \qquad \gamma^k=\alpha^k .
~~~

Thus $\gamma$ is a nontorsion unit with $`\ln M(\gamma)\le H/e<H_*`$. Indeed $\gamma,\alpha$ differ by a root of unity, so they have the same log measure divided by degree, as seen by averaging over all embeddings of $K$. This contradiction proves $\ln M(\alpha^k)=kH$.

Now $kH\le1/100$. The [support inequality (2)](an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) gives $S_n(\alpha^k)\ge nkH$. Indeed apply it at an arbitrarily large multiple $bn$ with initial width one, use $S_{bn}(\alpha^k)\le b S_n(\alpha^k)$ and send $b$ to infinity for this fixed unit. Lifting preserved the stride count. Consequently

~~~math
                   d_j(k)\le X/S_j\le 2b_j(k) .                        \tag{8}
~~~

The upper bound in (1) now gives summability. Conversely, if $s_j\to0$, then $d_j(k)\ge b_j(k)$ and (7) prove divergence on the restricted indices. This proves the second equivalence in (3).

## A weighted Abel estimate

For the contrapositive of (4), suppose $s_j\to0$. Let $c_j=s_j b_j(k)$ or take $c_j=s_j d_j(k)$ on the restricted indices and zero elsewhere. By (1) and telescoping, for every large $J$,

~~~math
               \sum_{j>J} c_j\gg s_J\gg (\ln J/J)^3.                   \tag{9}
~~~

For the block choice the tail is also at most $2l s_J$ by (1). Suppose $\sum_j j^3 c_j e^{-tj}=o(\ln^4(1/t))$. Taking $t=1/J$ gives $P(J)=\sum_{j\le J}j^3 c_j=o(\ln^4 J)$ by positivity. For any fixed large $J_0$,

~~~math
 \begin{aligned}
  \sum_{J_0\le i\le J}i^2\sum_{j>i}c_j
    &\ll P(J)+J^3\sum_{j>J}c_j
    \\ &\le P(J)+\sum_{a\ge0}2^{-3a}P(2^{a+1}J)
     =o(\ln^4 J).
 \end{aligned}
~~~

The last step uses summability of $2^{-3a}(1+a)^4$. But (9) makes the left side at least a positive constant times $\sum_{J_0\le i\le J}(\ln i)^3/i\gg\ln^4 J$. This proves the sufficient condition.

Thus a putative vanishing rate forces a specific amount of loss at the very multipliers minimizing ordinary support. Bounding that loss from above at the scale of (4) would settle the question.

## Choosing the prime by an integer comparison

There is a version with no unspecified cutoff for the test. Use the same arbitrary minimizing pair $(p,x)$ at each width. With $B=10^{24}$ define

~~~math
         k_j=\max\big(\{1\}\cup
           \{q:\ q\text{ prime},\ Y_n(x)^{Bq}\le 2^n\}\big).
~~~

Then uniform exponential growth holds **if and only if**

~~~math
       \boxed{\displaystyle
           \prod_{j\ge j_0}
              \left(\frac{Y_n(x^{k_j})}{Y_n(x)^{k_j}}\right)^{1/n}
                                                        >0 .}          \tag{10}
~~~

Here $n=2^j$ in each factor, and the choice $k_j=1$ just gives one. The constant $B$ is a conservative choice to stay in an explicit range for the determinant estimate. The proof below also gives the equivalence for the convergence of $\sum_j d_j(k_j)$.

### An explicit range for the comparison

We verify that (5) and (6) can be used whenever $s=s_j\le10^{-24}$, with some monic $F$ divisible by the minimal polynomial of the minimizing unit. Only the range of validity needs to be explicit. No constants in the resulting comparison enter (10).

Work at $\alpha$ and write $B_t(w)$ for the minimum of $`(w-\mathop{\mathrm{rank}}M)t+\ln\det M`$ on sublattices of the integer relation lattice of width $w$. Put $u=\ln\sqrt2$, $\sigma=4 B_u(n)/n$. Thus $2s\le\sigma\le192s$ by the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). Use greatest rank at ties. Write $r$ for the codimension of the minimizer at $\sigma$ in width $n$. As in [the tail replacement proof (2)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#replacing-a-tail-after-rounding), $1\le r\le 2\sigma n$. Indeed the minimizer in width $n/2$ is nonzero, and padding makes every site active at width $n$. The native kernel is saturated and the quotient projection bound is unchanged.

At threshold $u$ the codimensions from width $n$ onward are positive and nonincreasing by padding, starting at most $r$. At some width $n\le m\le n+r$ two consecutive ones agree. As in [the choice of polynomial](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#choosing-the-polynomial), the minimizer at $m$ consists of all fitting multiples of a primitive $F$ of degree $D\le r$. Saturation is automatic for the native kernel. We have $F(\alpha)=0$, and $F$ divides the rows at width $n$ and threshold $\sigma$ by nesting. Jensen on their echelon residuals gives $H=\ln M(F)\le\sigma$, so the end coefficients are units. Choose the leading one positive.

In this setting the cited tail replacement inequality gives for $0\le i\le n$

~~~math
             X=S_j-nH\ge S_i(\alpha)-iH+
                     \frac r2\ln\frac1{\sigma+i/r}-20r .             \tag{11}
~~~

The argument there only uses the kernel of the reading, preservation of the number of outputs when bits become signs, and the estimate on the volume of the projected input cube. The latter applies also when the projected relation lattice has lower rank, by summing the Gaussian in its span. To check the constants, $\sigma\le10^{-14}$ suffices for the triangular construction. The projected input volume is at least $400^{-r}$. In the error ellipsoid use $`\mathop{\mathrm{vol}}\mathbb B_r\le(5/\sqrt r)^r`$. The logarithmic loss per dimension is at most $\ln(400\cdot 5\sqrt2\cdot2040)+H<20$. Thus $X\ge r$ by $i=0$, since $\sigma\le192\cdot10^{-24}$.

Take $\lambda=10^{-14}$ and let $i+1$ be the first width with nonzero minimizer at threshold $\lambda$. It is at most $n/3$ for large $n$ since $B_\lambda(n)\le48ns$ and restriction cannot increase the cost. We have $S_i(\alpha)\ge i\lambda/48$ and $H\le\sigma\le\lambda/96$. Using $\ln(1+t)\le\lambda t/96+37$ for $t\ge0$ in (11) gives

~~~math
                  X\ge i\lambda/192-39r .
~~~

Thus $(i+1)\lambda\ll X$. The [early relation bound (3)](one-early-relation-and-the-entire-determinant-increase-at-all-later-widths.md#how-early-a-polynomial-suffices) gives $B_u(n)-nH\le X+(2+4\lambda)(i+1)\lambda\ll X$. As in the native argument for (5), its saturation step is automatic and its projected Gaussian count works in the span of the projected lattice. Finally $B_u(m)\le B_u(n)+u r$ by padding, so $E_F(m-D)\le B_u(n)-nH+(u+H)r$. By monotonicity and subadditivity $E_F(n)\le2E_F(m-D)$ as $m-D\ge n/2$. This proves (5). The recurrence estimate (6) has no further smallness threshold.

If necessary to use the width comparison, multiply both arguments $n,kn$ by a fixed large integer $a$. Monotonicity gives $E_F(kn)\le E_F(akn)$ and subadditivity gives $E_F(an)\le a E_F(n)$. Thus the same comparison up to an absolute factor applies throughout this explicit range. In particular there is an absolute integer $K$ for which

~~~math
                X/(2S_j)\le b_j(K)\le
                   2(s_j-s_{j+\lceil\log_2 K\rceil})/s_j              \tag{12}
~~~

whenever $s_j\le10^{-24}$ and $j$ is sufficiently large. The test in (10) does not use $K$.

### Proof of the product criterion

The negative log of the factor in (10) is $k_j s_j d_j(k_j)$. If $s_j\to0$, then $k_j\to\infty$ and $k_j s_j$ stays between two positive absolute constants by Bertrand's postulate. The degree lower bound on $s_j$ gives $k_j=O(j^3)$, so the norm comparison through width $k_j n$ still holds. In (7) the coefficient $C'(1+\ln k_j/\ln(n/D))$ is eventually less than $k_j/2$, even using just $n/D\ge2$. Therefore

~~~math
                 d_j(k_j)\gg (s_{j-1}-s_j)/s_j ,
~~~

and both the sum of the deficits and the negative log of the product diverge.

If $\lim s_j>0$, then $k_j$ stabilizes by monotonicity. If its final value is one, the tail contributes nothing. Otherwise write $q$ for this fixed prime. We have $s_j\le10^{-24}$ eventually and $q s_j\le(\ln 2)/B$. The proof of (8) through its first inequality applies, including for $q=2$. Indeed only primality is needed in the norm argument. With the polynomial of (11) this gives $d_j(q)\le X/S_j$. By (12) the latter terms are summable, as $s_j$ stays bounded away from zero. This proves (10).

## A block test at the first power of two

The block version permits a simpler choice with no small constants. At the minimizer let $K_j$ be the least power of two at least two for which

~~~math
                       Y_n(x)^{K_j}\ge 2^n .
~~~

Thus $\ln 2\le K_j s_j\le2\ln 2$. Write $b_j=b_j(K_j)$, $u_j=s_j b_j$. For every sufficiently large $J$ we have the unconditional tail bound

~~~math
 \boxed{\displaystyle
      \sum_{j\ge J}u_j
          \le \frac{s_J}{\ln2}
                        \left(1+\ln\frac{2\ln2}{s_J}\right).}          \tag{13}
~~~

Each condition below is equivalent to the desired uniform growth.

~~~math
    \sum_j b_j<\infty,\qquad
         \prod_j\left(\frac{Y_{K_j n}(x)}
                            {Y_n(x)^{K_j}}\right)^{1/n}>0 .           \tag{14}
~~~

For the proof, $K_j=O(j^3)$ by the degree estimate, so exact lifting still holds. Now $l_j=\log_2 K_j$ is nondecreasing eventually. Using the same unit at the later dyadic width gives

~~~math
       u_j\le s_j-s_{j+l_j}=\sum_{i=j}^{j+l_j-1}(s_i-s_{i+1}).
~~~

Each difference is counted at most $l_i$ times since $l_j\le l_i$ when $j\le i$. As $l_i\le\log_2(2\ln2/s_i)$, the sum is at most $`\int_0^{s_J}\log_2(2\ln2/v)\,dv`$. This proves (13).

If the rates stay bounded below, (13) proves summability of $b_j$. If $s_j\to0$, then $K_j\to\infty$, and the proof of (7) still gives $u_j\gg s_{j-1}-s_j$. In particular $\sum_{j\ge J}u_j\gg s_J$ in this case, and $\sum_j b_j$ diverges by logarithmic telescoping. Finally the negative log of each factor in (14) is $K_j s_j b_j$, between $(\ln 2)b_j$ and $(2\ln 2)b_j$.

Thus the weighted series in (13) always converges. Removing precisely the factor $s_j$ from its summands is the unresolved estimate.
