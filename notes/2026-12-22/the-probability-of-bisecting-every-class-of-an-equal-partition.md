# The probability of bisecting every class of an equal partition

Partition all $n$ positions uniformly into $q$ labelled classes of the same even size $k=n/q$. Write $W$ for the fraction of the $2^n$ signings for which **each** class separately has zero signed count and zero signed sum of powers. Thus $W>0$ means every class can be bisected into halves of equal sum. Set $`W^0=\mathbf1_{\{W>0\}}`$.

## The threshold for existence

Use the [long factorial widths](the-exact-cost-of-splitting-a-complementary-signing-into-colours.md#a-single-coefficient-with-equal-colour-sizes) of nontorsion units with no torsion quotients between distinct conjugates, $H=\ln M(\alpha)\to0$ and $qH\to u\in(0,\infty)$. As there, the starting length may depend on the unit. Everything transfers to their reductions at primes of the same bit length. Write

~~~math
               \Phi(u)=
                \begin{cases}u&u\le1,\\1+\ln u&u\ge1.\end{cases}
~~~

Then

~~~math
       \boxed{\displaystyle
       -\frac1n\ln\Pr(W>0)\longrightarrow
                                (\Phi(u)-\ln2)_+.}                     \tag{1}
~~~

In particular the transition is at $u=\ln2$. At this point $\mathbb EW=2^{-n+o(n)}$, yet the probability of at least one solution is $e^{-o(n)}$.

For $s\ge0$ put $L(s)=\lim n^{-1}\ln\mathbb E W^s$. We will prove

~~~math
 \boxed{\begin{aligned}
 L(s)&=-s\Phi(u)-(1-s)(\Phi(u)-\ln2)_+ &&(0\le s\le1),
 \\ L(s)&=-(s-1)\ln2+
      \max_{\substack{x,y\ge0\\ x+y\le1}}
      \{\ln(x+2^{s-1}y)-u(x+sy)\} &&(1\le s\le2),
 \\ L(s)&=-\Phi(su) &&(s\ge2).
 \end{aligned}}                                                     \tag{2}
~~~

These are the same rates per position as for one uniform class taken alone. Here distinct classes must cover every position without overlap. For upper bounds we control the dependence by relative entropy. For lower bounds a change of probabilities on two groups of colours is needed between moments one and two.

## The cost of requiring disjointness

Let the labels be independent uniform choices on $[q]$, $q\ge2$, without fixing sizes for now, with $`A_j`$ the sites of label $j$. For all nonnegative functions $`f_j`$ of individual sets,

~~~math
       \boxed{\displaystyle
         \mathbb E\prod_j f_j(A_j)
                \le \prod_j(\mathbb E f_j(A_j)^b)^{1/b},
                   \qquad b=\frac{\ln q}{\ln q-1+1/q}.}             \tag{3}
~~~

Write $a=1/q$, $d(t)=t\ln(t/a)-t+a$, $r(t)=(1-t)\ln((1-t)/(1-a))+t-a$ with the usual endpoint conventions. The ratio $r(t)/d(t)$ increases on $[a,1]$. Indeed both functions and their first derivatives vanish at $a$, and $r''/d''=t/(1-t)$ increases. Two successive weighted averages from $a$ give the assertion. On $[0,a]$ the ratio is at most $a/(1-a)$ by the same second derivative comparison. Thus $r\le (b-1)d$ by evaluation at one. For an arbitrary law $p$ on the labels this gives

~~~math
       \sum_j D(\mathop{\rm Ber}(p_j)\Vert\mathop{\rm Ber}(a))
              \le b D(p\Vert\mathop{\rm Unif}([q])).                 \tag{4}
~~~

Indeed the sum of the $`d(p_j)`$ is the divergence on the right before the factor $b$.

For any joint law $P$ on label sequences with marginals $`P_j`$ on the masks, let $U$ and $`U_j`$ be the corresponding unrestricted product reference laws. Apply (4) at each site conditional on the preceding labels. Conditioning just on the preceding bits of mask $j$ decreases its expected divergence by convexity. The chain rule now gives $`\sum_j D(P_j\Vert U_j)\le b D(P\Vert U)`$. Take $P$ proportional to $`\prod_j f_j(A_j)`$ under $U$ if the normalizer is positive. Its log normalizer is

~~~math
       \sum_j\mathbb E_P\ln f_j-D(P\Vert U)
       \le b^{-1}\sum_j\left(\mathbb E_{P_j}\ln f_j^b-D(P_j\Vert U_j)\right)
       \le b^{-1}\sum_j\ln\mathbb E_{U_j} f_j^b,
~~~

by nonnegativity of divergence from the tilted mask laws. This proves (3).

Let $w(A)$ be the fraction of signings which work on $A$. Apply (3) to $`f_j(A)=\mathbf1_{\{|A|=k\}}w(A)^s`$. The probability of the equal sizes is at least $(n+1)^{-q}$ by the multinomial mode. Since $0\le w\le1$, writing $`\mathbb E_k`$ for a single uniform $k$-set gives

~~~math
     \frac1n\ln\mathbb E_{\rm equal}W^s
           \le \frac{q\ln(n+1)}n+\frac1{kb}\ln\mathbb E_k w(A)^s .
~~~

Here $b\to1$, $q\ln(n+1)=o(n)$ and $k/(nH)\to1/u$. Hence for $s\ge1$ the [one-set moment formulas (1) and (2)](../2026-12-20/the-real-moments-between-one-and-three-signings.md#the-rates) give exactly the upper bounds in (2), after dividing their rates by $1/u$.

## Two estimates for unequal colour probabilities

For the lower bounds we first use independent colours on a long admissible interval, with probabilities $`p_j\ge H`$, $qH\to u>0$. Let $`W_I`$ be the product of $`w(A_j)`$ just over colours $j\in I$. We have

~~~math
       \frac1n\ln\mathbb E_p W\ge -qH-o(1),\qquad
       \frac1n\ln\mathbb E_p W_I\le -|I|H+o(1).                     \tag{5}
~~~

We detail the changes from the [equal probability argument](the-exact-cost-of-splitting-a-complementary-signing-into-colours.md#paying-for-every-colour-and-every-site).

For the first inequality take the same nearly full set $J$ with $\ln w(J)\ge-nH-o(nH)$ and a fixed successful signing of its complement of size $O(nH^{1/4})$. Give the complement a least probable colour of probability $`p_*\in[H,1/q]`$, excluded from $J$. The probability cost of this restriction and the fixed signs is

~~~math
                    (p_*/2)^{n-|J|}(1-p_*)^{|J|}=e^{-o(n)}.
~~~

The other probabilities renormalized on $J$ are still at least $H$. In the [merging inequality](the-exact-cost-of-splitting-a-complementary-signing-into-colours.md#merging-colours-without-rounding-their-number-up), the smallest unpaired mass at every odd step lies in $[H,1/3]$. Its expected return probability is at most $`B_H(J)\le e^{-nH+o(nH)}`$. Thus the same iteration with $`m=2^{\lceil\log_2(q-1)\rceil}`$ gives a lower bound $`w(J)^m/B_H(J)^{m-(q-1)}`$, proving the first part of (5).

For the second part, the union of colours outside $I$ is unconstrained and has mass $`p_0=1-\sum_{j\in I}p_j`$. Apply the [finite phase approximation](the-exact-cost-of-splitting-a-complementary-signing-into-colours.md#a-finite-upper-bound-for-any-target) at $t=1$ to

~~~math
                 y_i=p_0+\sum_{j\in I}p_j\chi_j(v_i).
~~~

This bounds any target conditional on any fixed signs, hence also their average. The same net works since these vectors are convex combinations of phase vectors including the trivial one, and the sampling can use their given probabilities. The constant term in the real part after multiplication by a unit phase is at most $`p_0`$. With $\delta=H^{1/3}$ the result is

~~~math
   \frac1n\ln\mathbb E_p W_I
         \le -1+p_0+\sum_{j\in I}P_\alpha(p_j)+o(1)
         \le -|I|H+o(1),
~~~

since $`P_\alpha(p_j)\le p_j-H+o(H)`$ by the Lipschitz bound at $H$.

## Attaining the real moments

We return to independent uniform labels, still without fixing sizes. For any $s\ge1$, restricting to the first $\ell=\min(q,\lfloor 1/(sH)\rfloor)$ colours and applying Jensen to the [first moment](the-exact-cost-of-splitting-a-complementary-signing-into-colours.md#a-change-of-rate-at-one) there gives

~~~math
       \liminf\frac1n\ln\mathbb E W^s
          \ge \lim\left(\ln(\ell/q)-s\Phi(\ell H)\right)=-\Phi(su).
~~~

This suffices for $s\ge2$ and at $s=1$. Another lower bound follows from $W^s\ge2^{-(s-1)n}W$, giving $-(s-1)\ln2-\Phi(u)$.

For $`1<s<2`$ put $c=2^{s-1}$ and $v=(s-1)/(c-1)>1$. In (2) the two lower bounds handle the two axes $x=0$ and $y=0$ respectively. For a fixed $z=x+cy$ the cost $x+sy$ is minimized by using as much $x$ as possible, since $s>c$. An optimum off the axes must therefore have $x+y=1$, $`1<z<c`$. Differentiating $\ln z-u(1+v(z-1))$ then gives $z=1/(uv)$.

Choose $`q_1=\lfloor xq\rfloor`$ colours of type one and give the rest type two. Write $`x_q=q_1/q`$, $`y_q=1-x_q`$, $`z_q=x_q+cy_q`$. Use the biased law with respective per-colour probabilities $`1/(qz_q)`$ and $`c/(qz_q)`$. Even the smaller is $(v+o(1))H>H$. Write $`N_1,N_2`$ for the numbers of sites of each type and $`W_1,W_2`$ for the separate fractions of good signings on those sites. With the expectation on the left uniform, changing measure gives

~~~math
 \begin{aligned}
    \mathbb E W^s
      &= z_q^n\mathbb E_p[c^{-N_2} W_1^s W_2^s]
      \\ &\ge (z_q/c)^n\mathbb E_p[W_1 W_2^s]
      \\ &\ge (z_q/c)^n\frac{(\mathbb E_p W)^s}{(\mathbb E_p W_1)^{s-1}} .
 \end{aligned}
~~~

Indeed $`W_1^s\ge c^{-N_1}W_1`$, then apply Jensen under the law weighted by $`W_1`$. By (5) the lower rate in log probability is at least

~~~math
            \ln(z/c)-su+(s-1)xu
               =-(s-1)\ln2+\ln(x+cy)-u(x+sy),
~~~

as needed. These lower bounds hold at the shorter admissible width $n/q$ as well. The [cyclic permutation of size vectors across blocks](the-exact-cost-of-splitting-a-complementary-signing-into-colours.md#a-single-coefficient-with-equal-colour-sizes) works verbatim for real $s>0$ since concatenation gives $`W_{\rm total}\ge\prod W_{\rm block}`$. This proves (2) for $s\ge1$ under the required equal sizes.

## Removing the weight on the successful sets

Put $`L_n(s)=n^{-1}\ln\mathbb E W^s`$, always with equal sizes. Its convexity extends down to zero under our convention. The right derivative of (2) at one is

~~~math
                      L'(1+)=-\min(\ln2,\Phi(u)).
~~~

Indeed at one the maximizing points have $`x+y=\min(1,1/u)=a_0`$. The partial derivative there is $`-\ln2+y(\ln2/a_0-u)`$. Maximize over $`0\le y\le a_0`$ to get the stated number. Evaluating at fixed maximizers gives the lower derivative bound, and any limit point of maximizers as $s\downarrow1$ maximizes at one, giving the upper bound.

For $`0\le s<1`$ and $\epsilon>0$ convexity gives

~~~math
 L_n(s)\ge L_n(1)-(1-s)\frac{L_n(1+\epsilon)-L_n(1)}{\epsilon}.
~~~

On the other hand Jensen and $W\ge2^{-n}$ on success imply $`L_n(s)\le\min(s L_n(1),L_n(1)+(1-s)\ln2)`$. Pass to the limit first in the widths and units, then as $\epsilon\downarrow0$. The bounds coincide, proving (2) and in particular (1).

## A finite test with exactly one completion

At an odd $n$-bit prime $p$ take a multiplier $x$ of order above $p^{1/3}$. Use the powers $1,x,\ldots,x^{n-1}$ modulo $p$, with signed counts still in the integers. A prescription fixes signs at some specified positions **before** the uniform ordered partition into $q$ equal classes is drawn. Let $U$ be the event that exactly one signing consistent with the prescription returns separately on every class.

**Finite criterion.** Uniform exponential growth of ordinary binary subset sums is equivalent to the following bound. There exist constants $\eta>0$, $Q\ge2$ and infinitely many integers $j$ such that for $n=j!$, every such $p,x$, every $q\ge Q$ dividing $n/2$ and every prescription of at most $\eta n$ signs,

~~~math
                         \Pr(U)\le e^{-\eta n}.                       \tag{6}
~~~

One direction follows from the [dissociated subset bound](the-exact-cost-of-splitting-a-complementary-signing-into-colours.md#a-finite-test-by-existence-at-equal-sizes) even without uniqueness or any limit on the number of prescriptions.

For the converse suppose growth fails. Take the same sequence of reductions as in that argument, at every sufficiently large factorial width, and put

~~~math
          g=\frac1n\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,
                    \qquad q=\left\lfloor\frac{\ln2}{g}\right\rfloor.
~~~

Since $g/H\to1$, we have $qH\to\ln2$, $q\to\infty$ and $2q\mid n$ by the choice of widths. Put $T=2^n W$, the number of successful signings before prescriptions. At this threshold (1) and (2) give

~~~math
               \Pr(T>0)=e^{-o(n)},\qquad \mathbb ET=e^{o(n)}.
~~~

At least half of the successful probability therefore has $1\le T\le2\mathbb ET/\Pr(T>0)=e^{o(n)}$. For each such partition choose a prescription isolating just one of its solutions. While two or more remain, take a coordinate on which the surviving signings disagree and prescribe its less frequent sign, breaking ties arbitrarily. This retains at least one signing and at most half. After at most $`\lfloor\log_2 T\rfloor`$ steps one remains.

The total number of prescriptions using at most $h=o(n)$ sites is at most $`\sum_{i\le h}\binom ni2^i=e^{o(n)}`$. Hence **one fixed prescription** on $o(n)$ positions isolates one solution with probability at least $e^{-o(n)}$ over the partition. This contradicts (6). It also shows that sufficiency only requires (6) for the single value of $q$ computed from $g$.

For a completely combinatorial description, a successful signing is unique with its prescribed signs precisely when no class contains a nonempty subset of unprescribed positions with both signed count and signed sum zero. Such a subset could be flipped, and conversely the positions changed by a second solution have this property in each class where it differs, by cancellation of two. This additional restriction distinguishes (6) from a bound on all partitions admitting a solution. The uniform bound (6) remains open.

## An equivalent order of vanishing over two elements

There is also a test with no chosen signs. For a class $A$ use a separate variable $`Y_i`$ at each site. Form the following polynomial over $`\mathbb F_2`$ by extracting one coefficient in the group ring of the additive prime cycle, so that $X^p=1$,

~~~math
     F_A(Y)=[z^{|A|/2}X^0]
            \prod_{i\in A}\left(X^{-x^i}+zY_iX^{x^i}\right).
~~~

Write $\rho(A)$ for its order of vanishing at the all-ones point. Equivalently this is the least total degree present in $`F_A(1+Z)`$, with value $+\infty$ for the zero polynomial. For the whole partition set

~~~math
                          R=\sum_{j=1}^q\rho(A_j).
~~~

**Criterion.** One may replace the event in (6) by $R\le\eta n$ and remove the prescriptions from the statement. The constants may change.

Indeed $`F_A`$ has a different monomial for each successful signing of $A$, recording its plus set. The order at the all-ones point of the product over classes is $R$ by disjoint variables. The coefficient of $`Z^S=\prod_{i\in S}Z_i`$ in that translated product is the parity of the number of solutions having **plus** on $S$. Thus $R$ is the minimum number of all-plus prescriptions needed to make the count odd. It also equals the minimum with arbitrary prescribed signs. Prescribing plus on $B$ and minus on a disjoint $C$ gives parity equal to the sum of these coefficients over $B\subseteq S\subseteq B\cup C$, by inclusion-exclusion modulo two.

In particular any unique completion forces $R$ at most the number of prescribed positions. When growth fails the preceding result gives $R=o(n)$ with probability at least $e^{-o(n)}$ on the indicated inputs. Under growth even $`R<\infty`$ has exponentially small probability for every sufficiently large $q$ by the dissociated subset argument. This proves the criterion.

There is an exact interpretation in terms of Boolean degree. If $`f_A`$ is the multilinear polynomial over $`\mathbb F_2`$ representing the indicator of successful plus sets on the bit cube, then for a class admitting a split,

~~~math
                        \rho(A)=|A|-\deg f_A .
~~~

In fact the coefficient of $Z^S$ above for a single class is the sum of $`f_A`$ on the face with ones fixed on $S$. Summing a monomial over the free bits gives zero unless it uses all those bits. Thus the coefficient vanishes for $`|S|<|A|-\deg f_A`$, and equals one when $S$ is the complement of a highest-degree monomial. In this form the obstruction is a partition on which all class indicators are nonzero and their degrees sum to $n-o(n)$.
