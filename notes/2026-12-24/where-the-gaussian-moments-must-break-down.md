# Where the Gaussian moments must break down

## An order specified by the ordinary subset count

Take an odd prime $p$, set $`n=\lceil\log_2 p\rceil`$, and take $x$ of multiplicative order at least $n$ modulo $p$. Write

~~~math
   S=\ln\left|\left\{\sum_{i\in A}x^i:A\subseteq[0,n)\right\}\right|,
     \qquad s=S/n,\qquad
   X(h)=\sum_{i=0}^{n-1}e^{2\pi\mathrm i h x^i/p},\qquad
   M_r=\mathbb E_h |X(h)|^{2r}
~~~

with $h$ uniform modulo $p$. Thus $`M_r`$ counts ordered pairs of lists of length $r$ with equal sums. Repetitions are allowed. The question is whether $s$ has a uniform positive lower bound.

**Theorem.** If uniform growth fails, there is one sequence of inputs with $s\to0$, $ns^2\to\infty$ and order above $p^{1/3}$ on which, for every fixed $K>1/4$ and $r=\lfloor K ns^2\rfloor$,

~~~math
   \boxed{\displaystyle
      \liminf\frac1r\ln\frac{M_r}{r!\,n^r}
                \ \ge\ \ln(4K)-1+\frac1{4K}.}                        \tag{1}
~~~

For $`0<K\le1/4`$ the right side is to be replaced by zero. The positive bound in (1) uses a short initial interval for part of the list and exact matches on the rest. Using the initial interval for the entire list would lose $1/(4K)$ in the exponent.

In particular the following **single integer inequality** is equivalent to uniform exponential growth. For some absolute $\eta>0$, at every sufficiently large eligible input with $s\le\eta$, require

~~~math
       \boxed{\displaystyle M_r\le(3n/2)^r r!,
                      \qquad r=\left\lfloor S^2/n\right\rfloor .}     \tag{2}
~~~

Indeed at $K=1$ the lower bound in (1) is $\ln4-3/4$, strictly greater than $\ln(3/2)$. Thus (2) rules out the sequence in (1). Conversely a uniform positive lower bound on $s$ allows a smaller choice of $\eta$. We can equally require (2) only for the count with no repetitions within either side.

## The two parts of the list

Use the [arbitrarily long reductions](../2026-12-22/what-one-sum-determines-at-the-matching-length.md#the-choice-of-inputs) under failure of uniform growth. The units $\beta$ have log Mahler measure $H\to0$, degree $D$ and a reduction $\beta\mapsto x$ with $s\sim H$ in natural logs. Choose the reductions long enough that $D\ln(20n)=o(n H^2)$ and $nH^2\to\infty$. This is allowed since for each unit the width can be taken arbitrarily large.

In the first $w$ sites the binary sums take at most

~~~math
                      \exp(wH+D\ln(20n))                              \tag{3}
~~~

values. Before reduction, at each conjugate $z$ their absolute values are at most $`n\max(1,|z|)^w`$. Subdivide real and imaginary coordinates into intervals of length $1/4$, using only one conjugate per complex pair. The norm of a nonzero difference is a nonzero integer, so no two distinct values lie in the same box. Multiplying the coordinate bounds gives (3), and reduction can only identify values.

For $`0<\alpha<1`$, set $j=\lfloor\alpha r\rfloor$ and $w=\lfloor 2j/H\rfloor$. Then $j/w\to0$ and $w/n\to0$. Put exactly $j$ slots of each side in the first $w$ sites, with no repetitions on either side there. Cauchy–Schwarz and (3) lower bound the number of ways for these two partial sums to agree. On the remaining sites use distinct positions with an arbitrary permutation on the opposite side. Writing $`(a)_b`$ for a falling factorial, we obtain

~~~math
  M_r\ \ge\ \binom rj^2 (w)_j^2 e^{-wH-D\ln(20n)}
                                  (n-w)_{r-j}(r-j)! .                \tag{4}
~~~

There is no overcount, since the slots in the first interval are visible in the two lists. We can replace $`(w)_j`$ by $w^j$ and $`(n-w)_{r-j}`$ by $n^{r-j}$ at log cost $o(r)$. After division by $r!n^r$ the right side becomes

~~~math
  \frac{(r)_j}{(j!)^2}
             \left(\frac{4j^2}{nH^2}\right)^j e^{-2j+o(r)}
       = \exp\left(r\left[
           \alpha\ln(4K)-\alpha-(1-\alpha)\ln(1-\alpha)+o(1)\right]\right).
~~~

Maximize at $\alpha=1-1/(4K)$ for $K>1/4$. The choice $j=0$ simply gives $`M_r\ge (n)_r r!`$ at all these orders. This proves (1). It holds even if we require distinct positions on each side.

## A quarter of the positions at the specified order

Pick a uniform pair counted by $`M_r`$. Let $`a_i,b_i`$ count visits to position $i$ on the two sides. Put

~~~math
       L=\sum_i\min(a_i,b_i),\qquad B=\sum_i a_i b_i .
~~~

Thus $L$ is the maximum number of disjoint pairs that can be matched at identical positions. The number $B$ counts all such pairs of slots. On the very same sequence, at every fixed $K>1/4$ put $\mu=1/(4K)$. Then

~~~math
 \boxed{\begin{aligned}
     &\mathbb E L/r\le \mathbb E B/r\le\mu+o(1),
     \\ &\Pr(L\ge br)\le
       \exp\{-r[b\ln(b/\mu)-b+\mu+o(1)]\}\qquad(\mu\lt b\le1).
 \end{aligned}}                                                       \tag{5}
~~~

At $K=1$ the upper bound for the mean is $1/4+o(1)$. It would suffice for uniform growth to prove a lower bound strictly above $1/4$ by any fixed amount for this mean fraction at all sufficiently large inputs with $s$ small. Even the weaker lower bound for $\mathbb E B/r$ would suffice. It only involves comparing $`M_{r-1}`$ and $`M_r`$.

Here is the key comparison, uniform over $j/(ns^2)$ in compact subintervals of $(0,\infty)$,

~~~math
         \boxed{\displaystyle
             j^2\frac{M_{j-1}}{M_j}\le(1+o(1))\frac{H^2}4 .}         \tag{6}
~~~

Write $\Phi$ for the limiting log probability per site of a return at the unit, as a function of the list length divided by the width. By the [prefix exchange estimates (3) and (4)](../2026-12-20/halving-a-cayley-return-by-exchanging-two-prefixes.md#recovering-a-smooth-rate-with-a-finite-error),

~~~math
   \ln\frac{M_j}{n^2 M_{j-1}}=\Phi'(u)+o(1),\qquad
       u=(j-1)/n,\qquad f(y)=\Phi(y)-2y(\ln y-1)\ \text{concave}.
~~~

Indeed the error is $O(\sqrt{D\ln(20n)/j})$. The same moments count the returns at the unit and its reduction. A nonzero difference at the unit has absolute norm at most $`(2j)^D e^{nH}<p`$, precluding vanishing on reduction. We use $\Phi\le0$ and $\Phi(H/2)\ge-H$. For the second bound, a list of length $h$ on $m$ sites gives at most $(20h)^D e^{mH}$ sums by the boxing argument in (3), allowing repetitions. Use Cauchy–Schwarz and let $h/m$ approach $H/2$ at the fixed unit.

Consequently $f(H/2)\ge-H\ln(H/2)$, while $f(u)\le2u\ln(\mathrm e/u)=o(H)$. Concavity gives

~~~math
     f'(u)\ge\frac{f(H/2)-f(u)}{H/2-u}\ge -2\ln(H/2)-o(1).
~~~

Since $\Phi'(u)=f'(u)+2\ln u$, this proves (6). This part of the argument needs only the lower estimate on the number of returns at the later order.

For $h\le(1-\epsilon)r$ the expected number of matchings with $h$ disjoint pairs at identical positions is exactly

~~~math
    \frac{(r)_h^2}{h!}\,n^h\frac{M_{r-h}}{M_r}
              \le \frac{((\mu+o(1))r)^h}{h!}.                        \tag{7}
~~~

Choose the slots and their bijection, then choose the common positions. Apply (6) successively. At $h=1$ the count is $B$. For the probability bound in (5) take $h=\lfloor(b-\mu)r\rfloor$. On the stated event any maximum matching contains at least $\binom{\lceil br\rceil}h$ such matchings. Divide (7) by this binomial coefficient and apply Stirling's formula. Taking $b=1$ recovers the exponent in (1) since $L=r$ includes all $`(n)_r r!`$ matched pairs of lists with distinct positions.

## Even allowing many short relations

Sign the slots according to their sides. A piece is a nonempty subset of slots summing to zero in the field with their inherited signs. Call it primitive if it has no proper piece. There is an absolute $a>0$ with the following property. Let $T$ be the largest fraction of the $2r$ slots covered by disjoint primitive pieces each of length at most $s^{-a}$. For every fixed $b>\mu$ with $b\le1$, on the sequence above,

~~~math
        \boxed{\displaystyle
             \Pr(T\ge b)\le\exp\{-r[b\ln(b/\mu)-b+\mu+o(1)]\}.}        \tag{8}
~~~

At $K=1$ the fraction left for longer pieces is thus at least $3/4-o(1)$ in probability, simultaneously for all decompositions. A proof that $T$ exceeds $1/4$ by a fixed amount with even subexponentially small probability at this order would imply uniform growth.

To see this, fix prescribed multiplicities $`c_i^+,c_i^-`$ forming a piece with $\ell$ slots, using $u$ positive and $v$ negative ones. The probability the lists contain it is at most

~~~math
        \frac{z^\ell}{\prod_i c_i^+!c_i^-!},\qquad
          z=\frac r{M_r^{1/(2r)}}\ll\sqrt{r/n}.                        \tag{9}
~~~

Indeed there are $`(r)_u(r)_v/\prod_i c_i^+!c_i^-!`$ placements. The remaining sums must agree and the number of completions is bounded by

~~~math
      \left|\mathbb E X^{r-u}\overline X^{\,r-v}\right|
                          \le M_r^{1-\ell/(2r)}
~~~

by Hölder, including when the remaining lengths differ. The bound on $z$ follows from $`M_r\ge r!(n)_r`$.

A primitive piece of length two here matches identical positions since the order exceeds $2n$. By the [count of equations (3)](balanced-assignments-for-short-equations-and-half-matchings.md#counting-with-arbitrary-coefficients-and-varying-equations), including repeated positions and all signs, there are at most $n(2k)^{Ck}$ possible primitive multiplicity tables of length $k$. Let $U$ be the maximum total length of disjoint primitive pieces of lengths three through $\lfloor s^{-a}\rfloor$. For any fixed $y>1$ apply (9) to the whole union of a maximizing collection. If a nonempty table occurs $l$ times, one nonzero multiplicity in the union of copies is at least $l$. For several tables the factorials of the combined multiplicities dominate the product of the separate factorials by supermultiplicativity. Thus the denominator in (9) pays at least the product of $l!$ over table types, counting occurrences of either sign. Summing over multisets gives

~~~math
       \ln\mathbb E y^U
         \le n\sum_{3\le k\le s^{-a}}(2k)^{Ck}(yz)^k
         \ll_{y,K} n s^3=o(r).
~~~

Indeed $`z=O_K(s)`$, and consecutive summands have ratio $`O_{y,K}(s k^C)`$, uniformly small if $`aC<1`$. Therefore for every fixed $\epsilon>0$ the upper limit of $r^{-1}\ln\Pr(U>\epsilon r)$ is $-\infty$, by taking $y$ arbitrarily large. Use $T\le L/r+U/(2r)$, apply (5) and let $\epsilon$ decrease to zero. This proves (8).

## A proved interval at the same scale

There is an absolute $`K_0>0`$ such that on the sequence in (1), for every fixed $`0<K\le K_0`$ and $r=\lfloor K ns^2\rfloor$,

~~~math
       \boxed{\displaystyle
       \frac1r\ln\frac{M_r}{r!\,n^r}\to0,\qquad
                         \mathbb E L/r\to1 .}                         \tag{10}
~~~

Here and in (1) the conclusions apply to any long reductions meeting the stated size, measure and order conditions. The proved interval in (10) stops short of $1/4$. We also have an unconditional finite estimate.

Suppose $s\le(\ln2)/68$. Let $x$ lift to the unit of log measure $H$ given by the [finite comparison (14)](quadratic-exponential-moments-by-reinserting-pairs.md#transfer-to-the-original-prime). For any $m$ of the $n$ positions let $`M_r(J)`$ denote the corresponding moment. For positive $`r\le c_0 m H^2`$ with $`c_0>0`$ sufficiently small,

~~~math
        -O(r^2/m)\le\ln\frac{M_r(J)}{r!\,m^r}
                                  \le O(1+r\sqrt{r/m}).              \tag{11}
~~~

In particular on all inputs in this small-$`s`$ range the estimate applies through an absolute constant times $m(\ln\ln n/\ln n)^6$ by the [lower bound on the log measure](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle) at degree at most $n/20$. For the reductions of (1) use their original unit in (11), since the moments of the orders in question agree exactly. In that case we can work directly with the [unit estimate (11)](quadratic-exponential-moments-by-reinserting-pairs.md#the-leading-coefficient-on-a-fixed-fraction-of-the-interval).

Indeed take $u=\sqrt{r/m}$ and sum the balanced terms in the exponential of twice $u$ times the real part of the character sum. The other integrated terms are nonnegative by orthogonality. By the quoted bound,

~~~math
          \sum_{j\ge0} A_j\le\exp(m u^2+O(m u^3)),\qquad
                   A_j=\frac{u^{2j}M_j(J)}{(j!)^2}.
~~~

The sum is at least $`c\sqrt r A_r`$. For $1\le i\le\sqrt r/2$ log convexity of the moments gives

~~~math
           \sqrt{A_{r+i}A_{r-i}}\ge A_r
                 \frac{(r!)^2}{(r+i)!(r-i)!}\gg A_r.
~~~

Sum the paired terms and include $`A_r`$. Stirling gives the upper bound in (11), and $`M_r(J)\ge(m)_r r!`$ gives the lower one.

For (10) choose $`K_0`$ sufficiently small that (11) holds up to $2r$. The forward and backward secants of $`\ln M_j`$ of lengths $\lfloor\epsilon r\rfloor$ now give

~~~math
                  \ln(M_r/M_{r-1})=\ln(nr)+o(1)
~~~

by log convexity, first taking the limit at fixed $\epsilon$ and then letting $\epsilon\downarrow0$. Thus $\mathbb E B/r\to1$. Finally $B-L$ is bounded by $`\sum_i (\binom{a_i}2 b_i+a_i\binom{b_i}2)`$. Even when the three prescribed visits have nonzero sum, the proof of (9) bounds the expected number of their placements since the residual Fourier integral has just an extra phase of modulus one. Consequently $\mathbb E(B-L)\ll n z^3=o(r)$. This proves (10).

## An exact transition when one root or pair carries the measure

Suppose in addition that the units in the long reductions have an expanding conjugate $z$ such that

~~~math
        G=D_z\ln |z|\sim H,\qquad
           D_z=\begin{cases}1&z\in\mathbb R,\\2&z\notin\mathbb R.\end{cases}
~~~

This includes the case of a hypothetical sequence of Salem numbers tending to one. For $K>0$, $\mu=1/(4K)$ and $q>0$ define

~~~math
   P_K(q)=
      \begin{cases}
       -\ln\mu-1+q\mu & q\mu\le1,
       \\ \ln q & q\mu\ge1 .
      \end{cases}
~~~

Weight each pair of returning lists by $q^L$ and let $`M_r(q)`$ be the weighted count. Thus $`M_r(1)=M_r`$. Then

~~~math
 \boxed{\begin{aligned}
       \frac1r\ln\frac{M_r(q)}{r!\,n^r}&\longrightarrow P_K(q),
       \\ \frac{L}{r}&\longrightarrow\min(1,\mu)
                             \quad\text{in probability at }q=1 .
 \end{aligned}}                                                        \tag{12}
~~~

In particular (1) is an equality in the limit for $K>1/4$ and (10) holds all the way up to $K=1/4$. These statements are conditional. They do not assert that such a sequence of units exists.

### Counting primitive pieces with the factorials retained

Use the arbitrary multiplicity tables of (9) at the unit. Give each primitive table of total length $k$ weight $`u^k/\prod_i c_i^+!c_i^-!`$. Let $`V_k(u)`$ be their total weight on $n$ sites. Uniformly for every fixed $`0<\lambda<1`$ and $`0<u\le\lambda H/2`$,

~~~math
                      \sum_{k\ge3} V_k(u)=o(n H^2).                   \tag{13}
~~~

Indeed list the $k$ signed slots in all possible orders and divide by $k!$. For each of the $2^k$ sign choices use the [factorial estimate (17)](primitive-returns-at-a-nonreal-expanding-conjugate.md#the-factorial-count-with-unrestricted-complex-coefficients). Summation gives

~~~math
           V_k(u)\le n C_\epsilon(2u)^k
                         \left(\frac{1+\epsilon}{G}\right)^{k-2},
~~~

where each translation class has at most $n$ placements. Take $\epsilon$ sufficiently small so that $(1+\epsilon)\lambda H/G$ stays bounded strictly below one. This gives geometric domination after division by $nH^2$. For each fixed $k\ge3$ the [rank-one bound (3)](balanced-assignments-for-short-equations-and-half-matchings.md#counting-with-arbitrary-coefficients-and-varying-equations) gives $`V_k(u)=O_k(nu^k)=o(nH^2)`$. This proves (13).

Strip all identical matches, then split what remains into primitive pieces. At the unit the only pieces of length two are the identical matches. A table of $r$ visits on each side represents $`(r!)^2/\prod_i a_i!b_i!`$ pairs of lists. The factorials pay for both the primitive tables and their repetitions. Indeed at one signed site containing $d>0$ occurrences from one table, $l$ copies contribute $(ld)!\ge (d!)^l l!$ by considering unordered partitions into $l$ blocks. Use one such site per table and supermultiplicativity at every site. Choose one decomposition per table of visits. Summing instead over all multisets, with weight $q$ for each pair, proves

~~~math
       \frac{u^{2r} M_r(q)}{(r!)^2}
              \le \exp\left(nq u^2+\sum_{k\ge3}V_k(u)\right).
~~~

Exact agreement of the moments with the unit applies also to this weighted count because the lists satisfying the equality agree individually. Set $u^2=y r/n$ with fixed $`0<y<\mu`$. By (13) and Stirling,

~~~math
        \limsup\frac1r\ln\frac{M_r(q)}{r!\,n^r}
                      \le -\ln y-1+qy .
~~~

Taking the infimum by approaching $y=\min(1/q,\mu)$ gives $`P_K(q)`$.

### Matching the upper bound

Repeat (4) but allow repeated positions on the first $w$ sites. The number $`N_j`$ of returning pairs there is at least $w^{2j}\exp(-2j-o(j))$ by (3) with the same boxing estimate for $j$ visits. Under that conditional law the expected matching size there is at most

~~~math
        j^2 w\, N_{j-1}/N_j
                      \le j^2 w\, N_j^{-1/j}=O(j^2/w)=o(r)
~~~

where both counts refer to width $w$, and the second inequality is log convexity. Thus the weight $q^L$ on this first part costs at most $o(r)$ in the lower log bound even when $`q<1`$, by Jensen. The disjoint remaining interval contributes $q^{r-j}$. Consequently

~~~math
     \liminf\frac1r\ln\frac{M_r(q)}{r!\,n^r}
       \ge \alpha\ln(4K)-\alpha-(1-\alpha)\ln(1-\alpha)
                                   +(1-\alpha)\ln q .
~~~

Maximizing at $\alpha=\max(0,1-q\mu)$ gives the upper bound exactly, using only matched pairs at $\alpha=0$. Thus the limiting log moment generating function per slot of $L$ is $`P_K(e^t)-P_K(1)`$. Its derivative at zero is $\min(1,\mu)$, including at the junction. Exponential Markov bounds at small positive and negative $t$ prove the second line of (12).

For $K>1/4$ we even obtain equality in the exponential rate (5). For $`\mu<b<1`$ tilt by $q=b'/\mu$ with $`b<b'<1`$. Under the new law $L/r$ concentrates at $b'$ by the same argument. Restrict to $`|L/r-b'|<\epsilon<b'-b`$, undo the tilt there, then take $\epsilon\downarrow0$ and $b'\downarrow b$. The resulting lower rate is $`P_K(b/\mu)-P_K(1)-b\ln(b/\mu)=-b\ln(b/\mu)+b-\mu`$. For $b=1$ count the $`(n)_r r!`$ completely matched lists. Since $T\ge L/r$, this also proves equality in the exponential rate (8).

The remaining question in (2) is a uniform upper bound at $K=1$. The transition calculation describes what would happen along a possible obstruction. Excluding that obstruction still requires a new estimate.
