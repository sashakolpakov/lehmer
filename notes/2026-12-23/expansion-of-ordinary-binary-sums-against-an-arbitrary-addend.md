# Expansion of ordinary binary sums against an arbitrary addend

Let $p$ be an odd $n$-bit prime and $x$ have order at least $n$ in $`\mathbb F_p^\times`$. Write

~~~math
       A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad
       k=|A|,\qquad S=\ln k,\qquad K=|A+A|/k.
~~~

A bound on **one ordinary doubling** yields an almost sharp addition inequality for every nonempty set $B$ of residues. We allow all sizes of $B$, even when $B$ is larger than the range for which a number field lift could be injective on its sums.

## The finite inequality

There are absolute constants $`c,c_0>0`$ with the following property. Suppose $n$ is sufficiently large and

~~~math
       S\le 10^{-5} n,\qquad
       \ln(2K)\le c_0\sqrt n\,\frac{(\ln\ln n)^{3/2}}{(\ln n)^2}.
                                                                    \tag{1}
~~~

Then $x$ is the reduction of a nontorsion algebraic unit $\alpha$ of degree $d$ and log Mahler measure $0\lt H\le S/n$. For every nonempty $U\subseteq A$, every nonempty $`B\subseteq\mathbb F_p`$, and every integer $1\le t\le e^{cn/d}$, we have

~~~math
   \boxed{\displaystyle
   |B+tU|\ge (1-e^{-cn/d})
      \left(|B|^{1/d}
          +t\left(|U|-k e^{-S/(2d)}\right)_+^{1/d}\right)^d .}        \tag{2}
~~~

Here $tU$ is a sum of $t$ copies. In particular, simultaneously for every $B$ of size $k$,

~~~math
             |A+B|/k\ge 2^d(1-e^{-cS/d}).                            \tag{3}
~~~

We use one sufficiently small $c$ throughout (2) and (3). The loss in (3) is less than $1/2$ **after** multiplication by $2^d$. Consequently, for every positive integer $M$,

~~~math
          |A+B|/k\le M+1/2,\quad |B|=k
              \quad\Longrightarrow\quad d\le\lfloor\log_2 M\rfloor .
                                                                    \tag{4}
~~~

This includes $B=A$ itself, every nonzero scalar multiple, and every translate. In (1) it suffices to impose the bound on $`\ln(2|A+B|/k)`$ for a single $B$ of size $k$, with $`c_0`$ halved. Indeed $-A$ is a translate of $A$, so Ruzsa's triangle inequality gives $`K\le(|A+B|/k)^2`$.

Thus in this range we can use the **integer** degree cutoff in a lower bound for the binary count. If $`H_j`$ denotes the least positive log measure of a nontorsion unit of degree at most $j$, then under (4) we have

~~~math
              S\ge n H_{\lfloor\log_2 M\rfloor}.
~~~

This strengthens the [asymptotic degree bound from ordinary doubling](../2026-12-15/how-far-one-ordinary-binary-doubling-lifts-the-digit-alphabet.md#choosing-the-slope-from-the-binary-observations) on a smaller range. The argument below also gives two bounds for the error in the addition theorem beyond (1). No positive lower bound independent of the degree is obtained.

## From a few lines to all addends

We first work in a number field of degree $d$, viewed as a rational vector space. Suppose $A'$ has $k$ elements and there are $d$ independent directions, each meeting $A'$ on at most $P$ parallel rational lines. For every nonempty $U'\subseteq A'$ and every nonempty finite $V$ in the field,

~~~math
       |V+tU'|\ge
            \left(|V|^{1/d}+t(|U'|-dP)_+^{1/d}\right)^d .             \tag{5}
~~~

Take the directions as basis and clear all denominators together. Compress $V$ and $U'$ along each coordinate in turn, replacing each nonempty line section of size $b$ by the interval of integers from $0$ through $b-1$. This cannot increase the mixed sumset. In each projected output fiber it replaces all contributing sums by nested intervals whose lengths are lower bounds for the corresponding original counts, by the sum inequality in the integers. The number of occupied lines along any other axis cannot increase, since the corresponding unions of sections are replaced by nested intervals. The compressions preserve earlier downward closures by nesting.

Let $`U_0,V_0`$ be the resulting downsets. At most $dP$ points of $`U_0`$ have some coordinate zero. Subtract the all-ones vector from every other point to form $`U_1`$. Then

~~~math
                  U_1+\{0,1\}^d\subseteq U_0 .
~~~

If $`U_1`$ is empty, a translate of $V$ suffices. Otherwise thicken $`V_0`$ and each of the $t$ copies of $`U_1`$ by the unit cube. Their sum is contained in $`V_0+tU_0+[0,1]^d`$ since the $t$ extra cubes are paid for by the available binary corners. The volume of each thickened integer set equals its cardinality. Continuous Brunn–Minkowski proves (5). This use of [line compression](lifting-the-whole-set-and-every-affine-edge.md#the-integer-cutoff-for-the-degree) requires a projection bound on only one input.

## One short lattice vector and its powers

Let $\alpha$ be a nontorsion unit of degree $d$ and $n\ge2d$. Use the power basis of $\mathbb Z[\alpha]$ and put

~~~math
     A'_j=\sum_{i=0}^{j-1}\{0,\alpha^i\},\quad
     Z_j=\sum_{i=0}^{j-1}[-1/2,1/2]\alpha^i,\quad
     A'=A'_n,\quad k=|A'|,\quad S=\ln k,\quad
     \Delta=\ln\mathop{\mathrm{vol}}(Z_n)-S .
~~~

Volumes here give a lattice cell volume one. We claim that (5) holds with

~~~math
                   dP\le k\exp(\Delta+O(d)-S/d).                    \tag{6}
~~~

Indeed put $j=n-d+1$. The first $d$ columns show that the disjoint unit cells centered at the translated binary readings fit in $`2Z_j`$. Since $`k\le 2^{d-1}|A'_j|`$,

~~~math
                  \ln\mathop{\mathrm{vol}}(Z_j)\ge S-2d\ln2 .
~~~

Minkowski's convex body theorem gives a nonzero lattice point $`w\in 9e^{-S/d}Z_j`$. All $d$ directions $\alpha^i w$, $`0\le i<d`$, are independent and lie in $`9e^{-S/d}Z_n`$. For any such direction, take one representative of $A'$ per occupied line and add the multiples from zero through $\lfloor e^{S/d}/9\rfloor$ of the direction. These points are distinct and lie in a translate of $`2Z_n`$. Their unit cells fit in a translate of $`3Z_n`$. Hence the number of lines is bounded by $`9 e^{-S/d}3^d\mathop{\mathrm{vol}}(Z_n)`$, giving (6).

For $H\le 1/100$ and minimal polynomial $F$ the [folded minor estimate (1)](../2026-12-21/the-radial-contribution-and-the-largest-folded-minor.md#statements) gives

~~~math
           \Delta\le \tfrac12(d\ln d-\ln|\mathop{\mathrm{disc}}F|)+O(d).
                                                                    \tag{7}
~~~

One may therefore use $dP\le k e^{-S/(2d)}$ whenever $S\ge C d^2\ln(2d)$ for an absolute $C$. For $`|\mathop{\mathrm{disc}}F|\ge d^d e^{-C_1 d}`$ the sufficient condition is just $`S\ge C_2 d^2`$, with $`C_2`$ depending only on $`C_1`$.

## A second line estimate from doubling alone

The following alternative to (6) only uses additive doubling and the fact that the generators are successive powers. Put $`K=|A'+A'|/k`$ and $r=\max(1,\ln(3K)\ln\ln(3K))$. Then

~~~math
                  dP\le k\exp(O(r+d)-c_1 S/r)                         \tag{8}
~~~

for an absolute $`c_1>0`$. In particular there is no discriminant term and no dependence on the number of steps in the exponent except through the observed counts. It suffices to prove this when $S$ is a sufficiently large multiple of $r$.

Use [Raghavan's Theorem 1.4](https://arxiv.org/pdf/2512.11217v2#page=2) to cover $A'$ by $e^{O(r)}$ translates of $`P_0=\phi(Q\cap\mathbb Z^a)`$ of size at most $k e^{O(r)}$ and dimension $a=O(r)$, with $Q$ symmetric convex. The subgroup is trivial. Choose one preimage per point within its assigned translate. Partition $Q$ into at most $(4L+1)^a$ parts of difference set contained in $Q/L$, with $`L=\lfloor e^{2c_1 S/r}\rfloor`$. This uses a maximal packing by translates of $Q/(4L)$ as in the [projection estimate (5)](lifting-the-whole-set-and-every-affine-edge.md#the-integer-cutoff-for-the-degree). For $`c_1`$ sufficiently small there are fewer than $k$ labels including the covering translates. Two different points with a common label give a nonzero difference $w$ whose multiples from zero through $L$ lie in $`P_0`$.

As above, adding these multiples to representatives of occupied lines puts the results in the same covering translates with $Q$ enlarged to $2Q$. This costs at most $5^a$ in image cardinality by packing, so some line meets $A'$ in a set $Y$ of size at least $L e^{-O(r)}$. We only needed agreement of two labels at **one** time. To get the other directions, note that for $`0\le i<d`$,

~~~math
             |A'+\alpha^i Y|\le |A'+A'_{n+i}|\le 2^i K k .
~~~

Adding $\alpha^iY$ to one representative from each occupied line in direction $\alpha^i w$ gives disjoint sets. This proves (8).

## Localizing the second summand in the prime cycle

Suppose $A$ is the reduction of $A'$ and all digit equalities in length $n$ through height $3Q$ agree over the two fields, where $Q$ is a positive integer. Let $t$ be a positive integer with $t\le Q/2$. For some $Q\le q\le2Q$,

~~~math
              |(q+t)A|/|qA|\le\exp(2t\ln p/Q).                       \tag{9}
~~~

Take steps of $t$ starting at $Q$ and telescope, using $\lfloor Q/t\rfloor\ge Q/(2t)$. For $U\subseteq A$ write $U'$ for its lift in $A'$. For any nonempty $B$ in the prime field and each residue $h$ put $`B_h=B\cap(h+qA)`$. On translating back, every nonempty $`B_h`$ lifts to a subset of $qA'$, and its sum with $tU$ has exactly the count in that lift by the digit hypothesis. Consequently (5) gives

~~~math
        |B_h+tU|\ge
             |B_h|\left(1+t\left((|U|-dP)_+/|B|\right)^{1/d}\right)^d .
~~~

Each point of $B+tU$ occurs for at most $`|(q+t)A|`$ choices of $h$, while $`\sum_h|B_h|=|B||qA|`$. Summation and (9) give the finite comparison

~~~math
  |B+tU|\ge e^{-2t\ln p/Q}
               \left(|B|^{1/d}+t(|U|-dP)_+^{1/d}\right)^d.            \tag{10}
~~~

Either (6) or (8) supplies the loss. This is a version of the [local averaging for arbitrary test sets](the-cost-of-expansion-against-every-additive-test-set.md#lifting-the-maximum) in the direction needed for a lower bound.

## The degree and the range

We verify all the lifting and error requirements under (1). The [ordinary doubling lift](../2026-12-15/how-far-one-ordinary-binary-doubling-lifts-the-digit-alphabet.md) with $\eta=1/2$ gives a monic irreducible unit polynomial $F$ vanishing at $x$ of degree $d\ll\ln(2K)$. The binary partition lifts exactly since $n/\ln(2K)\gg\ln n$. A cyclotomic factor would have order $l\ge n$ and degree $`\varphi(l)\ge l/(1+\log_2 l)`$, impossible in this range. Thus any root $\alpha$ is nontorsion.

The [binary atom and measure comparison](one-graph-at-each-strict-degree-record.md#what-the-gcd-costs-in-the-original-graph) gives $\min(H,\ln\sqrt2)\le48 S/n$, so $H\le1/1000$. In particular the [ordinary volume lower bound (8)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) gives $H\le S/n$. Put $Q=\lfloor e^{n/(5d)}\rfloor$. All digit partitions through height $3Q$ lift exactly. A nonzero difference at $\alpha$ has nonzero integral norm with

~~~math
                \ln|N|\le d\ln(3nQ)+nH\le n/5+o(n)+n/1000<\ln p ,
~~~

so cannot vanish on reduction. Now $e^{-2t\ln p/Q}\ge 1-e^{-cn/d}$ in (10) for all $t\le e^{cn/d}$, for instance with $c=1/20$.

Finally the [degree estimate (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and finiteness in bounded degree give

~~~math
            S\ge nH\gg n(\ln\ln n/\ln n)^3 .
~~~

Consequently $`d^2\ln(2d)\ll c_0^2 n(\ln\ln n/\ln n)^3`$. Choose $`c_0`$ sufficiently small once and for all. This ensures $S\ge C d^2\ln(2d)$ for (6)–(7) and proves (2). Taking $t=1$, $U=A$ and $`|B|=k`$ proves (3) since $(1+(1-z)^{1/d})^d\ge2^d(1-z)$ for $0\le z\le1$. We have $2^d e^{-cS/d}=o(1)$ by increasing $C$ if necessary and using $S\to\infty$ for bounded $d$. This proves (4).

## Entropy of a translated input with arbitrary law

For a nonempty subset $T$ of a finite abelian group $G$ and a probability law $\mu$ on $G$, put

~~~math
        E_T(\mu)=\max_{X\sim\mu,\ Y-X\in T}\mathsf H(Y).
~~~

As in the [entropy formula for expansion](entropy-and-gaussian-tests-for-additive-expansion.md#an-exact-maximum-over-probability-laws), the translate may depend on the input and use extra randomness. Under (1) and the hypotheses of (2), every law on the prime cycle satisfies

~~~math
   \boxed{\displaystyle
      E_{tU}(\mu)\ge \ln(1-e^{-cn/d})+
         d\ln\left(e^{\mathsf H(\mu)/d}
                       +t(|U|-k e^{-S/(2d)})_+^{1/d}\right).}         \tag{11}
~~~

In fact (11) and (2) are equivalent. We give a general argument that avoids any change in the error.

For any $C>0$ and $`0<\theta\le1`$ the following two inequalities imply each other,

~~~math
  \begin{aligned}
   |B+T|&\ge C|B|^\theta &&(\varnothing\ne B\subseteq G),
   \\ E_T(\mu)&\ge \ln C+\theta\mathsf H(\mu) &&(\text{every law }\mu).
  \end{aligned}                                                       \tag{12}
~~~

The second implies the first by taking the uniform law on $B$. Conversely put $`Mf(y)=\max_{a\in T} f(y-a)`$ for a nonnegative function $f$ on $G$. The first inequality on its level sets and the triangle inequality in $\ell^{1/\theta}$ with counting measure give

~~~math
    \sum_y Mf(y)\ge C\int_0^\infty |\{f>u\}|^\theta\,du
                    \ge C\left(\sum_x f(x)^{1/\theta}\right)^\theta.
~~~

Choose a maximizing joint law in the definition of $`E_T(\mu)`$ by compactness. Let $p$ be its output law and set $`f(x)=\min_{a\in T}p(x+a)`$. At every pair $(x,y)$ of positive joint mass we have $p(y)=f(x)$. Otherwise moving a sufficiently small part of that mass to a less probable output available at $x$ strictly increases entropy, by strict concavity of $-u\ln u$. In particular $f$ is positive on the support of $\mu$ and $`E_T(\mu)=-\sum_x\mu(x)\ln f(x)`$ there.

Now $Mf\le p$ pointwise, so $`Z=\sum_x f(x)^{1/\theta}\le C^{-1/\theta}`$. Nonnegative relative entropy against the law $f^{1/\theta}/Z$ gives

~~~math
           E_T(\mu)\ge\theta\mathsf H(\mu)-\theta\ln Z
                          \ge\theta\mathsf H(\mu)+\ln C .
~~~

This proves (12). Finally the logarithm of the right side of (2), as a function of $`z=\ln |B|`$, is convex with derivative in $(0,1]$. Use its tangent at $z=\mathsf H(\mu)$ in (12) to obtain (11). The converse again uses a uniform input.
