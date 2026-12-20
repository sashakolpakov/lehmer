# One overlap mean and the subcritical Gaussian law

The full quadratic term of a generating function below its transition can be read from **one conditional first moment**. It is also equivalent to attaining the maximal exponential cost of disjointness at that one length. Either conclusion determines the probability of every fixed proportion of overlap on the same scale.

## Statement at a prime

Use the [sequence in the removal formula](removing-common-pairs-at-the-square-of-the-factorial-crossing.md#a-fixed-multiple-suffices) under failure of uniform exponential growth. Thus $p$ is an $n$-bit prime, $x$ has order at least $n$, $m=\lfloor n/2\rfloor$ and there is a nontorsion unit reducing to $x$ of degree at most $\sqrt n$ and log measure $H\to0$ with $H\gg1/\ln^3(2n)$.

Take two independent ordered lists of $j$ indices in $[0,m)$ with replacement, conditioned on equality of the two sums of powers of $x$. Write $A_j$ for the number of such pairs, $L_j$ for the number of distinct common indices and $P_j=\Pr(L_j=0)$. Set $A_0=P_0=1$ and

~~~math
  q=\min\{j\ge1:(2j)^{2j}A_j\ge(2j)!\,m^{2j}\},
  \qquad T=q^2/m,\qquad k=\lceil T\rceil.
~~~

Here $q\sim mH/2$ and $\ln m=o(T)$. For uniform $\xi$ modulo $p$ put

~~~math
      F(v)=\mathbb E_\xi\exp\left(
             v\sum_{i=0}^{m-1}\cos(2\pi\xi x^i/p)\right).
~~~

**Theorem.** On this sequence, or any subsequence, the following three assertions are equivalent.

1. $\mathbb E L_k\sim T$.
2. $-\ln P_k\sim T$.
3. For every fixed $0<\lambda<1$, $\ln F(\lambda H)=\lambda^2 T+o(T)$.

All three hold if one **real** conjugate of the lifting unit has log absolute value $g\sim H$. In particular they hold on any such sequence of Salem lifts.

Write $v(y)=y(1-\ln y)$ for $y>0$, $v(0)=0$ and $w(s)=v(\min(s,1))$. Under any of the three assertions, whenever $j/T\to s\in(0,\infty)$,

~~~math
 \boxed{\begin{aligned}
   \mathbb E L_j/T &\longrightarrow \min(s,1),
   \\ T^{-1}\ln\Pr(L_j=l) &\longrightarrow v(y)-w(s)
                         \qquad(l/T\to y,\ 0\le y\le s,\ 0\le l\le j).
 \end{aligned}}                                                       \tag{1}
~~~

Thus $-\ln P_j\sim T w(s)$. For $T\ll j\le q$ with $j/T\to\infty$ one still has $-\ln P_j\sim T$.

The condition at $k$ is sharp. Even proving $-\ln P_k\sim T$ universally along such sequences would be consistent with failure of uniform growth. The [sufficient bound](removing-common-pairs-at-the-square-of-the-factorial-crossing.md#a-fixed-multiple-suffices) uses a strict improvement on the exponent one. The [second-order test at a nearby integer](the-second-order-cost-of-disjoint-lists-at-one-integer.md#a-test-using-integer-counts) reduces the required exponent below one.

## Normalization and the removal formula

Use the variables

~~~math
 \begin{aligned}
  t&=q/m=\sqrt{T/m},&
  B_j&=A_j/A_{j-1},&
  u_j&=m j^2/B_j,
  \\ C_j&=t^{2j}A_j/(j!)^2,&
  D_j&=C_jP_j,&
  C_j/C_{j-1}&=T/u_j .
 \end{aligned}
~~~

The $B_j$ are nondecreasing by log convexity of moments, since $A_j$ is the $2j$-th absolute moment of the character sum. The [marked-slot bounds](removing-common-pairs-at-the-square-of-the-factorial-crossing.md#choosing-the-longer-return) give

~~~math
        (1-2j/m)u_j\le\mathbb E L_j\le u_j .
~~~

Let $J=\lceil T/\ln(m/q)\rceil=o(T)$. By the [smooth variation bounds (5) and (6)](removing-common-pairs-at-the-square-of-the-factorial-crossing.md#smooth-variation-on-both-intervals), uniformly for $J\le i\le j\le q+3T$,

~~~math
      u_i\le(1+o(1))u_j,\qquad u_j\le(1+o(1))T .                    \tag{2}
~~~

In particular $C_i\le C_j\exp(o(T))$ whenever additionally $j-i=O(T)$. The [removal formula (3)](removing-common-pairs-at-the-square-of-the-factorial-crossing.md#a-formula-using-only-unrestricted-counts) becomes

~~~math
      \ln D_j=\min_{0\le l\le2T}
                \ln\left(C_{j+l}\frac{l!}{T^l}\right)+o(T)
                       \qquad(J\le j\le q).                         \tag{3}
~~~

The error is uniform and all extrema here are over integers. Applying the approximate monotonicity of $C$ at the same $l$ in both minima gives

~~~math
            D_i\le D_k\exp(o(T))\qquad(J\le i\le k).                \tag{4}
~~~

## From one overlap mean to the exact value at the transition

The first assertion says $u_k\sim T$. It implies the second by (2) and (3), since all $u_{k+i}$ for $1\le i\le2T$ are then asymptotic to $T$ and

~~~math
      -\ln P_k=\max_{0\le l\le2T}
                   \ln\left(\frac{\prod_{i=1}^l u_{k+i}}{l!}\right)
                      +o(T).
~~~

Conversely, for the second assertion to hold, a maximizing $l$ must satisfy $l/T\to1$. Indeed (2) and Stirling give the upper bound $T v(l/T)+o(T)$ and $v$ has its unique maximum at one. If $u_k\le(1-\epsilon)T$ for some fixed $\epsilon>0$ on a subsequence, monotonicity of $B$ gives $u_{k+i}\le (1+i/k)^2u_k$. A fixed positive fraction of these factors is then at most $(1-\epsilon/2)T$, a contradiction. This proves the first assertion.

We now prove that these two conditions force

~~~math
                    \ln C_k=T+o(T),\qquad \ln D_k=o(T).             \tag{5}
~~~

For $i\le k$ one has

~~~math
        C_i\le (t^2B_k)^i/(i!)^2,\qquad t^2 B_k\sim T^2.
~~~

Consequently $\ln C_i\le o(T)$ whenever $i=o(T)$. Also $C_k\ge t^{2k}\binom mk$ by taking two identical sets of indices, so $\ln C_k\ge T-o(T)$.

Deleting every possible opposite pair from a returning table leaves a disjoint table. The [two counting inequalities (4)](removing-common-pairs-at-the-square-of-the-factorial-crossing.md#two-counting-inequalities) give

~~~math
                  C_k\le\sum_{i=0}^k D_i\,\frac{T^{k-i}}{(k-i)!}.
~~~

Choose a maximizing $i$. Its term is at least $C_k/(k+1)=D_k\exp(T+o(T))$ by the second assertion. If $i\ge\epsilon T$ along a subsequence, (4) and $v(1-\epsilon)<1$ contradict this lower bound, for any fixed $0<\epsilon<1$. Thus $i=o(T)$, so $D_i\le C_i\le\exp(o(T))$. This proves (5). The maximization here rules out an extra exponential factor common to both counts, which would disappear from their ratio.

## The generating function and coefficients

Write $G(\lambda)=\sum_{j\ge0}C_j\lambda^{2j}$. Averaging over an extra uniform angle gives, for fixed $\lambda>0$,

~~~math
              G(\lambda)\le F(2t\lambda)
                        \le O_\lambda(\sqrt{1+m})G(\lambda).
~~~

In fact with $Z=\sum_{i\lt m}\exp(2\pi\mathrm i\xi x^i/p)$ the angle average is the expectation of $I_0(2t\lambda |Z|)$, where $I_0(u)$ averages $e^{u\cos\theta}$ over the circle. Its expansion gives the series, and retaining balanced terms in the exponential for $F$ gives the lower bound by Fourier positivity. The upper bound follows from $I_0(u)\gg e^u/\sqrt{1+u}$ for $u\ge0$ by integrating over $|\theta|\le(1+u)^{-1/2}$. Since $2t/H\to1$, positivity of coefficients and squeezing between fixed nearby arguments show that assertion 3 is equivalent to

~~~math
          \ln G(\lambda)=\lambda^2 T+o(T)\qquad(0<\lambda<1).       \tag{6}
~~~

Assume assertions 1 and 2. For $j\le k$ delete opposite pairs as before. By (4), (5) and the bound at $i<J$,

~~~math
          C_j\le \exp(o(T))\sum_{l=0}^j T^l/l!.
~~~

For $k\le j\le q$ we have $u_j\ge(1-o(1))T$ by (2). For $j>q$ the same follows from $B_j\le m^2$. Thus for each fixed $\lambda<1$ the series after $k$ is bounded by a geometric tail starting at $C_k\lambda^{2k}$, whose logarithm is $T(1+2\ln\lambda)+o(T)\le T\lambda^2+o(T)$. The terms through $k$ sum to at most $\exp(T\lambda^2+o(T))/(1-\lambda^2)$ by the preceding bound. For the lower bound take $j=\lfloor\lambda^2T\rfloor$ and $C_j\ge t^{2j}\binom mj$. This proves (6).

Conversely assume (6). For every fixed $s>0$ and $j/T\to s$, coefficient positivity gives

~~~math
   \limsup T^{-1}\ln C_j\le
       \inf_{0<\lambda<1}(\lambda^2-2s\ln\lambda)=w(s).
~~~

For $s\le1$ the identical-set lower bound matches this. For $s>1$ use $C_j\ge C_k\exp(-o(T))$ by (2). Thus $T^{-1}\ln C_j\to w(s)$ for every such sequence. The successive differences of $\ln C_j$ are $\ln(T/u_j)$, nonincreasing up to a uniform $o(1)$ by (2). Bound each difference by the secants to either side at distance $\lfloor\epsilon T\rfloor$, with $0<\epsilon<s$, then send $\epsilon$ to zero. Since $w$ is differentiable also at one, we obtain

~~~math
          u_j/T\longrightarrow \exp(-w'(s))=\min(s,1).
~~~

This gives assertion 1 and the first line of (1). Formula (3) now gives

~~~math
      T^{-1}\ln D_j\longrightarrow
         \min_{0\le y\le2}\big(w(s+y)-v(y)\big)=0                    \tag{7}
~~~

by compactness, monotonicity of $w$ and equality at $y=1$. For $j/T\to\infty$ with $j\le q$, all $u_{j+i}\sim T$ uniformly for $1\le i\le2T$ by (2) and assertion 1. The product form of (3) gives the claimed cost there too.

## Every fixed proportion of common indices

Suppose $j/T\to s$ and $l/T\to y<s$. Starting from a disjoint table of length $j-l$, add a pair at each of $l$ distinct empty sites. Deletion recovers all the data. Hence

~~~math
       C_j\Pr(L_j=l)\ge D_{j-l}\binom{m-2(j-l)}l t^{2l}
                           =\exp(Tv(y)+o(T))
~~~

by (7). For the reverse bound let $R_a$ be the number of distinct sites in $a$ independent uniform choices from the $m$ sites. Deleting all matched pairs, then allowing their reinsertion at every site, gives

~~~math
        C_j\Pr(L_j=l)\le
               \sum_{a=l}^j D_{j-a}\frac{T^a}{a!}\Pr(R_a=l).
~~~

Indeed if $a_i$ pairs are added at a site, the factorial weight ratio is at most $1/a_i!$, and the common indices are exactly the sites where $a_i>0$. Summing the bounds gives the multinomial probability displayed. If $a-l\ge\epsilon T$, at least $\epsilon T$ draws repeat a previous draw, so the probability is at most $2^a(j/m)^{\epsilon T}$. This beats every fixed exponential in $T$. The factors $D_{j-a}$ are at most $\exp(o(T))$ uniformly by (7) and the bound at $i=o(T)$ preceding (5). Letting $\epsilon$ decrease to zero proves the matching upper bound, including $y=s$.

It remains to prove the lower bound for $l/T\to s$ with $r=j-l=o(T)$. When $r\le T^{3/4}$, take identical lists in multiplicity form on $l$ sites, putting all $r$ extra copies on the least site. Since $T^{3/4}\ln m=o(T)$, this gives

~~~math
       C_j\Pr(L_j=l)\ge\binom ml t^{2j}/((r+1)!)^2
                                =\exp(Tv(s)+o(T)).
~~~

Otherwise $D_r\ge\exp(-o(T))$ suffices by the empty-site construction. To see this, restrict both lists to the first $b=\lfloor r/t\rfloor=o(m)$ sites. There are at most $\exp(bH+d\ln(3b))=\exp(2r+o(r))$ ordinary sums there by [norm packing](removing-common-pairs-at-the-square-of-the-factorial-crossing.md#filling-the-last-slots), with $d\le\sqrt n$ the lifting degree. The [fixed-distance bound (1)](../2026-12-16/packing-balanced-collisions-of-one-prescribed-sparse-arity.md) on this prefix gives a matching fraction at least $\exp(-2r-o(r))$ among ordered disjoint pairs of $r$-sets. Its subtracted error $(Cr/b)^r$ is smaller than every fixed exponential in $r$. These tables have unit factorial weight, so

~~~math
             D_r\ge t^{2r}\binom br\binom{b-r}r
                        \exp(-2r-o(r))=\exp(-o(r)).
~~~

Here $bt/r\to1$ and $r/b\to0$. This completes (1).

## The case of a dominant real conjugate

Suppose $g\sim H$ as in the statement. The degree condition $d\ge g^{-2}$ follows from the [degree observation for the real root theorem](../2026-12-19/large-primitive-returns-below-the-real-root-threshold.md#two-tail-estimates). At the lifting unit the [exponential moment estimate (7)](../2026-12-19/large-primitive-returns-below-the-real-root-threshold.md#repeated-sites-and-the-exponential-moment) with $J=3$ gives, for fixed $0<\lambda<1$,

~~~math
         \ln F_{\rm unit}(\lambda H)
           =m\ln I_0(\lambda H)+O(mH^3)=\lambda^2 T+o(T).
~~~

There is no primitive return of weight one or two with like signs at each repeated site, since the unit is nontorsion. Also $\lambda H\le (1-g^{1/4})g$ eventually. The exponential expansions at the unit and the prime agree through total weight $m$ by the norm bound $d\ln(2m)+mH=o(n)$. Their tails are each bounded by $\sum_{i>m}(m\lambda H)^i/i!=o(1)$. Thus assertion 3 holds at the prime.

For general lifts the [first-order limiting pressure](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) supplies an error $o(mH)$ at this argument. Obtaining the quadratic law, equivalently the first moment at the single length $k$, is open in that generality.
