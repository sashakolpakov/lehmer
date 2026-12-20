# Recovering a frequency from translates of a large exponential sum

## A stronger lower bound for the cost of disjointness

Take an odd prime $p$, any $x\in\mathbb F_p^\times$ and a width $m$. Write

~~~math
    z_i(a)=\exp(2\pi\mathrm i ax^i/p),\qquad
    V(a)=\frac1m\sum_{i=0}^{m-1} z_i(a),\qquad
    M_j=\mathbb E_a |V(a)|^{2j}
~~~

with uniform $a$ modulo $p$. The count of ordered pairs of lists of length $j$ with equal sums of the powers in this interval is $A_j=m^{2j}M_j$, allowing repetitions. Let $P_j$ be the fraction of returning pairs with no common index, and use the [factorial crossing and the prescribed length](the-second-order-cost-of-disjoint-lists-at-one-integer.md#a-test-using-integer-counts)

~~~math
     q=\min\{j\ge1:(2j)^{2j} M_j\ge (2j)!\},
        \qquad h_*=\left\lceil\frac{m q^2 A_{q-1}}{A_q}\right\rceil.
~~~

**Theorem.** At every sufficiently large prime of bit length $n$, if $x$ has order at least $n$, $m=\lfloor n/2\rfloor$ and $q\le\delta m$ for a sufficiently small absolute $\delta>0$, then

~~~math
     \boxed{\displaystyle
       -\ln P_{h_*}\ \gg
          \ \frac{h_*\,q}{m\ln(em/q)}
              \ \asymp\ \frac{h_*^{3/2}}{\sqrt m\,\ln(em/h_*)}.}       \tag{1}
~~~

Use $+\infty$ if $`P_{h_*}=0`$. The gain over the [bound (9) for all inputs](the-second-order-cost-of-disjoint-lists-at-one-integer.md#bounds-in-the-direction-of-the-proposed-inequality) tends to infinity as $q/m\to0$, by a factor of order $(m/q)/\ln(em/q)$. The required comparison in that note still asks for a cost asymptotic to at least $`h_*`$.

The main estimate concerns all widths and nonzero multipliers. For any $0<s\le1$,

~~~math
       \boxed{\displaystyle
          \Pr_a(|V(a)|\ge s)\le4\exp(-c q s^2) }                     \tag{2}
~~~

with an absolute $c>0$. It involves just the factorial crossing. No logarithm is lost in recovering the scale of the tail.

## A counting proof of the tail bound

It suffices to consider large $q$. If $|V|\ge3/4$, then $|V|^{2(q-1)}\ge(3/4)^{2(q-1)}$. Minimality of $q$ and Stirling give

~~~math
           \Pr(|V|\ge 3/4)
           \le (4/3)^{2(q-1)} M_{q-1}
           \le \exp(-q)                                               \tag{3}
~~~

for all sufficiently large $q$.

Partition the event $|V|\ge s$ into four angular sectors of width $\pi/2$ and take a largest one $E$, discarding the empty case. Let $Y$ be uniform on $E$ and put $b=\mathbb E V(Y)$. Then $|b|\ge s/\sqrt2$ by projecting onto the centre direction. We will count how many choices of an unknown frequency $a$ can give the same observations

~~~math
                W_l=a+x^{J_l}Y_l,\qquad 1\le l\le K ,
~~~

where the $Y_l$ are independent copies of $Y$ and the $J_l$ are independent uniform integers in $[-m+1,m-1]$, independent of the $Y_l$. Negative powers use the inverse of $x$.

At site $i$ use the estimate

~~~math
       Z_i=\frac1{K b}\frac{2m-1}{m}
                 \sum_{l=1}^K {\bf1}_{0\le i+J_l\lt m}\, z_i(W_l).
~~~

For any fixed $a$ it has mean $z_i(a)$. Indeed the allowed shifts send $i$ once to each site of the original interval and $z_i(W_l)=z_i(a)z_{i+J_l}(Y_l)$. The second moment of one unnormalised summand is $m/(2m-1)$, so

~~~math
                \mathbb E|Z_i-z_i(a)|^2
                    \le \frac{2}{K |b|^2}\le\frac{4}{Ks^2}.
~~~

Take $K=\lceil64/s^2\rceil$. By averaging and Markov there is one fixed vector of shifts for which at least half the $p|E|^K$ inputs $(a,Y_1,\ldots,Y_K)$ satisfy

~~~math
                  m^{-1}\sum_{i\lt m}|Z_i-z_i(a)|^2\le1/8 .
~~~

For a fixed observation vector $(W_l)$, any two such inputs have unknown frequencies $a,a'$ with $m^{-1}\sum_{i<m}|z_i(a)-z_i(a')|^2\le1/2$ by the triangle inequality in the mean square norm. Thus $\Re V(a-a')\ge3/4$. By (3) there are at most $p e^{-q}$ possibilities for $a$ once one good input in this fibre is fixed. Each $a$ determines all the $Y_l$. Counting all fibres,

~~~math
             \tfrac12 p |E|^K\le p^K p e^{-q}.
~~~

Since $K\le65/s^2$, we get (2) for large $q$, and decreasing $c$ covers bounded $q$ as well.

More generally the same counting argument gives a comparison between **any two thresholds** $0<s\le u<1$. With $K=\lceil16/((1-u)s^2)\rceil$, the good mean square error cutoff can be $(1-u)/2$. Then

~~~math
        \Pr(|V|\ge s)\le
              4\left(2\Pr(|V|\ge u)\right)^{1/K}.                   \tag{4}
~~~

In particular, at each fixed $e^{-1}<u<1$, the cost $R=-\ln\Pr(|V|\ge u)$ satisfies $1+R\asymp_u q$. The lower bound follows from (2). For the upper bound use (4) through $u$ and monotonicity thereafter to get $\Pr(|V|\ge s)\le C_u\exp(-c_u R s^2)$ at all $0<s\le1$. If $R>0$, integration gives $e^{-2q}\le M_q\le C_u q!/(c_u R)^q$, proving the assertion.

## Consecutive moments and reinsertion

Assume $q\le m$ and put $L=\ln(em/q)$. The bound for the successive ratios is

~~~math
       \boxed{\displaystyle
        \frac{B_i}{m^2}:=\frac{A_i}{m^2 A_{i-1}}=\frac{M_i}{M_{i-1}}
                 \le C\,\frac{i L}{q}\qquad(1\le i\le m/2).}          \tag{5}
~~~

Indeed integrating (2) gives $M_l\le4l!/(cq)^l$ at every positive integer $l$. At $i\le m/2$, pairs whose two lists use the same set of $i$ distinct sites give

~~~math
                M_i\ge \frac{\binom mi(i!)^2}{m^{2i}}
                       \ge (i/(2em))^i .
~~~

Take $l=i+\lceil iL\rceil$. By log convexity of the moments,

~~~math
   \frac{M_i}{M_{i-1}}
        \le (M_l/M_i)^{1/(l-i)}
        \le \frac{C_1 l}{q}
                \left(\frac{C_2 lm}{iq}\right)^{i/(l-i)}
        \ll\frac{iL}{q} .
~~~

In the last step $l/i\le3L$ and $\ln(C_2 lm/(iq))=O(L)$.

For a general $1\le h\le m/8$, put $v=hq/(mL)$. If $v$ exceeds an absolute constant, then

~~~math
                      -\ln P_h\gg v.                                \tag{6}
~~~

To see this, let $a_i=A_i/(i!)^2$ be the weight of equal-sum multiplicity tables, with a factor $1/l!$ for multiplicity $l$ on each side at each site. Take $j=\lfloor c_1 v\rfloor$ with sufficiently small absolute $c_1>0$, so $1\le j\le h$. Insert a common pair at each of $j$ distinct empty sites in any disjoint table at length $h$. The weight is unchanged and the input is recovered by deleting the common pairs. Thus

~~~math
   P_h^{-1}\ge\binom{m-2h}{j}\frac{a_h}{a_{h+j}}
       = \binom{m-2h}{j}\prod_{i=h+1}^{h+j}\frac{i^2}{B_i}
       \ge\left(\frac{hq}{2C mj L}\right)^j
       \ge 2^j
~~~

by (5). This proves (6).

Finally $`q^2/m\le h_*\le e^2 q^2/m+1`$ since $1\ge M_q/M_{q-1}\ge M_q^{1/q}\ge e^{-2}$. The [all-prime lower bound on the crossing](the-second-order-cost-of-disjoint-lists-at-one-integer.md#bounds-in-the-direction-of-the-proposed-inequality) gives $q\gg m/\ln^4 m$ under the hypotheses of (1). Thus $v\to\infty$ and $`h_*\le m/8`$ for sufficiently small $\delta$. This proves (1).

The remaining loss in this argument can be stated directly as a question about consecutive moments. A bound $`B_{2h_*}\ll m h_*`$ would give cost $`\gg h_*`$ by the same insertion at $`j=\lfloor c_2 h_*\rfloor`$. This is the scale needed for the first-order growth of the cost. The numerical comparison at the prescribed integer would still require the correct leading coefficient and control of its correction.

## Weighted estimates and the size of a dissociated subset

The same count gives an equivalence without logarithmic factors. Let $d$ be the maximum number of positions in $[0,m)$ on which all ordinary binary sums are distinct. Let $K$ now denote the least constant such that

~~~math
   \mathbb E_a \exp\!\left(\Re\sum_{i\lt m} c_i z_i(a)\right)
            \le \exp\!\left(\tfrac12 K^2\sum_{i\lt m}|c_i|^2\right)
                    \qquad(c_i\in\mathbb C).
~~~

For every width $m\ge1$ and every nonzero $x$,

~~~math
            \boxed{\displaystyle d\asymp q\asymp m/K^2.}             \tag{7}
~~~

In particular the crossing controls all the [Fourier weights](../2026-12-09/the-fourier-weights-detected-by-one-binary-collision-rate.md). More generally, every subset $I$ of these positions contains at least $c q |I|/m$ positions on which all binary sums are distinct.

To see the weighted estimate, use any nonempty subset $E$ of frequencies and put

~~~math
     b_j=\mathbb E_{Y\in E}z_j(Y),\qquad
     \sigma^2=m^{-1}\sum_{j\lt m}|b_j|^2.
~~~

If $\sigma>0$, repeat the count with $k=\lceil64/\sigma^2\rceil$ observations and estimates

~~~math
        Z_i=\frac{2m-1}{km\sigma^2}
           \sum_{l=1}^{k}{\bf1}_{0\le i+J_l\lt m}
                           \overline{b_{i+J_l}} z_i(W_l).
~~~

Assign zero weight outside the interval. The estimates are again unbiased. The second moment of an unnormalised summand is $m\sigma^2/(2m-1)$, giving mean square error at most $2/(k\sigma^2)$. The same count using (3) gives $\frac12p|E|^k\le p^{k+1}e^{-q}$, so

~~~math
           \frac{|E|}{p}\le C\exp(-c q\sigma^2).                     \tag{8}
~~~

This is trivial for $\sigma=0$ or bounded $q$.

Apply (8) to either tail of $X=\Re\sum c_i z_i$ beyond absolute value $u>0$. On a nonempty tail, Cauchy–Schwarz gives $`u\le\sqrt m\,\sigma\|c\|_2`$, whence
$`\Pr(|X|\ge u)\le C'\exp(-cqu^2/(m\|c\|_2^2))`$ for $`\|c\|_2>0`$. This implies $K^2\ll m/q$. Indeed $X$ is centred, so for an independent copy $X'$ we have $\mathbb E e^X\le\mathbb E e^{X-X'}$. The difference is symmetric and its even moments by the tail bound are at most $`j!(C''m\|c\|_2^2/q)^j`$ at orders $2j$, $j\ge1$. Sum the even series using $(2j)!\ge(j!)^2$.

### Selecting a subset on an arbitrary mask

Let $I$ have size $l>0$. Choose a random subset $J$ by keeping its positions independently with probability $t=c_0 q/m$. Here and below $c_0$ is a small absolute constant. We have $q\ll m$ even without any condition on the order. For instance if $q>m$ then $M_m$ is at least $1/\binom{2m-1}m$ by counting multiplicity vectors and Cauchy–Schwarz, which contradicts minimality at sufficiently large $m$. For bounded $m$ the same argument at length $j$ gives $M_j\ge1/\binom{m+j-1}j$, giving a uniform bound on $q$ there too.

Let $N_J$ count the signed words on $J$ with zero sum, using digits $0,1,-1$. For $t\le1/2$, Fourier inversion and the weighted estimate give

~~~math
        \mathbb E_J N_J
           =\mathbb E_a\prod_{i\in I}(1+2t\Re z_i(a))
           \le\mathbb E_a \exp\!\left(2t\sum_{i\in I}\Re z_i(a)\right)
           \le\exp(C_3 mt^2 l/q).
~~~

Choose $c_0$ so the last exponent is at most $(\ln2)tl/2$. Write $Y_J$ for the number of binary sums on $J$. Every signed difference corresponds to at most $2^{|J|}$ ordered pairs of binary words, so by Cauchy–Schwarz $Y_J\ge2^{|J|}/N_J$. Jensen now gives

~~~math
       \mathbb E_J\big[\ln Y_J-\tfrac14(\ln2)|J|\big]
                     \ge\tfrac14(\ln2)tl .
~~~

Thus some $J$ has $|J|\ge tl/3$ and $\ln Y_J\ge(\ln2)|J|/4$. By the [binary Sauer bound](the-first-crossing-of-a-positive-cayley-walk-and-disjoint-equal-sums.md#a-lower-bound-on-the-increase-of-the-normalized-moments) a positive fraction of its positions have all binary sums distinct. This proves the assertion for $I$ and in particular $d\gg q$.

For the opposite inequalities, the [translate and Hölder argument](../2026-12-09/the-fourier-weights-detected-by-one-binary-collision-rate.md) gives $K^2\le(2m-1)/d$. Finally the moment generating bound in four coordinate directions gives $\Pr(|V|\ge u)\le4\exp(-mu^2/(4K^2))$. Integration yields $e^{-2q}\le M_q\le4q!(4K^2/m)^q$, hence $q\gg m/K^2$. This proves (7).

## A complementary bound at every prime

Use the hypotheses of (1) and set $s=q/m$. Let $\gamma$ be the smaller of $1/100$ and the least log Mahler measure of a nontorsion algebraic unit of degree at most $n/20$ reducing to $x$, using the cap alone if the class is empty. By (7) and the [dissociation estimate (2)](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle),

~~~math
               s\gg\gamma\gg(\ln\ln m/\ln m)^3 .
~~~

Put $t=c_4\gamma/\ln^{1/3}(e/\gamma)$, with a sufficiently small absolute $c_4$ so in particular $t\le s$. Then

~~~math
  \boxed{\displaystyle
      -\ln P_{h_*}\gg
            \frac{m t^2}{\ln^2(e+s/t)}
             \gg m\,\frac{(\ln\ln m)^{10/3}}{(\ln m)^6}.}              \tag{9}
~~~

The first bound complements (1) when the crossing is close to the scale given by $\gamma$. In particular if $s\asymp\gamma$ and $s\to0$, it gives

~~~math
           -\ln P_{h_*}\gg
              \frac{h_*}{\ln^{2/3}(e/s)\,\ln^2\!\ln(e^e/s)}
~~~

with dependence on the comparison constants.

For the proof, the [exponential moment estimate (3)](../2026-12-19/gaussian-deviations-on-arbitrary-masks-of-powers.md#exponential-moments-at-arbitrary-shifts) gives $\ln\mathbb E\exp(t m\Re V)\ll mt^2$ for the chosen $c_4$. Expanding in the two variables $mV$ and $m\bar V$, every integrated monomial is nonnegative since it counts a set of lists. Keeping the term of degree $l$ in each gives, for $l\ge mt^2$,

~~~math
               \frac{(t/2)^{2l} A_l}{(l!)^2}\le\exp(C_4 mt^2),
                      \qquad A_l\le (C_5 l/t)^{2l}.
~~~

Write $`h=h_*`$, $i=2h$ and $R=\ln(e+s/t)$. Take $l=i+\lceil iR\rceil$, so $l\ge i\asymp ms^2$ and $l\ge mt^2$. The same interpolation as in (5) gives

~~~math
      B_i\le(A_l/A_i)^{1/(l-i)}
          \le \left(\frac{C_5 l}{t}\right)^2
              \left(\frac{C_6 l^2}{t^2 m i}\right)^{i/(l-i)}
          \ll (hR/t)^2 .
~~~

Indeed the logarithm inside the last power is at most $\ln(C_7 R^2s^2/t^2)=O(R)$. The ratios $B_j$ are nondecreasing. Inserting $j=\lfloor c_5 mt^2/R^2\rfloor$ common pairs for sufficiently small absolute $c_5>0$ gives

~~~math
          P_h^{-1}\ge \binom{m-2h}j (h^2/B_i)^j
                     \ge \left(\frac{c_6 m t^2}{j R^2}\right)^j
                     \ge2^j .
~~~

Here $j\le h$ and $mt^2/R^2\gg m\gamma^2/\ln^{8/3}(e/\gamma)\gg m(\ln\ln m)^{10/3}/(\ln m)^6$, proving (9).
