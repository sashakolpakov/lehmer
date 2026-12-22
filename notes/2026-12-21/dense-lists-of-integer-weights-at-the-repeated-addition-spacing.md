# Dense lists of integer weights at the repeated addition spacing

At an $n$-bit prime $p$ and a multiplier $x$ of order at least $n$, put

~~~math
 Y=\sum_{i=0}^{n-1}\{0,x^i\},\quad S=\ln |Y|,\quad s=S/n,
 \quad \lambda=\ln p,\quad K=\lambda/S.
~~~

Use the [repeated addition spacing](choosing-the-spacing-by-repeated-addition-and-counting-every-fiber.md#a-finite-test-and-its-generating-function). Thus $q=2^a$ is the first positive power of two with $`|q\cdot Y|\ge |Y|^2`$, where the dot means repeated addition. Use $q=2$ if $2S>\lambda$.

Take **any finite list** of positive integer weights satisfying

~~~math
      1=b_1\le b_2\le\cdots\le b_m=B,\qquad b_{i+1}\le 2q b_i.
                                                                    \tag{1}
~~~

Write $`M=\sum_i b_i`$. Take independent $`U_i`$ uniform on the distinct elements of $Y$ and use scalar multiplication in $`W=\sum_i b_iU_i`$. For $t\ge1$ put

~~~math
  u(t)=1+\log_q t,\qquad L(t)=\min(K,u(t)),\qquad F(t)=S L(t).
~~~

Let $`h_n`$ be the smallest positive log Mahler measure of a nontorsion algebraic unit through degree $n$. Suppose $s$ is small and $`s\le(1+\eta)h_n`$ for a sufficiently small fixed absolute $\eta>0$. Put

~~~math
                  E=n(s-h_n)\frac{s^{1/3}}{\ln(1/s)} .
~~~

Then, with absolute implicit constants,

~~~math
 \boxed{\begin{aligned}
 H_\infty(W)&\ge F(B)-O(E L(B)),
 \\ \ln|\mathop{\mathrm{supp}} W|&=F(M)+O(E L(M)).
 \end{aligned}}                                                    \tag{2}
~~~

Here $`H_\infty(W)=-\ln\max_w\Pr(W=w)`$. The first line bounds every representation count by $\exp(mS-F(B)+O(E L(B)))$. The cost depends on the logarithmic span up to saturation. It is independent of the number of weights at each scale. No divisibility condition on successive weights is needed. Repeating a weight can increase the support without a comparable increase in entropy, which is why the two lines use different parameters.

## All masks in one interval

For example, take a subset $`T\subseteq\{0,\ldots,t\}`$ containing both endpoints with consecutive gaps at most $a$. Put $`W_T=\sum_{i\in T}2^i U_i`$ with independent uniform digits. The law of $`W_T`$ can also be mixed using **any** probability distribution on these masks, drawing fresh independent digits conditional on the mask. Denote the resulting law by $\mu$. For all $t\ge0$,

~~~math
 H_\infty(\mu),\quad -\ln\sum_w\mu(w)^2,\quad
 H(\mu),\quad \ln|\mathop{\mathrm{supp}}\mu|
       \quad=\quad S\min(K,1+t/a)+O\big(E\min(K,1+t/a)\big) .       \tag{3}
~~~

Each of the four quantities satisfies the displayed estimate. Indeed a mixture retains the common upper bound on the largest atom. Every support lies in $(2^{t+1}-1)\cdot Y$, the support of the full mask. Its log size differs from $F(2^t)$ by $O(E L(2^t))$ by (2) and $S/a=O(E)$, proved below. The usual entropy inequalities give the intermediate estimates. In particular observing the sum reveals at most $O(E\min(K,1+t/a))$ nats about an arbitrary random mask, by subtracting the conditional entropy from the unconditional entropy.

For a fixed mask, the second expression in (3) is the negative logarithm of

~~~math
 \frac1p\sum_{\xi\in\mathbb F_p}
       \prod_{i\in T}\left|\frac1{|Y|}\sum_{y\in Y}
                         e^{2\pi\mathrm i\xi 2^i y/p}\right|^2 .
~~~

Thus even if almost all the factors between the two endpoints are removed, the logarithmic error bound stays the same as long as the gaps do not exceed the spacing.

## Small differences in the native lattice

By [the lift and volume estimates (3)–(7)](choosing-the-spacing-by-repeated-addition-and-counting-every-fiber.md#a-uniform-bound-for-the-representation-counts), there is a nontorsion unit $\beta$ of degree $d$ reducing to $x$ with order $O=\mathbb Z[\beta]$. Use $A$ for its native binary sums of width $n$ and $`Z_w`$ for the volume in the power basis of the zonotope of the first $w$ powers. Those estimates give $`s\ge h_n`$ and

~~~math
 d+|\ln Z_{n+d}-S|+|\ln|A|-S|+|d\ln q-S|\ll E,\qquad E=o(S)
                                                                    \tag{4}
~~~

as $s\to0$. In particular $S/a\ll d\ll E$. For every positive integer $b$,

~~~math
 \begin{aligned}
 \ln|b\cdot Y|&=\min(\lambda,S+d\ln b)+O(E),
 \\ \ln\max_y\#\{v\in b\cdot A:v\mapsto y\}
           &\le (S+d\ln b-\lambda)_++O(E).
 \end{aligned}                                                      \tag{5}
~~~

The second line uses the ideal of reduction in [the scaled estimate (4)](choosing-the-spacing-by-repeated-addition-and-counting-every-fiber.md#allowing-an-arbitrary-digit-range-in-an-ideal), subtracting one member of each fiber.

Use the [Lewis norm and weak stability argument](the-distribution-of-binary-sums-in-every-ideal-at-the-determinant-crossing.md#the-two-contractions) at width $n$. It gives $`\|A-A\|_n\le\sqrt d`$, meaning that every difference satisfies the bound. For all real $r\ge1$,

~~~math
 \ln\#\{v\in O:\|v\|_n\le 4\sqrt d/r\}
           \le (S-d\ln r)_++O(E).                                  \tag{6}
~~~

Indeed the [single scale for the ideal](the-distribution-of-binary-sums-in-every-ideal-at-the-determinant-crossing.md#a-single-scale-for-all-sublattices-of-the-ideal) $O$ gives a multiplier $c\ge1$ with $d\ln c\le S+O(E)$ by (4). In the scaled norm the Gaussian sum at parameter one is $\exp(O(d))$. At parameter $v=\max(1,4c/r)$ it is at most $v^d\exp(O(d))$ by Poisson summation. Each point counted in (6) contributes at least $e^{-\pi d}$ at this parameter. This gives (6) including the case $r>4c$.

## Keeping just a few weights

We prove the min-entropy bound even with $6q$ in place of $2q$ in (1). If the last weight is at least $q^{K-1}$ stop at the first such weight. Otherwise take the whole list. Call the last retained weight $D$. Then

~~~math
         F(D)=F(B),\qquad u(D)\ll L(B).
~~~

In the crossing case this follows from $D\le6 q^K$. Removing independent summands can only increase the largest atom.

Keep one copy of each remaining weight. Whenever three consecutive weights $b,b',b''$ have $b''/b\le q$, remove the middle one. This preserves the endpoints and the upper ratio bound $6q$. At termination write the remaining list as $`1=c_1<\cdots<c_l=D`$, permitting $l=1$. Since every two steps multiply the weight by more than $q$,

~~~math
 l\le 2+2\log_q D,\qquad
     \sum_{h\le i} c_h\le 4 c_i \qquad (1\le i\le l).
                                                                    \tag{7}
~~~

The second estimate follows by summing the two geometric series of alternate indices.

Choose one native representative in $A$ for each element of $Y$. Fix a native value of the sum with the retained weights. Determine its digits in decreasing order of weight. With all later digits fixed, any two possible choices at $i\ge2$ have difference $z$ satisfying

~~~math
           \|z\|_n\le \sqrt d\sum_{h\lt i}c_h/c_i\le4\sqrt d\, c_{i-1}/c_i .
~~~

Subtracting one choice and applying (6) bounds the log number of choices by

~~~math
     (S-d\ln(c_i/c_{i-1}))_++O(E)
                  = S-d\ln(c_i/c_{i-1})+O(E).
~~~

The last equality uses $`c_i/c_{i-1}\le6q`$ and (4). The first digit is then determined. The log multiplicity at a fixed native value is at most $(l-1)S-d\ln D+O(lE)$.

All native values lie in $`(\sum_i c_i)\cdot A`$. By (5) and (7), each residue has at most $`\exp((S+d\ln D-\lambda)_++O(E))`$ such values. Subtracting the two log multiplicity bounds from $lS$ proves

~~~math
 H_\infty(W)\ge\min(\lambda,S+d\ln D)-O(lE)
                       \ge F(B)-O(E L(B))
~~~

by (4) and (7). This proves the first line of (2).

## Grouping repeated weights for the support

The upper bound follows from containment in $M\cdot Y$ and (5) when $M\le q^{K-1}$. For larger $M$ use the prime size.

For the lower bound start a list of disjoint consecutive groups with the singleton of weight one. If the previous group has sum $c$, take the shortest remaining initial segment of sum at least $2c$. If no such segment exists discard the remainder. Every new sum is at most $6qc$. Indeed if it consists of a singleton, its weight is at most $2q$ times the last weight in the previous group. Otherwise the subtotal before the last weight is below $2c$ and the last weight is at most $2q$ times that subtotal. The group sums at least double, so the final sum $D'$ satisfies $M\le4D'$ including the discarded remainder.

Use the same input digit at every position of a given group and zero on the remainder. This gives a subset of the original support, with weights the group sums. The min-entropy estimate just proved at ratio bound $6q$ gives log support at least $F(D')-O(E L(D'))$. Since $`F(M)-F(D')\le S\log_q4=O(E)`$, the lower bound follows. No independence within groups is claimed for the original random sum in this argument.

## A sufficient deficit at any one dense list

At $n=2^j$ minimize $S$ over eligible pairs. Uniform exponential growth means $S\gg n$ at all sufficiently large bit lengths and all eligible pairs. **Uniform exponential growth is equivalent to the following condition.** There are fixed $C,c>0$ and a set of indices $j\ge3$ with divergent sum of $1/(j\ln j\ln\ln j)$ such that at each of them some minimizing pair admits a list (1) with $B\le q^C$ satisfying

~~~math
         S(1+\log_q B)-H_\infty(W)
                    \ge \frac{c S}{j\ln j\ln\ln j}.                 \tag{8}
~~~

One can also use Shannon or collision entropy, or the log support in place of min-entropy. For log support one may instead replace $B$ by $M$ throughout the condition, including the cutoff. In particular the number of weights can grow without a fixed bound. For the usual list $1,q,\ldots,q^{k-1}$ the original min-entropy deficit in (8) is exactly the log largest representation count.

Under growth $K$ is bounded, so one sufficiently large fixed $k$ and the usual list give a deficit of at least $S$ by the prime size. Its total weight is at most $q^k$. Conversely under failure use [the regular indices and (2)–(3)](the-ambiguity-of-the-first-digit-at-the-exact-spacing.md#volume-at-the-minimizing-unit). Outside a set of finite reciprocal sum the minimizing rate $s$ equals the nonincreasing native minimum $`\sigma_j\to0`$, and the hypotheses of (2) hold. For each minimizing pair the native lift there has log measure $`h\ge h_n`$ with $`S-nh\ll n(\sigma_j-\sigma_{j+1})`$. Thus $`s-h_n`$ need not be estimated for this step. Instead use the sharper error

~~~math
         E'=(S-nh) s^{1/3}/\ln(1/s)
~~~

in (4)–(7) and hence in (2). To justify this replacement, the same [volume estimate (4)](the-ambiguity-of-the-first-digit-at-the-exact-spacing.md#volume-at-the-minimizing-unit) gives (4) with $E'$ apart from locating $q$, since the native and modular labels agree. The [scaled ideal and spacing argument](choosing-the-spacing-by-repeated-addition-and-counting-every-fiber.md#locating-the-spacing) then gives (5) and $d\ln q=S+O(E')$ by testing $q$ and $q/2$. Neither argument requires the first separating shift.

For large $j$ we have $K>1+C$, so the positive part of the deficit in (8) divided by $S$ is bounded uniformly by

~~~math
 O_C(E'/S)
    \ll_C (\sigma_j-\sigma_{j+1})
                  \sigma_j^{-2/3}/\ln(1/\sigma_j).
~~~

These bounds are summable by integration down to zero. The exceptional set has finite sum of the weights in the condition as well. This proves the criterion. Obtaining such a lower bound on the deficit for any admissible choice of the lists remains open.
