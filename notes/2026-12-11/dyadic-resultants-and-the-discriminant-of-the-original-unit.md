# Dyadic resultants and the discriminant of the original unit

Let $`P`$ be the minimal polynomial of a nontorsion algebraic unit $`\alpha`$. Write $`d=\deg P`$, $`H=\ln M(P)`$ and $`R_P=|\mathrm{disc}(P)|^{1/d}`$. Put $`s=1`$ when $`\alpha`$ is a square in $`\mathbb Q(\alpha)`$ and $`s=0`$ otherwise. For every integer $`k\ge1`$,

```math
 \ln\frac d{R_P}\ge
   \frac{(k-1)(k+1+3s)}{3}\ln2-\ln k
       -\left(2-\frac{2}{kd}\right)(2^k-1)H.                           \tag{1}
```

In particular, as $`H\to0`$ along any sequence of nontorsion units,

```math
   \ln\frac d{R_P}\ge
          \left(\frac{1}{3\ln2}-o(1)\right)\big(\ln(1/H)\big)^2.        \tag{2}
```

The discriminant belongs to the order $`\mathbb Z[\alpha]`$ of the original unit. The degree may fall under any number of power substitutions. For example, on sequences with $`R_P\ge d/(\ln d)^C`$ the bound gives $`H\ge \exp(-O_C(\sqrt{\ln\ln d}))`$. Matveev proved a stronger height inequality when every prime power substitution $`\alpha\mapsto\alpha^p`$ preserves the original degree. The [congruence-ideal bound for all degrees](using-powers-of-a-congruence-ideal-to-bound-every-binary-atom.md#the-discriminant-consequence) gives the smaller order $`(\ln(1/H))^{3/2}/\sqrt{\ln\ln(1/H)}`$ for the right side of (2). [Matveev's theorem and its degree hypothesis](https://www.mathnet.ru/eng/mzm1729)

## Retain the original degree while taking squares

For integers $`i\ge0`$ let $`Q_i`$ be the minimal polynomial of $`\alpha^{2^i}`$, and define

```math
   e_i=[\mathbb Q(\alpha):\mathbb Q(\alpha^{2^i})],\qquad
   U_i(X)=Q_i(X^{e_i}),\qquad t_i=2^i/e_i .
```

Each $`U_i`$ is squarefree, monic of degree $`d`$ and has unit constant coefficient. At one step the field degree either stays fixed or halves. In the latter case $`Q_{i+1}(X^2)=Q_i(X)`$, by divisibility and equality of degrees. Therefore $`U_{i+1}=U_i`$ and $`t_{i+1}=t_i`$. In the former case $`e_i`$ stays fixed, $`t_i`$ doubles and the roots of $`Q_{i+1}`$ are the squares of those of $`Q_i`$. The order $`\mathbb Z[\alpha^{2^{i+1}}]`$ is a suborder of $`\mathbb Z[\alpha^{2^i}]`$ in the same number field, so its discriminant is the previous discriminant times an integer square. For any monic unit polynomial $`Q`$ of degree $`d/e`$ with simple roots, taking the product of the derivatives of $`Q(X^e)`$ at its roots gives

```math
          |\mathrm{disc}(Q(X^e))|= e^d |\mathrm{disc}(Q)|^e.
```

It follows at both kinds of step that $`|\mathrm{disc}(U_i)|\ge |\mathrm{disc}(P)|`$. The sequence $`t_i`$ takes every nonnegative power of two since $`e_i\le d`$. Let $`V_j`$ denote the polynomial at the value $`t_i=2^j`$, independent of which occurrence is used. Every root of $`U_i`$ has absolute logarithmic Weil height $`t_i h(\alpha)`$ by invariance of height under conjugacy and its power formula. Hence distinct $`V_j`$ have no common root; also $`\ln M(V_j)=2^j H`$ by summing over the degree, including reducible $`V_j`$. For the measure identity one can alternatively use $`M(Q_i(X^{e_i}))=M(Q_i)`$ and $`\ln M(Q_i)=(d/e_i)2^i h(\alpha)`$.

## The integral factor in each pairwise resultant

The Graeffe transform $`G(B)`$ is the monic polynomial on the squared roots of a monic $`B`$, with multiplicities. We have $`G(B)\equiv B\pmod2`$. For equal-degree monic polynomials that agree modulo $`2^j`$ with $`j\ge1`$, their images agree modulo $`2^{j+1}`$, by $`G(B)(X^2)=(-1)^{\deg B}B(X)B(-X)`$. In the square case $`P=G(A)`$ for the minimal polynomial of a square root of $`\alpha`$ in its field. Thus in both cases the two consecutive degree-$`d`$ characteristic polynomials $`G^i(P)=Q_i^{e_i}`$ and $`G^{i+1}(P)=Q_{i+1}^{e_{i+1}}`$ agree modulo $`2^{i+1+s}`$. [The first congruence and its iterations](the-quadratic-character-mean-of-three-and-four-site-binary-collisions.md#what-a-square-in-its-own-field-requires-modulo-four)

At a step where $`t_i`$ doubles we must take out the same exponent $`e_i`$, a power of two, from both characteristic polynomials. For two distinct monic equal-degree integer polynomials $`B,C`$ that agree modulo two, the minimum coefficient valuation of $`B^2-C^2`$ is exactly one more than that of $`B-C`$. Indeed $`B+C`$ has all coefficients even and leading coefficient two, and minimum coefficient valuations add under multiplication by Gauss's lemma. If only the agreement of the powers is initially known, injectivity of Frobenius over $`\mathbb F_2[X]`$ first gives $`B\equiv C\pmod2`$. After $`\log_2 e_i`$ extractions, $`V_{j+1}\equiv V_j\pmod{2^{j+1+s}}`$ at $`t_i=2^j`$. The divisibilities nest. For $`j\lt l`$ we obtain

```math
               2^{d(j+1+s)}\mid\mathrm{Res}(V_j,V_l).                  \tag{3}
```

Indeed evaluate $`V_l-V_j`$ on the roots of the monic $`V_j`$ and take their product. The resultant is nonzero by the distinct heights.

## Compare the full discriminant

Set $`F=\prod_{j=0}^{k-1}V_j`$. Its degree is $`kd`$ and its log measure is $`(2^k-1)H`$. The Vandermonde determinant and Hadamard's inequality give the elementary estimate $`|\mathrm{disc}(F)|\le (kd)^{kd}M(F)^{2kd-2}`$, by bounding each row by $`\sqrt{kd}\max(1,|z|)^{kd-1}`$ at its root $`z`$. The product discriminant identity and (3) give the lower bound

```math
  \ln |\mathrm{disc}(F)|\ge kd\ln R_P
         +2d\ln2\sum_{j=0}^{k-2}(k-1-j)(j+1+s).
```

The sum is $`k(k-1)(k+1+3s)/6`$. Comparison proves (1). For (2) take $`k=\lfloor\log_2(1/H)\rfloor`$ as $`H\to0`$, so that $`2^k H\le1`$. In the [quadratic-character mean](quadratic-residues-among-slow-binary-multipliers.md#what-the-prime-average-counts), every positively counted polynomial must pass (1) with $`s=1`$. For a fixed support rate $`u`$ the native bound gives $`H\lt I^{-1}(u)`$, where $`I`$ is the increasing native log-peak rate there. Thus (1) can be used with this prescribed cap. These estimates still allow unbounded degree and small $`R_P/d`$.

## A uniform bound for pairs that are close at a prime

Fix a rational prime $`p`$ and an embedding of the splitting field into an algebraic closure of $`\mathbb Q_p`$. Normalize $`v_p(p)=1`$ and put $`a=1/(p-1)`$. Let $`J`$ count the unordered pairs of distinct conjugates of $`\alpha`$ with $`v_p(\alpha_j-\alpha_l)\ge a`$. For every $`i\ge1`$ one has

```math
 J\le \frac{(p-1)d}{2}+
       \frac{p\,d}{2(i+a)\ln p}\left(\ln d+2p^iH\right).              \tag{4}
```

In particular for fixed $`p`$ and fixed upper bound on the Mahler measure,

```math
              J\le\left(\frac p2+o(1)\right)
                         \frac{d\ln d}{\ln\ln d}\qquad(d\to\infty).    \tag{5}
```

To prove it, the map from the conjugates to their $`p^i`$th powers has $`e=[\mathbb Q(\alpha):\mathbb Q(\alpha^{p^i})]`$ points in each fiber. Write $`Q`$ for the minimal polynomial of the image. Within a fiber all ratios are $`p`$-power roots of unity. The primitive $`p^b`$th roots $`\zeta`$ satisfy $`v_p(1-\zeta)=1/\varphi(p^b)`$, since they are conjugate over $`\mathbb Q_p`$ and $`\Phi_{p^b}(1)=p`$. Thus at most $`p`$ elements of any one fiber are mutually at distance valuation at least $`a`$. The ultrametric inequality implies that each original root has at most $`p-1`$ close partners within its fiber and at most $`p`$ in each different fiber. Hence at most $`(p-1)d/2`$ counted pairs are collapsed and at most $`pe`$ correspond to each unordered pair of distinct images.

At a close pair of units, binomial expansion of the quotient's $`p`$th power increases the difference valuation by at least one as soon as it is at least $`1/(p-1)`$. After $`i`$ powers, distinct images of an original close pair therefore differ with valuation at least $`i+a`$. All remaining differences have nonnegative valuation. Consequently

```math
 e v_p(\mathrm{disc}(Q))\ge
       \frac{2(i+a)}p\left(J-\frac{(p-1)d}{2}\right).
```

The discriminant upper bound for $`Q`$, of degree $`d/e`$ and log measure $`p^iH/e`$, yields $`e\ln|\mathrm{disc}(Q)|\le d\ln d+2d p^iH`$. This proves (4). Taking $`i=\lfloor(\ln\ln d-2\ln\ln\ln d)/\ln p\rfloor`$ proves (5). For $`p=2`$ this bounds the number of conjugate pairs congruent modulo the ideal generated by two. Their valuations can be fractional, and a common residue modulo the maximal ideal only forces a positive difference valuation. The bound counts pairs at the specified valuation threshold.

## The loss of discriminant under any power

For every positive integer $`m`$, put $`e=[\mathbb Q(\alpha):\mathbb Q(\alpha^m)]`$ and let $`Q`$ be the minimal polynomial of $`\alpha^m`$ over $`\mathbb Q`$. Then

```math
 |\mathrm{disc}(P)|\ \mid\ m^d |\mathrm{disc}(Q)|^e,\qquad
 R_Q\ge R_P/m,\qquad
 \frac{\deg Q}{R_Q}\le\frac m e\,\frac d{R_P}.                         \tag{6}
```

To see the divisibility, take any finite place of a field containing the roots of $`P`$ and a primitive $`m`$th root of unity $`\zeta`$. The $`m`$ rotations of the roots of $`P`$ by $`\zeta^j`$ cover the simple roots of $`Q(X^m)`$, with each root occurring in exactly $`e`$ rotations by the common fiber size of the power map. Each pair of distinct roots occurs together in at most $`e`$ rotations. All pairwise difference valuations are nonnegative, and rotation preserves them. Thus $`m\,v(\mathrm{disc}(P))\le e\,v(\mathrm{disc}(Q(X^m)))`$. The derivative formula above gives $`|\mathrm{disc}(Q(X^m))|=m^{md/e}|\mathrm{disc}(Q)|^m`$. Divide the valuation inequality by $`m`$ and vary the place to get (6). Both the normalized discriminant deficit $`(\deg Q)/R_Q`$ and the log measure $`\ln M(Q)`$ now have explicit comparisons with their original values, the latter being exactly $`(m/e)H`$.

## A discriminant bound from an interval of primes

Take a finite set $`\mathcal P`$ of primes. For each $`q\in\mathcal P`$ write $`Q_q`$ for the minimal polynomial of $`\alpha^q`$ and $`e_q=d/\deg Q_q`$. Put

```math
 B=\sum_{q\in\mathcal P}\frac1{e_q},\qquad
 A=\sum_{q\in\mathcal P}\frac{\ln q}{e_q},\qquad
 C=\sum_{q\in\mathcal P}\frac q{e_q},\qquad \delta=d/R_P .
```

For every positive integer $`k`$,

```math
  (k^2+B)\ln\delta\ \ge\ (2k-1)A-(k^2+B)\ln(k+B)
                      -2(k+B)(k+C)H.                                   \tag{7}
```

The root sets of $`P`$ and all $`Q_q`$ are pairwise disjoint by their distinct positive heights. The freshman's dream modulo $`q`$ gives $`P(\alpha^q)\in q\mathcal O_{\mathbb Q(\alpha)}`$. Its quotient by $`q`$ belongs to $`\mathbb Q(\alpha^q)`$ and is integral. Taking its norm there gives $`q^{d/e_q}\mid\mathrm{Res}(Q_q,P)`$. By (6), $`\ln |\mathrm{disc}(Q_q)|\ge(d/e_q)(\ln R_P-\ln q)`$.

Use the confluent Vandermonde determinant with multiplicity $`k`$ at each root of $`P`$ and multiplicity one at the roots of each $`Q_q`$. Its size is $`N=d(k+B)`$. At a root $`z`$ of multiplicity $`k`$ take the rows of Taylor coefficients of orders $`0\le j\lt k`$ of the monomials $`1,X,\ldots,X^{N-1}`$ about $`z`$. For simple roots take just the evaluation row. The absolute square of the determinant is the product over unordered pairs of nodes of $`|z-z'|^{2m_z m_{z'}}`$, with $`m_z`$ their prescribed multiplicities. This follows by taking divided differences in the ordinary Vandermonde determinant and letting nodes in each cluster tend to their common limit. Grouping factors into discriminants and resultants, the logarithm of the absolute square is at least

```math
              d(k^2+B)\ln R_P +d(2k-1)A.
```

Here the remaining distinct-$`Q_q`$ resultants are nonzero integers. The row of order $`j`$ has norm at most $`\sqrt N\,N^j\max(1,|z|)^{N-1}`$. Summing the orders of the rows yields $`dk(k-1)/2`$. Hadamard therefore bounds the same logarithm by $`d(k^2+B)\ln N+2N(k+C)H`$, using $`\ln M(Q_q)=qH/e_q`$. This gives (7).

For a concrete consequence fix $`b>0`$, take $`H\to0`$ and set $`z=c_b H^{-2/3}\ln(1/H)`$ with a sufficiently small constant $`c_b>0`$. Suppose the primes $`z/2\le q\le z`$ satisfy

```math
                 \sum_{z/2\le q\le z}\frac1{e_q}\ge b\,z/\ln z.        \tag{8}
```

Then $`\ln\delta\gg_b H^{-1/3}\ln(1/H)`$. Indeed the prime number theorem gives $`B\ll z/\ln z`$; also $`A\ge B\ln(z/2)`$ and $`C\le zB`$. Take $`k=\lceil\sqrt B\rceil`$ in (7). Its positive term after division is $`\gg\sqrt B\ln z`$, the logarithmic loss is $`O(\ln z)`$, and the height loss is $`O(HzB)`$. The ratio of the last loss to the positive term is $`O(Hz^{3/2}/(\ln z)^{3/2})=O(c_b^{3/2})`$. The lower bound (8) now gives the stated consequence. A fixed positive proportion of the primes in this single interval having bounded $`e_q`$ suffices. No individual one of these indices has to equal one. The available estimates allow a sequence on which their reciprocal average tends to zero.
