# All dilates of two large subsets at the same prime

Suppose two sets of binary sums each retain almost the entire log count of the original word. Their sum can have almost the same log count again. Multiplying the second set by a scalar chosen from a third such sample changes this sharply. A typical scalar doubles the log count, and one can count the exceptional scalars at every intermediate threshold. We prove this at one prime under degree and measure hypotheses on a lift of its multiplier.

## Assumptions and conclusions

Let $p$ be an $n$-bit prime and $`x\in\mathbb F_p^\times`$. Suppose there is a nontorsion algebraic unit $\alpha$ with a reduction to $x$. More precisely, fix a prime ideal $\mathfrak p$ above $p$ in the maximal order $`\mathcal O_K`$ of $K=\mathbb Q(\alpha)$ such that $\alpha\bmod\mathfrak p=x$ in the prime subfield. A reduction defined on $\mathbb Z[\alpha]$ suffices by taking a prime above its kernel. Put

~~~math
 \begin{aligned}
 d&=[K:\mathbb Q],\qquad H=\ln M(\alpha),\qquad
 Y_j=\sum_{i=0}^{j-1}\{0,x^i\},\qquad Y=Y_n,\qquad S=\ln|Y|,
 \\ E&=d\ln(2n)+|S-nH| .
 \end{aligned}
~~~

Here $`Y_0=\{0\}`$. Work along any sequence with

~~~math
             n\to\infty,\qquad H\to0,\qquad E=o(S).                \tag{1}
~~~

In particular $\ln n=o(S)$ and $S=o(\ln p)$. Under failure of uniform exponential growth, [the irreducible minimum theorem (1)–(2)](../2026-12-19/selecting-an-irreducible-polynomial-at-the-original-prime-width.md#the-conclusion-at-one-prime) gives infinitely many dyadic bit lengths with these hypotheses for every minimizing pair. The theorem here is conditional on (1) at the input under consideration.

For $A,B\subseteq Y$ nonempty let

~~~math
 \begin{aligned}
 L(z)&=\ln |A+zB|,\qquad
 U(z)=\max_c\#\{(a,b)\in A\times B:a+zb=c\},
 \\ D&=E+S-\ln|A|+S-\ln|B|,\qquad
 \mathcal R=\{u/v:u,v\in Y-Y,\ uv\ne0\}.
 \end{aligned}
~~~

Here $zB$ denotes multiplication by the scalar $z$. Assume $D=o(S)$. We define a single truncated height $h(z)$ below, depending only on the lift and $S$. Uniformly for all nonzero $`z\in\mathbb F_p`$,

~~~math
 \boxed{\displaystyle
        L(z)=S+h(z)+O(D),\qquad
        \ln U(z)=S-h(z)+O(D).}                                     \tag{2}
~~~

For every $0\le\delta\le1$ we have

~~~math
 \boxed{\begin{aligned}
   \ln\big(1+\#\{z\in Y\setminus\{0\}:L(z)\le(1+\delta)S\}\big)
                    &=\delta S+O(D),
   \\ \ln\big(1+\#\{z\in\mathcal R:L(z)\le(1+\delta)S\}\big)
                    &=2\delta S+O(D).
 \end{aligned}}                                                     \tag{3}
~~~

All error constants are absolute. For any fixed $`\delta<1`$, the second line counts **all** nonzero scalars meeting the threshold for sufficiently large $n$. Outside $\mathcal R$ the map on $A\times B$ is injective. At $\delta=1$ the restriction to $\mathcal R$ matters, since then every scalar qualifies. Translations of either input set preserve (2) and (3).

## Heights and two packing estimates

For nonzero $`a,b\in\mathcal O_K`$ put $`\mathfrak a=(a,b)=a\mathcal O_K+b\mathcal O_K`$ and write $N$ for absolute ideal norm. For $\gamma=a/b$ set

~~~math
      H_K(\gamma)=\sum_{\sigma:K\hookrightarrow\mathbb C}
               \ln\max(|\sigma a|,|\sigma b|)-\ln N\mathfrak a .
~~~

Complex conjugate pairs are counted twice throughout. This is independent of the representation because scaling a fractional ideal by $c\in K^\times$ multiplies its norm by the product of $`|\sigma c|`$. It is nonnegative by $a\in\mathfrak a$. For algebraic integers it equals the sum of the positive parts of the log moduli. Define

~~~math
      h(z)=\min\left(S,\inf\{H_K(a/b):
             a,b\in\mathcal O_K,\ b\notin\mathfrak p,
                       \ a\equiv zb\bmod\mathfrak p\}\right).
~~~

This set of lifts is nonempty since it includes an integer representative.

First, for a nonzero fractional ideal $\mathfrak b$ and positive radii $`R_\sigma`$ constant on conjugate pairs, the log number of its points in the box $`|\sigma c|\le R_\sigma`$ is at most

~~~math
        \left(\sum_\sigma \ln R_\sigma-\ln N\mathfrak b\right)_+
                      +O(d).                                       \tag{4}
~~~

Indeed every nonzero difference $e$ has $`\prod_\sigma|\sigma e|\ge N\mathfrak b`$ by inclusion of its principal ideal. After scaling by the radii, the points are separated in maximum norm by at least $`(N\mathfrak b/\prod R_\sigma)^{1/d}`$. Pack disjoint balls of half that radius into an enlarged unit ball in real dimension $d$. This proof applies to $\mathfrak b^{-1}$ as well. We use invertibility of nonzero fractional ideals in the maximal order, without assuming any of these ideals principal.

Second, for $w\ge0$,

~~~math
       \#\{\gamma\in K^\times:H_K(\gamma)\le w\}
                    \le \exp(2w+O(d)).                              \tag{5}
~~~

For each embedding take $\sigma\gamma$ or its inverse of modulus at most one, grouping points by the at most $2^d$ chart choices. For $\gamma=a/b$ and $\gamma'=a'/b'$ in the same chart, the distance in each coordinate is

~~~math
   \frac{|\sigma(ab'-a'b)|}
        {\max(|\sigma a|,|\sigma b|)\max(|\sigma a'|,|\sigma b'|)} .
~~~

The nonzero numerator element lies in $(a,b)(a',b')$. The product of the distances is therefore at least $e^{-2w}$. Packing as before gives (5), the [projective height count (3)](../2026-12-19/products-of-two-ordinary-binary-sums-at-every-prime.md#how-many-slopes-have-a-given-height).

## Counting values and representations at once

Write $`\widetilde Y_j`$ for the corresponding sums at $\alpha$ before reduction. At every embedding set $`R_{\sigma,j}=\max(1,|\sigma\alpha|)^j`$. Elements of $`\widetilde Y_j`$ and their differences satisfy

~~~math
          |\sigma y|\le nR_{\sigma,j},\qquad
                  \sum_\sigma\ln R_{\sigma,j}=jH\qquad (j\le n).
~~~

Nonzero differences at width $n$ have absolute norm at most $`\exp(nH+d\ln n)<p`$ by (1). Thus reduction is bijective on the sets of distinct sums, also for every mask. We use the same letters for sums and their lifts when taking embeddings. Formula (4) gives $`\ln|Y_j|\le jH+O(d\ln(2n))`$. Concatenation gives $`S\le\ln|Y_j|+\ln|Y_{n-j}|`$, hence

~~~math
                        \ln|Y_j|=jH+O(E)                            \tag{6}
~~~

uniformly for all $0\le j\le n$.

Take any lift $a/b$ in the infimum defining $h(z)$. Every value of $A+zB$ has a representative in $bA+aB$ before reduction and division by $b$. All these representatives lie in $\mathfrak a=(a,b)$, in the box of radii $`2n R_{\sigma,n}\max(|\sigma a|,|\sigma b|)`$. Thus by (4),

~~~math
            L(z)\le nH+H_K(a/b)+O(d\ln(2n)).
~~~

Use also $L(z)\le2S$ and take the infimum to obtain the upper bound in (2).

Suppose $z\in\mathcal R$ and represent it by $a/b$ with $a,b$ lifted nonzero differences of full sums. Now any equality between two values of $bA+aB$ after reduction holds already in $K$. The difference has absolute norm at most $`\exp(2nH+d\ln(2n^2))<p`$. This argument also shows that all representations of $z$ by ratios of these differences give the same element of $K$.

For one fiber fix a representative. Differences from that representative are of the form $(ac,-bc)$ with $c\in\mathfrak a^{-1}$, because both coordinates are integral. They determine $c$ uniquely. Its radii are at most $`nR_{\sigma,n}/\max(|\sigma a|,|\sigma b|)`$. Formula (4) now gives

~~~math
             \ln U(z)\le (nH-H_K(a/b))_++O(d\ln(2n))
                             \le S-h(z)+O(E).                       \tag{7}
~~~

For $z\notin\mathcal R$ we have $U(z)=1$, so the last upper bound still holds. Since $`L(z)+\ln U(z)\ge\ln|A|+\ln|B|`$, the two upper bounds give (2).

## Counting scalars at each gain

For $z\in\mathcal R$ the canonical ratio just used satisfies $`H_K(a/b)\le nH+d\ln n`$ by the embedding bounds and $N\mathfrak a\ge1$. Therefore (7) and the product of the input sizes give

~~~math
                     L(z)\ge S+H_K(a/b)-O(D).
~~~

By (5), at most $\exp(2\delta S+O(D))$ such ratios have $L(z)\le(1+\delta)S$. This proves the second upper bound in (3).

For $`z\in Y\setminus\{0\}`$ one can use its native integer lift $z$ and denominator one in this argument since $0,1\in Y$. The number of algebraic integers of height at most $w\le 2S$ is bounded by $\exp(w+O(d\ln(2n)))$. Indeed round each $`\ln^+|\sigma z|`$ up to an integer. The number of profiles is at most $(2+2S)^d$ and (4) applies with the unit ideal and log radii summing to at most $w+d$. This proves the other upper bound.

For the lower bounds, take an integer $j\le n$ with $jH\le\delta S-C E$ for a sufficiently large absolute $C$. Every nonzero ratio of two elements of $`Y_j`$ has a lift with height at most $jH+d\ln n$. Consequently the upper bound on $L$ proves that all these ratios qualify. This includes all nonzero elements of $`Y_j`$ when $j\ge1$.

We verify the number of ratios directly. With $`Y_j^\times=Y_j\setminus\{0\}`$ and $W=jH$, we claim

~~~math
             \ln\big(1+|Y_j^\times/Y_j^\times|\big)=2W+O(E).         \tag{8}
~~~

The upper bound follows from (6). We may suppose $W$ exceeds a sufficiently large constant times $E$. There are $\exp(2W-O(E))$ or more ordered pairs. Their quotients are preserved exactly by reduction by the same norm argument as for the full differences. At a fixed quotient $\gamma=a/b$, the pairs have the form $(ac,bc)$ with $c\in(a,b)^{-1}$. The proof of (7) at width $j$ bounds their log number by $`(W-H_K(\gamma))_++O(d\ln(2n))`$. By (5), the total number of pairs with $`H_K(\gamma)\le W-T`$ is at most

~~~math
              \exp(2W-T+O(d\ln(2n)))\qquad(0\le T\le W)
~~~

by summing over height intervals of length one. Choose $T$ a sufficiently large absolute multiple of $E$. At least half the pairs remain, and each remaining ratio occurs at most $\exp(O(E))$ times. This proves (8).

When $\delta S$ exceeds a large multiple of $E$, choose $j$ maximal with $jH\le\delta S-CE$. Then $jH=\delta S-O(E)$ by (1) and the definition of $E$. Equations (6) and (8) give both lower bounds in (3). For smaller $\delta S$ they follow from the added one in each logarithm.

## Different erased samples and the gain from a prefix

Let $A,B,C$ be ordinary binary sumsets on three masks of the first $n$ powers. The masks may overlap or be identical. Suppose each set has log size $S-o(S)$. This holds in particular if each of the three random readings has Shannon entropy $S-o(S)$ conditional on the specified masks, since entropy is bounded by log support. Uniformly choosing a **distinct value** $z$ from $C$ gives for fixed $`0<\epsilon<1`$

~~~math
      \Pr\{L(z)\le (2-\epsilon)S\}
                  \le \exp(-\epsilon S+o(S)).                       \tag{9}
~~~

This is the first count in (3), including at most one extra scalar for zero. It uses only the size of $C$, so the same bound holds for any subset of $Y$ of this log size.

There is a corresponding statement for nonuniform readings. If a scalar $Z$ supported on $Y$ has Shannon entropy $S-o(S)$, then $L(Z)=(2-o(1))S$ in probability. In fact the entropy is at most $\ln2$ plus the probability-weighted log sizes of the exceptional set of (9) and its complement. If $`X_A,X_B`$ are independent readings supported on $A,B$ with respective entropies $S-o(S)$, then for every **fixed** nonzero $z$,

~~~math
          \mathsf H(X_A+zX_B)=S+h(z)+o(S).                          \tag{10}
~~~

The upper bound uses (2). Given the sum, the input pair has entropy at most $\ln U(z)$. Independence and (2) give the lower bound. Thus (10) also applies conditionally on a sampled scalar when the two input laws are unchanged and independent given that scalar. No independence is needed among the masks themselves. For example, by [the random subset law (1)](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement), uniform masks of any fixed positive densities give the required entropy estimates in probability with fair bits, by (1) and exact reduction. This holds jointly for any fixed number of such masks by the union bound.

The same random subset law controls the collision probability of the scalar itself when the scalar is read from independent fair bits on its mask. For any specified masks on which $A$ and $B$ satisfy the log size hypotheses and the scalar obeys $`\sum_z\Pr(Z=z)^2=\exp(-S+o(S))`$, Cauchy–Schwarz and (3) give

~~~math
       \Pr\{L(Z)\le(2-\epsilon)S\}
           \le\exp(-\epsilon S/2+o(S)).
~~~

For uniform masks of fixed positive densities this conditional estimate therefore holds with probability tending to one over the masks.

More generally, for fixed $`0<\theta\le1`$, let $j=\lfloor\theta n\rfloor$ and take $`C\subseteq Y_j`$ with log size $\theta S-o(S)$. A uniform distinct value $z$ of $C$ gives

~~~math
                 L(z)=(1+\theta+o(1))S
                         \qquad\text{in probability}.               \tag{11}
~~~

Indeed every such scalar has a lift of height at most $jH+d\ln n$ if nonzero, and (3) bounds the proportion falling below $(1+\theta-\epsilon)S$ by $\exp(-\epsilon S+o(S))$ for $`0<\epsilon<\theta`$. In the other direction, every nonzero scalar represented by a polynomial in $x$ of degree $o(n)$ with polynomially bounded integer coefficients has height at most $o(n)H+O(d\ln(2n))=o(S)$ at its given lift. Its log gain in (2) is $o(S)$. Thus a relative gain holds for the scalar samples in (9) and (11) even though the same two large sets can add with vanishing relative gain at all these short scalar readings. The argument does not prove a uniform positive rate for the original binary sums.

## Ratios of two differences at a prescribed pair

Continue under (1) and $D=o(S)$. Fix an integer $k\ge1$ and $`0<\delta<1`$. Choose an anchor $(a,b)$ uniformly in $A\times B$ and a second independent uniform pair $(a',b')$ from the same product. Count the event

~~~math
     a'\ne a,\qquad b'\ne b,\qquad
      z=\frac{a'-a}{b-b'},\qquad L(z^k)\le(1+\delta)S .             \tag{12}
~~~

The ratio uses the two **unpowered** differences. Only the expansion test uses the power $k$. The probability is

~~~math
        \boxed{\displaystyle
         \Pr\{(12)\}=\exp\big(-(1-\delta/k)S+O_k(D)\big).}         \tag{13}
~~~

In particular the unpowered test has exponent $1-\delta$. Write $`P_{a,b}`$ for the probability in (12) conditional on the anchor. There is a constant $`C_k`$ such that every anchor satisfies the upper bound below. For any $1\le T\le(1-\delta/k)S/2$, both bounds hold together for all but an $e^{-T}$ fraction of the anchors,

~~~math
   \boxed{\displaystyle
   e^{-(1-\delta/k)S-C_kD-T}\ \le\ P_{a,b}
                       \ \le\ e^{-(1-\delta/k)S+C_kD}.}               \tag{14}
~~~

Thus a typical anchor has the exponent of the full experiment. Here and below the starting length may depend on the fixed $k,\delta$.

### Powering a slope

For $z\in\mathcal R$ let $`\gamma_z`$ be the unique ratio of lifted differences representing $z$. For fixed $k$ we have

~~~math
       L(z^k)=S+\min(S,kH_K(\gamma_z))+O(D).                       \tag{15}
~~~

In fact $`H_K(\gamma^k)=kH_K(\gamma)`$ since $(a^k,b^k)=(a,b)^k$ as ideals, as one sees by taking the minimum of the two valuations at each prime ideal. The lift $`\gamma_z^k`$ therefore gives the upper bound in (15). If $z^k\notin\mathcal R$, the map on $A\times B$ is injective and gives the lower bound. Otherwise $`\gamma_z^k=\gamma_{z^k}`$. Indeed after clearing denominators the difference of the cross products has norm in absolute value at most

~~~math
           \exp\big((k+1)(nH+d\ln n)+d\ln2\big)\lt p
~~~

by (1), and reduces to zero. Equation (7) applied at $z^k$ and the number of input pairs give the lower bound in (15). This step uses the size of the prime compared with the powers under consideration.

Let $\mathcal Z$ be the slopes in $\mathcal R$ qualifying in (12). By (15) all satisfy $`H_K(\gamma_z)\le \delta S/k+O_k(D)`$, since $`\delta<1`$ is fixed. We have

~~~math
              \ln|\mathcal Z|=2\delta S/k+O_k(D).                  \tag{16}
~~~

The upper bound follows from (5). Conversely choose $j$ maximal with $`jH\le\delta S/k-C_k' D`$ for a sufficiently large fixed $`C_k'`$. For large $n$ it is positive and below $n$. All nonzero ratios from $`Y_j`$ have height at most $jH+d\ln n$ at their canonical lift, hence qualify by (15). Equation (8) gives the lower bound. No distinctness of the powered slopes is needed.

### Counting the partners

For each $z\in\mathcal Z$, the partners of $(a,b)$ giving this particular ratio are exactly the other pairs in the fiber of $a+zb$. Indeed if one coordinate changes in that fiber, so does the other. Distinct slopes give disjoint sets of partners. By (7), at most $`\exp(S-H_K(\gamma_z)+O(D))`$ partners occur at any one slope. Grouping the heights through $`\delta S/k+O_k(D)`$ into intervals of length one and using (5) bounds the total by

~~~math
                   \exp\big(S+\delta S/k+O_k(D)\big).
~~~

Dividing by $`|A||B|`$ proves the upper bound in (14).

On the other hand $`L(z)\le S+\delta S/k+C_k''D`$ for every $z\in\mathcal Z$, by using its lift in the upper bound for $L$. Set $`M=\exp(S+\delta S/k+C_k''D)`$ and $`N=|A||B|`$. For each slope the fraction of anchors lying in fibers of size smaller than $e^{-T}N/(2M)$ is at most $e^{-T}/2$, since there are at most $M$ fibers. Average over the slopes and apply Markov's inequality. Outside a fraction at most $e^{-T}$ of anchors, at least half the slopes have fiber size at least $e^{-T}N/(2M)$ at that anchor. The threshold tends to infinity throughout the stated range of $T$. Removing the anchor itself therefore leaves at least $e^{-T}N/(4M)$ partners on each such slope. By (16),

~~~math
             P_{a,b}\ge |\mathcal Z|\, e^{-T}/(8M),
~~~

which proves the lower bound in (14). Averaging with $T=1$ gives (13).
