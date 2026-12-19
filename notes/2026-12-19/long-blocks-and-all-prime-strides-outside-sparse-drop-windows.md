# Long blocks and all prime strides outside sparse drop windows

Use the [finite minimum experiment](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#the-finite-experiment). At $n=2^j$ take all primes of bit length $n^2$ and multipliers of order at least $n^2$ and minimize

~~~math
      Y_n(x)=\#\left\{\sum_{i=0}^{n-1}\epsilon_i x^i:
                                  \epsilon_i\in\{0,1\}\right\}.
~~~

Write $S_j=\ln Y_n(x)$ and $s_j=S_j/n$ at a minimizer. At **that same pair** consider the losses

~~~math
      b_j(k)=1-\frac{\ln Y_{kn}(x)}{k S_j},\qquad
      d_j(k)=1-\frac{\ln Y_n(x^k)}{k S_j}.
~~~

There are absolute constants $`c_0,c_1>0`$ such that the following results hold for sufficiently large $j$. Put $L_j=0$ if $`s_j>c_0`$. Otherwise put

~~~math
    L_j=\max_{\text{minimizing }(p,x)}
       \max\left\{\,\max_{2\le k\le c_1 n/s_j} b_j(k),
          \ \max_{\substack{q\ {\rm prime}\\q\le1/(100s_j)}}d_j(q)
            \right\}.                                                  \tag{1}
~~~

Thus one estimate controls all ties, all the indicated prime strides and block counts up to an exponentially large number of blocks. The maxima use ordinary finite counts alone.

## Bounds on the loss

Put

~~~math
          A_j=\frac{j s_j^{1/3}}{\ln(1/s_j)},\qquad
          R_j=1+\ln^+ A_j .
~~~

Use $\ln^+u=\max(0,\ln u)$ for $`u>0`$ and $\ln^+0=0$. For a sufficiently large **fixed** integer $l$ put $B_j=(s_j-s_{j+l})/s_j$.

**Theorem.** With absolute constants, for each active index $s_j\le c_0$ either

~~~math
                   L_j\le4B_j                                           \tag{2}
~~~

or both $A_jB_j\gg1$ and

~~~math
      s_{j+t_j}\le\tfrac34s_j,\qquad
      t_j=\left\lceil C(1+\ln^+(A_j B_j))\right\rceil .                \tag{3}
~~~

Only $O((\ln J)^2)$ indices $j\le J$ can fail (2). At every index where $A_j$ is bounded by a fixed constant, (2) holds up to changing its absolute factor by a constant depending on this bound.

For every sufficiently large $J$ the following estimates hold unconditionally, with the partial sums starting from a sufficiently large absolute index $j_0$.

~~~math
 \boxed{\begin{aligned}
       \sum_{j_0\le j\le J}\frac{L_j}{R_j}
                   &\ll 1+\ln J,\qquad
       \sum_{j\ge J}\frac{s_j L_j}{R_j}\ll s_J,

       \\ \sum_{j_0\le j\le J}L_j
                   &\ll (1+\ln J)^2 .
 \end{aligned}}                                                        \tag{4}
~~~

In particular the unweighted sum is $O_K(1+\ln J)$ over indices satisfying $s_j\le K(\ln j/j)^3$. The same $O(1+\ln J)$ bound holds outside the exceptional set from (2) at all rates. A uniform bound on the unweighted partial sums remains open.

## Every factor is charged to the short excess

The [lifting and width comparison](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) gives, for all sufficiently large $j$,

~~~math
   S_j=\min_\alpha \ln Y_n(\alpha),\qquad
      s_{j+1}\le s_j,\qquad s_j\gg(\ln j/j)^3 ,
~~~

where $\alpha$ ranges over nontorsion algebraic units. Given any minimizing pair take a minimizing unit $\alpha$ reducing to $x$ with degree below $n$. In the active range write $P$ for its minimal polynomial and $h(\alpha)=\ln M(P)$ for its log Mahler measure.

There is a monic integer multiple $F$ of $P$ with unit constant term, of degree $D$, satisfying

~~~math
    H=\ln M(F)\le s_j,\qquad X=S_j-nH,\qquad
                 E_F(n)+D\ll X,\qquad X\le 4B_j S_j .                \tag{5}
~~~

Here $E_F(m)=\ln T_F(m)-mH$ with $T_F(m)$ the volume of the first $m$ consecutive coefficient shifts of $F$. Use [(5) and (7) of the single-power bound](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#how-one-multiplier-pays-for-the-preceding-drop) at a sufficiently large fixed block count $k_0=2^l$ and take $c_0$ sufficiently small. In fact $X\le 2b_j(k_0)S_j$ and $b_j(k_0)\le B_j$.

For **every nontorsion irreducible factor** of $F$ of degree $e$ we claim

~~~math
                   e\ll X\frac{s_j^{1/3}}{\ln(1/s_j)} .               \tag{6}
~~~

Use the shorter width $m=\lceil X/s_j\rceil\le n$. By (5), $X\gg D\ge1$, so $m\asymp X/s_j$. Jensen applied to each Gram–Schmidt residual gives monotonicity of $E_F$. Thus

~~~math
                      D+\ln T_F(m)\ll X .
~~~

Since $m/e\ge m/D\gg1/s_j$, the [fourth root determinant estimate (2)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) for arbitrary multiples gives

~~~math
                 X\gg e^{3/4}m^{1/4}\big(\ln(m/e)\big)^{3/4}
                      \gg e^{3/4}(X/s_j)^{1/4}
                                        \big(\ln(1/s_j)\big)^{3/4}.
~~~

This proves (6). It is important here that the factor $X$ in (6) need not be as large as $S_j$.

## When there is a unit with half the rate

Suppose either that $F$ has two or more nontorsion factors counted with multiplicities, or that for at least one prime $q$,

~~~math
                     \deg(\alpha^q)<\deg\alpha .
~~~

Then there is a nontorsion unit $\gamma$ with

~~~math
        h(\gamma)\le s_j/2,\qquad
        \deg\gamma\ll n B_j s_j^{4/3}/\ln(1/s_j).                     \tag{7}
~~~

In the first case take a factor of least positive log measure and use (5) and (6). In the second case the minimizing polynomial $P$ has exponent gcd one by the [block-boundary collision argument](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#why-one-fixed-prime-stride-suffices). Consequently $a=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$ satisfies $`1<a<q`$. Choose $v,w$ with $av+qw=1$. The unit

~~~math
              \gamma=\mathop{\mathrm{Norm}}_{\mathbb Q(\alpha)/
                     \mathbb Q(\alpha^q)}(\alpha)^v(\alpha^q)^w
~~~

satisfies $\gamma^q=\alpha^q$, since the norm of $\alpha^q$ down to the indicated field is $\alpha^{qa}$. Thus its absolute logarithmic height equals that of $\alpha$ and its degree is at most $(\deg\alpha)/a$, proving (7) by (6).

At every integer $t\ge0$ the [embedding count](../2026-12-18/the-generating-function-of-extra-ordinary-words-at-one-multiplier.md#identifying-the-coefficients) at width $N=2^t n$ gives

~~~math
     s_{j+t}\le\frac{\ln Y_N(\gamma)}N
             \le h(\gamma)+\frac{\deg\gamma}N\ln(1+2N)
             \le s_j\left(\frac12+C'\,A_j B_j\,2^{-t}(1+t/j)\right). \tag{8}
~~~

At $t=0$ this gives $A_j B_j\gg1$. At $t=t_j$ in (3), the last summand in parentheses is at most $1/4$ for sufficiently large absolute $C$. Indeed $A_j B_j=O(j)$, hence $t_j=O(1+\ln j)$. This proves (3) for every index in either case.

## Counting the long words at the same multiplier

Take $c_1=(\ln2)/4$. For every $k\le c_1 n/s_j$, if a difference of two words of width $kn$ does not vanish at $\alpha$, its absolute norm is at most

~~~math
                   (kn)^{\deg\alpha}\exp(kn h(\alpha)) .
~~~

Indeed bound each conjugate separately. The logarithm is at most $`n\ln(kn)+c_1 n^2<\ln p`$ eventually, uniformly in the indicated range, since $1/s_j=O(j^3)$ and $p$ has bit length $n^2$. Thus every equality modulo $p$ lifts and the full word partition agrees with the partition at $\alpha$. This includes every stride counted in (1).

Now assume neither event leading to (7) occurs for any minimizing pair under consideration. Then $H=h(\alpha)$ and $h(\alpha^q)=qH$ for every prime $q$, since the powers retain degree. For a unit of log measure $h\le1/100$, its ordinary log support at **every** width $m$ is at least $mh$. To see this apply the [earlier support estimate (2)](an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) at multiples of $m$ with initial width one. Divide by the number of blocks, use subadditivity, and let the number of blocks tend to infinity for this fixed unit. Since $qH\le1/100$ for the primes in (1), we obtain simultaneously

~~~math
              \ln Y_{kn}(x)\ge knH,\qquad
              \ln Y_n(x^q)\ge nqH .
~~~

Thus both losses are at most $X/S_j\le 4B_j$, proving (2). If either event occurs for even one of the minimizing pairs, (3) applies to the common minimum, independently of the other ties.

## Summing the intervals

The indices satisfying (2) contribute at most $O(1+\ln J)$ to the unweighted partial sum. In fact, using $\Delta_i=s_i-s_{i+1}\ge0$,

~~~math
  \sum_{j_0\le j\le J}B_j
       \le l\sum_{i=j_0}^{J+l}\frac{\Delta_i}{s_i}
       \le l\ln(s_{j_0}/s_{J+l+1})\ll 1+\ln J.
~~~

Also $\sum_{j\ge J}s_j B_j\le l s_J$.

For each exceptional $j$ where (2) fails, take the least $`a_j>0`$ with $s_{j+a_j}\le3s_j/4$. By (3) this satisfies $a_j\le t_j\ll R_j$. Set $`I_j=\{j,\ldots,j+a_j-1\}`$. Then

~~~math
             s_j\le4\sum_{i\in I_j}\Delta_i,\qquad
             1\le4\sum_{i\in I_j}\Delta_i/s_i .                       \tag{9}
~~~

For each $i$ in $I_j$ we have $`3s_j/4<s_i\le s_j`$ and $j\le i\le j+O(1+\ln j)$. Hence $A_i\asymp A_j$ and $R_i\asymp R_j$. At a fixed $i$ all possible starting points lie in $[i-C''R_i,i]$. Therefore

~~~math
                       \sum_{j:\ i\in I_j}1/R_j\ll1 .
~~~

Weight the two inequalities in (9) by $1/R_j$ and sum. The tail with numerator $s_j$ is at most $O(s_J)$, and the partial sum of $1/R_j$ is $O(1+\ln J)$ by the same logarithmic telescoping, now up to $J+O(1+\ln J)$. Since $L_j\le1$ and $R_j=O(1+\ln j)$, this gives (4) and the claimed bound on the number of exceptions. If $A_j$ is bounded, the necessary condition $A_jB_j\gg1$ for an exception instead gives $L_j\ll B_j$ there as well. In particular $A_j$ stays bounded in terms of $K$ when $s_j\le K(\ln j/j)^3$.

## A degree loss that is impossible at every minimizing width

There is a pointwise restriction even at the exceptional indices. Let $\alpha$ minimize the ordinary binary support among nontorsion algebraic units at a width $n$ with $`Y_n(\alpha)<2^n`$. For every odd prime $q$,

~~~math
             [\mathbb Q(\alpha):\mathbb Q(\alpha^q)]\ne q-1 .          \tag{10}
~~~

Together with exclusion of the full substitution $q$, this shows that cubing always preserves degree at such a minimum. In general, if raising to the exponent $q$ for a prime $q$ loses any degree, the smaller unit in the norm argument must generate a field having a nontrivial intersection with $\mathbb Q(\zeta_q)$.

To prove (10), suppose the index equals $q-1$. For $\gamma$ constructed by the norm in (7), $\mathbb Q(\gamma)=\mathbb Q(\alpha^q)$ since $\gamma^q=\alpha^q$. Write $\alpha=\zeta\gamma$ for a primitive $`q`$th root of unity. Then $\zeta$ has degree $q-1$ over $\mathbb Q(\gamma)$ and the only dependence among $1,\zeta,\ldots,\zeta^{q-1}$ over that field is generated by their sum. We have $q\le n$ since $`q-1\le\deg\alpha<n`$.

For $`0\le i<q`$ let $A_i$ be the set of binary sums at $\gamma$ using positions congruent to $i$ modulo $q$. The ordinary support at $\alpha$ is the image of the map

~~~math
              (a_i)_{i=0}^{q-1}\longmapsto\sum_i\zeta^i a_i,
                         \qquad a_i\in A_i .
~~~

Two tuples have the same image exactly when all their coordinate differences are equal. On the first $q-1$ classes choose signs $\eta_i$ with sum zero. The value $`b=\sum_{i<q-1}\eta_i a_i`$ is therefore determined by the image. Let $Z$ be the number of its possible values. Each $A_i$ is a translate of $-A_i$ by complementation, so $Z$ also counts the unsigned sums on these classes. Thus $`Y_n(\gamma)\le Z|A_{q-1}|`$.

Each fixed $b$ accounts for at least $`|A_{q-1}|`$ images at $\alpha$, by fixing the first $q-1$ coordinates and varying the last one. If two distinct tuples ever have the same image, their first $q-1$ coordinates differ by a fixed nonzero element $z$ in every position. They give the same $b$. Varying the last coordinate for each choice supplies two translates of $\zeta^{q-1}A_{q-1}$ differing by $-\zeta^{q-1}z$. These translates are distinct since the set is finite in a torsion-free group. Hence $`Y_n(\alpha)> Z|A_{q-1}|\ge Y_n(\gamma)`$, contradicting minimality.

It remains that the map is injective, so $`Y_n(\alpha)=\prod_i |A_i|`$. Put $\beta=\alpha^q$. Each $`|A_i|`$ counts a consecutive block at $\beta$ of the corresponding class length. Hence $`Y_n(\beta)\le\prod_i|A_i|<2^n`$. Take a shortest nonzero signed collision at $\beta$, with coefficients in $`\{-1,0,1\}`$ and trimmed of zero endpoints. Its length is between two and $n$, so it can be shifted across the first interior boundary of these consecutive blocks. Its part in the first block is nonzero at $\beta$ by minimality of the collision length. Thus two distinct tuples of block values give the same sum and $`Y_n(\beta)<\prod_i|A_i|=Y_n(\alpha)`$, again impossible.

Finally for any prime degree loss the same norm construction gives $\mathbb Q(\alpha)=\mathbb Q(\gamma,\zeta_q)$. If $\mathbb Q(\gamma)$ and the cyclotomic field had trivial intersection, Galois theory would give relative degree $q-1$, excluded by (10).
