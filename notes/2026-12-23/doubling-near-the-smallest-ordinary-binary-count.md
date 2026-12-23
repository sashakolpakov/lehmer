# Doubling near the smallest ordinary binary count

The minimum in this test uses only the original subset sums. At a fixed bit length we can choose the most favorable doubling among **all** inputs close to that minimum. It suffices to bound it on a specified set of lengths. We prove this implication and an obstruction with an explicit constant.

## A question with integer comparisons

Take $j\ge3$, $n=2^j$ and $`b=\lceil\log_2 j\rceil`$. For every prime $`2^{n-1}<p<2^n`$ and every multiplier $x$ of order at least $n$ in the prime field put

~~~math
      A=\sum_{l=0}^{n-1}\{0,x^l\},\qquad C_j=\min_{p,x}|A|.
~~~

All sets consist of distinct residues. Use $A+A$ for the sum of two copies at the same input.

Keep $j$ if

~~~math
           C_i^{\,i^3}\ \ge\ C_j^{\,j^3 2^{i-j}}
                         \qquad (j\lt i\le 2j).                         \tag{1}
~~~

In particular the last comparison is $`C_{2j}^8\ge C_j^n`$.

**Open inequality.** At every sufficiently large retained $j$, is there at least one input satisfying both

~~~math
 \boxed{\displaystyle
     |A|^{jb}\le C_j^{jb+1},\qquad
     |A+A|^{j^5}\le 2^{19 n b^3}|A|^{j^5}\ ?}                       \tag{2}
~~~

An affirmative answer proves uniform exponential growth at **every** sufficiently large bit length and every allowed input. The comparison (1) is optional if one can prove (2) at all large $j$.

## The necessary growth of doubling

Use natural logarithms and set

~~~math
       s_j=\frac{\ln C_j}{2^j},\quad
       K_j=\min_{|A|^{jb}\le C_j^{jb+1}}\ln\frac{|A+A|}{|A|},
       \qquad R_j=j^3s_j .
~~~

Call $j$ a record if $`R_i\ge R_j`$ for every $i>j$. Every record passes (1). For large $n$ write

~~~math
     J=\ln n,\qquad \ell=\ln J,\qquad
     L_n=\ell^3/J^3,\qquad B_n=n\ell^3/J^5.
~~~

**Theorem.** Suppose there is no absolute $\epsilon>0$ such that $`|A|\ge e^{\epsilon n}`$ at every sufficiently large integer bit length and all allowed inputs. Then

~~~math
  \boxed{\displaystyle
       \limsup_{\substack{j\to\infty\\j\ \mathrm{a\ record}}}
                \frac{K_j}{B_{2^j}}
                       \ge\frac{27}{2}(\ln 2)^2 .}                  \tag{3}
~~~

The second comparison in (2) would bound the upper limit by $19(\ln 2)^3$, strictly smaller. Equivalently, under failure, at infinitely many retained lengths **every** input passing the first comparison in (2) violates the second.

The proof has two parts. At a record, small doubling forces the preceding index to be a record as well. This would propagate the bound to all large indices. A second comparison over a growing number of steps then rules out arbitrarily slow decay of the minima. This latter step is needed since $`\sum_j1/(j\lceil\log_2 j\rceil)`$ diverges.

## Lifting a choice near the minimum

Work under failure. The [fixed unit criterion](counting-zeros-of-a-polynomial-of-two-row-ratios.md#a-zero-count-with-an-integer-limit) gives nontorsion units of arbitrarily small positive log Mahler measure. Each fixed such unit realizes its binary readings at all sufficiently large bit lengths by [prime realization](one-prescribed-width-for-the-tauberian-rank-test.md#realizing-a-competitor-at-many-primes) and norm comparison. The log count is at most $nH+O(d\ln n)$ for degree $d$ and log measure $H$ by [packing](../2026-12-22/from-the-first-covering-alphabet-to-a-summable-expansion-bound.md#interpolation-up-to-the-first-norm-obstruction). Thus $`s_j\to0`$. Conversely, the [one-in-sixty-eight bound (1)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) applied to any exact minimum gives $`s_j\ge H`$ for some such unit with $d\le n/40$. The [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives

~~~math
                s_j\ge (9/4-o(1))L_n.                               \tag{4}
~~~

In particular $`R_j\to\infty`$, so there are arbitrarily late records.

Suppose $`K_j\le M B_n`$ at an index $j$ for fixed $M$. Choose an input attaining $`K_j`$ and put $`S=\ln |A|`$ and $`\epsilon_j=1/(jb)`$. Uniformly at such indices as $j\to\infty$, this input has a lift to a nontorsion algebraic unit with

~~~math
              H\le S/n\le(1+\epsilon_j)s_j,\qquad
                       d\ll K_j\ll_M B_n.                           \tag{5}
~~~

The partitions of both binary and ternary words agree with those at the unit.

Indeed use [the lifting argument](a-pole-test-with-one-binary-set-and-its-double.md#moving-the-word-length) with the present $n$ and $`K_j`$. Now $`r=\lfloor n/(100(1+K_j))\rfloor\gg_M J^5/\ell^3`$, so $r/\ln n\to\infty$. The readings with digits through $2^r-1$ have log size at most $`S+4r K_j\le(0.04+o(1))n`$. This permits the shifted gcd proof and gives the degree estimate. As $d=o(n/\ln n)$, a root of unity cannot have the required reduction order. The binary rate bound then gives (5).

Write $`S_v`$ for the log binary count at this unit on its first $v$ powers, so $`S_n=S`$. For $n/\sqrt j\le v\le n$ we can use this unit at a $v$-bit prime with order at least $v$. Indeed $d\ln(2d)=o(v)$ and $`vH+d\ln(2v)<(v-1)\ln2`$. As in the prime realization proof the log discriminant cost is $O(d\ln(2d))$ and the number of primes before excluding orders below $v$ is at least

~~~math
                 2^v\exp(-O(d\ln(2d)+\ln v)).
~~~

The product of the norms of the first $v$ differences of powers from one has log magnitude $O(dv+Hv^2)$, so the exclusion is harmless. In particular

~~~math
                    s_i\le S_v/v\quad\text{when }v=2^i
                           \text{ in this interval}.                \tag{6}
~~~

## Comparing consecutive lengths

Use the power basis at the unit, with $V$ the matrix of the first $v=n/2$ power columns. Write $Z=V[-1/2,1/2]^v$. Attach to each binary reading its centered unit cube. The cubes have disjoint interiors, and by the first $d$ columns the union lies in a translate of $2Z$. The volume formula for a zonotope and Cauchy–Binet give

~~~math
        S_v\le d\ln2+\tfrac12\ln\binom vd
                         +\tfrac12\ln\det(VV^{\mathsf T}).
~~~

Evaluating the rows at all conjugates and applying Hadamard gives the [Vandermonde bound (8)](../2026-12-21/the-radial-contribution-and-the-largest-folded-minor.md#retaining-the-radial-factors). For minimal polynomial $P$ we get

~~~math
       S_v-vH
       \le\tfrac12\big(dJ-\ln|\mathop{\mathrm{disc}}P|\big)
                               +O(d\ln(\mathrm e n/d)).             \tag{7}
~~~

The error is $`o(B_n J)`$ uniformly by (5) and monotonicity of $u\ln(\mathrm e n/u)$ up to $n$.

The [preservation inequality (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) gives $`S_n\ge S_v+vH-d\ln64`$. Combining with (5)–(7),

~~~math
 \begin{aligned}
  s_{j-1}-(1+\epsilon_j)s_j
       &\le(2S_v-S_n)/n
       \\ &\le\frac{dJ-\ln|\mathop{\mathrm{disc}}P|}{2n}
                                      +o(B_n J/n).
 \end{aligned}                                                       \tag{8}
~~~

Thus the earlier half of the word contributes its excess only once. We can discard the discriminant term since its log is nonnegative.

When $H\le J^{-3/2}$ we have $H\ln d\to0$ and $`n/d\gg_M J^5/\ell^3\ge J^{4.7}`$ eventually. Since $H\to0$ forces $d\to\infty$, the [shorter width lemma](binary-doubling-before-the-fifth-logarithmic-power.md) applies and gives

~~~math
                        K_j=(\ln2+o(1))d.                            \tag{9}
~~~

## Propagating the comparison backwards

Suppose (3) fails. Fix $`M<(27/2)(\ln2)^2`$ such that $`K_j\le M B_n`$ at all sufficiently large records. At any such record with $H>J^{-3/2}$, (5) and (8) give

~~~math
       s_{j-1}/s_j \le 1+\epsilon_j+O_M(\ell^3/J^{5/2})
                              =1+o(1/j).
~~~

Otherwise (9), (8) and (4) give

~~~math
       s_{j-1}/s_j
          \le 1+\left(\frac{2M}{9(\ln2)^2}+o(1)\right)\frac1j .
~~~

In either case the ratio is less than $(j/(j-1))^3$ for sufficiently large $j$. Hence $`R_{j-1}<R_j`$. Since $j$ is a record, $j-1$ is now a record too. Starting arbitrarily far out shows that every sufficiently large index is a record, so the doubling hypothesis holds throughout a tail.

## Handling the freedom in the first count

We still have to rule out a slowly decreasing sequence on which every large index is a record. Put $`i(j)=j-\lfloor\tfrac12\log_2 j\rfloor`$. Now $n/\sqrt j\le 2^{i(j)}\le 2n/\sqrt j$. By (6), packing and (5),

~~~math
      s_{i(j)}\le (1+\epsilon_j)s_j+
                                  O_M((\ln j)^3/j^{7/2}).            \tag{10}
~~~

The integer function $i(j)$ is eventually unbounded with increments zero or one. Starting at any large $r$, choose $`j_0=r`$ and successively $`i(j_{l+1})=j_l`$. The increments are comparable to $`\ln j_l`$. In each dyadic block $[u,2u)$ there are $O(u/\ln u)$ such indices. Thus the sum of $`\epsilon_{j_l}`$ in the block is $O(1/\ln^2 u)$, and the sum of the additive errors in (10) is $`O_M((\ln u)^2/u^{5/2})`$. Across the blocks the products of $`1+\epsilon_{j_l}`$ stay bounded, uniformly for large $r$. Iterating (10) to infinity and using $`s_j\to0`$ gives

~~~math
                          s_r\ll_M (\ln r)^2/r^{5/2}.                \tag{11}
~~~

In particular (9) now holds at every sufficiently large index. By (8),

~~~math
         s_{j-1}-s_j\le\epsilon_j s_j+
                    \left(\frac{M}{2\ln2}+o(1)\right)\frac{L_n}J .   \tag{12}
~~~

First iterate the multiplicative form of (12) from $j=r+1$ to infinity. For $t>r$ the intervening product through $t$ is at most $(t/r)^{1/2}$ when $r$ is large, since $`\epsilon_j=o(1/j)`$. The terminal term vanishes by (11), and the weighted sum of the errors is $`O_M(L_{2^r})`$ by dyadic grouping. Hence $`s_r=O_M(L_{2^r})`$. Now $`\epsilon_j s_j=o(L_n/J)`$, and ordinary summation of (12) gives

~~~math
        s_r\le\left(\frac{M}{6(\ln2)^2}+o(1)\right)L_{2^r},
~~~

since $`\sum_{j>r}L_{2^j}/(j\ln2)\sim L_{2^r}/(3\ln2)`$. This contradicts (4), proving (3).

The same proof works for any nonnegative relative tolerance $`\epsilon_j=o(1/j)`$ with

~~~math
          \sum_{l\ge1}\frac{2^l}{l}
               \sup_{2^l\le j<2^{l+1}}\epsilon_j<\infty .
~~~

Only (10) needs this extra summability. It holds, for example, for $1/(j(\ln j)^\alpha)$ with any fixed $\alpha>0$. What is missing is a construction or bound giving the second inequality in (2) for one of the available inputs.
