# The shift and height of a projection retaining the full deficit

## A necessary shift even for different centers

Use the [two return experiments and their centers](all-prime-field-projections-of-the-lists-in-a-return.md#a-count-with-coefficients-chosen-after-sampling) with $`t_1=t_2=t\in(0,1)`$. Thus $`A_j`$ are the centers, $`J_j`$ the lists including repetitions, and

~~~math
 U_j(I)=\sum_{i\in J_j:\ i\in I}\{-x^i,0,x^i\},\qquad U_j=U_j(\mathbb Z),
 \qquad S=ns=\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|.
~~~

Allow all couplings there. Use the [fitted unit](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) $\alpha$ reducing to $x$, with $K=\mathbb Q(\alpha)$, $d=[K:\mathbb Q]$, $H=\ln M(\alpha)\sim s$ and $d\ln(4n)=o(S)$. Write $`h_K`$ for logarithmic Weil height multiplied by $d$. In particular $`h_K(\alpha)=H`$.

Take the integer $b$ nearest the mean position of $`A_2`$ minus the mean position of $`A_1`$, breaking ties arbitrarily. With probability tending to one the following assertions hold simultaneously for all $`\lambda\in\mathbb F_p^\times`$ with

~~~math
              \ln|\lambda U_1-U_2|\le tS+o(S).                       \tag{1}
~~~

Use any prescribed deterministic vanishing relative tolerance here. By the [projection formula (2)](all-prime-field-projections-of-the-lists-in-a-return.md#a-count-with-coefficients-chosen-after-sampling) this also applies, enlarging the vanishing tolerance if needed, to retaining the full deficit $tS+o(S)$ in the entropy of the sum of the corresponding frequencies.

**Theorem.** There is a unique lift $\beta$ of $\lambda$ as a quotient of nonzero differences from $`U_2,U_1`$ evaluated at $\alpha$. It satisfies

~~~math
      h_K(\beta\alpha^{-b})=o(S),\qquad h_K(\beta)=|b|H+o(S).          \tag{2}
~~~

Uniformly over integer intervals $I$,

~~~math
 \boxed{\begin{aligned}
         |A_1\cap I|&=|A_2\cap(I+b)|+o(n),
     \\ \ln|\lambda U_1(I)-U_2(I+b)|&=s|A_1\cap I|+o(S).
 \end{aligned}}                                                       \tag{3}
~~~

In particular the shift is the same for every such multiplier. We prove a separate [height inequality for powers](#a-height-bound-for-powers) without the full-deficit assumption.

## Two size estimates for the lists

With probability tending to one we have, uniformly over intervals,

~~~math
                 \ln|U_j(I)|=s|A_j\cap I|+o(S).                      \tag{4}
~~~

Indeed the [Poisson entropy excess (13)](predicting-the-positions-of-a-return-from-a-fraction-of-its-draws.md#from-low-entropy-to-local-equidistribution) is $o(S)$ on all intersections $`A_j\cap I`$. By the [small subset argument (4)–(5)](ordinary-support-on-a-predicted-set-and-entropy-on-the-returned-positions.md#one-entropy-bound-controlling-every-small-subset), after trimming $o(n)$ sites from each such intersection any subset of $O(S)$ sites there has ternary log support at most $`s|A_j\cap I|+o(S)`$. This holds uniformly by passing to subsequences of convergent intersection density. At zero limiting density one may trim the entire intersection. There are just $\exp(o(S))$ possible exceptional sets, since the center family has that size and there are $O(n^2)$ interval traces. By the [small-set hit estimate before (5)](all-prime-field-projections-of-the-lists-in-a-return.md#what-holds-before-choosing-a-matrix) each receives $o(S)$ slots simultaneously. The list has only $o(S)$ repeats and slots outside its center by the [transfer for returned positions](ordinary-support-on-a-predicted-set-and-entropy-on-the-returned-positions.md#transfer-to-the-returned-positions). This proves the upper bound. Apply it also to the two complementary pieces and use $`\ln|U_j|=tS+o(S)`$ for the reverse inequality.

For every fixed $m\ge1$, on all but a vanishing fraction of tuples $`a_1,\ldots,a_m`$ sampled uniformly in $[0,n)^m$, we also have

~~~math
   W_j=\sum_{l=1}^m x^{a_l}U_j,\qquad
   \ln |W_j|=s\left|\bigcup_{l=1}^m(A_j+a_l)\right|+o(S),\qquad
   \ln|3W_j|=\ln|W_j|+o(S).                                          \tag{5}
~~~

Here $`3W_j`$ is a sumset. To prove this, repeat the **same** center and list $m$ times, which is allowed by the [projection theorem (1) and (7)](all-prime-field-projections-of-the-lists-in-a-return.md#counting-both-sides-of-a-fiber). Take a constant rank $m-1$ matrix with kernel the all-ones line and multiply its columns by $`x^{-a_l}`$. Its kernel now gives the displayed sum. In the [rank formula (1)](the-entropy-of-linear-images-of-return-frequencies.md#a-rank-formula-at-the-prime) the formal intersection has dimension $`m|A_j|-|\bigcup_l(A_j+a_l)|`$, since the one imposed sum of the formal coordinates has image spanned by the union of their monomials. This proves (5) for prescribed shifts, also immediate for $m=1$. Uniformity in prescribed shifts, averaging and Markov's inequality give the assertion about tuples. We may work on deterministic sequences of outcomes satisfying (4) and (5) for every fixed $m$, by diagonalization.

## Packing an affine fiber

For sets of algebraic integers $U,V$ with all embedding radii at most $`R_\sigma\ge1`$, counting complex conjugates separately, and $\gamma\in K^\times$, consider a fiber $\gamma u-v=z$ on $U\times V$ with at least two pairs. Its size $F$ satisfies

~~~math
              \ln F+h_K(\gamma)\le\sum_\sigma\ln R_\sigma+O(d).        \tag{6}
~~~

Indeed every nonzero difference of the second entries has absolute value at each finite place at most $`\min(1,|\gamma|_v)`$, using the usual local degree weights. At infinity it is bounded by $`2R_\sigma\min(1,|\sigma\gamma|)`$. Normalize each archimedean coordinate by $`R_\sigma\min(1,|\sigma\gamma|)`$. The product formula gives separation in maximum norm at least $e^{-L/d}$ where $`L=\sum\ln R_\sigma-h_K(\gamma)`$, and diameter at most two. Thus $L\ge-d\ln2$. Packing in real dimension $d$ gives $F\le(1+4e^{L/d})^d$, proving (6).

For fixed bounded sums of the list sets, even with shifts of size $O(n)$, individual equalities and equalities of products of any fixed number of elements lift exactly from the prime. Indeed negative powers are integral and the norm of a nonzero difference is at most $`\exp(O(nH+d\ln n))<p`$. Consequently two pairs on one fiber with nonzero slope determine its unique lifted ratio of differences. This same ratio works on all other fibers by cross multiplication, also after shifting the input sets and adjusting the slope by the corresponding power. In (6) for sums on $[0,N]$ with boundedly many copies and $N=O(n)$ we may use $`R_\sigma=Cn\max(1,|\sigma\alpha|)^N`$, of total log radius $NH+o(S)$.

## A height bound for powers

For $`\lambda\in\mathbb F_p^\times`$, put $`U=U_1`$ and $`c=\ln|U-\lambda U|-\ln|U|`$. For every integer $j\ge1$ with $`jc<\ln|U|`$, the slope $\lambda$ has a unique lift $\gamma$ as a quotient of differences from $U$, and

~~~math
         \boxed{j h_K(\gamma)\le nH-\ln|U|+jc+O(d\ln(4n)).}          \tag{7}
~~~

The triangle inequality for differences gives $`\ln|U-\lambda^i U|\le\ln|U|+ic`$ by induction, using $\lambda U$ as intermediate set. This follows by injecting one representative of each outer difference together with an intermediate element into the two difference sets. For $1\le i\le j$ a largest fiber has size at least $`|U|e^{-ic}>1`$. The lifts of these slopes are $\gamma^i$ by induction, since a product of two ratios equaling a third lifts by cross multiplication with just three factors, independently of $j$. Apply (6) to the last fiber, using $`h_K(\gamma^j)=j h_K(\gamma)`$.

## Filling an interval by common shifts

Assume (1). The largest fiber has size $\exp(tS+o(S))$ by averaging and the individual size bounds. Thus the lift $\beta$ exists and is unique in the stated sense. For any fixed $m$ and shifts in (5),

~~~math
                   \ln|\lambda W_1-W_2|\le
                             \min_j\ln|W_j|+o(S).                    \tag{8}
~~~

Indeed a maximal disjoint family of translates of $`U_2`$ by elements of $`\lambda U_1`$ has $\exp(o(S))$ members by (1) and symmetry. Thus $`\lambda U_1`$ is contained in that many translates of $`U_2-U_2`$. Summing over the $m$ shifts puts $`\lambda W_1-W_2`$ in $\exp(o(S))$ translates of $`3W_2`$. Interchange the sets and invert the slope for the second bound.

On a subsequence take weak limits of $`n^{-1}\sum_{i\in A_j}\delta_{i/n}`$. These have mass $t$ and densities at most one on $[0,1]$. Write $`[l_j,r_j]`$ for the smallest closed interval containing each support and $`w_j=r_j-l_j`$. For any fixed $\epsilon>0$, take $m$ sufficiently large but fixed. There are common shifts satisfying (5) for which both unions there have sizes at least $`(1+w_j-\epsilon)n`$. Indeed at each rescaled point $`z\in(l_j,r_j+1)`$ a uniform shift covers it with limiting probability equal to the limiting mass of $[z-1,z]$, which is positive. To see positivity use the left endpoint for $z\le1$ and the right endpoint for $z>1$. The expected missed fraction in this interval thus tends to zero as $m\to\infty$ after $n\to\infty$, by integrating the miss probabilities on the rescaled grid. Markov's inequality gives the simultaneous choice.

Delete slots outside $`[(l_j-\epsilon)n,(r_j+\epsilon)n]`$ in each original list. Each of the two deleted pieces has $o(n)$ center sites and hence log support $o(S)$ by (4). Its deletion in $m$ shifted copies costs at most $m$ times this log support. Hence the trimmed sums have log sizes between $`(1+w_j-\epsilon)S+o(S)`$ and $`(1+w_j+2\epsilon)S+o(S)`$, the latter by the embedding bound after shifting the interval to start at zero. By (8) the original log sizes agree to $o(S)$, so $`w_1=w_2=w`$ on letting $\epsilon$ decrease.

Translate the exponents of each trimmed sum down by $`p_j=\lfloor(l_j-\epsilon)n\rfloor`$. The new slope is $`\lambda x^{p_1-p_2}`$ and its lift is $`\beta\alpha^{p_1-p_2}`$. By (8) and averaging, a largest fiber still has log size at least $(1+w-\epsilon)S+o(S)$. The translated supports use positions through $(1+w+2\epsilon)n+O(1)$. Formula (6) gives

~~~math
               h_K(\beta\alpha^{p_1-p_2})\le3\epsilon S+o(S).
~~~

Thus for $`b_0=\lfloor(l_2-l_1)n\rfloor`$ we have $`h_K(\beta\alpha^{-b_0})=o(S)`$, since $`p_2-p_1=b_0+O(1)`$.

## Splitting the projection at any cut

Set $`\eta=\beta\alpha^{-b_0}`$. Shift every index of the first list by $`b_0`$ and compare with the second list. Any equality of projected sums lifts to a zero expression with coefficients $`c_i\eta+d_i`$ at powers $\alpha^i$, where the integers $`c_i,d_i`$ have magnitude $O(n)$. At a gap of length $g$ between two blocks of occupied positions, if the upper part is nonzero, divide it by the power at its first position. At finite places the result is bounded by $`\max(1,|\eta|_v)`$. At infinity it is bounded by $`C n^2\max(1,|\sigma\eta|)`$ for $`|\sigma\alpha|\le1`$. For larger moduli use the negative of the lower part to gain a factor $`|\sigma\alpha|^{-g}`$ in the same bound. The product formula therefore forces

~~~math
                       gH\le h_K(\eta)+O(d\ln n)=o(S).
~~~

It follows that across gaps of fixed positive relative length the projected support sizes multiply exactly.

For an arbitrary interval $I$, cut at both endpoints of $`I+b_0`$. Remove slots in strips of width $\epsilon n$ around each cut in both aligned lists. This costs $O(\epsilon S)+o(S)$ in log support by (4), since removing a whole strip costs at most its individual log support. Across the remaining gaps the support sizes multiply. Thus the sum of log projected sizes for the three pieces before deleting strips is at most $tS+O(\epsilon S)+o(S)$ by (1). It is at least the sum of the three maxima of the corresponding individual log sizes, which by (4) both separately total $tS+o(S)$ over the partition. Let $\epsilon$ tend to zero. On every piece the two individual logs must agree to $o(S)$ and the projected log must agree with both. This proves (3) with $`b_0`$.

The aligned empirical measures now have equal weak limits, so their mean positions differ by $o(n)$. Thus $`b-b_0=o(n)`$, which changes the height bound by $o(S)$ and each local log count by $o(S)$ by (4) on the boundary strips. The triangle inequality for heights gives the second formula in (2). The argument applies on every weakly convergent subsequence and to any choice of violating slope or interval there, proving uniformity.

These conclusions give necessary conditions for a preserving multiplier. They do not force one to exist between distinct centers or exclude vanishing $s$.
