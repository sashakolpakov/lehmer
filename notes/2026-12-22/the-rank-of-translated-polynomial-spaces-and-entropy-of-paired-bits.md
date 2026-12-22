# The rank of translated polynomial spaces and entropy of paired bits

A random position can carry two independent bits with weights $A(x^l),B(x^l)$ times the power at that position. We allow **any** fixed pair of integer polynomials with $A,B\ne0$ and $A\ne\pm B$. In particular the constant terms can agree, vanish or be opposite. The stride $l$ can increase. The proof uses a rank estimate on one color at a time. Information in this note is in nats.

## Recording the position moments

Let $W\subset\mathbb Q[T]$ be a space of dimension $r\ge1$. For finitely many distinct nonnegative integers $i$ let $`W_i\subseteq W`$ be arbitrary subspaces, and let $`L=\sum_i T^i W_i`$. Then

~~~math
            \boxed{\displaystyle
                 r\dim L\ \ge\ \sum_i\dim W_i.}                      \tag{1}
~~~

Indeed the following map from the external direct sum $`\bigoplus_i W_i`$ into $L^r$ is injective,

~~~math
          (w_i)_i\longmapsto
                 \left(\sum_i i^k T^i w_i\right)_{0\le k\lt r}
~~~

with $0^0=1$. Write $`D=T\,d/dT`$. If the output vanishes, then

~~~math
             \sum_i i^k T^i D^j w_i=0\qquad (k+j\lt r).
~~~

This follows by applying $D$ to the preceding row and subtracting the case of exponent $k+1$. In a basis $`f_1,\ldots,f_r`$ of $W$ write $`w_i=\sum_a c_{ia} f_a`$. The equations at $k=0$ give the matrix $`(D^j f_a)_{j,a}`$ times the column $`(\sum_i c_{ia}T^i)_a`$ equal to zero. Choose the basis with distinct degrees. The highest coefficient of its determinant at degree $`\sum_a\deg f_a`$ is a nonzero Vandermonde determinant in those degrees times the product of the leading coefficients. Thus every $`c_{ia}`$ vanishes. For $r=2$ the two records are just the sum and the same sum weighted by site index.

## The sampling theorem

Let $\beta$ run through nontorsion algebraic units of degree $d$ with positive log Mahler measure $H\to0$. Put $M=nH$ and assume $d\ln(6n)=o(M)$. Use $x=\beta$ or its reduction at any $n$-bit prime. Take an integer $1\le l=o(n)$. At each site of a uniform $k$-set from $[0,n)$ choose independently a color $a$ with fixed law $\pi$ on a fixed finite set. Suppose $k/M$ tends to a positive finite limit.

Color $a$ has a fixed set $`\mathcal A_a`$ of $b\ge2$ distinct integer polynomials in $U$, with common size $b$ over the colors. Write $`V_a`$ for the rational span of the differences in that alphabet and $`r_a=\dim V_a`$. Assume for each subspace $`W\subseteq V_a`$ and polynomial $f$,

~~~math
              |\mathcal A_a\cap(f+W)|\le b^{\dim W/r_a}.             \tag{2}
~~~

At site $i$ of color $a$ choose a uniform independent letter $`F_i\in\mathcal A_a`$. Let $h(K)$ be the entropy of the sum $`\sum_i x^i F_i(x^l)`$ at fixed colored sample $K$. Then

~~~math
          \boxed{\displaystyle
             \mathbb E h(K)=\min(k\ln b,M)+o(M).}                    \tag{3}
~~~

In fact at each fixed positive tolerance times $M$ the probability of a deviation is exponentially small in $M$.

All two-letter alphabets qualify. So do all $`\{0,A,B,A+B\}`$ with $A,B\ne0$, $A\ne\pm B$. When their span is one-dimensional (2) is automatic. Otherwise the four vertices of the parallelogram have at most two points on a line. More generally the vertices of a cube on any rationally independent list of polynomials satisfy (2), since a suitable set of $\dim W$ coordinates in that basis separates points in $f+W$ within the span.

The result concerns the mean entropy for independently colored sites. The [local alphabet maximum bound](../2026-12-20/the-largest-atom-after-choosing-local-polynomial-multipliers.md#changing-the-whole-alphabet) has stronger quantifiers for its own class of alphabets. Here we allow different colors to require unrelated polynomial spaces.

## Entropy charged to one color

At the unit the support has log size at most $M+o(M)$ by the [embedding count](two-adjacent-powers-at-the-critical-sample-size.md#how-the-finite-experiment-recovers-the-limit). Indeed width is $n+O(l)$ and total absolute coefficient sum is $O(n)$. The log absolute norm of any nonzero difference satisfies the same upper bound, so all equalities agree on reduction. Each fixed nonzero polynomial at $\beta^l$ is eventually nonzero by the degree argument in the [probe estimate on residue classes](../2026-12-21/low-weight-relations-in-clusters-of-random-positions.md#the-rank-estimate-along-residue-classes). It suffices to prove the lower bound at the unit.

As in the [exchangeable word argument (4)–(7)](../2026-12-21/overlap-at-every-prescribed-translation-below-the-mask-threshold.md#several-prescribed-multipliers-on-one-random-list), we can condition on any family of colored samples of probability $e^{-o(M)}$. Proving the same mean lower bound under all such conditionings proves the exponential assertion by contradiction along subsequences. Discard any colors of probability zero.

Draw the sum under the stated law, then draw two independent uniform words from its fiber. Give the sites a uniform order. Let $`W_0`$ keep the ordered sites and colors, and $`W_1`$ the full letters $(i,a,F,F')$. Give each letter value $\beta^i(F-F')(\beta^l)$, so their total is zero. We have

~~~math
 \begin{aligned}
   \mathsf H(W_0)&=k(\ln n+\mathsf H(\pi))+o(k),
   \\ \mathsf H(W_1)&=\mathsf H(W_0)+2k\ln b-\mathbb E h(K).
 \end{aligned}                                                       \tag{4}
~~~

The first assertion follows because the divergence of $`W_0`$ from independent uniform positions and independent colors is $o(k)$, charging $O(k^2/n)$ for distinctness and $o(k)$ for the family. Its one-letter marginal is therefore within $o(1)$ in variation of the reference law. The second assertion is the chain rule on drawing the sum and the two words.

For fixed small $\kappa>0$ take a prefix $A$ of length $j$, then a block of length $t$, with $j\le\kappa t$, $j+t\le k/2$, $\theta=t/M$ bounded below at fixed parameters, and drop in next-letter conditional entropy at most $\kappa$ across the block. Such a block exists because these conditional entropies decrease by exchangeability and are between $\ln n-O(1)$ and $\ln n+O(1)$ through half the word by (4). Use more successive blocks with length at least the previous total divided by $\kappa$ than the bounded variation divided by $\kappa$, taking the first a sufficiently small fixed fraction of $k$.

Write $`P_A`$ for the next-letter law given $A$ and $Z$ for the sum of the block values. Given $A$, both the block and the suffix determine $Z$. Subtract their mutual information when bounding their joint entropy to obtain

~~~math
       \mathsf H(W_1)\le k\mathbb E\mathsf H(P_A)
                            -\mathsf H(Z\mid A)+O(j).                \tag{5}
~~~

The prefix costs at most $j(\ln n+O(1))$. In particular $\mathsf H(Z\mid A)=O(M)$. The position and color marginal of $`P_A`$ differs from the reference in expected variation by $O(\sqrt\kappa)+o(1)$. Indeed the conditional divergence of the remaining sites and colors from product, in mean, is at most $o(k)+2j\ln b$ by first giving the prefix sites and colors and then its two words. Divide by $k-j$ by exchangeability and apply Pinsker.

Mark all letters of $`P_A`$-mass at least $\alpha/n$, with $\alpha>0$ small and fixed. At $(i,a)$ let $`W_{ia}\subseteq V_a`$ be the span of $F-F'$ for these marked letters. Put

~~~math
           u_A=\max_a \frac1{n r_a}\sum_i\dim W_{ia},
                   \qquad u=\mathbb E u_A.
~~~

Given the position, color and first digit, a marked second digit has at most $`b^{\dim W_{ia}/r_a}`$ choices by (2). The unmarked mass is $O(\alpha)$ by counting the possible letters. Announce that flag and charge the whole alphabet for unmarked digits. Averaging the marked bound against the position and color marginal, then bounding a weighted average over colors by its maximum, gives

~~~math
        \mathbb E\mathsf H(P_A)
        \le\ln n+\mathsf H(\pi)+(1+u)\ln b+
                 O(\sqrt\kappa+\alpha\ln(1/\alpha))+o(1).           \tag{6}
~~~

## The rank pays for the same maximum

For each realized prefix take one color attaining $`u_A`$ and at each site keep one marked representative per distinct difference polynomial of that color. In the formal variable $T$ their span is

~~~math
                \sum_i T^i W_{ia}(T^l)
~~~

where the notation substitutes $T^l$ for $U$. Substitution is injective. Apply (1) with the common space $`V_a(T^l)`$ of dimension $`r_a`$. Thus the formal rank of these marked values is **at least $`nu_A`$**, even when the minimizing or maximizing directions inside the alphabet change at each site.

We detail the dependency on the earlier probe estimates. By the [residue class rank bound (3)](../2026-12-21/low-weight-relations-in-clusters-of-random-positions.md#the-rank-estimate-along-residue-classes), the experiment with independent Poisson offers of mean $`\delta H/p_0`$ on the retained representatives, counts revealed, and acceptance probability $`p_0=e^{-L/\delta}`$ has entropy given the counts and prefix at least $Mu-\xi M$. For each fixed $\xi>0$ this holds on a further subsequence of every subsequence with $L$ fixed and all sufficiently small fixed $\delta$. The hypotheses are precisely the fixed finite polynomial list, stride $l=o(n)$ and the formal rank just proved. Coincidences of evaluated sums are allowed.

For the upper bound on this entropy use the [dummy-slot comparison (4)–(9)](../2026-12-20/transferring-independent-probes-to-two-coloured-signings.md#leaving-a-slot-available) as in the [block argument before (5)](../2026-12-21/low-weight-relations-in-clusters-of-random-positions.md#a-weighted-fiber-on-short-clusters). The letter values there can be arbitrary group elements. The entropy drop at most $\kappa$, the bound $\mathsf H(Z\mid A)=O(M)$ and the mass cutoff $\alpha/n$ give the upper bound

~~~math
       \mathsf H(Z\mid A)+M\left[\kappa\theta+
             O\left(\frac{\delta/\theta+L\sqrt\kappa}{\alpha}\right)
             +o(1)\right].
~~~

Indeed the thinned block costs at most $\mathsf H(Z\mid A)+\kappa t+\ln(t+1)$. The insertion bound summed over marked representatives is $`O((np_0/\alpha)(1/\theta+\ln(1/p_0)(\sqrt\kappa+O(t^{-1/2}))))`$ per unit of offer intensity. Multiply by $`\delta H/p_0`$ and use $`\delta\ln(1/p_0)=L`$. Fix $\alpha$ and the target accuracy first, then $L$, then sufficiently small $\kappa$, and finally sufficiently small $\delta$ relative to the fixed lower bound on $\theta$. Thus $\mathsf H(Z\mid A)\ge Mu$ up to arbitrarily small multiples of $M$.

Combining (4)–(6) gives, to within the same accuracy,
$\mathbb E h(K)\ge (1-u)k\ln b+uM$. Its lower bound by the minimum is independent of $u$. This proves (3).
