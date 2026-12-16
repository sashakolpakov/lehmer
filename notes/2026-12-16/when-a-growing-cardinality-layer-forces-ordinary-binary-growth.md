# When a growing cardinality layer forces ordinary binary growth

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, and $\mathop{\mathrm{ord}}_p(x)\ge n$. Let $Y_n(x)$ count the distinct ordinary binary sums of $1,x,\ldots,x^{n-1}$. For $1\le h\le n$ let $\Sigma_h(x)$ be the sums of exactly $h$ distinct sites. Let $B_h(x)$ be the fraction of the $\binom nh$ subsets whose endpoint has a second representation using exactly $h$ sites.

There are absolute constants $c,C>0$ such that, at every sufficiently large prime and simultaneously for every
$1\le h\le c(\ln n/\ln\ln n)^{1/4}$,
~~~math
  B_h(x)\le C\,\frac{h^2}{n},\qquad
  B_h(x)>C\,\frac{h^3}{n^2}\quad\Longrightarrow\quad
                        Y_n(x)>e^{n/55}.                                \tag{1}
~~~
Thus an excess of ambiguous representations on one growing cardinality layer forces an exponential number of ordinary endpoints on the same $n$ positions. At the short-prefix marks below the test also reaches cardinalities $h=n^{2/3-o(1)}$, with an explicit logarithmic cost in the ambiguity threshold.

## A collision forces the sampled subset to contain one side of a short relation

Compare two distinct $h$-subsets with equal sum, giving the sampled subset positive signs. Cancel common sites and partition the remaining signed terms into nonempty zero subsums which have no nonempty proper zero subsum with those signs. The total numbers of positive and negative terms are equal. Consequently at least one part has at least as many positive as negative terms. If its size is $s$, all of its at least $\lceil s/2\rceil$ positive sites belong to the sampled subset. A part of size two must have two positive sites if it has a positive majority or tie, since distinct powers are different under the order hypothesis.

The number of signed parts of size $s$ with smallest exponent translated to zero is at most $\exp(C_0s^5\ln(2s))$ for an absolute $C_0$. This is the prime-field estimate for signed tuples with no proper vanishing subsum. Divide the exponents into cells of length $\lfloor c_s\ln p\rfloor$ with $c_s=1/(4s\ln(s!s^s))$. At a fixed choice of cells the integer-minor lifting lemma places every solution of the given signs in one characteristic-zero unit equation of rank at most $s-1$. A vanishing subsum in the lift would also vanish modulo $p$. Distinct offsets give distinct powers even for a torsion lift because its order is at least $n$. The Amoroso–Viada bound for nondegenerate solutions, together with at most $(O(s^2\ln(2s)))^{s-1}$ cell labels and the choices of signs and ordering, gives the stated bound. If the cell length is below two then $n=O(s^2\ln(2s))$ and counting all tuples suffices. This uses nondegeneracy for the given signs throughout. [Prime-field lifting lemma](../../research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#lifting-short-cells-with-arbitrary-relative-phases) · [Uniform dependence on the number of terms](../../research/lehmer-mahler-measure/how-many-minimal-signed-relations-small-dissociation-forces.md#how-long-the-relations-must-be) · [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27)

There are at most $n$ translates of each part on these positions. A uniform $h$-subset contains $a$ prescribed distinct sites with probability at most $(h/n)^a$. Hence the contribution of size $s\ge3$ to the union bound for $B_h$ is at most
~~~math
       n\exp(C_0s^5\ln(2s))(h/n)^{\lceil s/2\rceil}.
~~~
For $s=2$ one may use exponent two. The sizes stop at $2h$. Choose $c$ small enough that $C_0s^4\ln(2s)\le\ln(n/h)/16$ for all $s\le2h$ in (1). The sum from $s=7$ onward is at most $n\sum_{s\ge7}(h/n)^{7s/16}\ll n(h/n)^3$. The terms of sizes two through four cost $O(n(h/n)^2)$, and sizes five and six cost $O(n(h/n)^3)$. This proves the first bound. If $Y_n(x)\le e^{n/55}$, the all-prime short-relation theorem excludes every nonzero signed relation of weight at most four on these positions, giving the second bound. [All-prime four-term exclusion](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

## Localizing a relation on larger cardinality layers

Now assume additionally that $b=\lfloor\log_2 n\rfloor$ and $Y_b(x)\le e^{b/4}$. At every sufficiently large prime the short-prefix theorem supplies a nontorsion unit $\alpha$ of degree $d<b$ and log Mahler measure $H>0$ whose binary partition on all $n$ sites agrees with the one at $x$. It gives $H\gg(\ln(3b))^{-3}$ and $\ln Y_n(x)/n\ge(1-e^{-2H})/2$. Set
~~~math
                         G=\frac{d\ln(2h)}{H}.
~~~
For any integer $r\ge1$, suppose there is no nonempty signed zero sum on these $n$ positions of weight at most $2r$ and exponent span at most $(2r-1)G$. Then
~~~math
 1-\frac{|\Sigma_h(x)|}{\binom nh}
       \ \le h(2eGh/n)^r,\qquad B_h(x)\le2h(2eGh/n)^r.                 \tag{2}
~~~
Here $e$ in the bound is the base of the natural logarithm. The contrapositive produces a signed relation with both stated bounds at the original multiplier. [Short-prefix theorem and degree-height bounds](the-first-drop-as-a-ratio-of-two-theta-coefficient-counts.md#what-a-short-binary-collision-supplies)

Keep the $h$-subsets with at most $r$ sites in every interval of diameter $2rG$. In a collision between two such subsets, cancel shared sites and lift to $\alpha$. Every gap of length greater than $G$ between occupied positions splits the signed equality into two zero subsums. Indeed, divide the upper part by its lowest power of $\alpha$. At contracting and neutral embeddings the modulus is at most $2h$. At an expanding embedding $a$, use the lower part to bound it by $2h|a|^{-\mathrm{gap}}$. The absolute norm is at most $`(2h)^d e^{-\mathrm{gap}\,H}<1`$, forcing the upper part and hence the lower part to vanish. Applying this successively leaves nonempty zero subsums with all gaps at most $G$. [Native gap splitting](../../research/lehmer-mahler-measure/ordinary-sums-of-a-fixed-number-of-powers-at-a-slow-multiplier.md#unique-representations-at-an-algebraic-unit)

A part of size at least $2r+1$ would put its first $2r+1$ sites in an interval of diameter $2rG$, with at least $r+1$ from one retained subset. Every part must therefore have weight at most $2r$ and span at most $(2r-1)G$, contrary to the assumption. This proves injectivity on the retained subsets. The probability of discarding a random subset is at most $n\binom{\lfloor2rG\rfloor}{r}(h/n)^{r+1}\le h(2eGh/n)^r$, by choosing the smallest of $r+1$ neighboring sites. Each discarded subset can make at most one retained subset ambiguous, which proves (2).

In particular a reciprocal nontorsion $\alpha$ admits no signed relation on four or fewer distinct sites. To check arbitrary signs, apply the reciprocal embedding to the signed powers: it sends each signed term to its inverse. For four terms write the equality as $u+v=w+z$ between signed powers. The common sum cannot vanish because the exponents are distinct and $\alpha$ is nontorsion. The reciprocal equality gives $uv=wz$ upon division, forcing equality of the unordered pairs, again impossible. For three terms normalize two signed powers by the third to get $u+v=u^{-1}+v^{-1}=1$. Then $uv=1$, so both are roots of unity. One or two terms are immediate. [Signed relations through coefficient cost four](../2026-12-15/a-short-relation-test-for-exponential-subset-growth-at-every-prime.md)

Since $G\ll(\ln n)(\ln\ln n)^3\ln(2h)$, (2) with $r=2$ yields an absolute constant $C_1$ for which every such reciprocal mark satisfies
~~~math
 B_h(x)\le C_1\,\frac{h^3(\ln n)^2(\ln\ln n)^6\ln^2(2h)}{n^2}.         \tag{3}
~~~
At any filtered mark exceeding this bound the marked unit must be nonreciprocal. With $\vartheta>1$ defined by $\vartheta^3=\vartheta+1$, Smyth's theorem and the short-prefix estimate give $Y_n(x)\ge\exp(n(1-\vartheta^{-2})/2)$. In particular almost every $h$-subset is uniquely represented at every filtered reciprocal mark if $h=o(n^{2/3}/((\ln n)^{4/3}(\ln\ln n)^2))$. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

At the larger scale $h\asymp n(\ln\ln n/\ln n)^3$, a fixed positive lower bound on $B_h(x)$ forces a relation of weight $O(\ln n/\ln\ln n)$ and span $O((\ln n)^3(\ln\ln n)^2)$. In fact $2eGh/n\ll(\ln\ln n)^6/\ln n$. Taking $r=\lceil3\ln n/\ln\ln n\rceil$ in (2) gives a right side tending to zero. The contrapositive gives the weight and span, with constants uniform if the two comparison constants for $h$ are fixed. The conclusion at this larger scale supplies a relation; obtaining a fixed positive growth exponent from every such relation remains open.
