# The Hamming bias controls every shorter collision rate

Fix an odd $n$-bit prime and a multiplier $x$ of order at least $n$. Let $C_j(z)$ be the probability of agreement between the sums of two independent uniform subsets of the first $j$ powers of $z$, starting at one. Write $K_j(z)=-\ln C_j(z)$. At a width $1\le N\le n$ set

~~~math
      a=\frac{K_N(x)}{N},\qquad L=\ln(1/a),\qquad
      \eta_N=N-2\mathbb E[J\mid\text{agreement at }x],
~~~

where $J$ is the number of positions on which these two length-$`N`$ subsets differ. Thus $\eta_N/N$ is the excess of the probability of a match over that of a mismatch at a uniformly chosen site given agreement of the sums.

## A lower bound from all strides at the original prime

For sufficiently small $a$, simultaneously for all positive integers $q,j$ with $qj\le N$,

~~~math
      \boxed{\displaystyle
         K_j(x^q)-qja
            \le (1+C\epsilon)\,\eta_N\ln(32j),\qquad
         \epsilon=\exp(-c e^{cL/a}) .}                               \tag{1}
~~~

Here $C,c>0$ are absolute. In particular a positive excess at **any one** shorter length or stride gives a lower bound for the bias in the full word. No degree enters the test. By conditioning on the omitted bits, the same upper bound for $K_j(x^q)$ also bounds the collision entropy on any subset of a translated progression of $j$ sites and stride $q$.

The proof first bounds the entropy lost when two ordinary blocks are joined. The mismatch between their readings lies in an algebraic integer lattice. Counting it using a quadratic weight gives a cost of $\tfrac12\ln j+O(1)$ per dimension. This half cancels the factor of two in the [lower estimate for the Hamming bias](the-hamming-distance-of-two-agreeing-ordinary-subsets.md#the-bounds).

## The overlap of two blocks

Let $\beta$ be any algebraic unit of degree $d$, using exact equality at $\beta$. Write

~~~math
        h_\beta=\lim_{j\to\infty} K_j(\beta)/j,\qquad
        T_\alpha(j)=\sum_{i=0}^{j-1}e^{-2i|\ln|\alpha||}
~~~

for each conjugate $\alpha$, including both members of a complex pair. The limit exists and equals the infimum by subadditivity, since separate agreements of consecutive blocks imply total agreement. We claim

~~~math
    \boxed{\displaystyle
          0\le K_j(\beta)-j h_\beta
                 \le\frac12\sum_\alpha\ln(32 T_\alpha(j))
                 \le\frac d2\ln(32j).}                                \tag{2}
~~~

Each neutral conjugate contributes $T_\alpha(j)=j$, whereas an off-circle one has $T_\alpha(j)\le (1-e^{-2|\ln|\alpha||})^{-1}$ uniformly in $j$.

Let $Z,Z'$ be independent differences of two uniform length-$`j`$ binary words and write $R(Z)=\sum_{i=0}^{j-1}Z_i\beta^i$. A collision of length $2j$ has a unique mismatch $w\in\mathbb Z[\beta]$ at the join,

~~~math
                   R(Z')=w,\qquad -\beta^{-j} R(Z)=w .
~~~

Write $\sigma(w)\in\mathbb R^d$ for all real embeddings and the real and imaginary parts at one embedding per complex pair, both scaled by $\sqrt2$ for the pair. The resulting squared norm is the sum of the squared moduli over all $d$ embeddings. The points $\sigma(w)$ are separated by at least $\sqrt d$, by the arithmetic-geometric mean inequality applied to a nonzero difference, whose absolute field norm is at least one.

In each embedding take the right block equation if $|\alpha|\le1$, and the left block equation otherwise. This gives a real matrix $B$ on the two blocks with $B(Z,Z')=\sigma(w)$ on the specified event. Put $G=BB^{\mathsf T}$. For a real row of $B$ its squared norm is at most $T_\alpha(j)$. For a complex pair the two squared norms sum to at most $2T_\alpha(j)$, since for the expanding roots the exponents run from $-j$ through $-1$.

For fixed $w$ the event, if nonempty, is a coset of the lattice of separate zero readings on the two blocks, whose probability at zero is $C_j(\beta)^2$. Every point of the affine span of this coset satisfies the displayed linear constraint. Thus its distance from the origin is at least the minimum norm of a real solution of $Bz=\sigma(w)$. By the [single-displacement estimate](ordinary-collision-probabilities-on-both-sides-of-a-prime-reduction.md#a-bound-for-a-single-displacement),

~~~math
       \frac{C_{2j}(\beta)}{C_j(\beta)^2}
          \le\sum_{w\in\mathbb Z[\beta]}
                 \exp\left(-\frac12\inf_{Bz=\sigma(w)}\|z\|^2\right), \tag{3}
~~~

where an empty constraint set contributes zero.

### Packing the weighted mismatches

Write $B_2$ for the closed Euclidean unit ball in the indicated dimension. For $R>0$ let $N(R)$ count the embedded points in $B(R B_2)$. This ellipsoid may be singular. The balls about the counted points of radius $\sqrt d/2$ have disjoint interiors. After rescaling by $2/\sqrt d$, their union is contained in

~~~math
                      B_2+\frac{2R}{\sqrt d} B B_2 .
~~~

Set $v=2R/\sqrt d$. This sum is inside the ellipsoid of shape matrix $(1+v)(I+vG)$, since its support function in direction $u$ is $`\|u\|+v\|B^{\mathsf T}u\|`$, whose square is bounded by $`(1+v)(\|u\|^2+v u^{\mathsf T}Gu)`$. Compare volumes and apply Hadamard to get

~~~math
      N(R)\le (1+v)^{d/2}\det(I+vG)^{1/2}
         \le (1+v)^d\prod_\alpha T_\alpha(j)^{1/2}.
~~~

Indeed for each pair of complex rows the product of the two diagonal entries of $I+vG$ is at most $(1+v T_\alpha(j))^2$ by their sum, and every $T_\alpha(j)\ge1$.

Let $S$ have the exponential distribution of mean one. The sum on the right of (3) is $\mathbb E N(\sqrt{2S})$. The triangle inequality in $L^d$ and Cauchy–Schwarz give

~~~math
    \left(\mathbb E(1+\sqrt{8S/d})^d\right)^{1/d}
        \le 1+\sqrt{8/d}\,(\mathbb E S^{d/2})^{1/d}
        \le 1+\sqrt{8/d}\,(d!)^{1/(2d)}\lt4 .
~~~

Consequently $2K_j(\beta)-K_{2j}(\beta)\le d\ln4+\tfrac12\sum_\alpha\ln T_\alpha(j)$. Sum this bound at lengths $2^rj$, with weights $2^{-r-1}$ for $r\ge0$. The left side telescopes to $K_j(\beta)-jh_\beta$. Since $T_\alpha(2^rj)\le2^r T_\alpha(j)$ and the weighted mean of $r$ is one, the sum gives (2).

## Transferring the rate and paying for the dimension

Use the [common minimizing lattice for all masks](ordinary-collision-probabilities-on-both-sides-of-a-prime-reduction.md#a-uniform-comparison-for-all-masks) at width $N$ and threshold $u=c_1L/a$ for a sufficiently small absolute $c_1>0$. There is a nontorsion algebraic unit $\beta$ reducing to $x$ and one lattice $U$ minimizing the objective

~~~math
              \ln\det U+(N-\mathrm{rank}\,U)u
~~~

with greatest rank both for the relations at $\beta$ and those at $x$. Write $`d_u=N-\mathrm{rank}\,U`$ and $d=\deg\beta$. We have $d\le d_u$ by the [Hamming bounds](the-hamming-distance-of-two-agreeing-ordinary-subsets.md#the-bounds). Those bounds also give $d_u\le(2+O(\epsilon))\eta_N$.

In the transfer of the ordinary collision probability we need the error proportional to $d_u$. In fact

~~~math
                    0\le K_N(\beta)-K_N(x)\ll d_u\epsilon .           \tag{4}
~~~

For precision, project the full relation lattice at $x$ off the span of $U$, giving a lattice of rank $d_u$ whose rank-$`l`$ sublattices have determinant at least $e^{ul}$ by minimality. The sum over its points of $`e^{-\|z\|^2/2}`$ has logarithm $O(d_u\epsilon)$ by the [weakly stable Gaussian bound](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice). By the displacement estimate this sum bounds the ratio of the probability of a modular collision to the probability of a difference in $U$. The latter event implies the exact collision at $\beta$. This proves (4), decreasing $c$ in $\epsilon$ if necessary.

For each $q\ge1$ the field of $\beta^q$ has degree at most $d$. Moreover $h_{\beta^q}\le qh_\beta$. Indeed retaining only the positions $0,q,\ldots,(m-1)q$ from a word of length $qm$ cannot increase collision entropy, by contraction of the probability two-norm under convolution. Divide by $m$ and let $m$ tend to infinity. Thus for $qj\le N$, reduction, (2) and (4) give

~~~math
 \begin{aligned}
        K_j(x^q)
           &\le K_j(\beta^q)
            \le j h_{\beta^q}+\frac d2\ln(32j)
            \le \frac{qj}{N}K_N(\beta)+\frac d2\ln(32j)
          \\ &\le qja+O(d_u\epsilon)+\frac{d_u}2\ln(32j).
 \end{aligned}
~~~

This proves (1), including the absence of an additive error growing separately with $N$.

## A test on shorter progressions

At $N=n$ let $b=\lfloor\ln2/a\rfloor$ and define the statistic

~~~math
     B_n=\max_{\substack{q,j\ge1\\qj\le n}}
                 \frac{K_j(x^q)-qja}{\ln(32j)}.
~~~

It is nonnegative by $q=1,j=n$. At any progression with all subset sums distinct and $qa\lt\ln2$, (1) gives the concrete lower bound

~~~math
           \eta_n\ge
             \frac{j(\ln2-qa)}{(1+C\epsilon)\ln(32j)} .
~~~

The test also uses all progressions with partial collisions. For any fixed $\delta>0$ the following would suffice for uniform exponential growth. At every eligible input with sufficiently large $b$, at an unbounded set of bit lengths, require

~~~math
                        B_n\ge(1+\delta)\eta_n .                      \tag{5}
~~~

Indeed $\eta_n>0$ at small $a$ by the dimension bound, so (1) rules this out for unbounded $b$. For rational $\delta$ the comparison is a finite integer test. It asks for one pair $q,j$ with $C_j(x^q)^n(32j)^{(1+\delta)n\eta_n}\le C_n(x)^{qj}$, and one can clear the denominator in the exponent.

There is also a version involving no conditional means. Under failure of uniform growth the [exponentially small Hamming bias](the-hamming-distance-of-two-agreeing-ordinary-subsets.md#a-purely-combinatorial-test) holds on one input at each sufficiently large bit length with $a\to0$. By (1), on the same inputs

~~~math
       \frac{B_n}{n}\ll a^{-1/2}\exp\left(-\frac{\pi^2}{8a}\right)
                        =o(5^{-b}).
~~~

Thus $B_n\ge n/5^b$ under the same quantifiers as (5) would suffice as well. The logarithm in the denominator of $B_n$ matters. A deviation on a long interval has to pay for that logarithm, and a fixed injective progression alone cannot give a lower bound proportional to $n$. Neither uniform test is proved here.
