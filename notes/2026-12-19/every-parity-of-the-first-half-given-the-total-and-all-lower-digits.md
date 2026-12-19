# Every parity of the first half given the total and all lower digits

At a cut between two consecutive words the exceptional subspace in the [shift average](a-common-exceptional-quotient-for-binary-changes.md#averaging-all-conditional-deficits) can be eliminated completely. In particular, a single specified parity of the first half has an exponentially small prediction advantage at small entropy rate. The exponent is independent of the degree. We may reveal a large random subset of all original bits.

## The estimate

Let $\alpha$ be an algebraic unit of degree $d$, with monic minimal polynomial $P$. Take independent fair bits on $[-n,n)$, where $n\ge 16d$, and let $A,B$ be their readings on $[-n,0)$ and $[0,n)$ in $\mathbb Z[\alpha]$. Write $Z=A+B$. Set

~~~math
       b=\frac{\mathsf H(Z)}{2n}
~~~

with natural logarithms here. Independently retain each site with probability $u\in(0,1]$. Give the observer the mask and every **unretained** bit, denoting this information by $\mathcal M$. Write $[A]_q$ for reduction of the integral power basis coordinates modulo $q$, and $X_l$ for the binary vector of bits at level $l\ge0$ of these coordinates, using least nonnegative residues modulo $2^{l+1}$. In particular

~~~math
                  [A]_{2^{l+1}}=[A]_{2^l}+2^l X_l.
~~~

Write $R=\mathbb F_2[T]/(\bar P)$ and identify the vector of bits with an element of $R$. For a binary subspace $`W\le R^*`$, let $X_{l,W}$ be the evaluations of $X_l$ on a basis of $W$. The following entropy is in **bits**.

**Theorem.** There are absolute $c,C>0$ such that for every $W$ and $l$,

~~~math
 \boxed{\displaystyle
   \dim W-\mathsf H_2(X_{l,W}\mid Z,\mathcal M,[A]_{2^l})
       \le C(\dim W)\exp\left(-\frac{cu}{4^l b}\right).}                \tag{1}
~~~

The projection is fixed before the observer receives the data. For any single nonzero binary functional, even an arbitrary predictor using those data has success probability at most

~~~math
                    \tfrac12+C\exp(-cu/(4^l b)),
~~~

changing absolute constants, by Pinsker's inequality and Jensen's inequality. For $m=2^r$ and $u\ge m^2b$, the chain rule gives

~~~math
       rd-\mathsf H_2([A]_m\mid Z,\mathcal M)
                 \le C d\exp(-cu/(m^2b)).                              \tag{2}
~~~

Indeed the exponents grow by a factor of four going down through the digits. Thus the joint law of the first residue and the data $(Z,\mathcal M)$ is within $C\sqrt d\exp(-cu/(m^2b))$ in total variation of the product of the uniform law with the law of those data.

This improves the [estimate by a single observation](a-tauberian-test-after-revealing-the-low-digits-of-the-first-half.md#hiding-a-uniform-digit-in-two-readings), which costs $O(dm^2 b/u)$ bits for the full residue. The distinction is particularly useful for a single projection, for which even an $o(d)$ loss need not give any information.

## One scale of the proof

Put $\mathcal D=(Z,\mathcal M,[A]_{2^l})$. If $`U\le R^*`$ is invariant under the dual of multiplication by $T$, then $U^\perp$ is an ideal. The quotient ring $R/U^\perp$ is generated over $\mathbb F_2$ by the image of $T$, and for $e=\dim U>0$ its first $e$ powers form a basis, by polynomial division. Multiplication by $T$ is invertible since $\alpha$ is a unit. Write $\pi_U$ for the quotient map, equivalently restriction of evaluations to $U$.

Fix an integer $L\ge1$ with

~~~math
                        L4^l b/u\le c_0                                \tag{3}
~~~

for a sufficiently small absolute $c_0$. At each such $U$ we construct a deterministic invariant $U'\le U$ of dimension at most $e/4$ and an observation $\mathcal J$ refining $\mathcal D$ and $X_{l,U'}$.
For every $W\le U$, the observation satisfies

~~~math
 \begin{aligned}
      h&=\dim W-\dim(W\cap U'),
      \\ h-\mathsf H_2(X_{l,W}\mid\mathcal J)&\le Ch\exp(-cL).
 \end{aligned} \tag{4}
~~~

The observation is allowed to depend on $U$. It only uses the original random experiment and independent extra randomness.

### The chunks and the information cost

Use $K=L2^l$ colors split into $L$ rows, with $2^l$ colors each. Take the chunks

~~~math
              [2ei,2ei+e),\qquad
                   2\le |i|\le\lfloor n/(2e)\rfloor-1.
~~~

First assign each whole chunk an independent uniform color. Use **only retained sites** inside each chunk. For each row $j$ draw an independent auxiliary vector $V_j$ of $e$ fair bits. Write $C_j$ for its reading on $[0,e)$. At each color $a$ of that row record

~~~math
                     A_a+C_j,\qquad B_a-C_j ,
~~~

where $A_a,B_a$ use just the sites of that color on the respective sides. The same word is used in all $2^l$ copies.

For clarity, the expected information about the auxiliary word in a single one of these readings, given mask and coloring, is $O(Keb/u)$ bits. To see this, let $H_t$ in nats be the entropy of the reading on $t$ consecutive chunks at stride $2e$, with independent whole-chunk retention $1/K$ and independent site retention $u$ inside the chunks, given both masks. Its increments are decreasing since adding independent noise at the opposite end only reduces the information about the new chunk. Translation is invertible. For $t=\lfloor n/(2e)\rfloor-2$ we have $H_t\le 2nb$ by filling positions.

Adding the chunk at zero with both thinnings costs at most $H_{t+2}-H_t\le 2H_t/t$, by filling the intervening chunk too. It costs at least $u/K$ times the gain from adding the full word. Indeed in any fixed order each retained bit contributes at least its information gain with all preceding bits present, since those additional independent bits act as noise. Negative signs use complements and a translation. This proves the claimed estimate, including at $e=1$.

Given the auxiliary word and the masks the readings of a row use independent exterior noises. Thus, by conditional subadditivity, the information about that word costs at most the sum over colors and sides. Fix a coloring attaining the resulting average bound. Writing $J_j$ for the mask inside the chunks of row $j$ and its recorded readings, we have

~~~math
           \frac1L\sum_{j=1}^L
                   \left(e-\mathsf H_2(V_j\mid J_j)\right)
                         \le C_1 L4^l e b/u .                           \tag{5}
~~~

The colored chunks are now deterministic. All the row experiments are independent.

### Removing an invariant subspace and mixing the rest

Identify each row with an element of $R/U^\perp$ in its first $e$ powers. Apply the [averaging lemma (4)](a-common-exceptional-quotient-for-binary-changes.md#averaging-all-conditional-deficits) to a uniformly selected row, with its index and its $J_j$ known. Use as $\theta$ half the absolute threshold of the [exponential convolution bound (10)](almost-linear-contraction-of-binary-projection-deficits.md#exponential-decay-in-the-number-of-rows). The dual is $U$. The lemma applies to this cyclic quotient with its degree-$`e`$ monic recurrence. It supplies an invariant $U'\le U$ with

~~~math
                 \dim U'\le 2C_1 L4^l e b/(u\theta)\le e/4
~~~

by (3), choosing $c_0$ small enough.

Shift each row, including its exterior chunks, masks and bits, by an independent uniform integer

~~~math
                    \lfloor e/2\rfloor\le t_j\lt e.
~~~

Fill the rest of the two intervals with fresh independent masks and fair bits. Even after these translations the chunks are disjoint on their original sides. Conditional on the shifts the ordinary words and masks have exactly the stipulated product distribution. Each reading is multiplied by the known unit $\alpha^{t_j}$, so its information is unchanged.

Reveal the shifts, the records, the full mask, all bits outside the used retained sites, and each $T^{t_j}V_j$ evaluated on $U'$. These data define $\mathcal J$. After conditioning on this last evaluation, translate the row's posterior law by a representative into the kernel of evaluation on $U'$ inside $R/U^\perp$. The translated random laws are independent. On the dual $U/U'$ their mean projection deficit is bounded by $2\theta$ times the projection rank. This is the [conditional form (7) of the averaging lemma](a-common-exceptional-quotient-for-binary-changes.md#the-independent-row-laws). Restricting shifts to the upper half costs at most a factor of two since each contribution is a nonnegative conditional deficit. The zero rank case is automatic.

In the shifted experiment the records and the unused bits give the two values

~~~math
               A+2^l\sum_j\alpha^{t_j}C_j,\qquad
               B-2^l\sum_j\alpha^{t_j}C_j.                             \tag{6}
~~~

In particular $\mathcal J$ determines $\mathcal D$. The digit at level $l$ of the first value differs from $X_l$ by exactly the sum of the shifted binary rows in $R$. There is no carry from lower digits of the summands $2^l\alpha^{t_j}C_j$. Hence $X_{l,U'}$ is known.

On $W$ the unknown part has precisely the projected convolution law, up to translation. The projection on the kernel has rank $h$ since the image of $W$ in $U/U'$ has that dimension. The exponential convolution estimate on this projection gives (4).

## Telescoping on the same original distribution

Start at $`U_0=R^*`$, and take $U_{i+1}=U_i'$ until the zero subspace is reached. To test an arbitrary $W$, put $W_i=W\cap U_i$. At step $i$ the observation in (4) determines $(\mathcal D,X_{l,W_{i+1}})$. Thus

~~~math
 \begin{aligned}
 &\mathsf H_2(X_{l,W_i}\mid\mathcal D)
         -\mathsf H_2(X_{l,W_{i+1}}\mid\mathcal D)
 \\ &\qquad\ge (1-Ce^{-cL})(\dim W_i-\dim W_{i+1}).
 \end{aligned}
~~~

The left sides all use exactly the same joint law. One need not find compatible colorings for different dimensions. Summing proves (1) by taking $L=\lfloor c_0 u/(4^l b)\rfloor$ when this is at least one. Otherwise the trivial bound by $\dim W$ suffices after increasing $C$.

## A test using only the original counts

At the [dyadic minimizing pair](an-abel-test-counting-runs-of-missing-short-fibers.md#the-coefficient) take $n=2^j$, and use the factor $P$ of a binary difference giving the lifted partition. In the small-rate case $d\ln 2\le 2nb$ implies $n\ge16d$ eventually as $b\to0$. The two halves in the prime cycle can be multiplied by $x^{-n}$ to place the cut at zero. Equality of totals and the two half partitions is exactly equality at the lifted unit. Compute the digits by integer polynomial division, using the unit constant coefficient for negative powers.

For $`0\ne f\in R^*`$ take $u=1$ and let $D_l(f)$ be the sum over all classes of $(Z,[A]_{2^l})$ of the absolute difference between the two counts with $f(X_l)=0$ and $1$, divided by $2^{2n}$. Equivalently this is twice the optimal prediction advantage. Thus for every level with $4^l b$ small,

~~~math
            \max_{0\ne f\in R^*}D_l(f)
                         \le C\exp(-c/(4^l b)).                        \tag{7}
~~~

The same upper bound holds for any additive character of $`[A]_{2^{l+1}}`$ of exact order $2^{l+1}$, taking the mean absolute conditional expectation given $Z$ and $`[A]_{2^l}`$. Indeed the lower digits specify its phase up to the sign given by one nonzero binary functional. In particular a lower bound $\delta>0$ on just one such bias at a bounded level along an unbounded sequence of minimizing widths would prove uniform exponential growth, by the [criterion for these minima](an-abel-test-counting-runs-of-missing-short-fibers.md#what-one-success-controls).

There is a sharper implication at the boundary of the Abel test. If growth fails but the [normalized Abel limsup](an-abel-test-counting-runs-of-missing-short-fibers.md#the-gap-in-possible-abel-growth) is finite for some $K$, then eventually $b\asymp(\ln j/j)^3$. In this case the necessary upper bound is

~~~math
               \max_{f\ne0}D_0(f)
                         \le C\exp(-c j^3/(\ln j)^3).
~~~

For the full residue in (2), fix any $B_0>0$. With $u=1$ take $m$ the largest power of two at most $`c_* j/(\ln j)^{3/2}`$, for a sufficiently small fixed $`c_*>0`$ depending on $B_0$ and the rate bound. Then the total variation error is at most $\exp(-B_0j)$ since $\ln d=O(j)$.

## A bound on two character sequences at the cut

Let $v_i$ be the integral coordinate column of $\alpha^i$. For every $w\in\mathbb Z^d$ with an odd entry, $m=2^{l+1}$ and $t\in\mathbb R^d$, put

~~~math
 E(t,w)=\sum_{-n\le i<0}\|(w/m-t)^{\mathsf T}v_i\|_{\mathbb R/\mathbb Z}^2
              +\sum_{0\le i\lt n}\|t^{\mathsf T}v_i\|_{\mathbb R/\mathbb Z}^2 .
~~~

The norms denote distances to the nearest integer. Uniformly in all these choices,

~~~math
          \boxed{\displaystyle E(t,w)\ge c/(m^2 b)-C.}                \tag{8}
~~~

Indeed take $u=1/2$ and write $\mathrm e(y)=\exp(2\pi\mathrm i y)$. Given $(Z,\mathcal M,[A]_{2^l})$, the phase

~~~math
                     \mathrm e(w^{\mathsf T}A/m-t^{\mathsf T}Z)
~~~

is known up to a single parity of $X_l$. By (1) and Pinsker, its conditional expectation has mean absolute value at most $C\exp(-c/(m^2b))$. Dropping the total and lower digits from the observation can only decrease this mean absolute value. Given just $\mathcal M$, the exposed bits contribute a unit phase and the retained bits contribute a product of cosines in absolute value. Averaging over the independent mask gives exactly

~~~math
         \prod_{-n\le i\lt n}\frac{1+|\cos\pi y_i|}{2}
                        \ge \exp(-C E(t,w)),
~~~

where $y_i$ are the arguments of the norms in $E$. The inequality follows by bounding the negative logarithm of each factor by $`C\|y_i\|_{\mathbb R/\mathbb Z}^2`$. Comparing the two bounds proves (8).

For $m=2$ drop the reductions modulo one inside the squares, then minimize over $t$. The [parallel sum of the two Gram matrices](the-covariance-bound-after-revealing-an-integer-coset.md#a-finite-upper-bound-on-the-coset) gives, for small $b$,

~~~math
        \min_{0\ne w\in\mathbb Z^d}w^{\mathsf T}(M_-^{-1}+M_+^{-1})^{-1}w
               \gg 1/b,\qquad M_\pm=\sum_{i\text{ on side }\pm}v_iv_i^{\mathsf T}.
~~~

Indeed the minimum over $t$ for a prescribed $w$ is one quarter of this quadratic form, by completing the square. Remove common factors of two for the unrestricted minimum.

Here is a version of (8) requiring no search over characters. Write $P(S)y_i=\sum_{a=0}^d P_a y_{i+a}$. Suppose a real word $y$ on $[-n,n)$ has **integer** values of $P(S)y_i$ on every supported window. Suppose at least one is odd, and every odd one is at an index in $[-d,0)$. Then

~~~math
                        \sum_i y_i^2\gg 1/b
~~~

for small $b$. Indeed $y/2$ modulo one satisfies the recurrence separately on each half. On each half it therefore has the form $t_\pm^{\mathsf T}v_i$ modulo one, by the integral basis of any $d$ consecutive powers and propagation in either direction. Doubling gives a single global solution, so $2(t_+-t_-)$ is integral. Some entry is odd, since otherwise the two parameters agree modulo one and all the carries are even. Take $w=2(t_+-t_-)$ and $t=t_+$ in (8), giving $E(t,w)\le \sum_i y_i^2/4$.

Finding a bounded energy word of this kind along an unbounded sequence of minimizing widths would thus suffice for uniform growth. Neither its existence nor a positive lower bound on the prediction bias has been proved.
