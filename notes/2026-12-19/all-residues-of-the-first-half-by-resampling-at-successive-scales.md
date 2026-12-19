# All residues of the first half by resampling at successive scales

The [parity estimate](every-parity-of-the-first-half-given-the-total-and-all-lower-digits.md) bounds the mean entropy deficit given the total. Here a sequence of resamplings makes the residue nearly uniform even given the **initial words**. Each resampling changes a polynomial supported in a prescribed range of exponents. Geometric separation of these supports keeps the final height bounded without a factor for the number of scales.

## A table covering the whole quotient

Let $\alpha$ be an algebraic unit of degree $d$ with minimal polynomial $P$, let $n\ge16d$, and let $U$ be the uniform law of binary words $\omega$ on $[-n,n)$. Write $A(\omega),B(\omega)$ for the readings on the left and right halves respectively, with the cut at zero, and set

~~~math
         b=\frac{\mathsf H(A+B)}{2n},\qquad
         m=2^r,\qquad G=(\mathbb Z/m\mathbb Z)[T]/(P).
~~~

Take $r,L\ge1$ integral with $Lm^2 b\le c_0$ for a sufficiently small absolute constant.

**Theorem.** There exists a subprobability measure $\pi\le U$ of mass $\tau\ge1-Crd\exp(-cL)$. When $\tau>0$ we can draw a table of words $\omega_g$ and integer polynomials $Z_g$ indexed by **all** $g\in G$, such that

~~~math
 \begin{gathered}
       [Z_g]=g\text{ in }G,\qquad
       \deg Z_g\le 2d-2,\qquad
       \|Z_g\|_\infty\le 2L(m-1),
       \\ A(\omega_g)+Z_g(\alpha),\qquad B(\omega_g)-Z_g(\alpha)
               \quad\text{are constant on the table}.
 \end{gathered}                                                         \tag{1}
~~~

Here the norm is the maximum absolute coefficient, with the degree restriction allowing zero. A uniform independent mark $g$ gives $\omega_g$ law $\pi/\tau$.

In particular under $\pi/\tau$, conditional on the total, the first reading modulo $m$ is **exactly uniform on $G$**. For each $y\in G$, the move from $g$ to $g-y$ gives a coupling of $\pi/\tau$ with itself in which the first reading increases by a polynomial of residue $y$ and the second decreases by the same value. That polynomial has degree at most $2d-2$ and height at most $4L(m-1)$. The [matching argument](simultaneous-matchings-for-all-prescribed-middle-residues.md#a-common-law-for-every-change) therefore supplies deterministic maps for every $y$ with at most two preimages each, defined on one common set of starts of probability at least $1-2(1-\tau)$.

The difference from the [interval theorem](simultaneous-matchings-for-all-prescribed-middle-residues.md) matters here. Our two halves are adjacent and we specify the entire quotient after division by $P$. The interval theorem keeps two empty gaps and specifies literal coefficients on an interior interval.

## Resampling on the retained bits

First give every site an independent fair label, keeping only sites with label one for changes. Call the label vector $M$. Given the initial word and $M$, we construct a random terminal word by resampling retained bits. The terminal word is again uniform conditional on $M$ when the initial word is uniform independent of $M$.

Use the [single-scale observation](every-parity-of-the-first-half-given-the-total-and-all-lower-digits.md#one-scale-of-the-proof) with $u=1/2$. In that notation, for each $0\le l<r$ we have a descending list of invariant subspaces

~~~math
        U_0=R^*\supset U_1\supset\cdots\supset U_k=0,
              \qquad \dim U_{i+1}\le \tfrac14\dim U_i,
~~~

possibly different at each $l$. Here $R=\mathbb F_2[T]/(\bar P)$. Condition (3) there is satisfied by choosing $c_0$ small enough. Take digits in order $l=0,\ldots,r-1$. Within each digit process the inclusions **from smallest to largest**, from $i=k-1$ down to $0$.

At inclusion $U_i\supset U_{i+1}$ form the richer observation $\mathcal J$ of that proof on the **current** word and $M$, using fresh shifts and auxiliary bits. Draw a new word and auxiliary bits independently from the conditional law given $\mathcal J$ in the uniform experiment. In particular the new draw is independent of the entire history given $\mathcal J$. Sampling the labels and bits first, then choosing the shifts, gives exactly the single-scale law since the product law of labels and bits there is independent of the shifts.

By conditional sampling, at every stage the joint law of $M$ and the current word is unchanged. The observation includes the labels, all unretained bits and all unused bits. The new word leaves these bits, the total, the lower digits and the evaluations on $U_{i+1}$ of digit $l$ unchanged. These assertions concern every realization. Stationarity concerns the marginal distribution at each stage.

Let $h=\dim U_i-\dim U_{i+1}$. Extend a basis of $U_{i+1}$ to one of $U_i$, consistently through this digit. Given the initial word, $M$, and all previously settled bits of the reading, the new $h$ evaluations have conditional entropy at least

~~~math
                        h-Ch\exp(-cL)
~~~

in bits. Indeed also give the observer $\mathcal J$. The new values then have exactly the posterior used in [estimate (4)](every-parity-of-the-first-half-given-the-total-and-all-lower-digits.md#one-scale-of-the-proof) with $W=U_i$, since the $U_{i+1}$ evaluations are known and the extra history does not affect the fresh draw. The mean over $\mathcal J$ is the original mean by stationarity. Dropping $\mathcal J$ can only increase entropy. The settled evaluations are left unchanged by all later steps. Thus for the terminal word $\omega'$ and the initial word $\omega$ the chain rule gives

~~~math
      rd-\mathsf H_2([A(\omega')]_m\mid M,\omega)
                         \le Crd\exp(-cL).                             \tag{2}
~~~

### The polynomial traveled along a path

At the step with $e=\dim U_i$, let $V_a,V_a'$ be the old and new auxiliary words regarded as polynomials, with common shifts $t_a$. By the two recorded readings the old first sum minus the new first sum equals the evaluation at $\alpha$ of

~~~math
                   2^l\sum_{a=1}^L T^{t_a}(V_a'-V_a).
~~~

The opposite change holds on the other half. The support lies in $[\lfloor e/2\rfloor,2e-1)$ and the height is at most $2^l L$. At the same digit the next smaller dimension is at most $e/4$, so these intervals are disjoint. The total path polynomial $D$ has degree at most $2d-2$ and height at most $L(m-1)$.

We can also keep the Euclidean norm of the coefficients small. Except on paths of probability $O(rd\exp(-cL))$,

~~~math
                    \|D\|_2\le C m\sqrt{L(d+L\ln(2d))}.                 \tag{3}
~~~

Indeed at one step in the stationary experiment, given the shifts, the old array alone and the new array alone each consist of independent fair bits, by resampling. In either array the shifted sum of the centered words has independent coefficients $S_j$, each with $\Pr(|S_j|>x)\le 2\exp(-2x^2/L)$ by the fair sign exponential moment. Thus $\mathbb E\exp(S_j^2/L)\le3$ by integration, and independence gives $\sum_j S_j^2\le C L(e+L)$ except with probability $\exp(-L)$, by Markov. Take a union bound over the two arrays and all steps. Subtracting cancels the centering. Sum squares on the disjoint supports within a digit, using $\sum_i\dim U_i\ll d$ and at most $O(\ln(2d))$ steps, then sum the resulting norms over the digits with weights $2^l$. This proves (3).

## Two complementary labels

Given $J=(M,\omega)$, run two independent chains from the same start, one using label one and the other label zero. Merge their final words by taking the bits of each from its own label. The merged word is uniform conditional on $M$ after averaging over the initial word. Indeed, for each fixed label pattern each chain preserves the uniform distribution and fixes the other label's bits. Thus it also preserves the uniform distribution on its own bits conditional on any fixed configuration of the other bits. In the construction its law on these bits depends only on the input bits of that label and the mask. The unused bits on the other label are merely recorded separately and copied.

Let $D_1,D_2$ be the two path polynomials. Given $J$, take for each the conditional subprobability law of its residue in $G$ after dropping paths violating (3). Call these laws $\mu_1,\mu_2$ and set

~~~math
             \delta_i=1-\sum_{g\in G}\min(\mu_i(g),1/|G|).
~~~

By (2), Pinsker and (3), $\mathbb E(\delta_1+\delta_2)\ll rd\exp(-c'L)$. Indeed the initial reading is known given $J$, translating and negating preserve the deficit, and dropping the paths costs at most their removed mass. For $\lambda(J)=(1-\delta_1-\delta_2)_+$ we get

~~~math
                  (\mu_1*\mu_2)(g)\ge\lambda(J)/|G|
                                    \quad(g\in G).
~~~

To see this cap each mass at $1/|G|$ and expand as uniform minus the missing masses. The cross term is nonnegative.

Weight $J$ by $\lambda(J)$, then normalize by $\tau=\mathbb E\lambda(J)$ if positive. For each $g$ draw a pair of paths given $J$, both satisfying (3) and with $[D_1+D_2]=g$. Use the merged word as $\omega_g$ and $D_1+D_2$ as $Z_g$. The two constants in (1) are the initial readings. With a uniform mark the mass given to any $J,g$ before normalization is bounded by the original mass of that event with both paths kept. Thus the marked merged word before normalization has a law $\pi$ dominated by $U$. This proves the theorem, and (3) with a doubled constant holds for **every** entry. No union bound over $m^d$ requests occurs.

## Size at the dyadic minima

For $n=2^j$ at the [selected multipliers](every-parity-of-the-first-half-given-the-total-and-all-lower-digits.md#a-test-using-only-the-original-counts), assume $b=O((\ln j/j)^3)$. For any fixed $B_0>0$ take $L=\lceil A_0 j\rceil$ with $A_0$ large, and $m$ the largest power of two at most $`c_* j/(\ln j)^{3/2}`$ with $`c_*`$ sufficiently small. Then $\tau\ge1-\exp(-B_0j)$ and every residue in all $d$ coordinates is covered. The word identities reduce to the same prime cycle, with the cut shifted to zero.

The result still allows the integer representatives to depend on the starting words. Nor does reduction by $P$ preserve their coefficient bounds. For larger rates the general theorem applies when $Lm^2b$ is small, but the bound on $\tau$ can then be vacuous. Uniform exponential growth remains open.
