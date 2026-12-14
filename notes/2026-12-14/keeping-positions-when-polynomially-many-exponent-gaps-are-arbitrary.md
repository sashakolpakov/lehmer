# Keeping positions when polynomially many exponent gaps are arbitrary

Let $\alpha$ be an algebraic number of infinite multiplicative order. A primitive signed return on $`S=\{e_1<\cdots<e_t\}\subset\mathbb Z`$ is a relation $\sum_i\epsilon_i\alpha^{e_i}=0$ with $`\epsilon_i\in\{-1,1\}`$ in which no proper nonempty subsum vanishes with the inherited signs. Every collision of binary subset sums contains such a return. Fix constants $A,C>0$. There is a constant $c_{A,C}>0$ with the following property on **every** finite set $I$ of integer positions.

Keep at least $c_{A,C}$ of the weight of any nonnegative weighting of $I$. The retained positions contain no primitive signed return satisfying the following two conditions.

1. Cut the ordered support into $k\le 1+A(t/\ln(2t))^{1/5}$ consecutive nonempty blocks. The $k-1$ gaps at the cuts can have any size.
2. Write $g_i=e_{i+1}-e_i$. The gaps internal to the blocks satisfy $\sum_{\rm internal}\ln(1+g_i)\le Ct$.

In particular, one can ignore the $k-1$ largest gaps before testing the logarithmic sum. The result also holds when each block $j$ has its own positive integer step $h_j$ dividing all its internal gaps, with the second condition replaced by

```math
      \sum_{j=1}^{k}\ln(1+h_j)
       +\sum_{\text{internal }i}\ln(1+g_i/h_{j(i)})\le Ct .             \tag{1}
```

Here $j(i)$ identifies the block of gap $i$. The step of a whole block is paid for just once. For the initial version with fixed step one, increasing $C$ by $\ln 2$ makes (1) hold. There is no hypothesis on the number of other returns through the same positions. Both rules therefore remove entire classes of supports even when their doubling grows with $t$.

## Counting the translated blocks

The number of ordered strings of $r$ positive integers $b_i$ with $\sum_i\ln(1+b_i)\le Ct$ is at most $\exp(2Ct)$ for any fixed $r$. Indeed the sum of $\prod_i(1+b_i)^{-2}$ over all strings is at most one, since $\sum_{b\ge1}(1+b)^{-2}<1$. Record the signs of the $t$ sites and the cuts between blocks in at most $2^{2t}$ ways. For (1), apply the string bound jointly to the steps and the internal gap quotients. These records fix all internal signed patterns, each translated to start at zero. The cost is at most $\exp(O_C(t))$, even when an individual normalized block has exponentially large span.

For a fixed record let $a_j$ denote its $`j`$th signed block evaluated at $\alpha$, before translation. With $k=1$ the record already fixes the support up to translation. With $k\ge2$, primitivity gives $a_j\ne0$. If the blocks start at $b_j$, the equation for their displacements is

```math
       \sum_{j=2}^{k}\frac{-a_j}{a_1}\alpha^{b_j-b_1}=1.
```

It is nondegenerate because a vanishing subsum would omit the whole first block. The unknown tuple belongs to $\langle\alpha\rangle^{k-1}$ of rank $k-1$. For $k=2$ the displacement is uniquely determined. For $k\ge3$ the number of tuples is at most $(8(k-1))^{4(k-1)^4(2k-1)}$ by the unit-equation theorem. Its logarithm is $O(k^5\ln(2k))=O_A(t)$. The nontorsion condition makes the displacements unique for each tuple. Arbitrary coefficients $-a_j/a_1$ are allowed, so this count is independent of the block spans and the degree of $\alpha$. [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27)

This gives at most $B^{t-1}$ translation classes of primitive supports at each $t\ge3$ for some $B=B(A,C)\ge1$. Each shape charges at most the total weight of $I$ over all fitting translates if a minimum-weight position is removed per occurrence, since different translates have different least positions to which their costs can be charged. Independent retention with probability $1/(3B)$ followed by these removals therefore leaves expected weight at least $1/(6B)$ of the total. The same count allows the exclusion to hold throughout the union of any two translated or reflected copies of the retained set, with a different positive constant. [Selection from two translated copies](how-many-high-doubling-returns-contain-the-same-pair-of-positions.md#excluding-relations-in-the-union-of-two-translates)

## More arbitrary gaps when the degree is known

Let $d=\deg\alpha$ and $H=\ln M(\alpha)$. Whenever a signed return exists, $\alpha$ is a nontorsion algebraic unit and $H>0$. Put $`G_\alpha(t)=\max\{2,d\ln(t)/H\}`$. Every gap in a primitive signing is at most $G_\alpha(t)$. To see this at a gap $b=e_{j+1}-e_j$, take the nonzero algebraic integer $Z=\sum_{i>j}\epsilon_i\alpha^{e_i-e_{j+1}}$. At each conjugate $z$ with $|z|\le1$ its value has modulus at most $t$. At the other conjugates, evaluate from the negative of the first $j$ terms to get modulus at most $t|z|^{-b}$. The norm bound $1\le|N(Z)|\le t^d\exp(-bH)$ gives the claim. Also $H\ge(\ln2)/(4d)$ by the house bound, so $\ln G_\alpha(t)=O(\ln(2d\ln(2t)))$ uniformly. [Primitive gap and house estimates](a-primitive-signed-return-with-nearly-half-its-sites-repeated-at-one-distance.md#bounding-the-span-of-the-witness)

Thus the same selection allows the alternative cut budget

```math
                  (k-1)\ln G_\alpha(t)\le At .                         \tag{2}
```

Once internal patterns are recorded, list the $k-1$ cut gaps directly in at most $G_\alpha(t)^{k-1}$ ways. The unit equation and the degree estimate can be used on the same input, choosing the cheaper encoding for each support. If $k\ln G_\alpha(t)\le At$, the step $h_j$ in every block can additionally be chosen **freely**, subject only to divisibility of its gaps. Every step in a nonsingleton block is at most $G_\alpha(t)$, so the steps and cuts together cost at most $2At$ in logarithmic count. Only the sum of the logarithms of the normalized internal gaps in (1) needs to be bounded. In particular for $d\le t^E$ with fixed $E$, as many as a fixed multiple of $t/\ln(2t)$ blocks with independently chosen steps are allowed. The resulting positive fraction is independent of $d$ and the ambient width.

## A common stride chosen after seeing the support

One can first subtract one residue and divide all exponents by **any** common stride $h$, and then test (1) on those integer positions, provided the span after division is at most $\exp(Ct)$. The positive fraction is still uniform in $h$. A signed return in one residue class modulo $h$ gives a monic signed equation for $\alpha^h$ with constant coefficient $\pm1$ after removing an initial power. The house of $\alpha^h$ is at most two by the geometric series, and its degree is at most $D=\lceil\exp(Ct)\rceil$. Also $\alpha$ itself is a nontorsion algebraic unit, by the same argument before division. There are at most $4D^2$ possible strides at this $t$. Apply the block count at each $\alpha^h$ and multiply the outcomes by $h$ to obtain the exponent patterns at $\alpha$. The extra count of strides is $\exp(O_C(t))$. [Degree and house bound for eligible strides](how-many-progression-steps-can-support-dense-signed-collisions.md#a-finite-bound-on-progression-steps)

The proof only uses $\deg(\alpha^h)\le\exp(Ct)$. Thus a common stride can be arbitrary with **no bound on the normalized span** as soon as $t\ge\ln\deg(\alpha)/C$. With no cuts, bounded logarithmic cost after division already gives the exponential span bound with a possibly larger $C$. For a finite input of width $a$, a separate simple variant allows independent arbitrary steps in all $k$ blocks if $k\ln a\le Ct$ and the normalized internal gaps have logarithmic sum at most $Ct$. There are at most $a^k$ assignments of steps, taking step one in singleton blocks. The gaps between these blocks are unrestricted.

## Intermediate and quadratic growth of the sumset

Let $`U_n=\{\sum_{j=0}^{n-1}\delta_j4^j:\delta_j\in\{0,1\}\}`$. It has $t=2^n$ sites and $|U_n+U_n|=3^n=t^{\log_2 3}$. In increasing order the gap $4^j-(4^j-1)/3$ occurs $2^{n-j-1}$ times, by carrying in the binary index of each element. Its logarithmic cost is $O(j+1)$, giving total cost $O(t)$ over all levels.

The set $U_n\cup(4^n+2U_n)$ has $2t$ sites and still has logarithmic cost $O(t)$, since the second set doubles each gap and the joining gap costs $O(n)$. Its cross sum contains $4^n=t^2$ distinct values, since the digits from $U_n+2U_n$ independently take all four values in base four. The selection covers any signing that is primitive on such an exponent set. Independently of these examples, arbitrary block translations in the theorem can place a growing number of blocks farther apart than any prescribed function of $t$.

On the admissible original short prime lists the common nontorsion lift preserves every signed equality on every submask. Consequently if every inclusion-minimal signable support has one of these descriptions, a fixed positive fraction of the original positions has distinct binary sums. In general, take a maximal disjoint family of inclusion-minimal supports outside the covered classes. If $D(I)$ is the maximum dissociated size, at most $D(I)/c_{A,C}$ sites remain uncovered, by applying the selection to the complement. The class of supports with large internal logarithmic cost after every admissible set of cuts still needs a positive bound. [Short-list transfer](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)
