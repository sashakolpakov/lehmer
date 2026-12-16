# The cusp coefficient counting ordinary binary hits of one half

Let $p>3$ be a prime, $h=2^{-1}$ in $\mathbb F_p$, and $a=(a_1,\ldots,a_N)\ne0$ a list of $N\ge5$ residues. Write $R(a)$ for the number of binary words $\epsilon\in\{0,1\}^N$ with $\sum_i\epsilon_i a_i=h$. There is a holomorphic cusp form $G_a$ of weight $N/2$ and an explicitly computable integer $B_a$ such that

~~~math
             R(a)=[q^N]G_a+B_a,\qquad |B_a-2^N/p|<8.                  \tag{1}
~~~

The comparison underlying (1) also gives $B_a\ge8\lfloor2^{N-3}/p\rfloor$. If $N\ge\lceil\log_2p\rceil+3$, this gives a positive reference count for the prescribed half. When $p>64N^2$ and $\sum_i a_i\ne h$, there is another list with the same coordinate sum, the same sum of squares, and the same theta-series constant at **every cusp**, whose count of the prescribed half is zero. Thus the full set of cusp constants permits both outcomes for that shell. The previous collision theta series counts pairs with equal endpoints. Formula (1) concerns individual words hitting one specified endpoint. [Theta series for binary collisions](../2026-12-15/the-first-coefficient-of-a-modular-form-for-cyclic-subset-collisions.md)

## An odd-vector theta series

Put $S=\sum_i a_i$, $A=\sum_i a_i^2$ and $c=1-S$ in $\mathbb F_p$. With $q=e^{2\pi iz}$ define

~~~math
 F_{a,c}(z)=
   \sum_{\substack{v\in(2\mathbb Z+1)^N\\a\cdot v=c\bmod p}}
           q^{\|v\|^2}.
~~~

The minimum possible squared length is $N$. On this shell $v_i=2\epsilon_i-1$, so $[q^N]F_{a,c}=R(a)$, including when the count vanishes.

We use the following fact for any nonzero $b\in\mathbb F_p^N$ with $\sum b_i^2=A$. The difference $F_{a,c}-F_{b,c}$ is a cusp form. First, both series are holomorphic modular forms on a common congruence subgroup, with the same theta multiplier in odd rank. Split their coordinate conditions into classes modulo $2p$ to obtain finite sums of products of unary theta series attached to residue classes. Equivalently these are components of the theta series for the even lattice with quadratic form $\|v\|^2$ on $(2p\mathbb Z)^N$. [Modularity of the residue-class theta components](the-exact-ordinary-binary-support-as-a-cusp-value.md)

To check vanishing at each cusp, take any reduced rational $u/k$ with $k>0$ and set $M=\operatorname{lcm}(2p,k)$. Gaussian summation separately on each class modulo $M$ gives

~~~math
 \lim_{y\downarrow0}(2y)^{N/2}F_{a,c}(u/k+iy)
  =\frac1{M^N}\sum_{\substack{v\bmod M\\v_i\text{ odd}\\a\cdot v=c\bmod p}}
               e^{2\pi i u\|v\|^2/k}.                                  \tag{2}
~~~

This limit is a nonzero factor depending on the cusp, weight and choice of scaling matrix times the constant term there. The sum in (2) is unchanged when $a$ is replaced by $b$. Indeed, Witt's extension theorem gives an orthogonal matrix modulo $p$ taking $a$ to $b$, also when $A=0$. Lift it to the $p$-part of $M$. An orthogonal matrix modulo $p^j$ with defect $I+p^jD$ in its Gram matrix is corrected modulo $p^{j+1}$ by multiplication on the right by $I-p^jD/2$, since $D$ is symmetric and $p$ is odd. At the other prime powers dividing $M$ take the identity. The Chinese remainder theorem gives a bijection of the summation classes preserving their phases, dot conditions and parities. At infinity both constant terms also vanish. This proves the cusp assertion without computing an Eisenstein series. [Witt's extension theorem](https://encyclopediaofmath.org/wiki/Witt_theorem)

## A positive reference with a count from eight divisions

For $b$ take the first $N-3$ entries to be $1,2,\ldots,2^{N-4}$ modulo $p$. Choose the last three with prescribed sum and sum of squares so that $\sum b_i=S$ and $\sum b_i^2=A$. Such a choice always exists. Translating the three entries by their prescribed average reduces the square condition to a value of the quadratic form on the sum-zero plane. The form on that plane is nondegenerate since $p>3$. Every nondegenerate binary quadratic form over $\mathbb F_p$ represents every element: after diagonalizing, the two scaled sets of squares each have cardinality $(p+1)/2$, so one intersects the required translate of the other.

Set $D=2^{N-3}$. For each of the eight binary choices on the last three sites, let $r$ be the least nonnegative representative of the residue still required to hit $h$. The first $N-3$ bits give all integers from $0$ to $D-1$ exactly once. Thus this tail choice contributes

~~~math
                       \left\lfloor\frac{D+p-1-r}{p}\right\rfloor
~~~

words. Let $B_a$ be the sum of the eight integers. Each differs from $D/p$ by less than one. Because both lists have the same $S$, the same $c$ tests the ordinary half for each. Taking $G_a=F_{a,c}-F_{b,c}$ proves (1). Any choice of the three corrective entries works in this construction.

## A zero reference with the same cusp constants

Assume $p>64N^2$ and $S\ne h$. Put $d=N-4$ and $J=d(d+1)/2$. Start a comparison list with $u,2u,\ldots,du$ for some $u\ne0$. Its subset sums lie in $u\{0,\ldots,J\}$. We may exclude both $h$ and $S-h$ from this set: both are nonzero, and at most $2J$ choices of $u$ are forbidden.

Prescribe the sum and sum of squares of the last four entries $y$ to complete the same $S,A$. The space of quadruples of the prescribed sum is a translate of the three-dimensional sum-zero space, on which the square form is nonsingular since $p>3$. Completing the square gives a ternary quadratic equation with at least $(p-2)(p-1)$ solutions. To see the bound, diagonalize and fix one variable. At most two values of it leave a zero binary target. A nondegenerate binary form represents each nonzero value $p-1$ or $p+1$ times, by counting products in the split case or norms from the quadratic extension in the nonsplit case.

The empty tail cannot hit $h$. A full tail could hit only if the complementary subset of prefix sites hit $S-h$, which has also been excluded. For each of the fourteen proper nonempty tail masks and each possible prefix sum, a hit imposes an additional affine linear equation on $y$. In the sum-zero space its normal is $\mathbf1_I-(|I|/4)\mathbf1$, of squared norm $|I|(4-|I|)/4\ne0$ modulo $p$. Consequently the restriction to the remaining affine plane has a nondegenerate quadratic part. It has at most $2p$ zeros, by diagonalization and fixing one variable. All forbidden hits therefore remove at most $28p(J+1)<(p-2)(p-1)$ solutions. A surviving quadruple completes a nonzero list with $R=0$. The preceding cusp argument applies to it at the same $c$. The case $S=h$ has a mandatory hit from the all-ones word.

## The coefficient across the hitting time at a short collision

Let $a_i=x^{i-1}$, $n=\lceil\log_2p\rceil$, $m=\lfloor\ln n\rfloor$, and write $S_j(x)$ for the distinct subset sums of $1,\ldots,x^{j-1}$ in the geometric list. Suppose $\operatorname{ord}_p(x)\ge n$ and $|S_m(x)|<2^m$. Put $g=m^{-2}\ln|S_{m^2}(x)|$. Use the density-one set of primes of the ordinary-word hitting theorem. On any sequence in this class with $g\to0$, fix $0<\epsilon<1$ and use the two ranks

~~~math
          N_-=\left\lfloor(1-\epsilon)\frac{\ln p}{g}\right\rfloor,
          \qquad
          N_+=\left\lceil(1+\epsilon)\frac{\ln p}{g}\right\rceil .
~~~

At each rank use its own list and form from (1), denoted $G_-$ and $G_+$. Then

~~~math
       \frac{p}{2^{N_-}}[q^{N_-}]G_-\longrightarrow-1,
       \qquad
       \frac{p}{2^{N_+}}[q^{N_+}]G_+\longrightarrow0.                 \tag{3}
~~~

Indeed $R(a)=0$ at $N_-$ for all sufficiently large members of the sequence. At $N_+$, fair binary words assign probability $(1+O(1/\ln p))/p$ to every residue, so $R(a)=(2^{N_+}/p)(1+O(1/\ln p))$. Additional independent sites preserve this pointwise error. Both ranks satisfy $p/2^{N_\pm}\to0$, which removes the absolute error in (1). The hitting theorem establishes (3) along such sequences, and leaves open whether any with $g\to0$ exist. [Ordinary binary hitting and fair mixing after a short collision](when-an-ordinary-binary-word-first-reaches-one-half-after-a-short-collision.md)
