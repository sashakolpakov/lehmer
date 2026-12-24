# A single frequency and a small integer minor

## A test with at most one witness per row

Take an odd prime $p$, $`n=\lceil\log_2p\rceil`$ and $x$ of order at least $n$ modulo $p$. Write

~~~math
       A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad D=A-A,\qquad S=\ln|A|.
~~~

Use the centered representative $`[u]_p`$ in $(-p/2,p/2)$. For an integer base $`4\le B<p`$, call a size $m$ attainable at $`a\in\mathbb F_p^\times`$ if there are $`z_1,\ldots,z_m\in D`$ such that

~~~math
        W_{ij}=[a B^i z_j]_p,\qquad 0\le i\lt m,\quad 1\le j\le m,
        \qquad
        \boxed{\det W\ne0,\qquad
                       \sum_i|W_{ij}|\le 2p/B\quad\text{for each }j.} \tag{1}
~~~

This is a determinant over the integers. Modulo $p$ the matrix has rank at most one. Let $`M_B(a)`$ be the maximum attainable size, allowing zero, and let $`M_B`$ be the maximum over $a$. Attainability passes to smaller sizes by keeping the initial rows and selecting independent columns. The columns are signed ordinary sums. Only the one initial frequency is free.

**Criterion.** Uniform exponential growth is equivalent to

~~~math
               M_n\gg n/\ln n
~~~

for all sufficiently large eligible inputs, using $B=n$. For sufficiency one can even restrict to **one** exact minimizer at each sufficiently late retained length. On [retained near-minimizers](counting-lists-by-the-loss-in-two-intersections.md#a-bound-at-every-intersection-size) of vanishing rate,

~~~math
           \boxed{M_n\ln n=(1+o(1))S.}                               \tag{2}
~~~

The same asymptotic holds at a uniformly random initial frequency with probability tending to one. In fact above the threshold even a single nonzero column of the required length is unlikely. We give explicit finite bounds below.

One more restrictive certificate also suffices and is necessary for uniform growth. For the same $a$ require just one signed sum $`z_j`$ for each $j$ such that

~~~math
       \left\|\frac{a z_j}{p}-B^{-j}\right\|_{\mathbb R/\mathbb Z}
                        \le\frac1{16 B^m},\qquad 1\le j\le m.        \tag{3}
~~~

Thus with $B=n$ one only needs to hit $m\asymp n/\ln n$ prescribed intervals at a common dilation. The intervals have exponentially small length. Finding such a dilation at that scale without a growth hypothesis remains open.

## The lower bound for any subset of the prime cycle

For any nonempty $`A\subseteq\mathbb F_p`$ and $D=A-A$, a uniform $a\ne0$ satisfies (3) with probability at least

~~~math
                        1-32 B^m/|A| .                              \tag{4}
~~~

In fact the same bound ensures that $aD/p$ on the circle hits the interval of the indicated radius about **every** center. This is the one-dimensional case of the smoothing method for [simultaneous distance prescriptions](distance-profiles-on-the-prime-cycle-without-a-logarithmic-loss.md#simultaneous-density-of-prescribed-distances), with no loss for the number of centers.

Let $\mu$ be the law of the difference of two independent uniform points in $A$. The transform $\widehat\mu$ is nonnegative and its mean over the prime cycle equals $`1/|A|`$ by inversion. Let $`f(t)=(1-\|t\|/\delta)_+`$ on the circle for $\delta=1/(16 B^m)$. Its Fourier coefficients are nonnegative by interval convolution, and have sum one. For every center $c$, the average of $f(az/p-c)$ over $z$ with law $\mu$ is at least

~~~math
    \frac1p\sum_{l=0}^{p-1}f(l/p-c)
                   -\sum_{j:\ p\nmid j}\widehat f(j)\widehat\mu(ja).
~~~

The grid mean accounts for all multiples of $p$. The expected subtracted sum is at most $`(p/|A|-1)/(p-1)\le1/|A|`$. If $`32 B^m\ge |A|`$ the claim is trivial. Otherwise a grid error bound of $1/p$ follows by averaging the counts in the centered intervals at the different levels of $f$, each differing from its length times $p$ by at most one. Thus the grid mean is greater than $\delta/2$. Apply Markov to the common error at threshold $\delta/2$. This proves (4).

To see that (3) implies (1), divide $W$ by $p$. Its ideal column $j$ has entries $B^{i-j}$ for $`i<j`$ and zero thereafter. Its column sum is at most $1/(B-1)$, and the sum of absolute perturbations is less than $1/(16(B-1))$. There is no crossing of a centered representative boundary. In the row $i=j-1$ the ideal entry is $1/B$ and the other entries in the column sum to at most $1/(B(B-1))$. Strict column diagonal dominance survives, and the sum of absolute entries remains below $2/B$. This proves the implication.

## What a single successful frequency forces

For any $A$ and any attainable size $m\ge1$ we have

~~~math
       m\ln(B/2)\le\ln p,\qquad
       m\ln(B/16)\le\ln |m B D| .                                   \tag{5}
~~~

Here $m B D$ denotes a sum of $mB$ copies of $D$. To see the first bound, subtract integral multiples of row zero from the other rows so those rows are divisible by $p$. Thus $`|\det W|\ge p^{m-1}`$. Hadamard and the column condition give the upper bound $(2p/B)^m$.

For the second bound assign a digit $0,\ldots,B-1$ independently to each $`z_j`$. In any one fiber of the resulting sum choose a fixed digit vector. Subtracting it from the other digit vectors gives vectors $v$ with $Wv/p\in\mathbb Z^m$ of one-norm at most $2m$. These images are distinct by (1). Their number is at most $2^m\binom{3m}{m}\le 16^m$, by signs and compositions. Hence the sumset has size at least $(B/16)^m$, as claimed.

Return to the ordinary powers. At retained inputs with $s=S/n\to0$, let $d$ be the lifted degree and $R$ the error in the [alphabet formula (2)](one-saturation-threshold-for-every-ideal-and-every-alphabet.md#counting-every-residue-including-the-largest-fiber). We have $d\ln n=o(S)$ and $R=o(S)$. By complementation $lD$ is a translate of $2l A$ for repeated addition. Thus the second inequality gives

~~~math
       m\ln(B/16)\le S+d\ln(2mB)+O(R).                              \tag{6}
~~~

The first inequality in (5) gives $m\le n$. Taking $B=n$ proves the upper bound of (2). For the lower bound use (4) with $m=\lfloor(S-\ln n)/\ln n\rfloor$, since $S\gg n(\ln\ln n/\ln n)^3$ by the [retained estimates](independent-binary-readings-at-many-powers-of-one-multiplier.md#the-cost-of-the-powered-factors).

If $S\gg n$ at all eligible inputs the same application of (4) gives (3) and hence (1) at the required size. Conversely failure of uniform growth gives [arbitrarily late retained indices with vanishing minimum rate](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum). At all winners there (6) rules out the required rank. This proves both criteria.

## The cost of even one column above the threshold

At every input and every $m\ge1$, the probability for uniform $a$ that there is a nonzero $z\in D$ with
$`\sum_{i<m}|[a B^i z]_p|\le 2p/B`$ is at most

~~~math
                 C m^2 |D| (B^{-m}+p^{-1}).                        \tag{7}
~~~

Indeed for a fixed nonzero $z$ put $`t_i=[a B^i z]_p/p`$. The integers $`c_i=B t_i-t_{i+1}`$ for $`0\le i<m-1`$ have total absolute value at most $`2(1+1/B)<3`$. There are $O(m^2)$ possibilities. For each, $`|t_{m-1}|\le2/B`$ and the recurrence puts $`t_0`$ in a single interval of length $4B^{-m}$. Its probability is $O(B^{-m}+1/p)$. Sum over $z$.

At retained near-minimizers $`\ln|D|=S+O(R)`$, so for $B=n$ and $m\ln n\ge(1+\epsilon)S$ with fixed $\epsilon>0$, (7) tends to zero for $m\le n$. Below $(1-\epsilon)S$ the full determinant condition holds with probability tending to one by (4). This separates the two regimes without choosing the initial frequency after testing the columns.

## Using binary sums themselves

One can require every $`z_j`$ to lie in $A$ instead of $D$ in both criteria, without changing (2). In fact, below the threshold the same initial frequency works simultaneously for **every translate** of $A$.

To see this, suppose a probability law $\mu$ supported on $A$ has

~~~math
                     p^{-1}\sum_r|\widehat\mu(r)|\le e^{-E}.
~~~

The proof of (4) now gives failure probability at most $64 B^m e^{-E}$, since the expected absolute nonconstant error is at most $2e^{-E}$. This is a bound for some center being missed. Translating $A$ translates the centers tested and does not change that event. For an arbitrary nonempty $A$, the uniform law has $E\ge S/2$ with $`S=\ln|A|`$, by Cauchy–Schwarz and Parseval. This already proves necessity in the uniform growth criteria.

At the retained inputs, [the Fourier bound for independent bits](distance-profiles-on-the-prime-cycle-without-a-logarithmic-loss.md#density-for-independent-input-bits) gives $E\ge(1-o(1))S$. Thus the binary restriction still gives the lower half of (2), with a uniform initial frequency succeeding with probability tending to one if the relative loss tends to zero slowly enough. For the upper half with a common translate of $A$, repeat the proof of (5). Group the digit vectors by their total digit count, in at most $mB+1$ classes. Within one class subtract the common translation and pad the sums by zeros in $A$. The resulting additional log cost $\ln(mB+1)$ is $o(S)$ for $B=n$ and $m\le n$. For $A$ itself the upper half follows immediately from $0\in A$ and $A\subseteq D$.

Consequently for $B=n$ at retained near-minimizers, even if a translation is chosen **after** seeing the initial frequency, every translate has maximum attainable size $(1+o(1))S/\ln n$ with probability tending to one over that frequency.

## Counting occupied scales at a fixed multiplier

For signed sums we can remove the choice of multiplier entirely, and allow arbitrary gaps between the occupied scales. For a nonempty $`A\subseteq\mathbb F_p`$ and any $a\ne0$ write

~~~math
      K=K_A(a)=\#\left\{\left\lfloor\log_2 |[a z]_p|\right\rfloor:
                         z\in (A-A)\setminus\{0\}\right\}.
~~~

For $`|A|\ge2`$ and $D=A-A$ we have the finite bounds

~~~math
    \boxed{\quad |A|/2\le 2^K\le K\,\big|\tfrac{K(K+1)}2 D\big|.\quad}    \tag{8}
~~~

Here the multiple denotes repeated addition. The upper bound loses only a factor of $K$ while using at most $K(K+1)/2$ copies of $D$.

For the lower bound split the representatives of $aA$ in $[0,p)$ into two halves. Each half has diameter less than $p/2$, so ordinary distances inside it are centered distances. A nonempty finite subset of the line with $k$ occupied dyadic distance bins has size at most $2^k$. Indeed for a nonsingleton bisect its diameter interval. Each child has diameter at most half the parent diameter, so loses at least the largest occupied bin. Induct from singletons and add the two half-circle bounds.

For the upper bound choose one positive representative $`y_i`$ of $aD$ from each occupied interval $`[t_i,2t_i)`$ in increasing order, $1\le i\le K$. Symmetry allows either sign. Put $`U_0=0`$ and recursively set

~~~math
     c_i=\lfloor U_{i-1}/y_i\rfloor+1,\qquad
     w_i=c_i y_i,\qquad U_i=U_{i-1}+w_i .
~~~

Then $`w_i>U_{i-1}`$ and $`U_i\le 2U_{i-1}+y_i<2i t_i`$ by induction using $`2t_{i-1}\le t_i`$. In particular $`U_{i-1}\le(i-1)t_i`$ and $`c_i\le i`$. The $2^K$ subset sums of the $`w_i`$ are distinct integers in $[0,Kp)$, since $`t_K<p/2`$. Reducing modulo $p$ identifies at most $K$ of them at a time. They lie in the dilation by $a$ of the sumset on the right of (8), since $0\in D$. This proves (8).

For the binary powers at retained near-minimizers of vanishing rate this gives

~~~math
                  K_A(a)\ln2=S+O(1+R+d\ln n)=(1+o(1))S              \tag{9}
~~~

**simultaneously for every nonzero $a$**. Indeed $K\le n$ and $\tfrac{K(K+1)}2D$ is a translate of $K(K+1)A$, so the same alphabet formula as in (6) applies.

Hence uniform exponential growth is equivalent to $`K_A(1)\gg n`$ at all sufficiently large eligible inputs. It even suffices to find one multiplier with this many occupied scales at one exact minimizer per sufficiently late retained length. The lower bound in (8) proves necessity, and a sequence of retained minima of vanishing rate would violate the proposed lower bound by (9). No spacing, disjointness of the signed words or location of the occupied bins is required. The unresolved step is a linear lower bound for the number of occupied bins independent of $S$.
