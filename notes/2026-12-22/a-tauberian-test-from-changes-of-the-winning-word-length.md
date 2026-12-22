# A Tauberian test from changes of the winning word length

## The finite counts

For $j\ge2$ put $`n_j=2^{j^2}`$. At each $`n_j`$-bit prime $p$ and each nonzero residue $x$ of multiplicative order at least $`n_j`$, count the distinct sums

~~~math
          \left\{\sum_{i=0}^{n_j-1}\epsilon_i x^i\bmod p:
                                    \epsilon_i\in\{0,1\}\right\}.
~~~

Write $`W_j`$ for the smallest count at this length. Set

~~~math
                  t_j=\frac{\lceil\log_2 W_j\rceil}{n_j}.
~~~

For each $m\ge1$ choose the **length** $`d_m=n_j`$ minimizing

~~~math
                       2^{n_j}t_j^m .                                \tag{1}
~~~

Break ties by choosing the shorter length. It suffices to use $`n_j\le64(m+1)^2`$. Indeed $`1/n_j\le t_j\le1`$, and beyond that cutoff $`n_j-m\log_2 n_j>16`$, whereas the first trial costs at most $2^{16}$. All choices are rational comparisons. The words have ordinary binary digits and the same length as the bit length of the prime.

The lengths $`d_m`$ are nondecreasing. Form the power series

~~~math
     A(z)=\sum_{m\ge1}a_m z^m,\qquad a_m=\frac{d_{m+1}-d_m}{m}.
~~~

A change of the winning prime or multiplier **within** a length never costs anything. The coefficients only charge changes of length.

**Theorem.** Uniform exponential growth of ordinary subset sums at all sufficiently large primes and every multiplier of order at least the bit length is equivalent to each of the following.

1. $`\sum_m a_m<\infty`$.
2. $`\liminf_{r\uparrow1} A(r)<\infty`$.
3. On some nonempty open arc $I$ of the unit circle, with no requirement that it meet the positive real axis,

~~~math
                  \liminf_{r\uparrow1}\sup_{w\in I}
                                     \Im A(rw)<\infty .              \tag{2}
~~~

Even multiplying the coefficients in (2) by arbitrary **fixed** complex phases leaves that criterion unchanged. In the divergent case there are angles in every arc at which the imaginary part follows the whole positive sum $A(r)$ to within a bounded additive error, for **all** radii. The angles can be obtained by changing only $O(\sqrt k\log(2k))$ of the first $k$ binary digits of any prescribed starting angle in turns. The proof below gives the digit rule and also a finite cyclic version.

Here are quantitative forms of the real and complex assertions. With $`X_j=2^{j^2+j}`$ and $`u_j=\min_{2\le i\le j}t_i`$, there is a finite constant $C$ such that

~~~math
  \boxed{\displaystyle
    A(e^{-1/X_j})=\log_2(1/u_j)+C+O(2^{-j}).}                    \tag{3}
~~~

With a phase $`\omega_m`$ of modulus one at each index, write $`A_\omega(z)=\sum_m a_m\omega_m z^m`$. For every nonempty open arc $I$,

~~~math
  \boxed{\displaystyle
        A(r)-O_I(1)\le\sup_{w\in I}\Im A_\omega(rw)
                   \le A(r)\qquad(0\lt r<1).}                           \tag{4}
~~~

Thus a one-sided bound along any one sequence of radii on any such arc would suffice. Establishing that bound remains open.

## The cost of a change

Write $`T_m=t_j`$ when $`d_m=n_j`$. Comparing the two winners at both $m$ and $m+1$ gives

~~~math
       \frac{d_{m+1}-d_m}{m+1}
           \le \log_2\frac{T_m}{T_{m+1}}
           \le \frac{d_{m+1}-d_m}{m}.                               \tag{5}
~~~

The inequalities force $`d_{m+1}\ge d_m`$, and $`T_m`$ decreases weakly. Testing each fixed $`n_j`$ in (1) shows that $`\lim_m T_m=\inf_j t_j`$. By the [comparison with degree minima](../2026-12-21/a-tauberian-test-at-one-odd-frequency-for-the-original-binary-counts.md#comparison-with-a-monotone-sequence), if uniform growth fails, then $`t_j\to0`$. Indeed the capped counts there tend to zero along all dyadic bit lengths in that case. The forward bound on $`t_j`$ under uniform growth is immediate.

The [all-prime estimate (1)](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime) gives

~~~math
       \log_2(1/t_j)\le6\log_2 j-3\log_2\ln j+O(1).
~~~

Only the order $O(\log j)$ will be needed. The finite cutoff for (1) and the first trial now give $`d_m\ll m\ln\ln(10m)`$. In particular for $M\ge2$,

~~~math
 \begin{aligned}
     e_m&=a_m-\log_2(T_m/T_{m+1}),\qquad
                    0\le e_m\le \frac{d_{m+1}-d_m}{m(m+1)},
      \\ \sum_{m\ge M}e_m&\ll\frac{\ln\ln(10M)}{M}.
 \end{aligned} \tag{6}
~~~

For the second line sum over dyadic intervals starting at $M$, bounding the sum of the increments in each by the last length. This proves the first equivalence with a summable error. The second follows by positivity. Also

~~~math
       \sum_{m\le X}a_m
          \le 3\log_2\ln X-3\log_2\ln\ln X+O(1)
~~~

at large $X$, by (6) and the same all-prime estimate at $`d_{X+1}`$, or the finite cutoff if $`d_{X+1}`$ stays small.

## Precision between two lengths

For large $j$, $`d_{X_j+1}\le n_j`$, since the next available length is $`n_{j+1}=2^{j+1}X_j`$ and $`d_{X_j+1}\ll X_j\ln j`$. Testing the best $`t_i`$ through $j$ gives

~~~math
              0\le\log_2(T_{X_j+1}/u_j)
                                \le n_j/(X_j+1)\le 2^{-j}.
~~~

Summing (5) with (6) shows that the partial sum through $`X_j`$ equals the right side of (3), with $`C=\log_2 T_1+\sum_m e_m`$ and error $O(2^{-j})$.

In passing to the Abel sum, the loss through $`X_j`$ is at most

~~~math
        X_j^{-1}\sum_{m\le X_j}m a_m
          =\frac{d_{X_j+1}-d_1}{X_j}\le 2^{-j}.
~~~

Up to $`\lfloor j^2 X_j\rfloor+1`$ the winning length is still below $`n_{j+1}`$ since $`d_m\ll m\ln\ln(10m)`$. The total cost of all changes after $`X_j`$ through $`\lfloor j^2 X_j\rfloor`$ is at most $`n_j/X_j`$, again by summing the increments. The rest costs $`O(e^{-j^2/2}\ln\ln(10X_j))`$ after damping. Indeed on $`2^k X_j<m\le 2^{k+1}X_j`$ we have $`\sum a_m\ll\ln\ln(10\cdot2^{k+1}X_j)`$ and the damping is at most $e^{-2^k}$. This proves (3).

## Which changes matter

There is at most one switch **into** each $`n_j`$. If it occurs at $m$ then $`d_{m+1}=n_j`$, $`d_m\le n_{j-1}`$ and

~~~math
     \frac{n_j-n_{j-1}}{m+1}\le\log_2(1/t_j)\le j^2 .
~~~

We used only the elementary $`t_j\ge1/n_j`$ here. Keep the switch if $`m\le j^2 n_j`$. All discarded switches into lengths indexed by $j\ge J$ have total cost at most $`\sum_{j\ge J}j^{-2}`$. On the retained set, for all sufficiently large $j$,

~~~math
    \boxed{\displaystyle
      \frac{2^{j^2}}{2j^2}\le m\le j^2 2^{j^2},\qquad
        a_m\le 2j^2 .}                                              \tag{7}
~~~

These intervals are disjoint eventually. Frequencies in successive occupied intervals have ratios tending to infinity. In particular, up to any large $X$, only $O(\sqrt{\ln X})$ indices carry the entire sum apart from a uniformly bounded error. The error from a tail of omitted indices tends to zero.

There is a direct subset-sum property of these frequencies. Write $m(j)$ for a retained switch into $`n_j`$ when one exists. For all large $j$,

~~~math
    \sum_{i\lt j}2^i m(i)\le
        \sum_{i\lt j} i^2 2^{i^2+i}\ll j^2 2^{j^2-j}=o(m(j)),
~~~

where the left sum uses only defined indices. Thus after an absolute initial cutoff, all subset sums of the entries $2^l m(i)$, $`0\le l<i`$, are distinct, also modulo every prime larger than their total for a finite truncation. Indeed at the largest differing index the two binary coefficients differ by at least one and the earlier entries cannot compensate.

## Aligning the phases away from one

Use turns, so $e(t)=\exp(2\pi\mathrm i t)$. For each large $j$ reserve the binary digits in positions

~~~math
           j^2-L_j+1,\ldots,j^2+L_j,\qquad
                       L_j=\lceil 10\log_2 j\rceil .
~~~

The blocks are disjoint eventually. Start so late that the already fixed binary prefix of a starting angle in $I$ places its entire cylinder inside $I$. Leave all unreserved digits unchanged. Run through the reserved blocks in order. At an empty block make no change. At a retained switch $m=m(j)$ choose the digits so that **every** completion $\theta$ of the prefix through the block satisfies

~~~math
                 |\omega_m e(m\theta)-\mathrm i|\ll j^{-8}.         \tag{8}
~~~

Indeed before filling the block the cylinder has length $`2^{-j^2+L_j}`$, giving at least $j^8/2$ full turns in its image by multiplication by $m$. Choose a point mapping to the target in its middle half. Fill the block with the corresponding digits. The entire smaller cylinder has image length at most $`j^2 2^{-L_j}\le j^{-8}`$ in turns. This proves (8). For $`\omega_m=1`$ this just requires a rational point mapping to $1/4$ modulo one, and the switch in (7) is determined by finitely many integer comparisons before the block is filled.

Only $O(\sqrt k\log(2k))$ positions through digit $k$ were reserved. In particular an angle normal in base two stays normal, since the frequency of any fixed finite word changes by $o(1)$. For every resulting angle,

~~~math
    \sum_{m\ge1}a_m|\omega_m e(m\theta)-\mathrm i|<\infty .            \tag{9}
~~~

The retained tail is bounded by a constant times $\sum j^{-6}$ by (7) and (8). The discarded tail costs at most $2\sum j^{-2}$. All initial terms cost a constant depending only on the arc and the starting cutoff, which can be chosen in terms of the arc alone. Thus (4) holds. In fact $`A_\omega(re(\theta))-\mathrm i A(r)`$ has a finite limit at one and the same comparison holds for every partial sum.

The constructed angles in any arc have Hausdorff dimension one. Freeze the initial prefix and give the unreserved digits independent fair values, choosing a single allowed filling deterministically for each occupied block and fixing the unused blocks. Every cylinder of length $2^{-k}$ has probability at most $`2^{-k+O_I(\sqrt k\log(2k))}`$. An interval of that length meets at most three such cylinders. For every $`s<1`$ the probability of any interval of length $l$ is therefore $`O_{I,s}(l^s)`$, which proves the dimension claim by summing over covers. Consequently an upper bound even outside an exceptional set of dimension strictly less than one in a single arc would suffice.

## A finite cyclic form of the angular test

For $`X=X_j`$ choose any prime $q$ in $(X^2,2X^2)$ and consider the real function on $\mathbb Z/q\mathbb Z$

~~~math
       B_j(b)=\sum_{m\le X} a_m \sin(2\pi b m/q).
~~~

For each fixed nonempty open arc $I$ we have

~~~math
 \boxed{\displaystyle
       \max_{b:\,e(b/q)\in I} B_j(b)=\log_2(1/u_j)+O_I(1).}         \tag{10}
~~~

Indeed take the constructed angle for the middle of the arc and round to the nearest grid point. The change costs at most $`\pi(d_{X+1}-d_1)/q\le\pi n_j/q`$ by telescoping. Now use (9) and the partial sum calculation proving (3). The upper bound follows from $`a_m\ge0`$.

In (10) one can even require $`B_j(b)`$ to stay bounded at the particular rounded angle from (8), on any unbounded subsequence of $j$, as a sufficient condition for uniform growth. Digits up to the end of block $j$ suffice in place of the completed angle because the error in the sine sum is at most $`2\pi n_j 2^{-j^2-L_j}`$. If the growth assertion fails, these particular values diverge to positive infinity.

## A positive fraction instead of a maximum

In fact one may allow any exceptional fraction tending to zero, even along a subsequence. With the same $`X_j,q,B_j`$ as in (10), and **any** fixed nonempty open arc $I$, uniform exponential growth is equivalent to the existence of $`C<\infty`$ for which

~~~math
  \boxed{\displaystyle
    \liminf_{j\to\infty}
       \frac1q\#\{b\bmod q:e(b/q)\in I,\ B_j(b)>C\}=0 .}            \tag{11}
~~~

This is uniform in the choices of the primes $q$. If growth fails, every fixed threshold is exceeded by a positive fraction for all large $j$. That fraction may depend on the threshold.

Here is a coupling behind this assertion. Take a dyadic interval $J$ of positive length with closure inside the arc in turns. Choose $\theta$ uniformly in $J$. For each retained switch $m(i)$ from a sufficiently late fixed index $`i_0`$ onward one can construct independent uniform $`U_i\in[0,1)`$ such that almost surely

~~~math
       \|m(i)\theta-U_i\|_{\mathbb R/\mathbb Z}\ll i^{-8}.           \tag{12}
~~~

To see this, expose the binary digits through the start of the reserved block, leaving its $`2L_i`$ digits free. The conditional law of the angle is uniform on a cylinder $[a,a+l)$ of length $`l=2^{-i^2+L_i}`$. Under multiplication by $m=m(i)$ and reduction modulo one the distribution function differs from the uniform one by at most $2/(ml)$, by counting complete turns.

Now round the angle down to the left endpoint of its cylinder after exposing the block. Its phase changes by at most $`m2^{-i^2-L_i}`$ in circular distance. For a distribution function on $[0,1)$ only phases near zero and near its evaluation point can change membership. Thus the conditional distribution function of this rounded phase differs from the uniform one by $O(i^{-8})$, by (7). Sort the $`2^{2L_i}`$ possible block strings by rounded phase, resolving ties by string order. If the observed rank starting at zero is $`R_i`$, put

~~~math
                  U_i=(R_i+V_i)2^{-2L_i}
~~~

using fresh independent uniform $`V_i`$ on $[0,1)$. The rank is conditionally uniform, so $`U_i`$ is uniform independently of the past. The distribution function estimate, including its left limits at ties, puts the rounded phase within $O(i^{-8})$ of the entire interval for its rank. This proves (12). All earlier $U$'s use only earlier digits and independent auxiliary variables.

Write $`c_i=a_{m(i)}`$ on these retained indices and $`c_i=0`$ at empty indices, giving the latter independent uniforms too. Round $\theta$ to the nearest $b/q$. For all large $j$ the grid point lies in $I$, and almost surely

~~~math
   \left|B_j(b)-\sum_{i=i_0}^j c_i\sin(2\pi U_i)\right|\le C_J        \tag{13}
~~~

with one finite $`C_J`$ independent of $j,q$. Indeed the accumulated error in (12) is $O(\sum i^{-6})$. Discarded switches and the fixed initial segment have bounded total cost. By (7) all retained indices through $j$ occur by $`X_j`$ and none later do, eventually. Use the rounding bound for (10).

Take any $`k\ge i_0`$. Requiring $`\sin(2\pi U_i)\ge1/2`$ through $k$ has probability $`3^{-(k-i_0+1)}`$. Independently the remaining sum through $j\ge k$ is nonnegative with probability at least $1/2$, by symmetry. Each rounded grid point has probability at most $`1/(q|J|)`$. We obtain for all sufficiently large $j\ge k$

~~~math
 \frac1q\#\left\{b:e(b/q)\in I,
       \ B_j(b)\ge\frac12\sum_{i=i_0}^k c_i-C_J\right\}
                \ge \frac{|J|}{2}\,3^{-(k-i_0+1)} .                \tag{14}
~~~

When growth fails, $`\sum c_i`$ diverges. Choose $k$ once to make the displayed threshold exceed $C$. In the other direction $`\sum a_m<\infty`$ bounds every $`B_j(b)`$ uniformly. This proves (11).

The coupling also holds for the infinite Abel sums before grid rounding, with each sine term weighted by $r^{m(i)}$ and with the same uniform type of error. Thus a one-sided upper bound outside sets of angular measure tending to zero along even one sequence $r\uparrow1$ suffices. For a fixed $k$ the first $k$ weights tend to one and the remaining sum is symmetric independently of them. When using arbitrary fixed coefficient phases, translate each $`U_i`$ by the corresponding angle in turns. The same proof applies.
