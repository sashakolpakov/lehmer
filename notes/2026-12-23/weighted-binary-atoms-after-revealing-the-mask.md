# Weighted binary atoms after revealing the mask

We bound the largest binary fiber when the weights vary, the bits may be biased, and a random set of retained positions is public. The estimate includes both the measure term and a logarithmic gain per independent direction. It applies to the full array of simultaneous strides. Neither irreducibility nor a restriction on quotients of conjugates is needed.

## A bound uniform in the weights

Let $F$ be monic integral of degree $D>0$ with unit constant term and $`h=\ln M(F)>0`$. At positions $i$ of a finite set $I$ of nonnegative integers, take nonzero rational weights $`w_i`$. Retain positions independently with probabilities $`q_i>0`$, reveal the retained set $J$, and on it use independent bits of probabilities $`p_i\in(0,1)`$, independent of the retention. Put

~~~math
    Y=\sum_{i\in J} w_i B_i X^i\bmod F,\qquad
    E(I)=-\ln\mathbb E_J\max_y\Pr(Y=y\mid J).
~~~

For $F$ irreducible one may take the single value at any root. Signs may be chosen arbitrarily. Suppose $`q_i p_i(1-p_i)\ge u>0`$ and put

~~~math
      L=\max_{i,j\in I,\ i\le j}\frac{|w_i|}{|w_j|},
                  \qquad K=L^2/u .
~~~

One may reverse the order throughout by using the monic reciprocal polynomial. In particular for either monotone order of the absolute weights one can use $L=1$, with no limit on their range.

**Theorem.** There are absolute $c,C>0$ such that for $hK$ sufficiently small and every nonempty $I$,

~~~math
        \boxed{\displaystyle
        E(I)\ge (1-C e^{-c/(hK)}) |I|h.}                              \tag{1}
~~~

For $`I=[0,m)\cap\mathbb Z`$ with $`m\ge D`$ we have the stronger estimate

~~~math
  \boxed{\displaystyle
       E(I)\ge (1-C e^{-c/(hK)})mh
         +D\left(\tfrac12\ln\left(\frac{\min(m/D,1/h)}K\right)
                                              -O(1)\right).}          \tag{2}
~~~

In (2) the second term can always be replaced by zero. For example, take balanced bits, common retention probability $q$ and nondecreasing absolute weights. For $`m\ge D/h`$ and $`q/h\to\infty`$ this gives

~~~math
        E(I)\ge (1-C e^{-c q/h})mh+
                                      D\left(\tfrac12\ln(q/h)-O(1)\right).
~~~

Any displayed lower bound $A$ on $E(I)$ gives a bound $A-s$ on the conditional negative log peak outside a set of masks of probability at most $`e^{-s}`$, for each $s>0$. This follows by Markov's inequality, and applies also to all nonnegative Rényi entropies given the realized mask. For $`q_i=1`$ the bounds apply directly with no exceptional set or subtraction.

## Rescaling the phase comparison

Clear denominators and take the power basis to represent the output as a sum of integer columns $`v_i`$, corresponding to $`w_iX^i`$ with the same common denominator cleared. For $t$ in turns put $`\|t\|=\mathop{\mathrm{dist}}(t,\mathbb Z)`$. A Bernoulli bit of parameter $p$ has characteristic function of squared modulus $`1-4p(1-p)\sin^2(\pi t)`$. Therefore its absolute value, averaged with the value one at an erased site, is at most $`\exp(-8q p(1-p)\|t\|^2)`$ by $`\sin(\pi\|t\|)\ge2\|t\|`$ and $`\sqrt{1-x}\le1-x/2`$.

Choose arbitrary positive nondecreasing $`b_i\le|w_i|\sqrt{q_i p_i(1-p_i)}`$ on $I$, and let $`K_i=w_i^2/b_i^2`$. We can always use $`b_i=\sqrt u\min_{j\ge i,\ j\in I}|w_j|`$, giving $`K_i\le K`$. Partition a subset of $I$ into $a$ lists. For each mask use Fourier inversion and the triangle inequality before averaging over masks, so even the maximizing value can depend on the mask. Drop unused factors and use Hölder with exponent $a$ on the lists. Then

~~~math
 E(I)\ge \frac1a\sum_{\text{lists }U}
       -\ln\int_{\mathbb T^D}\exp\left(
              -\sum_{i\in U} c_i\|v_i^{\mathsf T}x\|^2\right)dx,
                         \qquad c_i=8a/K_i.                          \tag{3}
~~~

On each list process positions in increasing order. Write $`J_0(s)=\int_{-1/2}^{1/2}e^{-s t^2}\,dt`$ and

~~~math
       \Phi_c(r)=\ln\frac{J_0(c/(e^{2r}-1))}
                              {J_0(c/(e^{2r}-1)+c)},\qquad
                 \Phi_c(\infty)=-\ln J_0(c).
~~~

For the columns $`\sqrt{c_i}v_i`$ let $`r_i=\tfrac12\ln(1+\min\sum_{j<i} x_j^2)`$, minimizing over representations of the current column by the earlier ones in its list, with infinity at a rank increase. The negative log integral for this list is at least $`\sum_{i\in U}\Phi_{c_i}(r_i)`$.

Indeed the [truncated Gaussian comparison (1)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#the-one-dimensional-comparison) works with different coefficients in the old exponent. For clarity, choose a real vector $z$ minimizing $`A=\sum_{j<i}c_j(v_j^{\mathsf T}z)^2`$ under $`v_i^{\mathsf T}z=1`$. Then $`A=c_i/(e^{2r_i}-1)`$ by least squares, including $A=0$ at a rank increase. The old integrand induces a density $f(t)$ for phase $`v_i^{\mathsf T}x=t\bmod1`$ by integrating at $x=y+tz$ over Haar measure on the kernel of this phase. The function $`e^{At^2}f(t)`$ is even and convex, since before integration the quadratic terms cancel in the supremum over choices of nearest integers, leaving exponentials of affine functions. The density ratio against $`e^{-At^2}`$ is thus increasing in $`|t|`$ on the centered interval. Integrating the decreasing factor $`e^{-c_i t^2}`$ gives the stated comparison.

The functions $`\Phi_c`$ are increasing in $r$. For any fixed absolute $`C_1`$, when $`0\le r\le C_1 a h`$ and $ah$ is small, the [truncation estimate (3)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs) gives

~~~math
       \Phi_{c_i}(r)\ge \rho_i r,\qquad
       \rho_i=\max(0,1-C e^{-c/(hK_i)}),\qquad
       \Phi_{c_i}(\infty)\ge\tfrac12\ln(a/K_i)-C.                    \tag{4}
~~~

Indeed $`A=c_i/(e^{2r}-1)\gg1/(hK_i)`$. For $`A\ge1`$ the loss is at most $`C c_i A^{-1/2}e^{-A/4}\ll r e^{-A/8}`$ using $`c_i=A(e^{2r}-1)`$. For smaller $A$ the first claim follows by taking $C$ large enough. The last estimate follows by extending the Gaussian integral to the line.

## Sampling a past and charging its determinant

On the real space at the expanding roots of $F$ use Taylor coordinates through their multiplicities, imposing conjugate symmetry. Let $v$ represent one and $T$ multiplication by $`X^{-1}`$. This matrix is invertible of spectral radius less than one with $`|\det T|=e^{-h}`$. The vector $v$ is cyclic by interpolation. Put

~~~math
           Q=\sum_{j\ge0}T^j vv^{\mathsf T}(T^j)^{\mathsf T}.
~~~

Thus $Q>0$, $`Q-vv^{\mathsf T}=TQT^{\mathsf T}`$, and $`v^{\mathsf T}Q^{-1}v=1-e^{-2h}\le2h`$ by the determinant lemma.

For $a$ a power of two with $`ah\le c_0`$ sufficiently small use the [uniform suffix sampling theorem (1)](sampling-all-suffixes-with-two-test-functions.md#the-uniform-lower-bound) with time reversed. It gives a partition of the integers into $a$ classes $U$ satisfying

~~~math
         Q_i^U=\sum_{j\le i,\ j\in U}
                 T^{i-j}vv^{\mathsf T}(T^{i-j})^{\mathsf T}
               \ \ge\ Q/(2a)\qquad(i\in\mathbb Z).
~~~

Translate the entire partition by any integer. Write

~~~math
       s_i^U=h+\tfrac12\ln\det Q_i^U-\tfrac12\ln\det Q_{i-1}^U .
~~~

Off the class this is zero. On the class it equals
$`-\tfrac12\ln(1-v^{\mathsf T}(Q_i^U)^{-1}v)`$ and hence lies in $[0,4ah]$ by the leverage bound above for small enough $`c_0`$. Its mean over a long interval is $h+o(1)$ by telescoping, since $`Q/(2a)\le Q_i^U\le Q`$ uniformly. In particular the mean over long translations of the sum of the charges at any one fixed position over all the classes is $ah+o(1)$.

Take the lists in (3) to be the intersections with $I$. We have $`r_i\ge s_i^U`$ at every retained index of a list. Indeed project a real representation of the scaled columns onto the expanding coordinates and multiply by $T^i$. After absorbing signs, $v$ must be expressed using the earlier columns $`T^{i-j}v`$ scaled by $`b_j/b_i\le1`$. Allowing all earlier indices of $U$ and replacing the ratios by one can only decrease the minimum squared coefficient norm. The resulting minimum is
$`v^{\mathsf T}(TQ_{i-1}^U T^{\mathsf T})^{-1}v=e^{2s_i^U}-1`$.
This proves the comparison. Using (3) and (4) and averaging over translations gives the local form of (1),

~~~math
                        E(I)\ge h\sum_{i\in I}\rho_i .               \tag{5}
~~~

For (5) alone one can just use a single class. The gain from many classes comes on adjoining independent columns.

## The price of independent columns

Take any initial part $P$ of the ordered positions of $I$, followed by $`I'=I\setminus P`$. Choose $a$ disjoint subsets $`B_U`$ of $P$, each independent in remainder coordinates. Assign them one per color and write $`b=\sum_U|B_U|`$. Empty subsets are allowed. We claim

~~~math
      \boxed{\displaystyle
       E(I)\ge h\sum_{i\in I'}\rho_i
               +\frac1a\sum_U\sum_{i\in B_U}\Phi_{c_i}(\infty)
               -2hb .}                                             \tag{6}
~~~

For (3) take the lists $`B_U\cup(I'\cap U)`$. Every position of $`B_U`$ increases the rank there. Take $k$ equal to the last position of $P$, or $-1$ when $P$ is empty. For $`i\ge k`$ augment $`Q_i^U`$ by

~~~math
               \Delta_i=\sum_{j\in B_U}
                       T^{i-j}vv^{\mathsf T}(T^{i-j})^{\mathsf T}.
~~~

Duplicating any already counted columns only decreases the comparison charges. Using the augmented matrices for $i>k$ in place of $`Q_i^U`$ gives charges $`\widetilde s_i^U`$ still dominated by $`r_i`$ on the selected tail, and bounded between zero and $`s_i^U`$ everywhere. Indeed $`\Delta_i=T\Delta_{i-1}T^{\mathsf T}`$ there. Their total loss through any later index is at most

~~~math
     \tfrac12\ln\frac{\det(Q_k^U+\Delta_k)}{\det Q_k^U}
            \le a\mathop{\mathrm{tr}}(Q^{-1}\Delta_k)
            \le 2ah|B_U|.
~~~

The first bound follows by telescoping, the second by $`\ln(1+x)\le x`$ and sampling. The last uses $`TQT^{\mathsf T}\le Q`$, so $T$ contracts the $`Q^{-1}`$ norm and each summand costs at most $2h$ in the trace. Since the losses are nonnegative, this bound applies even to their sum on a subset and with factors $`\rho_i\le1`$. Dividing by $a$ and averaging over translated partitions gives (6), with the sets $`B_U`$ fixed throughout.

For an interval take $a$ maximal dyadic up to $`\min(m/D,c_0/h)`$ and let $P$ consist of the first $aD$ positions. Take the $a$ consecutive blocks of length $D$ within $P$. Each is independent by the power basis and invertibility of $X$ modulo $F$. Their total cost in (6), including the missing measure term on $P$, is at most $3ahD$ besides the gains $`\Phi_{c_i}(\infty)`$. Now (4) gives (2).

## A support bound with no loss on the linear term

For the set of possible sums, use all binary choices before any random thinning. Suppose the deterministic weights on $[0,m)$ have overall absolute ratio $`L_* = \max_i|w_i|/\min_i|w_i|`$. Write $S(I)$ for the log count on $`I\subseteq[0,m)`$ and $R(I)$ for the dimension of the rational linear forms in these bits determined by their sum modulo $F$. For any power of two $a$ with $`ahL_*^2\le c_0`$ sufficiently small,

~~~math
  \boxed{\displaystyle
     S(I)\ge mh-\frac{(m-|I|)\ln 2}{a}
                          +(1-1/a)(\ln 2)R(I).}                       \tag{7}
~~~

For the full interval of length $`m\ge D`$ and $`hL_*^2`$ sufficiently small we also have

~~~math
  \boxed{\displaystyle
     S([0,m))\ge mh+D\left(
            \ln\min\left\{m/D,1/(hL_*^2)\right\}-O(1)\right).}        \tag{8}
~~~

To prove this, repeat the weights periodically. On the contracting roots take $T$ to act by multiplication by $X$, now with the forward-time sampling partition. The [passage from sampling to triangular rounding](partitioning-binary-positions-for-an-arbitrary-recurrence.md#from-sampling-to-binary-sums-on-each-color) applies to the weighted columns $`w_i T^i v`$. Indeed the sampled Gramian relative to each starting time dominates $`(\min_i|w_i|)^2 Q/(2a)`$, where $Q$ denotes the unweighted Gramian of this $T$. Thus the leverage of the current weighted column is at most $`2aL_*^2(1-e^{-2h})\le1/30`$. Its representation by strictly later weighted columns has squared coefficient norm at most $1/29$. The triangular rounding proof therefore gives interior for each color's binary sums. The tail from time $N$ lies in $T^N$ of a fixed bounded set because the weights are bounded. Consequently the log prefix count on each color is at least $Nh-O(1)$.

Now split $N$ positions into whole periods, using $N$ a multiple of $m$. The log count on each color is at most the sum of its log counts on the periods. A translation by a whole period preserves all equalities because $X$ acts invertibly. Summing over colors and letting the number of periods tend to infinity shows that some partition of the finite interval into $a$ pieces has total log count at least $amh$. The same argument applies to any shorter interval by repeating just its own weights.

For $`a\ge2`$ remove from the pieces all positions outside $I$ and a basis of $R(I)$ columns in a matrix of independent labels on $I$. The total loss is at most $`(m-|I|+R(I))\ln 2`$. Use the remaining pieces as leaves of a complete binary tree. Use empty cubes at all internal vertices except the root, where we add back the basis cube. The [independent cube inequality (8)](../2026-12-22/a-rank-term-above-the-measure-on-every-slow-mask.md#keeping-one-cube-at-each-addition) gives at least the average leaf log count plus $`R(I)\ln 2`$, since label sums determine and are determined by the remainders. This proves (7), with $a=1$ immediate by deletion.

For (8) take $a$ maximal dyadic up to $`\min(m/D,c_0/(hL_*^2))`$. Reserve the first $a-1$ blocks of length $D$, each independent, and apply the partition to the remaining interval. Use one block at each internal vertex. The gain at each level after taking the averages is $`D\ln2`$, giving a total correction over $mh$ of $`D(\ln a-(a-1)h)`$. This proves (8).

## Transfer to the finite stride array

At any [success of the fixed cutoff](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input) take its polynomial $P$ and $`F=\prod_{i=1}^t P(X^i)`$. Thus $`D=\deg(P)t(t+1)/2`$ and $`h=t\ln M(P)`$. On the same length $B$, the same multiplier and all these strides, replace the original bits at position $j$ by $`w_j B_j`$ with nonzero integer weights of size at most $`2^{B^2/2}`$. One may first choose any deterministic mask, then use the independent retention and bias above.

All agreement events for the new array are exactly agreement events modulo $F$. Indeed each difference within one residue class has degree below $B$ and coefficient magnitudes at most $`2^{B^2/2}`$. For a nonzero value at a root of $P$, the logarithm of its absolute norm is at most

~~~math
                 \deg(P)(\ln B+(B^2/2)\ln2)+B\ln M(P)<\ln p.
~~~

It therefore cannot vanish in the chosen reduction. The reverse implication and combination of the residue classes are exactly as in the [divisibility criterion (5)](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input). Consequently all bounds above hold for the weighted finite array whenever their smallness assumptions hold. They give distributional restrictions on a sequence of small rates but do not give a uniform positive lower bound for $h$.
