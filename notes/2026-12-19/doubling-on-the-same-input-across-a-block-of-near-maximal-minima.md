# Doubling on the same input across a block of near-maximal minima

Take a whole interval of the [near-maximal experiments](one-sumset-doubling-at-the-near-maximal-minimum.md#finite-experiment) and keep the original minimizing primes and multipliers. We feed the same longer word into all of them, with a separate reading on each residue class of the sites at each multiplier. Below full dimension, passing from the separate doublings to the joint doubling incurs an **absolutely summable error**. At full dimension the entire word can be recovered. Thus a gain from dependencies among these readings cannot absorb divergent mass in the doubling series while they remain below full dimension.

## The joint reading

Let $I$ be any nonempty subset of $[L,2L]\cap\mathbb Z$ for a sufficiently large integer $L$. At each $i\in I$ choose any winning pair $(p_i,x_i)$ for any of the [four statistics and either prime range](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#four-finite-experiments). Write

~~~math
 n_i=2^i,\qquad q_i=\lceil\sqrt{n_i}\rceil,\qquad
 B_i=\left\{\sum_{b\lt n_i}u_b x_i^b:0\le u_b\lt q_i\right\},\quad
 S_i=\ln|B_i|.
~~~

Digits and indices are integers, with indices beginning at zero. Use the [lift](one-sumset-doubling-at-the-near-maximal-minimum.md#the-dimension-at-the-selected-pair) $\alpha_i$ with minimal polynomial $P_i$, degree $d_i$ and log measure $H_i$. The lifting proof gives $H_i<0.3$, $d_i\le n_i$ and $S_i\asymp n_i G_i$ where $G_i$ is the corrected minimum per site. In particular

~~~math
 \begin{gathered}
    n_i/i^3\ll S_i\ll n_i,\qquad
    b_i=\frac{i d_i}{S_i}\asymp
       \frac{i}{S_i}\ln\frac{|B_i+B_i|}{|B_i|}, \qquad
                  \sum_{i\in I} b_i\ll\ln L .                        \tag{1}
 \end{gathered}
~~~

The last two assertions are the [degree and partial sum estimates](one-sumset-doubling-at-the-near-maximal-minimum.md#comparing-adjacent-decreases). The polynomial $P_i$ can also be found within the finite experiment. It is the monic polynomial of least positive degree $d$ vanishing at $x_i$ with coefficient one-norm at most $2^{d+1}$. Indeed $P_i$ meets this bound by multiplication of its linear factors. At any smaller or equal degree a polynomial satisfying these conditions must vanish at $\alpha_i$, by the norm bound below.

Put

~~~math
              N=2^{L^3},\qquad Q=\lceil\sqrt N\rceil .
~~~

For arbitrary real weights $1/L\le \tau_i\le L$, take the strides

~~~math
       a_i=\left\lceil\frac{\tau_i N i}{S_i}\right\rceil+e_i,
                    \qquad 0\le e_i\le L .                             \tag{2}
~~~

Choose the integer corrections successively in increasing order of $i$ to make $P_i(T^{a_i})$ pairwise coprime. For each earlier stride at most one choice is forbidden. Indeed if $z$ were a common root, the absolute logarithmic height of $z$ would equal both $H_i/(a_i d_i)$ and $H_j/(a_j d_j)$ at that earlier index $j$. This uses only the height identity for powers, obtained by averaging $\ln^+|z|$ over embeddings of the common number field. Both log measures are positive. At most $L$ earlier indices need consideration. The estimates hold for every choice satisfying coprimality.

The output of an integer word $w$ of length $N$ is the tuple with coordinates

~~~math
     \sum_{u:\,r+a_i u\lt N} w_{r+a_i u} x_i^u\pmod{p_i},
                     \qquad i\in I,\quad 0\le r\lt a_i .                 \tag{3}
~~~

Let $C$ be its set of outputs for all digits $0,\ldots,Q-1$. Let $C_i$ be the projection to all coordinates at $i$. Write $mC$ for the sum of $m$ copies, and set

~~~math
                   D=\sum_i a_i d_i,\qquad D_*=\min(D,N).
~~~

## Growth and the cost of joint constraints

**Theorem.** Uniformly over the preceding choices, for all integers $2\le m\le e^N$,

~~~math
 \boxed{\displaystyle
   \frac{\ln(|mC|/|C|)}{\ln m}
                         =D_*+O(D_*/L^2) .}                           \tag{4}
~~~

More precisely the log growth is between $`D_*\ln m-O(D_*/Q)`$ and $`D_*\ln m+O(D_*\ln m/L^2)`$. If $D\ge N$, (3) is injective on the entire digit box for $mC$. If $D\le N$ then simultaneously

~~~math
 \boxed{\displaystyle
 \left|\ln\frac{|mC|}{|C|}
                 -\sum_{i\in I}\ln\frac{|mC_i|}{|C_i|}\right|
                        \ll D\frac{\ln m}{L^2}.}                       \tag{5}
~~~

In particular the error divided by $N\ln m$ is summable over **all** integers $L$ in this range, even taking suprema over choices. For general $D$,

~~~math
       \frac{\ln(|C+C|/|C|)}{N\ln2}
                  =\min\left(1,\sum_{i\in I}\tau_i b_i\right)
                                 +O(L^{-2}).                           \tag{6}
~~~

Indeed $D/N$ differs from the sum by at most $(L+1)^2 2^{2L}/N$. With $\tau_i=1/(\ln L)^2$ the sum is below one eventually by (1). Thus even **without** the weights, on multiplying (6) by $(\ln L)^2$ the error remains absolutely summable. This gives an unconditional bound for the entire discrepancy introduced by the joint calculation. It does not give a bound on the series of individual contributions in (1) over all indices.

There is a distinction on smaller digit boxes too. If $D\le(1-\epsilon)N$, $0<\epsilon<1$, then there are at least $\exp(LN)$ different integer words vanishing in every coordinate of (3), with coefficients of modulus at most $\exp(C_0 L/\epsilon)$ for an absolute constant $C_0$. For $D\ge N$ even a single nonzero such word with coefficients of modulus at most $e^N$ is impossible.

## Exact common relations

By (1)–(2) the strides are between $1$ and $N$ for large $L$ and satisfy $\ln(2N/a_i)=O(L)$. Use the monic polynomial

~~~math
           F(T)=\prod_{i\in I}P_i(T^{a_i}),\qquad
           H=\ln M(F)=\sum_i H_i=O(L).
~~~

Each output equality among words with coefficients bounded by $2Qe^N$ is equivalent to divisibility of the difference by $F$. Indeed at an individual residue coordinate, the log absolute norm of a nonzero difference evaluated at $\alpha_i$ is at most

~~~math
          d_i\ln(4NQe^N)+NH_i
                    \ll 2^{2L}N=o(2^{2^L})<\ln p_i .
~~~

Vanishing at $x_i$ would imply divisibility of the norm by $p_i$. This proves the claimed transfer, also covering the smaller words in the polynomial recovery assertion. Now all residue polynomials being divisible by $P_i$ is equivalent to divisibility of the full difference by $P_i(T^{a_i})$, by grouping coefficients modulo $a_i$. Use coprimality. In particular if $D\ge N$, every box in (4) has exactly $(m(Q-1)+1)^N$ outputs, using $m=1$ as well. This proves (4) in this case.

Suppose $D<N$. Work in the free additive group of rank $D$ obtained by taking remainders modulo $F$. No primality or squarefreeness is needed for this interpretation. Let $\Lambda$ be the lattice of fitting integer multiples of $F$. It has

~~~math
                        \ln\det\Lambda\le NH+O(D L).                  \tag{7}
~~~

In detail the [shift volume product inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) at width $N$ bounds this cost by the sum of the costs for the coprime factors, since the resultants are nonzero integers. For $P_i(T^{a_i})$ split into the $a_i$ residue classes. At each length $w=\lfloor N/a_i\rfloor$ or $\lceil N/a_i\rceil$ we have $w\ge d_i$ because $N>a_i d_i$. The [Vandermonde bound](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#transporting-a-low-cost-to-the-next-prime-range) gives at most $wH_i+(d_i/2)\ln w$. Summing and using $\ln(2N/a_i)=O(L)$ proves (7).

For the small-box assertion, the number of possible remainders for digits below $b$ has log at most

~~~math
                \ln\det\Lambda+D\ln b+\tfrac12\ln\binom ND .
~~~

This is the [projected cube bound](the-same-exponent-for-near-maximal-frequencies-and-the-entire-digit-support.md#counting-the-entire-support) with the fitting shifts and projected fundamental cell from the first $D$ powers. Since $\ln(N/D)=O(L)$ by (2), the bound is $D\ln b+O(NL)$. Take $b=\lfloor e^{C_0 L/\epsilon}\rfloor$ and subtract one representative in a largest fiber. All resulting words vanish in (3), since exact divisibility always implies modular equality even beyond the transfer range.

## An upper bound on the dimension used for rounding

For $t>0$ and $M$ the greatest-rank minimizing sublattice of $\Lambda$ put

~~~math
         B_t=\min_{U\subseteq\Lambda}
                 ((N-\mathop{\mathrm{rank}}U)t+\ln\det U),
              \qquad k=N-\mathop{\mathrm{rank}}M .
~~~

At $t=\ln Q-6\ln L$ we claim

~~~math
                         D\le k\le D+O(D/L^2).                        \tag{8}
~~~

Indeed $k\ge D$ by divisibility. A basis of $M$ in increasing last pivot positions has orthogonal residuals divisible over the reals by $F$ and with quotient leading coefficients of magnitude at least one. Thus Jensen and Parseval, followed by the trial $\Lambda$ and (7), give

~~~math
               kt+(N-k)H\le B_t\le Dt+NH+O(DL).
~~~

Subtract and use $t-H\gg L^3$.

Let $V$ be the real span of $M$ and $\pi$ orthogonal projection off it. The [Gaussian rounding estimate (5)](one-sumset-doubling-at-the-near-maximal-minimum.md#rounding-inside-the-relation-space) gives coordinatewise covering radius in $V$ at most

~~~math
                   \delta=C e^t\ln N=O(Q/L^3).
~~~

Indeed every sublattice of $e^t M^\vee$ has determinant at least one by optimality. Taking Gaussian scale $C e^t\sqrt{\ln N}$ makes the nonzero dual mass $o(1)$ by the stable Gaussian estimate, uniformly in translation after Poisson summation. A union bound over the $N$ coordinate tails costs another factor $O(\sqrt{\ln N})$ in radius, as in the cited proof.

## Comparing volumes at the two alphabet sizes

Let $Z=\pi[-1/2,1/2]^N$, $\Gamma=\pi\mathbb Z^N$ and $J=\pi\Lambda$. Both $\Gamma$ and $J$ are lattices since $V$ is rational. Two projected integer vectors give the same output in the remainder group exactly when they differ by an element of $J$. Write $W(s)$ for the volume of $sZ$ modulo $J$, using Euclidean measure on a fundamental domain in the $k$-dimensional projected space. Then

~~~math
                    W(b)/W(a)\le (b/a)^k\qquad(0\lt a\le b).             \tag{9}
~~~

Indeed in each coset take the representative of least norm with unit ball $Z$, breaking ties by the lexicographically least vector in fixed coordinates. These choices form a measurable fundamental domain. Every contraction toward the origin preserves the domain. If $x$ was chosen and $0<c\le1$, a vector $cx+y$, $y\in J$, of no greater norm than $cx$ would give $`\|x+y\|\le\|x\|`$ by the triangle inequality, and any lexicographic tie is decided in the same order. Thus contraction by $a/b$ maps the representatives in $bZ$ injectively into the representatives in $aZ$, proving (9) also for a lattice of smaller rank.

The same choice of a cell for $\Gamma$ yields a fundamental domain contained in $Z$, by rounding any real lift to the nearest integers. Every class represented in $\Gamma\cap (Q-2-2\delta)Z$ comes from a fixed translate of $C$. Indeed subtract from an integer lift a member of $M$ within $\delta$ of the difference from a real lift in the indicated cube. The resulting integral coefficients have modulus at most $(Q-2)/2$, fitting into a fixed translate of the digit interval. Covering $(Q-3-2\delta)Z$ by cells therefore gives

~~~math
    W(Q-3-2\delta)\le |C|\det\Gamma .
~~~

In the other direction, project the integer box for $mC$ and add the $\Gamma$ cell. Different classes give disjoint translated cells modulo $J\subseteq\Gamma$. The result lies in a translate of $(m(Q-1)+1)Z$ modulo $J$, so

~~~math
               |mC|\det\Gamma\le W(m(Q-1)+1) .
~~~

By (8)–(9) the log ratio is at most $k(\ln m+O(L^{-3}))$, giving the upper bound of (4).

## Inserting digits for the lower bound

Reduce the alphabet on each of the first $D$ sites from $Q$ choices to $Q-1$. This retains at least $(1-1/Q)^D |C|$ values. Indeed upon adding translates by $0,z,\ldots,(Q-1)z$ to any fixed set the successive increments are nonincreasing, since translation by $-z$ injects the newly contributed points into those from the preceding step. Apply this separately to each site.

Multiply representatives for the retained values by $m$ and add any digits from $0$ to $m-1$ on the first $D$ sites. They fit in the digit box of $mC$. Reduction modulo $m$ in the free remainder group recovers those digits, since the first $D$ powers give an integral basis. Subtract and divide by $m$ to recover the original value. Hence

~~~math
                     |mC|\ge m^D (1-1/Q)^D |C|.
~~~

This proves the lower bound. Apply (4) separately to each singleton list with its already chosen stride and add the bounds to prove (5). Thus even on growing lists the change in doubling caused by using a common input has a finite total normalized cost before the sum of the ranks reaches the input length. It remains open how to bound those ranks in aggregate.
