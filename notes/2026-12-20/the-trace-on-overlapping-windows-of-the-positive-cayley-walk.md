# The trace on overlapping windows of the positive Cayley walk

## The overlap law

Suppose uniform exponential growth fails. Use the [sequence of primes and multipliers](halving-a-cayley-return-by-exchanging-two-prefixes.md#an-absolute-discrepancy-test-on-the-original-prime-cycle) with $n$ the bit length of $p$, $x$ of order at least $n$ and $S=o(n)$ the log number of binary sums on $[0,n)$. For any nonempty interval $I$ of integers write

~~~math
        V_I(a)=\frac1{|I|}\sum_{i\in I} e^{2\pi\mathrm i a x^i/p},
        \qquad \lambda_I(a)=|V_I(a)|^2,\qquad
        M(I,h)=\mathbb E_a\lambda_I(a)^h,
~~~

using uniform $a\bmod p$. Take a fixed number of intervals $I_j\subset[-An,An]$ of lengths at least $\eta n$ with fixed $A,\eta>0$. For each interval take the first $r_j\ge1$ with $4^{r_j}M(I_j,r_j)\ge1$. If $U=\bigcup_j I_j$, then uniformly

~~~math
        \boxed{\displaystyle
        \ln\mathbb E_a\prod_j\lambda_{I_j}(a)^{r_j}
                                =-\frac{|U|}n S+o(S).}                 \tag{1}
~~~

In words, the probability that the sum of the independent walks at their respective crossings is zero pays for the **union** of the intervals.

Normalize the product inside (1) to probability $\nu$. For each fixed $\epsilon>0$, outside a set of $\nu$-probability at most $e^{-c_\epsilon S}$ we have simultaneously

~~~math
 \begin{aligned}
     |V_{I_j}(a)|&\ge 1-\epsilon \quad\text{for all }j,
     \\ \left|\sum_{i\in J}e^{2\pi\mathrm i k a x^i/p}\right|
          &\le\epsilon n \quad\text{for every interval }
            J\subset[-An,An]\setminus U,\quad 1\le k\le1/\epsilon .
 \end{aligned}                                                         \tag{2}
~~~

Constants may depend on the fixed interval parameters. In particular, at the first crossing of just $I=[0,n)$, with probability tending to one,

~~~math
           \boxed{\displaystyle
             \sup_{|b|\le(A-1)n}
              \left||V_{I+b}(a)|-(1-|b|/n)_+\right|=o(1)}             \tag{3}
~~~

for each fixed $A>1$. Thus the phase outside the original window becomes equidistributed on macroscopic intervals, and inside there is one common phase up to vanishing mean error. The phase itself need not be specified.

## Proof

The selected inputs have a nontorsion algebraic unit $\alpha$ reducing to $x$, with log measure $H\to0$, $nH\sim S$, degree $d\le\sqrt n$ and $d\ln(2n)=o(S)$. We have $r_j\sim H|I_j|/\ln4$ by [the crossing estimate (5)](halving-a-cayley-return-by-exchanging-two-prefixes.md#the-first-crossing-at-all-lengths). It applies also to a fixed multiple of $n$ in width because any nonzero algebraic reading with total absolute coefficient sum $O(n)$ has log absolute norm at most $O_A(nH+d\ln(2n))<\ln p$ after translating the exponents to start at zero. Thus all return tests in this range agree before and after reduction. The same norm check extends the [critical cosine estimate](a-sharp-transition-for-the-largest-fourier-coefficient-on-the-prime-cycle.md#the-lower-and-upper-sides-of-the-transition) to any fixed multiple of $n$.

For disjoint intervals $B_i\subset[-An,An]$ of any lengths, fixed in number, that estimate gives

~~~math
           \mathbb E_a\exp\left(H\sum_i |B_i|\,|V_{B_i}(a)|\right)
                            \le e^{o(S)}.                             \tag{4}
~~~

Indeed choose an angle on a grid of $n$ angles for each sum to replace its modulus by its rotated real part, at a total cost $O_A(1)$ in the exponent. The number of choices is $e^{o(S)}$. In the integrated exponential series every coefficient at zero rotation is nonnegative. Taking absolute values removes all rotations, and including missing sites at zero rotation only increases the result. Apply the critical estimate on the encompassing interval. The same bound holds with $a$ replaced throughout by $ka$ for every $k$ nonzero modulo $p$.

Write $R_j=|V_{I_j}(a)|$. Partition $U$ at all interval endpoints into disjoint cells $B_i$. Then

~~~math
       \sum_i |B_i|(1-|V_{B_i}(a)|)
                  \le\sum_j |I_j|(1-R_j).
~~~

Indeed on each $I_j$ the triangle inequality gives this bound on its cells, and each cell is covered. Since $2r_j\ge(1+\delta)H|I_j|$ for an absolute $\delta>0$ eventually, we get

~~~math
      \prod_j\lambda_{I_j}^{r_j}
         \le \exp\left(-H|U|+H\sum_i|B_i|\,|V_{B_i}|
                         -\delta H\sum_j |I_j|(1-R_j)\right).
~~~

This proves the upper bound in (1) and gives an extra exponential saving if any $R_j<1-\epsilon$. For the lower bound use the collision interpretation. On each connected component of $U$ the positive steps contribute a sum with at most $(C n)^d e^{H\cdot\text{length}}$ possibilities by [boxing the conjugate readings](halving-a-cayley-return-by-exchanging-two-prefixes.md#the-first-crossing-at-all-lengths). Multiply these bounds and apply Cauchy–Schwarz to the collision of two copies. This proves (1) and the first line of (2).

Let $b$ be the number of intervals and fix $1\le k\le1/\epsilon$. Except for an exponentially small probability, all $R_j$ exceed $1-\epsilon/(8b(A+1)k^2)$ by the first line. Since $1-\cos(k\theta)\le k^2(1-\cos\theta)$, each $|V_{I_j}(ka)|$ is then at least $1-\epsilon/(8b(A+1))$. The cell inequality on the scaled phases now bounds the total loss on $U$ by $\epsilon n/2$. If any stated outside sum exceeds $\epsilon n$, (4) at $ka$ on the cells and that interval bounds the uniform probability by $\exp(-H|U|-\epsilon nH/2+o(S))$. The product defining $\nu$ is bounded by one, so (1) and the union bound over $O_A(n^2/\epsilon)$ choices prove (2). Finally on one interval of length $n$, after orienting by its mean the sum of squared distances of the individual phases from one is $2n(1-|V_I|)$. Cauchy–Schwarz controls every subinterval simultaneously. Add the outside contribution from (2) to get (3).

## Exact separation beyond a gap

In the same setting, for disjoint ordered intervals $I_1,\ldots,I_b$ and arbitrary integer times $h_j\ge0$ with $W=2\sum_j h_j=O(n)$ and $W\ge1$, we have

~~~math
      1\le
        \frac{\mathbb E_a\prod_j\lambda_{I_j}(a)^{h_j}}
                         {\prod_j M(I_j,h_j)}
                   \le (10W)^{d(b-1)}.
~~~

Indeed at each of the $b-1$ cuts after a block the cumulative reading of a return has at most $(10W)^d$ possibilities by the [prefix norm bound](halving-a-cayley-return-by-exchanging-two-prefixes.md#exchanging-the-prefixes). Fixing these readings determines every block total. Each block is most likely to read zero by Fourier inversion, and the all-zero choice proves the lower bound.

If every gap contains more than $d\ln(W)/H$ unused sites the ratio equals one **exactly**. At a cut with $g$ unused sites shift the cumulative reading back to the first unused position. On expanding and unit-modulus conjugates the prefix expression has modulus at most $W$. On contracting ones use the complementary tail to obtain the bound $W|z|^g$ at the conjugate $z$. The absolute norm is at most $W^d e^{-gH}<1$, so the reading vanishes.
