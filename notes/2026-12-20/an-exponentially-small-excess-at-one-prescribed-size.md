# An exponentially small excess at one prescribed size

At an $n$-bit prime $p$ take $x$ of order at least $n$. In each of three independent experiments choose a uniform $j$-set of sites in $[0,n)$ and sum the powers of $x$ on a uniform subset of that set. Write $T_j$ for the probability of three equal sums and put

~~~math
  K_j=-\tfrac12\ln T_j,\qquad B_j=\frac{T_{j-1}}{8T_j},\qquad
  L_j=\max\{l\in\mathbb Z_{\ge0}: 2^j T_j^l\ge1\}.
~~~

Here $j\ge1$, so $0\lt T_j\lt1$. The [previous sufficient test](how-any-fixed-excess-of-unused-marks-forces-exponential-growth.md#a-converse-for-arbitrary-families-of-lists) asks for a fixed positive excess of $B_j$ over $1/8$. In the new test the required excess can decrease exponentially with $L_j$.

## A test with two rational probabilities

Uniform exponential growth of the number of distinct ordinary subset sums is equivalent to the following assertion.

There are a fixed $0\lt\delta\lt1/3$, a nonnegative integer $b$ and an unbounded set of bit lengths such that at every eligible input at those lengths, for $j=\lceil\delta n\rceil$,

~~~math
               \boxed{\displaystyle
            8^{L_j+b}\big(T_{j-1}-T_j\big)\ \ge\ T_j .}              \tag{1}
~~~

To count $T_j$, divide the number of agreeing ordered triples of pairs of nested subsets by $(2^j\binom nj)^3$. Thus (1) uses just integer comparisons after clearing denominators. An equivalent version asks for some fixed $\delta$ in the same range and $c>0$ with

~~~math
               B_j-\frac18\ge c\exp\left(-\frac{3j}{4K_j}\right)       \tag{2}
~~~

under the same quantifiers. Either condition can be required at every sufficiently large bit length instead. Both lower bounds remain open.

Positive growth implies both statements by the fixed-excess converse, taking the density sufficiently small and $b$ sufficiently large or $c$ sufficiently small. Conversely, under failure there is one sequence of inputs, one at **each sufficiently large bit length**, such that for every compact interval $I\subset(0,1/3]$,

~~~math
       \boxed{\displaystyle
          \sup_{j/n\in I}
            e^{3j/(4K_j)}\left|B_j-\frac18\right|\longrightarrow0 .} \tag{3}
~~~

Here one can omit empty sets of indices. Since $L_j=\lfloor j\ln2/(2K_j)\rfloor$ and $3(\ln2)^2/2\lt3/4$, (3) contradicts both (1) and (2).

## Choosing the reductions slowly enough

If growth fails, there are nontorsion algebraic units with positive log measures tending to zero by the [finite comparison of the minima](one-fixed-density-and-the-square-of-the-endpoint-distance.md#comparing-two-finite-cyclic-minima). Fix such a sequence. At each sufficiently large length $n$ take a member of the sequence, of degree $D$ and log measure $H$, progressing through the sequence slowly enough that

~~~math
          H\to0,\qquad
          \frac{D\ln(8(1+n))}{n}=o(e^{-C/H})
                          \quad\text{for every fixed } C>0.           \tag{4}
~~~

Indeed for member $m$ require this ratio to be at most $e^{-m/H}$ for every length from its starting length onwards. The [prime selection argument](the-curvature-of-ordinary-subset-counts-on-a-growing-box.md#the-reductions-and-what-is-measured-on-them) gives an $n$-bit prime admitting a root for every sufficiently large length for that fixed member. Enlarge the successive starting lengths to ensure this too. The norm bound $n^D e^{nH}\lt p$ preserves all ordinary binary equalities and the distinctness of the powers. Choose $x$ to be the root. Thus both triple probabilities and all experiments after deletions agree with their native versions. Hölder and the same embedding estimate as in the prime selection argument give

~~~math
               K_j\le\ln|\{\text{all subset sums}\}|
                    \le nH+D\ln(8(1+n)).                             \tag{5}
~~~

## From the prefix to one slot

Write $s=j/n\in I$ and $b_s=-6\ln(1-s)$. Take $h=\lfloor nH\rfloor$. For large $n$ we have $1\le h\lt j$ and the parameter $c$ in [the prefix inequality (3)](the-information-in-a-prefix-of-an-agreeing-triple.md#averaging-the-deleted-population-on-the-fourier-side) is $b_s+O_I(H)$, bounded away from zero. The [truncation estimate (3)](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs) gives

~~~math
        0\le H-\Phi_c(H)\ll_I\sqrt H\,e^{-b_s/(8H)} .
~~~

In fact $1/(e^{2H}-1)=1/(2H)+O(1)$, so an $O_I(H)$ perturbation of $b_s$ costs only a bounded factor. By (4), (5) and [the one-slot bound (2)](the-information-in-a-prefix-of-an-agreeing-triple.md#a-finite-inequality-with-no-square-root),

~~~math
       \left|B_j-\tfrac18\right|
         \ll_I H^{-1/2}\exp\left(-\frac{3\ln(1/(1-s))}{4H}\right).    \tag{6}
~~~

The same Fourier estimate with no deletions, equation (5) of the prefix note, gives together with (4) and (5) here

~~~math
              K_j/n=H+O_I(\sqrt H\,e^{-b_s/(8H)}) .
~~~

Consequently $j/K_j=s/H+o_I(1)$. The continuous function $-\ln(1-s)-s$ is strictly positive on $I$ and bounded away from zero there. This absorbs the factor $H^{-1/2}$ in (6) and proves (3). In the failure conclusion (3), any coefficient strictly below $3\ln(1/(1-\delta))/(4\delta)$ in place of $3/4$ works at a prescribed fixed density $\delta$.

## What the dimension bound covers

Write $R$ for the [dimension bound from shorter windows](the-dimension-at-the-first-relation-in-a-shorter-window.md#a-bound-from-the-first-covered-width). At any sufficiently small fixed density, that estimate proves (2) whenever

~~~math
                       R\ge c_0 j\exp(-3j/(4K_j))
~~~

for a fixed $c_0>0$, with a corresponding choice of $c$. On the inputs constructed above it forces $R/j=o(\exp(-3j/(4K_j)))$. Thus even a lower bound losing an exponential factor in the reciprocal rate would suffice. The proof does not supply it when the dimensions at all these thresholds are smaller.
