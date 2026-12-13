# The exact upper path profile at a positive reciprocal pair

Let $b>1$ and $b^{-1}$ be conjugate algebraic numbers. This includes Salem numbers. Write $A_n(b)$ for the ordinary binary subset sums on positions $0,\ldots,n-1$, with $`A_0=\{0\}`$ and $Y_n=|A_n|$. On $`A_n\setminus\{0\}`$ take the directed edges $t\mapsto bt$ whenever the image is present. Let $a_n(k)$ count starts of $k$ successive vertices, with $a_n(k)=0$ if $k>n$. The latter follows from the ratio of the two positive evaluations: it ranges from $1$ to $b^{2(n-1)}$ and scales by $b^2$ at each step. [Longest path and the original spectral count](the-square-root-eigenvalue-count-on-the-ordinary-binary-endpoints.md#the-longest-path-at-a-real-reciprocal-pair)

Let $`\Sigma(b)=\bigcup_{j\ge1}(A_j(b)\setminus\{0\})`$. For integers $L\ge0$ put
```math
  F_L=\big|\Sigma(b)\cap b^L\Sigma(b^{-1})\big|,
  \qquad F_{-1}=F_{-2}=0 .
```
Choose an integer $C\ge0$ with $b^{C}\ge (1-b^{-1})^{-1}$. For $1\le k\le n$ with $k\ge2C+1$ one has the **exact** identity $a_n(k)=F_{n-k}$ simultaneously at all widths. In particular, the number of paths with exactly $k$ vertices is $F_{n-k}-2F_{n-k-1}+F_{n-k-2}$. If also $2(k+1)>n+1$, the number of eigenvalues in $[\cos(\pi/(k+1)),1]$ for the symmetric walk with edge weights $1/2$ is $F_{n-k}-F_{n-k-1}$.

Indeed a start must be in the indicated intersection by reversing its last word. For a point $t$ of the intersection write $t=f(b)=b^L g(b^{-1})$. Both $f,g$ are nonzero ordinary binary polynomials. Since $0<t\le b^L/(1-b^{-1})$, all occupied sites of $f$ are at most $L+C$. Applying the reciprocal automorphism gives the same bound on the sites of $g$. For $L=n-k$, the representations translate to ordinary width-$`n`$ words for $b^s t$ if $0\le s\le k-1-C$ using $f$, and if $C\le s\le k-1$ using $g$. These ranges cover every step for $k\ge 2C+1$. A path on $j$ vertices supplies $(j-k+1)_+$ starts. Its first eigenvalue reaches the stated interval exactly when $j\ge k$ and a second one requires $j+1\ge2(k+1)$. Taking differences proves both formulas.

## An edge band depending only on degree

Write $d=[\mathbb Q(b):\mathbb Q]$. For every deficit $0\le L<n$ satisfying $L^2+2L<d$, and with **no condition on $C$ or $k=n-L$**, there are exactly $2^{L+1}-1$ starts of $n-L$ consecutive vertices. The path multiplicity at size $n-L$ is $2^{L-1}$ for $L\ge1$ and one for $L=0$. If $2(n-L+1)>n+1$, the corresponding eigenvalue count is precisely $2^L$.

To prove this, any possible $t=f(b)=b^L g(b^{-1})$ satisfies $f(b)/f(b^{-1})\le b^{2L}$, since $g(b)\ge g(b^{-1})$. Let $H=\log b$. Clearing the ratio gives
```math
   \sum_{i>L} f_i\sinh((i-L)H)
       \ \le\ \sum_{i\lt L} f_i\sinh((L-i)H)
       \ \le\ \sum_{j=1}^L \sinh(jH)
       \ \le\ \sinh\!\big(L(L+1)H/2\big).
```
The final inequality is superadditivity of $\sinh$ on nonnegative arguments. Thus the largest site of $f$ is at most $L+B$, $B=L(L+1)/2$, and the same holds for $g$ by reciprocity. Multiplying the Laurent difference $f(T)-T^L g(T^{-1})$ by $T^B$ gives a polynomial vanishing at $b$, of degree at most $L+2B=L^2+2L$. It must vanish identically under the degree condition. Both words are then supported on their common interval $[0,L]$ after reversal, and all such nonzero words are distinct. They actually start the required runs. When $L=0$ this argument simply says both words are the constant one. The count at each smaller deficit follows as well, giving the path and spectral formulas by differences.

The independent positive-real cutoff $C$ used in the preceding section also bounds the two possible overhangs at any width. Thus the sharper test is
```math
          L+2\min\{C,L(L+1)/2\}\lt d .
```
At a Salem number this gives exact free multiplicities throughout $0\le L<d-O((\log d)^3/(\log\log d)^2)$ for large degrees, uniformly over the source. Indeed Dobrowolski's bound gives $H\gg (\log\log d/\log d)^3$, whereas $C\ll1+H^{-1}\log(2+H^{-1})$. The degree in this test may also be replaced by the minimum degree of any nonzero signed polynomial vanishing at $b$, since the Laurent difference after shifting is itself signed. [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

Even where the test permits a surplus, the candidate polynomials can be listed with only $\exp(O(L+1))$ choices uniformly in $b$. For the set $`J=\{i-L:i>L,\ f_i=1\}`$, the inequality above implies $\sum_{j\in J}j\le L(L+1)/2$. To see this compare $J$ to $`\{1,\ldots,L\}`$. The added indices exceed $L$, the removed ones are at most $L$, and $\sinh(jH)/j$ increases with $j$. A strict increase in the sum of indices would strictly increase the sum of their hyperbolic sines. For $L\ge1$ the number of subsets with sum at most $L(L+1)/2$ is at most $\exp((L+1)/2)\prod_{j\ge1}(1+e^{-j/L})\le\exp((L+1)/2+L)$. The central sites have at most $2^{L+1}$ choices. Apply the same enumeration to the reversed word and intersect their exact values. This computation needs no stabilization-width assumption to give an upper bound, and gives the actual stabilized count once $k\ge2C+1$.

For a Salem source with $H<\log 2$ these facts transfer to the ordinary graph at all sufficiently large degree-one prime reductions: equality of vertices or of a proposed edge compares a pair of words over at most $n+1$ sites, and the absolute norm of a nonzero difference is below $p$ at natural width. At $p=2^{89}-1$, $x=73305401628558440997814828$, this has already been checked at $n=88$. For Lehmer's degree-ten source, $C=12$ suffices. Exact enumeration in the power basis gives $F_L=2^{L+1}-1$ through $L=6$, and $F_7=275$. The interval beginning at $\cos(\pi/82)$ therefore contains 148 eigenvalues at this prime. There are 84 paths of exactly 81 vertices. At deficits $0$ through $6$ the interval contains exactly $2^L$ eigenvalues. [Power-basis enumeration](verify_reciprocal_path_profile.py) · [Prime and edge transfer check](verify_one_step_subset_sum_spectrum.py)

## Abel counting over ordinary widths

For $k\ge 2C+1$ the generating function of the actual start counts satisfies
```math
            \sum_{n\ge1} z^n a_n(k)=z^k\sum_{L\ge0}F_L z^L .
```
Its radius is $e^{-h}$ where $h=\lim_{n\to\infty}n^{-1}\log Y_n$: indeed $Y_{L+1}-1\le F_L\le Y_{L+C+1}$, and submultiplicativity gives existence of the limit and $Y_n\ge e^{hn}$. At the positive radius the series diverges. At any $0<z<e^{-h}$ choose a marked start of $k$ vertices across all widths, with weight $z^n$ per occurrence at width $n$. The probability that it survives a further $s$ steps is exactly $z^s$. As $z$ increases to the radius, the mass on finite sets of widths vanishes and the limiting tail is $e^{-hs}$. For a Salem number below two, $h=\log b$ by the expanding-interval lower bound and the word-box upper bound. This geometric law concerns a long run conditioned to have its first $k$ vertices, and is an Abel average across widths. It does not establish convergence of the unconditioned one-step proportion at one width for the fixed ordinary Salem source.
