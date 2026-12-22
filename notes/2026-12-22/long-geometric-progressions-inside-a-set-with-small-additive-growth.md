# Long geometric progressions inside a set with small additive growth

## A sufficient statement using two set operations

Here is a single open estimate. Use natural logarithms. For $`A\subseteq\mathbb F_p`$ of size $M$ write

~~~math
  A+A=\{a+b:a,b\in A\},\qquad
  T_x(A,m)=\{a\in A:x^i a\in A\text{ for }0\le i\le m\}.
~~~

**Proposed estimate.** There are constants $C>0$, $`0<\epsilon<1`$ and $`M_0\ge2`$ such that on a density-one set of primes $p$, for all sufficiently large such $p$, every $x$ of order greater than $\sqrt p$ and every $A=-A$ containing zero with $`M_0\le M\le\ln p`$ satisfy

~~~math
       |A+A|\le M^{1+\epsilon}
          \quad\Longrightarrow\quad
       |T_x(A,\lceil C\ln M\rceil)|\le M^{1-\epsilon}.                \tag{1}
~~~

The direction of the orbit is immaterial. Reversing a progression gives a bijection of starting points for $x$ and $x^{-1}$. The cutoff $`M_0`$ is needed to keep the comparison away from bounded sets. The problem asks for **one** choice of the three constants.

**Theorem.** Estimate (1) suffices for a uniform positive exponential rate of distinct ordinary subset sums of the first $`\lceil\log_2p\rceil`$ powers, at every sufficiently large prime and every multiplier of order at least that length.

In fact the following much more restricted test suffices.

* Replace $\ln p$ by any prescribed upper bound $f(p)\to\infty$, however slowly.
* For any fixed integer $q\ge2$ and constant $`H_0\ge1`$, test only $`H_0\sqrt p<\mathrm{ord}_p(x)\le(p-1)/q`$.
* Test only sets of the form
  ~~~math
     A=(W-W)\cap x^n(W-W),\qquad
       W=\{0,1\}+\{0,x\}+\cdots+\{0,x^{n-1}\},
                           \qquad n=2^j .
  ~~~
  One may require $n\le f(p)$ and $n\ge K\ln M$ for any fixed $K$.
* Even replacing $A+A$ in the hypothesis by the larger set
  ~~~math
         r\left(\bigcup_{i=0}^{\lceil C\ln M\rceil}x^i A\right)
  ~~~
  works for any fixed integer $r\ge2$. Here $rU$ is the sum of $r$ copies of $U$.

All restrictions may be imposed together. The implication from (1) to the growth bound is proved below. We have no proof of (1), and do not need its converse.

## Obtaining finite sets before choosing the final prime

Suppose uniform positive growth fails. Use the [window theorem (1)–(3)](one-intersection-of-difference-sets-at-each-binary-width.md#a-finite-test-with-a-window-of-shifts). With the notation there, let $`x_0`$ be the chosen multiplier at the initial prime $`p_0`$ for $n=2^j$. We have

~~~math
      t=b_j\to0,\qquad L=\ln |B|\to\infty,\qquad L\ll nt=o(n).
~~~

Take $m=\lceil C L\rceil$ with $C$ fixed. Eventually $m$ is below the window length there and $r$ is below the allowed number of summands. Since the sets contain zero, the window estimate gives

~~~math
 \begin{aligned}
      \ln\left|r\left(\bigcup_{i=0}^m x_0^i B\right)\right|
                       &\le (1+o(1))L,
      \\ \ln|T_{x_0}(B,m)|&\ge(1-o(1))L .
 \end{aligned}                                                        \tag{2}
~~~

Indeed the second set has the size of $`\bigcap_{i=0}^m x_0^i B`$ by reversal. Both estimates hold for every sufficiently large $j$, with any choices of ties.

We explain how to preserve **all** equalities tested by (2). Let $G$ be the polynomial in [the construction at the initial prime](one-intersection-of-difference-sets-at-each-binary-width.md#a-bound-that-works-at-positive-limiting-rate). Choose a monic irreducible factor $P$ vanishing at $`x_0`$. This is possible by factorization, and the order requirement excludes roots of unity. We have $`d=\deg P<n`$ and $`0<h=\ln M(P)\le t`$. Let $\alpha$ be a complex root.

The finite sets and all the operations in (2) can be computed by forming lists and testing equality. Elements of the two difference sets defining $B$ use coefficients in $`\{-1,0,1\}`$ and positions below $2n$. Multiplication by a power up to $m$ just shifts this list. Even after summing $r$ entries, a comparison therefore uses an integer polynomial $F$ of degree below $3n$ and coefficient magnitudes at most $2r$. The nonzero norms in these tests satisfy

~~~math
       1\le |N_{\mathbb Q(\alpha)/\mathbb Q}(F(\alpha))|
                \le (6rn)^d e^{3nh}\lt p_0
~~~

eventually. The upper bound uses the triangle inequality at every embedding and the bit length $10n^2$ of $`p_0`$. A zero modulo $`p_0`$ requires divisibility of the norm by $`p_0`$, by the resultant identity. Conversely if $F(\alpha)=0$ then $P\mid F$ over the integers. Hence all equality tests have exactly their native outcomes. After fixing $j$ they have those same outcomes at every root of $P$ modulo every sufficiently large prime. This includes membership in the intersections, since these are decided by comparing the finite lists.

## Choosing the order and the final prime

Fix all the proposed constants, then take $j$ so large that (2) violates the proposed estimate, $`|B|\ge M_0`$, $n\ge K L$ and $`q\varphi(q)H_0^2 h<1/2`$. Keep this $j$ fixed from now on. The [fixed-field order argument (2)–(3)](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md#putting-roots-in-the-order-interval) places a root $x$ in the requested interval at a positive lower proportion of the primes in each sufficiently large interval $(X,2X]$.

For clarity take $`E=\mathbb Q(\alpha,\zeta_q,\alpha^{1/q})`$, of degree $e\le q\varphi(q)$ over $\mathbb Q(\alpha)$. The [prime ideal theorem](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/10.0_pp_168_198_The_Prime_Number_Theorem.pdf#page=27) gives total log weight $`X+o_E(X)`$ of degree-one primes in this interval. Indeed higher residue degrees contribute $`O_E(\sqrt X\ln X)`$. Away from finitely many primes each reduction has $q\mid p-1$ and $x$ a $`q`$th power, so its order divides $(p-1)/q$. At most $e$ primes give the same pair $(p,x)$, excluding primes dividing the index of $\mathbb Z[\alpha]$.

The log weight giving order at most $`H_0\sqrt p`$ is at most

~~~math
      e\sum_{i\le H_0\sqrt{2X}}
                   \ln|\mathrm{Res}(P,T^i-1)|
                  \le e H_0^2 h X+O_{E,H_0}(\sqrt X).
~~~

For the first inequality, each distinct root of order $i$ contributes one factor of $p$ to the nonzero resultant, by the nullity modulo $p$ of multiplication by $T^i-1$ in the power basis. For the second use $`|\mathrm{Res}(P,T^i-1)|\le2^d e^{ih}`$. This leaves positive weight proportional to $X$, and each rational prime contributes at most $[E:\mathbb Q]\ln(2X)$. Thus one can also impose any density-one restriction on the rational primes.

For all sufficiently large primes so obtained we have $`n,|B|\le f(p)`$, and the equalities above transfer (2) exactly to the corresponding set $A$ at $x$. This contradicts even the restricted estimate. The order of choices matters here. The positive proportion of primes may depend on the fixed experiment, and no uniform estimate in its degree has been used.
