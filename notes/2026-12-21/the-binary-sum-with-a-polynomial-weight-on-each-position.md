# The binary sum with a polynomial weight on each position

## Comparing one color with the entire word

Take a prime $p$ of bit length $n$, a multiplier $x$ of order at least $n$ modulo $p$, and $1\le m\le n$. Use positions $0,\ldots,m-1$ and write

~~~math
   S=\left\{\sum_{i\lt m}\epsilon_i x^i:\epsilon_i\in\{0,1\}\right\},
    \qquad
   S_c(\tau)=
      \left\{\sum_{i\ \mathrm{of\ color}\ c}\epsilon_i(i-\tau)x^i:
                                      \epsilon_i\in\{0,1\}\right\}.
~~~

All readings are in the same prime cycle. An equitable coloring assigns the positions to labeled colors with sizes differing by at most one.

**Theorem.** Uniform exponential growth is equivalent to the following inequality. For some fixed $q$ and all sufficiently large $m$, at every eligible input and every equitable $q$-coloring, some color $c$ satisfies

~~~math
                           |S_c(0)|\le |S| .                           \tag{1}
~~~

One can allow the choice of any $\tau\in\mathbb F_p$ on the left, or require the inequality only for at least half the equitable colorings. One can also replace both cardinalities by reciprocal collision probabilities for independent fair binary digits.

In fact if uniform growth fails there is one sequence with $m\to\infty$ such that for every fixed $q$, with probability tending to one for uniform equitable colorings,

~~~math
       \boxed{\displaystyle
          \min_{c,\tau}|S_c(\tau)|\ \ge\ |S|^{7/5-o(1)}.}               \tag{2}
~~~

Even the reciprocal of the largest atom of each weighted sum satisfies the same lower bound. Here uniform growth means that for some absolute $c_0>0$ all sufficiently large eligible inputs at $m=n$ have $|S|\ge e^{c_0 n}$. A proof of (1) for a fixed number of colors remains open.

Under uniform growth, splitting the full length into $\lceil n/m\rceil$ intervals gives $\ln|S|\ge c_0 m/2$. The [comparison between support and largest atom (1)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) bounds the reciprocal collision probability below by $\exp(c_0 m/192)$ as well. A smallest color has at most $m/q$ sites, so even its support is small enough for sufficiently large fixed $q$. The opposite direction will follow from (2).

## Projecting the binomial coordinates

Assume uniform growth fails. Use the same regular minimizing inputs, notation and blocks as in [the collision formula (5)](zeros-of-the-generating-polynomial-for-binary-collisions.md#collision-counts-across-gaps). Thus $r=\lfloor w/2\rfloor$ at the first prefix crossing, $Z=rF_n/n\to\infty$, and $A$ is a union of intervals of lengths at least $k^2 r$ in $[0,\lfloor Kr\rfloor)$ for fixed $k,K$. Write $g_i$ for the successive gaps. Use all sites in $A$, or retain one color per block, possibly different colors. Put independent fair bits $\epsilon_i$ on retained sites, with zeros elsewhere. Define

~~~math
       V_a(A)= Z\left(\frac{|A|}r+2a+1+
                     \sum_i\min(g_i/r,2a+1)\right)
                                \quad(0\le a\lt k).
~~~

For a polynomial $b$ over $\mathbb F_p$ let $X_b=\sum_i\epsilon_i b(i)x^i$. For any collection $b_1,\ldots,b_h$ of degrees below $k$, form a basis of their span of distinct degrees by elimination of leading terms. Denote its set of degrees by $D$. Then

~~~math
     \boxed{\displaystyle
      -\ln\max_y\Pr\big((X_{b_1},\ldots,X_{b_h})=y\big)
                    \ge\sum_{a\in D}V_a(A)-o(Z).}                  \tag{3}
~~~

This holds simultaneously for **all** choices of coefficients in the prime field. It is deterministic for full blocks. For independent uniform colors it holds with probability tending to one, simultaneously over the allowed intervals and color choices. The probabilities in (3) are conditional on the chosen coloring. The same assertion holds for uniform equitable colorings of the entire range.

Indeed write

~~~math
        J_a=\sum_i\epsilon_i\binom ia x^{i-a}\quad(0\le a\lt k).
~~~

The negative log of the largest atom of the entire vector is $\sum_{a<k}V_a(A)+o(Z)$ by the cited formula. The [gap theorem (1)](the-cost-of-each-gap-in-colored-binary-sums-and-their-derivatives.md#the-finite-prediction) gives $\sum_{a<b}V_a(A)+o(Z)$ for the log support of its first $b$ coordinates. The latter upper bound holds also for any fixed bounded digit alphabet. In fact the upper bound for several blocks uses the [injection at the boundaries](the-cost-of-each-gap-in-colored-binary-sums-and-their-derivatives.md#joining-several-blocks), which adds digits of magnitude at most two to the initial alphabet. The single-block upper bound there allows any such fixed enlargement.

At fixed $J_0,\ldots,J_{a-1}$ there are at most $\exp(V_a(A)+o(Z))$ possibilities for $J_a$. To see this add to the fiber one binary lift of each attainable lower vector in the full blocks. The sums in the first $a+1$ coordinates are all distinct since the known lower vector recovers the added lift. Apply the enlarged upper estimate for $a+1$ coordinates and the full-block lower estimate for $a$.

Since $p>k$ eventually, the polynomials $\binom ia$ of degrees $a<k$ give a basis, and their readings are $x^a J_a$. Fixing the prescribed polynomial readings thus fixes each $J_a$ for $a\in D$ once preceding coordinates are known. The fiber of the resulting projection contains at most $\exp(\sum_{a\notin D}V_a(A)+o(Z))$ attainable vectors, with $0\le a<k$ in the sum. Multiplication by the largest joint atom proves (3). This deterministic step avoids any union bound over coefficients.

For equitability use the bounded differences estimate in [the single-block argument](the-cost-of-each-gap-in-colored-binary-sums-and-their-derivatives.md#bounds-for-a-single-block-and-a-single-layer), applied to the negative log peak as in the collision formula. At each fixed error tolerance $\epsilon Z$, the failure probability after the interval union bound is at most $O_{k,q,K}(r^2)\exp(-c_{\epsilon,K} Z^2/r)$ with $Z^2/r\gg r/(\ln r)^6$. Equitability has probability at least $(1+\lfloor Kr\rfloor)^{-q}$, since a balanced count vector maximizes the multinomial coefficient and there are at most $(1+\lfloor Kr\rfloor)^q$ count vectors. Conditioning therefore preserves convergence in probability at each fixed tolerance.

For (2) use $k=2$, $K=4$, $A=[0,4r)$ and one color. For every $\tau$, degree one contributes $7Z$ in (3). The full ordinary word has log support $5Z+o(Z)$. This proves (2) and the theorem.

## Exact rates for single weighted sums at the degree bound

Suppose along these regular inputs we also have

~~~math
        \frac{F_n}n\left(\frac{\ln n}{\ln\ln n}\right)^3
                           \le\frac94+o(1).                           \tag{4}
~~~

For every fixed nonzero integer polynomial $b$ of degree $a<k$, the log support, negative log peak and all nonnegative Rényi entropies of $X_b$ then equal

~~~math
                            V_a(A)+o(Z).                              \tag{5}
~~~

This includes the conditional counts for retained colors. More generally the same conclusion holds for polynomials of exact degree $a$ over $\mathbb F_p$ whose values on the sites in $A$, after multiplication by a common nonzero scalar, have integer representatives of absolute value at most $r^{a+o(1)}$. For a family with this size estimate uniform, the conclusion is simultaneous. Also, if a basis with distinct degrees for the readings in (3) satisfies the size hypothesis at each degree, the right side of (3) is sharp up to $o(Z)$ by multiplying the individual support bounds.

For the proof take the unit $\alpha$ reducing to $x$, with minimal polynomial $P$, degree $d$ and log measure $H$ from [the first prefix estimate (14)](the-first-binary-prefix-at-three-halves-of-the-final-rate.md#the-correction-in-the-original-count-at-the-degree-bound). Its hypothesis follows from (4) since the negative log peak is at most $F_n$. That estimate gives

~~~math
             Z\sim rH\sim\tfrac12 d\ln d,\qquad
             \ln r\sim\ln d,\qquad d\ln(2r/d)=o(Z).
~~~

Indeed $2r\sim d\ln d/H$ and $\ln(1/H)=O(\ln\ln d)$ by the degree bound.

Split the blocks at gaps exceeding $(2a+1)r$. Enclose each resulting group of blocks in its smallest interval of length $t$, so $k^2r\le t\le Kr$. Translate its positions to start at zero, discarding a common factor of $x$ raised to the starting exponent. The count from this group is bounded above by the number of sums on the whole interval at $\alpha$ with arbitrary integer digits of magnitude at most $B=r^{a+o(1)}$, chosen at least one. Reduction can only decrease that number.

By [projection of the digit cube](ordinary-binary-sums-at-the-scalar-maximum-without-a-next-degree-hypothesis.md#the-binary-peak), its logarithm is at most

~~~math
              f_P(t-d)+d\ln(2B+1)+\tfrac12\ln\binom td ,
~~~

where $f_P(v)$ is the log volume of the first $v$ coefficient shifts of $P$. Indeed adding the fundamental cell of the first $d$ projected coordinates enlarges the cube to side $2B+1$, and the projection has volume at most $(2B+1)^d\binom td^{1/2}$. The [embedding determinant bound (3)](a-logarithmic-number-of-extra-derivatives-from-scalar-observations.md#the-cost-of-the-finite-window-is-logarithmic-per-position) gives $f_P(t-d)\le (t-1)H+(d/2)\ln t$. Thus this group costs at most

~~~math
          tH+\tfrac12d\ln r+a d\ln r+o(Z)
               =\left(t/r+2a+1\right)Z+o(Z).
~~~

Each gap inside a group costs its length times $Z/r$, while each gap separating groups adds $(2a+1)Z$. Summing gives exactly the upper bound in (5). Use (3) for the lower bound. For example, at the inputs of (4), $|S_c(\tau)|=|S|^{7/5+o(1)}$ at length $4r$ simultaneously for integers $|\tau|\le r$ and all colors with probability tending to one. Existence of a sequence satisfying (4) remains open.
