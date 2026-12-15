# Near-unique sums and products on long prime power windows

Let $n=\lceil\log_2p\rceil$, let $x$ have order at least $n$ in $\mathbb F_p^\times$, and let $S$ be the set of ordinary subset sums of its first $n$ powers. Write $Y=|S|$, $D=S-S$ and $g=(\log Y)/n$.

Fix an integer $h\ge2$, $L\ge1$ and $0<\eta<1$. If there are eligible inputs of arbitrarily small rate $g$, then arbitrarily small rates occur with **all** the following properties on a positive proportion of primes in every sufficiently large dyadic interval. The proportion and onset may depend on the chosen rate ceiling, $h,L,\eta$. In particular a uniform positive bound for $g$ on these inputs at a density-one set of primes would prove the unrestricted bound.

* For every $1\le t\le Lp^{1/(h+1)}$, at least a $1-\eta$ proportion of the unordered $h$-term sums from $1,x,\ldots,x^{t-1}$ have a unique index multiset. The proportion refers to multisets, and repetition is allowed. The same holds for products from $1-x^i$, $1\le i\le t$. Both signs $0<|i|\le t$ can be included in the product family with exceptional proportion at most $\eta+O_h(1/t)$ for every $h$.
* For $h\le t\le L(p/|D|)^{1/(h+1)}$ take all $h$-element subsets $I$ of the exponent interval $[2n,2n+t)$. For at least a $1-\eta$ proportion of them, the set $S+\sum_{i\in I}x^i$ is disjoint from the corresponding sets for **every other** $I$ at that width. In particular the first block together with $h$ additional ordinary bits has at least $(1-\eta)Y\binom th$ distinct endpoints when exactly $h$ of the additional $t$ bits are used.
* For $h\le t\le L(p/Y^2)^{1/(h+1)}$, the same disjointness assertion holds for the multiplicative dilates $`(S\setminus\{0\})\prod_{i\in I}(1-x^i)`$.

These conclusions may be combined with the exact additive and multiplicative Sidon conditions on shorter windows and order greater than $L\sqrt p$. For example pair sums and pair products can have an arbitrarily small proportion of collisions throughout windows of length $Lp^{1/3}$, while on the original $n$ binary sites the uniform exponential lower bound remains open. [Exact Sidon conditions, sparse-free source and root-weighted prime count](additive-and-multiplicative-sidon-conditions-on-long-power-windows.md)

## Counting the proportion of colliding multisets at all widths

Under failure, fix a power-stable algebraic unit $\beta$ of arbitrarily small positive $H=\log M(\beta)$, avoiding all nonzero Laurent polynomials with at most $2^{2h+2}$ sites and coefficients of magnitude at most $2^{2h+2}$. Write $d=\deg\beta$. At scalar reductions in $X<p\le2X$, the total weight $\log p$ of the prime–root pairs is $(1+o_\beta(1))X$. For a nonzero algebraic integer $W(\beta)$ coming from a word of span $u$ and coefficient one-norm $b$, the total weight of pairs where it reduces to zero is at most $d\log b+uH$. A Laurent monomial factor has unit norm. At sufficiently large scalar reductions $g\le H+o_\beta(1)$ by the native embedding-box count. The source is fixed before $X$ grows. [Source selection, norm bound and transfer of the rate](additive-and-multiplicative-sidon-conditions-on-long-power-windows.md#selecting-the-source-before-the-prime)

For each width $m$ count ordered pairs of different $h$-multisets giving the same reading. In the additive and positive product tests every difference is a nonzero Laurent polynomial by uniqueness of the formal readings. For products with positive indices, after cancelling common factors the lowest remaining exponent has coefficient equal to minus its multiplicity on the side where it occurs. Sparse avoidance gives a nonzero value at $\beta$. For either test the sum of these collision counts over scalar pairs with their weights, divided by $X$, is

~~~math
          O_h\!\left(\frac{m^{2h}}X(d+mH)\right).
~~~

For the signed product test, initially count just collisions between formally different products. Every remaining collision between different multisets fixes the list of absolute exponents and the sum of the magnitudes of the negative exponents. There are only $O_h(1)$ alternative signs and permutations per list. A partner with a different signed multiset imposes at least one nontrivial linear equation on the $h$ magnitudes, since the negative-index sums agree. Thus the total number of these formal pairs is $O_h(m^{h-1})$. The order bound keeps the translated powers nonzero. [Classification of the signed identities](additive-and-multiplicative-sidon-conditions-on-long-power-windows.md#which-signed-product-identities-survive)

Take dyadic $m$ through the first dyadic integer at least $L(2X)^{1/(h+1)}$. Divide each collision count by $m^h$ and sum over these widths. The geometric series gives mean at most $O_{h,L}(H)+o_\beta(1)$ for the nonformal pairs. Every $t$ lies between $m/2$ and $m$ at one such width. The collision count is nondecreasing and the number of multisets at $t$ is at least $t^h/h!$. The normalized dyadic sum thus bounds the exceptional proportion at every $t$ up to a constant depending on $h$. Markov's inequality makes it at most $\eta$ except on a fraction $O_{h,L}(H/\eta)+o_\beta(1)$ of the total weight. Add the formal pairs for the signed conclusion. This also bounds the total number of colliding pairs, including when one value has many representations.

## Moving the whole original binary block

For the rest of the proof $n$ takes at most two values in a prime dyad. For each such width form the native set $S_\beta$ and its difference set $D_\beta$. The reduction map is injective on $D_\beta$ for all sufficiently large reducing primes. Indeed, a difference between its entries comes from a polynomial of width $n$ and coefficient magnitudes at most two. Its nonzero norm would be bounded by $(2n)^d e^{(n-1)H}<p$ for fixed $H<\log2$. Consequently $|D_\beta|=|D|$ and $|S_\beta|=Y$. We may use these fixed native cardinalities before sieving the primes of that width.

For two different $h$-subsets $I,J$ of $[2n,2n+m)$ and $z\in D_\beta$, the native quantity

~~~math
                  z+\sum_{i\in I}\beta^i-\sum_{i\in J}\beta^i
~~~

is nonzero once $n$ is large. The high part alone is nonzero by sparse avoidance. Represent the low part by a signed word on the first $n$ sites. If both parts are nonzero and cancel, write the sum as $U+X^{2n}V$ with $\deg U<n$. At each expanding conjugate $\gamma$, cancellation gives $|V(\gamma)|\le n|\gamma|^{-n}$, and at every other conjugate the high coefficients give $|V(\gamma)|\le2h$. The nonzero integral norm of $V(\beta)$ would be at most $(n+2h)^d e^{-nH}<1$ for large $n$. This is the gap argument for a lacunary multiple. [Gap estimate for a split word](a-finite-sparse-multiple-test-for-the-determinant-degree-series.md#why-there-is-a-last-exponent-to-test-at-each-degree)

For multiplicative dilates choose nonzero $u,v\in S_\beta$ and use the difference

~~~math
           u\prod_{i\in I}(1-\beta^i)-v\prod_{i\in J}(1-\beta^i).
~~~

When $u=v$ the two products differ at $\beta$ by sparse avoidance. For $u\ne v$, represent them by native binary words of width $n$ and expand the difference. Its low block represents $u-v\ne0$, and every other term starts at or above $2n$. The coefficient cost of the entire polynomial is at most $2^{h+1}n$. The same norm argument rules out cancellation across this gap for large $n$.

To count additive overlaps we therefore charge $B=|D_\beta|$ low-block possibilities for each $I,J$. For multiplicative overlaps we charge $B=Y^2$. In both counts the candidate words have coefficient cost $O_h(n)$ and span $O_h(n+m)$. The mean number of these collisions divided by $m^h$ is at most

~~~math
       O_h\!\left(\frac{B m^h}{X}
               \big(d\log(2n)+nH+mH\big)\right).
~~~

Use dyadic widths through the first power of two at least $L(2X/B)^{1/(h+1)}$, separately at the two possible values of $n$. The term involving $mH$ sums to $O_{h,L}(H)$. The other terms sum to $o_\beta(1)$ since $B\le Y^2\le \exp(2nH+O_\beta(\log n))$ by the embedding-box bound, and we take $H<(\log2)/4$. For $t\ge h$ the number of $h$-subsets of $t$ sites is at least a positive $h$-dependent constant times $t^h$. Every non-disjoint translate or dilate is witnessed by one of the counted collisions. The dyadic argument now proves the second and third assertions. At small enough $H$ the exceptional weights here and for the pure tests leave a positive fraction after also excluding the failures of the stricter short-window Sidon and order tests by their norm sieve. Each prime contributes at most $d\log(2X)$ to the weight, giving the claimed positive proportion in each dyad.

The disjoint translates retain information about the original random endpoint as well. Choose a uniform $h$-subset $I$ in the stated interval and, independently, any random $U$ supported on $S$. Put $Z=U+\sum_{i\in I}x^i$. On every disjoint translate the output $Z$ determines both $I$ and $U$, and $Z$ determines whether it lies on such a translate. Conditional on the complementary event the marginal distribution of $U$ is unchanged, by independence. Thus the conditional Shannon entropy satisfies $\mathcal H(U\mid Z)\le\eta\mathcal H(U)$, including for $U$ formed with the original fair binary digits. Also $\mathcal H(Z)\ge\mathcal H(U)+(1-\eta)\log\binom th$, since $\mathcal H(I\mid Z)\le\eta\log\binom th$ and $U$ is recovered from $Z,I$.

## Moments on the longer power list

There is a Fourier consequence at those same scalar reductions. Given uniform $\xi\in\mathbb F_p$, put $Z=t^{-1/2}\sum_{i<t}\exp(2\pi\mathrm i\xi x^i/p)$, summing from $i=0$. On the multiplicative side take a uniform character $\chi$ of $\mathbb F_p^\times$ and $Z=t^{-1/2}\sum_{i=1}^t\chi(1-x^i)$. Simultaneously for $1\le t\le Lp^{1/(h+1)}$ and all nonnegative $r,s$ with $r+s\le2h$, the reductions can be chosen so that in each model

~~~math
    \left|\mathbb E[Z^r\overline Z^{\,s}]-\mathbf1_{r=s}r!\right|
                       \le \eta+O_h(1/t).
~~~

These are the mixed moments of a standard complex Gaussian up to the prescribed order. For $r+s>0$, character orthogonality counts ordered representations. Different readings at arities $r,s$ give nonzero native differences unless the multisets coincide. Different arities cannot give a formal product identity since the orders of vanishing at one differ. There are $O_h(m^{r+s})$ possible nonformal pairs at width $m$. Normalize the norm sieve by $m^{(r+s)/2}$ now. The largest power of $m$ in the mean estimate is $(r+s)/2+1\le h+1$, so summing over dyadic widths again costs $O_{h,L}(H)+o_\beta(1)$. Markov's inequality covers the finite set of mixed moments along with the preceding tests. For $r=s$ equal multisets contribute $r!t^r+O_h(t^{r-1})$ ordered pairs, by separating tuples with a repeated index. At $r=s=0$ the identity is exact. These bounds concern moments of fixed order as the prime grows. They leave the exponential count of ordinary binary sums at the shorter window unsettled.

For a finite check with $p=100003$, $x=3$ and $h=2$, the longer window has $t=46$ at $L=1$. Of the 1081 unordered pairs with repetitions, 1061 have a uniquely represented sum and 1071 have a uniquely represented positive-index product. At $h=3$ the window has $t=17$, and 957 of the 969 multisets give unique sums and 957 give unique positive-index products. These counts enumerate the multiset readings modulo $p$ and count the fibers of size one. Both windows have actual collisions.
