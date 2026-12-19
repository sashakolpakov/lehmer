# Joint binary sums and an exponential interval of powers at one prime

If uniform growth fails, at **every sufficiently large** $n=2^k$ there is a slow multiplier $y$ at an $n$-bit prime for which all powers from about $1/u$ to $2^{n/3}$ have exponential binary growth. Here $u$ is the log count per site at $y$ itself. At larger strides, distinct words with the same sum must differ on more than one position in twenty-five. All the estimates below hold together at one prime, and the [summable error comparisons](absolute-errors-in-comparing-the-overlap-price-to-the-original-binary-minimum.md#two-constrained-minima-per-width) survive imposing them before minimizing.

## A restriction on the finite search

Use $n=2^k$, primes $p$ of $n$ bits and $y$ of order at least $n$. Write

~~~math
      m=\lfloor\sqrt k\rfloor,\quad \epsilon=2^{-m},\quad
      Q=\lfloor 2^{n/3}\rfloor,\quad c=1/256 .
~~~

For each nonempty $`I\subseteq\{1,\ldots,Q\}`$ put $W(I)=\sum_{q\in I}q$ and, for $1\le w\le n$, use the **same** binary word at every power,

~~~math
        Z_w(I)=\left(\sum_{j=0}^{w-1}b_j y^{qj}\right)_{q\in I},
          \qquad S_w(I)=\ln|\mathop{\mathrm{supp}} Z_w(I)|,
          \qquad u=S_n(\{1\})/n.
~~~

Let $C_w(I)$ be the probability of equal tuples for two independent uniform words. Impose the following conditions for every $I,w$,

~~~math
 \boxed{\begin{aligned}
  S_w(I)&\ge w\min\{(1-\epsilon) u W(I),c\},
  \\ uW(I)\le c\quad&\Longrightarrow\quad S_w(I)\le wuW(I)+n\epsilon .
 \end{aligned}}                                                       \tag{1}
~~~

Thus whenever $c/((1-\epsilon)u)\le q\le Q$ one needs at least $e^{cw}$ ordinary sums at $y^q$ for every length through $n$. Also impose, with $`q_*=\max I`$,

~~~math
 \boxed{\displaystyle
   (1-\epsilon)u W(I)>\tfrac12\ln w
        \quad\Longrightarrow\quad
       C_w(I)\le 2^{-w}
          +2^{-n}\exp(n\epsilon)\,q_*^2 .}                           \tag{2}
~~~

For example, if $`q_*\le 2^{n/3}`$ and the left side of (2) holds, the log count is at least $\min(w\ln2,n\ln2/3-n\epsilon)-\ln2$. Under the same premise, at $w=n$ and $`\ln q_*=o(n)`$ the count is $2^{n-o(n)}$. The test (2) allows every set of powers at once, without fixing its cardinality.

There is a further condition on **every single sparse relation**. For a nonzero signed polynomial $F(T)=\sum_{i=0}^{n-1} a_i T^i$ with $`a_i\in\{-1,0,1\}`$ write $s$ for its number of nonzero coefficients. Require

~~~math
      \boxed{\displaystyle
       s\le n/25\quad\Longrightarrow\quad
          (1-\epsilon)u
             \sum_{\substack{1\le q\le Q\\ F(y^q)=0}} q
                  \le \tfrac12\ln s .}                               \tag{S}
~~~

In particular, for every $q$ from $\lfloor\ln n/(2(1-\epsilon)u)\rfloor+1$ through $Q$, the readings at $y^q$ are injective on **every** choice of at most $\lfloor n/25\rfloor$ of the $n$ positions. Thus an arbitrary pair of different words giving the same sum at that stride must differ at more than $n/25$ positions.

**Theorem.** If uniform growth fails then at each sufficiently large $k$ there are $2^{n-o(n)}$ different primes with pairs satisfying (1), (2) and (S) at rates tending uniformly to zero, with maximum log overlap at most $2^{k-2m}$. They can also be required to have order greater than $Q$.

In the [two-minimum test (1)](absolute-errors-in-comparing-the-overlap-price-to-the-original-binary-minimum.md#two-constrained-minima-per-width) restrict both searches to pairs of order greater than $Q$ satisfying (1), (2) and (S). This changes the prices by an absolutely summable error with tail $O((\ln N)^2/\sqrt N)$ and preserves the sharp cutoff and Abel estimates, with a possibly different additive constant. In particular one may seek a proof of uniform growth on this restricted family alone. It would suffice to rule out arbitrarily slow $y$ with (1), (2) and (S), even if the overlap condition is retained.

## The trial unit

Write $h_i$ for the minimum positive log Mahler measure through unit degree $2^i$. Take an integer $x$ between $k-2m$ and $k-m+1$ inclusive and put $l=\lceil9\log_2 k\rceil$. Suppose $H=h_{x-l}$ is below a fixed sufficiently small cap $\tau<c/4$. Among units attaining $H$ choose a unit $\beta$ of least degree $d$. In particular

~~~math
        d\le 2^x/k^9\le 2n\epsilon/k^9,\qquad H\gg k^{-3}
                                                                         \tag{3}
~~~

by the [degree bound](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#the-exact-series-and-its-error).

Every positive power generates the same field. Indeed if $\mathbb Q(\beta^q)$ is smaller, the relative norm of $\beta$ to that field is a nontorsion unit of log measure at most $H$ and smaller degree. The log bound follows by grouping embeddings. For nontorsion, the $q$-th power of the norm is a positive power of $\beta^q$. Consequently $\ln M(\beta^q)=qH$, and the minimal polynomials $P_q$ for distinct positive $q$ are pairwise coprime by their different measures.

The [degree-one prime argument](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#the-prime-count-with-changing-field-and-modulus) with trivial extension gives a set $\mathcal P$ of $n$-bit primes with a specified reduction $\beta\mapsto y$ of order greater than $Q$ and

~~~math
                         |\mathcal P|\ge 2^n\exp(-o(n\epsilon)).       \tag{4}
~~~

For clarity about the error, the field discriminant has log at most $d\ln d+2dH$. Thus the parameter $\ln Q_0$ of the cited prime argument is $O(d\ln(2d))=o(n\epsilon)$. In the subtractive exceptional-zero case the retained fraction $1-(2^n)^{\sigma-1}$ is at least $\exp(-O(1+\ln Q_0))$ by the zero bound there. The prime-counting factors polynomial in $n,d$ also cost $\exp(o(n\epsilon))$. Removing higher-degree primes costs $O(d2^{n/2})$ prime ideals, and the rational primes dividing the nonzero norms of $\beta^j-1$ through $j=Q$ number $O(dQ+HQ^2)$ by summing log norms. Both removals are negligible in (4).


Every nonzero binary difference at $\beta$ through $2n$ has log absolute norm at most $d\ln(2n)+2nH<\ln p$. Thus all primes in (4) give the native partition through both blocks. The [two-block trial bounds](the-cost-of-halving-a-maximum-overlap-and-of-splitting-even-and-odd-positions.md#how-low-the-constrained-minima-can-go) imply

~~~math
        H\le u\le H+d\ln(2n)/n,\qquad
        H\ge(1-\epsilon)u,\qquad M_n(y)\le 2d\ln(4n)\le2^x.           \tag{5}
~~~

Here $M_n$ is the log of the maximum number of decompositions of a total $a+y^n b$ into two block values, counting each ordered pair of block values once and allowing $a=b$. The second inequality follows from (3).

## Small total weight and intermediate powers

First consider the algebraic readings with $\beta$ in place of $y$. For $W(I)H\le2c$ their log count is at least $wW(I)H$. To see this, take the multiplication map by the inverses of the expanding roots of $\prod_{q\in I}P_q$, in real coordinates, and the vector of ones in the conjugate coordinates. This is a cyclic vector by Vandermonde since all roots are distinct. The determinant in absolute value is $\exp(-W(I)H)\ge\sqrt{48/49}$. By the [binary self-affine estimate (1) and the volume proof of (8)](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md) the sign attractor has positive volume. Counting translates of its image under the $w$-th iterate gives the asserted lower bound. Equality on the expanding roots is exactly equality in all the algebraic readings, by irreducibility and the existence of an expanding root for each factor. Reversal of the word and the affine change between signs and bits preserve the count.

Whenever $qH\le2c$ the partition on the first $n$ sites at $\beta^q$ survives every reduction in (4), since the log norm of a nonzero difference is at most $d\ln n+2cn<\ln p$. If all members of $I$ satisfy $qH\le c$ and the total exceeds $c$, keep a sublist whose total log measure first crosses $c$, hence is at most $2c$. This proves the lower bound of (1) for lists with $\max_{q\in I}qH\le c$. For $uW(I)\le c$ the embedding box upper bound summed over the coordinates gives

~~~math
      S_w(I)\le wW(I)H+|I|d\ln(2n)
                       \le wW(I)u+n\epsilon
~~~

because $|I|\le c/H=O(k^3)$ by (3).

Next take $q\le k^6$ with $qH>c$. At the unit the [single power lower bound (10)](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power) gives at least $e^{cw}$ values for every $w\le n$. For each $q,w$ keep one word for each of $\lceil e^{cw}\rceil$ distinct values. A pair of unequal values can merge only at primes dividing a nonzero norm whose log is at most

~~~math
                    d\ln(2n)+nqH .
~~~

Thus for these choices over all $q,w$ the number of primes to discard is at most $e^{2cn}$ times a polynomial in $n$, negligible in (4). This proves the lower estimate for lists containing any such $q$.

## Counting only the extra collisions

At the unit, when $W(I)H>\tfrac12\ln w$ all $2^w$ readings are distinct. Otherwise a nonzero difference polynomial is divisible by the product of the $P_q$, so its log measure is at least $W(I)H$, whereas Jensen and Parseval give at most $\tfrac12\ln w$.

For each $I\subseteq[1,k^6]$ satisfying this strict inequality and each $w\le n$, sum over $p\in\mathcal P$ the probability that two different words become equal as tuples. For each pair one algebraic coordinate is different, and its log absolute norm is at most $d\ln(2n)+nk^6H$. The number of possible primes for this pair is therefore at most a polynomial in $n$. Average over the pairs. This proves

~~~math
             \sum_{p\in\mathcal P} (C_w(I)-2^{-w})
                              \le \mathop{\mathrm{poly}}(n).
~~~

The diagonal term is removed **before** averaging. The sum of these bounds over $I,w$ is $\exp(o(n\epsilon))$ since $k^6=o(n\epsilon)$. By Markov's inequality at most $2^n\exp(-n\epsilon+o(n\epsilon))$ primes violate (2) for any of these lists. By (5) the premise in (2) implies the strict inequality used here.

For each $k^6<q\le Q$ we have $qH>\tfrac12\ln n$ by (3). Apply the same argument to the singleton $`\{q\}`$ with log norm bound $d\ln(2n)+nqH$. This time the sum of the off-diagonal probabilities is at most $Cq$ for each $q,w$, dividing the log norm by $(n-1)\ln2$. The number of primes failing (2) for at least one of the singletons is bounded by

~~~math
       Cn\,2^n\exp(-n\epsilon)\sum_{q\le Q}\frac1q
                         = 2^n\exp(-n\epsilon+o(n\epsilon)).
~~~

A list containing such a power has collision probability no larger than at its largest member, so this suffices for all the remaining lists. Since $2^{-n}e^{n\epsilon}Q^2\le e^{-n/5}$ eventually, the bound $2^{-w}+e^{-n/5}\le e^{-cw}$ holds uniformly for $1\le w\le n$ when $n$ is large. The log support dominates minus log collision probability. This proves the remaining lower bound of (1).

All discarded prime sets together are negligible compared with (4). We have proved the simultaneous assertions, and under failure $h_{k-2m-l}\to0$, so (5) with $x=k-2m$ gives the claimed slow examples.


## One sparse polynomial tested at all powers

There are at most $\exp(n/5)$ signed polynomials to test in (S). In fact weighting a term with $s$ nonzero coefficients by $48^{-s}$ gives

~~~math
         \sum_{0\le s\le n/25}\binom ns 2^s
              \le 48^{n/25}(1+2/48)^n\le e^{n/5}.
~~~

For each nonzero one of these polynomials discard every prime in (4) at which any of its **nonzero** algebraic values $F(\beta^q)$, $1\le q\le Q$, reduces to zero. The number of rational primes to discard is at most

~~~math
      e^{n/5}\sum_{q\le Q}\frac{d\ln(2n)+nqH}{(n-1)\ln2}
                          \ll e^{n/5} Q^2.
~~~

This is negligible compared to (4) since $1/5<(\ln 2)/3$. At every remaining prime, for each such $F$ the algebraic and modular zero sets among these powers agree exactly. The product of the corresponding $P_q$ divides $F$ over the integers. Its log measure is $H\sum q$ over the zero set. Jensen and Parseval bound the log measure of $F$ by $\tfrac12\ln s$, proving (S) by (5).

This gives a sufficient condition using just one signed relation. For example it would suffice at each sufficiently large $k$ to show that every pair with sufficiently small $u$ and $M_n(y)\le 2^{k-2m}$ admits some return on at most $n/25$ positions at some stride between $k^6$ and $Q$. Indeed $u\gg k^{-3}$ by the all-prime bound, so (S) precludes any such return. The positions need not be consecutive.

## Keeping both finite prices

Let $\widetilde W_k(x)$ be the constrained minimum with these extra tests and the order condition, capped at $\tau$ as in the original experiment. Put $\widetilde L_k(x)=\ln(\tau/\widetilde W_k(x))$. In the indicated range $k-2m\le x\le k-m+1$, equation (5) and (3) above give

~~~math
 G_{x-l}-O(k^{-4})\le\widetilde L_k(x)\le L_k(x)\le G_{x+b},
      \qquad G_j=\ln\frac{\tau}{\min(\tau,h_j)} .
~~~

If $h_{x-l}\ge\tau$ the first inequality holds from the cap. The last one is [comparison (7)](absolute-errors-in-comparing-the-overlap-price-to-the-original-binary-minimum.md#a-common-comparison-by-degree). Thus the upper bound on the difference is a sum of log drops in a window of length $O(\ln k)$ plus $O(k^{-4})$.

For each of the endpoints $x=k-m+1,k-2m+1$ of the price in (1) of that note, each integer is used only a bounded number of times. In a dyadic block $N\le k\le 2N$ the sum of the differences at each endpoint is $O((\ln N)^2)$ by monotonicity and $G_{3N}=O(\ln N)$. Dividing by $m\asymp\sqrt N$ and summing dyadic blocks proves the asserted tail estimate. The sharp cutoff and Abel conclusions follow by the same summation as for [equations (3)–(4)](absolute-errors-in-comparing-the-overlap-price-to-the-original-binary-minimum.md#the-average-price-and-its-abel-sum).

This last argument concerns the two endpoint minima. It uses no assumption that the extra tests survive a change of prime for an arbitrary winner. Proving a positive lower bound on the rate in this restricted search is open.
