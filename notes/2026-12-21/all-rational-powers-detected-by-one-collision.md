# All rational powers detected by one collision

## One bound on their least common multiple

Let $p$ be an $m$-bit prime. Use $y$ of order at least $m$ in $`\mathbb F_p^\times`$, and write

~~~math
 B=\sum_{i=0}^{m-1}\{0,y^i\},\qquad
          S=\ln|B|\le\rho m,\qquad D=(B-B)\setminus\{0\}.
~~~

Here $\rho>0$ is a sufficiently small absolute constant. Put $T=2^{\lfloor m/6\rfloor}$. For $2\le q\le T$ include $q$ in a set $\mathcal Q$ if there are an integer $`1\le j<q`$ coprime to $q$ and some $`z\in\mathbb F_p^\times`$ such that

~~~math
                 z^q=y^j,\qquad |B+zB|<|B|^2 .                      \tag{1}
~~~

The second test needs **only one collision** between distinct ordered pairs in $B^2$. It is equivalent to $z\in D/D$. Put $`Q_*=\mathop{\mathrm{lcm}}\mathcal Q`$, with empty lcm equal to one.

**Theorem.** Write $s=S/m$, $L=\ln(1/s)$, $\eta=(\ln L)/L$, and let $`h_m`$ be the minimum positive log measure of an algebraic unit through degree $m$. At every sufficiently large bit length, outside at most $2^{0.9m}$ primes, simultaneously for all such $y$,

~~~math
       \boxed{\displaystyle
               Q_*\le (1+O(\eta))\frac{S}{m h_m}
                       \ll s\left(\frac{\ln m}{\ln\ln m}\right)^3.}   \tag{2}
~~~

In particular, the **product** of all distinct primes dividing any of the denominators is bounded by the same expression. For primes $q\le T$ not dividing $`Q_*`$, every $x$ with $x^q=y$ gives exactly $`|B|^2`$ sums from **any two different rows** among $B,xB,\ldots,x^{q-1}B$. For composite $q\le T$ the same assertion holds for row differences $i$ whenever $q/\gcd(q,i)$ does not divide $`Q_*`$. Indeed dividing both rows by one row's multiplier gives slope $x^i$ for $`1\le i<q`$, and $(x^i)^{q/\gcd(q,i)}=y^{i/\gcd(q,i)}$.

The result tests all strides against a single sparse ordinary set, with neither a small-prefix hypothesis nor a separate doubling bound. The [short-prefix theorem](the-subgroup-of-colliding-binary-rows-and-an-abel-test.md) gives additional structure for each stride under a stronger hypothesis.

## The integer equations behind the bound

Strengthen the [integer labels on signed sums](a-single-integer-from-the-products-of-ordinary-signed-sums.md#a-question-about-a-multiplication-table). Keep $g(1)=0$ and require for every $`a_1,\ldots,a_4\in D`$ and all integers $`|n_i|\le T`$ that

~~~math
            \prod_{i=1}^4 a_i^{n_i}=1
                    \quad\Longrightarrow\quad
                         \sum_{i=1}^4 n_i g(a_i)=0.                  \tag{3}
~~~

Let $I^+$ be the nonnegative generator of possible $g(y)$. These equations include the previous product equations. Moreover a witness $z=a/b$ for (1) implies $q(g(a)-g(b))=j g(y)$ by taking exponents $q,-q,-j,0$. Therefore $q\mid g(y)$.

We show that all the additional equations lift simultaneously. Use the candidate list of units $\beta$ from [the signed-sum proof](a-single-integer-from-the-products-of-ordinary-signed-sums.md#all-signed-sums-at-once), of size at most $\exp((4\ln3+o(1))\rho m)$ for fixed $\rho$. The signed values in each field number at most $e^{5\rho m}$ and have absolute logarithmic height multiplied by the field degree at most $O(m\ln m)$ by the embedding bound there. Retain the deletions in that proof so that nonzero values correspond bijectively under reduction.

For each ordered four-tuple of nonzero signed values $`\alpha_i`$ in a given candidate field, consider every product $`W=\prod_i\alpha_i^{n_i}`$ with the indicated exponents. If $W\ne1$, the numerator ideal of $W-1$ has log norm at most

~~~math
               d h(W-1)\le d\ln2+\sum_i |n_i|\,d h(\alpha_i)
                                         \ll Tm\ln m.
~~~

Here $d$ denotes the degree of the candidate field. Discard the $m$-bit primes below its prime divisors. The number of additional primes discarded has log bounded by

~~~math
      (4\ln3+20)\rho m + 5\ln T+o(m).
~~~

Indeed four powers of $T$ count the exponent choices and the fifth bounds the prime divisors up to a logarithmic factor. This is strictly below $0.9m\ln2$ with a margin proportional to $m$ for sufficiently small $\rho$. The earlier deletions fit as well.

At every remaining prime a product in (3) lifts to one. Consequently the primitive integer coordinate in the [label construction (3)](a-single-integer-from-the-products-of-ordinary-signed-sums.md#integer-labels-at-every-prime) respects all the new equations, and has positive value $k$ on $y$. We have proved the simultaneous divisibilities

~~~math
                        Q_*\mid I^+,\qquad I(D,y)\mid I^+,\qquad
                        1\le I^+\mid k .
~~~

The bound on $k$ there and the [degree estimate (3)](the-second-term-in-the-fourth-root-bound.md) give (2).

## Which denominators can be missing

If uniform exponential growth fails, for each fixed $b\ge1$ a positive fraction of the primes at each sufficiently large length have an input at which

~~~math
        Q_*=I^+=I(D,y)=I(U,y)=b,\qquad
                      \mathcal Q=\{q\ge2:q\mid b\}.                  \tag{4}
~~~

Use the [simultaneous realization](a-single-integer-from-the-products-of-ordinary-signed-sums.md#realizing-the-same-integer-in-both-tables) with $y=x^b$. Its nonzero start $u$ gives $x^i=(x^iu)/u\in D/D$ for each $0\le i\le b$. In particular $x^{b/q}$ witnesses (1) for every divisor $q\ge2$ of $b$ with $j=1$.

The same deletion argument for (3) applies to that fixed unit $`\beta_0=\alpha^b`$ directly, since it meets the degree, height and binary support bounds defining the candidate list, or by counting just the one field. Indeed its log binary support is at most $\rho m$ eventually. Thus outside the deleted primes, the primitive coordinate of $\alpha$ gives $I^+\mid b$. This proves (4). No assumption about the identification of $`\beta_0`$ with the earlier choice of lift is needed.

Consequently any one of the following assertions would settle uniform exponential growth, on a density-one set of primes at each of even an unbounded sequence of bit lengths.

* $`Q_*`$ is bounded by an absolute constant for all inputs.
* Some fixed denominator $q\ge2$ is missing for all inputs, even if one tests only $j=1$.
* There is a fixed finite list of denominators $q\ge2$ such that at every input at least one of the listed denominators is absent.

For the last assertion take $b$ divisible by the entire list in (4). The converse for all three follows from (2) and a positive measure gap. The estimate (2) still allows a slowly growing list of simultaneous divisors.
