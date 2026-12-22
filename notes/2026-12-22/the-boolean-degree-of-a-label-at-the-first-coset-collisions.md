# The Boolean degree of a label at the first coset collisions

## A single vector in a rational span

Put $X=2^n$ and take an $n$-bit prime $p$, a multiplier $x$ of order at least $n$ and a prime $q\mid p-1$. Write

~~~math
 y(b)=\sum_{i=0}^{m-1}b_ix^i,\qquad
 Y_m=\{y(b):b\in\{0,1\}^m\},\qquad
 B_q=(\mathbb F_p^\times)^q,\qquad \ell=\ln q .
~~~

Label a word by the coset $`y(b)B_q`$ if $y(b)\ne0$, and by a separate symbol at zero. Write $b\sim c$ for equality of labels. Let $`h_k(b)`$ be the vector of squarefree monomials in $b$ of degrees $1$ through $k$. Let $`e_i`$ be the word with just bit $i$ set. Consider the test

~~~math
 \boxed{\displaystyle
 h_2(e_0)-h_2(e_1)\in
      \mathop{\mathrm{span}}_{\mathbb Q}\{h_2(b)-h_2(c):b\sim c\}.}        \tag{1}
~~~

Equivalently, every complex polynomial of degree at most two on the cube constant on each label takes equal values at $`e_0,e_1`$. This follows by duality since the matrix has integer entries.

**Growth from one vector.** Fix $`0<a<1/1000`$. Outside $O(X\exp(-(\ln n)^2))$ primes, simultaneously for $X^a\le q\le X^{1/1000}$, all the above $x$ and every integer $1\le C\le n$, we have

~~~math
 \boxed{\displaystyle
   \text{(1) at }m=Cn
    \quad\Longrightarrow\quad
     2C\ln|Y_n|\ge\ell-O\left(\frac n{\ln n}\right).}                 \tag{2}
~~~

Uniform exponential growth of the ordinary sums is equivalent to (1) holding for some fixed positive integer $C$ at arbitrarily large bit lengths, with the following quantifiers. Outside a vanishing fraction of the primes, if there is such a divisor $q$ of $p-1$, then **for each** $x$ of order at least $6n$ one can choose **some** such $q$ for which (1) holds at $m=Cn$.

We also prove a converse to the obstruction behind (2). When the number of distinct sums passes the scale $\sqrt q$, the span can change from missing this vector to having full rank. In a range where the fraction of cosets hit still tends to zero, even polynomials of much higher degree must be constant. This concerns functions on the original bits and counts each distinct sum once.

## A quantitative bound for a family of lifts

Use the [family of algebraic units and costs](all-intervals-of-power-cosets-from-additive-doubling.md#a-version-for-families-of-lifts). More explicitly, the list at $n$ consists of nontorsion algebraic units $\alpha$ of degree $d\le n$ and log Mahler measure $H\le\ln(2n)$, with

~~~math
       W=W(\alpha)\ge10(\ln n)^2,\qquad
       \max W=o(n),\qquad \sum_\alpha e^{-W}\le1 .
~~~

Take a degree-one reduction $x$ of $\alpha$ at $p$. An order condition is unnecessary here. Use any prime $q\mid p-1$ with $\sqrt n\le\ell\le(\ln X)/1000$. For $2\le m\le n^2$ let

~~~math
 \begin{aligned}
  Y&=\left\{\sum_{i\lt m}b_i\alpha^i:b_i\in\{0,1\}^m\right\},
  & A&=Y\setminus\{0\},\qquad N=|A|,\qquad S=\ln N,
  \\ E_\times(A)&=\#\{(a,b,c,d')\in A^4:ab=cd'\},
  & L&=\ln(E_\times(A)/N^2).
 \end{aligned}
~~~

Use widths with $N\le X^{1/10}$. All these sets reduce injectively after the [norm deletions](all-intervals-of-power-cosets-from-additive-doubling.md#reduction-and-multiplicative-energy). In fact those deletions ensure the bijection also whenever the **reduced** count of nonzero sums is at most $X^{1/10}$.

**Theorem.** Outside $O(X\exp(-(\ln n)^2))$ rational primes the following hold simultaneously, with a sufficiently large absolute $`C_0`$.

* If $`\ell-2S\ge C_0 W`$, then (1) fails.
* For $1\le k\le m$, put $T=k\ln(10m/k)$. If

~~~math
                       2S-\ell\ge L+C_0(W+T),                        \tag{3}
~~~

  then every complex polynomial of degree at most $k$ on the bits constant on each label is constant everywhere. Thus the span of the corresponding differences of $`h_k`$ has full dimension $`\sum_{i=1}^k\binom mi`$.

In fact let $f$ on the **distinct** values in $Y$ pull back to a polynomial of degree at most $k$ on the bits. Write $a\sim b$ on $Y$ for equal labels on reduction. Under (3) we have simultaneously for all such functions

~~~math
 \boxed{\displaystyle
 \frac{q}{2|Y|^2}\sum_{\substack{a,b\in A\\a\sim b}}|f(a)-f(b)|^2
                 \ge(1-e^{-W})\mathop{\mathrm{Var}}_Y f .}              \tag{4}
~~~

Here the pairs are ordered and the variance uses uniform measure on $Y$, including zero. Words with equal readings always have equal labels. Thus any polynomial constant on labels defines such a function and has zero variance by (4). The squarefree monomials together with the constant form a basis of functions on the cube, proving the rank assertion.

## A bound on point evaluation

For every function as in (4),

~~~math
  \|f\|_\infty\le
   \left(\sum_{i=0}^k\binom mi (1+\sqrt2)^i\right)\|f\|_{L^2(Y)}
       \le e^T\|f\|_{L^2(Y)}.                                        \tag{5}
~~~

Use the multilinear polynomial $g$ representing the pullback, reducing squares of bits to the bits themselves. For each $y\in Y$ choose one word $b=b(y)$ reading $y$. For any fixed word $c$ expand $g(c)$ at $b$. The term indexed by a subset $I$ of size at most $k$ is the mixed partial in $I$ times $`\prod_{i\in I}(c_i-b_i)`$. Its absolute value is at most $`\sum_{J\subseteq I}|g(b^J)|`$, where $b^J$ toggles the bits in $J$. Indeed the mixed partial is the alternating sum over that face up to an overall sign.

For fixed $J$, the map from $y$ to the reading of $b(y)^J$ has fibers of size at most $`2^{|J|}`$. The change in reading is one of that many signed sums on $J$. Averaging over $y$ and using Cauchy–Schwarz bounds the contribution of $J$ by $`2^{|J|/2}\|f\|_{L^2(Y)}`$. This proves the first inequality. For the second, insert the weights $z^i$ with $z=k/(m(1+\sqrt2))\le1$ and multiply the resulting binomial sum by $z^{-k}$.

## Two tests for ratios

Fix a unit, width and quotient prime. In $F=\mathbb Q(\alpha)$ compute multiplicative rank modulo roots of unity. Sample a uniform degree-one place of $`F(\mu_q)`$ over an $n$-bit prime after the norm and discriminant deletions, with $`\mu_q`$ denoting the $`q`$th roots of unity. For each ratio $u=a/b$ with $a,b\in A$ put $`I_u=1`$ if $u$ reduces to a $`q`$th power and zero otherwise. For nontorsion ratios $u,v$,

~~~math
 \begin{aligned}
 \mathbb E I_u&=q^{-1}(1+O(X^{-1/50})),
 \\ \mathbb E I_u I_v&=q^{-2}(1+O(X^{-1/50}))
                  &&\text{if }u,v\text{ are independent}.
 \end{aligned}                                                       \tag{6}
~~~

These are the [unconditioned splitting tests](the-threshold-for-hitting-a-prescribed-power-coset.md#a-second-moment-for-prescribed-labels). We give details for this range. Both entries of a ratio are integral with the positive parts of their log absolute values at all embeddings bounded by $O(n^3)$, and are local units after deletion. The absolute logarithmic height of their ratio is $O(n^3)$. The [degree lower bound](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) gives absolute height $\gg 1/(d\ln^3(2d))$ for every nontorsion unit in $F$ and a nonunit has height at least $(\ln2)/d$. An independent pair becoming dependent modulo $`q`$th powers would give a nonzero relation vector with entries $O(\sqrt q)$ by subtracting two of its $q$ multiples in the same box of a partition into $\lfloor\sqrt{q/2}\rfloor^2$ boxes. The resulting product would have a nontorsion $`q`$th root of height $O(n^3/\sqrt q)$, impossible. The same conclusion for a single ratio is immediate.

The norm preserves independence upon adjoining $`\mu_q`$ since the relative degree divides $q-1$. Adjoining the radicals then has degree $q$ or $q^2$ by the [radical degree argument](quotients-of-the-collision-exponents-at-one-prime.md#the-law-for-several-multiplicative-labels). Splitting completely over the sampled place is equivalent to success of the tests by lifting the simple roots. The final field degree is at most $dq^3$. In the tower use $Z^q-1$ and $Z^q-ab^{q-1}$ for each ratio $a/b$. The log absolute discriminant is bounded by $dq^3 O(n\ln n+q^2 n^3)$ from the polynomial discriminants and the tower formula. Thus degree and log discriminant are below $X^{1/150}$. The deletions cost at most $X^{2/5+3/1000+o(1)}$ places. The [prime ideal estimate](../2026-12-20/prime-ideal-counts-at-exponential-degrees.md) applied upstairs and downstairs gives (6).

For the first part of the theorem a union bound in (6) costs $O(N^2/q)$ in probability. In the absence of any nontorsion hit every pair of nonzero readings with the same label has a root of unity as its ratio. Take an embedding $\sigma$ with $`|\sigma\alpha|>1`$, which exists by the positive log measure. The polynomial

~~~math
               b\longmapsto
              \left|\sum_{i\lt m} b_i(\sigma\alpha)^i\right|^2
~~~

is constant on every label and separates $`e_0`$ from $`e_1`$. This proves the desired failure of (1) subject to the stated exclusion.

## The rank estimate

Write $`r(u)=\#\{(a,b)\in A^2:a/b=u\}`$. Restrict the following sum to multiplicatively dependent pairs of nontorsion ratios. We claim

~~~math
       \sum_{u,v\ {\rm dependent}}r(u)r(v)
                       \le n^{O(1)} E_\times(A).                     \tag{7}
~~~

Indeed, for fixed nontorsion $u$ all such $v$ lie on its rational line modulo torsion. The [height packing bound](all-intervals-of-power-cosets-from-additive-doubling.md#counting-the-tuples-that-survive-centering) gives polynomially many choices of height $O(n^3)$ on one line, including the at most $2d^2$ roots of unity per log vector. Apply $2r(u)r(v)\le r(u)^2+r(v)^2$ and use $`\sum_u r(u)^2=E_\times(A)`$.

Take an orthonormal basis of the mean-zero real functions on $Y$ pulling back to polynomials of degree at most $k$, with the uniform inner product on $Y$, and write $`v_a`$ for its vector of values at $a$. By (5) the norm of every $`v_a`$ is at most $e^T$, by duality. For $a,b\in Y$ put

~~~math
 M_{ab}=\frac{(v_a-v_b)(v_a-v_b)^{\mathsf T}}{2|Y|^2}.
~~~

Then $`\sum_{a,b\in Y} M_{ab}`$ is the identity and $`\|M_{ab}\|_{\rm F}\le 2e^{2T}/|Y|^2`$ in Frobenius norm. Write $\sum'$ for the sum over pairs in $A^2$ of nontorsion ratio. Omitting all other terms loses at most

~~~math
                O(d^2 e^{2T}/N)\le e^{-W}/2
~~~

in operator norm by counting pairs, using (3) and taking $`C_0`$ large.

Now set $`Z=\sum'(qI_{a/b}-1)M_{ab}`$. For independent ratios the expectation of the product of the centered factors is $O(X^{-1/50})$ by (6). For dependent ratios the absolute expectation is $O(q)$ by the first estimate of (6). Expanding the squared Frobenius norm and applying (7) gives

~~~math
 \mathbb E\|Z\|_{\rm F}^2
  \ll e^{4T}\left(n^{O(1)}\exp(L+\ell-2S)+X^{-1/50}\right).             \tag{8}
~~~

Thus (3) makes the probability of $`\|Z\|_{\rm F}>e^{-W}/2`$ at most $O(e^{-3W})$. For the second term use $`W+T\le2S/C_0\le(\ln X)/(5C_0)`$, so $`C_0\ge1000`$ suffices there. The first term absorbs polynomial losses since $W\ge10(\ln n)^2$. Outside that event the matrix $`\sum' qI_{a/b}M_{ab}`$ dominates $(1-e^{-W})$ times the identity. Adding back the torsion pairs can only increase the quadratic form. This proves (4) for real functions after subtracting the mean. Apply it to the real and imaginary parts for complex functions.

Both failure probabilities are $O(e^{-3W})$ under the respective hypotheses. As in the [passage from places to primes](all-intervals-of-power-cosets-from-additive-doubling.md#the-centered-moment-and-the-moving-interval), a specified degree-one reduction at $p$ with $q\mid p-1$ gives at least $(q-1)/d$ places of $`F(\mu_q)`$ above it, all giving the same tests. Thus each failure costs $O(Xd e^{-3W}/(nq))$ primes. Sum over the polynomially many $m,k$, over $q$ with $\sum 1/q\ll n$, and over the units using $\sum e^{-W}\le1$. This gives the asserted exceptional set for the family.

## The width where a single vector enters

Take the [short collision setting of the Abel estimate](an-abel-average-predicts-the-last-power-coset.md#which-units-can-occur). Thus $b=\lfloor n^{1/4}\rfloor$, $\sqrt n\le\ell\le2\sqrt n$, the order is at least $n$ and $`|Y_b|<2^b`$. Use its list of lifts with $W=4b$. Suppose the lift has $H\le(\ln2)/68$. Let $`m_2`$ be the first $m\ge2$ satisfying (1). On the retained primes

~~~math
             \boxed{\displaystyle
       m_2=\frac{\ell}{2H}+O\left(\frac{b\ln n}{H}\right).}            \tag{9}
~~~

Indeed $1/H\ll\ln^3 n$. Through $m=O(\sqrt n\ln^3 n)$ the [support and sumset bounds (4)](an-abel-average-predicts-the-last-power-coset.md#which-units-can-occur) give $S=mH+O(b\ln n)$ and $`\ln(|Y+Y|/|Y|)=O(b\ln n)`$. The [complex energy estimate (4)](all-intervals-of-power-cosets-from-additive-doubling.md#reduction-and-multiplicative-energy) gives $L=O(b\ln n)$. Below $`(\ell/2-C_1 b\ln n)/H`$ the first part excludes (1), and at $`\lceil(\ell/2+C_1 b\ln n)/H\rceil`$ the second part gives full rank for $k=2$, for a sufficiently large absolute $`C_1`$. Once (1) holds, padding by zeros preserves it.

For example at $m=\lceil(1/2+\epsilon)\ell/H\rceil$ with fixed $`0<\epsilon<1/2`$, at most $q^{-1/2+\epsilon+o(1)}$ of the cosets are occupied by counting. Yet (3) excludes every nonconstant label function of degree

~~~math
                 k\le c_\epsilon\,\ell/\ln(2/H)
~~~

for a sufficiently small $`c_\epsilon>0`$. In fact $2S-\ell=2\epsilon\ell+o(\ell)$ and for this range $`T\le O(c_\epsilon\ln(2/c_\epsilon))\ell`$ by monotonicity. For a fixed lift this gives a positive fraction of the word length. In the same regime the [last target estimate (6)–(7)](an-abel-average-predicts-the-last-power-coset.md#the-tauberian-step-for-the-last-target) puts the last coset at width $(1+o(1))\ell/H$.

## The ordinary growth implication

For (2) write $`S_n=\ln|Y_n|`$. If $`S_n>n(\ln2)/68`$ or $`CS_n>(\ln X)/10`$ the bound is immediate. Otherwise take the [one-in-sixty-eight lift](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime), of degree $d\le n/40$ and $H\le(\ln2)/68$. Use the family of all such units with

~~~math
           W=C_2\big(d/\ln(2+d)+(\ln n)^2\big)
~~~

for a large enough absolute $`C_2`$, allowed by the [bounded-measure count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md). The discriminant deletion ensures the reduction is of degree one. Since $`|Y_{Cn}|\le\exp(CS_n)\le X^{1/10}`$ by concatenation, the native and reduced counts agree. If (1) holds, the first part of the theorem forces $`\ell<2S+C_0W\le 2CS_n+O(n/\ln n)`$. This proves (2).

Suppose uniform growth holds. The [plane coverage proof](../2026-12-21/palindromic-sums-and-nonzero-shifts-in-a-prime-cycle.md#full-palindromic-coverage-at-larger-orders) gives $`Y_{C'n}=\mathbb F_p`$ for a fixed positive integer $C'$ at orders at least $6n$, by projecting onto one coordinate and rescaling. Use $C=3C'$. Every polynomial of degree at most two constant on labels factors through a function $g$ of the residue reading. Use three consecutive blocks of width $C'n$. Each can read any residue, independently, including after scaling by its starting power. Choose a word in each block and alternate between this word and zero in all eight ways. The alternating sum of the polynomial is zero since every monomial omits a block. Thus

~~~math
       \Delta_u\Delta_v\Delta_w g(0)=0
           \qquad(u,v,w\in\mathbb F_p),\qquad
            \Delta_u g(z)=g(z+u)-g(z).
~~~

For fixed $u,v$ this says $`\Delta_u\Delta_v g`$ is constant. Summing over the group makes that constant zero. Repeating for first differences proves $g$ constant, so (1) holds.

Conversely, under failure fix any proposed $C$ and choose a fixed nontorsion algebraic unit with $`H<a(\ln2)/(4C)`$ by the [ordinary minimum theorem](../2026-12-19/a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths). A positive proportion of primes at every sufficiently large bit length have a degree-one reduction of this unit of order exceeding $6n$ and admit a quotient prime in the stated range. This is the [two cyclotomic moments argument](one-hit-in-a-multiplicative-coset-forces-ordinary-growth.md#one-binary-sum-and-one-fixed-target), with first moment $\ln(1/(1000a))+o(1)>0$ conditional on complete splitting. The native packing bound gives $`S_n\le nH+O_\alpha(\ln n)`$. Except on the negligible set of (2), this makes (1) fail for every such $q$. This proves the equivalence. It remains open to obtain the required span membership with a fixed $C$.
