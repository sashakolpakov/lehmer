# When every column is an irreducible substitution

The same upper bound applies to two different counts. Near its leading constant a whole family of polynomials must come from one polynomial $P$ by irreducible substitutions. A single proper factor at any column has a cost that persists even as the number of columns goes to infinity.

## Two tests and the common restriction

Write $`h_B`$ for the least positive log measure of an algebraic unit of degree at most $B$. Consider either of the following.

* In the [simultaneous binary test (1)](a-tauberian-jump-for-simultaneous-binary-sums.md#a-test-on-one-binary-word) take any passing input. Use $`k_i=i`$ for $1\le i\le t$. Here $B=2^n$.
* In the [independent letter test](independent-letters-inside-short-trace-collisions.md#the-finite-problem) take any admissible input. Use $`k_i=1+14ti`$ for $1\le i\le t$. Here $B$ is the block radius. Work at any prime divisor of the modulus.

In both problems,

~~~math
   \boxed{\displaystyle
       t^3 h_B\le 6\ln2+o(1),\qquad
       \limsup_{B\to\infty} t\,\frac{\ln\ln B}{\ln B}
                   \le (8\ln2/3)^{1/3}.}                              \tag{1}
~~~

The first inequality is intended along sequences with $t\to\infty$. In the second test for the first inequality we assume $t/\sqrt{\ln B}\to\infty$. The second inequality is unrestricted.

For the same range as the first inequality, the lifted irreducible column factors $`F_i`$ described below have the following alternative.

1. There is one monic irreducible integer polynomial $P$ with

~~~math
                F_i(X)=P(X^{k_i})\quad\text{for every }i .
~~~

2. Otherwise the first bound in (1) improves to

~~~math
  t^3 h_B\le
  \begin{cases}
       4\ln2+o(1) & \text{in the simultaneous binary test},
       \\ (18/7)\ln2+o(1) & \text{in the independent letter test}.
  \end{cases}                                                       \tag{2}
~~~

In the first alternative $\deg P\ll B/t^4$ and $\deg P\ll B/t^5$ respectively. For the letter test $P(X^2)$ is irreducible as well if $`t^3 h_B>3\ln2+\epsilon`$ for fixed $\epsilon>0$ and the inputs are sufficiently large.

## The common base and the cost of the columns

In the binary test take the factors from the [proof of the upper bound](a-tauberian-jump-for-simultaneous-binary-sums.md#from-a-passing-word-to-distinct-factors). They are distinct, and $`F_i`$ has a root modulo $p$ at $`x_i=x^{K/i}`$ with $`x_i^{k_i}=x^K`$. Write $`H_i=\ln M(F_i)`$. The same proof gives

~~~math
            \sum_i H_i\le\frac{6\ln2}{t^2},\qquad
            \sum_i\deg F_i\le\frac{6B}{t^2}.                         \tag{3}
~~~

For the degree assertion, the binary choices on the first $`\sum_i\deg F_i`$ positions are all distinct. Every colliding difference is divisible by the product, which itself divides the first nonzero difference.

For the letter test put $L=B/7$. Use the polynomial $G$ from [equation (5)](independent-letters-inside-short-trace-collisions.md#two-upper-bounds-for-the-number-of-columns) and its distinct factors $`F_i`$ chosen at $`z_i=z^{7a_i}`$ over the field of size $p^2$. Thus $`z_i^{k_i}=z^{14}`$ and

~~~math
        \sum_i\deg F_i\ll B/t^2,\qquad h=\sum_i H_i\ll1/t^2 .
~~~

We need the constant in the second bound. Any difference $f$ of length-$`L`$ binary words vanishing at $`z_i`$ also vanishes at a complex root $`\beta_i`$ of $`F_i`$. Indeed the logarithm of a nonzero absolute norm of $`f(\beta_i)`$ would be at most

~~~math
       (\deg F_i)\ln L+LH_i\ll B(\ln B)/t^2=o(B),
~~~

whereas it would be divisible by $p$ with $\ln p\ge B\ln2-O(1)$. The converse follows by divisibility. Therefore the large atom on the $L$ bits has probability at least $2^{-6L/t^2}$ also at the algebraic tuple.

Here are details for extracting the full leading constant from this atom. Write $\Lambda$ for the integral relation lattice on the $L$ powers of the tuple $`(\beta_i)_i`$. With $v=h$ the lattice cost is

~~~math
      \min_{M\subseteq\Lambda}
             \{\ln\det M+v(L-\mathop{\mathrm{rank}} M)\}=Lh .
~~~

Indeed each vector of $M$ is divisible by $`\prod_i F_i`$. An integral basis with strictly increasing highest indices has Gram–Schmidt residuals still divisible over the reals by this product and with nonzero integral leading coefficients. Each has norm at least $e^h$ by Jensen and Parseval. The zero lattice attains equality. By the [scalar Fourier bound (3)](../2026-12-22/the-sharp-abel-constant-after-shuffling-and-erasing.md#reducing-the-set-of-possible-witnesses) for lists in a torsion-free group, minus log peak is at least $(1-o(1))Lh$ as $v\to0$. Equivalently apply the [scalar estimate](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) with integer parameter $\lfloor v^{-2}\rfloor$ after Fourier inversion using $`|\cos(\theta/2)|\le e^{-(1-\cos\theta)/4}`$. This yields

~~~math
                      \sum_i H_i\le(6\ln2+o(1))/t^2.                \tag{4}
~~~

Since every $`H_i\ge h_B`$, (3) and (4) imply (1) by the [degree bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md) as in the binary test. In the letter test $t=O(\sqrt{\ln B})$ makes the normalized column count tend to zero, so the second bound in (1) holds on all sequences.

For either test choose any root $`\beta_i`$ of $`F_i`$. All the $`\beta_i^{k_i}`$ have **one** minimal polynomial $P$. Indeed those polynomials have a common root modulo $p$, by substitution at the modular points above. If two were distinct their product would have nonzero discriminant divisible by $p$. Its degree is $O(B/t^2)$ and log measure is $O(1)$ by $`k_i=O(t^2)`$ and (3) or (4). The Vandermonde bound would give $\ln p\ll (B/t^2)\ln B$, impossible in the stated ranges. In the letter test we may include $`F_0`$, any irreducible factor of $G$ vanishing at $z^7$, with $`k_0=2`$. For this assertion include column zero from the start when forming the tuple in (5) of the letter test, so that $G$ is also a relation at this point. The original atom is common to all these columns, and all dimension and determinant estimates there are unchanged.

## An integer penalty for a proper factor

Fix a root $\alpha$ of $P$, write $E=\mathbb Q(\alpha)$, and choose each $`\beta_i`$ with $`\beta_i^{k_i}=\alpha`$ by conjugacy. For this calculation take just the $t$ columns with $1\le i\le t$. Set

~~~math
       r_i=[\mathbb Q(\beta_i):E]\le k_i,\qquad
       \delta_i=\mathop{\mathrm{Norm}}_{\mathbb Q(\beta_i)/E}\beta_i,
       \qquad H=\ln M(P).
~~~

Then $`\delta_i^{k_i}=\alpha^{r_i}`$ and $`H_i=H r_i/k_i`$ by the formula for absolute height. Let $C$ be the least common denominator of the fractions $`r_i/k_i`$, and put $`m_i=C r_i/k_i`$. One has

~~~math
                  H/C\ge h_B,\qquad
                  \sum_i H_i=\frac H C\sum_i m_i .                    \tag{5}
~~~

Indeed $`\gcd(C,m_1,\ldots,m_t)=1`$. Choose integers $`u_0,u_1,\ldots,u_t`$ with $`u_0 C+\sum_i u_i m_i=1`$. The unit $`\theta=\alpha^{u_0}\prod_i\delta_i^{u_i}`$ belongs to $E$. For a common multiple $l$ of the $`k_i`$ we have $\theta^l=\alpha^{l/C}$. Thus its absolute logarithmic height is that of $\alpha$ divided by $C$. Its log measure is at most $H/C$ since its degree is at most $[E:\mathbb Q]\le B$, proving (5).

If $C=1$, every $`r_i=k_i`$. The factor $`F_i`$ divides $`P(X^{k_i})`$ and the degrees agree. The degree estimates for $P$ now follow by summing the $`k_i`$. Otherwise let $l$ be any prime dividing $C$. Whenever $`l\nmid k_i`$, the integer $`m_i`$ is divisible by $l$. Thus with $`k_i=i`$ at least half the $`m_i`$ are at least two, giving $`\sum_i m_i\ge3t/2`$. For $`k_i=1+14ti`$ the number $C$ divides the least common multiple of the $`k_i`$. Thus $l\nmid14t$ and $l\ge3$. At most $t/l+1$ indices have $`l\mid k_i`$, so at least $2t/3-1$ of the $`m_i`$ are at least three. Hence $`\sum_i m_i\ge7t/3-2`$ in this test. Equations (3)–(5) give (2).

In the letter test when $C=1$ we have $`tH=\sum_i H_i`$. If $P(X^2)$ were reducible then $`F_0`$ would have relative degree one and log measure $H/2$, implying $`h_B\le H/2`$ and $`t^3 h_B\le 3\ln2+o(1)`$. This proves the claim for column zero.

## What the other three residue classes cost

For the letter test let $e=[E:\mathbb Q(\alpha^{2t})]$. The full set of positions $I$ gives a further restriction, for either alternative above,

~~~math
          \boxed{\displaystyle
                 t^3h_B(1+6/e)\le6\ln2+o(1).}                       \tag{6}
~~~

In particular when the power loses no degree, the leading upper bound for $`t^3h_B`$ is divided by seven.

For each $i$ choose a monic irreducible factor $`A_i`$ of $`F_i(X^7)`$ vanishing at $`z^{a_i}`$ modulo $p$. Choose its root $`\gamma_i`$ with $`\gamma_i^7=\beta_i`$ by conjugacy. Put $`n_i=[\mathbb Q(\gamma_i):\mathbb Q(\beta_i)]\le7`$ and $`S=\{i:n_i=7\}`$. If $`n_i<7`$, the relative norm $v$ of $`\gamma_i`$ down to $`\mathbb Q(\beta_i)`$ satisfies $`v^7=\beta_i^{n_i}`$. Since $`\gcd(n_i,7)=1`$, a product of powers of $v$ and $`\beta_i`$ is a seventh root of $`\beta_i`$ in that field. Its log measure is at most $`H_i/7`$, giving $`H_i\ge7h_B`$.

Use one of the collections of words of probability at least $2^{-6L/t^2}$ on **all** positions. Its Laurent polynomial differences vanish at $`z^{a_i}`$ since both consecutive centers have identical trace readings. After multiplication by $X^B$ they are divisible by $`A_i`$. Indeed the norm estimate used above still holds for length $2B+1$, degree at most $`7\deg F_i`$ and log measure at most $`H_i`$. For $i\in S$ we have $`A_i(X)=F_i(X^7)`$. Divisibility separates the seven residue classes, by expanding the quotient in powers modulo seven. Thus each of the three lists with positions $1,2,3$ modulo $14t$ has a fixed sum at the tuple $`(\beta_i^{2t})_{i\in S}`$, after removal of the initial powers. Each list has $L/t$ bits.

The powered minimal polynomials on $S$ are distinct, since the absolute heights are proportional to $`1/k_i`$. Moreover $`\mathbb Q(\beta_i)=E(\beta_i^{2t})`$ by $`\gcd(k_i,2t)=1`$, so the degree loss at $`\beta_i^{2t}`$ is at most $e$. The sum of the powered log measures is at least $`(2t/e)\sum_{i\in S}H_i`$ and at most $2t h=o(1)$, where $`h=\sum_i H_i`$. The scalar argument for (4) applies separately to each of the three independent lists. Conditional on fixing their bits, the central $L$ bits still have prescribed sums at every $`\beta_i`$ within the collection, so their conditional probability cost uses the full $h$. Multiplying the four peak bounds, omitting empty tuple constraints, gives

~~~math
 \frac{6L\ln2}{t^2}\ge (1-o(1))L\left(
      \sum_{i\notin S} H_i+(1+6/e)\sum_{i\in S}H_i\right).
~~~

Since $7\ge1+6/e$, the seventh-root estimate on the complement gives (6).

Consequently approaching the leading constant in (1) forces $e\to\infty$. In fact $e\mid2t$ eventually on such a sequence. To see this, (2) forces $C=1$ and $`H/h_B\to1`$. The norm of $\alpha$ to $\mathbb Q(\alpha^{2t})$, raised to $2t$, equals $\alpha^{2te}$. Combining this norm with $\alpha^{2t}$ by Bézout gives a unit in the smaller field of absolute height $\gcd(e,2t)$ times that of $\alpha$. Thus $`h_B\le H\gcd(e,2t)/e`$, proving divisibility since a proper divisor is at most $e/2$.

## What equality would force

Suppose the normalized count in (1) tends to its upper bound. Then $`t^3 h_B\to6\ln2`$ and the first alternative holds. For $P$ as above, $`H/h_B\to1`$. If a power of $\alpha$ loses degree, take its relative norm down to the field of that power and iterate. Each step preserves nontorsion, does not increase log measure and strictly reduces degree. The resulting unit has no torsion quotient of distinct conjugates. With its degree $d$ and log measure $H'$,

~~~math
        \ln d\sim\ln B,\qquad
        H'\left(\frac{\ln d}{\ln\ln d}\right)^3\longrightarrow9/4 .
~~~

Indeed $`h_B\le H'\le H`$ and the degree lower bound forces the asserted log degree. The discriminant bound then forces $D\sim\ln d$ in the notation of the [divisibility law](the-divisibility-law-at-a-small-angular-energy.md#setup-and-consequences). Consequently the joint law of small prime divisors there converges in total variation to the ordinary law. The same unit also satisfies the [injection bound for growing alphabets](forcing-derivatives-in-simultaneous-integer-words.md#injectivity-for-a-growing-digit-alphabet). These restrictions apply at the upper constant. They leave open the possibility of unbounded counts well below it.
