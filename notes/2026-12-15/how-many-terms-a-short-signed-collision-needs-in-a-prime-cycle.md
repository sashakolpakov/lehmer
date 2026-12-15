# How many terms a short signed collision needs in a prime cycle

Let $\alpha$ be a nonzero algebraic integer of infinite multiplicative order, of degree $d$ and logarithmic Mahler measure $H$. Its absolute logarithmic height is $h=H/d$. Suppose that a nonzero integer Laurent polynomial vanishing at $\alpha$ has at most $s$ terms, sum of absolute coefficients at most $B$, and exponent span at most $T$. Take integers $2\le s\le B$. Let $Q_B$ be the product of the primes at most $B$, and let $\ell_0$ be the first prime greater than $B$. Then

~~~math
      T h\ \ge\ c(s,B)
          =\frac{\log(\ell_0/B)}{1+(s-1)Q_B}.                         \tag{1}
~~~

For a difference of binary words with $s$ surviving signed terms take $B=s$. The prime number theorem and $1/s\ll\log(\ell_0/s)\le\log 2$ give $c(s,s)=\exp(-(1+o(1))s)$. Dobrowolski's coefficient-independent sparse-factor bound gives $M(\alpha)\ge 1+0.31d/(s!T)$, hence $Th\ge 1/(4s!)$. The signed estimate (1) improves the dependence on $s$ for sufficiently large $s$. [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3)

## Propagating a collision through prime powers

Remove the lowest monomial so that the polynomial $F$ has degree at most $T$ and nonzero constant term. For every positive integer $m$,

~~~math
    |N_{\mathbb Q(\alpha)/\mathbb Q}F(\alpha^m)|^{1/d}
                                  \le B\exp(mTh).                      \tag{2}
~~~

This follows by bounding at each embedding by $B\max(1,|\sigma\alpha|)^{mT}$. For a prime $\ell$ and an algebraic integer $u$, the congruence $F(u^\ell)\equiv F(u)^\ell\pmod{\ell}$ holds in the ring of integers. If $F(u)=0$ and $F(u^\ell)\ne0$, its absolute norm in $\mathbb Q(\alpha)$ is at least $\ell^d$ whenever $u$ lies in that field.

Put $J=1+(s-1)Q_B$. Suppose $JTh<\log(\ell_0/B)$. For every $m\le J$ coprime to $Q_B$, induction on the number of prime factors gives $F(\alpha^m)=0$. The starting value is $m=1$. For any prime $\ell\mid m$, take $u=\alpha^{m/\ell}$. The norm bound (2) is strictly below $\ell_0\le\ell$ after taking its $`d`$th root, so the congruence gives vanishing. In particular it holds at every $m=1+jQ_B$ for $0\le j<s$. If $F=\sum_{i=1}^k b_i X^{e_i}$ with $k\le s$, the first $k$ equations give a Vandermonde system on the distinct numbers $\alpha^{Q_B e_i}$ with unknowns $b_i\alpha^{e_i}$. Its determinant is nonzero because $\alpha$ has infinite order. This proves (1). [Related congruences for sparse polynomials at powers](a-prime-power-test-for-sparse-relations-in-the-determinant-degree-series.md)

## Real embeddings and degrees of powers

For any finite nonempty set $I$ of primes greater than $B$, define $c_I=\min_{\ell\in I}\log(\ell/B)/\ell$. If $Th<c_I$, the single step in (2) forces $F(\alpha^\ell)=0$ at every $\ell\in I$. Two consequences give larger constants.

* **Real conjugate.** Take $s-1$ odd primes in $I$. A real conjugate $z$ is nonzero and $|z|\ne1$. The $s$ numbers $z$ and $z^\ell$ are distinct and have the same sign. Descartes' rule bounds the number of roots of either sign of $F$ by $s-1$. Therefore $Th\ge c_I$. For signed relations take the first $s-1$ primes exceeding $es$. The largest is $(1+o(1))s\log s$ by the prime number theorem. The function $\log(t/s)/t$ decreases for $t>es$, so this choice gives $Th\ge(1+o(1))\log\log s/(s\log s)$ as $s\to\infty$.
* **Degrees of powers.** Let $d_\ell=[\mathbb Q(\alpha^\ell):\mathbb Q]$. If $d+\sum_{\ell\in I}d_\ell>T$, then $Th\ge c_I$. Indeed $\alpha$ and the $\alpha^\ell$ have distinct absolute heights $h,\ell h$, since $h>0$. Their minimal polynomials are distinct irreducible factors, and the sum of their degrees would exceed $\deg F$. When distinct conjugates of $\alpha$ have nontorsion quotient, every $d_\ell=d$. Thus $\lfloor T/d\rfloor$ primes suffice when $T\ge d$. At $T/d\le C$ for fixed $C\ge1$, the first $\lfloor C\rfloor$ primes greater than $eB$ give $Th\ge (1+o(1))/(eB)$ as $B\to\infty$. At $T<d$ no relation exists.

For example, at $s=B=10$ equation (1) gives $\log(11/10)/1891$. For a real conjugate the nine primes from 29 through 61 give $Th\ge\log(61/10)/61$.

## Counting distinct ordinary sums at a prime

Suppose $x\in\mathbb F_p^\times$ is a scalar reduction of such an $\alpha$. If $d\log B+TH<\log p$, every relation of coefficient sum at most $B$ and span at most $T$ at $x$ holds at $\alpha$. Indeed trim its lowest monomial. A nonzero value at $\alpha$ would have norm divisible by $p$, contrary to (2) at $m=1$.

Fix an integer $t\ge1$ and put $B=s=2t$. If $d\log(2t)+TH<\log p$ and $Th<c(2t,2t)$, then **every subset of at most $t$ positions in the first $T+1$ powers has a distinct sum modulo $p$**. For a collision, subtract the two subsets and apply (1). With $K_u(x)$ counting all ordinary binary sums at width $u$, this yields

~~~math
                K_{T+1}(x)\ \ge\sum_{j=0}^{\min(t,T+1)}\binom{T+1}{j}.       \tag{3}
~~~

In fact multisets of at most $t$ positions also give distinct sums, since their differences satisfy the same coefficient bound. In (3) one may replace $c(2t,2t)$ by any of the larger applicable constants $c_I$ above. Conversely a detected collision of the specified arity gives $H\ge d c_I/T$ whenever the corresponding test applies, with $c(s,B)$ always available.

These comparisons apply to the actual common values of the two moving prime power maps at every sufficiently large prime. For $w=\lfloor\sqrt{\log p}\rfloor$, a fixed $1<\lambda<e^{1/5}$, and the two primes just below $w/\log\log w$, each common value of order at least $w$ arising from two multipliers with fewer than $\lambda^w$ sums has a nontorsion lift of degree $O_\lambda(\log\log w)$ and $H<-\tfrac12\log(1-2\log\lambda)$. Thus the norm condition in (3) can be verified uniformly from the catalogue. Applying the bound for all arities would require control as $t$ grows with $T$. [All-prime catalogue and degree bounds](the-prime-distribution-of-common-values-at-the-two-moving-indices.md#from-common-values-to-a-computable-catalogue)
