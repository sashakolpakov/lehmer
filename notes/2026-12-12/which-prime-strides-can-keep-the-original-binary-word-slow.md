# Which prime strides can keep the original binary word slow?

Let $X<p\le2X$, $Q=\log X$, $n=\lceil\log_2p\rceil$, and let $Y_n(y)$ be the number of ordinary subset sums of $1,y,\ldots,y^{n-1}$ in $\mathbb F_p$. Write $E_n(y)$ for minus the logarithm of the collision probability of two independent fair binary words at $y$. Set

```math
 F(v)=\left(\frac{\log(3+v)}{\log\log(5+v)}\right)^3,\qquad
 R=\lceil F(Q)\rceil .
```

For each $\epsilon>0$ there is $\delta>0$ such that, apart from $O_\epsilon(X^\epsilon)$ primes in each sufficiently large dyad, **every** $x$ of order greater than $p^{1/3}$ satisfies

```math
 \prod_{\substack{R\le\ell\le2R,\ \ell\ {\rm prime}\\ E_n(x^\ell)\le\delta Q}}
                  (\ell-1)\ \le\ C R\delta Q.                            \tag{1}
```

In particular, at most $(1+o(1))\log Q/\log R$ of these prime strides are slow. The interval contains $(1+o(1))R/\log R$ primes. Thus a fraction $1-O(\log Q/R)$ of the prime strides has $Y_n(x^\ell)\ge\exp(\delta Q)$ simultaneously for every eligible $x$, with the exceptional strides allowed to depend on $x$. The word has length $n$ at each stride. The following field-degree bound and a family with three different support sizes describe why this amplification need not give the same growth at the starting multiplier.

## A degree bound shared by all generators of one number field

Let $K$ have degree $d$, let $w=|\mu(K)|$ be the number of roots of unity in it, and set $L=\mathbb Q(\mu(K))$ and $m=[K:L]$. Let $\mathcal P_K$ consist of the primes dividing $w m$. Then

```math
  \prod_{\substack{\ell\in\mathcal P_K\\\ell\nmid w}}\ell
  \prod_{\ell\mid w}(\ell-1)\le d.                                     \tag{2}
```

Indeed the first product divides $m$, and the second divides $\varphi(w)=[L:\mathbb Q]$. For every generator $u\ne0$ of $K$ and every positive integer $j$ having no prime divisor in $\mathcal P_K$, one has $\mathbb Q(u^j)=K$. For an algebraic unit this gives $\log M(u^j)=j\log M(u)$. In particular the product of $\ell-1$ over all primes $\ell$ at which **any** generator of the field can lose degree is at most $d$.

To see this, fix a prime $\ell$ and write $B=\mathbb Q(u^\ell)$ and $e=[K:B]$. If $1< e<\ell$, put $v=N_{K/B}(u)$. Since $v^\ell=(u^\ell)^e$, Bézout gives an $`\ell`$th root of $u^\ell$ in $B$. Its ratio with $u$ is a nontrivial $`\ell`$th root of unity in $K$, so $\ell\mid w$. If $e=\ell$ and $\ell\nmid w$, the extension $K/B$ is nonnormal: the irreducible polynomial $Z^\ell-u^\ell$ has another root $\zeta_\ell u$ outside $K$. The intermediate extension $BL/B$ is Galois because the cyclotomic extension $L/\mathbb Q$ is Galois. By the prime degree, $BL=B$, whence $\ell\mid[K:L]$. This proves the prime step. Apply it repeatedly, with each successive power still a generator, to obtain the assertion for $j$. [Relative norm for a prime stride](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-transition-for-a-prime-stride-in-the-binary-digit-list.md#what-a-prime-stride-does-to-the-source-field)

## Applying the degree bound at the given prime

The simultaneous lifting argument for powers supplies absolute $C_0,C_1$. Specifically, if some $a\le2R$ is slow and the common order is greater than $p^{1/3}$, outside $\exp(C_0(1+\delta^2Q))Q^{C_0}$ primes there is a nontorsion unit $\gamma$ reducing to $x$ with

```math
 d_\gamma\le C_1 a\delta Q,\qquad
              \log M(\gamma^j)\le C_1\delta
       \quad\text{at every slow }j\le2R.                               \tag{3}
```

Here a slow index means $E_n(x^j)\le\delta Q$. For the order range in this assertion, all the tested residues have order at least $p^{1/3}/(2R)>Q^3$. This is the order bound the catalogue proof needs. More explicitly, the every-prime inverse at those residues supplies a common catalogue of $\exp(O(1+\delta^2Q))$ nontorsion unit polynomials of degree $O(\delta Q)$ and log measure $O(\delta)$. For all catalogue pairs and indices $a,j\le2R$, remove divisors of the product of all *nonzero* differences $\alpha_i^j-\beta_h^a$ over conjugates of the two polynomials. This nonzero rational integer has logarithmic size $O(Q^2+RQ^2)$, by bounding each difference by twice its two truncated moduli. Since $R$ is polynomially bounded in $Q$, the total number removed has the stated form. At a retained slow $a$ lift $x^a$ to a marked catalogue root $\alpha$, and lift $x$ to an $`a`$th root $\gamma$ of $\alpha$ at the same place. For any slow $j$ its marked root $\beta$ has $\beta^a=\alpha^j$ by the exclusions. The $`a`$th root of unity $\gamma^j/\beta$ reduces to one and hence equals one, as $p>a$. This proves (3). [Catalogue and simultaneous lifting on an orbit](../../solved-conjectures/research/lehmer-mahler-measure/how-often-a-power-orbit-returns-to-a-slow-binary-multiplier.md#simultaneous-lifting-at-a-single-prime-ideal)

If the product in (1) is nonempty, take $a$ from it. Since $d_\gamma\le 2C_1R\delta Q$, Dobrowolski's degree bound gives $\log M(\gamma)\ge c/F(Q)$ with absolute $c>0$ for large $Q$ and $\delta\le1$. For a prime $\ell\ge R$ outside $\mathcal P_K$ with $K=\mathbb Q(\gamma)$, (2) gives $\log M(\gamma^\ell)\ge c$. Choose $\delta$ small enough that $C_1\delta<c$ and the number of excluded primes is $O_\epsilon(X^\epsilon)$. Then every prime occurring in (1) belongs to $\mathcal P_K$, and (2) proves (1). The prime number theorem and $Y_n(y)\ge e^{E_n(y)}$ give the stated proportion. [Dobrowolski's measure bound](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/34/4/102213/on-a-question-of-lehmer-and-the-number-of-irreducible-factors-of-a-polynomial)

## Three support sizes at the same prime and multiplier

Fix $0<\kappa<1$ and $A>0$. Set $J=\lfloor(1-\kappa)\log Q\rfloor$ and $`D=\mathop{\mathrm{lcm}}(1,\ldots,J)`$. Let $\lambda$ be the positive root of $P(Z)=Z^3-Z-1$ and write $\theta=\log\lambda/\log2$. At $\gg_\kappa X/(Q\log(2J))$ primes in the dyad there is an $x$ of order greater than $2\sqrt X$ with the following simultaneous profile for every integer $1\le j\le Q^A$. Put $s=j/\gcd(j,D)$. Uniformly over those strides,

```math
 \begin{array}{ll}
 \log Y_n(x^j)=ns\log\lambda+O(D), & s=1,2,\\[2pt]
 \log Y_n(x^j)=\log p+O_A(\log Q), & s\ge3 .
 \end{array}                                                            \tag{4}
```

All these multipliers still have order greater than $p^{1/3}$ for large $X$. Thus their support exponents are $\theta+o(1)$, $2\theta+o(1)$ and $1-o(1)$, with $\theta=0.405685\ldots$. In particular, every prime stride through $J$ has the first exponent and the first prime after $J$ already has the third. At the native source the degree is $3D$ and $\log(3D)\sim J$. Since $\sum_{\ell\le J,\ \ell\ {\rm prime}}\log(\ell-1)\sim J$, this family attains the leading constant one in the logarithm of (2).

The prime selection for plastic radicals gives the indicated lower bound for primes with a root $v$ of $P$ of order greater than $2\sqrt X$ and an $x$ with $x^D=v$. The real radical $\gamma=\lambda^{1/D}$ has degree $3D$, and $\lambda^{1/r}$ has degree $3r$ for every positive $r$. These follow from the fundamental positive unit in $\mathbb Q(\lambda)$ by taking the norm of a radical to that cubic field. Thus $x$ is a reduction of $\gamma$. The prime selection counts these roots throughout each dyad by a fixed-field prime ideal estimate and a sieve on $p-1$. [Degrees, prime count and orders for the plastic radical family](../../solved-conjectures/research/lehmer-mahler-measure/when-every-bounded-power-test-has-the-same-binary-growth.md#finding-the-multipliers-at-many-primes)

Write $r=D/\gcd(j,D)$, so $\gamma^j=\lambda^{s/r}$ with $\gcd(r,s)=1$. The nonrational $\lambda^s$ generates the cubic field, since a rational power of the unit would have to be $\pm1$. The field of $\lambda^{s/r}$ contains $\lambda^s$ and hence $\lambda$, and Bézout gives $\lambda^{1/r}$ in that same field. Therefore the powers of $\gamma^j$ of exponents $0,\ldots,r-1$ are independent over $\mathbb Q(\lambda)$. Splitting the $n$ sites modulo $r$ makes their binary endpoint counts multiply, with each lane read at $\lambda^s$.

For $s=1,2$ the real base $z=\lambda^s$ lies between one and two and its two other conjugates are contracting. The number of binary endpoints on $t$ sites is between $z^t$ and $Cz^t$, with a common constant for these two bases. For the lower bound, the interval $I=[0,1/(z-1)]$ satisfies $zI=I\cup(1+I)$, so the endpoints translate $I$ to cover $z^t I$. For the upper bound the two contracting coordinates of any difference are bounded by geometric series. The integer norm therefore separates distinct real values by a fixed positive amount inside an interval of length $O(z^t)$. Multiplying over the lanes gives the first estimate of (4) over the native field with error $O(r)$. A nonzero signed difference there has absolute norm at most $n^{3r}\exp((n-1)s\log\lambda)$, because $\log M(\gamma^j)=s\log\lambda$ by its degree and the power rule for height. The prime number theorem gives $\log D=J+o(J)$, hence $D\log n=o(Q)$, and $2\theta<1$. The norm is therefore strictly less than $p$, so the entire binary partition passes to $x^j$ for $s=1,2$.

For $s\ge3$, $\lambda^s>2$, and the highest different bit dominates all earlier bits at the real embedding in each lane. Native independence of the lanes makes all $2^n$ words distinct. For two fair words let $W$ be their difference polynomial. On unequal words the nonzero integer $N_{\mathbb Q(\gamma)/\mathbb Q}(W(\gamma^j))$ has logarithmic absolute value at most

```math
                       3D\log n+(n-1)j\log\lambda.
```

If these unequal words agree at *any* reducing root $x^j$ coming from a root $x$ of $P(Z^D)$, the prime divides that integer. Divide the displayed bound by $Q$ and take expectations. For a fixed width and stride, the sum over dyadic primes of the probability that unequal words agree at at least one such root is $O(1+j)$, using $D\log n=o(Q)$. The dyad has at most two possible widths. Summing over $j\le Q^A$ with $s\ge3$ gives $O_A(Q^{2A})$. Therefore at all but $O_A(X/Q^5)$ primes every such stride and every root have collision probability at most $2^{-n}+Q^{2A+5}/X$. The reciprocal gives the second support estimate of (4), and the removed primes are negligible in the prime selection above.

The examples in (4) have a positive starting exponent. They show at the actual binary width that a long sequence of prime powers $x^\ell$ can preserve the starting rate immediately before an almost full support appears. In the general conclusion (1), the elementary comparison $Y_n(x^\ell)\le Y_n(x)^\ell$ follows by placing the spaced sites in $\ell$ consecutive width-$`n`$ intervals. It transfers a fixed exponent at $\ell$ back to the starting point with a factor $1/\ell$. Removing that loss uniformly at eligible starting multipliers remains open.
