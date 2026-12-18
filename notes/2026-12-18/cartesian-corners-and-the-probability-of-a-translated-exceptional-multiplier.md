# Cartesian corners and the probability of a translated exceptional multiplier

For independent fair bits $\xi_j$, put $Z_n(t)=\sum_{j=0}^{n-1}\xi_jt^j$. Write $K_n(t)$ for the reciprocal probability that two independent values of $Z_n(t)$ agree in the field containing $t$. At a prime $p$ use $n=\lceil\log_2p\rceil$ and $B(p)=\sqrt p/(\sqrt{\ln p}\ln\ln p)$. For $1\le m\le n$ let $D_m(p)$ consist of zero and the nonzero residues $y$ for which either $K_n(y)\le B(p)$ or two distinct width-$`m`$ binary words agree at $y$. The target phases may have any order.

**Theorem.** There are absolute constants $c,C>0$ and a positive integer $k$ such that on a density-one set of primes, at every sufficiently large $p$, every $x$ with $`\mathop{\mathrm{ord}}_p(x)\ge n`$ and $K_n(x)\le B(p)$, every translate $a$ and every $1\le m\le n$ satisfy

~~~math
 \Pr\{a+Z_n(x)\in D_m(p)\}
 \le\min\left\{(2k)^{1/2^k}K_n(x)^{-1/(k2^k)},
 \ C\exp\!\left[-cn\left(\frac{\ln\ln n}{\ln n}\right)^3\right]\right\}
 +\frac{3^m}{\sqrt p}\exp\!\left(\frac{Cn}{\ln n}\right).
 \tag{1}
~~~

For fixed $0<\kappa<\ln2/(2\ln3)$ and $m\le\kappa n$, the additive error is at most $p^{-1/2+\kappa\log_2 3+o(1)}$. As $K_n(x)\le\sqrt p$, each $0<\eta<1-2\kappa\log_2 3$ gives the relative bound $O_{\kappa,\eta}(K_n(x)^{-\min(\eta,1/(k2^k))})$. The argument gives an exponent proportional to the full degree for simultaneous disk conditions on all complex embeddings.

## The box estimate for algebraic integers

Let $\alpha\ne0$ be an algebraic integer of degree $d$. Prescribe a complex center $z_\sigma$ for each embedding $\sigma$ of $\mathbb Q(\alpha)$, and let $\rho$ be the probability that $|\sigma Z_n(\alpha)-z_\sigma|\le T$ for all embeddings. For any integer $k>4T^2$ with $1\le k\le n$, put $l=\lfloor n/k\rfloor$. Then

~~~math
 \rho^{2^k}\le\frac{k}{K_l(\alpha)}
 \le\min\{k\,2^{-\min(d,l)},\ 2k\,K_n(\alpha)^{-1/k}\}.               \tag{2}
~~~

Split the sites into $k$ consecutive blocks of lengths $l$ or $l+1$. Sample two independent words per block and form all $2^k$ concatenations, selecting one word from each sampled pair. The probability that every concatenation hits is at least $\rho^{2^k}$. Indeed let $f$ be the box indicator on the product of block spaces. Fix the last pair $y,y'$ and use induction in the other $k-1$ coordinates for the product of sections $f(\cdot,y)f(\cdot,y')$. Averaging over $y,y'$ and applying Jensen's inequality bounds the result below by

~~~math
    \left(\mathbb E_x(\mathbb E_y f(x,y))^2\right)^{2^{k-1}}
    \ge(\mathbb E f)^{2^k}.
~~~

For a single coordinate the asserted bound is equality.

For a realized pair in block $i$, let $v_i$ be the difference of its two contributions to $Z_n(\alpha)$, including the power at the start of the block. Across uniformly chosen corners, the total variance over embeddings equals $\tfrac14\sum_{i,\sigma}|\sigma v_i|^2$, by independence. Each nonzero $v_i$ is an algebraic integer of nonzero integer norm. Hence $\sum_\sigma|\sigma v_i|^2\ge d|N(v_i)|^{2/d}\ge d$ by the arithmetic-geometric mean inequality. If all corners hit, each variance is at most $T^2$ since the mean minimizes squared distance. If every $v_i$ were nonzero this would give $kd/4\le dT^2$. Thus at least one block pair has equal native values.

Collision probability decreases on adding independent bits, by the $\ell^2$ contraction for convolution with a probability. Multiplication by a nonzero power of $\alpha$ preserves equality in each block. The union bound therefore gives $\rho^{2^k}\le k/K_l(\alpha)$. The first $\min(d,l)$ digits have distinct evaluations by the degree of $\alpha$, giving the first bound on $1/K_l$. For the other bound write $n=kl+r$ with $0\le r<k$. Equality in each of $k$ blocks of length $l$ and bitwise equality at the last $r$ sites imply equality over the full width. Therefore $K_n(\alpha)\le2^r K_l(\alpha)^k$. This proves (2) and, for fixed $T$, the uniform bound $\rho\le C_T\exp(-c_T\min(d,n))$.

For a nontorsion unit of degree $d\le n$, the native atom estimate gives $1/K_l(\alpha)\le\exp(-l(1-e^{-2H})/2)$ with $H=\ln M(\alpha)$. Voutier's form of Dobrowolski's theorem gives $H\gg(\ln\ln n/\ln n)^3$ uniformly for $d\le n$ at large $n$, by eventual monotonicity and bounded-degree finiteness for small measure. For a root of unity of order $r\ge n$, its degree $\varphi(r)\gg r/\ln\ln(3r)\gg n/\ln\ln(3n)$ suffices in the degree bound. Together these give the uniform exponential estimate in (1). [Native word atom estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Voutier's theorem](https://arxiv.org/abs/1211.3110) · [Rosser and Schoenfeld's totient estimate](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf#page=9)

## The exceptional prime count

Work on $X<p<2X$ with $X=2^{n-1}$. Outside $o(X/\ln X)$ primes the square-root inverse theorem puts every nonzero phase with $K_n\le B(p)$ on the reduction of a monic irreducible unit polynomial, of degree at most $n$ and log Mahler measure at most an absolute constant $A$. One list of $\exp(O(n/\ln n))$ polynomials suffices for the dyad. The floor-width theorem applies since dropping the last bit can only decrease $K_n$. Use this list for the original $x$. Extend the target list by the polynomial $T$ for zero and the at most $3^m$ monic polynomials from nonzero width-$`m`$ signed differences, removing initial zeros and normalizing the leading sign. Nonzero constants have no roots. All target roots are algebraic integers of house at most $T_0=\max(2,e^A)$, using the geometric-series bound for signed polynomials. Choose any fixed integer $k>4T_0^2$ in (1). [Square-root inverse and bounded source list](../2026-12-11/four-of-six-consecutive-powers-give-a-multiplier-with-many-binary-sums.md#transfer-from-a-complex-conjugate-to-the-finite-field) · [Norm sieve for several targets](full-width-subset-sums-of-summands-and-factors-of-a-power.md#counting-prime-divisors-with-the-binary-word-probabilities)

Draw independent fair words $U,V$ of width $n$. Choose a root $\alpha$ of each original polynomial and set $\Omega=U(\alpha)-V(\alpha)$. For each ordered pair of target polynomials, take the product of all **nonzero** factors $\Omega-u+v$ over their ordered root pairs $(u,v)$, with multiplicity. Use one for an empty product. Galois automorphisms fixing $\alpha$ permute the nonzero factors, so the product belongs to the ring of integers of $\mathbb Q(\alpha)$. Its absolute norm is a positive integer with logarithm at most

~~~math
       n^2\big[d\ln(n+2T_0)+(n-1)A\big].
~~~

There are at most $n^2$ factors. At an extension of a source embedding $\sigma$, each has modulus at most $(n+2T_0)\max(1,|\sigma\alpha|)^{n-1}$. Thus the number of prime divisors in the dyad is polynomial in $n$. At any place of the splitting field, if a specified nonzero factor specializes to zero, then its product specializes to zero and $p$ divides the norm. This protects that factor even when a different root pair gives a native zero.

Let $E_{p,m}$ be the event that $p$ divides any of these norms. For each fixed pair of words the number of such primes is at most $3^{2m}\exp(C_0 n/\ln n)$, by counting the source polynomials and ordered pairs of targets. Averaging gives the same bound on $\sum_p\Pr(E_{p,m})$. By Markov's inequality and a union over $m\le n$, outside $O(nX\exp(-n/\ln n))$ further primes,

~~~math
 \epsilon_{p,m}:=\Pr(E_{p,m})
      \le p^{-1}3^{2m}\exp(C_1n/\ln n)
~~~

simultaneously at all widths. Summing by dyads gives one prime set of natural density one.

## Conditioning on the second hit

Fix a remaining prime, a marked algebraic root $\alpha$ reducing to $x$, a width and a translate $a$. Extend the marked place to the common splitting field of the target list over $\mathbb Q(\alpha)$. Write $q$ for the translated hit probability and $b$ for the uniform native box bound at radius $T_0$. Condition on $V$ and a hit at $a+V(x)$. Select one target root $v$ above this residue at the fixed place. This is possible because the monic target polynomial splits into integral linear factors in the extension. If $U$ also hits, select a target root $u$ above $a+U(x)$. The factor $\Omega-u+v$ specializes to zero. Outside $E_{p,m}$ it must therefore be zero in the number field.

For each embedding $\sigma$ of the source field, choose an extension $\widetilde\sigma$ to the splitting field. Then $\sigma U(\alpha)$ belongs to the disk of radius $T_0$ centered at $\sigma V(\alpha)-\widetilde\sigma v$, since $\widetilde\sigma u$ has modulus at most $T_0$. The centers depend on the fixed second word and its chosen label. Their independence from the first word permits the uniform estimate (2). Thus the probability of two hits outside $E_{p,m}$ is at most $qb$. Independence before imposing $E_{p,m}$ now gives

~~~math
                  q^2\le qb+\epsilon_{p,m},\qquad
                  q\le b+\sqrt{\epsilon_{p,m}}.
~~~

Reduction preserves native equalities, hence $K_n(\alpha)\ge K_n(x)$. If $\alpha$ is torsion its order is at least $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Apply (2) and the uniform native rate to obtain (1). The result bounds the probability of visiting the entire target set. A converse forcing sufficiently frequent visits at a slow multiplier remains open.
