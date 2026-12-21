# One dilate of the binary sums on a single row

## The test

Fix an integer $Q\ge2$. For a $2Qm$-bit prime $p$ let $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$ and form the ordinary subset sums on the indicated positions,

~~~math
         B=\left\{\sum_{j=0}^{m-1} b_j x^{Qj}:b_j\in\{0,1\}\right\},
              \qquad F=\frac{|B+xB|}{|B|}.
~~~

Uniform exponential growth of binary subset sums is equivalent to the following question.

**Is there one fixed $Q$ such that the minimum of $F$ over eligible inputs has infinite upper limit as $m\to\infty$?**

One can use just the inputs with

~~~math
                     e^{m/200}\le |B|\le e^{m/90} .                 \tag{1}
~~~

One can also discard a vanishing fraction of primes at each length. The empty minimum is infinity. Under uniform growth, for every sufficiently large fixed $Q$ the minimum grows exponentially in $m$, even without (1). Under failure, for every fixed $Q$ and every sufficiently large $m$, a positive fraction of the primes have inputs satisfying (1) with $F$ bounded independently of $m$.

## Comparison with all the positions

Put $A=B+xB+\cdots+x^{Q-1}B$, the binary sums on the first $Qm$ powers, and $`c_Q=Q(Q-1)/2+2Q`$. Then

~~~math
                     F\le |A|/|B|\le F^{c_Q}.                        \tag{2}
~~~

Here $0\in B$ and $-B$ is a translate of $B$ by complementing all digits. In particular $`|B-xB|=F|B|`$. Ruzsa's triangle inequality with the intermediate sets $x^i B$ gives $`|B+x^i B|\le F^i |B|`$ for $i\ge1$. Take a maximal disjoint collection of translates of $B$ by elements of $x^i B$. Its centers $`T_i`$ have $`|T_i|\le F^i`$, and $`x^i B\subseteq T_i+B-B`$. For $i=0$ use $`T_0=\{0\}`$. With $k\cdot B$ denoting $k$ copies added together, we have

~~~math
            |A|\le F^{Q(Q-1)/2}|Q\cdot B-Q\cdot B|.
~~~

The [minimal growth argument (6)](the-index-of-a-powered-order-in-ordinary-binary-sums.md#repeated-generating-lists-in-a-finite-abelian-group) gives a nonempty $X\subseteq xB$ with $`|X+k\cdot B|\le F^k |X|`$ for every $k$. Inserting $-X$ in Ruzsa's triangle inequality gives $`|Q\cdot B-Q\cdot B|\le F^{2Q}|X|`$. This proves (2).

For uniform growth, splitting the $2Qm$ positions at their midpoint gives $`\ln|A|\ge cQm`$ at all large lengths for some absolute $c>0$. Use $`|B|\le 2^m`$ and (2) to get $`\ln F\ge(cQ-\ln2)m/c_Q`$.

## What failure would produce

By the [least degree construction](one-product-inequality-for-ordinary-subset-sums-at-every-fixed-stride.md#an-excess-at-one-common-width), failure gives nontorsion algebraic units $\alpha$ of arbitrarily small log measure $H>0$ with all positive powers preserving degree. Take $`QH<1/1000`$ and put

~~~math
       \theta=\alpha^{\lceil 0.006/(QH)\rceil},
           \qquad \beta=\theta^Q,\qquad
       v=\ln M(\beta)=Q\ln M(\theta)\in[0.006,0.007).
~~~

Both $\theta,\beta$ have the same number $\nu$ of conjugates of modulus one. Keep them fixed. The [binary support count (1)](a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums) at each gives

~~~math
           \ln |A(\theta)|=mv+\nu\ln(Qm)+O_{\theta,Q}(1),
       \qquad \ln |B(\theta)|=mv+\nu\ln m+O_{\theta,Q}(1).
~~~

Hence (1) holds eventually and $`|A(\theta)|/|B(\theta)|`$ is bounded. By the [prime ideal estimate](recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) a positive fraction of the primes admit a reduction $x$ in the required order interval. The log absolute norm of any nonzero difference at the full width is at most $`mv+\deg(\theta)\ln(Qm)<\ln p`$ eventually, so the entire binary partition survives. This proves the claim by (2).

## Unconditional lower bounds

For all sufficiently large $Q$ and every $m\ge1$, put $V=Q/\ln2$ and $L=\ln V$. From the [equal digit estimate (2)](a-lower-bound-for-the-ratio-at-equal-digit-sizes.md#uniform-bound-at-each-prime) and (2) above,

~~~math
     \boxed{\displaystyle
        \ln F\ge \frac1{c_Q}\min\left\{\frac{m}{\ln Q},
        \exp\left((V/12)^{1/3}(L+\tfrac32\ln L-O(1))\right)\right\}.} \tag{3}
~~~

For (1) one can use $V=90Q$, $L=\ln V$ here. Indeed, in the only case requiring the second bound, $`\ln |A|\le m(1/90+1/\ln Q)`$, so the proof of (4) in the cited note gives $H\le V^{-1}(1+O(1/\ln Q))$ at its algebraic lift. Use the same degree estimate there.

There is also a bound without the factor $`1/c_Q`$ in the bounded case. Fix a sufficiently large $Q$ and suppose $F\le K$ along a sequence $m\to\infty$. By (2) and the [finite list assertion (7)](a-lower-bound-for-the-ratio-at-equal-digit-sizes.md#what-a-bounded-ratio-forces), pass to a subsequence with the exact binary partition at one fixed unit $\alpha$ reducing to $x$. It has $QH\le\ln 2$ and powering by $Q$ preserves degree. In case (1), the same norm and volume bounds give $QH\le 1/90$. Apply [Conlon and Lim, Theorem 1.2](https://arxiv.org/pdf/2508.18586#page=3) directly to the lifted $B$, whose size tends to infinity since it contains the $m$ distinct powers. Then

~~~math
                \liminf F\ge \prod_\sigma(1+|\sigma\alpha|)
                                 >2^{\deg\alpha}.
~~~

The last inequality follows from the unit norm and strict arithmetic-geometric mean at a conjugate off the circle. Thus $`\deg\alpha<\log_2 K`$. The [corresponding minimum over arbitrary sets containing the powers](the-exact-cost-of-one-dilate-along-a-geometric-progression.md#the-limiting-minimum) has an exact formula. For the binary row, (3) still permits a large bounded ratio at each fixed $Q$. Proving divergence for one such $Q$ would close the problem.
