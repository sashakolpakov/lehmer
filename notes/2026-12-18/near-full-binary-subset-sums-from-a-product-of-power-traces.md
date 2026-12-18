# Near-full binary subset sums from a product of power traces

For a prime $p$ put $n=\lceil\log_2p\rceil$ and let $Y_n(x)$ count the sums of subsets of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$. Write $t_a=x^a+x^{-a}$. For example, the single equality
~~~math
                 15 t_a t_b=15+5t_a+3t_b                                  \tag{1}
~~~
gives $Y_n(x)>e^{n/55}$ at every prime where $x$ has order at least $n$ and $a,b$ are positive integers with $a+b\le15n$. On a set of primes of relative density one it gives $Y_n(x)>p/n^4$ simultaneously for all these pairs and all multipliers satisfying (1), at every sufficiently large prime. For every fixed $0<\rho<3/8$ there are $\eta,c>0$ such that at least a proportion $\rho$ of the primes in every sufficiently large dyadic interval admit a solution already at $a=b=1$ with order exceeding $p^{1/2+\eta}$ and $Y_n(x)>cp/n$. The uniform result in this example therefore reaches some orders beyond the square-root range.

## An equation with no algebraic unit solutions

Fix $k\ge2$, pairwise coprime integers $q_1,\ldots,q_k\ge3$, positive integer strides $a_i$, and signs $`b,\epsilon_i\in\{-1,1\}`$. Write $T_i=Z^{a_i}+Z^{-a_i}$. Consider
~~~math
            \prod_{i=1}^k T_i=b+\sum_{i=1}^k\frac{\epsilon_i}{q_i}T_i .       \tag{2}
~~~
Clear the denominators by multiplying by $D=\prod_i q_i$ and clear the Laurent monomial by multiplying by $Z^{\sum_i a_i}$. The resulting integer polynomial $W$ has degree $2\sum_i a_i$, leading and constant coefficient $D$, and coefficient one-norm at most $D(2^k+1+2\sum_i 1/q_i)$. The top exponent in the product is strictly greater than the largest exponent on the right since $k\ge2$. The polynomial is primitive: any prime dividing its content divides $D$, and modulo a prime dividing $q_i$ just the $`i`$th trace with a nonzero coefficient survives. Its two monomials have different exponents even when strides repeat.

**Lemma.** No algebraic unit is a root of $W$.

Suppose an algebraic unit $\alpha$ satisfies (2) and let $m=\min_i a_i$. At every complex conjugate $z$ of $\alpha$ we have $1/2<|z|^m<2$. Indeed if $|z|^m\ge2$, each $|T_i(z)|\ge2-1/2=3/2$. Divide (2) by the product and take absolute values. The resulting upper bound for one is at most
~~~math
       (2/3)^k+(k/3)(2/3)^{k-1}\le8/9 .
~~~
The last expression is largest at $k=2$. Inversion preserves the equation, giving the other inequality. At a shortest stride the algebraic integer $T_i(\alpha)$ now has absolute value less than $5/2$ at every embedding. Reduction in the ring of integers modulo $q_i$ of the equation multiplied by $D$ gives $T_i(\alpha)\in q_i\mathcal O_{\mathbb Q(\alpha)}$, because $D/q_i$ is invertible modulo $q_i$. Its norm must vanish. Therefore $\alpha^{2m}=-1$ and $\alpha$ is a root of unity. Every conjugate of every remaining trace now has modulus at most two. The same norm argument sets all the traces equal to zero, contradicting $b=\pm1$. This proves the lemma in every arity, without a degree bound on $\alpha$.

The two-variable example (1) has genus one. With $u=X+X^{-1}$ and $v=Y+Y^{-1}$ its equation gives $v=(15+5u)/(15u-3)$. Adjoining $Y$ to the rational function field in $X$ gives the double cover with discriminant $v^2-4$. Its only branch points are the four simple preimages of $u=21/25$ and $u=-9/35$, where $v=2$ and $v=-2$, respectively. The poles have even order in the discriminant, and at $X=0,\infty$ one has $v=1/3$. Riemann–Hurwitz gives genus one. The unit exclusion above also applies directly in this example. [Newton polygon test for plane curves of arbitrary genus](the-directions-of-one-power-incidence-on-a-rational-curve.md#which-edges-can-occur-for-algebraic-units)

## Counting the primes at the original width

The following observation applies to any finite family $\mathcal W_n$ of primitive nonconstant integer polynomials with nonzero constant terms and no algebraic unit roots. Suppose their degrees are at most $B_n$, and their log Mahler measures are at most $H_n$. For $X=2^{n-1}$ and $2\le T\le 2^n/2$, the number of primes $X<p<2X$ at which any $W\in\mathcal W_n$ has any nonzero root $x$ with $Y_n(x)\le T$ is at most
~~~math
   2 T\,|\mathcal W_n|\,\frac{(n-1)H_n+B_n\log n}{\log X}.                 \tag{3}
~~~

For two different binary words of length $n$, trim the initial monomial from their difference and choose its leading sign positive. The resulting polynomial $F$ is monic with unit constant, possibly equal to one. It is coprime to every $W$. The nonzero integer resultant satisfies
~~~math
       \log|\mathop{\mathrm{Res}}(W,F)|\le(n-1)\log M(W)+(\deg W)\log n .
~~~
This follows by evaluating $F$ at the roots of $W$ and retaining its leading coefficient in the resultant. Any prime with $W(x)=F(x)=0$ divides the resultant. Thus the sum, over all primes in the dyad, of the probability that independent uniform binary words are different and have equal readings at some root of this one $W$ is at most the last bound divided by $\log X$. It is legitimate to choose the root after seeing the words in this upper bound. Conversely, at a fixed root with $Y_n(x)\le T$ that probability is at least $1/T-2^{-n}\ge1/(2T)$ by Cauchy–Schwarz. Summing over the polynomials proves (3). No assumption on the order is required.

For fixed $k$, denominators and $C>0$, let the signs vary and take all tuples with $\sum_i a_i\le Cn$. There are $O_{k,C}(n^k)$ polynomials. The lemma and the coefficient bound give $H_n=O(1)$ and $B_n\le2Cn$. For fixed $0<\delta<1$ the number of exceptional primes with $Y_n(x)\le p^\delta$ is $O(X^\delta n^k\log n)$, uniformly over the tuples and the roots. Taking $T=2X/n^{k+2}$ instead leaves $O(X\log n/n^2)=o(X/\log X)$ exceptional primes. This proves the density-one assertion in (1).

Arity may grow. Take $q_i$ to be the $`i`$th odd prime, allow all $2\le k\le K_n=o(n)$, all signs, and $\sum_i a_i\le Cn$. There are at most $\sum_{k\le K_n}2^{k+1}\binom{\lfloor Cn\rfloor}{k}=\exp(o(n))$ choices. Bertrand's postulate gives $\log D=O(k^2)$, sufficient for (3). Thus the exceptional count at any fixed $\delta<1$, $\delta>0$, is $X^{\delta+o(1)}$. There is also one density-one set of primes with $Y_n(x)\ge p^{1-o(1)}$ uniformly for every multiplier participating in any of these equations. Indeed if $A_n$ is the maximum of one and the factor multiplying $2T$ in (3), then $\log A_n=o(n)$. Use $T=2X/(A_n n^2)$ for large $n$, at a cost of $O(X/n^2)$ primes. These quantitative exceptions have the strength required in the finite-field formulation on this family. [Finite-field quantifiers, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

## Every prime in the two-stride example

In (1) we have $D=15$, $`\|W\|_1\le91`$ and $\deg W=2(a+b)$. If $n\ge256$ and $Y_n(x)\le e^{n/55}$ at order at least $n$, the fixed-scale inverse theorem supplies a monic irreducible nontorsion unit polynomial $P$ with $P(x)=0\bmod p$, $H=\log M(P)<3/160$ and $(\deg P)\log2\le n(1/55+10^{-7})$. The degree bound follows by counting the linearly independent initial powers at a complex root in the protected binary support. By the lemma $P$ and $W$ are coprime, so
~~~math
 \log p\le\log|\mathop{\mathrm{Res}}(P,W)|
 \le (\deg P)\log91+30nH < 0.682 n < (n-1)\log2.
~~~
This contradicts $n=\lceil\log_2p\rceil$. For $n\le255$ adding each nonzero power increases the support by at least one until it fills the prime field, giving $Y_n(x)\ge\min(p,n+1)>e^{n/55}$. [Fixed-scale inverse bound](../2026-12-15/a-short-relation-test-for-exponential-subset-growth-at-every-prime.md)

For any fixed data $k,q_i,C$ in (2), the same argument gives $Y_n(x)\ge e^{c n}$ at every eligible prime with $\sum a_i\le Cn$, for some $c>0$ depending only on those data. Indeed a sequence with $n^{-1}\log Y_n\to0$ gives $H=o(1)$ and $\deg P=o(n)$, making the resultant bound $o(n)$ for each observed equation. [Inverse estimate at small support](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

## Solutions of order above a fixed power of the prime

Take $a=b=1$ in (1), giving the fixed polynomial $W=15Z^4-8Z^3+15Z^2-8Z+15$. Primes where it has some root have dyadic proportion $3/8$. The two traces are $t_\pm=(4\pm\sqrt{241})/15$. In the real quadratic field $K=\mathbb Q(\sqrt{241})$, both $d_\pm=t_\pm^2-4$ are negative at both embeddings, and their product is $29\cdot61/225$. This product is a nonsquare in $K$, since neither it nor its quotient by 241 is a rational square. Adjoining both square roots gives degree four over $K$, with independent sign changes. An automorphism fixing a root fixes its trace, hence fixes $K$ pointwise. Of the four automorphisms over $K$, exactly three fix at least one root. Chebotarev gives the claimed proportion among the eight automorphisms of the splitting field. Outside finitely many primes every root in the prime field is nonzero. No root is a root of unity by the lemma. If any root has order at most $B=\sqrt X/\log X$, then $p$ divides the nonzero product of $`\mathop{\mathrm{Res}}(W,Z^j-1)`$ for $1\le j\le B$. Its logarithm is $O_W(B^2+B)$ by the same evaluation bound. This excludes $o(X/\log X)$ primes in the dyad.

For any $\eta_X\ge0$ tending to zero, the primes in $(X,2X)$ for which $p-1$ has a divisor in $(B,(2X)^{1/2+\eta_X}]$ number $o(X/\log X)$. This is Ford's shifted-prime divisor estimate, since the logarithmic width of this interval divided by $\log B$ tends to zero. Fix $0<\rho<\rho'<3/8$. For some fixed $\eta>0$, at least a proportion $\rho'$ of the primes in every sufficiently large dyad have a root and all their prime-field roots have order $>p^{1/2+\eta}$. Otherwise choose successively larger dyads violating this bound for $\eta=1/j$. Applying the preceding two exclusions on that sequence contradicts the proportion $3/8$. For this fixed quartic the factor multiplying $T$ in (3) is bounded absolutely as $n$ grows, since its degree and Mahler measure are fixed. With $T=2cX/n$, the proportion of primes removed is $O(c)$. Choose $c>0$ small enough that it is less than $\rho'-\rho$. This leaves at least a proportion $\rho$ with $Y_n(x)>cp/n$ for all their prime-field roots. [Shifted-prime divisor theorem, Theorems 1 and 6](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf) · [Application at the square-root scale](../2026-12-17/the-sharp-binary-prefix-rate-through-square-root-order.md#two-exceptional-sets)

The remaining unrestricted question includes high-order multipliers satisfying none of (2) in the allowed range. No coverage theorem for arbitrary multipliers follows from the unit exclusion.
