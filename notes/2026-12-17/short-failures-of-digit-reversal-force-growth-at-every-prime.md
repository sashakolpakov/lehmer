# Short failures of digit reversal force growth at every prime

Let $`p`$ be prime, $`x\in\mathbb F_p^\times`$, and $`n=\lceil\log_2p\rceil`$. Write $`Y_n(x)`$ for the number of distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$. Let $`K_n(x)`$ be the inverse probability that two independent fair binary words on these sites agree. Suppose two words agree at $`x`$ and disagree at $`x^{-1}`$. Let $`m`$ be the number of positions where their bits differ and let $`D`$ be the largest of these positions minus the smallest.

**Theorem.** At every such prime, with no order restriction, if $`m\le20`$ and $`D=o(n)`$ along a sequence, then

~~~math
 Y_n(x)\ge p^{s_{\rm nr}-o(1)},\qquad K_n(x)\ge p^{0.40361289-o(1)} .
~~~

Here $`s_{\rm nr}`$ is the infimum of the asymptotic base-two support rates of binary words over nontorsion nonreciprocal algebraic units. It lies between $`0.40361289`$ and $`\log_2\theta=0.40568523\ldots`$, where $`\theta>1`$ is the real root of $`T^3-T-1`$. The prime-density restriction in the earlier full-width reversal theorem is unnecessary for these short witnesses. The rates refer to all $`n`$ bits. [Native collision exponent](../2026-12-12/optimizing-the-gaussian-bound-for-a-failure-of-digit-reversal.md) · [Definition and bounds for the support rate](../2026-12-16/the-prime-mean-of-ordinary-subset-sums-that-fail-reversal-on-additive-quadruples.md)

For a growing number of disagreements there is an explicit estimate. Put $`S=\tfrac12\ln m`$ and, for $`s>0`$, set

~~~math
 v=\sqrt{1-e^{-2s}},\qquad
 I(s)=\tfrac12[(1+v)\ln(1+v)+(1-v)\ln(1-v)].
~~~

For $`(Z,c)=(Y_n(x),s_{\rm nr})`$ and $`(K_n(x),0.40361289)`$ one has, with an absolute implied constant,

~~~math
 \ln Z\ge \min\{c,I(S)/S\}\ln p
          - O\!\left(1+S+D\ln(2+m\sqrt{n/D})\right).                  \tag{1}
~~~

The hypotheses force $`m\ge2`$ and $`D\ge1`$. In particular, when $`m\to\infty`$ and $`D(\ln m)^2=o(n)`$, both counts satisfy

~~~math
                 \ln Z\ge (2\ln2-o(1))\,\frac{\ln p}{\ln m}.
~~~

No bound on the number of distinct prime divisors of a resultant is used.

## Passing to a nonreciprocal root

Subtract the two words, remove the initial monomial, and choose the overall sign that makes the resulting integer polynomial $`F`$ monic. Then $`F`$ has degree $`D`$, unit constant coefficient, $`\lVert F\rVert_1=m`$, and $`F(x)=0`$ while $`F(x^{-1})\ne0`$. Choose any irreducible factor $`Q`$ with $`Q(x)=0`$ modulo $`p`$. It is a monic unit polynomial. If it were reciprocal up to sign, its reduction would vanish at $`x^{-1}`$ too. Thus $`Q`$ is nonreciprocal and cannot be cyclotomic. With $`\alpha`$ one of its roots, $`d=\deg Q`$ and $`H=\ln M(Q)`$, we have

~~~math
          d\le D,\qquad 0\lt H\le\ln M(F)\le\ln\lVert F\rVert_2=S .
~~~

The last inequality is Jensen's inequality and Parseval on the circle.

Use the all-prime interpolation estimate for a nonreciprocal factor of a host of coefficient one-norm $`m`$. At any length $`t\ge1`$, every residue modulo $`p`$ receives at most

~~~math
 L_t=\max\{1,e^{(t+1)H}/p\}
        \exp\!\left(Cd\ln(2+m\sqrt{t/d})\right)                       \tag{2}
~~~

distinct native binary word values at $`\alpha`$. All native equalities reduce modulo $`p`$. Hence $`Y_t(x)\ge Y_t(\alpha)/L_t`$. In a single finite-field fiber, the square of the sum of the native atom masses is at most $`L_t`$ times the sum of their squares. Summing over the residues gives $`K_t(x)\ge K_t(\alpha)/L_t`$. Appending independent fair bits only decreases the collision probability by convexity of squared norm under convolution, and can only enlarge the support. [Interpolation estimate (1), including the mixed-conjugate case](../2026-12-16/binary-word-fibers-at-an-expanding-factor-of-a-bounded-relation.md#nonreciprocal-factors-with-roots-on-both-sides-of-the-circle)

## Choosing how many bits to transfer

When $`H\le\ln2`$ take $`t=n`$. The first factor in (2) is at most four. At every width $`Y_t(\alpha)\ge2^{s_{\rm nr}t}`$ by submultiplicativity and the definition of $`s_{\rm nr}`$. The native fair-word estimate gives $`K_t(\alpha)\ge2^{0.40361289t}`$.

When $`H>\ln2`$ take $`t=\lfloor(\ln p)/H\rfloor\le n`$. This is positive since $`H\le\tfrac12\ln n<\ln p`$ for admissible words. The first factor of (2) is at most $`e^H`$. The native largest-atom inequality bounds every fair endpoint probability by $`e^{-t I(H)}`$, so both native counts are at least $`e^{t I(H)}`$. As $`I`$ is increasing and concave with $`I(0)=0`$ and supremum $`\ln2`$, we get

~~~math
 t I(H)\ge \frac{I(H)}H\ln p-\ln2
          \ge \frac{I(S)}S\ln p-\ln2 .
~~~

The function $`d\ln(2+m\sqrt{n/d})`$ increases with positive $`d`$, for example by differentiation. Substitution into (2) in both cases proves (1). [Native largest-atom inequality and concavity](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

At $`S_0=\tfrac12\ln20<3/2`$ the first seven terms of $`\sum_{j\ge1}(19/20)^j/[2j(2j-1)]`$ give $`I(S_0)>61/100`$. Thus $`I(S)/S\ge I(S_0)/S_0>0.406`$ for $`m\le20`$. This proves the fixed-weight assertion. For $`m\to\infty`$, $`I(S)\to\ln2`$. Under the stated hypothesis the loss $`D\ln m`$ is $`o(n/\ln m)`$. Also $`D\ln(2+n/D)=o(n/\ln m)`$, since $`n/D`$ grows faster than $`(\ln m)^2`$ and $`\ln(2+y)/\sqrt y\to0`$. This proves the growing-weight estimate.

## A rectangular example at the plastic number

Since $`\theta^3=\theta+1`$ and $`\theta^6=(\theta+1)^2`$, there is an equality of ordinary subset sums

~~~math
          (1+\theta)(1+\theta^2)=1+\theta^6 .
~~~

The two masks are $`\{0,1,2,3\}`$ and $`\{0,6\}`$. Reversing the powers changes their equal nonzero value by the factors $`\theta^{-3}`$ and $`\theta^{-6}`$ respectively, so they disagree at $`\theta^{-1}`$. The same failure holds at degree-one reductions at all but finitely many prime ideals of $`\mathbb Q(\theta)`$, since the nonzero reversed difference has nonzero integral norm. A positive proportion of rational primes in each sufficiently large dyad admit such a reduction by the prime ideal theorem. The marks can also have order at least $`n`$, since ideals with order below $`\lceil\log_2(2X)\rceil`$ in a dyad $`(X,2X]`$ have total log weight $`O((\ln X)^2)`$ by the norms of $`\theta^j-1`$.

Every native word lies in a box of length $`O(\theta^n)`$ at the real embedding and bounded radius at the two contracting conjugates. The lattice of algebraic integers therefore gives $`Y_n(x)\le Y_n(\theta)\ll\theta^n`$. The same upper bound holds for $`K_n(x)`$ since $`K_n(x)\le Y_n(x)`$. Thus even for two masks of this rectangular form the lower exponent is within $`0.00208`$ of optimal. This example limits improvements to the witness theorem. Obtaining a positive exponent when all short collisions survive reversal remains open.
