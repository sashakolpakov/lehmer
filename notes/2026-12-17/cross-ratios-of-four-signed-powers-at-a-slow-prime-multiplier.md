# Cross ratios of four signed powers at a slow prime multiplier

Let $`p`$ be prime, $`n=\lceil\log_2 p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`Y_n(x)`$ for the number of distinct subset sums of $`1,x,\ldots,x^{n-1}`$. Take four pairwise distinct residues $`z_i=\varepsilon_i x^{e_i}`$, where the signs are independent and the exponents are integers. Let $`U=\max_i e_i-\min_i e_i`$. Use the ordered cross ratio

~~~math
 [z_1,z_2;z_3,z_4]
 =\frac{(z_1-z_3)(z_2-z_4)}{(z_1-z_4)(z_2-z_3)}.
~~~

**Theorem.** Let $`L(t)=(at+b)/(ct+d)`$ for integer matrix entries of absolute value at most $`2^{32}`$ and nonzero determinant modulo $`p`$. If some integer $`j\ne0`$ satisfies

~~~math
 2U+|j|\le 38n,\qquad
 [z_1,z_2;z_3,z_4]=L(x^j),\qquad cx^j+d\ne0,
~~~

then $`Y_n(x)>e^{n/55}`$ at every prime. This includes either sign of $`x^j`$ and every reordering of the cross ratio. In the span bound one may replace $`2U`$ by $`U+e_{(3)}-e_{(2)}`$, where $`e_{(1)}\le\cdots\le e_{(4)}`$ are the sorted exponents with multiplicities.

There is also a simultaneous longer-window estimate. For integers $`U,J\ge1`$, among primes $`X<p\le2X`$ the number admitting even one such equality at a multiplier with $`Y_n(x)\le e^{n/55}`$, input span at most $`U`$, and $`0<|j|\le J`$ is at most

~~~math
 \exp\!\left(O\!\left(\frac{\ln X}{\ln\ln X}\right)\right)
 (U+1)^3 J\left(1+\frac{U+J}{\ln X}\right).                 \tag{1}
~~~

In particular for each fixed $`0<\delta<1/5`$ both windows can have size $`\lfloor X^{1/5-\delta}\rfloor`$ on a set of primes of relative density one. Earlier projective intersection estimates compare two cross ratios of powers or a cross ratio with rational data. Here the second reading is a nonconstant Möbius function of a power of the same multiplier. Inversion fixes the first reading and separates the second. [Projective images of a short progression](../../research/lehmer-mahler-measure/how-projective-images-separate-a-short-geometric-progression.md) · [Rational projective tests](../2026-12-09/when-projectively-compressed-powers-force-binary-growth-at-the-original-multiplier.md)

## The integral polynomial and its norm

Subtract $`\min_i e_i`$ from all four exponents, which scales all four inputs equally and leaves the cross ratio unchanged. Set $`Z_i=\varepsilon_i T^{e_i}`$ with these normalized exponents, $`N=(Z_1-Z_3)(Z_2-Z_4)`$, and $`D=(Z_1-Z_4)(Z_2-Z_3)`$. Clear denominators to form the Laurent polynomial

~~~math
 W=(cT^j+d)N-(aT^j+b)D.
~~~

Every term of $`N,D`$ uses two different input positions. Their exponents lie between the sums of the two smallest and the two largest input exponents. Multiplication by a Laurent monomial therefore gives an integral polynomial $`W_0`$ of degree at most $`U+e_{(3)}-e_{(2)}+|j|`$ with coefficient one-norm at most $`4(|a|+|b|+|c|+|d|)\le2^{36}`$. Coincident terms can only decrease these bounds.

For every nontorsion algebraic unit $`\alpha`$ conjugate to $`\alpha^{-1}`$, one has $`W_0(\alpha)\ne0`$. Indeed the four signed monomials are distinct as signed expressions since their residues were distinct. They remain distinct at $`\alpha`$, because equality at different exponents would make a nonzero power equal to a sign. Thus $`D(\alpha)\ne0`$. If $`W_0(\alpha)=0`$, the nonzero determinant of $`L`$ excludes a pole at $`\alpha^j`$. Conjugation would give the same equation at $`\alpha^{-1}`$. Inverting all four inputs fixes their cross ratio, since each difference of inverses is the negative original difference divided by the product of its two inputs. Consequently $`L(\alpha^j)=L(\alpha^{-j})`$, forcing $`\alpha^{2j}=1`$ by injectivity. This also proves that complete cancellation in $`W`$ is impossible.

Suppose $`Y_n(x)\le e^{n/55}`$. The finite-width theorem gives $`n>2\,600\,000`$. The fixed-scale inverse provides a nontorsion algebraic unit $`\alpha`$ reducing to $`x`$, conjugate to its inverse, with degree $`m\le(\ln p)/12`$ and log Mahler measure $`H<3/160`$. Its native support obeys $`n^{-1}\ln Y_n(\alpha)\le s=1/55+10^{-7}`$. Since $`W_0(x)=0`$, the nonzero integer norm of $`W_0(\alpha)`$ is divisible by $`p`$. Bounding at each embedding by the coefficient one-norm times $`\max(1,|\sigma\alpha|)^{\deg W_0}`$ gives

~~~math
 \ln p\le m(36\ln2)+(\deg W_0)H.                              \tag{2}
~~~

Apply the native row entropy estimates with $`u=k=1`$ and Gaussian parameter $`r=2`$ to this same unit. Their width condition $`2m\le n`$ follows from the inverse degree bound. [Fixed-scale inverse and support transfer](../2026-12-15/a-short-relation-test-for-exponential-subset-growth-at-every-prime.md#a-common-integer-factor-for-short-modular-relations) · [Finite-width theorem and row estimates (2)–(3)](ordinary-binary-subset-growth-through-2600000-positions.md)

The admissible entropy rate $`A`$ obeys $`H-10^{-6}\le A\le H`$, since $`z=\exp(-2\pi^2 e^{-4H})<e^{-18}`$ and the loss is at most $`\tfrac12\ln(1+2z/(1-z^3))<10^{-6}`$. The first power basis contributes $`\ln2`$ per coordinate. Hence

~~~math
 s\ge A+\frac mn(\ln2-A)
 \ge H-10^{-6}+\frac mn(\ln2-3/160).
~~~

Now $`38(\ln2-3/160)>36\ln2`$. If $`\deg W_0\le38n`$, the right side of (2) divided by $`n`$ is at most $`38(s+10^{-6})<0.6910`$. But $`\ln p/n>(1-1/n)\ln2\ge(511/512)\ln2>0.6917`$ at these widths. This proves the all-prime assertion.

## Counting the exceptional primes for longer windows

For the dyad list all nontorsion monic reciprocal irreducible unit polynomials of degree at most $`\lceil\log_2(2X)\rceil`$ and log measure at most $`3/160`$. The list has size $`\exp(O(\ln X/\ln\ln X))`$. After normalizing exponents, at least one of the four positions has exponent zero, leaving at most $`4(U+1)^3`$ ordered exponent patterns. Keep the pairwise distinct signed expressions. The signs and the bounded integer matrices contribute an absolute constant, and there are $`2J`$ choices for $`j`$. Keep matrices of nonzero integer determinant. [Bounded-measure polynomial count](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

For each listed polynomial and each such choice the nonzero norm in (2) has log absolute value $`O(\ln X+U+J)`$, irrespective of whether the modular equality occurs. At most $`O(1+(U+J)/\ln X)`$ primes in the dyad divide it. Every exceptional prime admits one of these divisibilities by the fixed-scale inverse. Summing proves (1). For equal windows $`X^{1/5-\delta}`$ this is $`X^{1-5\delta+o(1)}`$ for fixed $`0<\delta<1/5`$, which has density zero among primes. The unrestricted growth question remains open for multipliers avoiding these projective identities.

## A fixed projective image at every slow input

There is a direct test involving just the input $`x`$ and the single multiplier $`y=(x-1)/(x+1)`$. For any $`b_0>0`$ there is $`C>0`$ such that, outside $`O(X\exp(-b_0\ln X/\ln\ln X))`$ primes per sufficiently large dyad, one has, simultaneously for all $`x\in\mathbb F_p^\times`$ with $`x^4\ne1`$,

~~~math
   Y_n(x)\le e^{n/55}\quad\Longrightarrow\quad
   K_n\!\left(\frac{x-1}{x+1}\right)
                \ge p\exp(-C\ln p/\ln\ln p).                          \tag{3}
~~~

Here $`K_n`$ is the reciprocal fair binary collision probability and $`Y_n\ge K_n`$. Simultaneous slowness $`Y_n(x),Y_n(y)\le e^{n/55}`$ occurs at no more than $`\exp(O(\ln X/\ln\ln X))`$ primes per dyad. Both statements apply in particular to every eligible $`x`$ at large primes. The map has square $`x\mapsto-1/x`$, which preserves support size: inversion reverses the powers and a change of sign complements the odd-position digits up to translation. Thus the estimate also applies with the two sides of this projective change interchanged whenever both are in its stated domain.

Take the marked lift $`\alpha`$ of the slow input of order at least $`n`$, or the same-order root of unity for a smaller order. Its log Mahler measure satisfies $`H<3/160`$. Write $`\beta=(\alpha-1)/(\alpha+1)`$. We prove that no signed polynomial relation is possible at $`\beta`$, so its binary sums are distinct at every native width. A relation would make $`\beta`$ a unit with $`1/2<|\sigma\beta|<2`$ at every embedding. If $`\sigma\alpha=r e^{i\theta}`$, squaring the two bounds gives $`|\cos\theta|\le(3/10)(r+r^{-1})`$. Since $`\alpha`$ is a unit, each $`r`$ belongs to $`[e^{-H},e^H]`$. Set $`w=\sigma(\alpha+\alpha^{-1})`$. Then

~~~math
 |\mathop{\mathrm{Re}}w|\le(3/10)(2\cosh H)^2<1.22,\qquad
 |\mathop{\mathrm{Im}}w|\le2\sinh H<0.04 .
~~~

If $`u=(\mathop{\mathrm{Re}}w)^2`$ then $`0\le u<1.49`$ and $`|w^2-u|<0.1`$. Thus $`|w^2(w^2-1)|\le |u(u-1)|+0.1(|2u-1|+0.1)<0.94`$. As this holds for every conjugate, the corresponding algebraic integer is zero. It follows that $`\alpha+\alpha^{-1}=0,1`$ or $`-1`$. The first case contradicts $`x^4\ne1`$. In the other cases $`\beta^2=-1/3`$ or $`-3`$, since $`\beta^2=(w-2)/(w+2)`$ at the original embedding. Neither gives an algebraic unit. This proves the native assertion.

The bounded-measure catalogue and fair-word averaging used for four inputs now apply with one input and denominators $`(\alpha+1)^n`$. Distinct native words give nonzero integer norms of log size $`O(n^2)`$, since the field has degree $`O(n)`$ and $`|\sigma\alpha|\le2`$. This proves (3). For the stronger exceptional count suppose $`y`$ is also slow, and take its own marked lift $`\gamma`$ at the same place. It is a unit of measure below two, including at low order. The element $`(\alpha+1)\gamma-(\alpha-1)`$ is nonzero. In fact if $`\gamma=\beta`$ then all conjugates of $`\beta`$ would have moduli strictly between $`1/2`$ and $`2`$, and the preceding argument rules out such a unit. Its nonzero norm is divisible by $`p`$ and has log size $`O(n^2)`$ over the joint field. Summing over all pairs in the catalogue proves the claimed subpower bound. [Catalogue and collision-probability transfer](near-full-binary-subset-growth-at-a-cross-ratio-of-four-slow-multipliers.md#transferring-the-native-words-at-all-four-inputs)

In particular, to prove a Mahler gap it suffices to bound $`n^{-1}\ln Y_n(x)`$ below by a positive absolute constant on a density-one set of primes just for eligible $`x`$ whose projective image satisfies the lower bound in (3). If the gap failed, taking a unit of sufficiently small log measure would give arbitrarily small prescribed rates at eligible reductions on a positive proportion of primes. Those reductions meet the density-one set in (3), contradicting the proposed restricted bound. This last bound on the original multiplier remains open. [Prime-density direction of Breuillard–Varjú, Theorem 4 and its proof](https://arxiv.org/pdf/1810.13363#page=3)

The remaining comparison has an integer matrix description. Put $`m=n-1`$ and let $`A_{jk}=[T^k](1+T)^{m-j}(T-1)^j`$ for $`0\le j,k\le m`$. For $`v_x=(1,x,\ldots,x^m)^{\mathsf T}`$ one has

~~~math
              A v_x=(1+x)^m v_y,\qquad (A^2v_x)_j=2^m(-1)^j x^{m-j}.
~~~

The second identity follows by applying the same fractional linear change twice. Thus at every putative slow input covered by (3), the readings $`\epsilon^{\mathsf T}A v_x`$ of the binary vectors $`\epsilon`$ take $`p^{1-o(1)}`$ distinct values. Bounding the ordinary readings $`\epsilon^{\mathsf T}v_x`$ from this hypothesis would complete the comparison. The earlier rational-map result treats sufficiently small exponents and sufficiently large source orders; here (3) uses the explicit exponent $`1/55`$ and includes all orders above four. [Earlier modular-group orbit estimate](ordinary-subset-sums-in-the-modular-group-orbit-of-a-slow-multiplier.md) · [Bilinear separation](../2026-12-15/the-shortest-bilinear-relation-between-two-slow-prime-multipliers.md)
