# A square-root lower bound for ordinary binary subset sums below square-root order

Let $`S_n(x)=\{\sum_{j=0}^{n-1}\epsilon_j x^j:\epsilon_j\in\{0,1\}\}\subseteq\mathbb F_p`$. Take $`n=\lfloor\log_2p\rfloor`$. For every prescribed function $`\eta(p)\ge0`$ tending to zero, there is a set of primes of relative density one on which, simultaneously for all $`x`$ with $`(\log_2p)^2\le\mathop{\rm ord}_p(x)\le p^{1/2+\eta(p)}`$,

```math
                |S_n(x)|\ \ge\ p^{1/2-o(1)}.                             \tag{1}
```

More precisely, the probability that two independent fair words have the same value at the *one prescribed element* is at most $`p^{-1/2+o(1)}`$, uniformly on that set. The exceptional set and the error may depend on the prescribed function. The order interval includes $`p^{1/3}<\mathop{\rm ord}_p(x)\le\sqrt p`$. Orders above the stated upper endpoint and the density-zero set of primes remain outside (1).

## Comparing a single reading with a complex root of unity

Fix $`C>0`$ and set $`n=\lfloor C\ln p\rfloor`$ or $`\lceil C\ln p\rceil`$. Write $`c_p(x)`$ for the fair binary collision probability at $`x`$, and $`c^\circ_n(m)`$ for the same probability at a primitive complex $`m`$th root. For each fixed $`0<\delta<\min(1/2,C\ln2)`$, all but $`o(X/\ln X)`$ primes in $`(X,2X]`$ satisfy

```math
 0\ \le\ c_p(x)-c^\circ_n(m)\ \le\ p^{-\delta}
 \qquad\big(m=\mathop{\rm ord}_p(x)\le p^{1/2+\eta(p)}\big) .            \tag{2}
```

The same prime set works for every element in the order range, including small orders where the native collision probability may be large. At orders $`m\ge(\log_2 p)^2`$, one has $`\varphi(m)>n`$ for large $`p`$. Then distinct binary words already have distinct native values, so $`c^\circ_n(m)=2^{-n}`$. Taking fixed exponents approaching $`1/2`$ yields (1) by Cauchy–Schwarz. To obtain one density-one set for the moving exponent, increase its index in the sequence only once the exceptional fraction in every subsequent dyadic interval is below the reciprocal of that index. More generally one may take $`m\ge n g(n)`$ for any prescribed $`g(n)\to\infty`$, using the uniform native peak bound $`2^{-n+o(n)}`$. [Native prefix estimate](../../solved-conjectures/research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md)

## Two independent words and their irreducible factors

Fix a dyad and one of its $`O_C(1)`$ possible widths. For two independent fair words, their difference $`W`$ is the zero polynomial with probability $`u=2^{-n}`$. Condition on $`W\ne0`$. Write $`b_{p,x}=\Pr(W(x)=0\mid W\ne0)`$, and for each monic irreducible $`P`$ set $`a_P=\Pr(P\ \text{divides}\ W\mid W\ne0)`$, where divisibility is over the integers. Equivalently $`a_P`$ is the conditional probability that $`P`$ divides the difference. Write $`a_{p,x}`$ for the greatest $`a_P`$ over factors with $`P(x)=0\bmod p`$, using zero for an empty list. The averaged resultant bound gives

```math
 \sum_{X\lt p\le2X}\sum_{x\ne0} b_{p,x}(b_{p,x}-a_{p,x})
 \le \frac{3n\ln(2n)}{\ln X}.                                           \tag{3}
```

For two independent nonzero differences, two distinct rational irreducible factors can meet after reduction at only $`O(n\ln n/\ln X)`$ pairs $`(p,x)`$ on the dyad. This follows from the nonzero discriminant of the squarefree part of their product. Assign one vanishing factor to each difference at a modular zero. The probability of two different assignments is at least the summand in (3). Averaging gives the estimate. [Averaged resultant inequality and its proof](../../solved-conjectures/research/lehmer-mahler-measure/an-averaged-resultant-bound-for-full-length-prime-field-collisions.md#a-discriminant-budget-for-disagreement)

Choose $`\delta<s<\min(1/2,C\ln2)`$ and put $`t=X^{-s}`$. Since $`0\le b_{p,x}-a_{p,x}\le b_{p,x}`$, all but $`O_C(X^{2s}\ln\ln X)`$ pairs satisfy $`b_{p,x}\le a_{p,x}+t`$. The union of their exceptional primes has density zero. A factor with positive $`a_P`$ has degree below $`n`$ and, apart from $`T`$, is a monic unit polynomial by the first and last nonzero coefficients of the signed difference. The factor $`T`$ contributes to no nonzero modular reading.

If $`a_P>t`$, the unconditioned native collision probability modulo $`P`$ is $`u+(1-u)a_P\ge(1-u)t`$. On the other hand, writing $`\vartheta(v)=\sum_{j\in\mathbb Z}e^{-vj^2}`$, the signed Gaussian bound gives a native collision probability at most $`2^{-n}\vartheta(M(P)^2\ln2)^n`$. Since $`s<C\ln2`$ and $`\vartheta(v)\to1`$ as $`v\to\infty`$, every such $`P`$ satisfies $`M(P)\le B_{C,s}`$ for a constant independent of degree and prime. Thus every possible nontorsion factor with $`a_P>t`$ on this dyad is on one list of at most $`\exp(O_{C,s}(\ln X/\ln\ln X))`$ polynomials. Here we use the research estimate for the number of integral polynomials of bounded Mahler measure and degree at most $`O_C(\ln X)`$. A subexponential count in degree suffices for the qualitative conclusion. [Gaussian collision bound](../../solved-conjectures/research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md) · [Bounded-measure polynomial count and proof](counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

## Excluding the orders of nontorsion reductions

Set $`L=\ln X`$. For $`Y=\sqrt X\exp(-L/\sqrt{\ln L})`$, consider the product of the absolute values of $`\mathop{\rm Res}(P,T^j-1)`$ over the nontorsion list and integers $`1\le j\le Y`$. All factors are nonzero integers. For degree $`d`$ and logarithmic measure $`H`$, the logarithm of each factor is at most $`d\ln 2+jH`$. The logarithm of the product is consequently at most

```math
 \exp(O_{C,s}(L/\ln L))\,O_{C,s}(Y L+Y^2)=o(X).
```

Any prime in the dyad at which one of these polynomials has a root of order at most $`Y`$ divides the product. This costs $`o(X/\ln X)`$ primes across the entire list.

Put $`Z=(2X)^{1/2+\sup_{X<p\le2X}\eta(p)}`$. At all sufficiently large $`X`$ one has $`Y\le\sqrt{2X}`$, $`2Y\le Z\le Y^2`$, and $`v=\ln(Z/Y)/\ln Y\to0`$. Any order between $`Y`$ and $`Z`$ is a divisor of $`p-1`$. Ford's Theorem 6 for the shift $`-1`$ bounds the number of such primes by $`O(H(2X,Y,Z)/\ln X)`$, where $`H`$ counts integers with a divisor in that interval. Theorem 1(v) bounds $`H(2X,Y,Z)/X`$ by $`O(v^\theta/\ln^{3/2}(2/v))`$ for an absolute $`\theta>0`$. This excludes another $`o(X/\ln X)`$ primes. This order argument appeared previously for a moving list of algebraic factors. The subexponential bound on the size of the list here allows a fixed collision exponent arbitrarily close to one half. [Ford, Theorems 1(v) and 6](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf) · [Earlier order exclusion](../2026-12-09/which-frobenius-data-survive-all-power-tests-of-a-moving-low-rank-catalogue.md)

At a remaining prime consider *any* element of order $`m\le p^{1/2+\eta(p)}`$. No nontorsion $`P`$ vanishing there can have $`a_P>t`$. If $`P=\Phi_r`$ occurs, $`\varphi(r)<n`$ gives $`r=O(n^2)<p`$ by the elementary totient bound. Reduction is separable and its roots have exact order $`r`$, so $`r=m`$. Consequently $`a_{p,x}\le\max(t,a_{\Phi_m})`$. Native collisions modulo $`\Phi_m`$ always give modular collisions. Removing the conditioning therefore gives

```math
 0\le c_p(x)-c^\circ_n(m)=(1-u)(b_{p,x}-a_{\Phi_m})\le 2t.
```

This implies (2) because $`s>\delta`$. At the standard width, (1) follows from $`|S_n(x)|\ge1/c_p(x)`$. On the affine graph with edges $`z\mapsto xz`$ and $`z\mapsto xz+1`$, the squared Hilbert–Schmidt norm of the $`n`$-step transition matrix equals $`p c_p(x)`$, since its rows are translates of the binary distribution. Thus (1) also comes from a bound of $`p^{1/2+o(1)}`$ for that squared norm over the same prime and order range.

## Why the same exponent cannot hold at unrestricted orders

There is a fixed $`h>0`$ such that a positive lower proportion of primes in every sufficiently large dyadic interval have an element of order greater than $`p^{1/2+h}`$ with *fewer than* $`p^{1/4}`$ binary subset sums at width $`\lfloor\log_2p\rfloor`$.

Use the real root $`\lambda>1`$ of Lehmer's polynomial

```math
 P(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1.
```

For $`v=T+T^{-1}`$, the quotient $`T^{-5}P(T)`$ is $`Q(v)=v^5+v^4-5v^3-5v^2+4v+3`$. Its signs at $`-2,-3/2,-1,0,1`$ alternate starting with minus. Moreover $`Q(2)=-1`$ and $`Q(59/50+50/59)>0`$. Hence four roots lie strictly between $`-2`$ and $`2`$ and the fifth lies between $`2`$ and $`59/50+50/59`$. Consequently $`P`$ has exactly one root of modulus greater than one, and $`1<\lambda<59/50<2^{1/4}`$.

At the expanding embedding, the native binary sums at $`\lambda`$ lie in an interval of length $`O_\lambda(\lambda^n)`$. At every other embedding they have magnitude at most $`n`$. Counting points of the fixed Minkowski lattice of $`\mathbb Z[\lambda]`$ in this box gives $`O_\lambda(n^{10}\lambda^n)`$ sums. At each prime with a residue-field root $`x`$ of the minimal polynomial, reduction sends the native support onto $`S_n(x)`$. Therefore $`|S_n(x)|\le p^{\log_2\lambda+o(1)}<p^{1/4}`$.

The primes splitting completely in the normal closure of $`\mathbb Q(\lambda)`$ have a fixed positive dyadic proportion $`b`$ by Chebotarev. Use the preceding norm product for this single source to discard roots of order at most $`Y`$. In Ford's estimate take $`Z=(2X)^{1/2+h}`$ with fixed small $`h>0`$. Now $`v\to2h`$, so the upper limiting proportion discarded tends to zero as $`h\downarrow0`$. Choose $`h`$ to make it less than $`b/2`$. This leaves a positive lower proportion of primes with the asserted large order and small support. It shows why a uniform positive exponent for Lehmer would have to be smaller in this range. [High-order reductions of fixed units](../../solved-conjectures/research/lehmer-mahler-measure/joint-binary-recovery-by-generators-of-one-exact-order.md#constructing-the-groups-and-recovering-the-word)
