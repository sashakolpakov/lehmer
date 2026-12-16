# Four algebraic corners at any two powers of a small-measure unit

Write $M(z)$ for the Mahler measure of the primitive minimal polynomial of an algebraic number $z$, with $M(0)=1$. The absolute logarithmic Weil height satisfies $h(z)=\log M(z)/[\mathbb Q(z):\mathbb Q]$ for $z\ne0$, and $h(0)=0$.

**Theorem.** For every $B\ge1$ there is a $\delta(B)>0$ with the following property. Take a nontorsion algebraic unit $\alpha$ with $\log M(\alpha)<\delta(B)$, an arbitrary algebraic integer $z$, and any two distinct nonnegative integers $i,j$. At least one of

~~~math
      z,\qquad z+\alpha^i,\qquad z+\alpha^j,\qquad z+\alpha^i+\alpha^j
~~~

has Mahler measure greater than $B$. Both indices may depend on $\alpha$, with no prescribed upper bound. In particular, as $\log M(\alpha)\to0$ the maximum of the four measures tends to infinity uniformly over all choices of the two sites and the translation. The argument gives no numerical value for $\delta(B)$.

## Every nonzero power has large degree

Put $K=\mathbb Q(\alpha)$, $F=\mathbb Q(\alpha^k)$ for a positive integer $k$, and $e=[K:F]$. The unit $u=N_{K/F}(\alpha)$ satisfies $u^k=\alpha^{ke}$. Thus $u$ has infinite multiplicative order, $h(u)=e h(\alpha)$, and

~~~math
            \log M(u)=[\mathbb Q(u):\mathbb Q]e h(\alpha)
                        \le \log M(\alpha).
~~~

At any fixed degree bound there are only finitely many minimal polynomials of units of measure at most two, and each nontorsion unit on that finite list has measure strictly greater than one by Kronecker's theorem. Consequently the degree of $u$, and hence that of $\alpha^k$, tends uniformly to infinity as $\log M(\alpha)\to0$. Inversion gives the same conclusion for all negative $k$. We will use it at $k=j-i$.

## Grouping the four terms by their phases

Suppose the theorem fails and pass to a sequence with $\log M(\alpha)\to0$ and all four measures bounded by a fixed $B$. Write $A=\alpha^i$, $B'=\alpha^j$, and use $z_0,z_1,z_2,z_3$ for the corners in their displayed order. Their exact relation and side ratio are

~~~math
              z_0-z_1-z_2+z_3=0,\qquad
              \frac{z_2-z_0}{z_1-z_0}=\alpha^{j-i}.                 \tag{1}
~~~

All four are distinct because $\alpha$ has infinite order. Passing to a subsequence, each corner is either a fixed constant or has degree tending to infinity and height tending to zero. Indeed bounded degree and bounded measure allow only finitely many minimal polynomials. Zero can occur in the fixed group. For every pair of growing corners, the height of their quotient also tends to zero. After another subsequence each such quotient either has degree tending to infinity or is one fixed root of unity. The latter assertion follows from bounded-degree finiteness and Kronecker's theorem.

Group all fixed corners together. Among the growing corners group together those with fixed root-of-unity quotient. Choose a fixed number field $E$ containing the fixed corners and all these roots of unity. In each growing group choose a representative $w_a$. The exact relation in (1) now reads

~~~math
                        c_0+\sum_a c_a w_a=0,                         \tag{2}
~~~

where $c_0\in E$ is the signed sum of the fixed corners and $c_a\in E$ is the signed sum of the fixed root-of-unity multipliers in group $a$.

Fix one embedding of $E$ in $\mathbb C$ and sample uniformly its extensions to a field containing $E,\alpha,z$. The induced distribution of the value of any element of this field is the equally weighted orbit over the chosen embedding of $E$. For any $w_a$, or $w_a/w_b$ from two distinct groups, the relative degree tends to infinity because $E$ is fixed. Bilu's theorem therefore gives the uniform angular distribution on the unit circle for each such sequence. We use the formulation over a fixed number field in [Amoroso and Plessis, Theorem 1.1](https://arxiv.org/pdf/2307.14915#page=2).

Let $U_a=\sigma(w_a)/|\sigma(w_a)|$. Then $\mathbb E U_a\to0$ and $\mathbb E(U_a\overline{U_b})\to0$ for $a\ne b$. Also $|\sigma(w_a)|\to1$ in probability. For example, the average of $|\log|\sigma(w_a)||$ over all embeddings is at most $2h(w_a)$ by the definition of height and its invariance under inversion. Restriction to the chosen embedding costs at most the fixed factor $[E:\mathbb Q]$. Equation (2) implies that $c_0+\sum_a c_a U_a\to0$ in probability, with the coefficients viewed in the fixed embedding. This expression is bounded, so its mean square tends to zero. Expanding that mean square by angular orthogonality gives

~~~math
                            |c_0|^2+\sum_a |c_a|^2=0.
~~~

It follows that the terms in each group cancel exactly, including the constant group.

If all the nonzero terms belong to a single group, then all four corners are fixed scalars times one common number, admitting a zero scalar if needed. The ratio in (1) then belongs to a fixed number field, contradicting the degree estimate for $\alpha^{j-i}$. Otherwise each group with nonzero terms needs at least two such terms to cancel. There must be two pairs and all four corners must be nonzero. Pairing terms of opposite signs in (1) would make two corners equal. Hence the only remaining pairing gives $z_3=-z_0$ and $z_2=-z_1$. Write $u=z_0$, $v=z_1$. The absolute side lengths at each embedding are the moduli of $v-u$ and $v+u$. Both $v-u=A$ and $-v-u=B'$ are units.

## Two opposite pairs are impossible

At least one of $u,v$ has growing degree. If both do, then $h(u),h(v)\to0$ and $u/v$ has growing degree, as a fixed quotient would again contradict (1). Under all embeddings $|\sigma u|,|\sigma v|\to1$ in probability, and the phase of $u/v$ tends in distribution to Haar measure on the circle. The two side lengths therefore have the joint limiting distribution of $|1-e^{it}|,|1+e^{it}|$ at a uniform angle $t$. If exactly one corner is fixed, call it $c\ne0$. Condition on each of the finitely many embeddings of $E$ as before. The joint limiting distribution in this case is $|c-e^{it}|,|c+e^{it}|$, with $c$ evaluated in that embedding. Interchanging the two sides leaves each limiting law invariant.

Taking expected positive logarithms gives

~~~math
                          h(A)-h(B')\longrightarrow0.                 \tag{3}
~~~

Here both sides are algebraic integers, so the heights are precisely the averages of their positive archimedean logarithms. To justify the unbounded test function, at every embedding use

~~~math
       \log^+|u\pm v|\le\log2+\log^+|u|+\log^+|v|.
~~~

The expectations of the last two terms at growing corners tend to zero. A fixed corner contributes at most the maximum positive logarithm of its finitely many conjugates. Thus the positive logarithms are uniformly integrable, also conditionally over any embedding of $E$. Equivalently, for any events of probability tending to zero their contribution to these expectations tends to zero. One may therefore pass to the limit using bounded truncations. The symmetry just proved gives (3).

Since both sides are powers of the same number, (3) implies

~~~math
                   h(B'/A)=|j-i|h(\alpha)=|h(B')-h(A)|\to0.
~~~

In particular $|\sigma(B'/A)|\to1$ in probability, again by the bound from the height of a number and its inverse. But $|\sigma(B'/A)|=|\sigma(v+u)|/|\sigma(v-u)|$. In either joint limiting law, this ratio differs from one by a fixed positive amount on an open arc of positive Haar measure where the denominator is bounded away from zero. In the fixed-corner case this uses $c\ne0$ and applies at each of its finitely many embeddings. This contradicts convergence to one and finishes the proof.

For the binary collision application, given a width $n$ one may choose a corner of maximal measure. If it is a nonzero nonunit then all binary word values at that corner are distinct. For a unit of measure $M$, the native collision probability is at most $2^{-n}\big(\sum_{k\in\mathbb Z}2^{-M^2 k^2}\big)^n$. Thus along any such small-measure sequence some corner has native collision probability at most $2^{-n}\exp(o(n))$, uniformly over all two-site faces of the original word. [Coefficient-domain Gaussian estimate](../2026-12-15/the-product-of-two-full-width-binary-counts-at-a-rational-difference.md#a-native-collision-estimate-in-both-inputs)
