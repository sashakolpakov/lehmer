# Rounding the rational span of prime collision rows

Let $`n=\lceil\log_2 p\rceil`$ for an odd prime $`p`$, and let $`Y_n(x)`$ count the ordinary subset sums of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$ for $`x\ne0`$. For an integral row $`u`$ of length $`n`$ write $`e_x(u)=\sum_{i=0}^{n-1}u_i x^i`$. Suppose $`u_1,\ldots,u_k`$ are rows with $`e_x(u_j)=0`$, and put

~~~math
 V=\mathop{\mathrm{span}}_{\mathbb Q}(u_1,\ldots,u_k),\qquad
 w=\frac1n\sum_{j=1}^k\|u_j\|_2^2.
~~~

**Theorem.** If some $`z\in V\cap\mathbb Z^n`$ has $`e_x(z)\ne0`$, then with an absolute constant $`c>0`$,

~~~math
                   \ln Y_n(x)\ \ge\ \frac{c n}{\ln(2+w)}.                 \tag{1}
~~~

Full rational row rank suffices. Rows taken from binary collisions have squared norm equal to Hamming weight. Thus a full basis with bounded average weight forces exponential ordinary growth, even if individual weights grow. For signed rows forming any basis of their span, $`w\le n`$. Along a sequence with $`\ln Y_n(x)=o(n/\ln n)`$, every integral vector in the rational span of **all** signed returns must therefore evaluate to zero. The theorem applies at every multiplier, with no order restriction.

## Rounding and counting

We prove a version for any homomorphism $`e:\mathbb Z^N\to G`$ to an abelian group. Write $`Y=|e(\{0,1\}^N)|`$. Suppose the integral rows $`u_j`$ lie in the kernel, $`V`$ is their rational span and $`w=N^{-1}\sum_j\|u_j\|_2^2`$. Take any finite nonempty $`S\subseteq e(V\cap\mathbb Z^N)`$. Each element has a representative $`z=\sum_j t_j u_j\in\mathbb Z^N`$. Round the real coefficients $`t_j`$ independently to their two adjacent integers, choosing probabilities to preserve their means. The rounding errors have variance at most $`1/4`$. The residual $`v=z-\sum_j\mathop{\mathrm{round}}(t_j)u_j`$ is integral, has the same image as $`z`$, and satisfies

~~~math
           \mathbb E\|v\|_2^2\le \tfrac14\sum_j\|u_j\|_2^2=Nw/4 .
~~~

Choose an outcome within this bound for each element of $`S`$. For any integer $`D\ge1`$ decompose its representative into digits from $`[-D,D]`$ and an exceptional vector equal to $`v`$ on coordinates with $`|v_i|>D`$ and zero elsewhere. The bounded digits have at most $`Y^{\lceil\log_2(2D+1)\rceil}`$ images by translating every digit by $`D`$ and using its binary expansion. For $`t>0`$, summing the weights $`\exp(-t\|v_{\rm exc}\|_2^2)`$ over possible exceptional vectors gives the uniform inequality

~~~math
 \ln|S|\le \lceil\log_2(2D+1)\rceil\ln Y+
 N\left(\frac{tw}{4}+\ln\left(1+2\sum_{a>D}e^{-ta^2}\right)\right).       \tag{2}
~~~

In particular, if $`\ln|S|\ge\beta N`$ with $`0<\beta\le1`$, put $`A=(1+w)/\beta`$, $`t=1/(2A)`$ and $`D=\lceil2\sqrt{A\ln(64A/\beta)}\rceil`$. The first error per site in (2) is at most $`\beta/8`$. In the second, $`2\sum_{a>D}e^{-t a^2}\le2e^{-D^2/(4A)}\sqrt{\pi A}\le\beta/16`$ by comparison with the Gaussian integral. Therefore

~~~math
            \ln Y\ge\frac{3\beta N}{4\lceil\log_2(2D+1)\rceil}
                    \gg\frac{\beta N}{\ln(2+(1+w)/\beta)} .              \tag{3}
~~~

The last constant is absolute since $`1/\beta\le A`$. In the prime case the nonzero image of the saturated lattice $`V\cap\mathbb Z^n`$ is the whole additive group. Use $`|S|=p`$ and $`\ln p/n\ge(\ln2)/2`$ to get (1). Along $`w\to\infty`$ and $`n\to\infty`$, (2) also gives $`\ln Y_n(x)\ge(2(\ln2)^2-o(1))n/\ln w`$. Indeed take $`t=1/[(1+w)\ln(2+w)]`$ and $`D=\lceil4\sqrt{1+w}\ln(2+w)\rceil`$. Both error terms per site tend to zero by the same Gaussian estimate, and $`\ln(2D+1)\sim(\ln w)/2`$.

## Cyclic resultants measured by actual collisions

Fix $`1\le b\le n`$. Let $`\mathcal W`$ be all differences of binary words of width $`n`$ having equal endpoint at $`x`$, viewed as polynomials. Form the additive group of the quotient ring

~~~math
          G_b=\mathbb Z[T]/(T^b-1,\ W:\ W\in\mathcal W).
~~~

Its width-$`n`$ binary support has size at most $`Y_n(x)`$ because each original fiber maps to one element. For every $`s\mid b`$, let $`w_s`$ be the smallest weight of a return $`W\in\mathcal W`$ with $`W(\zeta_s)\ne0`$, using a primitive complex $`s`$th root. If no such return exists, all original equalities hold at $`\zeta_s`$. Its first $`s`$ powers are distinct roots of unity, giving $`Y_n(x)\ge\exp(s/5)`$. [Entropy of distinct roots of unity](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md)

Suppose all $`w_s`$ are finite, and put $`w_*=2+(2n)^{-1}\sum_{s\mid b}\varphi(s)w_s`$. The group $`G_b`$ is finite. If $`\ln|G_b|\ge\beta n`$, $`0<\beta\le1`$, then

~~~math
                 \ln Y_n(x)\gg\frac{\beta n}{\ln(2+(1+w_*)/\beta)}.       \tag{4}
~~~

To prove it, use $`N=2n`$ and start with all $`2n-b`$ fitting shifts of $`T^b-1`$. These independent relations cost $`2(2n-b)`$ in squared norms. Over $`\mathbb Q`$ their span is the kernel of passing to coefficients modulo $`T^b-1`$. Append shifts $`T^iW`$, $`0\le i<b`$, processing the returns in increasing order of weight. All shifts fit. In the rational quotient their span for one $`W`$ is the ideal generated by $`W`$. The rational quotient is the product of the fields $`\mathbb Q(\zeta_s)`$ for $`s\mid b`$. At the first return nonzero on the component $`s`$, the span gains the entire component, of dimension $`\varphi(s)`$. Selecting independent rows therefore finishes a basis at additional total cost exactly $`\sum_{s\mid b}\varphi(s)w_s`$. Full rank gives finiteness of the group generated by these finitely many coordinates and relations, and hence of $`G_b`$. The length-$`2n`$ coordinates generate $`G_b`$ because its first $`b`$ powers generate additively. Apply (3) with $`S=G_b`$ and rate $`\beta/2`$. Its width-$`2n`$ binary support is at most the square of its width-$`n`$ support by splitting the positions in half. This proves (4).

Suppose $`P`$ is the monic reciprocal minimal polynomial of a nontorsion unit. If it divides every return in $`\mathcal W`$, this finite group surjects onto $`\mathbb Z[T]/(P,T^b-1)`$. The order of the latter group is the absolute cyclic resultant, by multiplication by $`T^b-1`$ in the monic power basis. Thus the finite cusp derivative $`C_b'(0)=b^{-1}\ln|\mathop{\mathrm{Res}}(P,T^b-1)|`$ supplies the lower bound for $`\ln|G_b|/b`$. At a period comparable to $`n`$, a positive lower bound for this derivative and a bounded totient-weighted mean witness weight in (4) give exponential growth at the original multiplier. The argument leaves open whether such bounds, or a bounded-cost family satisfying (1), must exist when ordinary growth is small. [Cusp derivative formula](cusp-values-and-the-logarithmic-radial-derivative-of-a-candidate-euler-product.md#recovering-the-measure-from-the-perturbation)

## Retaining torsion when a cyclotomic direction survives

Let $`C=\prod_{s\mid b,\ w_s=\infty}\Phi_s`$, using $`C=1`$ for an empty product. Inequality (4) still holds when $`\ln|G_b|`$ in the hypothesis is replaced by the log order of the torsion subgroup of $`G_b`$, and the sum in $`w_*`$ is over finite $`w_s`$ only. Indeed the $`\mathbb Z`$-span of **all** the shifts used above is the kernel of the surjection $`\mathbb Z^{2n}\to G_b`$. The binomial shifts give integral division by $`T^b-1`$, and the first $`b`$ shifts of each $`W`$ generate its ideal in the integral quotient. The rational span of the selected basis is the rational span of this kernel. An integral vector in that span has torsion image, and every lift of a torsion element lies there. Thus (3) applies with $`S`$ the torsion subgroup, with the same basis costs.

When a native $`P`$ divides all returns, the torsion subgroup has order at least $`|\mathop{\mathrm{Res}}(P,(T^b-1)/C)|`$. Indeed $`C`$ kills the free rational quotient, whose only surviving components are the fields indexed by the factors of $`C`$. Hence $`CG_b`$ is torsion and surjects onto $`CA`$ for $`A=\mathbb Z[T]/(P,T^b-1)`$. Its index in $`A`$ is $`|A/CA|=|\mathop{\mathrm{Res}}(P,C)|`$, by $`C\mid T^b-1`$. Multiplicativity of resultants gives the claim.
