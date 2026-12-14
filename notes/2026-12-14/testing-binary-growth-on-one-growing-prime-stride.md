# Testing binary growth on one growing prime stride

For an odd prime $p$, put $n=\lceil\log_2 p\rceil$ and $a=\lfloor\log_2 n\rfloor$. For $x\in\mathbb F_p^\times$ let $V_j(x)$ be the set of binary subset sums of $1,x,\ldots,x^{j-1}$, with $`V_0=\{0\}`$, and write $Y_j(x)=|V_j(x)|$. Call $x$ eligible when its multiplicative order is at least $n$.

**Fix any sequence of primes $r=r(a)$ with $r\to\infty$ and $r/a\to0$.** The sequence is chosen before the primes $p$ or the multipliers $x$ are examined. Write $a=ru+v$, $0\le v<r$, and let $\ell_i=u+1$ for $0\le i<v$ and $\ell_i=u$ for $v\le i<r$. The following three tests admit exactly the same numerical exponents $c>0$. In each, the inequality is $Y_a(x)\ge\exp(ca)$ for every indicated $x$ at **all sufficiently large primes**.

1. Test all eligible $x$.
2. Test eligible $x$ with $p\not\equiv1\pmod r$, $Y_u(x^r)<2^u$, and unique addition from the $r$ sets $x^i V_{\ell_i}(x^r)$. Unique addition means that two tuples giving the same sum have identical entries in every set. Each individual set may have repeated binary representations.
3. Test eligible $x$ with $p\not\equiv1\pmod r$ for which a monic irreducible reciprocal noncyclotomic polynomial $R$ divides a nonzero signed polynomial of degree below $u$, $S(T)=R(T^r)$ is irreducible over $\mathbb Q$, and $S(x)=0\bmod p$. A signed polynomial has coefficients in $`\{-1,0,1\}`$.

**The shorter inequality $Y_u(x^r)\ge\exp(cu)$ on either class 2 or class 3 also admits exactly the same exponents.** Thus just one lane at the original prime suffices. The second test uses only finite cyclic groups. The third gives arithmetic witnesses for the primes and multipliers that force sharpness. In particular the collision required in the shortest lane is genuine. The irreducible noncyclotomic $R$ has an exterior root by Kronecker’s theorem. Hence $S$ has at least $r$ exterior roots and does not vanish at either $1$ or $-1$. For every sufficiently large stride the same $S$ in the third test also has a shift-two representation by an irreducible seed with the prescribed dyadic Taylor prefix of length $r-2$. The seed may have several exterior roots. [Shift-two representation for the full measure problem](a-prescribed-shift-two-prefix-for-the-full-mahler-measure-problem.md)

## The full test and its endpoint

For a nontorsion algebraic unit $\alpha$, use the same $Y_j(\alpha)$ over its number field. Concatenating words gives $Y_{j+k}\le Y_jY_k$, so

~~~math
s(\alpha)=\lim_{j\to\infty}\frac{\log Y_j(\alpha)}j
         =\inf_{j\ge1}\frac{\log Y_j(\alpha)}j,\qquad
s_*=\inf_\alpha s(\alpha).
~~~

At large eligible primes the finite quotient $\log Y_a(x)/a$ is at least $`s_*`$. If all words are distinct it equals $\log2$. Otherwise trim a nonzero signed return to a monic unit-ended polynomial $W$ of degree below $a$, and take an irreducible factor $P$ vanishing at $x$. It is a unit polynomial. A cyclotomic factor $\Phi_j$ would imply $`\mathop{\mathrm{ord}}_p x\le j\le2\varphi(j)^2<2a^2<n`$. For every signed difference $D$ of degree below $a$ with $P\nmid D$, the nonzero resultant satisfies

~~~math
|\mathop{\mathrm{Res}}(P,D)|\le a^{\deg P}M(P)^{a-1}\lt a^{3a/2}\lt p,
~~~

since its Mahler measure satisfies $M(P)\le M(W)\le\sqrt a$. The resultant cannot vanish modulo $p$. Thus the entire equality partition agrees with the one at any complex root of $P$, and the finite quotient is at least $`s_*`$. In particular the exponent $`c=s_*`$ itself is admissible if it is positive, even if no source attains the infimum. [Finite signed-return transfer](the-binary-growth-exponent-at-prime-roots-of-two.md#counting-ordinary-subsets-at-the-same-primes)

Reciprocal units already give the infimum. For a nonreciprocal irreducible unit, Smyth's theorem gives $M\ge\rho>1.3$, with $\rho$ the plastic number. The binary largest-atom estimate gives $s(\alpha)\ge I(\log M)$, where $I(h)=((1+b)\log(1+b)+(1-b)\log(1-b))/2$ and $b=\sqrt{1-e^{-2h}}$. Integration of $`\mathop{\mathrm{arctanh}}b\ge b`$ gives $I(\log M)\ge (1-M^{-2})/2>0.20$. The fixed degree-ten Salem number $\lambda_0=1.176280818\ldots$ has $s(\lambda_0)=\log\lambda_0<0.18$. Indeed its binary sums span a real interval of length $O_{\lambda_0}(\lambda_0^j)$ and their gaps are at most one by induction as $1<\lambda_0<2$. A nonzero difference between two sums has magnitude at least $C_{\lambda_0}j^{-(\deg\lambda_0-2)}$ by the algebraic norm, since the inverse conjugate gives a bounded factor and the other conjugates have modulus one. These two bounds give the claimed limiting rate. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169) · [Finite largest-atom estimate](how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md) · [The degree-ten polynomial](the-binary-growth-exponent-at-prime-roots-of-two.md)

## The same finite partition in all lanes

At a witness of the third test, $\deg S=r\deg R<ru\le a$ and $M(S)=M(R)\le\sqrt u$. The same resultant bound transfers every width-$`a`$ equality from $x$ to a root $\beta$ of $S$. Set $\alpha=\beta^r$. Since $S$ is irreducible, $1,\beta,\ldots,\beta^{r-1}$ form a basis over $\mathbb Q(\alpha)$. Write a signed difference as $\sum_{i<r}T^iD_i(T^r)$. It vanishes at $\beta$ exactly when all $D_i(\alpha)$ vanish. Each such individual condition is equivalent to $D_i(x^r)=0$, by the same width-$`a`$ transfer applied to the single lane. Thus addition from the lane sets is unique and the signed base witness gives a collision in the shortest lane. In particular

~~~math
Y_a(x)=Y_{u+1}(\alpha)^v\,Y_u(\alpha)^{r-v}.
~~~

This proves the inclusions of the test classes in the order $3\subseteq2\subseteq1$. [Field-basis count for substituted polynomials](the-worst-binary-growth-among-generators-of-the-doubling-orbit.md#producing-the-certificate-without-increasing-the-measure)

For the single-lane estimate on class 2, $p\not\equiv1\bmod r$ implies $`\mathop{\mathrm{ord}}_p(x^r)=\mathop{\mathrm{ord}}_p(x)\ge n`$. Apply the signed-return transfer directly at $y=x^r$ and width $u\le a$. The cyclotomic order bound is at most $2u^2<n$, and every relevant nonzero resultant is smaller than $p$. Hence $`\log Y_u(y)/u\ge s_*`$ even without the stronger algebraic witness in class 3.

## An unconditional lower bound at every tested multiplier

For all sufficiently large $u$, even the group-only second class satisfies

~~~math
       Y_a(x)\ \ge
       \ \exp\!\left(\frac a8
              \left(\frac{\log\log u}{\log u}\right)^3\right).
~~~

Indeed its shortest-lane collision at $y=x^r$ supplies a nontorsion unit factor of degree $d<u$. The order of $y$ equals that of $x$. The resultant argument at width $u+1$ identifies both lane partitions with evaluations at a root of the same factor. Voutier's explicit height bound gives $H=\log M>\tfrac14(\log\log u/\log u)^3$ for all sufficiently large $u$. The function $\log\log d/\log d$ is decreasing for $d\ge16$ and the finitely many smaller degrees have a uniform positive Mahler gap by bounded-height finiteness. For small positive $H$ the bound $I(H)\ge(1-e^{-2H})/2\ge H/2$ suffices, and larger $H$ are covered by monotonicity of $I$. Each lane therefore has log size at least its length times the displayed exponent per position. The lane lengths sum to $a$ and addition of distinct lane endpoints is unique. The loss in this positive estimate depends only on the short length $u$. Obtaining a constant per position as $u$ tends to infinity would settle the full cyclic problem. [Voutier, effective lower bound](https://arxiv.org/abs/1211.3110) · [All-width binary fiber estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## Primes realizing every failed exponent

Suppose $`c>s_*`$. Fix a reciprocal unit $\alpha$, of minimal polynomial $R$ and degree $d$, with $s(\alpha)<\min(c,\log2)$. Such a choice exists by the separation above. Some fixed pair of binary words at $\alpha$ agree, since otherwise its rate would be $\log2$. Their signed difference has degree below $u$ for all sufficiently large $a$. Moreover $R(T^r)$ is irreducible for every sufficiently large prime $r$. In fact the image of $\alpha$ in the free part of the unit group of $K=\mathbb Q(\alpha)$ is nonzero, hence indivisible by every sufficiently large prime. If $\beta^r=\alpha$ and $e=[K(\beta):K]<r$, the identity $`\mathop{\mathrm{Norm}}(\beta)^r=\alpha^e`$ and Bézout would make $\alpha$ an $`r`$th power in $K$. This proves the assertion.

In every large dyadic interval $(X,2X]$, completely split primes for the fixed splitting field of $R$ number $\gg_R X/\log X$ by Chebotarev's theorem. The integer $\lceil\log_2 p\rceil$ takes at most two consecutive values there, so there are at most two prescribed strides. For each such $r$, the number of primes in that interval congruent to one modulo $r$ is at most $2X/((r-1)\log(X/r))$ by Brun–Titchmarsh. Both strides tend to infinity and are $o(\log\log X)$, so this discards $o(X/\log X)$ primes. This count requires no splitting estimate uniform in the stride. [Montgomery and Vaughan, Theorem 2](https://doi.org/10.1112/S0025579300004708)

Discard also a prime if any residue root of $R$ has order at most $J=\lceil\log_2(2X)\rceil$. It divides the nonzero integer $`\prod_{j=1}^J\mathop{\mathrm{Res}}(R,T^j-1)`$, whose logarithmic absolute value is at most $Jd\log2+J(J+1)\log M(R)/2$. Only $O_R(\log X)$ primes larger than $X$ can divide it. Thus $\gg_R X/\log X$ primes remain. At any of them choose a residue root $y$ of $R$. The map $x\mapsto x^r$ is a bijection of $\mathbb F_p^\times$, so the unique $x$ with $x^r=y$ has the same order as $y$ and is eligible. It satisfies the third test. The lane formula now gives

~~~math
\frac{\log Y_a(x)}a=
\frac{v(u+1)}a\,\frac{\log Y_{u+1}(\alpha)}{u+1}
+\frac{(r-v)u}a\,\frac{\log Y_u(\alpha)}u
\ \longrightarrow\ s(\alpha)\lt c.
~~~

At the same primes $Y_u(x^r)=Y_u(\alpha)$, so the single-lane exponent also converges to $s(\alpha)$. Every failed exponent therefore fails even on the third class. All three tests and both single-lane tests have worst limiting exponent $`s_*`$ and admit precisely the positive $`c\le s_*`$. The bad primes for each proposed exponent above the infimum occupy a positive fraction of the primes in every sufficiently large dyadic interval, with the fraction allowed to depend on the exponent. Removing any set of primes of relative density zero leaves the same admissible exponents. Whether $`s_*>0`$ remains open.

The lane width $u$ can diverge arbitrarily slowly. For any $L(a)\to\infty$ with $L(a)=o(a)$, choosing a prime between $a/(2L(a))$ and $a/L(a)$ for large $a$ gives $u$ of order $L(a)$. If the lane width is bounded, the required signed base witnesses come from a fixed finite list, hence so do their irreducible factors. Such a cutoff tests only finitely many base sources in the third class. The theorem uses $u\to\infty$ to capture every fixed source whose rate is below a proposed exponent.

## The same test by repeatedly splitting into even and odd positions

Fix integers $k=k(a)$ such that $b=2^k\to\infty$ and $b=o(a)$. This time require the eligible multiplier $x$ to have **odd order**. At level $j$ the list for a residue class of positions modulo $2^j$ has length $t$ and base $z=x^{2^j}$, after its common scalar is removed. Require each split, for $0\le j<k$, to give unique addition from

~~~math
V_{\lceil t/2\rceil}(z^2),\qquad z V_{\lfloor t/2\rfloor}(z^2).
~~~

Also require a genuine collision in $V_{\lfloor a/b\rfloor}(x^b)$. Testing the full list on these marks, or testing just this shortest final list with its own length as exponent, again admits exactly the positive $`c\le s_*`$. The same holds if each test mark must have an irreducible polynomial witness $R(T^b)$ as in class 3, with $u=\lfloor a/b\rfloor$. The odd-order condition ensures that every intermediate power generates the same subgroup of the original prime field.

For a failed exponent choose a unit $\alpha$ with $s(\alpha)<\min(c,0.18)$. In the fixed field $K=\mathbb Q(\alpha,i)$ take successive square roots within $K$ until reaching a unit $\gamma$ which is not a square in $K$. This terminates by finite generation of the unit group, since $\alpha$ is nontorsion. For any square root $\delta$ of a unit $\eta$, separating even and odd positions gives $Y_{2m}(\delta)\le Y_m(\eta)^2$, so $s(\gamma)\le s(\alpha)$. By the nonreciprocal bound above the minimal polynomial $R$ of $\gamma$ is reciprocal, and $s(\gamma)<\log 2$ provides a fixed signed return.

Every $T^{2^j}-\gamma$ is irreducible over $K$ for $j\ge1$. The first quadratic is irreducible by construction. If $\beta^{2^j}=\gamma$ has full degree $2^j$, then $N_{K(\beta)/K}(\beta)=-\gamma$. This is a nonsquare since $i\in K$ and $\gamma$ is a nonsquare. Thus $\beta$ is not a square in $K(\beta)$, and adjoining its square root doubles the degree. Irreducibility over $K$ implies irreducibility over the subfield $\mathbb Q(\gamma)$; since $\gamma=\beta^{2^j}$, it follows that $R(T^{2^j})$ is irreducible over $\mathbb Q$.

Perucca's coprime-order theorem on a torus provides a fixed finite Galois extension of $K$ and a Frobenius class whose prime ideals have $\gamma$ of odd residue order. The infinite subgroup generated by $\gamma$ is Zariski dense in the connected torus $\mathbb G_m$, as required. The proof constructs the finite class explicitly in the Chebotarev argument. Hence $\gg_K X/\log X$ prime ideals in every large dyad have this property, with the implied constant also depending on $\gamma$. Ideals of residue degree greater than one account for $O_K(\sqrt X)$, and each rational prime supports at most $[K:\mathbb Q]$ of the remaining ideals. The norm estimate for $R$ used above removes the low orders at a cost of $O_R(\log X)$ rational primes. [Perucca, coprime-order theorem and its finite Frobenius class, pp. 7–8](https://arxiv.org/pdf/0712.2812#page=7)

At each remaining prime take $y$ to be the residue of $\gamma$ and let $x$ be its unique $`b`$th root **inside** $\langle y\rangle$. It has odd order equal to the order of $y$. Once $u$ exceeds the width of the fixed signed return, $R(T^b)$ has degree below $a$ and the same resultant and basis arguments give unique addition in all final lanes. This implies unique addition at every preceding binary split by fixing the entries outside that node to zero. The ratio at every node, including each final lane, is a weighted average of the two base ratios $\log Y_u(\gamma)/u$ and $\log Y_{u+1}(\gamma)/(u+1)$. They both tend to $s(\gamma)<c$, giving violations simultaneously at all levels on a positive fraction of primes in each large dyad. Conversely all intermediate bases have order at least $n$, so the finite-width transfer gives the endpoint lower bound at every node.

## A finite check of the lane formula

Take $p=100000007$, $r=3$, $x=80096876$ and $y=x^3=7474406\bmod p$. Both residues have order $50000003$. The polynomial $R=T^4-T^3-T^2-T+1$ vanishes at $y$, and $R(T^3)$ is irreducible over $\mathbb Q$. Here $Y_5(y)=31<32$ and $Y_6(y)=60$. The following are ordinary illustrative widths. The asymptotic prime test uses $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$.

| Width | Lane lengths | Direct count modulo $p$ | Product |
|---:|---|---:|---:|
| 15 | $5,5,5$ | 29791 | $31^3$ |
| 16 | $6,5,5$ | 57660 | $60\cdot31^2$ |
| 17 | $6,6,5$ | 111600 | $60^2\cdot31$ |
| 18 | $6,6,6$ | 216000 | $60^3$ |

~~~python
def counts(p, x, width):
    sums = {0}
    power = 1
    sizes = [1]
    for _ in range(width):
        sums |= {(value + power) % p for value in sums}
        sizes.append(len(sums))
        power = power * x % p
    return sizes

p, x = 100000007, 80096876
lane = counts(p, pow(x, 3, p), 6)
whole = counts(p, x, 18)
assert lane[5:] == [31, 60]
for width in range(15, 19):
    u, v = divmod(width, 3)
    expected = lane[u] ** (3 - v)
    if v:
        expected *= lane[u + 1] ** v
    assert whole[width] == expected
~~~
