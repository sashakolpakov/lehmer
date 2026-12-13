# The lag-two sumset test at signed fourth roots of Salem numbers

Let $p$ be prime, $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$, $m=\lfloor a/2\rfloor$, and let $\Sigma_b(z)$ denote the distinct subset sums of $1,z,\ldots,z^{b-1}$, including zero. At $z$ the test is
```math
                 |\Sigma_{2m}(z)|^4>|\Sigma_m(z^2)|^5 .                 \tag{S}
```
The lag-two question asks for (S) at $x$ or $x^4$. Suppose $\alpha$ is fixed and some conjugate of $\alpha^4$ equals $\lambda$ or $-\lambda$ for a Salem number $\lambda>1$. If $\deg\lambda\le44$, **at every sufficiently large prime with a scalar reduction $x$ of $\alpha$, at least one of $x,x^4$ passes**. The cutoff here may depend on the fixed $\alpha$. There is also a single cutoff for all eligible $x$ whose native lift upon failing (S) at $x$ has this family property. [Finite sumset test, native lift and height cap](a-five-fourths-sumset-test-on-a-squaring-cycle.md)

## Classifying the possible failures

Choose an embedding with $\alpha^4=\pm\lambda$ and write $F=\mathbb Q(\lambda)\subset\mathbb R$. Binary coincidences on the two lists at either endpoint agree exactly with those in characteristic zero for all sufficiently large reducing primes of the fixed $\alpha$. Indeed a signed word $P(\alpha^k)$ of width at most $2m$, for $k=1,2,4,8$, has absolute norm at most $(2m)^{\deg\alpha}\exp(2mkH(\alpha))$ where $H=\ln M$ is logarithmic Mahler measure. This is less than $p$ eventually. Reduction preserves equality and a modular zero of a nonzero algebraic integer would force norm divisibility by $p$.

If $\mathbb Q(\alpha)\ne\mathbb Q(\alpha^2)$ then $1,\alpha$ are linearly independent over the latter field. Even and odd positions therefore give $|\Sigma_{2m}(\alpha)|=|\Sigma_m(\alpha^2)|^2$, passing (S) for every $m\ge1$. It remains to assume the fields equal. Put $t=\alpha^2$, so $t^2=\pm\lambda$. If $t\notin F$, then $\alpha=A+Bt$ with $A,B\in F$, since $\mathbb Q(\alpha)=F(t)$. Squaring and comparing coefficients of $1,t$ gives
```math
                2AB=1,\qquad A^2+B^2t^2=0.                             \tag{1}
```

If $\alpha^4=\lambda$, (1) is impossible over the indicated real embedding. Thus $t\in F$ and $\alpha\in F$. It equals $\pm\mu$ for $\mu=\lambda^{1/4}\in F$. If $\alpha^4=-\lambda$, then $t\notin F$ since its square is negative. Formula (1) gives $\mu=\sqrt\lambda=A/B=2A^2>0$ and $(2A)^2=2\mu$. Thus $F=\mathbb Q(\mu)$, $2\mu$ is a square in $F$, and $t=\pm i\mu$. We have $\mathbb Q(\alpha)=F(i)$ and $\alpha=\zeta_8^j\sqrt\mu$ with $j$ odd. Conversely if $\sqrt\lambda=\mu\in F$ and $2\mu$ is a square in $F$, all four roots of $-\lambda$ lie in $F(i)$, by $`\sqrt\mu\,\zeta_8=(1+i)\sqrt{2\mu}/2`$. Their squares generate $F(i)$ because they are $\pm i\mu$ and their fourth power generates $F$.

In either case $\mu\in F$ is Salem and $\mathbb Q(\mu)=F$. Indeed a positive power of $\mu$ equals $\lambda$, so all embeddings are indexed by those of $F$. Exactly one takes $\mu$ outside the unit circle, one inside, and all others have modulus one. The minimal polynomial has a nonreal root on the unit circle, whose complex conjugate is its inverse, so that irreducible polynomial is reciprocal. Its unique interior root is therefore $\mu^{-1}$. The unit property also follows by taking a root of a unit. For each positive $k$ one has $\mathbb Q(\mu^k)=F$: an embedding fixing $\mu^k$ would have to take $\mu$ to a number of modulus $\mu>1$, which occurs just once.

## The two numerical thresholds

For a positive integer power $u$ of a Salem number (including a positive Salem root in the same field by the preceding paragraph), the exact asymptotic growth is
```math
           \lim_{b\to\infty} b^{-1}\ln|\Sigma_b(\pm u)|
                          =\min(\ln u,\ln2).
```
For $u>2$ domination of the leading term gives distinct sums. For $1<u\le2$ the gaps in the sorted sums are at most one by induction on the new translated copy, and the span grows like $u^b$. The native lattice count gives the matching upper bound $(6b)^{\deg u}u^{b-1}$, using the single expanding conjugate. Complementing the odd-index bits translates the set and handles the sign. Hence the limiting ratio $\ln|\Sigma_{2m}(\pm u)|/\ln|\Sigma_m(u^2)|$ is $2\min(\ln u,\ln2)/\min(2\ln u,\ln2)$. It lies below $5/4$ exactly when $u<2^{5/8}$. Equality is impossible for an algebraic unit. [Real Salem-power growth and finite transfer](a-five-fourths-sumset-test-on-a-squaring-cycle.md#two-consecutive-tests-can-fail)

In the positive fourth-power case with the equal fields, the tests are at $\pm\mu$ and $\mu^4$. Both eventually fail exactly when $\mu<2^{5/32}$. In the negative case with the equal fields, the endpoint $\alpha^4=-\mu^2$ eventually fails exactly when $\mu<2^{5/16}$. In this range the start also fails. In fact $H(\alpha)=H(\mu)$ by $\alpha^2=\pm i\mu$ and $[\mathbb Q(\alpha):\mathbb Q]=2[F:\mathbb Q]$. Thus $\ln|\Sigma_{2m}(\alpha)|\le2m\ln\mu+O_\alpha(\ln m)$ by the native lattice bound. At $\alpha^2=\pm i\mu$ the even and odd positions lie on two independent real and imaginary axes. The denominator size is exactly the product of the two subset-sum counts at $-\mu^2$ of lengths $\lceil m/2\rceil$ and $\lfloor m/2\rfloor$. Since $\mu^2<2$ here, its logarithm is $2m\ln\mu+o(m)$. The ratio at the start tends to one since the numerator also contains the even-position sums. At either threshold equality would give a positive power of a unit equal to $32$, a nonunit. [Native lattice count for binary endpoints](counting-failing-weighted-multipliers-in-a-fixed-multiplicative-group.md)

## Local obstructions in the Salem catalogue

The list of Salem numbers below $1.3$ is complete through degree 44. Its first entry exceeds $1.176$, which is above $2^{5/32}$. Its first twelve entries lie below $2^{5/16}=1.2418578\ldots$, and entry 13 exceeds $1.252$. For each of the first twelve minimal polynomials $f$, the table gives an odd prime $l$, a root $r\bmod l$, and its nonzero derivative. In every row $(2r)^{(l-1)/2}=-1\bmod l$. [Mossinghoff, *Small Salem Numbers*, catalogue dated June 1, 2026](https://github.com/mossinghoff/Mahler-Measure-Database/blob/598fbc5ba96de6094a67e9a928a6f48f4055e02c/SalemList.txt)

| Catalogue entry | Degree | $l$ | $r$ | $f'(r)\bmod l$ |
|---:|---:|---:|---:|---:|
| 1 | 10 | 23 | 17 | 3 |
| 2 | 18 | 59 | 25 | 13 |
| 3 | 14 | 19 | 6 | 16 |
| 4 | 14 | 11 | 3 | 7 |
| 5 | 10 | 47 | 11 | 26 |
| 6 | 18 | 107 | 9 | 37 |
| 7 | 10 | 17 | 3 | 11 |
| 8 | 20 | 53 | 24 | 49 |
| 9 | 22 | 67 | 39 | 53 |
| 10 | 16 | 23 | 15 | 19 |
| 11 | 26 | 17 | 11 | 2 |
| 12 | 12 | 31 | 22 | 24 |

For exact checks of the cutoffs use $f_1(117/100)<0$, $f_{12}(1241/1000)>0$ and $f_{13}(1242/1000)<0$. Each monic Salem polynomial has exactly one real root above one, and these signs locate it on the required side. Integer powers give $(117/100)^{32}>32$ and $(1241/1000)^{16}<32<(1242/1000)^{16}$.

To reproduce the certificate, append to each listed half coefficient vector its reversal omitting the central coefficient. Evaluate the resulting reciprocal polynomial and its derivative at $r$ by Horner's rule, then apply repeated squaring to $2r$. Hensel lifting the simple root embeds $F=\mathbb Q(\mu)$ in $\mathbb Q_l$ with $\mu\equiv r$. A square root of $2\mu$ would be an $l$-adic unit and would reduce to a square root of $2r$, which the table excludes. As $\deg\mu=\deg\lambda$, these checks exhaust both low-threshold cases in the claimed degree range.

Finally consider an eligible odd-order multiplier $x$ with both $x,x^4$ eligible, whose native label at a failure of (S) at $x$ is in this signed Salem fourth-power family. Uniformly at sufficiently large $p$, simultaneous failure would force $H(\alpha^4)<\tfrac12\ln(19/5)$ because the fourth-power relation lifts to the two native endpoints, and failure at the second endpoint gives that cap. Hence the degree-$`\le44`$ Salem number $\lambda$ has bounded measure. There are only finitely many such monic irreducible polynomials, by the elementary coefficient bound $|f_j|\le 2^{44}M(f)$. The permissible $\alpha$ therefore form a finite set, so the fixed-source cutoff can be chosen uniformly for this native family. For arbitrary fixed reductions, the first assertion holds with the stated source-dependent cutoff. [Lifting a fixed power relation and the sharper height cap](a-five-fourths-sumset-test-on-a-squaring-cycle.md)

## Signed fourth roots of Pisot units in every degree

The lag-two conclusion also holds for signed fourth roots of Pisot units, with **no degree bound**. For a fixed algebraic source it holds at all sufficiently large scalar reductions. There is one cutoff working for the entire native family at eligible odd-order inputs.

Indeed the quartic field calculation (1) used only that $\lambda>1$ is real. In the equal-field cases $\mu\in F$ is a positive root of $\lambda$ generating the same field. If $\lambda$ is Pisot, all other conjugates of $\mu$ have modulus below one, so $\mu$ is Pisot. Siegel's theorem gives $\mu\ge\rho_0$, the real root above one of $X^3-X-1$. Here $\rho_0>5/4$ since the cubic is negative at $5/4$, and $(5/4)^{16}>32$. Consequently $|\alpha^4|$ at the selected embedding equals $\mu^4$ or $\mu^2$, both strictly greater than $2^{5/8}$. [Siegel, *Algebraic numbers whose conjugates lie in the unit circle*](https://doi.org/10.1215/S0012-7094-44-01152-X)

At any real $1<u\le2$ the gap bound above gives $|\Sigma_{2m}(u)|\ge1+(u^{2m}-1)/(u-1)\ge u^{2m}$. The denominator $|\Sigma_m(u^2)|$ is at most $2^m$. Thus $u>2^{5/8}$ gives strict success for every $m\ge1$, also at $-u$ by translation and at $u>2$ by domination of the leading term. If the initial field drops upon squaring, the first native endpoint already passes. Otherwise the real bound gives success at the second native endpoint. Simultaneous modular failure at sufficiently large eligible inputs would transfer to both compatible native endpoints, which is impossible. This finite-width argument also gives the uniform native-family assertion in the Salem degree range directly after the catalogue and square checks.
