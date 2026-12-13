# Sums and products of many multipliers with nearly quadratic squaring gain

Let \(\rho>1\) solve \(\rho^3=\rho+1\), let \(\theta=\log_2\rho\), and let \(q=\ln p\). At the natural binary width \(n=\lceil\log_2p\rceil\) write \(Y_n(x)\) for the number of ordinary subset sums of \(1,x,\ldots,x^{n-1}\). For every fixed \(A,\epsilon>0\), a proportion tending to one of the primes in \((X,2X]\) have a set \(\mathcal Y\) of \(M>Aq\) distinct multipliers such that
\[
 |\log_pY_n(x)-\theta|<\epsilon,\qquad
 |\log_pY_n(x^2)-2\theta|<\epsilon,\qquad
 \min(\operatorname{ord}_p x,\operatorname{ord}_p x^2)>\sqrt p
                       \quad(x\in\mathcal Y).
\]
The observed set itself satisfies the joint energy bounds
\[
 E_+(\mathcal Y)=2M^2-M,\qquad
 0\le E_\times(\mathcal Y)-(2M^2-M)\le q^{5/3+o(1)}.                 \tag{1}
\]
These are the ordered counts of \(a+b=c+d\) and \(ab=cd\) in \(\mathcal Y^4\). Equivalently the last exponent can be taken as \(5/3+\tau\) for every fixed \(\tau>0\) and all sufficiently large dyads at the stated limiting proportion. Thus all unordered sums are distinct, including doubles, and all but \(o(M^2)\) unordered pairs give unique products. The conclusion holds with the entire short-power profile of the Coxeter construction and also at the even-rounded natural width. It rules out forcing a positive fractional excess in either fourth moment from this many large squaring gains at the explicit exponent \(\theta\). [The prime-density power profile and its range](the-powers-with-small-binary-support-at-the-plastic-number-threshold.md)

## Independent native lines at the same prime

Use the finite families in the cited construction. The positive Salem roots \(\lambda_d\) have distinct degrees \(d=2\ell\), with \(\ell\equiv11\bmod30\) prime. For every fixed finite set of degrees the compositum of their root fields has degree \(\prod_d d\), hence every tuple of embeddings of those particular fields extends at once. Consequently the positive real numbers \(\lambda_d\) are multiplicatively independent. In a proposed relation send one root to its positive expanding value and each of the other roots to a conjugate of absolute value one. The absolute value of the resulting equation kills the selected exponent.

For each \(d\), take one conjugate from each inverse pair, allowing arbitrary choices and omissions. The union of these lists over all selected degrees is still multiplicatively independent modulo roots of unity. Indeed, take absolute values at any embedding of the common normal closure. In each degree the absolute values can only be \(\lambda_d,\lambda_d^{-1},1\), with unique expanding and contracting conjugates. Independence of the positive \(\lambda_d\) makes the signed exponent in every degree zero at that embedding. Now choose the embedding sending any selected conjugate to the unique exterior root. Its inverse was omitted, so no other selected root of that degree can be interior there. Its exponent must itself be zero. [Degree of the compositum and mixed root counts](../../solved-conjectures/research/lehmer-mahler-measure/when-the-mean-number-of-small-binary-supports-exceeds-log-p.md#divergence-on-a-set-of-primes-of-density-one)

At each degree and prime, retain one of the modular seed roots from each inverse pair. This halves at worst every degree's contribution in the prime-density count. For each retained seed root \(z\), use the eligibility conditions of the power-profile proof. Every retained \(r\ll q/d\) is coprime to \(p-1\) and determines one starting point \(x\) with \(x^r=z\). Different such pairs give distinct starts off a vanishing set of dyadic primes. Begin the earlier proof with \(2A\) in place of \(A\). Choose its finite degree family entirely above a fixed sufficiently large minimum. This leaves its divergent weighted sum intact.

At one place over \(p\) in a common splitting field lift each observed \(x\) to a root \(\gamma\) of \(P_{\lambda_d}(T^r)\), where \(P_{\lambda_d}\) is the minimal polynomial. Its \(r\)-th power \(\alpha\) is the unique conjugate of \(\lambda_d\) reducing to \(z\) there, after omitting the finitely many discriminant primes of the seed family. Thus the lines of the \(\alpha\) appearing in the list are independent as just proved. Simultaneously all actual four-term sum and product equalities of these \(x\)'s lift to equalities at the chosen conjugates. To see this, for either form \(F=X_1+X_2-X_3-X_4\) or \(F=X_1X_2-X_3X_4\), form the product of its nonzero values over all ordered root tuples of any prescribed four input polynomials. The product is a nonzero rational integer by Galois invariance and integrality. Each conjugate input has modulus at most \(\rho\), so its log absolute value is \(O_{\mathcal D}(q^4)\) by the degree bound. There are \(O_{\mathcal D}(q^4)\) polynomial tuples for each fixed degree family \(\mathcal D\). Exclude their dyadic prime divisors, at cost \(O_{\mathcal D}((\ln X)^8)\). The exclusions hold for all placements and all choices of orientations at once.

## Additive equalities

A root \(\gamma\) above \(\lambda_d\) has absolute logarithmic height \(\ln(\lambda_d)/(dr)\). Taking all degrees sufficiently large ensures that the sum of four such heights is less than \(\tfrac12\ln((1+\sqrt5)/2)\). Beukers and Zagier's bound applied to \(\gamma_1,\gamma_2,-\gamma_3,-\gamma_4\) then forces equality of the reciprocal sums whenever \(\gamma_1+\gamma_2=\gamma_3+\gamma_4\). Reduce back modulo \(p\). For a nonzero common sum, equality of the reciprocal sums gives \(x_1x_2=x_3x_4\); sum and product determine the unordered pair. [Beukers and Zagier, Corollary 2.1](https://webspace.science.uu.nl/~beuke106/heights.pdf#page=3) · [Previous Sidon bound at small support exponents](../../solved-conjectures/research/lehmer-mahler-measure/additive-sidon-and-affine-spacing-for-small-binary-support-multipliers.md)

There are no pairs with zero sum. If \(x_1=-x_2\), the equality \(x_1^2=x_2^2\) lifts by the same product sieve. Raise it to \(r_1r_2\). Independence forces the same seed line and \(r_1=r_2\), hence the same modular \(x\). This contradicts \(p\) odd and \(x\ne0\). Thus each actual unordered sum is unique and the first equality in (1) follows.

## Multiplicative equalities on one line

Lift \(x_1x_2=x_3x_4\) and raise to \(r_1r_2r_3r_4\). Independence gives equality of the sums of the weights \(1/r_i\) **on each seed line separately**. If the left pair belongs to different lines, each line must occur exactly once on the right, with the same denominator. The original unordered pair is then determined by the reduced seeds and their unique roots. If both entries are on one line, all four entries must be on that line.

For any \(B\ge2\) the off-diagonal ordered solutions to
\[
       1/a+1/b=1/c+1/d,\qquad 1\le a,b,c,d\le B                         \tag{2}
\]
number \(O(B^{5/3+o(1)})\). Here off-diagonal excludes equality of the two unordered pairs. For a fixed \((a,b)\) with sum in lowest terms \(u/v\), the equation \((uc-v)(ud-v)=v^2\) gives at most \(B^{o(1)}\) choices for \((c,d)\) by the divisor bound, since \(v\le B^2\). Exchange the pairs if necessary to have \(cd\le ab\), paying at most a factor two. For \(g=(a,b)>T\), the number of possible \((a,b)\) is at most \(\sum_{g>T}\lfloor B/g\rfloor^2\ll B^2/T\).

For \(g\le T\), let \(D=(ab,a+b)=g h\) where \(h\mid g\). Indeed if \(a=ga_0,b=gb_0\), then \((a_0b_0,a_0+b_0)=1\). The positive integer \(k=Dcd/(ab)\le D\) gives \(c+d=k(a+b)/D\). At \(k=D\) the pairs have the same sum and product. At \(k<D\),
\[
       [k(a+b)-2Da]^2-[D(c-d)]^2=4D(D-k)a^2\ne0.                       \tag{3}
\]
For fixed \(a,D,k\) the two integer factors on the left determine \(b,c,d\), and their number is \(B^{o(1)}\) because the right side has polynomial size in \(B\). Summing over \(g\le T,\ h\mid g,\ a\le B\) divisible by \(g\), and \(k\le gh\) bounds this part by
\[
 B^{1+o(1)}\sum_{g\le T}\sum_{h\mid g}h\ll B^{1+o(1)}T^2 .
\]
Taking \(T=B^{1/3}\) proves the estimate for (2).

There are \(O_{\mathcal D}(1)\) seed lines in any fixed family and all their denominators are \(O(q)\). Every off-diagonal product collision is charged to (2) on a single line. The resulting bound is \(O_{\mathcal D}(q^{5/3+o(1)})\). Absorb the finite-family constant before taking the exceptional prime fraction to zero, just as in the power-profile theorem. This proves (1).
