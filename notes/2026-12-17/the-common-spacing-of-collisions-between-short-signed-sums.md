# The common spacing of collisions between short signed sums

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$ and $`x\in\mathbb F_p^\times`$ of order at least $`n`$. Write $`Y_n(x)`$ for the number of distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$. A window polynomial has coefficients in $`\{-1,0,1\}`$, constant term $`\pm1`$, degree at most $`L`$ and at most $`w`$ terms.

**Common spacing theorem.** Fix $`w\ge2`$. There is a constant $`A(w)\ge2`$ with the following property. Take any finite nonempty family of positive lags with nonzero window readings

~~~math
           x^{m_i}C_i(x)=B_i(x)\ne0,\qquad
           M=\max_i m_i\ge A(w)\max(1,L),\qquad t=\gcd_i m_i .
~~~

Let $`\theta`$ be the real root of $`T^3-T-1`$. When $`M+L\le Kn`$ for fixed $`K`$, failure of

~~~math
                     M/t\le \frac{\ln w}{2\ln\theta}                       \tag{1}
~~~

forces $`Y_n(x)\ge e^{c(w,K)n}`$ for some positive constant independent of the number of witnesses. For $`w\le4`$ two distinct lags already force this growth. For $`w=2`$ even one suffices.

There is a sharper exponent on a relative density-one set of primes. For any fixed $`\epsilon>0`$, at all sufficiently large primes of this set, failure of the same restrictions gives $`Y_n(x)\ge2^{2n/5}`$ whenever

~~~math
                      M(1+L)^{w-1}\le p^{1/2-\epsilon}.                    \tag{2}
~~~

The two windows may have different signs and supports at every lag.

## Rigidity of the window ratios

Let $`\alpha`$ be a nontorsion algebraic unit with reciprocal minimal polynomial and absolute logarithmic height $`h`$. Suppose all the equalities hold with nonzero values at $`\alpha`$. For $`M\ge A(w)\max(1,L)`$ there is a single rational function $`V\in\mathbb Q(T)`$ satisfying

~~~math
       U_i(T):=B_i(T)/C_i(T)=V(T)^{m_i/t},\qquad
       V(\alpha)=\alpha^t,\qquad V(T)V(1/T)=1 .                          \tag{3}
~~~

The equality at lag $`M`$ gives $`(M-L)h\le\ln w`$. Indeed the projective height of $`[B_i(\alpha):C_i(\alpha)]`$ is at most $`Lh+\ln w`$ by the bounds at each place. Hence $`Lh`$ can be made arbitrarily small in terms of $`w`$ alone by increasing $`A(w)`$.

For fixed coefficient one-norm $`J`$ a nonzero integer polynomial of span $`N`$ vanishing at a nontorsion unit of height $`h`$ satisfies $`Nh\ge c_J>0`$. Thus whenever a vanishing expression clears to a Laurent polynomial of span $`O_w(L)`$ and bounded coefficient cost, it is identically zero for sufficiently large $`A(w)`$. For example the automorphism $`\alpha\mapsto\alpha^{-1}`$ gives $`U_i(\alpha)U_i(\alpha^{-1})=1`$. The cleared expression has span at most $`2L`$ and cost at most $`2w^2`$, so $`U_i(T)U_i(1/T)=1`$ identically. [Dobrowolski's sparse factor estimate, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3) · [Bounded-cost form of the estimate](../2026-12-14/when-two-six-term-collisions-force-exponential-growth.md#from-an-equality-at-one-root-to-a-rational-identity)

For two members $`i,j`$ use one low torus coordinate for each distinct positive exponent in their four windows. The two ratios are specializations of fixed rational functions in at most $`4w`$ coordinates with finitely many sign patterns. On the open set where both functions are defined and nonzero their joint graph has irreducible closure of codimension two in the torus with two additional coordinates. The marked point has coordinates that are integer powers of $`\alpha`$, the last two being $`\alpha^{m_i},\alpha^{m_j}`$. The Bombieri–Masser–Zannier theorem gives a nonzero bounded integer relation among these exponents. [Amoroso, Leroux and Sombra, Theorem 3.1](https://www.maia.ub.edu/~sombra/publications/Surdetermine/SparsePolys.pdf#page=11)

If the relation uses only low exponents, divide out its content and make its primitive vector a coordinate by a unimodular monomial change. This coordinate is one at the point. Restrict the low torus to that equation, remove the coordinate, and take the joint graph again. The point keeps the open domain nonempty, so codimension two is preserved. At each step only finitely many bounded choices and coordinate changes arise. The dimension decreases and every remaining low exponent is a bounded integer combination of the original ones. This yields bounded integers $`a,b`$, not both zero, with $`\ell=a m_i+b m_j=O_w(L)`$.

Now $`T^\ell=U_i^aU_j^b`$ at $`\alpha`$. The cleared span is $`O_w(L)`$ and the cost is bounded, so this is a rational identity. Both ratios are units at zero, giving $`\ell=0`$. For $`g=\gcd(m_i,m_j)`$ the ratio $`U_i^{m_j/g}/U_j^{m_i/g}`$ is therefore a constant root of unity. Its value at $`\alpha`$ is one. Choose integers $`e_i`$ with $`\sum_i e_i m_i=t`$. The pairwise identities imply that $`V=\prod_i U_i^{e_i}`$ satisfies (3), also for a singleton. Uniformity in the family size follows because all size bounds were pairwise.

A constant $`U_i`$ would make $`\alpha^{m_i}`$ a rational unit, which is impossible. By (3), $`V`$ has neither a zero nor a pole at zero or infinity. Inversion carries each zero to a pole. Consequently any irreducible factor $`f`$ of its reduced numerator is nonreciprocal, and its reversal $`f^*`$ divides the reduced denominator. They are unit polynomials since they divide windows with leading and constant coefficients of absolute value one. In lowest terms (3) gives $`f^{m_i/t}\mid B_i`$ and $`(f^*)^{m_i/t}\mid C_i`$. Smyth's theorem, Jensen's inequality and Parseval now give

~~~math
 \theta^{m_i/t}\le\min\big(M(B_i),M(C_i)\big)
    \le\sqrt{\min\big(|\mathop{\mathrm{supp}}B_i|,|\mathop{\mathrm{supp}}C_i|\big)} .
~~~

Here $`M(F)`$ denotes the Mahler measure of a polynomial. This proves (1). [Smyth's nonreciprocal measure bound](https://doi.org/10.1112/blms/3.2.169)

A signed window on at most four sites cannot have a repeated nontorsion unit root. For a quadrinomial of degree $`N`$ and interior exponents $`r,s`$, reverse if necessary to arrange $`r+s\ge N`$. A repeated nontorsion unit root has a conjugate of modulus strictly less than one. At this conjugate $`NF-TF'`$ must vanish. Its constant term has magnitude $`N`$ and the two remaining terms together have magnitude strictly below $`(N-r)+(N-s)\le N`$. The argument with at most one interior term is immediate. Thus $`m_i/t=1`$ when both windows have at most four terms. A signed binomial has only torsion roots, excluding even one lag for $`w=2`$. [Derivative and reversal argument, Koley and Reddy, proof of Theorem 11](https://ssmr.ro/bulletin/pdf/63-1/articol_6.pdf#page=6)

## Transfer to the original prime

Suppose the all-prime claim fails along primes with $`v=n^{-1}\ln Y_n(x)\to0`$. The inverse estimate gives a common nontorsion unit $`\alpha`$ with minimal polynomial $`P`$ satisfying $`P(x)=0\bmod p`$, degree $`d=o(n)`$ and log measure $`H\le(1+o(1))v`$. By Smyth it is reciprocal eventually. Each nonzero resultant with a witness polynomial $`G_i=B_i-T^{m_i}C_i`$ would be divisible by $`p`$ and satisfy

~~~math
           \ln|\mathop{\mathrm{Res}}(P,G_i)|\le d\ln(2w)+(M+L)H .
~~~

At $`M+L\le Kn`$ this is less than $`\ln p`$ eventually, simultaneously for the whole family. Nonzero window values modulo $`p`$ also guarantee nonzero values at $`\alpha`$. Thus all witnesses lift and (3) applies. More generally on any violating sequence with $`v\to0`$ and without the linear cutoff, at least one nonzero resultant is necessary, so $`\liminf(M+L)v/\ln p\ge1`$. [Joint height and degree estimate, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

For (2), outside $`o(Q/\log Q)`$ primes per dyad $`Q<p\le2Q`$, marks with $`Y_n(x)<2^{2n/5}`$ have a reciprocal nontorsion lift from a common catalogue of $`Q^{o(1)}`$ polynomials, with $`d=O(\log Q)`$ and $`H<\ln2`$. This uses the lower bound $`0.40361289>2/5`$ on the binary support rate for nonreciprocal units. [Catalogue and size of the source](orders-of-equal-center-palindromic-ratios-and-reflected-ordinary-words.md#counting-the-signed-differences-by-ordinary-endpoints)

Sort $`M,1+L`$ into dyadic ranges with upper endpoints $`D,J`$. There are $`O_w(DJ^{2w-2})`$ possible relations because both constant sites are prescribed. The log of each nonzero resultant is $`O_w(\log Q+D+J)`$. As $`J=O(D)`$ in occupied ranges, the total log weight of additional excluded primes is at most $`Q^{o(1)}D^2J^{2w-2}`$ per range. Condition (2) bounds the sum over all $`O((\log Q)^2)`$ ranges by $`Q^{1-2\epsilon+o(1)}`$. This costs $`o(Q/\log Q)`$ primes per dyad. At all other primes every required witness lifts and (3) applies. Summing over dyads gives relative natural density one.

## Four points among ordinary pair sums

Let $`\mathcal B_w(x,L)`$ consist of all sums of at most $`w`$ distinct powers from $`1,x,\ldots,x^L`$, including the empty sum. Suppose

~~~math
                  u+v x^{jh}\in\mathcal B_w(x,L),\qquad 0\le j\lt s,
                  \qquad v(x^h-1)\ne0 .
~~~

For fixed $`w\ge1`$ and $`h\ge(A(2w)+3)\max(1,L)`$, slow growth in the ranges below forces $`s\le2+\lfloor\ln(2w)/(2\ln\theta)\rfloor`$. For $`w=2`$ it forces $`s\le3`$. Thus **four points of an affine geometric progression in the set of pair sums and singletons force exponential ordinary growth**. The translation and scale are arbitrary in the prime field.

Indeed choose a binary representation at each point. The $`j`$th consecutive difference is $`v(x^h-1)x^{jh}=x^{a_j}D_j(x)`$ with $`0\le a_j\le L`$ and $`D_j`$ a normalized signed window on at most $`2w`$ sites. Thus $`D_j(x)/D_0(x)=x^{jh+a_0-a_j}`$. For $`1\le j\le s-2`$ these lags are positive, distinct and at least $`h-L`$. There are at most $`\lfloor\ln(2w)/(2\ln\theta)\rfloor`$ allowable distinct lags, and only one for $`2w=4`$. It suffices to use the initial points through the first forbidden length. The all-prime bound applies for $`h\le Kn`$ with fixed $`K`$. The density-one bound $`Y_n(x)\ge2^{2n/5}`$ applies, for example, for $`L=O(\ln p)`$ and $`h\le p^{1/2-\epsilon}`$, by using a slightly smaller exponent margin in (2).

For four points one can replace the unspecified separation constant by **8100**. Write $`F_0,\ldots,F_3`$ for their binary representations with at most two terms, and put $`E_j=F_{j+1}-F_j`$ without trimming. At a reciprocal nontorsion unit with $`E_{j+1}(\alpha)=\alpha^h E_j(\alpha)\ne0`$ for $`j=0,1`$, the polynomial

~~~math
 G=E_1^2-E_0E_2=F_2^2+F_1^2-F_1F_2-F_1F_3+F_0F_3-F_0F_2
~~~

vanishes at $`\alpha`$. It has span at most $`2L`$ and at most 22 terms, since each square has at most three and each mixed product at most four.

For $`h>L`$ this polynomial is nonzero. Otherwise $`R=E_1/E_0`$ in lowest terms satisfies $`E_2=R^2 E_0`$. The square of each nonmonomial irreducible factor in the numerator of $`R`$ divides $`E_2`$, and its analogue in the denominator divides $`E_0`$. Both are signed windows on at most four sites after removing a monomial. By the four-term derivative argument every such factor is cyclotomic. All cyclotomic polynomials are reciprocal up to sign, so $`R(T)/R(1/T)=\pm T^b`$, where $`b`$ is the difference between the sums of the lowest and highest exponents of $`E_1`$ and $`E_0`$. In particular $`|b|\le2L`$. Since $`\alpha`$ is reciprocal, $`R(\alpha)=\alpha^h`$ gives $`\alpha^{2h}=\pm\alpha^b`$, contrary to nontorsion and $`h>L`$.

Put $`h_0=h(\alpha)`$. The coefficient-correlation bound for a nonzero vanishing polynomial of span $`D`$ with $`k`$ terms gives $`Dh_0>1/(12k^2)`$. Applied to $`G`$, this gives $`2Lh_0>1/(12\cdot22^2)`$. On the other hand $`\alpha^{2h}=E_2(\alpha)/E_0(\alpha)`$ gives $`(2h-L)h_0\le\ln4`$. Hence

~~~math
                  h/L<\tfrac12+12\cdot22^2\ln4<8100 .
~~~

If $`L=0`$ and $`h>L`$, the nonzero constant $`G`$ could not vanish. This proof of the four-point exclusion uses no constants from the intersection theorem. [Coefficient-correlation inequality and sparsity bound](angular-energy-of-the-coefficients-in-a-short-prime-cycle-relation.md)

Thus for $`8100\max(1,L)\le h\le20n`$ we have the explicit all-prime estimate $`Y_n(x)>e^{n/55}`$. For $`n\ge256`$ the fixed-scale inverse at a putative failure gives $`d\le(\ln p)/12`$ and $`H<3/160`$, hence a reciprocal lift. It suffices to lift the two adjacent identities $`T^h E_j=E_{j+1}`$. Each nonzero resultant would cost at most $`d\ln8+(h+L)H<\ln p`$, using $`L\le h/8100`$ and $`n\le(\ln p)/\ln2+1`$. The four-point exclusion over the lift gives the contradiction. For $`n<256`$ the elementary estimate $`Y_n(x)\ge\min(p,n+1)>e^{n/55}`$ suffices. [Fixed-scale inverse and small-width estimate](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

For $`L=O(\ln p)`$ and $`h\ge8100\max(1,L)`$ the same four-point test gives $`Y_n(x)\ge2^{2n/5}`$ on a density-one set when $`h\le p^{1/2-\epsilon}`$. It reaches **every power-of-two stride** $`h\le p^{1-\epsilon}`$ on a density-one set for each fixed $`\epsilon>0`$. Indeed each adjacent identity uses at most three binary polynomials with at most two sites each, so their catalogue is polylogarithmic per dyad. Each nonzero resultant has log magnitude $`O(h+\ln Q)`$ per reciprocal source. Summing this cost over the powers of two through $`(2Q)^{1-\epsilon}`$ costs $`Q^{1-\epsilon+o(1)}`$ after including all sources and representations. At all remaining primes the two identities lift and the explicit characteristic-zero exclusion applies.

The positive rate for all eligible multipliers would follow if these four incidences, or a violation of (1), could be forced from small $`Y_n(x)`$ itself. Such a general incidence theorem remains open.
