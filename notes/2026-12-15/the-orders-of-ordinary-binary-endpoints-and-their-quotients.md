# Multiplicative orders of ordinary binary subset sums and their quotients

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$. Write $`Y_p(x)`$ for the number of distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$, and $`K_p(x)`$ for the reciprocal probability that two independent fair binary words give the same sum. Thus $`Y_p(x)\ge K_p(x)`$. The following bound concerns **one original multiplier** and tests the multiplicative orders of its ordinary subset sums.

On a set of primes of relative natural density one, uniformly for every $`x`$ and every $`1\le R\le p-1`$,

~~~math
 \Pr(0\ne W(x),\ \operatorname{ord}_p W(x)\le R)
 \ \ll\ (\log(2n))^4 n^{-1/2}+\frac{K_p(x)R^2 n^6}{p}.                         \tag{1}
~~~

Here $`W`$ is a fair binary word viewed as a polynomial. The same upper bound holds for the probability that $`W(x)/V(x)`$ is defined, nonzero and of order at most $`R`$, with $`V`$ an independent fair word. The implied constant is absolute. In particular, if $`Y_p(x)=p^{o(1)}`$, then for every fixed $`\epsilon>0`$ a proportion $`1-o(1)`$ of all binary words give a nonzero element of order greater than $`p^{1/2-\epsilon}`$. Conversely, if a fixed positive proportion have nonzero order at most $`p^{1/2-\epsilon}`$, then $`Y_p(x)\gg p^{2\epsilon}/n^6`$, where the implied constant can depend on that proportion. Words are sampled with multiplicities throughout. At eligible orders a coset estimate gives a stronger exponent for almost every word. [Endpoint orders at eligible multipliers](multiplicative-orders-of-almost-all-ordinary-subset-sums.md)

The quotient version tests concentration across many cosets at once. If $`H\subseteq\mathbb F_p^\times`$ has size at most $`R`$, and $`w_C=\Pr(W(x)\in C)`$ for its multiplicative cosets, then $`\sum_C w_C^2`$ satisfies the right side of (1). The events that both independent endpoints fall in a specified coset are disjoint and all their quotients lie in $`H`$.

## What a cyclotomic relation forces in characteristic zero

Let $`z`$ be an algebraic unit, let $`L(T)\in\mathbb Q(T)`$ be defined at $`z,z^{-1}`$, and suppose $`y=L(z)\ne0`$. If $`A,B`$ are coprime integers with $`B\ge1`$, assume

~~~math
 y^B=\eta z^A,\qquad \operatorname{ord}(\eta)=r,\qquad L(z)L(z^{-1})\ne1.
~~~

Writing $`\phi=(1+\sqrt5)/2`$ and $`\varphi`$ for Euler's totient, one has

~~~math
                    M(z)\ \ge\ \phi^{B\varphi(r)/2}.                \tag{2}
~~~

The field degree in this inequality is essential when a long-order root of unity occurs in a relation with small exponents. This is an application of Schinzel's bound for polynomials over a totally real or CM field, also used by Habegger for multiplicative dependence on the line $`u+v=1`$. [Schinzel's theorem and Habegger's trinomial application, Theorem 1.2 and Chapter 3](https://edoc.unibas.ch/615/1/DissB_7940.pdf#page=17) · [Habegger, *Multiplicative dependence and isolation II*](https://doi.org/10.1112/jlms/jdp037)

Indeed $`F=\mathbb Q(\eta)\subseteq K=\mathbb Q(z)`$. The element $`y`$ is a unit since $`y^B`$ is. Choose integers $`u,v`$ with $`uB+vA=1`$ and set $`s=z^u y^v`$. Then

~~~math
            z=\eta^{-v}s^B,\qquad y=\eta^u s^A,\qquad F(s)=K.
~~~

Let $`f`$ be the monic minimal polynomial of $`s`$ over $`F`$. Its coefficients are algebraic integers, its constant term is a unit, and its content is the unit ideal. If $`f`$ were proportional to its conjugate reciprocal, then $`1/\bar s`$ would also be a root. The corresponding $`F`$-embedding would send $`z,y`$ to $`1/\bar z,1/\bar y`$, since $`|\eta|=1`$. Applying it to $`y=L(z)`$ and complex conjugating gives $`L(z^{-1})=y^{-1}`$, contrary to the hypothesis. Schinzel's theorem gives $`\prod_{\sigma:F\hookrightarrow\mathbb C}M(\sigma f)\ge\phi^{[F:\mathbb Q]/2}`$. The logarithm on the left is $`[K:\mathbb Q]h(s)`$ for the absolute logarithmic height. Since $`h(z)=B h(s)`$, multiplication by $`B`$ proves (2). The argument includes $`A=0,B=1`$.

For $`L(T)=1+\epsilon T^c`$, $`\epsilon\in\{-1,1\}`$, the excluded identity is exactly $`(\epsilon z^c)^2+\epsilon z^c+1=0`$. For $`L(T)=(1-\epsilon T^a)/(1-\delta T^b)`$ with $`a,b\ge1`$ and signs $`\epsilon,\delta`$, it is equivalent, where the factors are defined and nonzero, to $`X=Y`$ or $`XY=1`$, with $`X=\epsilon z^a`$, $`Y=\delta z^b`$. Indeed it says $`X+X^{-1}=Y+Y^{-1}`$. This includes geometric sums $`1+T^b+\cdots+T^{(k-1)b}`$ by taking $`a=kb`$. The same formulas for the excluded residues hold in the prime field.

## A fixed word or rational function at the prime

Take any prescribed family of rational functions and pairs $`(A,B)`$ on each dyadic interval $`X<p<2X`$, with at most $`X^{o(1)}`$ choices. Write each function as $`L=P/Q`$ with integral coefficients. Assume $`|A|,B,\deg P,\deg Q,\log(2+\|P\|_1+\|Q\|_1)\le X^{o(1)}`$ uniformly. Here $`\|P\|_1`$ is the sum of the absolute coefficients. At density-one primes, suppose the two evaluations at $`x,x^{-1}`$ are defined, $`L(x)\ne0`$ and $`L(x)L(x^{-1})\ne1`$. For coprime $`A,B`$ with $`B\ge1`$, set $`r=\operatorname{ord}_p(L(x)^B/x^A)`$ and $`\Theta(t)=\sum_{j\in\mathbb Z}\exp(-tj^2)`$. Then simultaneously

~~~math
 K_p(x)^{-1}\ \le\ p^{-1+o(1)}
 \left(r^2+\Theta\!\left((\log2)\phi^{B\varphi(r)}\right)^n\right).   \tag{3}
~~~

In particular, for a prescribed subpower order cap, $`B\varphi(r)\to\infty`$ forces $`K_p(x)\ge p^{1-o(1)}`$. Even the smallest possible $`B\varphi(r)`$ gives a positive power of $`p`$ in this range, since $`\Theta((\log2)\phi)<2`$ by summing the first term and a geometric bound on the tail. A single relation with $`1\pm x^c`$ suffices, and $`c`$ can vary in a prescribed subpower range. The numerator exponent $`A`$ may grow arbitrarily within its cap. More generally if $`r\le p^\sigma`$ for a fixed $`\sigma<1/2`$ and $`B\varphi(r)\to\infty`$, the lower bound is $`p^{1-2\sigma-o(1)}`$.

For the transfer, draw two independent fair words at the original multiplier. Their identical-word probability is $`2^{-n}`$. Otherwise trim initial zeros from the difference and normalize the leading sign to obtain a monic polynomial $`U`$ with coefficients in $`\{0,\pm1\}`$ and constant term $`\pm1`$. Its roots have modulus strictly less than two and are algebraic units. Jensen and Parseval give $`M(U)\le\sqrt n`$. Use the polynomial $`D_r`$ obtained by homogenizing $`\Phi_r`$ at $`P^B T^{\max(-A,0)},\ Q^B T^{\max(A,0)}`$. At a qualifying $`x`$, $`D_r(x)=0`$ because $`r\mid p-1`$. To test this residue, remove from $`U`$ all primitive irreducible factors dividing $`T P(T)Q(T)Q(T^{-1})`$ or $`P(T)P(T^{-1})-Q(T)Q(T^{-1})`$, clearing Laurent powers. The resulting monic $`U_0`$ still vanishes at $`x`$. Identically zero exclusion polynomials give no qualifying residues. $`D_r`$ cannot vanish identically for qualifying data since this would make $`L(T)^B/T^A`$ a rational constant root of unity, which forces $`L(T)L(T^{-1})=1`$.

Any common complex root of $`U_0,D_r`$ now satisfies (2). If $`B\varphi(r)>\log n/\log\phi`$ there are none since $`M(U)\le\sqrt n`$. Otherwise $`r\le2\varphi(r)^2=O((\log n)^2)`$ by the prime-power formula for $`\varphi`$. There are at most $`\deg D_r=X^{o(1)}`$ possible root labels. For any label of measure $`M`$, the native collision probability of the two words is at most $`2^{-n}\Theta((\log2)M^2)^n`$. Summing this bound over labels gives the theta term of (3), uniformly. [Gaussian bound for signed binary relations](../../research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md)

In the coprime event the nonzero integral resultant $`\operatorname{Res}(U_0,D_r)`$ must be divisible by $`p`$ for a modular meeting. Its log absolute value is at most $`X^{o(1)}\varphi(r)`$. Indeed the degree of the homogenized expression is at most $`\varphi(r)(B\max(\deg P,\deg Q)+|A|)`$, and its coefficient one-norm is at most $`(\|P\|_1^B+\|Q\|_1^B)^{\varphi(r)}`$ by multiplying the complex linear factors of $`\Phi_r`$. Use the degree and measure bounds on $`U_0`$ in the root-product formula for the resultant. Summing over the catalogue and all $`r\le R`$ bounds the total log weight of meeting primes by $`X^{o(1)}R^2`$ for each pair of words. Average over the words, then use Markov's inequality on primes. Outside $`o(X/\log X)`$ primes the supremum of the coprime-meeting probabilities is at most $`p^{-1+o(1)}R^2`$ simultaneously at the $`O(\log X)`$ dyadic cutoffs $`R\le4X`$. Here one enlarges the subpower factor to absorb those cutoffs and a logarithmic margin. Rounding the individual $`r`$ up to a cutoff proves (3).

## Sampling the test from the full binary word

We prove (1) with the fraction $`P/Q`$, where $`P=W`$ is random and $`Q`$ is either the constant one or an independent random binary word. Only $`A=0,B=1`$ are needed. Given $`P,Q`$, use an independent pair in the slot producing $`U`$. On $`r>R_0=\lceil2(1+\log n/\log\phi)^2\rceil`$, with the exclusions above enforced, the resultant is always nonzero. The sharper degree and coefficient bounds here give $`\log|\operatorname{Res}(U_0,D_r)|\ll n\log(2n)\varphi(r)`$. This remains uniform over **all** realizations of the two test words. If exclusions vanish identically, the corresponding test event is empty.

For a fixed word tuple, the sum of $`\log p`$ over primes admitting any such meeting at $`R_0<r\le R`$ is $`O(n\log(2n)R^2)`$. Average over the word tuple before applying Markov's inequality. For fixed $`x,p`$ this bounds the product of the test probability and $`K_p(x)^{-1}-2^{-n}`$ in the weighted prime average, by independence of the slots. Removing primes at which the supremum of this product over $`x`$ exceeds $`n^5 R^2/X`$ costs $`O(X\log(2n)/n^4)`$ in log weight for each cutoff. The union over the dyadic cutoffs has relative density zero. Adding back identical words and rounding $`R`$ then bounds the test probability by $`O(K_p(x)R^2n^6/p)`$. This averaging step permits words chosen at random from all $`2^n`$ possibilities.

It remains to bound the probability lost to the exclusions. For $`s`$ fair binary digits with arbitrary nonzero coefficients in $`\mathbb F_p`$, the probability of any specified sum is $`O(s^{-1/2})`$ when $`1\le s\le n`$. Fourier inversion and Hölder bound it by $`p^{-1}\sum_{t\bmod p}|\cos(\pi t/p)|^s`$, which is $`O(s^{-1/2}+1/p)`$ by a Gaussian integral bound. Thus zeros of $`P(x),Q(x),Q(x^{-1})`$ cost $`O(n^{-1/2})`$. Conditional on $`Q(x)\ne0`$, at most $`\sum_{r\le R_0}r=O((\log(2n))^4)`$ residues $`P(x)`$ give order at most $`R_0`$ in the quotient. Their total probability is $`O((\log(2n))^4/\sqrt n)`$ for large $`n`$.

Finally, for any nonzero $`c\in\mathbb F_p`$,

~~~math
            \Pr(P(x)P(x^{-1})=c)\ll n^{-1/2}.
~~~

Split the word into two independent halves. Write $`D,E\in\mathbb F_p^2`$ for the corresponding pairs of forward and reciprocal sums, so the whole pair is $`D+E`$. The curve $`H_c=\{(u,v):uv=c\}`$ meets each of its nontrivial translates in at most two points, by substituting $`v=c/u`$ into the translated equation. For an independent copy $`D'`$, Cauchy–Schwarz in $`E`$ consequently gives

~~~math
 \Pr(D+E\in H_c)^2\le \Pr(D=D')+2\max_e\Pr(E=e).
~~~

For $`x^2\ne1`$, the maximum atom of either half is $`O(1/n)`$. Group the consecutive sites of the half into $`h\asymp n`$ disjoint adjacent pairs, discarding the last site if necessary. The two coefficient vectors in each pair have determinant $`x^{-1}-x\ne0`$. Fourier inversion and Hölder with exponent $`h`$ bound the maximum atom by $`(p^{-1}\sum_{t\bmod p}|\cos(\pi t/p)|^h)^2\ll1/n`$, since the two linear forms in the frequency give independent coordinates for each pair. The collision probability of a half is at most its maximum atom. For $`x=\pm1`$ the full pair lies on the diagonal, which meets $`H_c`$ in at most two points, so the scalar estimate suffices directly. When $`c=0`$ the two coordinate zero probabilities suffice. Conditioning on $`Q`$ removes the excluded equality $`P(x)P(x^{-1})=Q(x)Q(x^{-1})`$ at cost $`O(n^{-1/2})`$. This completes (1).
