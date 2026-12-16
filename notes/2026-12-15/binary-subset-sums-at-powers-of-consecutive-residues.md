# Binary subset sums at powers of consecutive residues

Let $`p`$ be an odd prime, put $`n=\lceil\log_2p\rceil`$, and write $`Y_p(x)`$ for the number of distinct subset sums of $`1,x,\ldots,x^{n-1}`$ in the additive group of the field. Write $`K_p(x)`$ for the reciprocal probability that two independent fair binary words give the same sum. Cauchy–Schwarz gives $`Y_p(x)\ge K_p(x)`$.

On a set of primes of relative natural density one, every $`y\in\mathbb F_p`$ with $`y(y+1)(y^2+y+1)\ne0`$ satisfies the following estimates simultaneously. The integers $`r,s\ge2`$ may vary within any prescribed subpower cap.

* $`K_p(y^r)K_p((1+y)^s)\ge p^{1-o(1)}`$. In particular at least one of two consecutive squares gives $`p^{1/2-o(1)}`$ distinct ordinary subset sums at width $`n`$.
* For the two original multipliers $`y,y+1`$ themselves, $`\max(K_p(y),K_p(y+1))\ge p^{1/2-o(1)}`$. If $`K_p(y)\le p^{1/2-\epsilon}`$ for fixed $`\epsilon>0`$, a fraction $`1-O(p^{-\epsilon+o(1)})`$ of all subsets of the even positions at $`y+1`$ are uniquely determined, among those subsets, by their sum.
* If $`x=y^r=(1+y)^s`$, then $`K_p(x)\ge p^{1-o(1)}`$. The same estimate holds for the second list alone if the first list has a repeated subset sum within its first $`k=o(n)`$ positions, for any prescribed such width.
* For fixed $`r,s`$ the common-value case also gives an exponential bound at **every** sufficiently large prime. An explicit estimate for its collision-free prefix appears below.

The cubic exception matters. At a primitive cube root $`y`$ in the field, both $`y`$ and $`1+y`$ have order at most six. Lists of powers of either then have at most polynomially many subset sums in their length.

## Two signed word differences over the complex numbers

A trimmed difference of two unequal binary words is a nonzero polynomial with coefficients in $`\{-1,0,1\}`$ and both end coefficients in $`\{-1,1\}`$. Its nonzero roots are algebraic units. Each root $`\alpha`$ has $`1/2<|\alpha|<2`$, by bounding its leading term by the geometric sum of the others and applying the same bound to the reversed polynomial. The set of such roots is preserved by changing sign.

**Rigidity.** Suppose $`z^r`$ and $`(1+z)^s`$ are both roots of trimmed word differences for integers $`r,s\ge2`$. Then $`z^2+z+1=0`$.

Put $`R=|z|^2`$ and $`S=|1+z|^2`$, so $`1/2<R,S<2`$. The identity

~~~math
 |z^2+z+1|^2=(R-1)^2+(S-1)^2-(R-1)(S-1)
~~~

follows by expansion. We prove that it is less than one. By replacing $`z`$ with $`-1-z`$ and exchanging $`r,s`$ we can suppose $`R\ge S`$. If $`R-1`$ and $`S-1`$ have the same sign, the displayed expression is at most the larger of their squares, which is less than one. Otherwise set $`A=R-1`$ and $`B=1-S`$. Since $`0<B<1/2`$ and $`(13/20)^2+(13/20)/2+1/4<1`$, a value at least one requires $`R>33/20`$. In particular $`r=2`$, since $`|z|^r\ge(33/20)^{3/2}>2`$ for $`r\ge3`$.

For any signed word root $`\alpha`$ of modulus $`R>1`$, division by its next-to-leading power gives a finite expansion $`\alpha=c_0+c_1/\alpha+c_2/\alpha^2+\cdots`$ with real $`|c_j|\le1`$. Isolating the imaginary part of $`c_1/\alpha`$ yields

~~~math
 (1-R^{-2})|\Im\alpha|\le\sum_{j\ge2}R^{-j},
 \qquad |\Im\alpha|\le\frac{R}{(R-1)^2(R+1)} .
~~~

For $`R\ge33/20`$ the last expression is strictly below $`3/2`$ since it decreases there and is already below $`3/2`$ at $`33/20`$.

On the other hand $`u=R+1-S=-2\Re z`$ belongs to $`[R,R+1/2]`$, so

~~~math
 |\Im(z^2)|^2=u^2(R-u^2/4)>9/4 .
~~~

Indeed the right side before the inequality is concave in $`u^2`$, so its minimum is at an endpoint. At $`u=R`$ it is $`R^3(1-R/4)`$, increasing for $`33/20\le R\le2`$. At $`u=R+1/2`$ its derivative with respect to $`R`$ is $`(R+1/2)(2R+1/4-R^2)>0`$ on this same range. At $`R=33/20`$ the two endpoint values are $`(33/20)^3(47/80)`$ and $`(43/20)^2(791/1600)`$, each greater than $`9/4`$. This contradicts the signed word bound for $`\alpha=z^2`$ and proves $`|z^2+z+1|<1`$.

Every algebraic conjugate of $`z`$ satisfies the same hypotheses. Also $`z`$ is an algebraic integer since $`z^r`$ is one. The absolute norm of $`z^2+z+1`$ is thus a nonnegative integer strictly less than one. It vanishes, proving rigidity.

## What survives reduction at primes

Work on $`X<p<2X`$ for $`X`$ a power of two, so the length $`n`$ is constant. Given two nonzero trimmed word differences $`U,V`$, choose signs making them monic. Delete every factor $`T^2+T+1`$ from $`U(T^r)`$ to obtain $`A`$. The rigidity theorem gives a nonzero integer

~~~math
 R_{U,V;r,s}=\mathop{\mathrm{Res}}(A,V((1+T)^s)).
~~~

If both word differences vanish at their respective multipliers at an allowed $`y`$, then $`p\mid R_{U,V;r,s}`$. Trimming is valid because both multipliers are nonzero. The factor deleted has Mahler measure one. Hence $`\deg A\le rn`$, $`M(A)\le M(U(T^r))=M(U)\le n`$, and the coefficient one-norm of $`V((1+T)^s)`$ is at most $`n2^{sn}`$. Evaluating at the complex roots of $`A`$ gives

~~~math
 \log |R_{U,V;r,s}|\le rn\log(n2^{sn})+sn\log n\ll rs n^2 .
~~~

Constants and monomials after trimming cause no difficulty, since a constant difference has no nonzero root. For prescribed ranges $`r\le p^{\kappa+o(1)}`$, $`s\le p^{\lambda+o(1)}`$, the logarithms sum to $`X^{2\kappa+2\lambda+o(1)}`$ over both exponents, uniformly for each pair of word differences.

Now draw the two pairs of binary words independently. At a fixed prime and any allowed $`y,r,s`$, the probability of two simultaneous collisions of nonidentical words is $`(K_p(y^r)^{-1}-2^{-n})(K_p((1+y)^s)^{-1}-2^{-n})`$. The tail union over all choices of $`y,r,s`$ dominates this probability for each choice. The expected sum of $`\log p`$ over the primes in this union is bounded by the preceding resultant estimate. Consequently outside $`o(X/\log X)`$ primes the supremum of those collision products is $`X^{-1+2\kappa+2\lambda+o(1)}`$ or smaller. This follows by Markov's inequality, with the vanishing exponent chosen to dominate the subpower factors and leave a logarithmic margin. Adding back identical word pairs costs at most $`2\cdot 2^{-n}`$. This proves the product bound with exponent $`1-2\kappa-2\lambda-o(1)`$ whenever $`2\kappa+2\lambda<1`$.

When the two multipliers coincide, draw a single pair of words and use $`V=U`$. Any off-diagonal collision then makes the corresponding nonzero resultant divisible by $`p`$. The same prime average bounds $`K_p(x)^{-1}-2^{-n}`$ directly by $`p^{-1+2\kappa+2\lambda+o(1)}`$. In particular no square root is lost in the exponent. For the prefix criterion take the union over at most $`3^k`$ choices for $`U`$ and draw only the pair for $`V`$. The extra factor is $`p^{o(1)}`$ for $`k=o(n)`$. These arguments use the collision probabilities of the actual lists, without any assumption on the orders of their multipliers.

For a concrete class, let $`k\ge7`$ divide $`p-1`$, let $`u`$ have exact order $`k`$, and take $`y=(u-1)^{-1}`$. Then $`(1+y)/y=u`$ gives $`x=(u-1)^{-k}=y^k=(1+y)^k`$. The excluded cubic case would give $`u`$ of order six. Thus at density-one primes the near-full estimate holds simultaneously for every such $`u`$ and every $`k`$ in the prescribed subpower range. At fixed $`k`$ these are reductions of a nontorsion number: at the complex embedding taking $`u`$ to $`e^{2\pi i/k}`$ one has $`|u-1|=2\sin(\pi/k)<1`$. The norm product of the numerators of $`x^j-1`$ for $`j\le\lceil\log_2(2X)\rceil`$ has logarithm $`O_k((\log X)^2)`$ after clearing denominators, so orders below the word length occur on a density-zero set of primes for fixed $`k`$.

## A bound at every prime in the common-value case

If $`x=y^r=(1+y)^s`$, put $`P(T)=T^r-(1+T)^s`$ and delete all its factors $`T^2+T+1`$ to obtain $`P_0`$. Then $`P_0(y)=0\bmod p`$, $`\deg P_0\le\max(r,s)`$ and $`M(P_0)\le1+2^s`$. For any trimmed difference $`U`$ on $`\ell`$ positions, $`P_0`$ and $`U(T^r)`$ have no common complex root by rigidity. The usual resultant bound, including the leading coefficient of $`P_0`$, gives

~~~math
 \log|\mathop{\mathrm{Res}}(P_0,U(T^r))|
 \le \max(r,s)\log\ell+r(\ell-1)\log(1+2^s).
~~~

Whenever the right side is strictly below $`\log p`$, all $`2^\ell`$ subsets of the first $`\ell`$ powers of $`x`$ have distinct sums. For example, for fixed $`r,s`$ take $`\ell=\lfloor\log p/(2r\log(1+2^s))\rfloor`$. This gives $`Y_p(x)\ge 2^\ell`$ at every sufficiently large prime meeting the common-value hypothesis. Multipliers admitting such a representation cover a restricted class of the original problem.

## The additive distance between roots of one multiplier

For a nonzero residue $`d`$ let $`H_p(d)`$ be the least $`|a|b`$ over reduced fractions $`a/b=d\bmod p`$, with $`b>0`$ prime to $`p`$. On density-one primes, if $`x`$ has order greater than six, then for all distinct $`u,v`$ satisfying $`u^r=v^s=x`$ with $`2\le r,s\le p^{o(1)}`$ in a prescribed range,

~~~math
                        K_p(x) H_p(v-u)\ \ge\ p^{1-o(1)} .
~~~

Thus a pair of roots with $`H_p(v-u)\le p^{1-\epsilon}`$ gives at least $`p^{\epsilon-o(1)}`$ distinct sums at $`x`$. A subpower rational difference gives $`p^{1-o(1)}`$. More generally the left side can be replaced by $`K_p(u^r)K_p(v^s)H_p(v-u)`$ for two different outputs as long as at least one has order greater than six.

To see this, use $`V((T+a/b)^s)`$ for the second word. Any common complex root $`z`$ makes $`z`$ and $`z+a/b`$ algebraic integers, so for $`b>1`$ none exists. At the integral shifts $`a=\pm1`$ the preceding rigidity argument and sign invariance force the two powered values to have order at most six. At $`a=\pm2`$, the bounds $`|z|,|z+a|<\sqrt2`$ imply $`|z+a/2|^2=(|z|^2+|z+a|^2)/2-1<1`$ at every conjugate. Integrality forces $`z=-a/2`$. At $`|a|\ge3`$ the disks of radius $`\sqrt2`$ are disjoint. In the two exceptional integer cases strip the allowed factors ($`T^2+aT+1`$ for $`|a|=1`$, or $`T+a/2`$ for $`|a|=2`$) from the first polynomial. Their roots modulo $`p`$ still have powered values of order at most six.

Clearing the denominator of the second polynomial costs at most $`O(sn\log(2|a|b)+\log n)`$ in the logarithm of its coefficient one-norm. There are $`O(B\log(2B))`$ fractions with $`|a|b\le B`$. The same prime average therefore bounds the off-diagonal probabilities by $`B p^{-1+o(1)}`$. This holds simultaneously for all dyadic $`B\le 2p`$ by allowing a logarithmic margin in Markov's inequality and taking a union over $`O(\log p)`$ cutoffs on each prime dyad. The choice of integer representative alone gives $`H_p(d)\le p/2`$. This proves the distance inequality. Its error can depend on the prescribed exponent cap.

## Returning to the two original multipliers

Take $`m=\lceil n/2\rceil`$ and $`r=s=2`$. Write $`c`$ and $`c'`$ for the fair collision probabilities of the first $`m`$ powers of $`y^2`$ and $`(1+y)^2`$. The prime average above was uniform in the binary word pair and only required length at most $`n`$. At the shorter length it gives

~~~math
              (c-2^{-m})(c'-2^{-m})\le p^{-1+o(1)} .
~~~

Thus at least one of $`c,c'`$ is at most $`2^{-m}+p^{-1/2+o(1)}`$. Each list consists of the even positions of its original $`n`$-site word. Adding the independent odd positions cannot increase fair collision probability, by the triangle inequality for the Euclidean norm of a mixture of translates. This proves the square-root bound for adjacent multipliers. If $`K_p(y)\le p^{1/2-\epsilon}`$, then $`c-2^{-m}\ge(1-o(1))p^{-1/2+\epsilon}`$. Hence $`c'-2^{-m}\le p^{-1/2-\epsilon+o(1)}`$. A uniform word of length $`m`$ at $`(1+y)^2`$ has on average $`2^m(c'-2^{-m})`$ other words with the same sum, giving the asserted proportion with a unique representation.

For the simpler fixed shifts and exponents here the error can be made explicit. For each pair of nonidentical words, the sum of $`\log p`$ for primes dividing the nonzero resultant on a dyad is $`O(n^2)`$. The primes at which the supremum of the product of off-diagonal probabilities exceeds $`n^3/p`$ therefore have total log weight $`O(X/n)`$, which is $`o(X)`$. In particular at all other primes the larger inverse collision probability at $`y,y+1`$ is at least $`(2^{-m}+n^{3/2}/\sqrt p)^{-1}`$. This argument uses the diagonal probability at the shorter width before taking the square root.
