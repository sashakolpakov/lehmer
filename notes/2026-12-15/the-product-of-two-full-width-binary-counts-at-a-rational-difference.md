# The product of two full-width binary counts at a rational difference

For an odd prime $`p`$ put $`n=\lceil\log_2p\rceil`$. Let $`K_p(x)`$ be the reciprocal of the probability that two independent fair binary words give the same sum on $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. The number $`Y_p(x)`$ of distinct sums satisfies $`Y_p(x)\ge K_p(x)`$. For $`d\ne0`$ in the field define

~~~math
 H_p(d)=\min\{|a|b:a\in\mathbb Z,\ b\ge1,\ \gcd(a,b)=1,               p\nmid b,\ a/b=d\bmod p\}.
~~~

On a set of primes of relative natural density one, at every sufficiently large prime, **every** pair of distinct nonzero residues $`u,v`$ with at least one of multiplicative order greater than six satisfies

~~~math
             K_p(u)K_p(v)\ \ge\ \frac{p}{n^8 H_p(v-u)}.                 \tag{1}
~~~

For consecutive eligible inputs this gives $`K_p(y)K_p(1+y)\ge p/n^8`$. More precisely this consecutive bound holds whenever $`y(y+1)(y^2+y+1)\ne0`$, even when the two orders are both at most six. Thus $`Y_p(y)\le p^\delta`$ forces $`Y_p(1+y)\ge p^{1-\delta}/n^8`$ there. At a primitive cube root both original lists have bounded period and only polynomially many ordinary sums. The words in (1) have the original full prime width. [Earlier max bound for consecutive residues and the corresponding powered-input metric](binary-subset-sums-at-powers-of-consecutive-residues.md)

## A native collision estimate in both inputs

Write $`K_n(z)`$ for the corresponding reciprocal collision probability over $`\mathbb C`$. A nonzero difference of binary words, after removing a monomial and normalizing its sign, is a monic polynomial with coefficients in $`\{0,1,-1\}`$ and constant term $`\pm1`$. Call its roots signed-word roots. Every conjugate of such a root has absolute value strictly between $`1/2`$ and $`2`$, by geometric-series domination from either end. If an input is not a signed-word root and is nonzero then $`K_n(z)=2^n`$ for every $`n`$.

For a nonzero integer shift $`a`$ the following bound holds for every $`n`$,

~~~math
                       K_n(z)K_n(z+a)\ge 2^n.                            \tag{2}
~~~

Here both inputs are nonzero. At $`|a|=1`$ omit the pair satisfying $`z^2+az+1=0`$. At $`|a|=2`$ omit $`z=-a/2`$. It suffices to treat positive $`a`$, by changing signs of inputs and the corresponding digits of signed word differences. Sign changes preserve each collision count by complementing the odd-position bits. When both inputs are signed-word roots, they are algebraic units of the same degree $`d`$.

Put $`\Theta(s)=\sum_{j\in\mathbb Z}e^{-s j^2}`$, $`f(H)=\log(\Theta(1)/\Theta(e^{2H}))`$ and let $`M(z)`$ be the Mahler measure of the minimal polynomial of $`z`$. Two native estimates for a unit are

~~~math
 \frac{\log K_n(z)}n\ \ge \max\{f(\log M(z)),\ \log2-\log\Theta((\log2)M(z)^2)\}.
~~~

For the first estimate use the Gaussian majorant for the one-site squared cosine on the character torus. For the second, each signed vector of differences has probability $`2^{-n}2^{-\|v\|^2}`$ on the ternary cube. Extending the sum over all integer relations majorizes the collision. The relation lattice has as basis the shifts of the monic minimal polynomial, with Gram–Schmidt lengths at least $`M(z)`$ by Jensen and Parseval. Successive translated one-dimensional Gaussian sums are at most the centered ones. Both estimates include $`n\le d`$, where the word is injective. The function $`f`$ is increasing and concave, and $`f'(H)>9/10`$ for $`0\le H\le1/5`$. [Native Gaussian bound and concavity](reading-the-dyadic-degree-from-ordinary-binary-partitions-in-one-prime-cycle.md#binary-collisions-for-two-different-factors) · [Coefficient-domain Gaussian estimate](../../research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md)

Put $`\phi=(1+\sqrt5)/2`$ and write $`A\le B`$ for the two measures. For $`a=1`$, apply the Zhang–Zagier theorem to $`-z`$ to get $`AB\ge\phi^{d/2}`$ outside the stated exceptional or zero inputs. For $`a=2`$, put $`w=z+1`$. At every conjugate one has

~~~math
              \max(1,|w-1|)\max(1,|w+1|)\ge\tfrac32 |w|.
~~~

Indeed at radius $`r=|w|\le2`$ the minimum occurs when the smaller modulus is one and equals $`\sqrt{1+2r^2}`$. To see this, write the squared moduli as $`1+r^2\pm t`$ with $`0\le t\le2r`$. As $`t`$ increases their truncated product decreases to the transition $`t=r^2`$, then increases. For $`r\ge2`$ the minimum is $`r^2-1`$. Multiplying over all conjugates gives $`AB\ge(3/2)^d`$ since the norm of $`w`$ is a nonzero integer. For $`a\ge3`$, both moduli would be greater than one at every conjugate because $`|z|,|z+a|<2`$ and $`|z|+|z+a|\ge a`$. This contradicts the unit norm. [Zagier's theorem on the heights of two numbers summing to one](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.2307/2152970/fulltext.pdf)

Suppose first that both units are nontorsion. For $`d\ge5`$, both shifts under consideration give $`AB\ge\phi^{d/2}`$. The elementary bounds $`\Theta(1)\ge\sqrt\pi`$ and $`\Theta(s)\le1+2e^{-s}/(1-e^{-3s})`$ show that $`f(\log(3/2))>(\log2)/2`$. Thus $`A\ge3/2`$ suffices. For $`11/10\le A\le3/2`$, one has $`f(\log A)>0.08`$ and $`B\ge\phi^{5/2}/(3/2)>2.21`$, giving $`\log\Theta((\log2) B^2)<0.07`$. For $`A\le11/10`$, Dimitrov's house bound gives $`f(\log A)\ge 0.9(\log2)/(4d)`$. The other loss is at most $`3\exp(- (\log2)\phi^d/(1.1)^2)`$, strictly smaller than $`0.9(\log2)/(4d)`$. Indeed this holds already at $`d=5`$ and $`d\exp(- (\log2)\phi^d/(1.1)^2)`$ decreases thereafter, by its consecutive quotient. These comparisons prove (2) in all three ranges. [Dimitrov's house theorem](https://annals.math.princeton.edu/articles/22975)

Every nontorsion quartic unit has measure at least $`6/5`$. For a nonreciprocal unit use Smyth's bound by the plastic number $`\rho`$, where $`\rho^3=\rho+1`$ and $`\rho>1.32`$. A reciprocal irreducible quartic is $`X^2 Q(X+X^{-1})`$ for a monic integral quadratic $`Q`$. If $`M<6/5`$, each trace root has imaginary part of magnitude less than $`6/5-5/6<1/2`$, so both trace roots must be real by the integer discriminant. One must lie outside $`[-2,2]`$ by Kronecker. Its distance to the nearest endpoint is less than $`6/5+5/6-2=1/30`$, while the other root is within $`4.1`$ of that endpoint. This makes $`|Q(\pm2)|`$ a nonzero integer less than one. For $`d=4`$ we therefore have $`A\ge6/5`$ and $`AB\ge\phi^2`$ at either shift. Monotonicity and concavity of $`f`$ bound the sum of the two lower rates by at least $`f(\log(6/5))+f(\log(\phi^2/(6/5)))`$. This exceeds $`\log2`$, since the two theta denominators have arguments at least $`1.44`$ and greater than $`4.7`$ and have product below $`1.483\cdot1.019<\pi/2`$. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

For $`a=1`$ in the totally real case, every conjugate $`t`$ of $`z`$ lies in $`(1/2,1)`$ or $`(-2,-3/2)`$, by the two annulus conditions. Both branches occur by the unit norm. Each input therefore has a conjugate of modulus greater than $`3/2`$, so its even positions alone are dissociated by geometric domination at stride two. Conditioning on its odd positions gives $`K_n\ge2^{\lceil n/2\rceil}`$ for each input.

For $`a=1`$ and a cubic with only one real root, exchange the two inputs by $`z\mapsto-1-z`$ if needed so the real conjugate is $`t\in(1/2,1)`$. Write $`\beta,\bar\beta`$ for the complex pair. Unit norms give $`|\beta|^2=1/t`$ and $`|1+\beta|^2=1/(t+1)`$. The integer trace therefore equals $`t-1-1/(t(t+1))`$, strictly increasing from $`-11/6`$ to $`-1/2`$ on this interval. It equals $`-1`$, hence $`t^3+t^2-1=0`$. The two measures are $`\rho`$ and $`\rho^2`$. The theta denominators at $`\rho^2,\rho^4`$ have product below $`1.355\cdot1.098<\pi/2`$, proving (2). For $`a=2`$ in cubic degree both measures are at least $`\rho`$ by Smyth and their product is at least $`27/8`$. If $`A<3/2`$, the smaller contributes more than $`0.16`$ by the bound on $`f'`$ up to $`1/5`$, and $`B>9/4`$ has loss less than $`0.07`$. The earlier $`A\ge3/2`$ argument covers the other case.

A nontorsion quadratic unit is totally real. With $`a=2`$ both real conjugates of $`z`$ would lie in $`(-3/2,-1/2)`$. Their product is one and the product of their translates by two is also one, forcing their trace to be $`-2`$. This would give a repeated root at $`-1`$. Rational units are torsion.

## A torsion input

At $`a=1`$, suppose $`z`$ is a primitive root of unity of order $`q`$. If the translated input is the torsion one, reflect the pair by $`z\mapsto-1-z`$. At the small-angle conjugate write $`1+e^{2\pi i/q}=R e^{i\theta}`$ with $`\theta=\pi/q`$ and $`R=2\cos\theta`$. For $`q\ge6`$, the real functional $`\ell(v)=\Re v+\cot(2\theta)\Im v`$ satisfies $`\ell(1)=1`$. For $`h\ge1`$ its absolute value on the inverse $`h`$th power is $`R^{-h}|\sin((2-h)\theta)|/\sin(2\theta)`$. The $`h=1`$ term is $`R^{-2}`$, the second vanishes, and $`|\sin(j\theta)|\le j\sin\theta`$ gives

~~~math
 \sum_{h\ge1}|\ell((R e^{i\theta})^{-h})|
        \le R^{-2}\big(1+(R-1)^{-2}\big)<1
        \qquad(R\ge\sqrt3).
~~~

Consequently no finite signed sum can cancel its leading term. At $`q=5`$ use the same functional and the exact period-five absolute sines. Their sum with inverse powers is $`(\phi^{-2}+2\phi^{-4}+\phi^{-5})/(1-\phi^{-5})<1`$ since $`\phi^5-\phi^3-2\phi-2=\phi>0`$. Order four makes $`1+z`$ a nonunit. Orders one and two give a nonsigned or zero translated input. Order three is the stated exception, including its reflected pair. At $`a=2`$, for any $`q\ge4`$ the small-angle conjugate of $`2+z`$ has modulus at least $`\sqrt5`$. At order three its norm is three, and orders one and two give either a nonsigned input or the excluded midpoint. This completes (2).

## An error of order one over the prime on each dyadic interval

Fix $`X=2^{n-1}`$ and $`X<p<2X`$. Trim nonidentical pairs of binary words to get signed monic differences $`U,V`$ in the two slots. Stripping a monomial preserves every collision at a nonzero input. Identical pairs in either slot cost probability at most $`2\cdot2^{-n}`$. Consider a reduced fraction $`a/b`$ with $`b>0`$, $`p\nmid b`$. A common complex root of $`U(T),V(T+a/b)`$ forces $`a/b`$ to be an algebraic integer, hence an integer. For the integral shifts remove all copies of the exceptional factor $`T^2+aT+1`$ for $`|a|=1`$ or $`T+a/2`$ for $`|a|=2`$ from $`U`$. At eligible residues this preserves its zero set since the removed roots have both orders at most six. For the stronger consecutive assertion only the specified quadratic and zero inputs need be excluded.

At each fixed shift the probability of a remaining common complex root is $`O(n 2^{-n})`$ uniformly. Indeed for a root with either measure at least $`\sqrt{1+\log_2 n}`$ the native coefficient-domain estimate in that slot bounds the collision probability by $`C2^{-n}`$ with an absolute $`C`$, since $`\Theta((\log 2)(1+\log_2 n))^n=O(1)`$. Condition on a nonzero difference in the other slot. It allows at most $`n`$ roots. Sum this conditional bound over the roots, treating the two possible slots separately. If both measures are smaller, their product is at most $`1+\log_2 n`$. Either height-product estimate then bounds $`d=O(\log\log(3n))`$. The coefficients of the monic minimal polynomial have absolute value at most $`2^d\sqrt{1+\log_2 n}`$. There are at most $`\exp(O((\log\log(3n))^2))=O(n)`$ polynomials and roots of this kind. Each common root contributes at most $`2^{-n}`$ by (2) and independence of the two pairs of words. The implied constants are absolute since only four shifts permit remaining common roots. This proves the probability assertion.

Whenever these two polynomials are coprime, their modular meeting implies that $`p`$ divides the nonzero resultant with the second polynomial cleared of its denominator by $`b^{\deg V}`$. Uniformly for $`|a|b\le B\le4X`$, this integer has log absolute value $`O(n^3)`$. Indeed $`U`$ after factor removal has coefficient one-norm at most $`2^n M(U)\le2^n\sqrt n`$, where $`U`$ on the right denotes the original trimmed word. The cleared second polynomial has coefficient one-norm at most $`n(b+|a|+1)^n`$. Hadamard's resultant bound gives the claim. Constant polynomials also obey it. Thus, for each fixed fraction and word pair in the coprime event, the sum of $`\log p`$ over meeting primes in the dyad is $`O(n^3)`$, even when the target residue is chosen after seeing the prime.

There are $`O(B\log(2B))=O(Bn)`$ eligible fractions of height $`|a|b\le B`$. For each prime take the supremum of the coprime-meeting probability over these fractions and their allowed residues. The sum of $`\log p`$ times this supremum over the dyad is $`O(Bn^4)`$ by the union bound and averaging the word pairs. At each dyadic $`B\le4X`$, the primes where this supremum exceeds $`Bn^7/X`$ have total log weight $`O(X/n^3)`$. Removing the union over $`O(n)`$ dyadic cutoffs costs $`O(X/n^2)`$, hence relative density zero over successive dyads by the prime number theorem. For each remaining prime choose a height-minimizing fraction and round its height up to a dyadic $`B\le2H_p(v-u)`$, using $`H_p(v-u)\le p/2`$ from an integer representative. The joint collision probability is at most $`O(n2^{-n})+2H_p(v-u)n^7/X`$, which is at most $`H_p(v-u)n^8/p`$ at sufficiently large primes. The two slots use independent binary-word pairs, so their joint probability equals $`1/(K_p(u)K_p(v))`$. This proves (1). [Prime number theorem](https://dlmf.nist.gov/27.12)
