# The sharp root-of-unity support rate for binary masks in prime cycles

For a finite set $`A`$ in an additive group write $`Y(A)=|\{\sum_{a\in J}a:J\subseteq A\}|`$. Let $`\mu_r`$ be the complex $`r`$th roots of unity and let

~~~math
 \kappa=\inf_{\varnothing\ne A\subset\bigcup_r\mu_r,\ A\ {\rm finite}}
        \frac{\ln Y(A)}{|A|},\qquad b=\tfrac12e^{-\gamma}.
~~~

The known bounds are $`1/5\le\kappa\le b`$, and $`\ln Y(\mu_s)/s\to\kappa`$ along the primorials. At a prime $`p`$ let $`x`$ have order $`r`$ and let $`Y_J(x)`$ count the distinct binary sums of the elements $`x^j`$ for $`j\in J\subseteq[0,r)`$. The following estimates use ordinary binary digits. [Sharp native exponent over arbitrary masks](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md#a-positive-lower-bound-per-root) · [Primorial binary upper bound](../2026-12-16/original-width-binary-subset-sums-at-primorial-orders.md#the-native-profiles)

* In the dyad $`X=2^{n-1}<p<2X`$, for any prescribed cap $`R=X^{o(1)}`$, at most $`X^{\kappa/\ln2+o(1)}`$ primes admit a mark of order $`n\le r\le R`$ with $`Y_{[0,n)}(x)<e^{\kappa n}`$.
* For each fixed $`C>0`$, at most $`X^{C\kappa/\ln2+o(1)}`$ primes in the dyad admit a mark of order $`r\le Cn`$ with $`Y_J(x)<e^{\kappa|J|}`$ for *any* nonempty mask in its full cycle. For $`C<\ln2/\kappa`$ this exceptional count is exponentially smaller in $`n`$ than the number of primes in each progression $`p\equiv1\bmod r`$ with $`r\le Cn`$. The prime can be tested before choosing the mask. [Siegel–Walfisz for polylogarithmic moduli](https://kskedlaya.org/ant/chap-errorbounds2.html)
* There is an all-prime range. Fix $`0<a\le1`$ and let $`r\to\infty`$ through integers divisible by every prime $`q\le(\ln r)^a`$. If $`r\mid p-1`$ and
  ~~~math
   \frac{\ln p}{r}\ge b\frac{(1+a)^2}{4a}-o(1),
  ~~~
  then $`\ln Y_{[0,r)}(x)/r=\kappa+o(1)`$ at every such prime and generator. Every nonempty mask satisfies $`\ln Y_J(x)/|J|\ge\kappa-o(1)`$ uniformly, and the full cycle attains the limiting rate. In particular, when $`r/n\to1`$ it suffices that all primes through $`(\ln r)^{1/7}`$ divide $`r`$. The original $`n`$-site prefix then has log support per bit tending to $`\kappa`$, counting repeated sites as independent binary choices if $`n>r`$.

## A strict native margin

Fix any nonempty $`A\subseteq\mu_r`$, put $`m=|A|`$, $`U=Y(A)`$, and let $`\ell`$ be the least prime not dividing $`r`$. Then

~~~math
 U\ge e^{\kappa m}(1-2^{-\ell})^{-1/\ell}.                         \tag{1}
~~~

Take a primitive $`\ell`$th root $`\omega`$. The $`\ell`$ sets $`\omega^j A`$ for $`0\le j<\ell`$ are disjoint. Their union therefore has at least $`e^{\kappa\ell m}`$ distinct binary sums. Write $`D`$ for the set of sums on $`A`$. The union has as its outputs the images of tuples in $`D^\ell`$ under $`(u_j)\mapsto\sum_j\omega^j u_j`$.

Choose $`c\in A`$. The set of sums on $`A\setminus\{c\}`$ contains at least $`U/2`$ values and each of these values and its translate by $`c`$ belong to $`D`$. Consequently simultaneous translation by $`(c,\ldots,c)`$ in $`D^\ell`$ gives at least $`(U/2)^\ell`$ edges between tuples with the same output. The edges form disjoint finite paths because translation is injective and $`c\ne0`$ has infinite additive order. The number of outputs is at most the number of path components, at most $`U^\ell-(U/2)^\ell`$. This proves (1). Since all primes below $`\ell`$ divide $`r`$, the prime number theorem gives $`\ell=O(\ln(2r))`$.

## Transfer to every generator outside a counted set of primes

Fix an integer $`r`$ and a nonempty prescribed mask $`J\subseteq[0,r)`$ of size $`m`$. Set $`T=e^{\kappa m}`$. Choose one binary polynomial for each of the $`U`$ distinct native values at a primitive $`r`$th root $`\zeta`$. For two different representatives their signed difference $`F`$ has nonzero integral norm $`N_{\mathbb Q(\zeta)/\mathbb Q}(F(\zeta))`$ of absolute value at most $`(2m)^{\varphi(r)}`$. Any prime where this pair merges at any generator of order $`r`$ divides the norm, by the resultant with $`\Phi_r`$. Each pair thus contributes to at most $`\varphi(r)\ln(2m)/\ln X`$ primes of the dyad.

If fewer than $`T`$ residues occur at one generator, Cauchy–Schwarz on the sizes of its fibers gives at least $`U^2/T-U`$ ordered collisions of distinct representatives. By (1) and concavity, $`T/U\le(1-2^{-\ell})^{1/\ell}\le1-2^{-\ell}/\ell`$. Summing pair incidences therefore bounds the number of exceptional primes for the specified mask by

~~~math
 e^{\kappa m}\ell\,2^\ell\frac{\varphi(r)\ln(2m)}{\ln X}.             \tag{2}
~~~

For a prefix of length $`n`$, summing (2) through $`R=X^{o(1)}`$ proves the first assertion. For a full cycle, summing through $`Cn`$ costs a polynomial factor in $`n`$ times $`e^{\kappa Cn}`$.

To pass from a full cycle to all masks, take a uniform full-cycle output and its lexicographically first binary representative. Restricting the representative to any mask gives the first representative of its restricted sum, by replacement. Apply the coordinate entropy covering inequality to its bit vector on all $`r`$ cyclic translates of $`J`$. Each position occurs $`m`$ times, and each projection has at most $`Y_J(x)`$ possibilities, since translating exponents scales all sums. Thus $`m\ln Y_{[0,r)}(x)\le r\ln Y_J(x)`$. This proves the second assertion with a single exceptional set. [Native covering argument](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md#a-positive-lower-bound-per-root)

## Bounding the cyclotomic determinant at every prime

Write $`d=\varphi(r)`$ and $`L_r=(d/2)\sum_{q\mid r,\ q\ {\rm prime}}\ln q/(q-1)`$. The full-cycle lattice bound gives

~~~math
 \ln Y_{[0,r)}(x)\ge \ln Y(\mu_r)-(L_r-\ln p)_+-O\big(d\ln(2r/d)\big).
                                                                      \tag{3}
~~~

Here reduction also gives $`Y_{[0,r)}(x)\le Y(\mu_r)`$. Because $`r`$ is divisible by the primorial $`s`$ through $`y=(\ln r)^a`$, the cosets of $`\mu_s`$ give $`Y(\mu_r)\le Y(\mu_s)^{r/s}`$. Hence $`r^{-1}\ln Y(\mu_r)\to\kappa`$. Mertens' product theorem gives $`d/r\le\prod_{q\le y}(1-1/q)=o(1)`$, so the last error in (3) is $`o(r)`$. [All-prime fiber bound, equation (3)](../2026-12-16/the-binary-reaching-width-at-every-prime-of-primorial-order.md#a-fiber-bound-for-arbitrary-conductors-and-several-generators)

It remains to bound $`L_r/r`$ in the presence of arbitrary extra prime divisors. Put $`Z=\ln\ln r`$ and $`Q=(\ln r)Z^2`$. Divisors above $`Q`$ contribute at most $`(\ln r)/(Q-1)=o(1)`$ to the sum defining $`2L_r/d`$, and their factors $`1-1/q`$ only decrease the product $`d/r`$. Among sets of primes through $`Q`$ containing all primes through $`y`$, maximize

~~~math
 DS,\qquad D=\prod_{q\ {\rm chosen}}(1-1/q),\qquad
 S=\sum_{q\ {\rm chosen}}\frac{\ln q}{q-1}.
~~~

Adding an unused prime $`q`$ increases this objective by $`D(\ln q-S)/q`$. At an optimizer every unused prime has $`\ln q\le S`$, and deleting a chosen optional prime gives $`\ln q\ge S-\ln q/(q-1)`$. The optional primes thus include every prime in $`(y,Q]`$ with $`\ln q>S`$ and exclude every one with $`\ln q<S-o(1)`$, uniformly since $`y\to\infty`$.

Use $`\sum_{q\le u}\ln q/(q-1)=\ln u+O(1)`$. The forced primes contribute $`aZ+O(1)`$, so $`S\ge aZ-O(1)`$. Summing over the optional top interval now gives $`S=aZ+(\ln Q-S)_++O(1)`$. The possible boundary strip of bounded logarithmic width costs $`O(1)`$ by the same prime sum. Since $`\ln Q=Z+o(Z)`$ and $`a\le1`$, it follows that $`S=(1+a)Z/2+o(Z)`$. The product over forced primes is $`(e^{-\gamma}+o(1))/(aZ)`$. The optional top interval contributes at most $`S/\ln Q+o(1)`$ by Mertens' product theorem, also when $`a=1`$ and this ratio tends to one. Therefore

~~~math
 \frac{L_r}{r}\le\frac12 DS+o(1)
 \le b\,\frac{(1+a)^2}{4a}+o(1).
~~~

This proves the third assertion by (3) and the cyclic covering inequality. At $`a=1/7`$ the right side tends to $`16b/7<0.642<\ln2`$, whereas $`(\ln p)/r\to\ln2`$ at matched width. Adding or removing $`|n-r|`$ positions changes log support by at most $`|n-r|\ln2=o(r)`$ there. The proof leaves open a uniform positive binary rate over every prime and every order at least $`n`$. [Mertens' theorems](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/)
