# Strides without distant power quotients of ordinary binary words

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and let $`Y`$ count the distinct subset sums of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. Take $`x`$ of order at least $`n`$. A binary word of width $`k`$ is a polynomial with coefficients in $`\{0,1\}`$ and degree below $`k`$. On a stride $`h`$ we test equalities

~~~math
                  (x^h)^u=\pm\frac{W(x^h)}{V(x^h)},\qquad
                  W(x^h)V(x^h)\ne0.                                  \tag{1}
~~~

**Theorem.** Fix $`0<\kappa<1/2`$. There is a set of primes of relative density one with the following properties simultaneously for all sufficiently large primes in the set, every eligible $`x`$, and all integers $`k\ge2`$ and $`b\ge1`$. Put

~~~math
 L=\left\lfloor\frac{n-1}{k-1}\right\rfloor,\qquad
 Q=\left\lceil512\max(k,k^3/b)\right\rceil,\qquad L+1\ge2Q.
~~~

Use exponents $`k-1+b\le |u|\le p^\kappa`$. Every word in (1) uses only original sites since $`(k-1)h<n`$ for $`1\le h\le L`$.

* If $`Y<2^{s_{\rm nr}n}`$, at least $`(L+1)/(8Q)`$ of these strides admit **no** equality (1), for any pair of width-$`k`$ words. Here $`s_{\rm nr}\ge0.40361289`$ is the infimum over all nonreciprocal nontorsion algebraic units and all positive widths $`j`$ of $`j^{-1}\log_2|S_j(\alpha)|`$, with $`S_j`$ the ordinary native subset sums.
* If $`Y\le\sqrt p/(\sqrt{\log p}\log\log p)`$, at least $`(L+1)/(8Q)`$ strides admit no equality (1) satisfying $`u(W(1)-V(1))\le0`$. This includes every pair of equal Hamming weight. All logarithms here without a subscript are natural.

Thus hits leaving fewer than the stated number of strides without a witness force a positive absolute support exponent at the original multiplier. At the first exponent outside the word, $`b=1`$, the guaranteed count is $`\gg n/k^4`$ for $`k=o(n^{1/4})`$. For $`b=k`$ it improves to $`\gg n/k^3`$ for $`k=o(n^{1/3})`$, and for $`b\ge k^2`$ to $`\gg n/k^2`$ for $`k=o(\sqrt n)`$. These conclusions allow all binary numerators and denominators to depend on the stride and prime. [Nonreciprocal growth exponent and bounds](../2026-12-13/when-an-arithmetic-expression-separates-a-power-from-its-inverse.md)

## Finding the strides at one complex conjugate

Let $`\alpha`$ be a nontorsion algebraic unit of degree $`d\le n`$. Among its conjugates choose $`z=R e^{2\pi i\theta}`$ with $`R`$ largest. Applying Dimitrov's theorem to the reciprocal of its monic minimal polynomial gives $`\log R\ge(\log 2)/(4d)`$. Divide the circle into $`Q`$ intervals of length $`1/Q`$, and place the $`L+1`$ points $`0,\theta,\ldots,L\theta`$ in them modulo one. Cauchy–Schwarz counts at least $`(L+1)^2/(4Q)`$ unordered pairs of *indices* in common intervals, using $`L+1\ge2Q`$ to discard the diagonal. Each positive index difference occurs at most $`L+1`$ times. Removing all differences less than $`(L+1)/(8Q)`$ leaves at least $`(L+1)/(8Q)`$ different $`h`$ satisfying

~~~math
         \|h\theta\|_{\mathbb R/\mathbb Z}\le1/Q,\qquad
         h\ge(L+1)/(8Q).
~~~

This argument includes rational angles and repeated points. [Dimitrov, *The Schinzel–Zassenhaus conjecture*](https://annals.math.princeton.edu/articles/22975)

For any such $`h`$, the arguments of the powers $`z^{jh}`$ for $`0\le j<k`$ lie in an arc of half-width $`\gamma=\pi(k-1)/Q`$. Projecting the nonnegative terms of a nonempty word onto its arc bisector gives a modulus at least $`\cos\gamma`$ times the sum of its term moduli. The same holds at $`z^{-h}`$. By interchanging words if necessary assume $`u>0`$, and put $`w=W(1)`$, $`v=V(1)`$. Any native equality in (1), at $`z`$ in place of $`x`$, implies

~~~math
       R^{h(u-k+1)}\le(w/v)\sec\gamma.
~~~

If $`w\le v`$ this gives a bound by $`\sec\gamma`$. For a reciprocal source, $`z^{-1}`$ is also a conjugate. Applying the same projection there to $`W`$ in the identity $`z^{hu}=\pm V(z^{-h})/W(z^{-h})`$ bounds the left side also by $`(v/w)\sec\gamma`$. Thus it is bounded by $`\sec\gamma`$ for unrestricted weights at every reciprocal source. For $`u<0`$ the weight condition after interchange is exactly the one in the theorem.

Now $`L+1\ge n/k`$ and $`\log\sec\gamma\le\gamma^2`$. Since $`512>32\pi^2/\log2`$, we obtain

~~~math
        b h\log R\ \ge\ \frac{b\log2}{32kQ}
        \ >\ \frac{\pi^2 k^2}{Q^2}\ \ge\ \log\sec\gamma.
~~~

This excludes $`|u|\ge k-1+b`$ on all the selected strides. For a reciprocal source with a positive real exterior conjugate, the arc has width zero at every stride and all $`|u|\ge k`$ are excluded even when the denominator has arbitrary weight.

## Preserving the tests at an eligible prime

Work on $`X=2^{n-1}<p<2X`$. The square-root inverse gives a dyadic list of $`X^{o(1)}`$ monic irreducible unit polynomials with degree below $`n`$ and bounded log Mahler measure. Outside $`o(X/\log X)`$ primes this list marks every $`x`$ at the square-root threshold in the theorem. Indeed the inverse collision probability at the shorter width $`\lfloor\log_2p\rfloor`$ is at most $`Y`$. On deleting another $`o(X/\log X)`$ primes, every divisor $`r\ge n`$ of $`p-1`$ has $`\varphi(r)>n`$. Thus cyclotomic polynomials of degree below $`n`$ cannot mark these multipliers. [Square-root inverse and catalogue](../2026-12-11/four-of-six-consecutive-powers-give-a-multiplier-with-many-binary-sums.md#transfer-from-a-complex-conjugate-to-the-finite-field) · [Totient exclusion on the dyad](the-typical-binary-collision-exponent-at-every-exact-order.md#the-first-moment-within-one-order)

For the unrestricted-weight assertion set $`B=2^{s_{\rm nr}n}`$. The plastic number gives $`s_{\rm nr}\le0.405686`$, so $`B`$ is below the square-root threshold for all large $`X`$. At each native source stop at the first width through $`n`$ where the number of endpoints exceeds $`B`$, or at $`n`$ if this never happens. The stopped set has at most $`2B`$ elements. Delete every prime dividing the norm of any nonzero difference there. Each log norm is $`O(n\log(2n))`$, by evaluating the word at the conjugates using the bounded log measure. The total log cost is $`X^{2s_{\rm nr}+o(1)}=o(X)`$. A mark with $`Y<B`$ therefore has exactly the native endpoint count at width $`n`$, since a crossing would inject more than $`B`$ elements into the modular set. Every such source is reciprocal by the definition of $`s_{\rm nr}`$. [Stopping at the first crossing](one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve)

For both assertions delete the primes dividing any nonzero norm of

~~~math
        \alpha^{h u}V(\alpha^h)\ \pm\ W(\alpha^h)
        \qquad(1\le u\le (2X)^\kappa)
~~~

for a listed source, $`1\le h\le L`$ and any permitted width and word pair. Negative exponents are covered by interchanging words. From $`L+1\ge2Q`$ one has $`k=O(\sqrt n)`$, so there are $`X^{o(1)}`$ choices of the source, $`k,h,W,V`$ and the sign. The coefficient one-norm is at most $`2k`$ and the degree at most $`h(u+k-1)`$. Thus the log norm is $`O(n\log(2n)+n(2X)^\kappa)`$. Summing over $`u`$ costs $`X^{2\kappa+o(1)}=o(X)`$. Each modular equality at a surviving mark now holds natively, with nonzero evaluations guaranteed by nonzero reduction. Applying the angular bound to that single source proves both assertions.

## A version at every prime

Fix $`k\ge2`$, $`b\ge1`$ and $`C\ge1`$. There is a constant $`\delta(k,C)>0`$ such that at every sufficiently large prime and every eligible $`x`$ with $`Y\le p^{\delta(k,C)}`$, at least $`(L+1)/(8Q)`$ strides have no equality (1) with

~~~math
                     k-1+b\le |u|\le Ck
~~~

and unrestricted weights. Indeed let $`g=n^{-1}\log Y`$. For sufficiently small $`g`$ the all-prime inverse supplies a reciprocal nontorsion unit $`\alpha`$ reducing to $`x`$, with degree $`O(gn)`$ and log Mahler measure $`O(g)`$. The constants are absolute. Every polynomial in the preceding norm test has degree $`O_C(n)`$ and coefficient one-norm at most $`2k`$, so each nonzero value at $`\alpha`$ has log absolute norm $`O_C(gn(1+\log(2k)))`$. Taking $`\delta(k,C)`$ sufficiently small makes this less than $`\log p`$. This preserves every tested equality at the same source at the original prime. For fixed $`k,b`$, the size condition $`L+1\ge2Q`$ holds eventually. The angular argument applies again. [All-prime inverse in terms of measured support](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width)

For growing $`k`$ the sharp inverse estimate gives, still at every prime,

~~~math
                    \liminf\frac{\log Y}{n}\frac{\log k}{\log\log k}
                    \ \ge\ \log 2 .
~~~

Here $`C`$ is fixed and the lower limit is over any sequence with $`k\to\infty`$, $`L+1\ge2Q`$, and fewer than $`(L+1)/(8Q)`$ strides without a hit in the displayed range through $`Ck`$. It suffices to consider a subsequence where the ratio on the left is bounded, so $`g\to0`$. At least one hit fails to lift to the reciprocal source, by the angular estimate. Its nonzero norm is divisible by $`p`$. Put $`v=\log(1/g)`$. The inverse gives $`\log M(\alpha)+(d/n)(v-\log v-C_0)\le g+O(g^3)`$ for an absolute $`C_0`$. Applying it to the norm bound yields

~~~math
 \frac{\log p}{n}\le(g+O(g^3))
 \max\left\{\frac{\log(2k)}{v-\log v-C_0},\frac{(Ck+k-1)L}{n}\right\}.
~~~

The second entry is bounded in terms of $`C`$, while $`\log p/n\to\log2`$. Boundedness of $`g\log k/\log\log k`$ gives $`v\ge(1-o(1))\log\log k`$. The first entry now proves the claim. A uniform positive exponent for all eligible multipliers, including those with no tested returns, remains open. [Joint inverse estimate for degree and measure, (1)](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)
