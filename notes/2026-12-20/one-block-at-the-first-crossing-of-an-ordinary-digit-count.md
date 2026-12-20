# One block at the first crossing of an ordinary digit count

## The finite question

For a positive integer $k$ put $n=k^7$ and $b=2^{k^5}$. Take an $n$-bit prime $p$ and $x$ of order at least $n$ modulo $p$. All counts in this test are in the additive prime cycle. Let

~~~math
     A_j=\left\{\sum_{i\lt j}\epsilon_i x^i:\epsilon_i\in\{0,1\}\right\},
                   \qquad B_j=|bA_j|.
~~~

Here $bA_j$ is the $b$-fold sumset, equivalently the set of readings with integer digits from zero through $b$.

Require $|b^3 A_k|=(b^3+1)^k$. Starting at $j=2k$ take the **first** $j\le k^2$ satisfying

~~~math
                     B_j\le (b+1)^k 2^{(j-k)/2}.                      \tag{1}
~~~

Call this index $w$. Skip the input if it does not exist or equals $2k$. Set $T=w/k$. By monotonicity,

~~~math
            2^{-1/2}<\frac{B_w}{(b+1)^k2^{(w-k)/2}}\le1.
~~~

Thus the test concerns a window only half a bit wide in the logarithm of the count.

**Question.** Are there absolute $\eta>0$ and $T_0$ such that at every retained input with $T\ge T_0$,

~~~math
                     \boxed{\displaystyle B_{w+k}\ge e^{\eta k}B_w?}  \tag{2}
~~~

This is equivalent to [uniform exponential growth of the original binary sums](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent). Unconditionally, for sufficiently large $T$ we have

~~~math
       \frac1k\ln\frac{B_{w+k}}{B_w}
         \ge\frac{1-\cos(\pi/(\lceil T\rceil+1))}{2}-e^{-k^2}
         \gg\frac1{T^2}.                                               \tag{3}
~~~

The open step is to remove the dependence on $T$. The large exponents in the definitions of $b,n$ separate elementary counting errors. They are convenient choices.

## Recovering the polynomial from the counts

All estimates below are uniform for sufficiently large $k$. The first requirement excludes every nonzero relation of width $k$ with coefficients of magnitude at most $b^3$, by writing each coefficient as a difference of two digits. In the box $[0,b]^{k+1}$ of integer words, all differences of words giving the same residue lie on one rational line. Indeed a nonzero difference must have nonzero last entry, and canceling the last entries of two such differences produces a relation of width $k$ with coefficients of magnitude at most $2b^2$.

By (1) the largest fiber on these $k+1$ positions has size at least $(b+1)2^{-(w-k)/2}$. Its differences are integer multiples of a primitive polynomial $P$ of degree $k$, and

~~~math
               \|P\|_\infty\le 2\cdot2^{(w-k)/2}.
~~~

This follows by taking the two extreme multiples on the line. Also $P(x)=0\bmod p$, since a nonzero multiple in a difference has multiplier of magnitude at most $b\lt p$.

The polynomial is irreducible. Otherwise a proper primitive factor would vanish at $x$ and have coefficients of magnitude at most $`2^k M(P)\le2^k\sqrt{k+1}\|P\|_\infty\lt b^3`$ by the elementary coefficient bound and Jensen. Its constant term cannot vanish, and it cannot be cyclotomic since the order of $x$ would then divide some $m$ with $\varphi(m)=k$, hence $m\le2k^2$.

At every width at most $w+k$, two words whose difference has coefficients of magnitude at most $2b$ agree modulo $p$ exactly when the difference polynomial is divisible by $P$ over $\mathbb Q$. Indeed pseudo-division multiplies the current polynomial by the leading coefficient of $P$ and subtracts an integer multiple of a shift of $P$ at each step. The final remainder still vanishes at $x$ for an agreeing pair, and has coefficient bound

~~~math
            2b(2\|P\|_\infty)^{w+k}
                          \le b\exp(O(k^4))\lt b^3 .
~~~

It must vanish identically. The converse follows by Gauss's lemma.

If the leading coefficient had magnitude at least two, use arbitrary digits through $b$ on the first $k$ sites and binary digits on the rest. All $(b+1)^k2^{w-k}$ readings would be distinct, since a nonzero difference involving a later site has leading coefficient of magnitude one. The same argument with the order reversed treats the constant coefficient. Both contradict (1), so we can choose $P$ monic with unit constant coefficient. A root $\alpha$ is a nontorsion algebraic unit of degree $k$.

## Counting at the two widths

For $k\le j\le w+k$ let $v_i$ be the power-basis columns at $\alpha$, and $Z_\alpha(j)$ the volume of $K_j=\sum_{i<j}[0,v_i]$. Then

~~~math
             \ln B_j=k\ln(b+1)+\ln Z_\alpha(j)+O(e^{-2k^2}).          \tag{4}
~~~

For the upper bound translate a unit cube by each distinct integer reading. The disjoint interiors fit into $(b+1)K_j$ since the first $k$ columns form the identity. For the lower bound let $`D=2+\sum_{i<j}\|v_i\|_\infty`$. Monic reduction as above gives $D\le\exp(O(k^4))$. Every integer point of

~~~math
                   D\sum_{i\lt j}v_i+(b-2D)K_j
~~~

is attainable. Choose real digits in $[D,b-D]$, round the digits beyond the initial basis down, and adjust the initial digits to recover the point exactly. They are then integers in $[0,b]$. This body contains a translate of $(b-2D-1)K_j+[0,1]^k$, so rounding all points of that translate of $(b-2D-1)K_j$ coordinatewise up supplies at least $(b-2D-1)^k Z_\alpha(j)$ distinct integer points. Each rounded point accounts for volume at most one. The modular equivalence above proves (4).

Put $H=\ln M(P)$ and $R=k^{-1}\ln(B_{w+k}/B_w)$. The [two lower bounds (1)–(2)](two-lower-bounds-for-each-increment-of-the-abel-threshold.md) and (4) give (3) and

~~~math
                          R\ge \ln\cosh H-e^{-k^2}.                  \tag{5}
~~~

Moreover (1) and (4) give $k^{-1}\ln Z_\alpha(w)=O(T)$. The [short-block upper bound (1)](the-volume-gained-by-appending-a-short-block-of-powers.md#a-bound-for-every-block) now gives

~~~math
                R\ll\sqrt{H+1/\ln T}+H+1/\ln T .                    \tag{6}
~~~

The argument for that bound uses $N=Td$ integral and applies to real $T=w/k$ verbatim. Thus on **any** sequence of retained inputs with $T\to\infty$, the observed $R$ tends to zero exactly when $H$ does.

## Realizing the first crossing at primes

If $h=\inf_\alpha\ln M(\alpha)>0$ over nontorsion algebraic units, (5) proves (2). We prove the converse by constructing retained inputs if $h=0$.

Fix an arbitrarily large integer $L$. Choose a nontorsion unit $\beta$ of degree $d$ with log measure $H$ so small that

~~~math
            \frac1d\ln Z_\beta(2d)>L\ln 2,\qquad H<1/L .
~~~

Indeed the [lower bound for the initial shift volume](recovering-binary-blocks-from-a-rational-representation-of-a-shift.md#a-test-by-integer-minors) gives $d^{-1}\ln Z_\beta(2d)\gg H^{-1/3}$. For this fixed unit choose an integer $J>L$ with

~~~math
                 \frac1d\ln Z_\beta(Jd)<(J-1)(\ln2)/2 .
~~~

This follows from the [slope at infinity for a fixed unit](the-exact-abel-threshold-at-a-fixed-number-of-positions-per-dimension.md#the-slope-at-infinity).

Let $q$ run through sufficiently large primes, $k=dq$ and $\alpha^q=\beta$. By the [radical and prime selection argument](the-largest-doubling-of-repeated-ordinary-subset-sums.md#attaining-the-bound-with-growing-degree), $\alpha$ has degree $k$ and reductions $x$ of order at least $n$ at $\gg_\beta 2^n/n$ primes of $n=k^7$ bits. Indeed the minimal polynomial is $P_\beta(X^q)$. At a prime with a reduction of $\beta$ and $q\nmid p-1$ one can take the unique $`q`$th root of that reduction. The exclusion of primes dividing a norm of $\beta^i-1$ for $1\le i<n$ costs $O_\beta(n^2)$ primes. The log measure stays $H$. The $q$ exponent classes give independent coordinate spaces, so

~~~math
                       Z_\alpha(tk)=Z_\beta(td)^q
                              \qquad(t=2,J).                         \tag{7}
~~~

We can avoid every modular equality between distinct algebraic readings with digits through $b^3$ at width $Jk$. There are at most $(b^3+1)^{2Jk}=\exp(O_J(k^6))$ pairs. For each nonzero difference the absolute norm has logarithm at most $k\ln(Jk b^3)+Jk H=O_J(k^6)$ by multiplication over the embeddings. A prime causing such an equality must divide this norm. These exclusions leave eligible primes.

At one such prime the first $k$ powers satisfy the injectivity test, and (4) holds through $Jk$ by the same rounding proof with the polynomial $P_\beta(X^q)$. By (7), the count at $2k$ already exceeds the right side of (1) even with $j=Lk$ there. Monotonicity thus rules out every crossing through $Lk$. At $Jk$ there is strict passage below the threshold. Taking $k>J$ gives $L<T\le J$ at the first crossing. The polynomial recovered at the crossing equals $P_\beta(X^q)$ up to sign. Indeed its coefficient bound above is below $b^3$, so the chosen collision exclusions transfer its vanishing to $\alpha$, and both degrees are $k$. Thus (6) uses exactly the original $H$, even if $w+k>Jk$. Now let $L\to\infty$ and use (6) to obtain $R\to0$. This proves the equivalence with $h>0$ and hence with the binary growth assertion.
