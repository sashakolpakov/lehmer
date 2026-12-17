# What unequal reciprocal multiplicities in one word force at every prime

Let $`p`$ be prime, $`x\in\mathbb F_p^\times`$, and $`n=\lceil\log_2p\rceil`$. Trim the initial zero positions from a nonzero difference of two binary words of length $`n`$, and normalize the leading sign to obtain a monic integer polynomial $`F`$. Write $`D=\deg F`$, $`m=\lVert F\rVert_1`$, and $`S=\tfrac12\ln m`$. Assume $`D\ge1`$ and the constant coefficient is nonzero. If $`r_y`$ denotes the multiplicity of $`y`$ in $`F\bmod p`$ (zero for a nonroot), put

~~~math
 \Delta=|r_x-r_{1/x}|,\qquad
 \Xi=\frac{D(\ln D+2S)}{\ln p},\qquad
 S_0=\tfrac12\ln20 .
~~~

No order restriction is imposed on $`x`$. Let $`Y_n(x)`$ count ordinary subset sums of its first $`n`$ powers and $`K_n(x)`$ be the inverse probability that two independent fair words agree. Write $`s_{\rm nr}`$ for the infimum of the limiting base-two support rates over nonreciprocal algebraic units and $`\theta>1`$ for the root of $`T^3-T-1`$.

* Every such word and every multiplier satisfy $`\Delta\le S/\ln\theta+\Xi`$. In particular the discrepancy in reciprocal multiplicities is $`O(\ln(2n))`$ for each individual word.
* If $`\Delta>0`$, all the short reversal bounds apply to the original $`Y_n,K_n`$, even when both roots occur. The same holds if some unit lift $`z`$ of $`x`$ has unequal $`p`$-adic valuations at $`F(z)`$ and $`F(z^{-1})`$. Thus $`m\le20`$ and $`D=o(n)`$ give $`Y_n(x)\ge p^{s_{\rm nr}-o(1)}`$ and $`K_n(x)\ge p^{0.40361289-o(1)}`$ under either test.
* The same two growth bounds hold for $`m\to\infty`$, $`D=o(n)`$ and $`\Delta-\Xi\ge(1+\epsilon)\ln m/\ln20`$ for any fixed $`\epsilon>0`$. In particular it suffices that $`D\ln D=o(n\ln m)`$ and $`\Delta\ge(1+2\epsilon)\ln m/\ln20`$ when $`D=o(n)`$. These are upper bounds on the number of differing sites for a given observed excess, and allow both the number and the span to grow.

There is a sharper local test when the squarefree part $`F/\gcd(F,F')`$ has a simple reduction root at the orientation of larger multiplicity $`r`$. In that case $`\Delta>0`$, $`r\ge\ln m/\ln20`$, and $`D=o(n)`$ suffice without a bound on $`\Xi`$. The simple-root condition holds automatically if $`\Xi<1`$. These tests use a single observed polynomial, while the earlier random-word theorem bounded the probability of many common reciprocal multiplicities. [Short reversal bound and native inputs](short-failures-of-digit-reversal-force-growth-at-every-prime.md) · [Random-word multiplicity theorem](reciprocal-root-multiplicities-in-one-ordinary-prime-collision.md)

## Isolating a nonreciprocal factor

Write $`F=\prod_Q Q^{e_Q}`$ over monic irreducible integer polynomials. The trimmed constant coefficient is a unit, so every factor is a unit polynomial. For $`d_Q=\deg Q`$ and $`H_Q=\ln M(Q)`$,

~~~math
               \sum_Q e_Qd_Q=D,\qquad \sum_Qe_QH_Q\le S .
~~~

The second inequality is Jensen's inequality and Parseval since $`\lVert F\rVert_2=\sqrt m`$. For each reciprocal factor $`Q`$, $`T^{d_Q}Q(1/T)=\pm Q(T)`$ gives equal multiplicities at the two residue roots. Therefore if $`r_x>r_{1/x}`$, at least one nonreciprocal $`Q`$ is marked, meaning $`Q(x)=0\bmod p`$. Use $`1/x`$ in place of $`x`$ otherwise when $`\Delta>0`$. Reversing the bits and multiplying by $`x^{n-1}`$ preserves the full endpoint distribution up to relabeling.

Likewise reciprocal factors contribute equal valuations at $`z,z^{-1}`$ for $`z\in\mathbb Z_p^\times`$. If both values of $`F`$ are nonzero, subtract their factor valuations to find a marked nonreciprocal factor on the side with larger valuation. If just one value is zero, any factor actually zero there is nonreciprocal, since a zero reciprocal factor would vanish on both sides. Equivalently the test can use a finite modulus $`p^h`$ at which one word difference vanishes and its inverse reading does not, using the inverse of the same unit lift modulo $`p^h`$. The two marked values are allowed to agree modulo $`p`$. This valuation test detects a factor; the use of high multiplicity below concerns multiplicity over $`\mathbb F_p`$.

For either type of certificate let $`Q`$ be a marked nonreciprocal factor in the chosen orientation and put $`d=d_Q`$, $`H=H_Q`$. Define $`I(s)=\tfrac12((1+v)\ln(1+v)+(1-v)\ln(1-v))`$, $`v=\sqrt{1-e^{-2s}}`$. For $`(Z,c)=(Y_n(x),s_{\rm nr})`$ or $`(K_n(x),0.40361289)`$, the interpolation and native estimates yield

~~~math
 \ln Z\ge \min\{c,I(H)/H\}\ln p
       -O\!\left(1+H+d\ln(2+m\sqrt{n/d})\right).                      \tag{1}
~~~

Indeed use the full width when $`H\le\ln2`$, and $`\lfloor(\ln p)/H\rfloor`$ bits otherwise. In the second case every native largest atom is at most $`\exp(-t I(H))`$ at width $`t`$. In both cases the host $`F`$ supplies the interpolation bound with coefficient one-norm $`m`$. Appending fair bits cannot increase collision probability or decrease support. The proof only needs the selected marked factor to be nonreciprocal. The ratio $`I(H)/H`$ decreases, and at $`S_0`$ is greater than $`0.406>s_{\rm nr}`$. Substitution of $`H\le S`$, $`d\le D`$ gives the fixed-weight assertion and estimate (1) of the short reversal note. [Interpolation and choice of width](short-failures-of-digit-reversal-force-growth-at-every-prime.md#choosing-how-many-bits-to-transfer)

## A local discriminant bound

Use the orientation with $`r_x>r_{1/x}`$. For each marked nonreciprocal factor let $`j_Q`$ be the multiplicity at $`x`$ of its reduction and let $`E`$ be the sum of $`e_Q`$ over these factors. Then

~~~math
 \Delta\le\sum e_Qj_Q,\qquad
 j_Q-1\le v_p(\mathrm{disc}(Q))
   \le \frac{d_Q\ln d_Q+2(d_Q-1)H_Q}{\ln p}.
~~~

For the lower discriminant bound, multiplication by $`Q'`$ on the free integral ring $`\mathbb Z[T]/Q`$ has determinant equal to the discriminant up to sign. Its nullity modulo $`p`$ equals $`\deg\gcd(\bar Q,\bar Q')`$, at least $`j_Q-1`$. The Smith normal form gives the divisibility. For the upper bound apply Hadamard to the Vandermonde matrix, bounding each column at a root $`\alpha`$ by $`\sqrt{d_Q}\max(1,|\alpha|)^{d_Q-1}`$. [Mahler's discriminant inequality](https://ems.press/books/dms/252/4993)

On summing, $`\sum e_Q(j_Q-1)\le\Xi`$ and so $`E\ge\Delta-\Xi`$. Every nonreciprocal unit has $`H_Q\ge\ln\theta`$ by Smyth, whence $`E\le S/\ln\theta`$. This gives the unconditional bound on $`\Delta`$. For the full width, $`D\le n-1`$, $`\ln p>(n-1)\ln2`$ and $`m\le n`$ give the claimed logarithmic size. [Smyth's nonreciprocal measure bound](https://doi.org/10.1112/blms/3.2.169)

When $`\Delta>\Xi`$, a weighted average with weights $`e_Q`$ shows that for every $`\lambda>0`$ at least one marked nonreciprocal factor satisfies

~~~math
                    H_Q+\lambda d_Q
                        \le\frac{S+\lambda D}{\Delta-\Xi}.              \tag{2}
~~~

Take $`\lambda=\epsilon S/(2D)`$ in the growing-weight assertion. Since $`\Delta-\Xi\ge(1+\epsilon)S/S_0`$, (2) gives $`H_Q<S_0`$ and $`d_Q=O_\epsilon(D/\ln m)`$ at this same factor. Thus $`d_Q\ln m=O_\epsilon(D)=o(n)`$, and $`d_Q\ln(2+n/d_Q)=o(n)`$ as well. Inserting these bounds in (1) proves both exponents. The stated sufficient asymptotic conditions give $`\Xi=o(\ln m)`$.

Finally if $`x`$ is a simple root of the squarefree part, exactly one irreducible $`Q`$ is marked and $`j_Q=1`$. Since $`r_x>r_{1/x}`$ it is nonreciprocal, and $`e_Q=r_x=r`$. It satisfies $`H_Q\le S/r`$ and $`d_Q\le D/r`$. Thus $`r\ge S/S_0`$ gives $`H_Q\le S_0`$, $`d_Q\ln m=O(D)`$ and the same conclusion. The squarefree part has degree at most $`D`$ and Mahler measure at most $`e^S`$, hence its nonzero discriminant has absolute value at most $`p^\Xi`$ by the same Vandermonde bound. If $`\Xi<1`$ this discriminant is prime to $`p`$, proving the assertion about simple reduction roots. A uniform positive exponent for inputs with no detected factor remains open.
