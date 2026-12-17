# The critical period that recovers the dyadic drop and the modular level

For $`r\ge1`$ let $`G_r=\min_P2^{\deg P}\|P^{[r]}\|_1`$, over minimal polynomials of nontorsion algebraic units, where $`P^{[r]}`$ raises each root to its $`r`$th power with multiplicity. Define

~~~math
 c_m=(G_{64m^6}/1024)\bmod 2,\qquad S=\{m:c_m=1\},\qquad
 D=\{m:c_m=1,\ c_{2m}=0\}.
~~~

Write $`\Delta(z)=q\prod_{n\ge1}(1-q^n)^{24}`$, with $`q=e^{2\pi i z}`$. The cusp form $`B(z)=\sum_{m\in D}\Delta(mz)`$ is always a finite sum. Its normalized period at the critical integer one is the nonnegative rational number

~~~math
  P=\frac{\int_0^\infty B(iy)\,dy}{\int_0^\infty\Delta(iy)\,dy}
    =\sum_{m\in D}\frac1m .                                      \tag{1}
~~~

When the degree-ten benchmark attains the least measure, $`D`$ is empty and $`P=0`$. After any drop below the benchmark, let $`M`$ be the first positive integer prime to $`31`$ with $`c_M=0`$, and put $`k=\max\{j\ge0:c_{2^j}=1\}`$. Write $`L`$ for the least level of $`B`$ with trivial character. Then

~~~math
 v_2(P)=-k=-v_2(L),\qquad
 0\le \ln L-\ln\mathop{\mathrm{den}}(P)=O(M/\ln M),\qquad P>1/4 .
                                                                    \tag{2}
~~~

Here $`\mathop{\mathrm{den}}(P)`$ is its reduced positive denominator. Since $`\ln L\ge(1-o(1))M`$, one critical value records its logarithm up to relative error $`O(1/\ln M)`$. [Least-level theorem and estimate](the-least-level-of-the-discriminant-sum-from-doubling-the-score-index.md)

## The critical value and its dyadic denominator

The product for $`\Delta(iy)`$ is positive, and its cusp expansions give exponential decay at infinity and decay of order $`O(y^{-12}e^{-2\pi/y})`$ at zero. Thus the denominator in (1) is positive and finite. The change of variable $`t=my`$ proves (1) term by term. With the common archimedean completion $`\Lambda_\infty(f,s)=(2\pi)^{-s}\Gamma(s)L(f,s)`$, the Mellin integral gives $`P=\Lambda_\infty(B,1)/\Lambda_\infty(\Delta,1)`$. If the completion includes the level factor $`N^{s/2}`$, its ratio at the respective levels is $`\sqrt L\,P`$ for nonzero $`B`$. The vertical integration path gives the modular symbol from zero to infinity with constant polynomial coefficient. Its factor of $`i`$ cancels in the ratio. [Modular symbols and critical integers](https://wstein.org/books/modform/modform/modular_symbols.html)

The score comparison gives $`c_1=1`$, $`c_{31m}=0`$ and $`c_{hm}\le c_m`$ for all positive $`h,m`$. At the benchmark all integers prime to $`31`$ are selected. After a drop every selected index is less than $`bM`$, with $`b=(17/6)^{1/6}<6/5`$. Each selected index divides an element of $`D`$ by repeated doubling, so $`L=\mathop{\mathrm{lcm}}D=\mathop{\mathrm{lcm}}S`$. [Score inputs and the active indices](the-least-level-of-the-discriminant-sum-from-doubling-the-score-index.md#recovering-the-level-at-the-cusp-zero)

Now $`2^k\in D`$, and $`2^{k+1}`$ is missing, so $`M\le2^{k+1}`$. All indices in $`D`$ are less than $`2b\,2^k<3\cdot2^k`$. An index with dyadic valuation at least $`k+1`$ would force $`2^{k+1}\in S`$ by divisibility. Therefore $`2^k`$ is the unique index of maximal dyadic valuation. In (1) this gives $`2^k P\equiv1\pmod{2\mathbb Z_2}`$, proving the first identity in (2).

Consequently $`P\in2\mathbb Z_2`$ is equivalent to benchmark persistence. A weaker independent bound $`v_2(\mathop{\mathrm{den}}(P))\le K`$, for a specified integer $`K\ge0`$, would make $`c_{2^{K+1}}`$ decisive. It is one at persistence and zero after a drop. This leaves a divisibility question about the actual score period. Cusp forms in the same oldspace can have arbitrary dyadic denominator in this normalization, since $`\Delta(2^jz)`$ gives period $`2^{-j}`$.

## Large primes survive reduction of the fraction

Suppose there is a drop and $`M`$ is sufficiently large. Take a prime $`p\mid L`$ with $`p>4bM/\ln M`$. Then $`p^2>bM`$, so $`v_p(L)=1`$. At least one index in $`D`$ is divisible by $`p`$. Put $`J=\lfloor(\ln M)/4\rfloor`$. In the residue field, multiplying (1) by $`p`$ gives

~~~math
          pP\equiv \sum_{j\, :\, pj\in D} j^{-1} \pmod p,
           \qquad 1\le j\le J\lt p .
~~~

In this display the sum is nonempty. With $`Q=\mathop{\mathrm{lcm}}(1,\ldots,J)`$ its numerator over $`Q`$ is a positive integer at most $`Q(1+\ln J)`$. The Chebyshev function satisfies $`\ln Q=\psi(J)\le2J`$ for large $`J`$, so this upper bound is at most $`M^{1/2}(1+\ln J)<p`$ for all sufficiently large $`M`$. Also $`p\nmid Q`$. Thus $`v_p(P)=-1`$ and the full $`p`$-part of the level survives.

The denominator of (1) divides $`L`$. Every remaining prime divides it to at most the exponent it has in $`L`$, and $`p^{v_p(L)}<bM`$. Summing the largest possible losses gives

~~~math
  0\le \ln L-\ln\mathop{\mathrm{den}}(P)
    \le \pi(4bM/\ln M)\ln(bM)=O(M/\ln M).
~~~

The final inequality uses the Chebyshev prime-counting estimate. [Prime-counting and Chebyshev functions](https://www.math.lmu.de/~forster/v/ann/annth_11.pdf)

## The real size and the height

There is one last selected element of each doubling chain beginning at a selected odd integer, giving a bijection between those odd integers and $`D`$. Thus $`|D|\ge(29/62)(M-1)`$. Indeed among $`1,\ldots,M-1`$ at least $`(M-1)/2`$ are odd and at most $`(M-1)/31`$ are multiples of $`31`$. Every element of $`D`$ lies in $`[M/2,bM)`$, since $`2m`$ is missing and prime to $`31`$ for $`m\in D`$. Hence

~~~math
             P>\frac{29(M-1)}{62bM}>\frac14\quad(M\ge3),
             \qquad P<2b.
~~~

When $`M=2`$ the only selected index is $`1`$ and $`P=1`$. The logarithmic Weil height $`h(P)=\ln\max\{|\mathop{\mathrm{num}}(P)|,\mathop{\mathrm{den}}(P)\}`$ therefore equals $`\ln\mathop{\mathrm{den}}(P)+O(1)`$ with an absolute constant.

There is a narrower real interval for large $`M`$. The finite sum telescopes to $`P=\sum_{m\in S}(-1)^{m-1}/m`$, using $`c_m-c_{2m}`$ in (1). The corresponding infinite alternating sum over indices prime to $`31`$ is $`(30/31)\ln 2`$ by deleting the multiples of $`31`$. Truncating this latter sum at $`M-1`$ costs $`O(1/M)`$ by the alternating-series remainder applied before and after deletion. The remaining selected indices lie in $`[M,bM)`$. In either parity the harmonic weight on that interval at indices prime to $`31`$ is $`(15/31)\ln b+O(1/M)`$ by summation over residue classes modulo $`62`$. Bounding the positive and negative contributions separately gives

~~~math
 \left|P-\frac{30}{31}\ln2\right|\le\frac{15}{31}\ln b+O(1/M) .
~~~

The actual score carries more information when the winning degree is large. Let $`d`$ be the degree of any minimizing polynomial at width $`64M^6`$. For $`0<\epsilon<1/43`$, there are $`O_\epsilon(Md^{-1/43+\epsilon})`$ selected indices at or above $`M`$. Each contributes at most $`1/M`$ in absolute value to the finite alternating sum. Together with the truncation estimate this gives the following error bound. [Surviving-index estimate, equation (1)](individual-powered-coefficients-and-sixth-power-windows-at-the-first-omission.md)

~~~math
                  P=\frac{30}{31}\ln2+
                      O_\epsilon(M^{-1}+d^{-1/43+\epsilon}) .
~~~


These are consequences for the period of a putative first omission. An independent proof of the required dyadic divisibility of the score period remains open.
