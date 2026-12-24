# Three factors inside the ordinary binary sums

## A Fourier bound at every retained input

Use the [retained inputs](covering-the-prime-cycle-by-reciprocals-alone.md#a-transition-between-one-and-two-times-the-counting-bound). Thus $n=2^j$, $p$ is an $n$-bit prime, $x$ has order at least $n$ modulo $p$ and

~~~math
 A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad B=A\setminus\{0\},\qquad
 N=|B|,\quad S=\ln|A|,\quad s=S/n,\quad g=(\ln p)/S .
~~~

At lengths with $`i^3s_i\ge j^3s_j`$ for $`j<i\le2j`$ and $`s_j\to0`$, where $`s_j`$ is the minimum rate at length $2^j$, allow $`s\le(1+C/j)s_j`$ for any fixed $C\ge0$. In particular $g\to\infty$ and $g=O((\ln n)^3)$. We discard **no primes** among these inputs.

Fix a nonempty finite list of integral polynomials $`P_i`$ of common degree $e$ divisible by four, with strictly positive coefficients at every index from zero through $e$, and common mass $`q=P_i(1)`$. The single constant $`P_1=1`$ is allowed. Write $`e_p(a)=\exp(2\pi\mathrm i a/p)`$.

**Theorem.** There is a random $`z\in\mathbb F_p^\times`$ such that $`P_i(x)z\in B`$ simultaneously for every $i$ and

~~~math
  \boxed{\displaystyle
   \max_a\Pr(z=a)\le N^{-1+o(1)},\qquad
   \max_{t\ne0}|\mathbb E\,e_p(t/z)|
       \le \Delta:=\exp(-c(\ln p)/g^3) .}                            \tag{1}
~~~

Here $c>0$ is absolute. The length threshold may depend on the fixed list. In particular $\Delta$ is smaller than every fixed negative power of $n$ eventually.

The proof uses three factors to turn the lifted moment estimates at the square-root scale into cancellation. The [integer applications](equal-integer-sums-in-every-reciprocal-interval.md) use both parts of (1).

## Simultaneous binary representatives

Use the [lift and stable multiple](covering-the-prime-cycle-by-reciprocals-alone.md#a-multiplication-table-inside-the-binary-set). Thus $\alpha$ reduces to $x$, has degree $d\to\infty$ and log Mahler measure $H$ with $nH\sim S$, $d\ln n=o(S)$. There is a monic multiple $G$ of its minimal polynomial with $D=\deg G$ satisfying $D\ln n=o(S)$. In $R=\mathbb Z[X]/(G)$ put $m=(n-e)/4$. Real representatives are taken in the real scalar extension.

We recall two consequences of the [rounding estimates preceding (12)](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#the-same-error-for-all-alphabets-and-additive-images).

* At length $m$ the image of $[-\omega,\omega]^m$ contains a fundamental cell of $R$, with $\omega=o(1)$. The [projected cell proof (7)](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#an-integer-center-and-the-passage-to-bits) applies here too. Indeed the log covolume increments are at most $\lambda=o(1)$ from length $`m_*=o(n)`$ onward. Every position is an endpoint of an interval of at least $`m_*+1`$ positions since $`m>2m_*`$. The endpoint leverage bound $2\lambda$ on this interval persists upon adjoining the other columns. This gives $\omega=\pi\sqrt{2\lambda}$.
* At length $n$ an integral element with real coefficients in $[\eta,1-\eta]$, for the $\eta=o(1)$ supplied by rounding, is binary if the coefficients on one interval of the prescribed length $`b_*=o(n)`$ are all within $1/100$ of $1/2$.

Subtract a cell representative from the constant coefficient vector of length $m$ with all entries $1/(2q)$. This gives $`c_0\in R`$ with real coefficients $1/(2q)+O(\omega)$ on that block. Also put

~~~math
                b=\left\lceil 20D\ln n/H\right\rceil=o(n).
~~~

There is $w\in R$ nonzero at $\alpha$, with real representative of length $b$ bounded coefficientwise by $n^{-10}$. Indeed the [binary lower bound (1)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md) at $b/d\to\infty$ gives at least $e^{bH}>n^{10D}$ distinct readings at $\alpha$. Two of their polynomials agree modulo $n^{10}R$. Divide their difference by $n^{10}$.

Write $`\mathcal A_l`$ for the binary polynomials of length $l$. Form three sets in $R$, evaluate at $\alpha$ and remove zero, obtaining $`U_1,U_2,U_3`$ respectively from

~~~math
      c_0+w\mathcal A_{m-b},\qquad
      1+X^m+w\mathcal A_{m-b},\qquad
      1+X^{2m}+w\mathcal A_{2m-b}.
~~~

Their product before evaluation has a real representative of length $4m$ with coefficients $1/(2q)+O(\omega+n^{-7})$. Indeed the unperturbed product repeats the first block four times. The perturbations on each factor are bounded by $n^{-9}$ per coefficient and a coefficient of the triple product uses at most $n^2$ terms. Multiplying by $`P_i`$ gives length $n$ and changes the error bound by a factor at most $q$. At indices $e,\ldots,4m-1$ the main term is exactly $q/(2q)=1/2$. At the ends it is between $1/(2q)$ and $1/2$, since each partial coefficient sum is an integer between one and $q$. Both rounding conditions hold eventually, even for large fixed $q$. This proves simultaneous binary representability.

Set $`(m_1,m_2,m_3)=(m,m,2m)`$. At every embedding $\sigma$ each element in $`U_i`$ is bounded in modulus by $`W_{i,\sigma}=2n\max(1,|\sigma\alpha|)^{m_i}`$. The log budgets and set sizes satisfy

~~~math
 T_i=\sum_\sigma\ln W_{i,\sigma}=m_iH+d\ln(2n),\qquad
 L_i=\ln|U_i|=T_i+o(S),\qquad
 (T_1,T_2,T_3)/S\longrightarrow(1/4,1/4,1/2).
~~~

For the lower bound apply the binary lower bound at $`m_i-b`$ and use $w(\alpha)\ne0$. For the upper bound, distinct readings are separated by $`e^{-T_i/d}`$ in the maximum norm after scaling embedding coordinates by $`W_{i,\sigma}^{-1}`$, by integrality of the absolute norm. Packing in real dimension $d$ gives the result.

Reduction is injective on the separate sets and on the set of products, and preserves nonvanishing. The log norm bounds on differences are at most $`\sum_i T_i+d\ln2<\ln p`$. Each $`P_i(x)`$ is also nonzero by $d>e$ and the norm bound $`eH+d\ln q<\ln p`$. Take $z$ to be the reduced product of independent uniform draws from the three sets. Each nonzero product has at most $\exp(o(S))$ representations by the [ideal divisor and generator estimates](high-moments-of-reciprocals-of-ordinary-sums.md#bookkeeping-for-ideals-and-generators). Indeed the three principal ideals divide a fixed ideal of log norm $O(S)$, and the generators obey the bounds above. This proves the atom estimate in (1).

## Three signed sums near the square-root scale

For $i=1,2,3$ let $`r_i`$ be the largest even integer with $`2r_i T_i\le\ln p`$. Thus $`r_i\sim(\ln p)/(2T_i)`$ and $`r_i=O(g)`$. Write $`\rho_i`$ for the law of the reciprocal of a uniform reduced element of $`U_i`$. Let $`\sigma_i`$ be the law of a sum of $`r_i`$ independent draws from $`\rho_i`$ with half the signs positive and half negative. With norms taken for counting measure,

~~~math
       |\mathop{\mathrm{supp}}\sigma_i|\le p^{1/2+o(1)},\qquad
                    \|\sigma_i\|_2^2\le p^{-1/2+o(1)} .             \tag{2}
~~~

The first bound follows from $`r_iL_i\sim(\ln p)/2`$. For the second, a collision lifts after clearing the $`2r_i`$ denominators because

~~~math
                    (2r_i-1)T_i+d\ln(2r_i)<\ln p .
~~~

The [ideal count for reciprocal moments](high-moments-of-reciprocals-of-ordinary-sums.md#recording-the-common-prime-factors-only-once) only needs the embedding budgets and nonzero integral entries. With coefficients $\pm1$, the maximum denominator valuation at every prime ideal occurs at least twice. The cited count divided by the number of draw sequences gives

~~~math
   \ln\|\sigma_i\|_2^2\le -2r_iL_i+r_iT_i+
   O\left(r_i d\ln(2+T_i/d)+r_i T_i\,\frac{\ln(4r_i)}{\ln T_i}\right)
          =-(1/2+o(1))\ln p .
~~~

Here $`\ln r_i=o(\ln T_i)`$ because $g=O((\ln n)^3)$.

Applying conditional Jensen successively to each factor gives

~~~math
 |\mathbb E\, e_p(t/z)|^{r_1 r_2 r_3}
 \le \left|\sum_{a,b,c'}\sigma_1(a)\sigma_2(b)\sigma_3(c')
                                      e_p(tabc')\right| .            \tag{3}
~~~

At each step keep the other two variables fixed inside the conditional expectation. Raising its absolute value to an even power introduces exactly the signed sum for that variable. Take the outer expectation and repeat.

## Incidences give a power saving

Set $\delta=1/100$. Remove the atom at zero and every atom larger than $p^{-1/2+\delta}$ from each $`\sigma_i`$, calling the remaining measures $`\nu_i`$. The total removed mass is at most $p^{-\delta+o(1)}$ by (2). Let $\theta$ be the measure of $bc'-b'c''$ for independent pairs with measure $`\nu_2\otimes\nu_3`$. For $t\ne0$ the trimmed trilinear sum $F$ in (3) satisfies

~~~math
        |F|^2\le \sum_a\nu_1(a)\widehat\theta(ta)
                       \le \sqrt p\,\|\nu_1\|_2\|\theta\|_2 .         \tag{4}
~~~

This is Cauchy–Schwarz first in $a$, then against the Fourier transform of $\theta$, with $`\widehat\theta(u)=\sum_v\theta(v)e_p(uv)`$.

Enlarge the supports of $`\nu_2,\nu_3`$ to sets of nonzero residues of equal size $M=p^{1/2+o(1)}$. To bound $`\|\theta\|_2^2`$ count solutions of

~~~math
                b_1c_1-b_2c_2-b_3c_3+b_4c_4=0
~~~

in these sets. Fix $`c_3,b_4`$. There are $M^3$ points $`(b_1,b_2,b_3)`$ and $M^3$ distinct planes

~~~math
                   c_1X-c_2Y-c_3Z=-b_4c_4 .
~~~

In the dual chart with fixed nonzero coefficient of $Z$ the planes form a Cartesian grid. Any line contains at most $M$ grid elements since some coordinate varies. As $M^3=o(p^2)$, [Rudnev's point-plane incidence bound](https://arxiv.org/abs/1407.0426) gives $O(M^{9/2}+M^4)$ incidences. Sum over the two fixed variables and restore the eight weights to obtain

~~~math
     \|\theta\|_2^2\ll M^{13/2}p^{-4+8\delta}
                         =p^{-3/4+8\delta+o(1)} .
~~~

Equations (2) and (4) now give $`|F|^2\le p^{-1/8+4\delta+o(1)}`$. Restoring the discarded mass still gives a bound by $p^{-1/200}$ for the right side of (3) eventually. Taking the root in (3) proves (1).
