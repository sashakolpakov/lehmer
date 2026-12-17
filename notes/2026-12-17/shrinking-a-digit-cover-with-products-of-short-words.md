# Shrinking a digit cover with products of short words

For a prime $`p`$ and $`x\in\mathbb F_p^\times`$ put

~~~math
 S_m=\left\{\sum_{i=0}^{m-1} e_ix^i:e_i\in\{0,1\}\right\},\qquad
 K_m=\min\{t\ge1:tS_m=\mathbb F_p\}.
~~~

Here $`tS_m`$ denotes a sum of $`t`$ copies of $`S_m`$. Equivalently, each digit independently takes the integer values from zero through $`t`$. Let $`n,s\ge1`$ and $`b=K_n`$. The following bounds use only this one multiplier.

If $`T`$ consists of distinct values of nonnegative integer polynomials of degree less than $`s`$ and coefficient sum at most $`D`$, and $`|T|\ge2`$, then

~~~math
 K_{n+s-1}\le 8D\min\{t\ge1:|tS_n|\,|T|>p\}
    \le 8D\left\lceil(b+1)^{1-\log_p|T|}\right\rceil.               \tag{1}
~~~

If $`x^j=a/q`$ in $`\mathbb F_p`$ with nonzero coprime integers $`a,q`$ prime to $`p`$, put $`M=\max(|a|,|q|)`$. For $`M\ge2`$ and every $`k,j\ge1`$,

~~~math
   K_{n+kj}\le 2\left\lceil\frac{b}{M^k}+kM\right\rceil .          \tag{2}
~~~

For the first bound take $`T=S_n`$, $`D=n`$ and $`n=\lceil\log_2p\rceil`$. At every sufficiently large prime and every mark of multiplicative order at least $`n`$, the all-prime support estimate gives $`\log_p|S_n|\ge c(\ln\ln n/\ln n)^3`$ for an absolute $`c>0`$. Consequently,

~~~math
 K_{2n-1}\le16n(b+1)^{\,1-c(\ln\ln n/\ln n)^3}.                       \tag{3}
~~~

If $`\ln b\ge C(\ln n)^4/(\ln\ln n)^3`$ for a sufficiently large absolute $`C`$, this gives $`K_{2n-1}\le b^{1-c'(\ln\ln n/\ln n)^3}`$ with absolute $`c'>0`$. The exponent saving in (3) still decreases with the width. [All-prime support estimate, equation (1)](../../research/lehmer-mahler-measure/lifting-small-geometric-binary-fibers-at-every-prime.md)

The second bound proves a fixed exponent saving on an arithmetic class. Suppose $`j\le J`$ for some fixed positive integer $`J`$, $`n=\lceil\log_2p\rceil\ge J`$, and $`2\le M\le b^{1-\delta}`$ for some $`0<\delta<1`$. Set $`k=\lfloor n/j\rfloor`$. Then $`M^k\ge2^{n/j-1}\ge b^{1/j}/2`$ since $`b\le p-1`$. Width monotonicity and (2) give

~~~math
       K_{2n}\le (2n+6)b^{1-\min(\delta,1/J)}.                         \tag{4}
~~~

This class requires no lower bound on the number of binary sums. For $`M\ge2^j`$ one also gets $`K_{2n}\le2(n+1)M+2`$, since $`b/M^k\le2^j\le M`$.

## Covering from a rectangle of evaluations

Take two subsets $`A,T\subset\mathbb F_p`$ with $`|A||T|>p`$. For $`\xi`$ uniform in $`\mathbb F_p`$ the average number of ordered pairs of points of $`A\times T`$ with equal reading $`u+\xi v`$ is

~~~math
 |A||T|+\frac{|A|^2|T|(|T|-1)}p<\frac{2(|A||T|)^2}p .
~~~

For some $`\xi`$, Cauchy–Schwarz therefore gives $`|A+\xi T|>p/2`$, so every residue belongs to $`2(A+\xi T)`$. At this same $`\xi`$ there are two distinct points with equal reading, since $`|A||T|>p`$. Their second coordinates differ. Hence $`\xi=(u_1-u_2)/(v_1-v_2)`$ for some $`u_i\in A`$, $`v_i\in T`$ and $`v_1\ne v_2`$. Multiplying the full cover by its denominator yields

~~~math
      2(v_1-v_2)A+2(u_1-u_2)T=\mathbb F_p .
~~~

The twos on the left denote sums of two copies. Each element is a sum of four products from $`AT`$ minus another four. This is the elementary projection argument behind finite-field sums-of-products covering estimates. [Rudnev, *An improved estimate on sums of product sets*](https://arxiv.org/abs/0805.2696)

Apply this with $`A=tS_n`$. A product from $`AT`$ has a nonnegative representative of degree at most $`n+s-2`$ with every coefficient at most $`tD`$, by coefficient convolution. The signed cover above has representatives with coefficients in $`[-4tD,4tD]`$. A common translation by the polynomial with coefficient $`4tD`$ at every site preserves a cover of the entire group. This proves the first inequality of (1). For $`1\le t\le b`$ the digit-alphabet comparison yields $`|tS_n|\ge p^{\ln(t+1)/\ln(b+1)}`$. Taking the ceiling in (1) makes $`t+1>(b+1)^{1-\log_p|T|}`$. If that ceiling exceeds $`b`$, the cover at $`b`$ already meets the strict product condition. [Sharp comparison of digit alphabets](../../research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md)

## Rewriting each digit along a power progression

First suppose $`|a|=M`$. Given an integer $`0\le h\le b`$, successively divide to obtain

~~~math
     h=\sum_{i=0}^k h_i a^i q^{k-i},\qquad
     |h_i|\le M/2\ (i\lt k),\qquad |h_k|\le b/M^k+kM/2 .
~~~

Indeed, start with $`H_0=h`$. At step $`i<k`$ solve $`h_i q^{k-i}\equiv H_i\pmod a`$ using a nearest-to-zero representative, and put $`H_{i+1}=(H_i-h_iq^{k-i})/a`$. The bound for $`h_k=H_k`$ follows by dividing the displayed expansion by $`a^k`$ and using $`|q/a|\le1`$. If $`|q|=M`$ exchange $`a,q`$ and reverse the list of coefficients.

In the field $`a/q=x^j`$. After division by $`q^k`$, the formula for $`h`$ uses the sites $`0,j,\ldots,kj`$. Replace each digit of a covering word of width $`n`$ by this expression, shifting its sites by the old position. This represents the old output times $`q^{-k}`$. In each coefficient at most one exceptional digit (the same end of every list) and at most $`k`$ ordinary digits contribute. The absolute value is at most $`b/M^k+kM`$. A common translation to nonnegative coefficients proves (2).

More generally suppose integer polynomials $`U,V`$ of degree at most $`j`$ have coefficient one-norms at most $`D`$, with $`V(x)\ne0`$ and $`U(x)/V(x)=a/q`$. The same argument yields

~~~math
      K_{n+kj}\le 2\left\lceil D^k\left(b/M^k+kM\right)\right\rceil. \tag{5}
~~~

Indeed, expand in $`U^i V^{k-i}`$ at the respective sites. In each such term the convolution of the old digit list with that polynomial has coefficient norm at most the old maximum digit times $`D^k`$. Summing over $`i`$ gives the stated bound, and the old output is multiplied by the nonzero scalar $`(V(x)/q)^k`$. This includes rational values of $`x^j+x^{-j}`$ by taking $`U=1+T^{2j}`$ and $`V=T^j`$ and allowing degree $`2j`$.

## A positive binary rate from one rational power

With $`n=\lceil\log_2p\rceil`$, suppose some $`j\le J`$ and coprime $`a,q`$ satisfy the hypotheses of (2) and $`M\le b^{1-\delta}`$, where $`J`$ and $`0<\delta<1`$ are fixed. At every sufficiently large prime in this class the ordinary binary support satisfies

~~~math
  \frac{\ln |S_n|}{n}\ge
    \left(1-\frac1n\right)\ln2
    \min\left\{\frac1J,\frac{\ln2}{\ln(1+2^{1/\delta})}\right\}.       \tag{6}
~~~

First assume $`M\ge2^j`$. We claim $`K_n\le2M`$. Use just one original digit $`0\le h<p`$ and $`k=\lfloor(n-1)/j\rfloor`$ in the homogeneous expansion from (2). Assume $`|a|=M`$ after exchanging numerator and denominator and reversing the sites if necessary. At stage $`i<k`$ choose the representative of its residue class with $`|h_i|<M`$ such that $`h_iq^{k-i}`$ has the same weak sign as $`H_i`$. For $`H_i=0`$ take $`h_i=0`$. Then

~~~math
        |H_{i+1}|\le\max\{|H_i|/M,\ |q|^{k-i}\},\qquad
        |H_k|\le\max\{h/M^k,\ |q|\}.
~~~

Indeed, iteration divides the error $`|q|^{k-i}`$ by $`M^{k-i-1}`$, leaving at most $`|q|`$. Since $`n-jk\le j`$, we have $`p/M^k\le2^{n-jk}\le2^j\le M`$. Every digit including the final carry therefore has absolute value at most $`M`$. The $`k+1`$ sites are distinct and the last index is at most $`n-1`$. After common rescaling and translation, every residue has a representative with digits through $`2M`$. Thus $`b\le2M\le2b^{1-\delta}`$ implies $`b\le2^{1/\delta}`$. Applying the digit-alphabet comparison to $`p=|bS_n|`$ gives $`\ln |S_n|\ge\ln p\cdot\ln2/\ln(1+2^{1/\delta})`$, as required.

For $`M<2^j`$, take the $`m=\lceil n/j\rceil`$ binary sites of indices $`0,j,\ldots,(m-1)j`$. Any nonzero difference polynomial $`F`$ between two words on these sites, with the powers indexed consecutively from zero, has $`F(a/q)\ne0`$. After deleting a power of the variable the leading and constant coefficients are both $`\pm1`$, so the rational root theorem excludes every reduced rational of height at least two. The integer $`q^{m-1} F(a/q)`$ has absolute value at most $`mM^{m-1}`$. This is less than $`p`$ for every sufficiently large prime uniformly in $`j\le J`$ because the finite set of possible pairs $`j,M`$ satisfies $`\ln M/j<\ln2`$, and $`p>2^{n-1}`$. Thus all $`2^m`$ readings are distinct, giving $`\ln |S_n|/n\ge\ln2/J`$. This proves (6) in both ranges.

## Accuracy of the rectangular test at a fixed source

Use $`n=\lceil\log_2 p\rceil`$ and let $`P`$ be any fixed monic irreducible nontorsion unit polynomial of degree $`d`$, with $`0<H=\ln M(P)<(\ln2)/2`$. Write $`\nu`$ for its number of conjugates of modulus one. At each sufficiently large prime admitting a root $`x`$ of $`P`$, form the entirely finite test

~~~math
      t_*=\min\{t\ge1: |tS_n|\,|nS_n|>p\},\qquad U_*=8n^2t_* .
~~~

At every such root,

~~~math
              K_{2n-1}\le U_* \ll_P n^{1-\nu/d} K_{2n-1}.              \tag{7}
~~~

Indeed put $`V_n=n^\nu e^{nH}`$. The fixed-source counting theorem gives $`|tS_n|\asymp_P\min(p,t^d V_n)`$ whenever $`t\ge\|P\|_1+4`$. In particular $`|nS_n|\asymp_P n^d V_n`$. Thus $`t_*\asymp_P p^{1/d}/(nV_n^{2/d})`$. To see that the threshold lies in the stated range, the latter comparison scale grows exponentially because $`2H<\ln2`$. Its fixed multiples have $`t^dV_n\asymp_P p/(n^dV_n)=o(p)`$. Multiples with sufficiently small and sufficiently large fixed constants bracket the first success, using monotonicity. [Fixed-source counts below the cap](../2026-12-15/the-fraction-of-a-prime-cycle-filled-below-the-covering-digit-cap.md#counts-from-a-fixed-polynomial-up-to-the-covering-cap)

For the lower bound on the actual cap $`c=K_{2n-1}`$, the number of distinct words in the number field, with width $`2n-1`$ and digits through $`c`$, is at most $`C_P(c+1)^d n^\nu e^{2nH}`$ by packing a fundamental domain of the embedding lattice in the product of the conjugate boxes. This bounds the modular count from above, hence $`c\gg_P(p/(n^\nu e^{2nH}))^{1/d}`$. The upper bound on $`c`$ in (7) is (1) with $`T=nS_n`$ and $`D=n^2`$. Substitution gives (7). The polynomial factor affects the logarithm by $`O_P(\ln n)`$, while $`\ln c`$ grows linearly in $`n`$. Uniformity as $`P`$ varies is a separate open estimate.
