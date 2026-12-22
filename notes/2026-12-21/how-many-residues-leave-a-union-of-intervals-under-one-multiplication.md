# How many residues leave a union of intervals under one multiplication?

## The finite problem

Fix an $n$-bit prime $p$ and an $x$ of order at least $n$ modulo $p$. Use $L=\ln p$. For an integer $256\le k\le n^{1/4}$ put

~~~math
                     q=\lfloor p^{1/k}\rfloor .
~~~

Partition $0,1,\ldots,p-1$ into successive intervals of size $q$, merging any shorter last interval into its predecessor. For every nonempty union $A$ of whole intervals with $`|A|\le p^{1/3}`$, count the elements $z$ of $A$ with $xz\bmod p$ outside $A$. Use the largest ratio

~~~math
             T_k(p,x)=\max_A\frac{|A|}{|xA\setminus A|},
~~~

with infinity for zero denominator. Write $`T_k(n)`$ for the maximum of $`T_k(p,x)/L`$ over the eligible primes and multipliers.

**Equivalent problem.** Use $k=\lfloor n^{1/4}\rfloor$. Prove that for some absolute $c>0$ and arbitrarily large $n$, at every eligible $p,x$ each such union loses at least

~~~math
                            \frac{c\,|A|}{\ln p}                      \tag{1}
~~~

elements under multiplication by $x$.

This is equivalent to uniform exponential growth of ordinary binary sums. Every integer sequence $k=k(n)\to\infty$ in the given range works. The same $c$ need only work at arbitrarily large bit lengths for one such sequence. We prove (1) with $c$ of order $(\ln\ln k/\ln k)^3$. In particular there is an exponential growth criterion involving no signed relations, no sumset cardinalities and only one permutation of the prime field.

## Quantitative result and two interval sizes

For a monic irreducible polynomial $P$ of a nontorsion algebraic unit, put $d=\deg P$, $H=\ln M(P)$ and

~~~math
          B_k(P)=\frac{1/3-d/k}{H},\qquad
          E_{n,k}=\frac{k(\ln n)(\ln k)^3}{n}.
~~~

Only positive values matter in any of the maxima below. Uniformly for all the indicated $n,p,x,k$ with $n$ sufficiently large,

~~~math
 \boxed{\begin{aligned}
  \max(3/2,T_k(p,x)/L)
     &=\max\left(\{3/2\}\cup
                  \{B_k(P):P(x)=0\bmod p,\ d\lt k/3\}\right)+O(E_{n,k}),
  \\ T_k(n)&=\max_{P:\ d\lt k/3} B_k(P)+O(E_{n,k}).
 \end{aligned}}                                                       \tag{2}
~~~

The maxima exist by finiteness at bounded degree and measure. In the second line the same result holds if the order must exceed $p^{1/3}$.

There is an additional pointwise conclusion. Suppose $2k\le n^{1/4}$ and $`T_k(p,x)\ge1.55 L`$. Put $`t_j=T_j(p,x)/L`$. The two sizes identify a degree by **exact rounding**

~~~math
             \boxed{\displaystyle
              d=\mathop{\mathrm{round}}\!\left(
                \frac{2k}{3}\frac{t_{2k}-t_k}{2t_{2k}-t_k}\right),
             \qquad
             \frac1H=3(2t_{2k}-t_k)+O(E_{n,k}).}                     \tag{3}
~~~

This is the degree of the unique nontorsion unit polynomial of degree below $2k/3$ with $H\le1/4$ reducing to zero at $x$. It explains the entire ordinary binary partition at length $n$. In particular this formula needs only the two extremal fractions of residues that leave the chosen intervals. There is no assumption on the powers other than the order bound.

## A large ratio forces a small digit set

Fix a maximizing $A$ and put $`T=T_k(p,x)`$. We need only consider $T\ge(3/2)L$. Let

~~~math
        m=\min\{n^2,\lfloor(1-1/n)T\rfloor\},\qquad
        Q=\lfloor q/n^5\rfloor .
~~~

Take $m=n^2$ for infinite $T$. Then $n\le m\le n^2$ for large $n$, since $(3/2)\ln 2>1$.

The fraction of $A$ lost under any translation by $j$ with $0\le j\le Q$ is at most $j/q\le n^{-5}$, by counting the last sites of each selected interval. For a permutation $g$ the fraction lost is $`|gA\triangle A|/(2|A|)`$, which is subadditive under composition. Thus every composition of $m$ steps $z\mapsto xz+j$ of this type sends at least $`|A|/(2n)`$ elements of $A$ back into $A$, since $m/T+mn^{-5}\le1-1/(2n)$.

The resulting permutations are precisely $z\mapsto x^m z+y$ with

~~~math
                    y\in W=\sum_{i=0}^{m-1}\{0,1,\ldots,Q\}x^i .
~~~

For a fixed $z$ at most $`|A|`$ different $y$ send it into $A$. Summing over $z\in A$ therefore gives

~~~math
                     |W|\le2n|A|\le2n p^{1/3}.                       \tag{4}
~~~

This is the [two-permutation overlap count](../2026-12-14/almost-invariant-sets-for-the-two-binary-affine-maps-at-the-square-width.md#two-elementary-estimates-in-the-finite-field) applied to a large alphabet. The interval condition provides every translation used here.

Put $Q'=\lfloor Q/(4m)\rfloor$. The [smaller-alphabet lifting argument](recovering-the-degree-by-rounding-a-single-doubling-ratio.md#lifting-a-smaller-alphabet-first) applies since $`|W|^2<p`$. For detail, take the rational gcd of all the nonzero polynomials with coefficients in $[-Q',Q']$ and degree below $m$ vanishing at $x$ modulo $p$. A signed relation exists since $2^m>p$, and by trimming its zero ends we see that the monic gcd is integral with unit constant. The first $m$ shifts of the relations contain the gcd in their rational span by the polynomial Bézout identity and reduction of the multipliers modulo one trimmed relation.

All integer points of this span have zero reading at $x$. Otherwise their readings would fill the prime field. Subtracting nearest integer multiples in a basis chosen from the shifts preserves readings and leaves integral coefficients bounded by $m Q'$, since at most $2m$ basis rows occur. Splitting the words of length $2m$ in two and translating the coefficient intervals gives at most $`|W|^2`$ readings, a contradiction.

Thus an irreducible factor $P$ through $x$ gives an algebraic unit with exactly the same partition through digit $Q'$ at length $m$. In particular

~~~math
               d\ln(Q'+1)\le \ln |W|\le L/3+\ln(2n).
~~~

Since $\ln Q'=L/k-O(\ln n)$, we have $d\le (1/3+o(1))k$, excluding cyclotomic polynomials by $`\varphi(r)\ge r/(1+\log_2 r)`$ at orders $r\ge n$. Also $H\le(\ln m)/2$ from the signed relation by Jensen and Parseval.

The [lattice lower bound (3)–(4)](recovering-the-degree-by-rounding-a-single-doubling-ratio.md#counting-the-lattice-points-with-a-relative-error) for the native digit count gives

~~~math
     (m-d)H+d\ln(Q'-2-\lceil 2^d\sqrt m\rceil)\le L/3+\ln(2n).
~~~

Here $2^d\sqrt m=o(Q')$ uniformly since $k\le n^{1/4}$. It follows that

~~~math
          mH\le(1/3-d/k)L+O(k\ln n).                                \tag{5}
~~~

The [degree estimate (3)](the-second-term-in-the-fourth-root-bound.md) gives $1/H\ll(\ln k)^3$ for all these degrees. Since $m\ge n$, (5) forces $`d<k/3`$ and $`m\ll n(\ln k)^3<n^2`$. Thus $T$ is finite, $m=(1-1/n)T+O(1)$, and $`T/L\le B_k(P)+O(E_{n,k})`$. This proves the upper bound in (2).

## Constructing the intervals at the same prime

Conversely let $P(x)=0\bmod p$ with $`B_k(P)\ge3/2`$, so $H\le2/9$. Define

~~~math
       m=\left\lfloor\frac{(1/3-d/k)L-40k\ln n}{H}\right\rfloor ,
                \qquad Q''=q n^8.
~~~

Now $n\le m\ll n(\ln k)^3$ eventually. Use the law $\nu$ of $`\sum_{j=1}^m b_j x^{-j}`$ for independent uniform integers $`b_j\in[0,Q''-1]`$. Let $`\nu_i`$ be its image under multiplication by $x^i$ and set $`\mu=m^{-1}\sum_{i=1}^m\nu_i`$. The total variation distance from $\mu$ to its image under multiplication by $x$ is at most $1/m$ by telescoping.

Make $\mu$ constant on each grid interval by averaging inside it, obtaining $\mu'$. For $1\le i\le m$, the digit $`b_i`$ enters $`\nu_i`$ with coefficient one. Thus for any integer $h$ of absolute value at most $2q$ the total variation displacement of $\mu$ by $h$ is at most $`|h|/Q''`$. Averaging inside an interval of length at least $q$ and summing gives

~~~math
           \|\mu'-\mu\|_{\rm TV}
              \le q^{-1}\sum_{|h|\le 2q}\|\mu(\cdot+h)-\mu\|_{\rm TV}
              \ll n^{-8}.
~~~

The support of $\mu'$ fits inside the allowed size. Indeed an interval meeting the support of $`\nu_i`$ is contained in its enlargement by $[-2q,2q]$. This just enlarges the existing coefficient $`b_i`$ at the constant term. After multiplying by $x^{m-i}$ the support is contained in one translated digit box on $m$ consecutive nonnegative powers, with digits of range at most $Q''+4q$. Its log size is at most

~~~math
                   mH+d\ln(Cm(Q''+4q))
~~~

by packing the embeddings of native values into boxes of side less than $1/2$. Distinct algebraic integers cannot have a difference of absolute norm less than one. This bound uses $C$ absolute and counts complex coordinates twice. Including all $m$ dilates, the log size is at most $mH+dL/k+12d\ln n+\ln m\le L/3$ for all large $n$.

For $s>0$ the sets $`A_s=\{z:\mu'(z)>s\}`$ are unions of entire intervals. The integral of their sizes is one and

~~~math
                \int_0^\infty |x A_s\setminus A_s|\,ds
                =\|x_*\mu'-\mu'\|_{\rm TV}
                \le1/m+O(n^{-8}),
~~~

where $`x_*`$ acts by multiplication on measures. Some nonempty level set therefore gives $T\ge m-O(m^2n^{-8})$. This proves the lower side of the first line of (2).

## Uniformity and rounding

The [explicit degree-ten example](the-least-number-of-residues-with-a-budget-on-each-summand.md#extracting-a-polynomial) has a nontorsion factor of degree at most ten and measure below $6/5$. For $k\ge256$ it gives

~~~math
                     B_k(P)>\frac{1/3-10/256}{\ln(6/5)}>1.6 .
~~~

Thus the truncation at $3/2$ is immaterial in the second line of (2). For any maximizing polynomial there, $`d<k/3`$ and $H\le2/9$. Its field has log discriminant at most $d\ln d+2dH$. The [moving-degree prime ideal count](linear-binary-averages-at-a-degree-record.md#determinants-and-reductions-at-this-width) therefore supplies a reduction with order greater than $p^{1/3}$ in every sufficiently large $n$-bit interval uniformly, as $d\ln(2d)=o(n)$. This proves (2).

If $`t_k\ge1.55`$, the first line of (2) gives a polynomial with $`B_k(P)>3/2`$. Among the polynomials of degree below $2k/3$ and log measure at most $1/4$ through this $x$ there is at most one. Indeed the absolute resultant of any distinct two would be a nonzero multiple of $p$, but the product over pairs of roots bounds its logarithm by $O(k^2)=o(n)$. Since $`B_{2k}(P)\ge B_k(P)`$, the same polynomial therefore attains the right side at $2k$. We get

~~~math
            2t_{2k}-t_k=\frac1{3H}+O(E_{n,k}),\qquad
            t_{2k}-t_k=\frac{d}{2kH}+O(E_{n,k}).
~~~

The error after forming the ratio in (3) is $`O(k E_{n,k})=o(1)`$, which justifies rounding. Since $`d\ln n+nH<\ln p`$, every signed relation of length $n$ lifts by the norm bound, proving the partition assertion.

Finally write $h$ for the infimum of positive log measures of units. For any allowed $k(n)\to\infty$, taking a fixed unit in (2) and then the infimum gives

~~~math
                         \lim_n T_{k(n)}(n)=\frac1{3h},
~~~

with infinity allowed. This proves the equivalence of (1) by the [ordinary growth criterion](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments). The unconditional bound stated there follows at once from $`d<k/3`$ and the degree estimate. The unknown constant in (1) must be uniform as the grid becomes finer.

## The pointwise estimate without a cutoff

Allow $P$ to range over **all** primitive irreducible integer polynomials with positive leading coefficient, nonzero constant and nontorsion roots. Keep the definitions of $`H,d,B_k,E_{n,k}`$. Then

~~~math
  \boxed{\displaystyle
    \frac{T_k(p,x)}{L}=
      \max\big(\{0\}\cup\{B_k(P):P(x)=0\bmod p,\ d\lt k/3\}\big)
          +O(E_{n,k}).}                                               \tag{6}
~~~

If there is a positive candidate, all larger candidates have bounded measure and hence bounded coefficients. In particular, at every multiplier admitting no nontorsion **unit** polynomial through $x$ of degree below $k/3$ with $`H<\ln2`$, every admissible union satisfies

~~~math
                \frac{|xA\setminus A|}{|A|}
                    \ge\frac{3\ln2-O(E_{n,k})}{\ln p}.                \tag{7}
~~~

Indeed the measure dominates the magnitudes of both end coefficients. At each prime the possible exceptions to (7) number at most $\exp(O(k^2))$, by counting polynomials using the coefficient bound $2^{d+1}$ and then their roots. Only one such polynomial can occur at any one multiplier by the resultant estimate for (3). The exceptions still matter for a theorem about **every** multiplier.

### Counting with a leading coefficient

Let $a$ be the leading coefficient of $P$ and $\beta$ a root. For $m\ge d$ let $`N_b`$ count the distinct native values on $m$ positions with digits from zero to $b$. With $`D=2+\|P\|_1`$ we have

~~~math
      (b-D)^d e^{(m-d)H}\le N_b\le (C m (b+1))^d e^{(m-1)H}.           \tag{8}
~~~

Only the lower bound needs $b>D$.

Indeed let $K$ be the lattice of relations at $\beta$. By Gauss's lemma the $m-d$ fitting shifts of $P$ are an integral basis of $K$, which is primitive in $\mathbb Z^m$. Each row after orthogonalization in increasing order of degree is $P$ times a monic real polynomial. By Jensen and Parseval its norm is at least $M(P)$. Thus $\det K\ge e^{(m-d)H}$.

Project orthogonally off $K$ by $\pi$. The projected integer lattice has covolume $1/\det K$ by completing a basis of $K$ to an integer basis. It has a fundamental region in $\pi[-1/2,1/2]^m$ by rounding before projection and choosing one representative in each coset. The translates at the native readings cover $\pi[D/2,b-D/2]^m$. Indeed, subtracting the corresponding fundamental region representative puts each point at a lattice point with a real preimage in $[(D-1)/2,b-(D-1)/2]^m$. Subtract any integral preimage from this real one and round its coefficients in the shift basis. Adding back the integral preimage gives an integral preimage within $`\|P\|_1/2`$ in each coordinate of the real one. The projected unit cube has volume at least one since the sum of absolute maximal minors dominates their Euclidean norm, which is one by Cauchy–Binet. This proves the lower bound.

For the upper bound two distinct readings differ by $F(\beta)$ with $`\deg F<m`$. Its absolute norm is at least $a^{-(m-1)}$ since $`\mathop{\mathrm{Res}}(P,F)`$ is a nonzero integer. Scale all embedding coordinates by $a^{(m-1)/d}$ before packing into boxes of side $1/2$. No box can contain two values, counting complex coordinates as pairs of real ones. At a root $\alpha$ each scaled coordinate is bounded in magnitude by $`a^{(m-1)/d}m(b+1)\max(1,|\alpha|)^{m-1}`$. Multiplying the box counts proves (8).

### Proof of the full estimate

For the upper bound we may assume $T\ge12k$, since $`k/L=O(E_{n,k})`$. Use the same $m,Q,Q'$ as for (4). We have $10k\le m\le n^2$, and the overlap proof of (4) still works. Replace the signed relation by a relation with coefficients of magnitude at most

~~~math
                       b=\lceil\exp(L/(2m))\rceil.
~~~

Indeed $b\le Q'$ and $(b+1)^m>2np^{1/3}$. Take the primitive integral representative of the rational gcd of the relations through digit $Q'$. Trimming still gives a nonzero constant. The same rational span and integer saturation proof places this representative in the modular kernel. Choose a primitive irreducible factor $P$ vanishing at $x$. Every small modular relation is divisible by $P$, and every native relation reduces to one at $x$ by Gauss's lemma. Hence the partitions through $Q'$ agree. As before $d\le(1/3+o(1))k$ and the order excludes torsion.

By the new relation $H\le\ln b+(\ln m)/2\le L/(20k)+O(\ln n)$. Therefore $D\le2+2^d e^H=o(Q')$. Equations (4) and (8) give

~~~math
                  (m-d)H\le (1/3-d/k)L+O(k\ln n).
~~~

We have $1/H\ll(\ln k)^3$ for units and $1/H\le1/\ln2$ otherwise. Consequently $m\ll n(\ln k)^3$, the cap at $n^2$ is inactive and

~~~math
        T/L\le \max(0,B_k(P))+O(E_{n,k}).
~~~

Here $`d/L=O(E_{n,k})`$, even when $d\ge k/3$.

For the lower bound take any candidate with $d\lt k/3$. Choose $m,Q''$ as in the interval construction. If $m\le10k$ the candidate is already $`O(E_{n,k})`$. Otherwise $`d<m\ll n(\ln k)^3`$, and the same averaging applies. By the upper side of (8) the enlarged support has size at most

~~~math
               m(Cm(Q''+4q+1))^d e^{mH}\le p^{1/3}
~~~

for large $n$, since $m\le n^2$ and $40k\ln n$ was reserved. This proves (6).

## A different scale for most multipliers

At every eligible prime, with at most $O(n^3p^{1/3})$ exceptional multipliers, we have

~~~math
       \lceil k/3\rceil-1-O(n^{-6})
           \le T_k(p,x)\le\lfloor k/3\rfloor+1+1/n.                 \tag{9}
~~~

In particular for growing $k$ the typical extremal ratio is asymptotic to $k/3$. This estimate uses only elementary counting.

For the lower bound use the averaging construction with $m=\lceil k/3\rceil-1$ and $Q''=q n^8$. Even counting all possible digit words, the enlarged support has size at most $m(Q''+4q+1)^m\le p^{1/3}$, since $k/3-m\ge1/3$ and $k^2\ln n=o(L)$. The loss from averaging is $O(m^2 n^{-8})$ in the ratio. This works for every nonzero multiplier.

For the upper bound put $m=\lfloor k/3\rfloor+1$ and use $Q$ as in (4). If $T>m+1/n$, then $1-m/T-mn^{-5}\ge 1/(2n^2)$ for large $n$. Thus $`|W|\le 2n^2 p^{1/3}`$. The number of words $N=(Q+1)^m$ exceeds $4n^2p^{1/3}$ since $m-k/3\ge1/3$. Cauchy–Schwarz gives at least $N^2/(4n^2p^{1/3})$ ordered pairs of **distinct** words agreeing at this $x$, after discarding the $N$ diagonal pairs. Each pair can agree at at most $m-1$ multipliers, by the degree of its nonzero difference polynomial modulo $p$. Summing proves (9).
