# One third for reciprocal relations with arbitrary coefficients

## A bound uniform over all choices of weights

Let $p$ be an $n$-bit prime and $x$ have order at least $n$ modulo $p$. Put

~~~math
 A=\sum_{j=0}^{n-1}\{0,x^j\},\qquad B=A\setminus\{0\},\qquad
 S=\ln|A|,\quad N=|B|.
~~~

Use the [lift hypotheses](high-moments-of-reciprocals-of-ordinary-sums.md#the-count-and-its-main-term) valid at retained near-minima of vanishing rate. Thus $x$ lifts to a nontorsion algebraic unit $\alpha$ of degree $d\to\infty$ and log Mahler measure $H$ with

~~~math
       T=nH+d\ln n\sim S=o(\ln p),\qquad d\ln n=o(S).
~~~

Fix $k\ge3$ and **any** nonzero coefficients $`a_1,\ldots,a_k`$ in the prime field. Count ordered tuples in $B^k$ for which

~~~math
      \sum_{i=1}^k a_i/y_i=0,\qquad
                   a_i/y_i+a_j/y_j\ne0\quad(i\ne j).                \tag{1}
~~~

Repetitions are allowed. Uniformly in the coefficients the count is at most

~~~math
                         \boxed{N^{k/3+o(k)}} .                     \tag{2}
~~~

The same holds for varying $k$ with $\ln k=o(\ln T)$ and $`k(k-1)T+d\ln(k!)<\ln p`$. In the number field the same bound holds for (1) with fixed nonzero algebraic integer coefficients $`b_i`$ satisfying the size bound (3) below, with no restriction comparing $k$ to $\ln p$.

For comparison, [omitting a matching](high-moments-of-reciprocals-of-ordinary-sums.md#omitting-a-matching-when-no-two-terms-cancel) gives exponent $(k-1)/2$. The [one-third argument for signs](the-third-power-saving-for-unpaired-reciprocal-relations.md#averaging-the-order) needs a bound on the norm of the sum of two denominators. With arbitrary weights that bound can be too large. We group the troublesome pairs and specify the two entries together. The loss from making them consecutive elsewhere in the order is paid for by the saving within the pair.

At the retained inputs the exponent in (2) is sharp as a uniform estimate for every fixed multiple of three by the [construction with unit signs](constructing-reciprocal-relations-in-the-binary-set.md#the-exponents-for-three-and-four-entries).

## The cost for a single index or a pair

Let $K=\mathbb Q(\alpha)$ and write $\mathrm N$ for absolute norm. Use the same letters for the lifts of the $`y_i`$ to algebraic integers, so that $`|\sigma y_i|\le W_\sigma=n\max(1,|\sigma\alpha|)^n`$ and $`\sum_\sigma\ln W_\sigma=T`$. By the [common equation argument](high-moments-of-reciprocals-of-ordinary-sums.md#a-common-equation-in-the-number-field) it suffices to treat (1) in $K$ with one of $\exp(O(k\ln(2k)))$ coefficient vectors $b$ of algebraic integers. The pair exclusions still hold and for an absolute constant $C$,

~~~math
              \sum_\sigma\ln\max(1,\max_i|\sigma b_i|)
                           \le C k^2 T .                             \tag{3}
~~~

Indeed the common determinants have at most $k$ rows of products of $k-1$ readings. The grid combination avoiding the pair hyperplanes costs at most a further $O(d\ln(2k))$ in this log bound. An arbitrary fixed $C$ in (3) works for the field version.

We use the [ideal, divisor and generator estimates](high-moments-of-reciprocals-of-ordinary-sums.md#bookkeeping-for-ideals-and-generators) with

~~~math
           E=d\ln(2+T/d)+T\ln(2k)/\ln T=o(T).
~~~

Call a prime ideal exceptional if it divides some $`b_i`$. Record all exceptional parts of the ideals $`(y_i)`$ in advance. The log cost is $O(kE)$ since the product of the coefficient ideals has log norm $O(k^3 T)$ and each exceptional part is supported on those primes with log norm budget $T$. Record also the unit-width bins of $`\ln|\sigma y_i|`$ at cost $O(kE)$ using the deficits from $`\ln W_\sigma`$.

At a nonexceptional prime $\mathfrak p$ write $`v_i=v_{\mathfrak p}(y_i)`$. Form the levels

~~~math
            \{i:v_i\ge t\},\qquad 1\le t\le\max_i v_i ,
            \qquad\text{of weight }\frac{\ln\mathrm N\mathfrak p}{T}.
~~~

Each has at least two members since the maximum valuation is attained twice. Each index has total incident weight at most one. For a pair $i,j$ write $`m_{ij}`$ for the weight of levels consisting of that pair alone and $`s_{ij}`$ for the weight containing both, including $`m_{ij}`$. Group $i,j$ into a single block if

~~~math
                             m_{ij}+s_{ij}>1.                        \tag{4}
~~~

These pairs are disjoint. At $i$ the sum of the left sides for any two proposed partners is at most twice the incident weight, by checking each level. Other indices are singleton blocks.

Replace each level by the set of blocks it meets. Discard levels internal to one block. In this new list the incident weight at a paired block is at most

~~~math
                    2-s_{ij}-m_{ij}<1,                              \tag{5}
~~~

by inclusion-exclusion. For a block $D$ let $`F_D,L_D`$ be the weights of levels on which it is first and last in the chosen order of blocks. We claim that, apart from a total log cost $o(kT)$, the cost divided by $T$ is at most

~~~math
           \mathcal C=\sum_{\text{single }D}(F_D-L_D)_+
                                  +\sum_{\text{paired }D}F_D .       \tag{6}
~~~

**Singleton.** Record the original level memberships when their prime and level number are first encountered. Use the [last-index congruence](the-third-power-saving-for-unpaired-reciprocal-relations.md#one-index-at-a-time) at nonexceptional primes. The proof subtracts the equations for two completions. The coefficient at this index is a local unit, so the extra divisibility for the last index is unchanged. The recorded exceptional parts contribute their entire weight to the known divisibility. Thus if $`D=\{i\}`$ the modulus for differences has log norm at least $`\ln\mathrm N y_i-TF_D+TL_D`$. Packing inside the embedding bins costs at most $`T(F_D-L_D)_++O(d)`$ in logs.

**Paired block.** For $`D=\{i,j\}`$ first specify the product of the prime ideals of the new external levels beginning here, each level counted once. Its log norm is $`TF_D\le T`$. Recording $`\lceil TF_D\rceil`$ and then the ideal costs at most $`TF_D+O(E+\ln(2T))`$ in logs. Give the original index lists on these levels. Together with the previous records this gives both endpoint ideals except for one and the same factor $U$, the product of the levels consisting of exactly $i,j$. At a given prime those levels are at the top, so there is no ambiguity about the numbering of the external levels.

The fractional ideal of $`z=y_i/y_j`$ is known. Its embedding bins give $\exp(O(d))$ choices for $z$, by unit packing. For any prime with exponent $w>0$ in $U$, the two endpoint valuations are equal and exceed all others by at least $w$. Hence

~~~math
        b_i+b_jz=-\sum_{l\ne i,j} b_l y_i/y_l,\qquad
                       v_{\mathfrak p}(b_i+b_jz)\ge w .
~~~

Fix any two admissible nonzero readings $`y_i^0,y_j^0`$ with ratio $z$. Then $U$ divides the principal ideal of $`b_i y_j^0+b_j y_i^0`$. This element is nonzero by (1), with log absolute norm $O(k^2T)$ by (3). Since $\ln\mathrm N U\le T$, the divisor estimate gives only $\exp(O(E))$ choices. This recovers both ideals and then both generators at the stated cost.

For clarity about the records, at the small primes of norm at most $T^{1/4}$ one may specify all endpoint valuations in advance at log cost $O(kE)$ and use only the previously visited levels for the counting bounds. At larger primes the original index lists, in order of discovery with separators, use $O(kT/\ln T)$ symbols from an alphabet of size $O(k)$. In a paired block the new external product tells which primes and how many new levels to read before recovering $U$. If a prime has appeared earlier, the new level numbers start just above the previous maximum. Internal levels are known from $U$ and do not involve any later index. The choice and ordering of the blocks costs $O(k\ln(2k))$ in logs. The bins and earlier data determine the single-index cost to $O(d)$, and the paired costs are rounded in advance. Thus the branching bound along a most numerous continuation gives (6), even when the order depends on the tuple.

## Paying for the effect of grouping on other indices

Use a uniformly random order of blocks. Let $W$ be the total remaining level weight. By (6),

~~~math
                 \mathcal C=W-\sum_{\text{single }i}\min(F_i,L_i).
~~~

For a singleton $i$ use the new levels. Write $`a_i`$ for the total incident weight here only, $`w_i`$ for its part on levels of size two, $`m_{iD}'`$ for the weight on $`\{i,D\}`$ alone and $`s_{iD}'`$ for all levels containing both. Define the excess

~~~math
                e_i=\max_{D\ne i}(m_{iD}'+s_{iD}'-1)_+,
~~~

taking zero for an empty maximum. A positive excess must come from a paired block $D$, since for singleton partners these weights have not changed and (4) was not triggered. Also $`e_i\le m_{iD}'`$ at such a maximizing block. Consequently

~~~math
                   \sum_{\text{single }i}e_i\le
                              \#\{\text{paired blocks}\}             \tag{7}
~~~

by (5).

We give the averaging step to display the cost of this excess. For a singleton,

~~~math
 \mathbb E\min(F_i,L_i)
    \ge\frac{w_i-(1-a_i)-e_i}{6}
       -\sum_{\substack{J\ni i\\ |J|\ge4}}
           \left(\frac16-\frac{2}{|J|(|J|+1)}\right)w(J),           \tag{8}
~~~

where $J$ runs over levels with multiplicity. Indeed if every two-block weight is at most $`w_i/2`$, just use these levels. The expected minimum is concave in their weights and at an extreme allocation two partners each get $`w_i/2`$. The middle position among three occurs with probability $1/3$. This proves (8), including the zero case.

Otherwise write $`m=m_{iD}'>w_i/2`$, $`r=w_i-m`$. Since $`m+s_{iD}'\le1+e_i`$, the weight on larger levels through $i$ avoiding $D$ is at least $`m-r-(1-a_i)-e_i`$. Use the other two-block weights and up to $m-r$ weight from these larger levels, taking as much as possible. Count a selected level when all its other blocks are on the side of $i$ opposite $D$. This is a lower bound on the minimum since the total selected weight is at most $m$. The probability for a level of size $l$ is $2/(l(l+1))$. At sizes two and three this gives $1/3$ and $1/6$ respectively, proving (8).

To sum (8), charge each level $1/3$ times its weight for each singleton incident and $1/2$ times its weight for each paired block incident. This covers its contribution to $W$ after the $`w_i/6`$ subtractions and the corrections for large levels. At size two the charge is exact. At size three it is at least the weight. At size $l\ge4$ even charging $1/3$ for every block works, since

~~~math
                    1+l\left(\frac16-\frac{2}{l(l+1)}\right)
                                      \le l/3 .
~~~

Each singleton thus costs at most $`a_i/3+(1-a_i)/6\le1/3`$ plus its excess charge $`e_i/6`$. By (5) and (7) each paired block pays at most $1/2+1/6=2/3$ on average over these charges. Hence $\mathbb E\mathcal C\le k/3$. Some order realizes this, proving (2).

## A finite condition with any prescribed weights

At each dyadic bit length choose any minimizing input. Uniform exponential growth is equivalent to the following condition. For some fixed $k\ge3$ and $\epsilon>0$, at every sufficiently late length one can choose $k$ nonzero residues so that at least $N^{k/3+\epsilon}$ ordered tuples satisfy (1). No bound on the sizes of the chosen coefficients is necessary.

Indeed failure gives [arbitrarily late retained minima of vanishing rate](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#the-bounds), contradicting (2). Under growth use $k=2h$ with $h$ large enough that $N^h/p\to\infty$. Take $h$ plus and $h$ minus signs. In a subset of $B$ of size $M\ge N/2$ containing no opposite pair, the number of equal reciprocal sums is at least $M^{2h}/p$. The [repeated-entry estimate](equal-integer-sums-in-every-reciprocal-interval.md#balanced-tuples) also works with normalized Fourier averaging over the prime field, giving a fraction at most $2h^2(p/M^h)^{1/(h-1)}=o(1)$ with repetitions. The remaining tuples satisfy (1) and give the desired margin. Establishing the lower bound at one fixed order remains open.
