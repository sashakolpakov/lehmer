# Three ordinary subset sums at one prescribed stride

For a prime $`p`$ put $`n=\lceil\log_2p\rceil`$ and let $`A`$ be the set of all subset sums of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$, with $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Write $`Y=|A|`$. On a set of primes of relative natural density one, at every sufficiently large prime of the set and every eligible multiplier, the single test

~~~math
                 a,b,c\in A,\qquad b\ne a,\qquad
                 c-b=x^{n^2}(b-a)
                 \quad\Longrightarrow\quad Y\ge p^{1/3-o(1)}             \tag{1}
~~~

holds with a uniform error tending to zero. The three values may be arbitrary sums of the original powers. Both the affine translation and scaling of the three-point progression are unrestricted.

More precisely let $`N_h(A)`$ count ordered triples satisfying the same conditions with $`n^2`$ replaced by $`h`$. For $`Y\le B_Q=\sqrt Q\exp(-C\ln Q/\ln\ln Q)`$ on the dyad $`Q=2^{n-1}<p<2Q`$, with a sufficiently large absolute $`C`$, there is a uniform incidence estimate at the prescribed stride,

~~~math
                           N_{n^2}(A)\le Y^3p^{-1+o(1)}.                  \tag{2}
~~~

It holds also for the sum of $`N_h(A)`$ over every integer stride from $`\lceil n(\ln n)^4\rceil`$ to $`n^B`$ for any fixed $`B>1`$, on a density-one prime set that can depend on $`B`$. For fixed $`0<\mu<1/2`$, summing up to $`p^\mu`$ replaces $`p^{-1+o(1)}`$ by $`p^{-1+2\mu+o(1)}`$. Summing only over powers of two up to $`p^\mu`$ gives $`p^{-1+\mu+o(1)}`$ for $`0<\mu<1`$. In both of the latter sums the same lower cutoff applies. Thus one triple anywhere in the indicated range gives respectively $`Y\ge p^{(1-2\mu)/3-o(1)}`$ or $`Y\ge p^{(1-\mu)/3-o(1)}`$.

## Why a triple at a large stride cannot lift

Outside $`o(Q/\ln Q)`$ primes per dyad, each eligible multiplier with $`Y\le B_Q`$ has a nontorsion algebraic unit source $`\alpha`$ of degree $`d\le n`$ and bounded log Mahler measure $`H`$. Its minimal polynomial is in a catalogue of size $`\exp(O(\ln Q/\ln\ln Q))`$. Indeed $`Y`$ bounds the inverse collision probability of the shorter word and $`B_Q`$ is below the square-root catalogue threshold. For each catalogue source stop when the native binary support first exceeds $`B_Q`$ or the width reaches $`n`$. Its stopped size is at most $`2B_Q`$. Delete prime divisors of the nonzero norms of pairwise endpoint differences in this set, each with log norm $`O(n\ln n)`$. With the constant $`C`$ sufficiently large, the total log cost is $`o(Q)`$ across the catalogue. At a retained mark with $`Y\le B_Q`$ the stopped size cannot exceed $`B_Q`$, so reduction bijects the entire native endpoint set $`A_\alpha`$ onto $`A`$. [Square-root catalogue, order exclusion and endpoint sieve](../2026-12-15/one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve)

Take $`a',b',c'\in A_\alpha`$ with $`b'\ne a'`$. If

~~~math
                      c'-b'=\alpha^h(b'-a'),
~~~

the projective height of the two differences gives $`(h-n+1)H/d\le\ln n`$. Indeed, each difference is represented by a signed polynomial of degree less than $`n`$ and coefficient one-norm at most $`n`$. Its value is integral at every finite place. At a conjugate $`z`$ the two magnitudes are at most $`n\max(1,|z|)^{n-1}`$. This proves the bound on the height of their quotient.

Uniformly in $`d\le n`$, Voutier's inequality and bounded-degree finiteness give $`H\gg(\ln\ln n/\ln n)^3`$ for large $`n`$. The function $`(\ln\ln t)/\ln t`$ eventually decreases, and bounded degrees have a positive lower bound for nontorsion units. Thus an equality would require

~~~math
              h\le n+O\left(n\frac{(\ln n)^4}{(\ln\ln n)^3}\right)
                        < n(\ln n)^4
~~~

for all sufficiently large $`n`$. In particular at the tested strides the nonzero algebraic integer $`(c'-b')-\alpha^h(b'-a')`$ has log absolute norm at most $`d\ln(2n)+(h+n)H\ll n\ln n+h`$. [Voutier's degree-height inequality](https://arxiv.org/abs/1211.3110)

## Counting by distinct endpoint values

For each possible source count triples of its distinct endpoints. Discard any source with native cardinality above the cutoff. For a fixed remaining source and stride, a marked triple in the prime field forces its rational prime to divide the nonzero norm just bounded. Sum the prime weights $`\ln p`$ over the dyad and count a triple only once per prime even if several reduction maps witness it. Dividing the weight by $`|A_\alpha|^3`$ costs at most $`O(n\ln n+h)`$ per source and stride, since there are at most $`|A_\alpha|^3`$ eligible native triples. This normalization is what permits all three binary representations to be dense.

More explicitly, for any finite list $`\mathcal H`$ of tested strides on the dyad, the sum over primes, weighted by $`\ln p`$, of

~~~math
         \max_{\substack{x\ {\rm eligible}\\Y\le B_Q}}
                         \frac{\sum_{h\in\mathcal H} N_h(A)}{Y^3}
~~~

is at most $`Q^{o(1)}\sum_{h\in\mathcal H}(n\ln n+h)`$, with the maximum over an empty set taken as zero and the catalogue's exceptional primes omitted. To see the maximum bound, take for each source and prime the union of its native triple incidences across all its reduction maps. For any one admissible mark, bijectivity on endpoints identifies its modular triples with a subset of this union. Summing these upper bounds over the common catalogue covers all marks.

There are $`\asymp Q/\ln Q`$ primes on the dyad. Markov's inequality with a factor tending to infinity subpolynomially gives, outside $`o(Q/\ln Q)`$ primes, the same normalized incidence count bounded by $`Q^{-1+o(1)}\sum_{h\in\mathcal H}(n\ln n+h)`$. Summation over dyads gives relative natural density one. The sum of costs is polylogarithmic for the prescribed stride or polynomial-in-$`n`$ range, at most $`Q^{2\mu+o(1)}`$ for the full range up to $`(2Q)^\mu`$, and at most $`Q^{\mu+o(1)}`$ for its dyadic strides. This proves (2) and its extensions. A nonzero count is at least one, giving (1) and the other growth implications. Marks at or above the cutoff already satisfy those implications.

The argument also bounds the number of *pinned* triples. For example impose $`a=0`$. Then only $`|A_\alpha|^2`$ native pairs enter the normalization. At $`h=n^2`$ the existence of $`b\ne0`$ with both $`b,(1+x^{n^2})b\in A`$ forces $`Y\ge p^{1/2-o(1)}`$ on a density-one set. Indeed either $`Y>B_Q`$ already, or the nonzero pinned count is at most $`Y^2p^{-1+o(1)}`$. At this single stride the subpower losses in both (1) and the pinned bound can be taken as $`\exp(O(\ln p/\ln\ln p))`$. The catalogue has this size, the remaining norm cost is polynomial in $`n`$, and Markov may use the additional factor $`\ln Q`$.

## Varying the bits on which the three words agree

Fix the stride $`n^2`$. For any three binary words witnessing an incidence, let $`I`$ be the sites where their three bits are not all equal. For a set of sites $`D`$ write $`A_D`$ for the subset sums using only those sites. Then on the same density-one set,

~~~math
                           Y^2\,|A_I|\ge p^{1-o(1)} .                     \tag{3}
~~~

Indeed, on the complement of $`I`$ assign any one common binary word to all three representations. The differences and their nonzero step stay unchanged. Distinct elements of $`A_{I^c}`$ give distinct triples, and $`Y\le |A_I||A_{I^c}|`$ since every subset splits across these two sets. Thus $`N_{n^2}(A)\ge Y/|A_I|`$ and (2) proves (3) below the cutoff. Above the cutoff $`Y^2\ge p^{1-o(1)}`$ already.

In particular a single triple with $`o(n)`$ differing sites forces $`Y\ge p^{1/2-o(1)}`$ even if each endpoint requires a dense word. More generally $`|I|\le\delta n`$ gives $`Y\ge p^{(1-\delta)/2-o(1)}`$. For each distinct realized step $`b-a`$ one can choose its own representation. The families obtained by varying common bits at different steps are disjoint. Below the cutoff this gives the simultaneous bound $`\sum_{b-a} |A_{I(b-a)}|^{-1}\le Y^2p^{-1+o(1)}`$, summing once per nonzero step that occurs in a triple.

The unrestricted question now only requires a positive lower bound on $`Y`$ at the eligible multipliers for which this prescribed ratio never occurs between two adjacent nonzero differences. The incidence estimate proves the bound on the complementary set. [All-prime criterion using four points on short windows](the-common-spacing-of-collisions-between-short-signed-sums.md#four-points-among-ordinary-pair-sums)
