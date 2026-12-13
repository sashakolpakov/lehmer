# The largest dissociated mask through period thirty-eight at Lehmer's number

Let $`\tau=1.176280818\ldots`$ be the real Salem root of
```math
 P(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1 .
```
An exponent mask is *dissociated* when all its finite binary subset sums at $`\tau`$ are distinct. Among **all masks of period at most 38** the greatest possible density is exactly $`2/9`$. In particular no arrangement of three residues modulo 13, five modulo 22, six modulo 26, seven modulo 30 or 31, or eight modulo 35 is dissociated. At all sufficiently large primes admitting a root of $`P\bmod p`$, the same maximum nominal density holds for these periods at the original width $`\lfloor\log_2p\rfloor`$, at every reducing root. A periodic mask of larger period could still improve on $`2/9`$.

There is a restriction applying at *every* period. The greatest possible asymptotic density certified by requiring each selected power to exceed the sum of all preceding selected powers is $`2/9`$, even for nonperiodic masks. Moreover, if no gap between occupied sites exceeds six, any periodic mask denser than $`2/9`$ admits an **infinite signed cancellation** in the real embedding with leading coefficient one. At no finite depth can the real-tail interval exclude all continuations of that leading bit. Genuine signed polynomial identities, as in the finite-period result, are stronger than such infinite cancellations.

## The finite-period result

The mask $`\{0,4\}`$ modulo nine attains $`2/9`$. The sorted digits in one period are $`0,1,\tau^4,1+\tau^4`$. Their minimum gap $`\tau^4-1`$ exceeds the entire lower-period tail $`(1+\tau^4)/(\tau^9-1)`$. This follows by rational arithmetic from $`1.17628<\tau<1.17629`$. Thus the leading differing period decides every finite comparison. [Nine-site mask](five-directions-give-independent-binary-mixing-at-lehmers-salem-number.md#a-periodic-choice-of-positions)

For a $`k`$-site mask of period $`q`$, its first $`l`$ full periods could have $`2^{kl}`$ distinct sums only if $`2^k\le\tau^q`$. Indeed all native binary sums of width $`n`$ lie in a box of side lengths $`O_\tau(\tau^n), O_\tau(1)`$ and eight lengths $`O(n)`$ in the real embedding space of the power order. Adding a bounded fundamental cell to this box bounds its number of order points by $`O_\tau(\tau^n(1+n)^8)`$. Take $`n=ql`$ and $`l`$-th roots. For $`q\le38`$ set $`k=\lfloor2q/9\rfloor+1`$. The only pairs with $`2^k\le\tau^q`$ are in the table. They can be selected using only $`2^k 100000^q\le117629^q`$. Any larger mask contains a $`k`$-site mask.

For each candidate, one signed polynomial divisible by $`P`$ was found for every $`k`$-subset up to cyclic translation and reflection of its residues. Translation gives a common rescaling of all values, and reflection preserves vanishing by reciprocity of $`P`$. The last column is the largest degree of the witnesses in the specified search after translating the lowest exponent to zero. It is an upper bound on the necessary span.

| Period $`q`$ | Occupied sites $`k`$ | Dihedral classes | Largest witness degree |
| ---: | ---: | ---: | ---: |
| 13 | 3 | 14 | 81 |
| 22 | 5 | 621 | 160 |
| 26 | 6 | 4,576 | 160 |
| 30 | 7 | 34,112 | 152 |
| 31 | 7 | 42,640 | 139 |
| 35 | 8 | 337,416 | 178 |

For example, one relation excludes every mask containing two neighboring residues modulo 13:
```math
                   1-T-T^{13}-T^{26}-T^{27}-T^{40}-T^{52}+T^{53}.
```
Its remainder modulo $`P`$ is zero. The verification below covers widely separated sites as well. [Standalone C++17 verification](verify_periodic_lehmer_dissociation_obstructions.cpp)

### How the integer certificate works

Use the power basis to represent $`O=\mathbb Z[T]/(P)`$ by integer vectors of length ten, writing $`t=T\bmod P`$. For each candidate period enumerate the fixed-size subsets containing zero, retaining the least bitmask in each dihedral orbit. Every least bitmask contains zero, because otherwise shifting all sites down by one gives a smaller bitmask. For a selected phase, start a word with digit one. In descending site order normalize at the current lowest exponent. Passing a gap $`g`$ and assigning $`e\in\{-1,0,1\}`$ gives the new state $`t^g v+e`$. A second search grows a word in ascending order with exactly the same update; its polynomial is read in the reversed direction. At bounded depth each state reached comes from an actual finite signed word with nonzero outermost digit. Equal states at the same phase can be represented by their first word.

Let $`v`$ be a descending state at site $`i`$, and $`u`$ an ascending state at the preceding site $`i-g`$. In the original order their physical values are $`t^i v`$ and $`t^{i-g}\iota(u)`$, with $`\iota(t)=t^{-1}`$. If $`u=\pm\iota(t^g v)`$, the two words give a signed return by choosing the relative sign. Their supports are disjoint, so the resulting polynomial is nonzero. The same meeting test works when growing the ascending side. Within either side a nontrivial word reaching zero already supplies a witness. Search cutoffs using approximate real coordinates only discard candidates. The program requires an exact integer meeting or zero for *every* representative; empty queues and visit cutoffs without a witness fail the verification. Equality is tested on all ten integer coefficients. The reciprocal automorphism is evaluated by Horner multiplication by $`t^{-1}`$, determined exactly by $`P(0)=1`$. The width reported for a meeting is the sum of the two half-word spans and the joining gap. The source checks its coefficient ranges before storing states.

Compiling the linked source with a C++17 compiler and running it without arguments gives the six table rows; a single period can be passed to verify just that row. Separately reconstructing the signed words and reducing their coefficient vectors modulo $`P`$ verifies the divisions without the real search filter.

At a reducing prime every native signed witness remains a relation. A translation by fewer than $`q`$ sites places its initial site in any prescribed period alignment, so it is present once $`n`$ exceeds its degree plus $`q`$. For periods eliminated by $`2^k>\tau^q`$, the finite native witness also transfers. There are finitely many masks at issue. Conversely every nonzero native signed difference of width $`n`$ has absolute norm at most $`C_\tau\tau^n n^8`$. For $`n=\lfloor\log_2p\rfloor`$ this is eventually smaller than $`p`$, so two distinct native sums in the nine-site mask stay distinct at every reducing root. Truncating the winning layout to $`n`$ sites retains $`2n/9+O(1)`$ independent bits.

## A sharp bound for one-sided real separation

Call a finite increasing list of powers superincreasing if each member strictly exceeds the sum of its predecessors. The greedy selection of the earliest feasible next power gives the exact maximum cardinality on every interval $`[0,n)`$. Its $`j`$-th index is no later than that of any competing list, inductively: its earlier indices are componentwise no later, so their sum is no larger, and the competitor's next index is a feasible candidate. The first index is zero.

At $`\tau`$ the greedy indices are precisely
```math
            \{0\}\ \cup\ \{1+9j,\ 5+9j:j\ge0\}.
```
After taking 0 and 1 the cumulative sum normalized by the last power is $`1+1/\tau\in[1.84,1.90]`$. For every $`u`$ in this interval one has $`\tau^3<u<\tau^4`$, followed by $`\tau^4<1+u/\tau^4<\tau^5`$, so the next two gaps are four and five. The new normalized sum is $`1+\tau^{-5}+u/\tau^9`$, again in $`[1.84,1.90]`$. All comparisons follow from the rational endpoints for $`\tau`$ above; in particular the last interval lies inside $`[1.870,1.886]`$. Thus for $`n\ge1`$ the finite maximum is $`1+\lfloor(n+7)/9\rfloor+\lfloor(n+3)/9\rfloor`$.

Finally let a bi-infinite periodic mask have density greater than $`2/9`$ with every successive gap at most six. Some selected site, normalized to weight one, has total selected lower tail at least one. Otherwise all finite segments would be superincreasing, contrary to the finite maximum. Enumerate its lower weights $`w_1>w_2>\cdots`$. After any $`w_j`$ the remaining tail is at least $`w_j/(\tau^6-1)>w_j/2`$ because $`\tau^6<3`$. Consequently all signed sums of the infinite tail fill the interval between its negative and positive totals. Indeed each step with digits $`-1,0,1`$ translates the remaining tail interval three ways, with consecutive translates overlapping, and the possible residual tends to zero. This supplies an infinite signed representation of one on strictly lower sites. Its prefixes always survive comparison with the full remaining real-tail interval. This obstruction applies to balanced schedules at arbitrarily large periods. Excluding finite signed returns for all larger periods remains a different question.
