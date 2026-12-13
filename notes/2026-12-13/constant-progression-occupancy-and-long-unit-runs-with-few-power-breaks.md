# Constant progression occupancy and long unit runs with few breaks in a prime power list

Let $`p`$ run through all sufficiently large primes and put $`n=\lceil\log_2p\rceil`$. For any integer budget $`k=k(n)\le\sqrt n`$ with $`k/\ln n\longrightarrow\infty`$, there are a primitive root $`x\bmod p`$ and an ordered list $`a_0=1,a_1,\ldots,a_{n-1}`$ with the following properties.

- The list consists of $`k`$ packets. Consecutive sites satisfy $`a_{j+1}=xa_j`$ inside every packet.
- The $`2n`$ signed sites are distinct. The graph on $`\mathbb F_p`$ with these signed jumps has distance greater than $`n^3`$ from zero to $`1/2`$. The full list has $`\exp(o(n))`$ binary subset sums. The ordinary unbroken list at this same $`x`$ has at least $`2^{\lfloor n/4\rfloor}`$.
- For every fixed $`r\ge1`$ and $`0<\epsilon<1`$, every translated progression on at most $`r`$ generators with at most $`p^{1-\epsilon}`$ distinct residues contains at most $`\lfloor r/\epsilon\rfloor+1`$ sites, for all sufficiently large primes. The generators and translation may depend on the prime. A separate rational-independence estimate below gives coefficient height $`p^{(1-o(1))/q}`$ simultaneously on all $`q`$ sites or all $`q`$ differences with a common origin, for every fixed $`q`$.
- If $`\mu`$ is the fair binary endpoint distribution of the original tail $`a_1,\ldots,a_{n-1}`$, then $`\|\mu-\tau_1\mu\|_{\rm TV}\to0`$ and its weighted unit-run count tends to infinity. The count is
```math
A(\mu)=\sum_{l\ge1}l\sum_{y\in\mathbb F_p}
                  \min_{0\le j\le l}\mu(y+j).
```

For arbitrarily slowly growing $`k\to\infty`$, all statements except the prescribed $`n^3`$ distance follow by the same construction. In that range the distance lower bound can be taken as $`\exp(c k/t)`$, for any chosen integer $`t\to\infty`$ with $`t\le(\log_2k)/4`$ and an absolute $`c>0`$. The generic multiplier sieve below does not give an $`n^3`$ distance bound when $`k/\ln n`$ stays bounded. [Earlier broken-list examples](dispersed-lists-with-arbitrarily-few-breaks-in-the-power-recurrence.md) · [Weighted unit-run formula](the-weighted-count-of-consecutive-primitive-matches.md)

## Formal packets and the small endpoint count

Take $`L=\lfloor n/k\rfloor`$, $`D=L+1`$. Assign $`n-kL`$ packets length $`L+1`$ and the rest length $`L`$. Each packet uses sites $`P_v(T)T^l`$ for $`l`$ from zero to one less than its length, in that order, with

```math
P_v(T)=\sum_{j=0}^t v_j T^{jD},\qquad v\in\mathbb Z^{t+1}.
```

The first packet has stem $`e_0=(1,0,\ldots,0)`$. Partition the remaining packets into $`G=\lfloor(k-1)/(t+1)\rfloor`$ full groups of size $`t+1`$ and some spares. Within a full group choose $`t`$ free stems $`v_1,\ldots,v_t`$, and give its last packet stem $`e_0+\sum_{i=1}^t v_i`$. Spares have free stems. There is a deterministic choice of the free stem entries in $`[1,U]`$, $`U=\lceil k^{3t}\rceil`$, such that every set of at most $`t`$ stems, including any occurrence of the initial stem, is linearly independent over $`\mathbb Q`$.

In fact select the free entries independently and uniformly. In a prescribed subset of at most $`t`$ stems, any requested final stem has an unrequested free stem in the same group, permitting arbitrary assignment to that final vector after the requested free vectors are assigned. This argument refers to the unrestricted rational parameter space for the polynomial identity test. The selected vectors other than the anchor may thus be specialized to distinct coordinate vectors, also distinct from $`e_0`$ if it is present. Some corresponding minor is a nonzero polynomial of degree at most $`t`$ in the free entries. Its probability of vanishing is at most $`t/U`$ by the polynomial zero bound on a grid. A union bound over at most $`\sum_{q\le t}\binom{k}{q}`$ selections proves existence. Fix such stems. Distinct offsets $`l`$ have disjoint coefficient supports since $`0\le l<D`$. Grouping by offset now shows that any $`t`$ or fewer of the $`n`$ formal site polynomials are independent over $`\mathbb Q`$.

All site polynomials have degree less than $`b=(t+1)D`$ and coefficients at most $`B=1+tU`$. In a binary subset sum, each coefficient uses at most $`k`$ sites, since a fixed offset occurs at most once per packet. The number of formal endpoint polynomials is at most $`(1+kB)^b`$. As $`b=O(nt/k)`$ and $`t\le(\log_2 k)/4`$, its logarithm is $`O(nt^2\ln(2k)/k)=o(n)`$. Evaluation can only reduce this count.

## A single primitive multiplier for all the constraints

In this section any $`t\to\infty`$ in the stated range is permitted. Write $`\eta_n=n^{-1/4}`$ and $`H_q=\lfloor p^{(1-\eta_n)/q}\rfloor`$. Require that no nonzero vector of integer coefficients of magnitude at most $`H_q`$ yields a zero residue in either of these two lists:

1. Any $`q`$ distinct sites, for $`1\le q\le t`$.
2. The $`q`$ differences from one specified site to $`q`$ other distinct sites, for $`1\le q<t`$.

Every forbidden formal polynomial is nonzero by the rational independence above. For the second family expand the differences in their $`q+1`$ sites. Their coefficients sum to zero, leaving just $`q`$ free coefficients to count. In either family the largest polynomial coefficient has magnitude at most $`2qBH_q<p`$ for all large primes. Indeed $`t=O(\ln n)`$, $`\ln B=O((\ln n)^2)`$ and $`\eta_n\ln p\gg n^{3/4}`$. Thus each polynomial stays nonzero modulo $`p`$ and rules out at most $`b`$ values of $`x`$. In total these tests exclude at most

```math
2b\sum_{q\le t} n^{q+1}(2H_q+1)^q
              \le p^{1-\eta_n}\exp(O((\ln n)^2))=o(p/n).
```

Any nonzero signed polynomial of degree less than $`\lfloor n/4\rfloor`$ excludes at most $`n`$ roots. All these tests together exclude at most $`n3^{\lfloor n/4\rfloor}=o(p/n)`$. They make the first $`\lfloor n/4\rfloor`$ ordinary powers dissociated, independently of the relations between packet stems.

For the distance, any walk of at most $`R`$ signed steps has a formal endpoint polynomial $`F`$ of degree less than $`b`$, with each coefficient of magnitude at most $`RB`$. Reaching $`1/2`$ would give $`(2F-1)(x)=0`$. Its constant coefficient is odd, and the polynomial stays nonzero modulo $`p`$ when $`2RB+1<p`$. The number of roots excluded by all these tests is at most $`b(2\lfloor R\rfloor B+1)^b`$.

For $`k/\ln n\to\infty`$ take
```math
t=\left\lfloor\min\left\{\tfrac14\log_2 k,\sqrt{k/\ln n}\right\}\right\rfloor,\qquad R=n^3.
```
Then $`t\to\infty`$, $`t\ln n/k\to0`$, and $`t^2\ln(2k)/k\to0`$. Hence $`b\ln(2RB+1)=o(n)`$ and $`2RB+1<p`$. For arbitrary growing $`k`$, choose $`R=\exp(c k/t)`$ with, for example, $`c=(\ln2)/100`$. As $`b\le4nt/k`$ for large $`n`$, $`b\ln(2RB+1)\le4cn+o(n)`$. Again the number of excluded roots is $`o(p/n)`$.

There are at least $`(p-1)/(1+\log_2 p)`$ primitive roots. Indeed if $`p-1`$ has $`w`$ distinct prime factors in increasing order, the $`i`$th is at least $`i+1`$, giving $`\varphi(p-1)/(p-1)\ge\prod_{i=1}^w i/(i+1)=1/(w+1)`$. Some primitive root therefore passes all the tests simultaneously on every sufficiently large prime. Evaluate the list there. The tests at $`q=1,2`$ ensure all sites are nonzero and all signed sites are distinct. The distance test uses all sites including $`a_0=1`$.

## Constant occupancy of arbitrary translated progressions

Given fixed $`r,\epsilon`$, take $`q=\lfloor r/\epsilon\rfloor+1`$, so $`q<t`$ eventually. Suppose a translated progression $`P`$ of rank at most $`r`$ contains $`q+1`$ sites. From their $`q`$ differences with a common origin the coefficient cube $`[0,H_q]^q`$ has $`(H_q+1)^q`$ distinct residues, by the difference test. All these points lie in $`qH_q(P-P)`$, where the integer multiplier denotes an iterated sumset. Enlarging the original coordinate intervals shows that it is covered by $`O_{r,q}((H_q+1)^r)`$ translates of $`P`$, even when the original presentation is nonproper. Thus

```math
|P|\gg_{r,q}(H_q+1)^{q-r}
                \ge c_{r,q}p^{(1-\eta_n)(1-r/q)}>p^{1-\epsilon}
```

eventually, a contradiction at the specified size. The count uses the cardinality of $`P`$ and permits singleton coordinate intervals.

## The original fair tail admits unit shifts

In each full group use only the offset-zero bits of its $`t+1`$ packets for the comparison. There are two patterns whose sums differ by exactly one. One uses all $`t`$ free stems, and the other uses only their final stem. Mark the group active on these two patterns. The number $`K`$ of active groups has the binomial law with parameters $`G,2^{-t}`$. Its mean $`\Lambda=G2^{-t}\gg k^{3/4}/\ln(2k)`$ tends to infinity. Expose the active flags, all inactive patterns, and all bits outside these positions. Conditional on this data, the original tail endpoint has the law of a translate of $`\mathrm{Bin}(K,1/2)`$ in $`\mathbb F_p`$. The anchor at $`a_0`$ is outside every group.

For a binomial mass on $`0,\ldots,K`$ every positive superlevel set is a centered interval of $`m`$ sites. A uniform measure on $`m`$ consecutive sites has weighted run count $`(m^2-1)/6`$, twice its variance, by summing $`l(m-l)/m`$ for $`1\le l<m`$. Decomposing the binomial mass into its superlevel intervals gives the same identity for it: all intervals have midpoint $`K/2`$ and the minimum along a run integrates the corresponding interval indicators. Thus its count is $`K/2`$. The cyclic and integer calculations agree because $`K\le k<p-1`$. The full law also omits some residue since the binary support is $`\exp(o(n))`$. The minimum in each term is concave, giving $`A(\mu)\ge\mathbb E K/2=\Lambda/2`$. The total variation under translation by one is at most the mean of the corresponding binomial total variations. Each equals the maximal binomial point mass by unimodality, bounded by $`C/\sqrt{1+K}`$. Since $`\Lambda\to\infty`$ and $`\mathrm{Var}(K)\le\Lambda`$, this tends to zero.

The local near-recurrence therefore allows a growing weighted unit run even with uniformly bounded occupancy in every fixed-rank progression of power-saving cardinality, and with exponential growth for the genuine unbroken list at the same multiplier. The countermodel has breaks in the power recurrence; it leaves the ordinary finite-group question open.
