# Comparing a shuffle of repeated binary packets with the sorted word

Let $`p`$ be prime, $`n=\lceil\log_2 p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Put $`Y_n=|\{\sum_{i<n}\epsilon_i x^i:\epsilon_i\in\{0,1\}\}|`$ and $`g=(\ln Y_n)/n`$. Read a binary string from low to high exponents to obtain its value at $`x`$. Choose two nonempty binary strings $`A,B`$ of lengths $`a,b`$, called packets. The only condition on their bits is that $`AB`$ and $`BA`$ have different values at $`x`$.

Take a word $`W`$ in the two packet symbols with $`u\ge1`$ copies of $`A`$ and $`v\ge1`$ copies of $`B`$, of total bit length $`N=au+bv`$. Write $`W^R`$ for the same packets in reverse order, with the bits within each packet in their original order. Test whether **both $`W`$ and $`W^R`$ have the same value as the sorted word $`A^u B^v`$**. For a palindrome in the packet symbols this is a single equality.

Describe $`W`$ by a finite expression tree with literal leaves $`A,B`$, concatenation nodes, and power nodes that repeat their child an arbitrary integer number of times at least two. Let $`h`$ be the number of $`A`$ leaves before expansion and $`s`$ the total number of power nodes. Put $`K=2^{s+1}(1+h)`$. Any one expression suffices.

If the test succeeds, $`N\le n`$ and $`K\le 2^{16}`$, then $`Y_n>\exp(n/55)`$ at **every** eligible prime.

More generally, along any sequence of successful tests with $`g\to0`$ and $`N=O(n)`$ one has

~~~math
                \liminf \frac{g\ln K}{\ln(1/g)}\ge\ln2.                \tag{1}
~~~

In particular bounded $`K`$ and bounded $`N/n`$ force a uniform positive exponential rate.

For example $`W=(A^rB^tA^r)^j`$ uses two $`A`$ leaves and at most four power nodes. The test compares it with $`A^{2rj}B^{tj}`$. All three positive integers $`r,t,j`$ and the binary contents of both packets may vary with the prime. The number of runs in the expanded string may grow without bound. Earlier interval estimates average the ambiguity of words with prescribed numbers of runs. The test here permits a single pair of chosen, fully expanded strings. [Counting words with prescribed runs](../2026-12-16/collision-entropy-of-a-growing-number-of-disjoint-interval-sums.md)

## What one packet swap measures

For a string $`S`$ write $`V_S(T)`$ for its binary polynomial, so $`V_{AB}=V_A+T^a V_B`$. Temporarily distinguish the two variables $`U,V`$. Number the occurrences of each symbol starting at zero and form

~~~math
 I_W(U,V)=\sum_{0\le i\lt u,\,0\le j\lt v}
       {\bf1}_{\{B_j\ {\rm precedes}\ A_i\ {\rm in}\ W\}}\,U^iV^j .
~~~

Sorting $`W`$ by interchanging successive $`BA`$ pairs swaps every inverted occurrence pair once, keeping the relative order within each symbol. For the swap of $`B_j,A_i`$ its prefix contains exactly $`i`$ symbols $`A`$ and $`j`$ symbols $`B`$. The remainder following these two packets contributes the same polynomial in both strings. Consequently

~~~math
        V_W(T)-V_{A^u B^v}(T)=(V_{BA}(T)-V_{AB}(T))I_W(T^a,T^b).
~~~

The commutator value is nonzero at $`x`$, so both inversion polynomials vanish there on a successful test. With $`[m]_z=1+\cdots+z^{m-1}`$, reversal gives an exact complementary count of the occurrence pairs,

~~~math
 I_W(U,V)+U^{u-1}V^{v-1}I_{W^R}(U^{-1},V^{-1})=[u]_U[v]_V.           \tag{2}
~~~

At every nontorsion algebraic unit $`\alpha`$ whose minimal polynomial is reciprocal, at least one of $`I_W(\alpha^a,\alpha^b)`$ and $`I_{W^R}(\alpha^a,\alpha^b)`$ is nonzero. Otherwise conjugation to $`\alpha^{-1}`$ gives a zero second term of (2) and the first term vanishes by assumption, whereas neither geometric sum on the right can vanish. This conclusion is independent of the lengths and density of the packets.

## Clearing all repetitions without increasing the degree past twice the word length

Let $`C_W(T)`$ be the sum of $`T^i`$ over the bit positions where packets of type $`A`$ start in $`W`$. Summing the inversion column of each $`A`$ gives

~~~math
   (1-T^a)(1-T^b)I_W(T^a,T^b)=
                       1-T^{au}-(1-T^a)C_W(T).                        \tag{3}
~~~

For each power node repeating a child string of bit length $`m_j`$, take one factor $`1-T^{m_j}`$ and denote their product by $`D(T)`$. Its degree is at most $`N`$. Indeed, if the repeat counts are $`t_j`$, telescoping the expanded lengths on the tree gives

~~~math
        N=\sum_{\rm leaves}\text{bit length of leaf}
                                +\sum_j(t_j-1)m_j .
~~~

All $`t_j\ge2`$. The same denominators clear the expression for $`W^R`$, obtained by reversing the child order in each concatenation.

A single literal $`A`$ leaf contributes to $`C_W`$ a monomial times the product of $`[t_j]_{T^{m_j}}`$ over its power ancestors. This follows by addition with a shift at concatenations and multiplication by a geometric sum at powers. Multiplication by $`D`$ replaces every ancestor denominator by $`1-T^{t_jm_j}`$ and supplies $`1-T^{m_j}`$ for each other power node. The resulting product of $`s`$ binomials has coefficient one-norm at most $`2^s`$. Adding the $`h`$ leaves gives $`\|DC_W\|_1\le h2^s`$ and the same proof applies to $`W^R`$.

Let $`F_W`$ be $`D`$ times either side of (3) and define $`F_{W^R}`$ with the same $`D`$. Each is an integer polynomial of degree at most $`2N`$ when nonzero, since the right side of (3) has degree at most $`N`$. Their coefficient one-norms are at most $`2^{s+1}(1+h)=K`$. Both vanish at $`x`$ on a successful test. At a reciprocal nontorsion $`\alpha`$, all the clearing factors are nonzero and (2) gives at least one $`F`$ with $`F(\alpha)\ne0`$.

## One collision between two arbitrary shuffles

There is also a test with an arbitrary comparison word. Let $`W,V`$ be any two shuffles of the same multiset of packets. Suppose they have the same ordinary value at $`x`$ and their packet reversals $`W^R,V^R`$ have different values there. The reversal inequality itself guarantees that $`AB`$ and $`BA`$ have different values, since every rearrangement is achieved by packet swaps. Use expression trees for both shuffles. If altogether they have $`h`$ literal $`A`$ leaves and $`s`$ power nodes, put $`K'=h2^s`$. Then $`N\le n`$ and $`K'\le2^{15}`$ imply $`Y_n>\exp(n/55)`$ at every eligible prime. Estimate (1) holds with $`K'`$ in place of $`K`$ on successful tests with $`N=O(n)`$.

Indeed, write $`I=I_W-I_V`$. The swap identity gives $`I(x^a,x^b)=0`$. If $`I(\alpha^a,\alpha^b)=0`$ for a marked reciprocal $`\alpha`$, then it also vanishes at the inverse. Subtracting (2) for the two shuffles shows $`I_{W^R}(\alpha^a,\alpha^b)=I_{V^R}(\alpha^a,\alpha^b)`$. This equality of integer polynomials evaluated at $`\alpha`$ reduces to the same equality at $`x`$. The swap identity contradicts the observed reversal inequality. Thus $`I(\alpha^a,\alpha^b)\ne0`$.

Take $`D`$ to be the product of the clearing factors from both trees. The polynomial $`D(C_V-C_W)=D(1-T^b)I(T^a,T^b)`$ vanishes at $`x`$ and stays nonzero at $`\alpha`$. Its one-norm is at most $`K'`$ by the leaf expansion. Its degree is at most $`3N`$ since each tree has total denominator degree at most $`N`$. The same integer norm argument gives $`\ln p\le d\ln K'+3NH`$. For the explicit inputs the right side divided by $`\ln p`$ is at most $`(15\ln2)/12+(9/160)/((255/256)\ln2)<1`$ under the slow-growth hypothesis. The asymptotic follows as for (1). The bits of either packet can be arbitrary and the packet lengths can differ.

## Successful tests with unbounded numbers of runs

For positive $`l`$ and odd $`j`$, take $`A`$ to consist of $`l`$ ones, $`B`$ of $`2l`$ zeroes and $`W=(BABAB)^j`$. The expression has $`K\le12`$ independently of both parameters. For each such choice infinitely many eligible prime marks satisfy the test with $`N=8lj\le n`$.

To see this put $`Z=T^l`$ and $`J(Z)=I_W(Z,Z^2)`$. The first $`A`$ has one $`B`$ before it, and the last $`A`$ has all but the last $`B`$ before it. With $`u=2j`$ and $`v=3j`$, the polynomial $`J`$ has constant and leading coefficient one and degree $`D=(u-1)+2(v-2)`$. If it were reciprocal, (2) would give

~~~math
                (1+Z^2)J(Z)=[2j]_Z[3j]_{Z^2}.
~~~

At $`Z=i`$ neither geometric sum on the right vanishes for odd $`j`$. Hence $`J`$ is nonreciprocal. It has a nontorsion root, since every monic polynomial with only roots of unity and positive constant term one is reciprocal. Choose $`\alpha`$ with $`\alpha^l`$ this root. It is a nontorsion algebraic unit. The packet commutator at $`\alpha`$ is nonzero since its value up to sign is $`[l]_\alpha(1-\alpha^{2l})`$. Thus the test already succeeds at $`\alpha`$.

Fix $`l,j,\alpha`$ for the prime assertion. The primes splitting completely in the splitting field of $`\alpha`$ have positive density. Among primes up to $`X`$, those admitting a reduction of $`\alpha`$ of order at most $`\lceil\log_2 X\rceil`$ divide the product of the nonzero integers $`|\mathrm{Norm}(\alpha^r-1)|`$ through that bound. The logarithm of the product is $`O_\alpha(\ln^2 X)`$ by the degree and Mahler bound on each factor. This removes only $`O_\alpha(\ln^2 X)`$ primes. The nonzero commutator excludes finitely many more. Choosing sufficiently large remaining primes establishes the assertion. Both the number of runs and the packet lengths can therefore grow along successful tests. [Splitting-prime realization of fixed algebraic sources](a-weighted-sum-of-short-residual-orders-at-a-prime-multiplier.md#a-small-measure-family-using-many-orders-and-many-primes)

## The ordinary growth rate

At $`n\le255`$ adding each nonzero direction gains at least one element until saturation, giving $`Y_n\ge\min(p,n+1)>\exp(n/55)`$. For $`n\ge256`$, suppose $`g\le1/55`$. The fixed-scale inverse estimate gives an irreducible monic reciprocal unit polynomial $`P`$ with $`P(x)=0\bmod p`$, degree $`d\le(\ln p)/12`$ and $`0<H=\ln M(P)<3/160`$. Choose a root $`\alpha`$ and the row $`F`$ nonzero at it. The integer norm of $`F(\alpha)`$ is nonzero and divisible by $`p`$, whence

~~~math
                         \ln p\le d\ln K+2NH .                         \tag{4}
~~~

Here one bounds each conjugate using the coefficient one-norm and the degree. If $`N\le n`$ and $`K\le2^{16}`$, the right side divided by $`\ln p`$ is at most $`(16\ln2)/12+(3/80)/((255/256)\ln2)<1`$. This proves the explicit exponential bound. [Fixed-scale inverse and height bound](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

For $`g\to0`$ the simultaneous inverse estimate gives a marked nontorsion unit polynomial with $`H+(d/n)L\le g+O(g^3)`$, where $`L=\ln(1/g)-\ln\ln(1/g)-O(1)`$. It is eventually reciprocal by Smyth's bound. For this polynomial (4) gives

~~~math
             \frac{\ln p}{n}\le(g+O(g^3))
                          \max\left(\frac{\ln K}{L},\frac{2N}{n}\right).
~~~

Since $`N/n`$ is bounded and $`\ln p/n\to\ln2`$, this yields (1). The general problem still includes multipliers where all shuffles passing the size tests fail the required word equalities. [Simultaneous degree and height estimate](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)
