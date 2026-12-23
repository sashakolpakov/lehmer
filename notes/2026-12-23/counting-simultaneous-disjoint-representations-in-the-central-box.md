# Counting simultaneous disjoint representations in the central box

How many choices supply the **same** tuple of requested sums? For every tuple in a fixed central box, even one repeated target, we obtain at least $`\exp(n(\ln q-800(q-1)H(\ln q+1/4)-o(1)))`$ colorings with the specified counts. Here $`q`$ is the number of colors including unused sites, and $`H`$ is the log Mahler measure. Any uniform estimate on the whole box must lose at least $`(q-1)H`$ per position from $`\ln q`$. The proof works with a neutral conjugate by dense projection, and without one by letting the end strips overlap the middle on just one parity.

## Two lower bounds for the number of colorings

Fix an integer $`q\ge3`$ and a nontorsion algebraic unit $`\alpha`$ with

~~~math
            H=\ln M(\alpha)\le h_q=2^{-33}q^{-4}.
~~~

Put $`O=\mathbb Z[\alpha]`$, $`b`$ equal to the number of conjugates of modulus one, and $`h_{n,q}=q^{-1}\sum_{i=0}^{n-1}\alpha^i`$. Write

~~~math
       G_\alpha=\{(z,k)\in O\times\mathbb Z:z-k\in(\alpha-1)O\}.
~~~

Use the same convention for other units. Color the $`n`$ positions $`0,\ldots,n-1`$ with colors $`1,\ldots,q`$. Each position contributes its power of $`\alpha`$ and one to the reading and count of its own color. The last color records unused sites.

There exists $`c>0`$ such that for any $`q-1`$ requests $`(z_j,k_j)\in G_\alpha`$ with

~~~math
 \begin{aligned}
         |k_j-n/q|&\le cn,
      \\ |\sigma(z_j-h_{n,q})|
            &\le c\begin{cases}
              1 & |\sigma\alpha|<1,
              \\ n & |\sigma\alpha|=1,
              \\ |\sigma\alpha|^n & |\sigma\alpha|>1
                     \end{cases}
              \quad\text{at every embedding},
 \end{aligned}                                                       \tag{1}
~~~

the number $`N_n`$ of colorings realizing those requests satisfies

~~~math
       \begin{aligned}
        \frac{1}{n}\ln N_n &\ge (1-2H/h_q)\ln q-o(1),
         \\ \frac{1}{n}\ln N_n &\ge \ln q-800(q-1)H(\ln q+1/4)-o(1).
       \end{aligned}                                                 \tag{2}
~~~

For the first line the [simultaneous central box theorem](simultaneous-rounding-for-disjoint-binary-representations.md#the-simultaneous-central-box) always supplies at least one coloring for large $`n`$. The second line improves the first by using separate binary lanes for each requested color. In both lines the errors tend to zero uniformly over the requests at fixed $`\alpha,q`$. Neither result requires the degree to be preserved on taking powers.

In particular, use the **one count** $`k=\lfloor n/q\rfloor`$ and let $`B_n`$ consist of the points $`z\in k+(\alpha-1)O`$ satisfying (1). The [box count](simultaneous-rounding-for-disjoint-binary-representations.md#from-the-box-to-the-prime-test) gives $`|B_n|\asymp_{\alpha,q} e^{nH}n^b`$, a positive fraction of the full binary support. All tuples in $`B_n^{q-1}`$, including repetitions, meet (2). At least half these tuples also satisfy

~~~math
           \ln N_n\le n(\ln q-(q-1)H)
                     -(q-1)(b+1/2)\ln n+O_{\alpha,q}(1).             \tag{3}
~~~

Indeed each coloring gives only one tuple. There are $`n!/(k!^{q-1}(n-(q-1)k)!)=O_q(q^n n^{-(q-1)/2})`$ colorings with these counts by Stirling. Divide twice this upper bound by the number of tuples. The upper bound (3) need not hold on the diagonal of repeated requests by this argument.

The [same prime reductions](../2026-12-21/recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) preserve all the counts on a positive fraction of $`n`$-bit primes for every sufficiently large $`n`$, with a multiplier of order greater than $`\sqrt p`$ and at most $`(p-1)/2`$. Indeed the complete binary partition is preserved because a nonzero difference has absolute norm at most $`n^{\deg\alpha}e^{nH}<p`$. This applies to each of the $`q-1`$ coordinates without union losses.

## A group of consecutive residue classes

For a threshold $`h_0\ge H`$, take the largest dyadic $`T`$ with

~~~math
      \beta=\alpha^T,\qquad e=[\mathbb Q(\alpha):\mathbb Q(\beta)],
                    \qquad H_T=\ln M(\beta)=TH/e\le h_0.
~~~

On doubling the stride the measure parameter stays fixed or doubles, since the intermediate degree is one or two. Eventually the parameter is unbounded. Therefore

~~~math
                 h_0/2\lt H_T\le h_0,\qquad
                   \rho=e/T=H/H_T<2H/h_0 .                           \tag{4}
~~~

Consider $`M`$ sites numbered from zero and write $`g_i=(\alpha^i,1)`$. For a block $`E`$ of $`e`$ consecutive residues in $`[0,T)`$ let $`R_E`$ be the sites in those classes and define

~~~math
   L_E=\sum_{s\in E}
       \{(\alpha^s z,k):(z,k)\in G_\beta\},\qquad
                C_E=\sum_{i\in R_E}g_i .
~~~

Then $`L_E`$ has finite index in $`G_\alpha`$. In fact the $`e`$ consecutive powers form a basis over $`\mathbb Q(\beta)`$, and $`G_\beta`$ contains a nonzero pair with value zero.

For a pair $`(v,k)`$ in the real embedding space with a count coordinate let $`\|(v,k)\|_M`$ be the maximum of $`|k|/M`$ and the embedding moduli divided respectively by $`1,M,|\sigma\alpha|^M`$ in the contracting, neutral and expanding cases. We use two consequences of exact filling on the smaller field.

* When $`H_T\le h_q`$, any $`q-1`$ pairs in $`L_E`$ each within distance $`c_E`$ of $`C_E/q`$ in this norm can be realized simultaneously on $`R_E`$ by $`q`$ colors.
* When $`H_T\le1/400`$, any **one** pair in $`L_E`$ within $`c_E`$ of $`C_E/2`$ can be realized on $`R_E`$ by a binary subset.

Here and below these statements hold at all sufficiently large $`M`$ with $`c_E>0`$ depending on the fixed data. On the individual lanes they are the [simultaneous box theorem](simultaneous-rounding-for-disjoint-binary-representations.md#the-simultaneous-central-box) and the [binary central box](../2026-12-20/a-larger-determinant-range-for-triangular-rounding.md#the-exact-central-box), respectively.

To verify the combination, the value decomposition over the $`e`$ lanes is unique by the indicated basis. For each embedding of $`\mathbb Q(\beta)`$ take the $`e`$ extensions $`\sigma`$ to the larger field. The matrix $`(\sigma(\alpha)^s)_{\sigma,s\in E}`$ is an invertible Vandermonde matrix times an invertible diagonal matrix, with the row index running over the extensions. Its fixed inverse bounds the individual lane deviations from their own centers. Indeed the moduli in the extensions agree, and the normalized radii at lane lengths $`M/T+O(1)`$ for $`\beta`$ are comparable to the original ones, with fixed factors. The congruence of each lane count is fixed modulo the absolute value of the minimal polynomial of $`\beta`$ at one. Membership in $`L_E`$ ensures that these residues add to the requested total count modulo this integer. Distribute the count deviation equally among the lanes, rounding in the prescribed classes and correcting the final lane to make the sum exact. This changes each proposed count by a bounded amount. Decrease $`c_E`$ so the lane targets satisfy the required individual bounds. Apply this procedure to each requested color and then color each lane simultaneously. Disjointness is preserved.

## A bound without any neutral hypothesis

Take $`h_0=h_q`$ and $`E=\{0,\ldots,e-1\}`$ in (4), with $`M=n`$. The sites outside $`R_E`$ are free except for a bounded number of them. If there are none, the stated first bound follows already by the central box theorem. Otherwise the following construction gives log rate at least $`(1-\rho)\ln q`$.

First fix a reference coloring on the free lanes so each requested color's total there is arbitrarily close in the scaled norm to its share $`1/q`$ of the free total. This is possible separately on each lane. In the smaller field order choose a target pair near its center in $`G_\beta`$, with integer count within one of the center count and value in the compatible lattice coset. After multiplying values by $`\beta^{-\lfloor l/2\rfloor}`$ at length $`l`$, all radii of any fixed positive relative tolerance grow unboundedly. A bounded fundamental cell therefore gives such a value. This multiplication preserves the count congruence. The simultaneous theorem realizes the chosen pairs on that lane. There are only finitely many lanes.

Keep this reference coloring on all free sites within $`J`$ of either endpoint, where $`J`$ is a sufficiently large constant. The contributions of all other free sites at the two scaled hyperbolic ends are as small as desired by geometric summation. Give those other free sites independent uniform colors. With probability tending to one the counts and neutral readings are within $`o(n)`$ of their shares, for instance within $`O(n^{2/3})`$ by the variance bound at the finitely many coordinates.

A bounded additional set of free sites in the middle can correct the residue classes of all requests modulo $`L_E`$. Indeed $`G_\alpha`$ is generated by the $`g_i`$ by taking adjacent differences and using $`g_0`$. The active lanes already lie in $`L_E`$, and shifting by $`T`$ preserves this group in both directions. Hence free generators for the finite quotient repeat periodically in their own classes. Fixed disjoint copies in the middle suffice for all colors and all residues, since every element of the quotient is a nonnegative combination of the generators. Reserve these sites before sampling and use them at the end. Their cost in counts and neutral readings is bounded.

Choose the reference tolerance and hyperbolic tails sufficiently small, and then take $`c`$ in (1) sufficiently small. The requests left on $`R_E`$ are now in $`L_E`$ and within $`c_E`$ of $`C_E/q`$. The first filling assertion completes the word. The $`(1-\rho)n+O(1)`$ sampled positions are retained, proving the first line of (2).

## Steering both ends when $`b>0`$

Now let $`h_0=1/400`$. Reserve $`q-1`$ disjoint blocks $`E_j`$ of $`e`$ consecutive residues each, such as $`[(j-1)e,je)`$ for $`1\le j<q`$. By (4),

~~~math
              \rho<800H,\qquad q^2\rho<1/2 .
~~~

In the interior of the word, reserve $`R_{E_j}`$ solely for the choice between color $`j`$ and color $`q`$. The centers of these binary lanes may differ substantially from each other at the hyperbolic ends. Two fixed strips of sites, one at each end of the whole word, let us prescribe the needed values there.

We recall the [projection observation for neutral embeddings](the-volume-of-consecutive-blocks-with-different-alphabets.md#a-small-fundamental-cell-at-the-join). Let $`V_-,V_0,V_+`$ denote the contracting, neutral and expanding embedding spaces. For any finite-index sublattice of $`O`$ its projection onto $`V_-\oplus V_+`$ is dense. Otherwise a nonzero continuous linear functional on this latter space would be integral on the projection, by the closed subgroup theorem for real vector spaces. Extended by zero at the neutral embeddings, the functional is integral on a full sublattice of $`O`$. Thus it is a trace pairing with an element of $`\mathbb Q(\alpha)`$ by nondegeneracy of the trace pairing over $`\mathbb Q`$. A nonzero such element cannot vanish at a neutral embedding.

In particular for any fixed $`\epsilon>0`$ we can approximate **any** hyperbolic target within $`\epsilon`$ in any translate of this lattice, with error at most a fixed $`C_\epsilon`$ from **any** prescribed neutral target. First round to a lattice translate with uniformly bounded error in all coordinates using a bounded cell. Then a finite set of lattice points suffices to approximate the compact range of remaining hyperbolic errors by density. Their neutral coordinates are bounded. This is the only place the neutral hypothesis on $`\alpha`$ is required.

Use a strip of length $`J`$ on each end, with $`J`$ fixed sufficiently large, and renumber the middle $`M=n-2J`$ sites from zero. Use the indicated binary lanes **in these middle coordinates**. Write $`F`$ for the other middle positions. For an assignment of colors to $`F`$, let $`(f_j,l_j)`$ be its readings and counts, and put $`(u_j,v_j)=C_{E_j}/2`$. We will complete any assignment for which, for all $`j\lt q`$,

~~~math
       \left|l_j+v_j-M/q\right|\le\epsilon M,\qquad
                          \|(f_j)_0\|_\infty\le\epsilon M .         \tag{5}
~~~

Here the subscripts $`-,0,+`$ on values mean the indicated parts of their embedding vector, and we take the largest coordinate modulus. The neutral coordinates of $`u_j`$ are bounded uniformly in $`M`$ by geometric summation, since a neutral conjugate is not a root of unity.

Let $`A`$ denote multiplication by $`\alpha`$ in the embedding space, and put $`h=h_{J,q}`$. We seek strip values $`p_j`$ and $`s_j`$, both in the strip's own coordinates, for the low and high strip respectively. Each requested strip count is $`k_*=\lfloor J/q\rfloor`$. In the middle coordinates the remaining request for the binary lane group is

~~~math
 \begin{aligned}
       r_j &= A^{-J}z_j-A^{-J}p_j-A^M s_j-f_j,
       \\ t_j &= k_j-2k_*-l_j .
 \end{aligned}                                                       \tag{6}
~~~

The following choices are made in the lattice **before** realizing the strips by colorings. First choose $`s_j`$ in the coset $`k_*+(\alpha-1)O`$, requiring accuracy $`\epsilon`$ at the hyperbolic coordinates of the target

~~~math
    (s_j)_-\ \simeq\ h_- ,\qquad
    (s_j)_+\ \simeq
             \ (A^{-M-J}z_j-A^{-M}(f_j+u_j))_+ .
~~~

Require bounded error from $`h`$ at the neutral embeddings by the projection observation. Next prescribe $`A^{-J}p_j`$ in the compatible count class at $`k_*`$ so that $`(r_j,t_j)\in L_{E_j}`$. This is possible because $`L_{E_j}`$ projects onto all integer counts and (6) uses automorphisms preserving $`G_\alpha`$ when the count is held fixed. More explicitly, subtract the fixed suffix and free contributions from the shifted original pair, choose any pair in $`L_{E_j}`$ of count $`t_j`$, and assign the difference to the shifted prefix. The available shifted prefix values then form a translate of the full lattice $`\{z:(z,0)\in L_{E_j}\}`$. In it require accuracy $`\epsilon`$ at the hyperbolic coordinates

~~~math
    (A^{-J}p_j)_-\ \simeq
           \ (A^{-J}z_j-f_j-u_j)_- ,\qquad
    (A^{-J}p_j)_+\ \simeq\ (A^{-J}h)_+ ,
~~~

and bounded neutral error from $`A^{-J}h`$.

Here is the parameter check for realizing the choices. Let $`c_*`$ be the strip tolerance in the simultaneous central box theorem and $`c_1`$ the minimum of the binary filling tolerances $`c_{E_j}`$. Take $`\epsilon`$ smaller than $`\min(c_*,c_1)/20`$. For the prefix the expanding error after multiplication by $`A^{-J}`$ is at most $`\epsilon`$. For the suffix the contracting error is at most $`\epsilon`$. In the other two hyperbolic coordinates the scaled strip errors satisfy, at each appropriate embedding,

~~~math
 \begin{aligned}
     |\sigma(p_j-h)|&\le c+O_{\alpha,q}(|\sigma\alpha|^J)
                              &&(|\sigma\alpha|<1),
      \\ |\sigma(\alpha^{-J}(s_j-h))|
           &\le c+O_{\alpha,q}(|\sigma\alpha|^{-J})
                              &&(|\sigma\alpha|>1).
 \end{aligned}
~~~

Indeed the middle readings and centers have bounded contracting and normalized expanding coordinates by geometric summation. The full and strip centers agree up to geometric tails after the indicated scaling. The strip neutral errors are bounded in terms of $`\epsilon`$ and the fixed lattices, independently of $`J,n`$. Thus taking $`J`$ sufficiently large and $`c`$ small realizes both strip tuples by the simultaneous central box theorem.

Finally in (6) the contracting error of $`r_j-u_j`$ is at most $`\epsilon+o(1)`$ since $`(A^M s_j)_-`$ tends to zero. Its expanding error after applying $`A^{-M}`$ is at most $`\epsilon+o(1)`$ by the analogous prefix estimate. The error in counts and neutral readings divided by $`M`$ is at most $`c+\epsilon+o(1)`$ by (1), (5) and fixed $`J`$. These are below $`c_1`$ for sufficiently small $`c`$ and sufficiently large $`n`$. The binary filling assertion therefore realizes (6) on the disjoint groups. This proves completion of every assignment satisfying (5), uniformly over the requested tuples.

## The entropy of the free positions

Write $`\tau=(q-1)\rho`$ so that $`|F|=(1-\tau)M+O_{\alpha,q}(1)`$. On those sites choose independent colors with probabilities

~~~math
               \pi_j=\frac{1/q-\rho/2}{1-\tau}\quad (j\lt q),
          \qquad \pi_q=\frac{1/q-\tau/2}{1-\tau}.
~~~

They are positive and add to one. They give the counts in (5) in expectation up to bounded error. The expected neutral readings are bounded since $`F`$ uses a fixed periodic list of positions and no neutral conjugate has a power equal to one. The variances are $`O(M)`$, so (5) holds with probability tending to one. On a set of probability tending to one each empirical frequency differs from its probability by $`o(1)`$. The number of eligible assignments is consequently at least $`\exp(|F|\mathsf H(\pi)-o(M))`$, where $`\mathsf H`$ is Shannon entropy in nats. Their completions remain distinct.

To estimate the loss, $`\ln u\le u-1`$ gives

~~~math
 \begin{aligned}
      \ln q-\mathsf H(\pi)
       &\le q\sum_{i=1}^q(\pi_i-1/q)^2
           =\frac{(q-1)(q-2)^2\rho^2}{4(1-\tau)^2},
       \\ \ln q-(1-\tau)\mathsf H(\pi)
       &\le\tau\left(\ln q+\frac{(q-2)^2\rho}{4(1-\tau)}\right)
        \le\tau(\ln q+1/4).
 \end{aligned}
~~~

The last inequality uses $`q^2\rho<1/2`$ and $`\tau<1/2`$. Substitution of $`\rho<800H`$ proves the second line of (2) when $`b>0`$.

## Overlapping strips in the hyperbolic case

Suppose $`b=0`$. The projection used above is now a discrete lattice. We will let the two strips extend a fixed distance into the middle, using one parity in the overlap, while all the binary correction lanes use the other parity. This gives extra room in exactly the coordinates in which lattice rounding would otherwise incur a fixed error.

### Room in the simultaneous rounding threshold

We need the [simultaneous central box](simultaneous-rounding-for-disjoint-binary-representations.md#the-simultaneous-central-box) up to log measure $`2h_q`$. Here are the changes in its constants. In the notation of the [matrix proof](simultaneous-rounding-for-disjoint-binary-representations.md#matrix-theorem) leave $`\tau`$ and $`\Lambda=\tau/32=2^{-29}q^{-4}`$ unchanged and take $`B=2\Lambda^{-1/2}`$. The proof permits squared column tails up to $`3\Lambda/2`$ since

~~~math
            16(B^{-2}+3\Lambda/2)=28\Lambda<\tau .
~~~

Only the constant bounding the resulting errors changes. At log measure at most $`2h_q=\Lambda/8`$ the two parity steps in that proof require bounded approximation and contraction interior at log measure at most $`4(2h_q)=\Lambda/2`$. Both follow from the enlarged column condition since $`e^\Lambda-1<3\Lambda/2`$, with strict slack for the count factor in the power series. The density, thickness and correction arguments there are unchanged. We use this improvement on the two strips.

### A strip with one parity extended

First suppose $`\mathbb Q(\alpha^2)=\mathbb Q(\alpha)`$. Consider the following two lists, where the parity used in each extension is arbitrary.

* The low strip uses $`[0,J)`$ and one parity of $`[J,J+L)`$.
* The high strip uses $`[0,J)`$ and one parity of $`[-L,0)`$.

All intervals here refer to integer exponents. Use each strip's own center, the sum of its pairs $`g_i`$ divided by $`q`$. In either strip all tuples of $`q-1`$ requests in $`G_\alpha`$ within the following radii times a common positive constant $`c_*`$ are attainable.

~~~math
 \begin{array}{c|ccc}
    &|\sigma\alpha|<1 &|\sigma\alpha|>1&\text{count}\\ \hline
     \text{low}&1&|\sigma\alpha|^{J+L}&J
     \\ \text{high}&|\sigma\alpha|^{-L}&|\sigma\alpha|^J&J
 \end{array}                                                        \tag{7}
~~~

Here $`J`$ is sufficiently large and $`0\le L\le J`$. The constant is independent of $`J,L`$.

Indeed each parity separately is a consecutive list at $`\alpha^2`$ with an initial power of $`\alpha`$ as a factor. Its own center and radii are those of the simultaneous theorem at $`\alpha^2`$ after shifting. The longer parity has radii comparable to (7), with bounded factors because the first and last available indices are within one of the ends. The shorter one has the same comparison with $`L=0`$. Its two-sided group of pairs and that of the longer parity both have finite index in $`G_\alpha`$, and their sum is $`G_\alpha`$ by the generators.

For each request split the pair between these two groups. The shorter component can be chosen in a whole coset of their intersection. Choose it arbitrarily close to the shorter center in the shorter normalized radii, simultaneously in value and count, when $`J`$ is large. To see this multiply its value coordinate by $`\alpha^{-\lfloor J/2\rfloor}`$. The scaled tolerance radii all tend to infinity in these coordinates, including the count, and the transformed lattice is one of only two possibilities because the double shift preserves both groups. Rounding in a bounded cell suffices. The remaining request then fits the longer radii for small $`c_*`$ and small approximation tolerance. Apply the simultaneous theorem on both parities and join their colorings. This proves (7).

### Placing the strips across the joins

Use $`h_0=1/400`$ and $`T,e,\rho`$ as in (4). In the middle interval $`[0,M)`$ take the $`q-1`$ groups of binary correction lanes in **odd** classes modulo $`T`$, using

~~~math
        E_j=\{1+2s:(j-1)e\le s\lt je\}.
~~~

These fit since $`2(q-1)\rho<1`$. The earlier basis and filling argument works for these step-two blocks. In fact $`\alpha^2`$ generates the field by assumption, so $`e`$ successive powers of $`\alpha^2`$ form a basis over $`\mathbb Q(\alpha^T)`$. The initial power factor does not change this.

Place the low strip at the start of the whole word and the high strip at position $`J+M`$. Use even middle positions for both extensions, removing those positions from $`F`$. The two extensions are disjoint for $`M>2L`$. This changes $`|F|`$ by only a bounded amount. Use the strip counts $`k_*=\lfloor J/q\rfloor`$ as before, taking $`J`$ sufficiently large relative to $`L`$ to meet (7). Use (6) for the remaining requests, now with $`p_j,s_j`$ the readings of the two extended strips and with their respective value centers denoted by $`h_{\rm low},h_{\rm high}`$.

First choose $`s_j`$ as before in its count coset. In the contracting part aim for $`(h_{\rm high})_-`$ and in the expanding part for $`(A^{-J-M}z_j-A^{-M}(f_j+u_j))_+`$. Round using a bounded cell of $`(\alpha-1)O`$ multiplied by $`\alpha^{-\lfloor L/2\rfloor}`$. This multiplication preserves the lattice. At each contracting place the error divided by $`|\sigma\alpha|^{-L}`$ tends to zero as $`L`$ grows, and at each expanding place the absolute error tends to zero.

Then choose $`A^{-J}p_j`$ in the coset required for (6) to belong to $`L_{E_j}`$, with the prescribed strip count as before. In the contracting part aim for $`(A^{-J}z_j-f_j-u_j)_-`$ and in the expanding part for $`(A^{-J}h_{\rm low})_+`$. Now round using the cell of $`\{z:(z,0)\in L_{E_j}\}`$ multiplied by $`\alpha^{T\lfloor L/(2T)\rfloor}`$, which preserves this lattice. The contracting error tends to zero absolutely and the expanding error divided by $`|\sigma\alpha|^L`$ tends to zero. These estimates are uniform in the translate and in the targets.

Choose $`L`$ large enough to make all these errors in their indicated units less than $`\epsilon`$, with $`\epsilon`$ smaller than one twentieth of the strip and binary tolerances. Fix $`L`$. The contracting error of $`p_j`$ about $`h_{\rm low}`$ and the expanding error of $`A^{-J}(s_j-h_{\rm high})`$ are bounded by $`c+O_{\alpha,q}(|\sigma\alpha|^J)`$ and $`c+O_{\alpha,q}(|\sigma\alpha|^{-J})`$, respectively, by the same geometric tails as before. The extra sites of either strip only modify those tails. Thus (7) applies after choosing $`J`$ sufficiently large and $`c`$ sufficiently small. With $`L,J`$ fixed, in (6) the opposite strip contributes $`o(1)`$ at either scaled end as $`M\to\infty`$. The binary targets therefore fit their boxes for every assignment satisfying the count part of (5). The entropy calculation is unchanged.

Finally, if the field drops at squaring, let $`\gamma=\alpha^2`$. Then $`\ln M(\gamma)=H`$ and $`\gamma`$ remains hyperbolic. Induct on degree. The two components of each target and their counts can be fixed in the respective central boxes at $`\gamma`$ by the [degree-drop argument](simultaneous-rounding-for-disjoint-binary-representations.md#proof-of-the-central-box-theorem). Explicitly the order splits as $`\mathbb Z[\gamma]\oplus\alpha\mathbb Z[\gamma]`$. The two values are determined and taking the half-sum and scaled half-difference at conjugates $`\beta,-\beta`$ bounds their deviations. The two count residues add to the required residue modulo the common absolute value of the minimal polynomials at one. Choose the first count within this fixed modulus of its proportional share and give the remainder to the other parity. After decreasing $`c`$, the induction hypothesis applies to both tuples. The numbers of colorings multiply, and the widths sum to $`n`$. This completes (2).

These estimates do not give a uniform lower bound for $`H`$ or for the exponential rate of ordinary subset sums.
