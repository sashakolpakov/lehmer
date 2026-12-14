# The common subset-list rate for many nearby strides of any fixed relative size

Fix $0<\lambda<1$, set $k=\lfloor1/\lambda\rfloor$, $\rho=1/\lambda-k$ and $J=k+1$. For each word length $n$ permit a set $\mathcal H_n$ of strides, all within $o(n)$ of $\lambda n$, with $|\mathcal H_n|\to\infty$. A binary subset is read by taking its ordinary sum at a nontorsion algebraic unit. A single list must give distinct values at every input whose minimal polynomial has exponent gcd in $\mathcal H_n$.

For growing intervals of consecutive permitted strides the exact exponential size of the largest list is the value of the finite optimization below. It also applies to sparse permitted sets subject to a simultaneous irreducibility condition stated below. The optimization permits mixtures of row laws with independent bits. Arbitrary joint laws on a row can give a different answer when there is just one stride. [Fixed-stride capacity](one-code-of-binary-subsets-for-all-independent-power-classes.md) · [Explicit values from one quarter to one half](four-site-rows-in-the-sharp-common-subset-list-bound.md)

Let $\mathcal Q$ be the finite list of monic irreducible nontorsion unit factors of nonzero signed polynomials of length at most $J$ whose own exponent gcd is one. Here the exponent-gcd condition applies to the factor. Adjoin the identity reading, denoted by $`*`$. For $Q\in\mathcal Q$ the map $f_{Q,j}$ takes a $j$-bit word to its polynomial remainder modulo $Q$; $`f_{*,j}`$ records the word. Put
```math
 \mathcal E_j=\mathop{\mathrm{conv}}\left\{
       \big(H(f_{Q,j}(X))\big)_{Q\in\mathcal Q\cup\{*\}}:
       \ X_i\text{ independent Bernoulli with parameters }p_i\in[0,1]
                                     \right\}.
```
All entropies and logarithms used for rates are in bits. The closed convex hull here is already the ordinary convex hull by continuity and compactness. If $C_n$ is the largest common list, its rate is
```math
 \lim_{n\to\infty}\frac{\log_2 C_n}{n}
     = R(\lambda)
     =\lambda\max_{v\in(1-\rho)\mathcal E_k+\rho\mathcal E_{k+1}}
                         \min_{Q\in\mathcal Q\cup\{*\}}v_Q .                \tag{1}
```
Equivalently minimize over probability vectors $w$ on the finite set of readings, then maximize $\sum_Q w_Q H(f_{Q,j}(X))$ separately over the $j$ Bernoulli parameters for $j=k,k+1$, combining the maxima with weights $\lambda(1-\rho),\lambda\rho$. This follows by finite-dimensional minimax applied to the compact convex sets.

## When the row tests are genuine inputs

At a native minimal polynomial $Q(T^h)$ of exponent gcd $h$, with $x$ a root, the $h$ values of the residue classes are independent coordinates over $\mathbb Q(x^h)$ since the extension degree is $h$. Thus equality of ordinary sums means equality of every row remainder. All rows have at most $J$ sites for large $n$, including at $\rho=0$. A first collision requires some nonzero signed row divisible by $Q$. Hence the only relevant factors are those in $\mathcal Q$ with $Q(T^h)$ irreducible. The identity covers every discrete input.

The lower bound in (1) holds for any permitted set in the stated window, even when all of these row tests are imposed formally at every stride. The matching converse for the native inputs needs a growing number of permitted strides at which *every* $Q(T^h)$ for $Q\in\mathcal Q$ is irreducible. If the formal row tests are required regardless of irreducibility, this last hypothesis can be dropped.

In particular every growing interval in the window satisfies the native hypothesis. Indeed for $z$ a root of $Q$, write its class in the free part of the unit group of $\mathbb Q(z)$ as $b_Q$ times a primitive class. For $x^h=z$ let $e=[\mathbb Q(x):\mathbb Q(z)]\le h$. Taking the norm shows $h\mid e b_Q$. Thus $h$ coprime to $b_Q$ gives irreducibility, and the native exponent gcd is exactly $h$ since the exponent gcd of $Q$ is one. The finitely many conditions all hold at $h\equiv1\pmod{\prod_Q b_Q}$. This verifies genuine simultaneous tests on a growing subset of any growing interval. [Relative norm in the free unit lattice](counting-common-factors-with-one-prescribed-exponent-gcd.md#normalizing-the-source-and-keeping-every-stride)

## Revealing a small fraction of sites makes the whole row nearly independent

Use $s\to\infty$ strides with the simultaneous tests. For each such stride a row consists of $j\le J$ sites $i_0,i_0+h,\ldots,i_0+(j-1)h$. Fix a site $i$, its slot $a$ in a row, and the row length $j\ge2$. As $h$ varies through the $s_i$ eligible strides, the sets of the other $j-1$ row sites are pairwise disjoint. An intersection would give $bh=b'h'$ with nonzero signed integers of absolute value less than $J$. Since all stride ratios tend to one uniformly, this forces $b=b'$ and $h=h'$ for large $n$.

Take any law of a word $X$. In each round independently select each site with probability $q=s^{-1/(2(J-1))}$ and reveal its bit. Let $W_t$ include the sampled sites and values in the first $t$ rounds. Conditional on this record, the next random sample covers each entire neighbor set at fixed $(i,a,j)$ independently with probability $q^{j-1}$. Whenever at least one set is covered, choose one uniformly from those covered using independent auxiliary randomness. Conditional on coverage the chosen index is uniform on the $s_i$ sets and independent of $X,W_t$. The information gained about $X_i$ in the next round is at least
```math
 \left(1-(1-q^{j-1})^{s_i}\right)
    \frac1{s_i}\sum_{S} I(X_i;X_S\mid W_t),                         \tag{2}
```
where the sum uses those neighbor sets, provided $s_i>0$. To verify this, first condition on the sampled indices and auxiliary randomness independently of the word. The revealed bits contain all of the selected $X_S$ on the coverage event. Data processing and averaging give (2).

Choose $T=\lfloor q^{-1/2}\rfloor$ and stop after a uniform random $t$ in $0,\ldots,T-1$, recording $W=(t,W_t)$. The observations cost at most $nTq=o(n)$ bits of mutual information about the word. The mean of the left-hand information gain over $t$ is at most $1/T$ for each $i$ by telescoping. For $s_i\ge s^{3/4}$ the coverage probability in (2) tends uniformly to one. Smaller groups contribute at most $s^{3/4}$ to the sum of mutual informations. Summing over sites and the bounded number of slot and length choices gives
```math
     \sum_{h}\sum_{e\text{ row at }h}\sum_{i\in e}
                  I(X_i;X_{e\setminus\{i\}}\mid W)=o(ns).
```
The relative entropy of a row law from the product of its one-site marginals is the sum of successive mutual informations by the chain rule. This sum is bounded by the displayed terms conditional on $W$. Each stride has $\asymp n$ rows. Pinsker's inequality and Cauchy–Schwarz therefore make the mean total variation distance to the product law $o(1)$, over rows, strides and the record. This conclusion controls the full row up to any fixed length $J$.

## Upper bound and a common list attaining the optimization

Take $X$ uniform on a valid list. At every simultaneously valid $(h,Q)$ the full reading is injective, so $H(X\mid W)$ is bounded by the sum of the conditional output entropies of individual rows. The same holds for the identity. Replace the conditional law of each row by the product of its conditional one-site marginals after averaging over all $s$ strides. Uniform continuity of entropy on the fixed finite output alphabets makes the error $o(n)$, uniformly over the finitely many $Q$. For each length $j$ the resulting mean vector over rows and records belongs to $\mathcal E_j$. The fractions of rows of size $k,k+1$ tend to $1-\rho,\rho$, and the number of rows divided by $n$ tends to $\lambda$. At $\rho=0$ an $o(1)$ fraction of the rows can also have length $k-1$, which costs $o(n)$. Compactness gives the upper bound in (1), using $H(X)-H(X\mid W)=o(n)$.

For the lower bound choose two finite mixtures of product laws giving the maximizing vector in (1). Approximate all their bit parameters by ones in $[\eta,1-\eta]$, incurring an arbitrarily small error for sufficiently small fixed $\eta>0$. Choose a reference stride $h_0$ nearest to $\lambda n$. In its residue interval $0\le b<h_0$, the starts whose rows have a given length form a consecutive interval. Split each of the intervals of lengths $k$ and $k+1$ into finitely many consecutive parts in the chosen mixture proportions, rounding to sites. Set the marginal bit probabilities along the entire row starting at $b$ to the vector assigned to its part. Use fair marginals for exceptional rows of length $k-1$. Draw every bit of the entire word independently.

For any other permitted $h$, match rows by the same starting index $b$ whenever $0\le b<\min(h,h_0)$. A site in slot $a$ is shifted by $a(h-h_0)$ from its reference site. Except for $O_J(1+|h-h_0|)$ starts per part boundary or end of a length interval, all slots still lie in the same respective parts of their reference layers. The additional unmatched rows number $|h-h_0|$. Thus the normalized sum of the marginal output-entropy vectors differs from the prescribed vector scaled by $\lambda$ by $o(1)$ uniformly in $h$, in addition to the arbitrarily small smoothing error.

At any fixed $(h,Q)$ the negative log probability of a drawn word's own output is a sum of independent row contributions. Each lies in $[0,J\log_2(1/\eta)]$. Its mean is the sum of the row output entropies. Hoeffding and a union bound over $O(n|\mathcal Q|+n)$ tests give a set of probability at least one half on which all these negative logs exceed $n(R(\lambda)-\epsilon)-O(\sqrt{n\log n})$, with arbitrarily small fixed $\epsilon>0$ from the parameter approximation. At any test an output fiber meeting this set has unconditional probability at most the corresponding negative power of two. Retain any point from the set, remove all its fibers in all tests, and repeat. Each selection removes at most the number of tests times this probability, so the list attains the claimed lower exponent. The identity guarantees distinct messages also in the absence of genuine collisions.

## The uniform numerical question

There is also a single profile within a factor of two of the exact rate at every width. Denote the rate furnished by fully fair bits in both row lengths by $R_{\rm fair}(\lambda)$. Then
```math
                   R_{\rm fair}(\lambda)\le R(\lambda)
                        \le 2R_{\rm fair}(\lambda).
```
For any additive row reading $f$ and independent Bernoulli bits with arbitrary parameters $p_i$, take independent copies $X,X'$. The additive difference at site $i$ has each of the values $+1,-1$ with probability $p_i(1-p_i)$. Couple *fair* bits $A_i,B_i$ by assigning those same probabilities to each of their off-diagonal outcomes and splitting the remaining mass equally between their diagonal outcomes. Take independent pairs across sites. Then $f(X)-f(X')$ has the same law as $f(A)-f(B)$, while each of $A,B$ separately is a fair product word. By conditioning on $X'$ and by subadditivity,
```math
        H(f(X))\le H(f(X)-f(X'))=H(f(A)-f(B))\le2H(f(U))
```
for an ordinary fair row $U$. This bound holds coordinatewise for every mixture in (1) and also for the identity. It proves the comparison.

In particular at $\lambda=1/k$ the uniform positive-rate question has a test with integers alone. For each reading including the identity, enumerate the nonempty ordinary $k$-bit fibers with sizes $b_y$. Put $D_k=\max_Q\prod_y b_y^{b_y}$. The fair-profile rate is exactly $1-(\log_2 D_k)/(k2^k)$. A positive lower bound on the optimized rate on unbounded widths is equivalent to the existence of one integer $t\ge2$ such that
```math
                         D_k^t\le 2^{(t-1)k2^k}
```
on unbounded widths. Indeed the logarithm recovers the fair entropy bound of $1/t$, and the factor-two comparison gives the converse after increasing $t$. Each $D_k$ uses only polynomial division on the finite list of signed factors and the ordinary integer fiber sizes.

The sequence has an actual limiting rate. Put $a_k=kR_{\rm fair}(1/k)$. Split a fair word of length $sk+b$, $0\le b<k$, into blocks at a minimizing reading for $k$. Shifted blocks have the same entropy and the final block has entropy at most $b$, so $a_{sk+b}\le s a_k+b$. The earlier factor is still in the larger finite list, or it is the identity. This gives $\lim_{k\to\infty}a_k/k=\inf_{k\ge2} a_k/k$. Equivalently $D_k^{1/(k2^k)}$ converges to its supremum, and is nondecreasing along divisibility chains. In exact integers one has $D_{sk}\ge D_k^{s2^{(s-1)k}}$.

The optimization has certified bounds from a finite linear program with an error independent of the row length. Restrict every Bernoulli parameter to $0,1/M,\ldots,1$ for an integer $M\ge2$, and write $R_M$ for the resulting value. Then
```math
              R_M(\lambda)\le R(\lambda)
                 \le R_M(\lambda)+h_2(1/(2M)),
```
where $h_2$ is binary entropy. Round each parameter to its nearest grid point and couple the bits by using the same independent uniforms before and after rounding. The difference at each site is a fixed sign times a Bernoulli bit of parameter at most $1/(2M)$. For any $Q$, the difference between the two full row readings is a function of these differences, so its entropy is at most $j h_2(1/(2M))$. The entropies of the two readings differ by at most this much since either is a function of the other and their difference. This includes the identity by taking a coordinate-vector difference. Mixing the bounds and using $\lambda((1-\rho)k+\rho(k+1))=1$ gives the assertion. The finite program chooses probability weights on the grid profiles, one distribution per row length, and maximizes a common lower bound for the resulting linear reading entropies. Its coefficients are entropies of explicitly enumerable rational distributions and admit certified approximations. Thus a single choice of mesh gives the same prescribed additive accuracy throughout the family.

For integer $k\ge2$, evaluate (1) at $\lambda=1/k$. There is just one row length with positive limiting weight. A uniform positive lower bound for these finite optimization values as $k$ grows is equivalent to the uniform positive Mahler-measure gap. Indeed the gap gives a positive fraction of dissociated sites at every width, hence at the fair parameters every row reading has entropy at least that fraction times $k$. Conversely normalize any nontorsion unit to a unit of no greater logarithmic measure, with minimal polynomial $P$ of exponent gcd one for which all $P(T^h)$ are irreducible. If $P$ occurs in the finite list, its ordinary $k$-site support bounds every $P$-coordinate entropy from above by the logarithm of that support. If it is absent, all $2^k$ sums are different at its roots. Thus a common lower rate $c$ forces $2^{ck}$ ordinary sums at each such normalized unit. The power-basis lattice count bounds the number by $\exp(k\ln M(P)+O_P(\log(2k)))$, forcing $\ln M(P)\ge c\ln2$. The argument also works with a fixed positive lower bound on any unbounded sequence of $k$. The finite optimization is explicit at each $k$; a positive bound independent of $k$ remains open. [Uniform selection and lattice count](how-long-a-second-binary-reading-must-be-to-distinguish-every-message.md) · [Normalization](counting-common-factors-with-one-prescribed-exponent-gcd.md#normalizing-the-source-and-keeping-every-stride)
