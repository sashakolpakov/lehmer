# Four-site rows in the sharp common subset-list bound

Let $C(n,L)$ be the largest size of one list of binary subsets of $0,\ldots,n-1$ giving distinct ordinary sums simultaneously at every nontorsion algebraic unit whose minimal polynomial has exponent gcd at least $L$. Exponent gcd means the gcd of the positive occupied exponents. For the entire interval $1/4\le\lambda\le1/2$,
```math
       \lim_{n\to\infty} n^{-1}\log_2 C(n,\lceil\lambda n\rceil)
                   =\tfrac34+\tfrac\lambda2.
```
In particular the sharp rate at $L=\lceil n/4\rceil$ is $7/8$. The upper bound holds on any growing number of distinct permitted strides within $o(n)$ of $\lambda n$ and at least $\lceil n/4\rceil$, when $\lambda<1/2$. For at most $K$ permitted strides in this window with $K$ fixed, a common list has rate at least
```math
             \tfrac34+\tfrac\lambda2+\frac{1-2\lambda}{128K^2}.
```
The proof extends the three-site argument by compensating for arbitrary biases in the four marginal bits. [Three-site theorem and conditional pinning estimate](the-exact-common-subset-list-rate-when-the-exponent-gcd-is-unknown.md)

## The complete ambiguity count on four sites

At native minimal polynomial $Q(T^h)$ the residue classes modulo $h$ are independent readings at a root of $Q$, by degree over the field of the $`h`$th power. For $h\ge\lceil n/4\rceil$ every row has at most four sites. The two quadratic factors producing nontorsion collisions are $T^2\pm T-1$. Indeed every root of a nonzero signed word, after initial zero sites are removed, is of modulus less than two by domination at its leading site. Both conjugates of a quadratic unit factor have this bound. A quadratic with constant term $+1$ has either only torsion roots when its integral trace is between $-2$ and $2$, or a root of modulus greater than two. With constant term $-1$, the bound leaves only absolute trace one for a nontorsion factor.

Let $f_+,f_-$ denote the readings at $\phi=(1+\sqrt5)/2$ and $-\phi$. On four sites a signed difference divisible by $T^2-T-1$ is a monomial times $\pm(T^2-T-1)$. A multiple involving both terms of a linear quotient must, up to an overall sign, be its product with $T+1$ or $T-1$, since the quotient's nonzero end coefficients are units. The products have a coefficient of magnitude two. Substitution $T\mapsto -T$ proves the same for the other quadratic. For the positive root the ambiguous triples in low-to-high order are $110$ and $001$. For the negative root they are $100$ and $011$. In either of these two sets the possible two-site suffixes and prefixes are disjoint. Hence, for either reading in a four-site word, at most one of the two consecutive triples is ambiguous. Every ambiguous fiber has two members and every other fiber has one.

Consequently on $j=3,4$ sites, for any word $v$, the mean over both quadratic readings of the log fiber size at $v$ is
```math
               \tfrac12\sum_{i=0}^{j-3}\mathbf1_{v_i\ne v_{i+2}}.
```
At each triple with unequal endpoints exactly one of the two readings gives ambiguity, regardless of the middle bit. If the candidate has degree at least three, the only possible collision on four sites comes from a signed cubic and the difference must be that cubic up to sign. Its support has at least three sites. Under independent fair bits the probability of a double fiber is therefore at most $1/4$.

For a stride $h$ put $`k_h=(n-2h)_+`$, the number of triples across its rows, and $`a_h=(n-3h)_+`$, the number of four-site rows. Under a uniform word each quadratic reading has expected log fiber size $k_h/4$. Every other reading has expected log fiber size at most $a_h/4$. In each case the log fiber size is a sum over independent rows of variables in $[0,1]$. There are $O(n)$ readings to check, since only finitely many irreducible factors occur in four-site signed words. Hoeffding and a union bound put at least half the words in the set where every log fiber size is at most $k_L/4+O(\sqrt{n\log n})$. Greedily retaining a word and removing all members of its fibers at all readings proves the lower rate.

## A four-bit entropy inequality

For any row law $X$ on $j=3,4$ bits let $\sigma_i=2X_i-1$ and $m_i=\mathbb E\sigma_i$. In bits, one has
```math
  \tfrac12\big(H(f_+X)+H(f_-X)\big)
     \le j-\frac{j-2}{4}
           +\tfrac14\sum_{i=0}^{j-3}\mathop{\mathrm{Cov}}(\sigma_i,\sigma_{i+2}).       \tag{1}
```
Let $U$ be a fair uniform row and $D_2$ relative entropy in bits. For either $f$, cross entropy against $fU$ gives the identity
```math
      H(fX)=j-\mathbb E\log_2|f^{-1}(fX)|-D_2(fX\Vert fU).
```
The expected log fiber size averaged over the two readings is $(j-2)/4-\sum_i\mathbb E(\sigma_i\sigma_{i+2})/4$. It suffices to bound the averaged relative entropy from below by $\sum_i m_i m_{i+2}/4$.

In the basis $1,\phi$ the two measurement matrices on four sites are $A$ and $AS$, where
```math
           A=\begin{pmatrix}1&0&1&1\\0&1&1&2\end{pmatrix},
           \qquad S=\mathop{\mathrm{diag}}(1,-1,1,-1).
```
On three sites delete the last column. For either measurement, let $\Pi$ be orthogonal projection onto its row space. For any vector $v$ in that space, $v\cdot\sigma$ is a function of the reading. The variational relative entropy bound, testing that function, gives
```math
  (\ln2)D_2(fX\Vert fU)
        \ge v\cdot m-\sum_i\ln\cosh(v_i)
        \ge v\cdot m-\|v\|^2/2.
```
Taking $v=\Pi m$ gives $`D_2\ge \|\Pi m\|^2/(2\ln2)`$.

For $A$, the inverse of $AA^{\mathsf T}$ has rows $(2/3,-1/3)$ and $(-1/3,1/3)$. Averaging $A^{\mathsf T}(AA^{\mathsf T})^{-1}A$ with its conjugate by $S$ cancels entries between even and odd positions. On the even coordinates $(0,2)$ and odd coordinates $(1,3)$ the two diagonal blocks are respectively
```math
     \begin{pmatrix}2/3&1/3\\1/3&1/3\end{pmatrix},\qquad
     \begin{pmatrix}1/3&1/3\\1/3&2/3\end{pmatrix}.
```
Each block evaluated on $(a,b)$ is at least $ab/2$, since subtracting $ab/2$ leaves a positive definite quadratic form. Thus if $u=m_0m_2+m_1m_3\ge0$, the averaged divergence is at least $u/(4\ln2)\ge u/4$. For $u<0$ nonnegativity suffices. For three columns the same lower bound holds with $m_3=0$. Indeed removing a column decreases $AA^{\mathsf T}$ and increases its inverse in the positive semidefinite order, with rank two preserved. This proves (1).

For completeness take a uniform word on an injective list and reveal a uniformly random number of uniformly sampled site values, with replacement. If the number is uniform in $0,\ldots,T-1$ and $W$ is the observation record, then $I(X;W)\le T$ and $\sum_{i,j}I(X_i;X_j\mid W)\le n^2/T$ by telescoping conditional entropies. For $s\to\infty$ distinct permitted strides in the stated window and $\lambda<1/2$, the pairs $(i,i+2h)$, $0\le i<k_h$, are all distinct and number $((1-2\lambda)+o(1))ns$. Taking $T=\lceil n/\sqrt{s}\rceil$ shows that their mean conditional mutual information tends to zero. Pinsker and Cauchy–Schwarz then make the mean absolute conditional covariance tend to zero, since centered signs are bounded and the difference of their joint product moment from the independent product is at most twice total variation. Both substituted golden quadratics are irreducible at every stride, as proved in the three-site note. Their entire readings are therefore injective on the list. Applying (1) conditional on $W$, adding over rows, bounding one- and two-site outputs by their bit counts, and averaging over the strides gives
```math
   \log_2|\mathcal C|-T\le H(X\mid W)
             \le n-\frac1{4s}\sum_h k_h+o(n).
```
This proves the converse. At $\lambda=1/2$ every row is already injective.

## The strict gain for finitely many strides

Use $r=\lfloor\min_h k_h/(2K)\rfloor$ endpoint pairs from each permitted stride so that all chosen pairs form one matching $M$. At each stride its $k_h$ pairs already form a matching since $h\ge n/4$. Each previously chosen pair forbids at most two of the next stride's pairs. There are initially at least $2Kr$ pairs there, so greedy selection succeeds. On each chosen pair take fair marginals and equality probability $(1+\epsilon)/2$, independently over pairs, with every remaining site fair and independent. Relative to independent fair bits, the entropy cost of each pair is at most $\epsilon^2$ bits, by the positive even power series for $1-h_2((1-\epsilon)/2)$ whose coefficients sum to one.

All selected distances are $(2\lambda+o(1))n$. In a triple of a permitted stride, each middle-to-end distance is $(\lambda+o(1))n$, so for sufficiently large $n$ the middle site never belongs to the same independent block as either endpoint. Thus the probability of ambiguity for a fixed golden reading is $(1-\epsilon)/4$ on a selected endpoint pair, and $1/4$ otherwise. The expected full log fiber size is $k_h/4-\epsilon r/4$.

For a cubic reading the density of the law on a four-site row is at most $(1+\epsilon)^2$ times the uniform density, since at most two selected edges have both ends in the row. Thus its expected full log fiber size is at most $a_h(1+\epsilon)^2/4$. One has $a_h\le k_h/2$ for $h\ge n/4$, and $(1+\epsilon)^2\le2(1-\epsilon)$ for $0\le\epsilon\le1/8$. This bounds the cubic expectation also by $k_h/4-\epsilon r/4$.

Changing one independent block changes the total log fiber size at a given reading by at most two, since it touches at most two rows. Its variance is $O(n)$ by the bounded-differences variance bound. The negative log probability of the word is a sum of independent bounded variables, also of variance $O(n)$ for $\epsilon=1/(8K)$. With probability tending to one this negative log probability is at least $n-|M|\epsilon^2-o(n)$ and all the finitely many log fiber sizes are at most $\max_h k_h/4-\epsilon r/4+o(n)$. For example take error $n^{2/3}$ in each case. The first bound gives at least $2^{n-|M|\epsilon^2-o(n)}$ available words. Greedy packing on these words now gains at least $r(\epsilon/4-K\epsilon^2)-o(n)$ bits over the unbiased exponent. Since $r/n\to(1-2\lambda)/(2K)$, the claimed finite-stride improvement follows.
