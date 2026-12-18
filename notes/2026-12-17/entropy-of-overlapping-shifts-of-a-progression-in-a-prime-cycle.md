# Entropy of overlapping shifts of a progression in a prime cycle

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have multiplicative order at least $`n`$. A progression of rank at most $`r`$ and volume at most $`V`$ is any translate of $`\{\sum_{i=1}^b a_iw_i:0\le a_i<L_i,\ a_i\in\mathbb Z\}`$ with $`b\le r`$, sides $`L_i\ge2`$ and $`\prod_i L_i\le V`$. Repeated representations are allowed. Write $`H`$ for Shannon entropy in nats.

**Theorem.** For integers $`k\ge2`$, $`r\ge1`$, set $`m=kr`$. There is an absolute constant $`C`$ such that, whenever

~~~math
C k^{4/3}r^2\big[\ln(2V)+r\ln(2kr)\big]\le N\le n,
~~~

one stride $`t`$, equal to one or a power of $`2,3`$ or $`5`$, has $`(m-1)t\le N`$ and the following property. For every such progression, every probability law on it, and independent copies $`X_1,\ldots,X_k`$ with that law,

~~~math
\mathbb E_E H\!\left(\sum_{i=1}^k x^{te_i}X_i\right)
 \ge \frac{m}{r}\left(1-\frac{\binom{m-r}{k}}{\binom{m}{k}}\right)H(X_1)
 \ge \frac{k}{2}H(X_1).
~~~

Here $`E=\{e_1<\cdots<e_k\}`$ is uniform among the $`k`$-subsets of $`\{0,\ldots,m-1\}`$, and entropy is evaluated at each fixed $`E`$. A binomial coefficient with top index smaller than $`k`$ is zero. With $`A=\{\sum_{i=0}^{n-1}\epsilon_i x^i:\epsilon_i\in\{0,1\}\}`$, $`Y=|A|`$ and $`g=(\ln Y)/n`$, this yields the all-prime estimate

~~~math
 |A\cap P|\ge Y^\eta,\quad V\le Y^a
 \quad\Longrightarrow\quad r\ge c_{\eta,a}g^{-1/2}.
~~~

The earlier full-injectivity theorem gave the power $`1/3`$ here. An average entropy estimate allows shifts within $`O_k(r)`$ consecutive positions of the chosen stride. [Full-injectivity theorem](one-stride-separating-small-progressions-in-the-original-prime-cycle.md)

## Entropy in a space of Laurent series

Let $`U\subset\mathbb F_p(T)`$ have dimension at most $`r`$ over $`\mathbb F_p`$. Choose a basis $`v_w`$ with distinct orders $`w`$ at $`T=0`$ and leading coefficient one. Such a basis exists by eliminating the leading coefficient on the successive subspaces of larger order. Denote the ordered indices by $`W`$. For a random $`Z\in U`$, write $`Z=\sum_{w\in W}a_wv_w`$ and put $`h_w=H(a_w\mid a_{w'},w'<w)`$. Then $`\sum_w h_w=H(Z)`$.

For independent copies $`Z_i`$ and a fixed exponent set $`E`$, write $`S=\sum_i T^{e_i}Z_i`$. At each $`s\in E+W`$, condition on all source coordinates with $`e_i+w<s`$. These coordinates determine every earlier Laurent coefficient of $`S`$. The coefficient at $`s`$ is then a known term plus the sum of the current coordinates with $`e_i+w=s`$. The current terms come from distinct sources, and they remain independent conditional on their respective earlier coordinates. Adding an independent random variable in a group preserves at least the entropy of either summand. Consequently the conditional entropy at $`s`$, given all earlier output coefficients at indices in $`E+W`$, is at least $`\max_{e_i+w=s} h_w`$. This also follows by conditioning on every other current source while retaining a single chosen coordinate. The entropy chain rule for these output coefficients gives

~~~math
 H(S)\ge\sum_{s\in E+W}\max_{e_i+w=s} h_w.
~~~

For $`m\ge\max(r,k)`$ and $`u>0`$, put $`W_u=\{w:h_w>u\}`$. The right side is $`\int_0^\infty|E+W_u|\,du`$. For each integer $`s`$ let $`j_s`$ count the possible shifts in $`\{0,\ldots,m-1\}\cap(s-W_u)`$. A random $`E`$ hits this set with probability $`f(j_s)=1-\binom{m-j_s}{k}/\binom{m}{k}`$. The increments of $`f`$ are nonnegative and decreasing by Pascal's identity. Hence $`f(j)\ge jf(r)/r`$ for $`0\le j\le r`$. Since $`\sum_s j_s=m|W_u|`$, integration gives $`\mathbb E_E H(S)\ge (m/r)f(r)H(Z)`$. The two-term inclusion-exclusion bound for a sample hitting an $`r`$-element set gives

~~~math
 \frac mr f(r)\ge k-\binom k2\frac{r-1}{m-1}.
~~~

This is at least $`k/2`$ for $`m=kr`$.

## One stride transfers all modular equalities

Set $`J=m-1`$, $`D=rJ`$ and $`L=\ln(r! k^r V)`$. For these parameters, the three-prime-power argument produces one $`t`$ with $`Jt\le N`$ such that no integer polynomial $`Q`$ of degree at most $`D`$ and log coefficient one-norm at most $`L`$, nonzero modulo $`p`$, vanishes at $`u=x^t`$ modulo $`p`$. The sufficient conditions from that proof are $`N\gg DL+JLD^{1/3}`$ and $`n\gg D\ln(2D)`$. Here $`D\le kr^2`$, $`J\le kr`$, $`L\ll\ln(2V)+r\ln(2kr)`$, and $`L\gg\ln(2D)`$. The stated budget implies both conditions with room for the strict resultant bounds. [Proof excluding all small polynomials at one stride](one-stride-separating-small-progressions-in-the-original-prime-cycle.md#three-prime-power-sequences-suffice)

Fix a progression with steps $`w=(w_1,\ldots,w_b)^{\mathsf T}`$, assign one integer coordinate vector $`z_y`$ to each distinct residue $`y`$ in it, and stack the following polynomial rows in a matrix $`M(T)`$. For every $`E`$ and every pair of tuples with $`\sum_i u^{e_i}y_i=\sum_i u^{e_i}y_i'`$, include $`\sum_i T^{e_i}(z_{y_i}-z_{y_i'})`$. The translation cancels and $`M(u)w=0`$. Every nonzero minor over $`\mathbb F_p(T)`$ has an integer determinant of degree at most $`D`$ and norm at most $`r! k^r V`$, since each entry in column $`j`$ has norm at most $`k(L_j-1)`$. By the choice of $`u`$, the rank is the same at $`u`$ and over $`\mathbb F_p(T)`$.

For every pair $`y\ne y'`$ the constant row $`z_y-z_{y'}`$ is nonzero on the kernel vector $`w`$ at $`u`$. Appending this row increases the specialized rank and therefore increases the generic rank. The generic kernel contains one vector $`v`$ on which all these finitely many rows are nonzero, since $`\mathbb F_p(T)`$ is infinite. Thus $`y\mapsto z_yv`$ is injective into the space spanned over $`\mathbb F_p`$ by the entries of $`v`$, of dimension at most $`r`$. Singletons satisfy the assertion directly. At each $`E`$ the generic weighted sum of the labels is a function of the weighted sum of residues, by all the rows included in $`M`$. Its entropy is therefore at most the original output entropy, and the input entropies agree by injectivity of the label map. Apply the Laurent-series estimate to these labels. The stride is uniform over all progressions and input laws.

## Rank at the original binary width

Fix positive $`\eta,a`$ and an integer $`b_0\ge1`$. More generally, suppose $`P`$ contains at least $`Y^\eta`$ points of a translate of $`b_0 A`$ and has volume $`V\le Y^a`$. Choose a fixed $`k`$ such that $`k\eta/2>2\lceil\log_2(kb_0+1)\rceil`$ and use the uniform law on these points. At any shifts through $`n`$ the weighted output lies in a translate of the set of words of width $`2n`$ and digits $`0,\ldots,k b_0`$. Splitting digits into binary planes and each plane into its two $`n`$-site words bounds the output size by $`Y^{2\lceil\log_2(kb_0+1)\rceil}`$. Its entropy upper bound contradicts the theorem if the budget holds at $`N=n`$.

It follows that $`n\ll_k r^2(\ln(2V)+r\ln(2kr))`$. If $`r\le g^{-1/2}`$, the unconditional $`g\gg(\ln\ln n/\ln n)^3`$ gives $`r\ln(2kr)=o(ng)`$ uniformly as $`n\to\infty`$. Also $`\ln(2V)\ll_a ng`$. This proves $`r\gg_{\eta,a,b_0} g^{-1/2}`$, after adjusting the constant for bounded $`n`$. Signed sums with bounded total multiplicity are included, since binary complementation makes $`-A`$ a translate of $`A`$. [Unconditional binary growth bound](../../research/lehmer-mahler-measure/three-fixed-block-constructions-for-every-prime-cycle.md#an-unconditional-product-at-logarithmic-width)

## A doubling consequence

For $`B\subseteq A`$ with $`|B|\ge Y^\eta`$ let $`K=|B+B|/|B|`$ and $`z=\ln(2K)`$. The rank estimate implies $`z\gg_\eta g^{-1/12}`$. The separate degree-preserving-stride estimate in this repository gives a stronger bound for $`K`$. Here the consequence follows directly from an estimate on the rank of a progression. [Stronger all-prime doubling estimate](additive-doubling-of-large-subsets-at-every-prime-by-a-degree-preserving-stride.md)

It suffices to consider $`g\to0`$ and $`z\le g^{-1/12}`$, since $`z\ge\ln2`$. Sanders's theorem supplies a proper symmetric coset progression in $`2B-2B`$ with rank $`O(z^6)`$ and size at least $`|B|\exp(-O(z^6\ln(2+z)))`$. Its containing set lies in a translate of $`4A`$, of size at most $`Y^3<p`$ for small $`g`$. The subgroup in the coset progression is therefore trivial, and properness identifies its volume with its size. The logarithmic loss $`O(z^6\ln(2+z))`$ is $`o(ng)`$ by the same unconditional growth bound. The progression thus has at least $`Y^{\eta/2}`$ points and volume at most $`Y^3`$. Apply the rank estimate with $`b_0=4`$ to get $`z^6\gg_\eta g^{-1/2}`$. [Sanders, Theorem 1.1](https://arxiv.org/pdf/1011.0107#page=1)
