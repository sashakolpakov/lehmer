# Which original subset sums give fully dissociated multipliers

At a prime $p$ put $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$. Suppose a multiplier $x$ of order at least $n$ has a signed binary collision among its first $a$ powers. Its signed collisions lift to one nontorsion algebraic unit $\alpha$ of degree $d<a$ and log Mahler measure $H$. For $z\in\mathbb F_p$ let full dissociation at width $m$ mean that all $2^m$ subset sums on $1,z,\ldots,z^{m-1}$ differ. Use any integer $m\ge2$ satisfying
```math
                  d\ln m+m\big(d\ln a+(a-1)H\big)<\ln p .               \tag{1}
```
This includes $m=a$ at every sufficiently large prime on the prescribed schedule. It also includes $m=\lfloor(\ln p)/(3(d\ln(2a)+aH))\rfloor$ there, since $d\le a$ and $a\ln\ln p=o(\ln p)$. [Prime-field lifting and source size](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md)

Take any $s\ge1$ of the original sites and choose a subset uniformly. The resulting residue $y$ gives full dissociation at width $m$ with probability at least $1-C/\sqrt{s}$ for an absolute constant $C$. This holds for each individual multiplier, simultaneously for every choice of the sites. In particular a dissociated original mask of size $s$ supplies at least $(1-C/\sqrt{s})2^s$ **distinct** fully dissociated multipliers inside its own set of subset sums.

For the entire original list, write $Y$ for the number of distinct subset sums. Among these $Y$ residues, at most $3^d$ can fail full dissociation at width $m$. Write $k=\lfloor a/d\rfloor$. Both the proportion among distinct residues and the probability under fair sampling of words are at most
```math
                   \left(3\int_0^1|\cos(\pi t)|^k\,dt\right)^d
                     \ \le\ (C/\sqrt k)^d .                             \tag{2}
```
Along any sequence with original weighted rank $o(a)$ we have $d=o(a)$. In fact only $Y^{o(1)}$ of the distinct original sums can fail the output test: (2) gives $Y\ge(\sqrt k/C)^d$ and hence $3^d\le Y^{O(1/\ln k)}$ when $k$ is large. The original number $Y$ of subset sums may still be subexponential. The uniform lower bound for that number is still open.

## Passing the root exclusions to the field

For a binary word $S$ put $v=\sum_{i\in S}\alpha^i$ and $y=\sum_{i\in S}x^i$. At each embedding one has $\max(1,|v|)\le a\max(1,|\alpha|)^{a-1}$, so any nonzero signed word $W$ of width $m$ with $W(v)\ne0$ has
```math
        |N_{\mathbb Q(\alpha)/\mathbb Q}(W(v))|
                   \le m^d a^{dm}\exp((a-1)mH)\lt p .
```
Hence any signed collision at $y$ would also hold at $v$. Two distinct original sums lift to distinct native values and conversely by signed transfer. A nonzero signed root $v$, after trimming the word at both ends, is an algebraic unit with $1/2<|\sigma v|<2$ at every embedding. This follows from leading-term dominance and its application to the reversed word.

Choose an embedding for which $|\sigma\alpha|>1$; such an embedding exists for every nontorsion unit by Kronecker's theorem. Every selected term then has magnitude at least one. At least $s/4$ lie in one quadrant. Project onto the line along its bisector so each such projection is at least $1/\sqrt2$, and condition on the remaining bits. The disk $|\sigma v|\le2$ forces the sum of these projections into one interval of length four. In any chain of strictly nested subsets at most six choices can lie in that interval. The family of such subsets is the union of at most six antichains, by assigning to each set the length of its longest ascending chain within the family. Sperner's bound gives conditional probability at most $6\binom{h}{\lfloor h/2\rfloor}2^{-h}\ll1/\sqrt s$, where $h\ge s/4$ is the number of bits in the quadrant. Outside the disk the value is nonzero and cannot satisfy any signed word. This proves the assertion for every mask.

## Counting the distinct exceptions in one number field

Use all embeddings of $K=\mathbb Q(\alpha)$, giving a nonreal pair two equal weights, and write $`\|v\|^2=d^{-1}\sum_\sigma|\sigma v|^2`$. Every nonzero algebraic integer has $`\|v\|\ge1`$ by its integral norm. Every unit with all absolute conjugates in $(1/2,2)$ has $`\|v\|^2\le17/8`$: the convex function $e^{2t}$ on $[-\ln2,\ln2]$ is bounded above by its endpoint chord, and the mean of $t=\ln|\sigma v|$ is zero. The two endpoint values are $1/4$ and $4$.

All possible native signed roots and zero therefore lie in a ball of diameter at most $2\sqrt{17/8}<3$. Reduction modulo $3\mathcal O_K$ is injective on this set, because the difference of two distinct congruent integers has norm in this Euclidean metric at least three. The residue ring has $3^d$ elements. This bounds the actual number of failing output residues independently of how many binary words represent them.

For (2), the additive group of $\mathbb Z[\alpha]$ is a lattice with basis $1,\alpha,\ldots,\alpha^{d-1}$. Multiplication by $\alpha$ is unimodular because $\alpha$ is a unit. Consequently every consecutive block of $d$ powers gives another integral basis. On its dual torus the absolute characteristic function of one fair binary block has the same Haar distribution as the product of $d$ independent copies of $|\cos(\pi t)|$ for uniform $t\in[0,1]$. Group the sites into $k$ full blocks. The remaining factors have modulus at most one. Fourier inversion followed by Hölder with $k$ equal exponents bounds **each** native atom by $(\int_0^1|\cos(\pi t)|^kdt)^d$. The one-dimensional integral is $O(1/\sqrt k)$ by Gaussian comparison near the endpoints. The support size $Y$ is at least the reciprocal of this maximum atom. Together with $3^d$ this proves both assertions of (2).

One may also sample each bit with probability $1/3$, the distribution proportional to $2^{-|S|}$ when the empty subset is counted. In the same block calculation replace $|\cos(\pi t)|$ by $|2/3+e^{2\pi it}/3|$. Its squared modulus is $1-(8/9)\sin^2(\pi t)$, giving the same $O(1/\sqrt{k})$ integral bound for the $`k`$th power. Removing the empty word by conditioning costs only the factor $1/(1-(2/3)^a)$.

For fair words a stronger exponent follows from the native largest-atom estimate. With $L=\ln(a/d)$ tending to infinity, its negative logarithm is at least $c d L^{3/2}/\sqrt{\ln L}$. The factor $3^d$ is absorbed by reducing $c$ for large $L$. This gives the same upper bound $\exp(-c' d L^{3/2}/\sqrt{\ln L})$ for the exceptional proportion of both fair words and distinct endpoints. [Largest binary atom at a nontorsion unit](../../research/lehmer-mahler-measure/logarithmic-width-and-the-largest-binary-atom-of-an-algebraic-unit.md)
