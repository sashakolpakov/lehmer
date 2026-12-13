# Two multipliers with matching short Fourier spectra and different global growth

Let $`S_n(x)`$ be the set of ordinary binary subset sums of $`1,x,\ldots,x^{n-1}`$ at an $`n`$-bit prime $`p`$, with $`n=\lceil\log_2p\rceil`$. The block of length $`m`$ has one phase vector for each additive character,
```math
 z_x(s)=p^{-1}s(1,x,\ldots,x^{m-1})\pmod{\mathbb Z^m},
                    \qquad s\in\mathbb F_p .
```
Write $`\tau`$ for Lehmer's degree-ten Salem number. For any prescribed integer schedule $`\lceil\ln n\rceil\le m=o(n)`$, a positive proportion of primes in each sufficiently large width dyad admit two multipliers $`x,y`$ of order greater than $`p^{1/3}`$ for which
```math
 \ln |S_n(x)|=n\ln\tau+o(n),\qquad
 |S_n(y)|\ge p/n^2 .
 \tag{1}
```
At the same primes there is a permutation $`\sigma`$ of **all** $`p`$ frequencies with
```math
       \max_s\|z_x(s)-z_y(\sigma(s))\|_{\mathbb T^m,2}
                   \le C\sqrt m\,p^{-1/m}.                              \tag{2}
```
The constant $`C`$ is absolute. The coordinates can be restricted to any subblock without changing the permutation. For a translated entire block the frequencies can be reindexed by the corresponding power of the multiplier. A single permutation for all translated blocks is a stronger requirement.

For any fixed $`A>0`$, choose $`m=\lfloor c n/\ln n\rfloor`$ with $`0<c<\ln2/(A+1/2)`$. The right side of (2) is then $`o(n^{-A})`$. Thus even at this width every character can be paired to make its entire phase vector agree to inverse-polynomial precision, while the two full support exponents in base $`p`$ tend to $`\log_2\tau`$ and $`1`$. At $`m=\lceil\ln n\rceil`$ the agreement is finer still, of order $`\sqrt m \exp[-(\ln p)/m]`$. This is the order of the best possible **covering radius** for $`p`$ points of the $`m`$-torus by the ball-volume bound. For the two phase sets the proof gives separate coverings at that radius and then couples them.

Each of the two marks obeys the same leading formula for the count of small Laplacian eigenvalues in thin annuli. Specifically, put $`G_x(s)=\pi^{-1}\sqrt{-\ln\prod_{j<m}\cos^2(\pi s x^j/p)}`$. For outer radius $`v=o(1)`$ and inner radius $`0\le u<v`$, with $`\rho=C\sqrt m\,p^{-1/m}=o(\min(v/m,v-u))`$, each count of $`u<G\le v`$ is $`(1+o(1))p\kappa_m(v^m-u^m)`$, where $`\kappa_m`$ is the volume of the unit Euclidean ball in dimension $`m`$. The proof of the annular estimate uses only the covering bound and applies to these schedules. A relation lattice with an internal gap between successive minima gives a corresponding estimate on a lower-dimensional section. For instance, at $`m=\lceil\ln n\rceil`$ take $`v=1/m`$ and relative thickness $`1/m^2`$. [Annular estimate and the Laplacian](one-binary-word-list-for-the-laplacian-of-every-short-block.md#an-annular-count-at-almost-every-multiplier) · [Annuli on the section cut out by short relations](counting-binary-fourier-shells-across-a-gap-in-the-dual-minima.md)

## Constructing the slower mark

The construction works with any fixed nontorsion algebraic unit $`\alpha`$ of log Mahler measure $`H<\ln2`$, giving $`\ln |S_n(x)|\le nH+o_\alpha(n)`$. Write $`P`$ for its minimal polynomial and $`d=\deg P`$. Use the primes $`2m<b\le8m`$ as candidate strides. Their product has logarithm $`(6+o(1))m`$ by the prime number theorem. All have $`b=o(n)`$ and $`b>m`$. For each such $`b`$ the polynomial $`P(T^b)`$ is irreducible for large $`n`$. Indeed in $`K=\mathbb Q(\alpha)`$ a $`b`$th root of $`\alpha`$ which belongs to $`K`$ is a unit. The nonzero vector of $`\alpha`$ in the free part of the unit group can be divisible by only finitely many primes $`b`$. If $`\gamma^b=\alpha`$ and the extension over $`K`$ had degree $`e<b`$, taking its norm would make $`\alpha^e`$ a $`b`$th power in $`K`$. Since $`(e,b)=1`$, this would make $`\alpha`$ a $`b`$th power in $`K`$. Thus $`\gamma`$ has degree $`db`$ over the rationals. [Earlier radical construction](../2026-12-12/how-many-short-block-tests-detect-a-hidden-radical-at-one-prime.md#constructing-the-comparison)

A fixed positive proportion of dyadic primes split completely in the splitting field of $`P`$ by Chebotarev. Exclude primes for which all the candidate strides divide $`p-1`$. The number of integers $`p-1`$ divisible by their product is $`O(1+2^n e^{-5m})=o(2^n/n)`$. Also discard primes where a root of $`P`$ could have order at most $`2^{n/3}`$. Each divides a nonzero norm of $`\alpha^j-1`$ with $`j\le2^{n/3}`$. Their summed logarithms are $`O_\alpha(2^{2n/3})`$, so this costs $`o(2^n/n)`$ primes. For any remaining prime reduce $`\alpha`$ to a root and take its unique $`b`$th root $`x`$ in the prime field using a surviving $`b`$ coprime to $`p-1`$. It still has order greater than $`p^{1/3}`$.

Regroup the $`n`$ sites by their exponent modulo $`b`$. Each of the $`b`$ lanes is an ordinary word in $`\alpha`$ multiplied by a fixed power of $`\gamma`$. In a lane of length $`t`$ the number of distinct **signed** values is at most $`\exp[tH+O_\alpha(\ln(2+t))]`$. Indeed each embedding coordinate has magnitude at most $`t\max(1,|\alpha_i|)^{t-1}`$, and the fixed lattice of algebraic integers has bounded point count per unit box in the real embedding space. Taking complex pairs with two real coordinates gives the stated volume bound. Hence the number of signed values at $`\gamma`$ is at most $`\exp[nH+O_\alpha(b\ln(2+n/b))]=\exp[nH+o_\alpha(n)]`$. This proves the upper bound also at its reduction.

For the matching lower bound at $`\tau`$, modular reduction preserves every native binary equality and inequality on these $`n`$ sites after one more negligible exclusion. For each candidate $`b`$ choose one polynomial for every nonzero native signed value. The logarithmic absolute norm of such a value is at most $`db\ln n+nH`$, since all conjugates of $`\gamma`$ contribute total positive log modulus $`H`$. The primes dividing any of these nonzero norms therefore cost $`\exp[nH+o_\alpha(n)]=o(2^n/n)`$ in all. A spurious signed zero would have appeared on this list. At the real number $`1<\tau<2`$ the sorted native binary sums on $`t`$ sites have consecutive gaps at most one. When the translate by the next power is adjoined, the gap between the two spans is at most $`\tau^t-\sum_{j<t}\tau^j\le1`$. Their total span is $`\gg_\tau\tau^t`$. Thus the number of native values in each lane is $`\gg_\tau\tau^t`$. The powers $`1,\gamma,\ldots,\gamma^{b-1}`$ are independent over $`K`$, so the lane counts multiply. Their logarithm is at least $`n\ln\tau-O_\tau(b)`$. This gives (1) for the slow mark since $`H=\ln\tau`$. [Native counts at the Salem number and at radicals](../2026-12-12/how-much-ordinary-growth-the-ranks-at-all-dyadic-widths-can-explain.md#identical-local-ranks-and-different-rates-at-the-same-prime)

## Excluding short integer relations at the same primes

Put $`R=c_0\sqrt m\,2^{n/m}`$ with $`c_0>0`$ a small absolute constant. If $`w\in\mathbb Z^m`$ is nonzero of norm at most $`R`$, its polynomial $`W(T)=\sum_{j<m}w_jT^j`$ cannot vanish at any of the $`\gamma`$ above since $`m<db`$. Its absolute norm there has logarithm at most
```math
                      db\ln(\sqrt m\,R)+mH .
```
Indeed $`\sum_j|w_j|\le\sqrt m R`$ and one takes the product over the conjugates of $`\gamma`$. This is at most polynomial in $`n`$ for fixed $`\alpha`$, uniformly in the schedule and candidate $`b`$. A prime which makes $`W(x)=0`$ divides this nonzero integer norm. The number of possible vectors is at most $`\kappa_m(R+\sqrt m/2)^m\le 2^n(C_0c_0)^m`$ for large $`n`$, since $`2^{n/m}\to\infty`$. Each norm costs at most $`O_\alpha(n^2)`$ dyadic prime divisors, a loose bound. There are at most $`n`$ candidate strides for large $`n`$. By taking $`C_0c_0<e^{-5}`$, the logarithmic lower bound on $`m`$ makes the total $`o(2^n/n)`$. Positive dyadic density therefore survives all exclusions. For these primes the shortest nonzero relation at $`x`$ has length greater than $`R`$.

For comparison, at any one dyadic prime, the proportion of potential fast multipliers $`y`$ with any such short relation is $`o(1)`$. Each nonzero $`W`$ has at most $`m-1`$ roots there since $`R<p`$. Also the mean over $`y\ne0`$ of the collision probability for two independent fair binary words on the **full** $`n`$ sites is at most $`2^{-n}+(n-1)/(p-1)`$. For two different words their difference is a nonzero polynomial of degree below $`n`$, and identical words have probability $`2^{-n}`$. Hence outside an $`O(1/n)`$ fraction of marks the collision probability is at most $`n^2/p`$, giving $`|S_n(y)|\ge p/n^2`$. Multipliers of order at most $`p^{1/3}`$ number $`O(p^{2/3})`$ by summing root bounds for $`T^j-1`$. Some $`y`$ meets all three requirements.

## A matching of all Fourier characters

For either multiplier the lattice $`\mathbb Z^m+\mathbb Z z_x(1)`$ has shortest dual vector longer than $`R`$, so has Euclidean covering radius at most $`C\sqrt m\,p^{-1/m}`$ by transference. Its $`p`$ cells in the torus have Haar volume $`1/p`$ each. Form the intersection matrix of the cells of the two phase sets. Multiplying every entry by $`p`$ gives a doubly stochastic matrix. Hall's theorem supplies a perfect matching of its positive entries: any $`k`$ rows carry total weight $`k`$, requiring at least $`k`$ columns. For every paired set of cells a point in their intersection is within $`\rho`$ of both centers. This proves (2). The matching is a permutation of character labels and need not respect addition or multiplication by the block shift. [Covering-radius transference bound](https://arxiv.org/abs/1907.09020)

## At a constant multiple of the width every matching breaks down

For the same pair of multipliers, fix $`0<\eta<(\ln2-H)/4`$. There exist constants $`C_{\alpha,\eta}`$ and $`r_\eta>0`$ (the latter may also depend on $`H`$) such that for every $`C_{\alpha,\eta}m\le w\le n`$ and **every** permutation $`\pi_0`$ of the frequencies,
```math
 \#\left\{s:\frac{1}{\sqrt w}
  \|z_{x,w}(s)-z_{y,w}(\pi_0(s))\|_{\mathbb T^w,2}>r_\eta\right\}
                       \ge \tfrac12 p\,e^{-(H+\eta)w}.                  \tag{3}
```
Here the second subscript specifies the width. At $`w=n`$ the right side can be sharpened to $`p\exp[-Hn-o_\alpha(n)]`$. Thus some joint phase discrepancy of fixed size per digit becomes unavoidable already within a constant factor of the original block length. The count in (3) is over individual trajectories of a single starting character.

For the proof let $`J_z(w)`$ denote the collision probability of a fair $`w`$-bit sum at $`z`$. For $`0<\epsilon<1`$ regularize each squared Fourier factor by $`f_\epsilon(t)=\epsilon+(1-\epsilon)\cos^2(\pi t)`$. Its product averaged over frequencies lies between $`J_z(w)`$ and $`(1+\epsilon)^w J_z(w)`$. Indeed, deleting a position increases collision probability by at most a factor two. For the inclusion of that bit, the sum law is an equal mixture of a law and its translate, whose squared norm is at least half the old squared norm by positivity. Expanding the regularized product amounts to deleting each position independently with probability $`\epsilon`$.

The function $`\ln f_\epsilon`$ has Lipschitz constant $`L_\epsilon=\pi(1-\epsilon)/\sqrt\epsilon`$, by differentiation. On pairs whose root mean square phase discrepancy is at most $`r`$, the product of the fair squared factors at $`x`$ is at most $`e^{wL_\epsilon r}`$ times the regularized product at $`y`$. Bound the fair product on the remaining characters by one. This gives, for every permutation, the finite inequality
```math
 \frac{\#\{\text{pairs of discrepancy above }r\}}p
       \ge J_x(w)-\exp[w(L_\epsilon r+\ln(1+\epsilon))]\,J_y(w).
 \tag{4}
```
The lane count on the slower side gives $`J_x(w)\ge |S_w(x)|^{-1}\ge\exp[-Hw-O_\alpha(b\ln(2+w/b))]`$. On the faster side deleting the last $`n-w`$ positions gives $`J_y(w)\le2^{n-w}J_y(n)\le 2n^2\,2^{-w}`$. Since $`b\le8m`$ and $`m\ge\ln n`$, choose $`C_{\alpha,\eta}`$ so the slow error and the fast logarithmic prefactor are each at most $`\eta w`$. Now choose $`\epsilon`$ and then $`r_\eta>0`$ so $`L_\epsilon r_\eta+\ln(1+\epsilon)<\ln2-H-3\eta`$. In (4) the second term is then at most $`e^{-(H+2\eta)w}`$. This proves (3). At full width the lane error divided by $`n`$ tends to zero, yielding the refinement.

If Lehmer fails, repeat the construction for fixed units with $`H`$ tending to zero, taking arbitrarily large surviving primes for each unit in succession. The two support exponents then tend to zero and $`\ln2`$ per digit while (2) and the annular asymptotics persist on their stated scales. This last zero-rate comparison is conditional. The unconditional pair in (1) already shows why separate eigenvalue counts in short blocks lose information: the full collision probability is a product averaged over the **same** frequency trajectory across all blocks. An independent matching of frequencies in each translated block loses that trajectory.

## A bipartite graph for a uniform positive collision exponent

There is a finite graph criterion at the full width which keeps the order of the digits. Its two vertex sets are the additive characters $`s,t\in\mathbb F_p`$. The left character runs through the powers of $`x`$, the right through the powers of $`2`$. Write
```math
 K_x(s,t)=\frac1n\sum_{j=0}^{n-1}
        \cos^2(\pi s x^j/p)\sin^2(\pi t 2^j/p).
```
Join $`s`$ to $`t`$ if $`K_x(s,t)\le1/2-\delta`$, for a fixed $`0<\delta<1/2`$. For any family of marks with $`n\to\infty`$, the following are equivalent, with uniform positive constants allowed to change:

- The collision probabilities satisfy $`J_x(n)\le e^{-hn}`$ for some $`h>0`$.
- For some $`\delta,\kappa>0`$ the graph admits a matching leaving at most $`p e^{-\kappa n}`$ left vertices unmatched.
- For some $`\delta,\kappa>0`$ its edge density is at least $`1-e^{-\kappa n}`$.

From the last condition even a translation $`t=s+t_0`$ covers all but $`p e^{-\kappa n}`$ vertices by edges, for at least one $`t_0`$, by averaging. These assertions hold eventually along the family.

For a matching missing $`M`$ vertices there is an explicit bound
```math
                        J_x(n)\le M/p+2e^{-\delta^2 n/2}.                \tag{5}
```
Use $`f_\epsilon`$ from (4), with $`\epsilon=1-\delta`$. Put $`a=\sin^2(\pi s x^j/p)`$ and $`b=\sin^2(\pi t2^j/p)`$. The excess of $`\ln(1-(1-\epsilon)a)`$ over $`\ln(1-(1-\epsilon)b)`$ is at most $`(1-\epsilon)(b-a)_+/\epsilon\le (1-\epsilon)b(1-a)/\epsilon`$. Thus on matched pairs the product at $`x`$ is bounded by the regularized product at $`2`$ times $`\exp[n\delta(1/2-\delta)/(1-\delta)]`$. The map from binary strings to ordinary integers at $`2`$ gives at most two preimages per residue because $`p\le 2^n<2p`$. Hence $`J_2(n)\le2^{1-n}`$. Averaging the regularized product at $`2`$ costs at most another factor $`(1+\epsilon)^n`$ as above. The exponential rate of this combined upper bound is at most
```math
       \ln(1-\delta/2)+\frac{\delta(1/2-\delta)}{1-\delta}
           \le -\frac{\delta^2}{2(1-\delta)}
           \le -\frac{\delta^2}{2}.
```
The unmatched left vertices contribute at most $`M/p`$. This proves (5).

Conversely assume $`J_x(n)\le e^{-hn}`$. Choose $`0<\epsilon_0<1/2`$ small enough that $`\ln(1+\epsilon_0)\le h/4`$ and put $`\theta=\min(1/4,h/(4\ln(1/\epsilon_0)))`$. The fraction of $`s`$ with $`A(s)=n^{-1}\sum_j\sin^2(\pi s x^j/p)\le\theta`$ is at most $`e^{-hn/2}`$. Indeed, by concavity $`\ln(1-(1-\epsilon_0)a)\ge a\ln\epsilon_0`$, so on these characters the regularized product is at least $`e^{-hn/4}`$, whereas its average is at most $`e^{-3hn/4}`$.

For every remaining $`s`$ replace $`t/p`$ temporarily by a uniform real phase $`U\in[0,1)`$. The conditional mean of the kernel is $`(1-A(s))/2\le1/2-\theta/2`$. Its upper tail at a fixed distance from that mean is exponentially small in $`n`$, uniformly in the fixed weights $`1-a_j\in[0,1]`$. To see this, truncate $`U`$ to its first $`n`$ independent fair binary digits. The uniform change in the kernel is at most $`(\pi/n)2^{-n}\sum_{j<n}2^j\le\pi/n`$. Changing digit $`i`$, numbered starting with one, affects only terms $`j<i`$ and changes their sum after normalization by at most $`(\pi/n)\sum_{j<i}2^{j-i}\le\pi/n`$. The bounded differences inequality gives an upper tail $`\exp(-c\theta^2 n)`$ at distance $`\theta/8`$. Coupling $`U`$ to the uniform residue $`\lfloor pU\rfloor`$ introduces a further change at most $`\pi 2^n/(np)\le2\pi/n`$. Hence with $`\delta=\theta/4`$ the fraction of missing edges is $`\exp(-\Omega_h(n))`$. This proves the converse.

Uniformly over all sufficiently large primes and multipliers of order above $`2n^2`$, the matching property would give a positive subset-sum exponent directly by (5). Conversely the all-mask implication of a uniform Mahler gap gives the positive collision exponent and hence these matchings. The missing result is the uniform matching bound for the graphs just defined. Short-block annular counts such as those in (2) do not control their missing vertices. [Finite-field implications and order cutoff](../2026-12-12/multiplying-independent-short-word-lists-at-every-prime.md#the-missing-uniform-exponent)

## Fixing the threshold and reducing to one character sum

In fact one may fix $`\delta=1/8`$ in the graph criterion, independently of the desired positive exponent. Let $`b_0`$ be the largest number of sites among the $`n`$ powers with all binary subset sums distinct. For every $`0<q<1`$,
```math
 \frac1p\#\left\{s:\frac1n\sum_{j\lt n}\cos(2\pi s x^j/p)\ge q\right\}
                  \le \exp(-b_0q^2/4).                                  \tag{6}
```
To prove this, take a dissociated set of $`b_0`$ positions. Its $`2n-1`$ translates by shifts from $`1-n`$ to $`n-1`$, intersected with $`[0,n)`$, cover each original position exactly $`b_0`$ times. Each intersection is still dissociated since a shift scales the steps by a nonzero residue. On any such set $`T`$, the mean of $`\exp[\lambda\sum_{j\in T}\cos(2\pi s x^j/p)]`$ is at most $`(\cosh\lambda)^{|T|}`$ for $`\lambda>0`$. Convexity bounds each exponential by $`\cosh\lambda+\sinh\lambda\cos(2\pi s x^j/p)`$. On expanding the product, every nonconstant term averages to zero by dissociation. Hölder's inequality for the $`2n-1`$ sets gives
```math
 \mathbb E_s\exp\!\left[\frac{\lambda b_0}{2n-1}
                    \sum_{j\lt n}\cos(2\pi s x^j/p)\right]
       \le(\cosh\lambda)^{nb_0/(2n-1)} .
```
Use $`\ln\cosh\lambda\le\lambda^2/2`$ and take $`\lambda=q`$. In particular $`A(s)\ge3/8`$ except on a fraction $`e^{-b_0/64}`$. For these good rows the conditional mean of $`K_x`$ is at most $`5/16`$, so the preceding bounded differences proof bounds the fraction of missing edges at the fixed threshold $`3/8`$ by
```math
                   e^{-b_0/64}+O(e^{-c n}).                             \tag{7}
```
A positive full support exponent implies $`b_0\gg n`$, with the constant depending on that exponent. Indeed the family of lexicographically first binary representatives shatters only dissociated sets: of two equal-sum patterns on the tested coordinates, the lexicographically later one could always be replaced if it occurred in a representative. The Sauer bound therefore gives $`|S_n(x)|\le\sum_{j\le b_0}\binom nj`$. This proves the strengthening to fixed $`\delta`$. In the unconditional regime the previously established rank and degree estimates give $`b_0\gg n/F(n)`$ for marks of order $`>2n^2`$: if $`b_0/n`$ is small, the native source has degree at most $`3b_0`$ and positive log measure $`O(b_0/n)`$, while the degree-dependent Mahler bound is $`\gg 1/F(n)`$. Thus the graph already has a matching missing a fraction at most $`O(\exp[-c n/F(n)])`$ at every such mark. [Binary rank and the compression bound](../../solved-conjectures/research/lehmer-mahler-measure/how-binary-dissociation-controls-the-size-of-every-wider-digit-box.md#counting-the-binary-faces-of-a-representative-family) · [Small rank and the native source](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#a-lattice-cutoff-from-the-measured-rank)

There is also a one-variable version with no matching to find. A uniform positive exponent for $`|S_n(x)|`$ on a family of marks is equivalent to an exponential upper bound $`e^{-c n}`$ on the fraction of frequencies with $`\sum_{j<n}\cos(2\pi s x^j/p)\ge n/2`$. Necessity is (6) and the Sauer bound. For sufficiency, on the complement one has $`A(s)>1/4`$, so the fair squared Fourier product is at most $`e^{-n/4}`$ by $`1-u\le e^{-u}`$. Averaging and using $`|S_n(x)|\ge 1/J_x(n)`$ proves the assertion. At every eligible mark (6) gives a fraction at most $`\exp[-c n/F(n)]`$ unconditionally. Replacing this exponent by $`-c n`$ uniformly is the remaining finite cyclic group problem.
