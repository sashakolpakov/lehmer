# Sieving divisors of ordinary binary words in two independent blocks

Let $\beta$ be a fixed algebraic unit of infinite order, $K=\mathbb Q(\beta)$, and $H=\log M(\beta)$. Let $A_n$ be the distinct sums of subsets of $1,\beta,\ldots,\beta^{n-1}$, including zero. Write $h(\beta)=\inf_{n\ge1}n^{-1}\log |A_n|$. This is the limiting growth rate by submultiplicativity. For $`A=A_n\setminus\{0\}`$ let $P_n$ be the largest number of ordered pairs in $A^2$ at a single product. For finite symmetric sets $D$ of nonidentity multipliers let $\rho_D$ be the largest eigenvalue of the uniform multiplication walk killed on leaving $A$. Put $Q_n=\sup_D |D|\rho_D^2$. All logarithms are natural.

If $h(\beta)=H$, then
```math
 H\log 2\ \le\ \liminf_{n\to\infty}\frac{\log n}{n}\log Q_n
 \ \le\ \limsup_{n\to\infty}\frac{\log n}{n}\log P_n
 \ \le\ 2H\log 2 .
```
If some fixed integer $q\ge2$ satisfies $\mathbb Q(\beta^q)=K$ and $h(\beta^q)=qH$, both limits exist and equal $2H\log 2$. In this second assertion the hypothesis on the power suffices by itself. All conclusions also hold at every sufficiently large degree-one reduction of the fixed source if $2H<\log 2$, at width $n=\lfloor\log_2 p\rfloor$. The binary factors in all three statements use the original digit positions, with a common shift of zero.

## The distribution on binary words

Let $u$ count the embeddings of modulus one, with complex pairs counted twice. Reserve $\ell=\lceil C(\log n)^3\rceil$ consecutive positions at the top of the construction. Take $C$ sufficiently large in terms of the fixed source and the fixed margins below. The reserve $R$ uses independent fair binary digits. For the first assertion put $w=\lfloor(n-\ell)/2\rfloor$, $\gamma=\beta$, and $H_0=H$. Choose $U,V$ independently and uniformly among the **distinct** elements of $A_w(\gamma)$. Use the random endpoint
```math
             Z=U+\beta^w V+\beta^{2w}R .
```
For the powered assertion put $w=\lfloor(n-\ell)/q\rfloor$, $\gamma=\beta^q$, $H_0=qH$. Use $Z=U+\beta V+\beta^{qw}R$ with $U,V$ sampled as above at $\gamma$. The two sets of positions are disjoint for $q\ge2$. In each construction $|A_w(\gamma)|\ge e^{wH_0}$ by hypothesis.

The largest atom of $Z$ is at most $\exp(-nH+O(\ell+\log n))$. For the interlaced positions this follows by conditioning on $V,R$. For consecutive positions fix the joint endpoint of the two long blocks. For any two decompositions of that endpoint the difference of their second blocks is bounded at expanding places because division by $\beta^w$ cancels the first block's growth. The word bound gives a constant at contracting places and $2w$ at neutral places. The scaled box contains $O_K((1+w)^u)$ integral differences. Indeed in any box of product of radii $V_0$, counted with local real dimensions, distinct points of one ideal coset of norm $N$ are separated after scaling to unit radii by at least $(N/V_0)^{1/[K:\mathbb Q]}$ in the maximum norm. Packing bounds their number by $O_K(1+V_0/N)$. This bounds the number of decompositions; dividing by $|A_w(\gamma)|^2$ and convolving with the reserve proves the claim.

## A random subset of the divisor primes

Fix $0<\eta<1$, $0<\delta<1/4$. Set $t=\lfloor(1-\eta)wH_0/\log n\rfloor$, $k=\lceil t/\delta\rceil$. Choose $k$ distinct principal prime ideals of degree one with norms in $[X,2X]$ for $X=C_K k\log(2k)$. The prime ideal theorem in the principal class gives the required number for large $C_K$. The finitely many primes dividing the indices of the two power orders can be excluded. Fix generators $a_i$ with all their local log moduli within $O_K(1)$ of $\log |N a_i|/[K:\mathbb Q]$, by the unit theorem. For $S\subseteq [k]$ put $b_S=\prod_{i\in S}a_i$ and $I_S=(b_S)$ in the maximal order. Both power orders surject onto each quotient by $I_S$, since its norm is coprime to their indices. [Prime ideal theorem in a strict class, Theorem 2.1](https://www.pollack-math.net/irreddiv-bams.pdf#page=4) · [Dirichlet's unit theorem](https://www.jmilne.org/math/CourseNotes/ANT.pdf)

Choose a fixed $\sigma>0$ so that $(1+\sigma)(1-\eta)<1$ and $j=\lfloor(1+\sigma)t\rfloor\le k$. Choose a uniform $j$-subset $J$, then a uniform $t$-subset $S$ of $J$. Since $\log(2X)=\log n+O_{\beta,\eta,\delta}(1)$, one has $N I_J\le e^{wH_0}$ for large $n$. For the probability measure $\mu$ of either long block (including its unit multiplier) modulo $I_J$,
```math
                \sum_{\chi\bmod I_J}|\widehat\mu(\chi)|^2
                    \ll_\beta (1+n)^u .
```
For the unmultiplied block each residue class contains at most $O_K(1+e^{wH_0}(1+w)^u/N I_J)$ possible values by the packing bound. Apply Parseval in the form $\sum_\chi|\widehat\mu|^2\le N I_J\max_z\mu(z)$ and use the lower bound on the number of distinct values. Multiplication by a unit permutes the characters.

For each fixed $J$, a character supported on $s$ CRT factors descends to the quotient by $I_S$ with probability at most $(t/j)^s$. By Fourier inversion, the absolute discrepancy $|N I_S\Pr(Z\equiv0\bmod I_S)-1|$ is at most the sum of the absolute nontrivial Fourier coefficients of the law of $Z$ on this quotient. For $s>L\log n$, its conditional expected contribution is $O_\beta((t/j)^{L\log n}(1+n)^u)$ by independence and Cauchy–Schwarz on the transforms of the two long blocks.

For $1\le s\le L\log n$ the supporting quotient has log norm $O_L((\log n)^2)$. At any nontrivial character on this quotient, every segment of $O_\beta(1+\log N I)$ consecutive powers of $\beta$ contains a phase bounded away from one by a fixed amount. To recall the proof, work in the power order modulo its intersection with $I$. If the first and last traces and all intervening traces representing the phase are within a sufficiently small distance of integers, their signed errors satisfy the minimal-polynomial recurrence. Lift the initial errors using the trace-dual power basis. Inverting the trace coordinate map at the two ends bounds the absolute norm of the lifted nonzero dual element by $O_\beta(e^{-mH})$ for a segment of length $m$. Membership in the ideal dual bounds the norm below by $c_\beta/N I$. Multiplication by the unit shifts the segment and preserves nontriviality. [Full escape and dual norm estimates](ordinary-binary-products-from-divisibility-in-consecutive-blocks.md#the-uniform-distribution-on-distinct-endpoints-modulo-one-divisor)

At least one fair binary digit per such segment contracts the Fourier coefficient by a fixed factor. Taking $L$ large first and then the reserve constant $C$ large yields a reserve coefficient at most $n^{-u-4}$ at every low-support character. Another use of the long-block Cauchy–Schwarz estimate shows that the entire conditional expected discrepancy is $O(n^{-2})$, uniformly in $J$. The marginal law of $S$ is uniform on the full $t$-layer. Thus all but an $o(1)$ fraction of that layer satisfy $\Pr(Z\in I_S)\ge1/(2N I_S)$.

## From divisibility to a large multiplicative energy

For each of these good $S$ the atom bound supplies at least $\exp(nH-O(\ell+\log n))/(2N I_S)-1$ distinct nonzero ordinary endpoints divisible by $b_S$. This grows exponentially since $\log N I_S\le(1-\eta+o(1))wH_0\le(1-\eta+o(1))nH$. Group the good subsets into bins of unit width in all local log moduli of $b_S$. There are $n^{O_K(1)}$ bins because the generators were balanced. In each bin use one common box for the quotients $g=z/b_S$, dividing each ordinary word radius by the smallest corresponding $|b_S|$ in the bin. The quotients are algebraic integers. The box contains at most $O_\beta(1+e^{nH}(1+n)^u/N I_S)$ such points for every $S$ in it. If $g$ is uniform on the nonzero integral points of this box, each good $S$ in the bin satisfies $\Pr(gb_S\in A)\ge d_n=\exp(-O(\ell+\log n))$.

Choose the most populous good bin. Averaging the number of its surviving subsets over its scalar $g$ gives one $g$ and a set $F$ of their unscaled products with $gF\subset A$ and
```math
                 |F|\ge \alpha_n\binom{k}{t},
           \qquad \log(1/\alpha_n)=O(\ell+\log n).
```
Indeed the valuations at the chosen prime ideals distinguish the $t$-subsets. Any pair product in $F F$ is a monomial of degree $2t$ in $k$ generators. There are at most $\binom{k+2t-1}{2t}$ such monomials. Write $E(F)$ for the number of ordered quadruples of elements with equal pair products and $U(A)=\max_{\varnothing\ne B\subseteq A}E(B)/|B|^2$. By Cauchy–Schwarz,
```math
 U(A)\ge \frac{E(gF)}{|gF|^2}\ge \frac{|F|^2}{|F F|}
 \ge \alpha_n^2\binom{2t}{t}\exp(-O(t^2/k)).
```
For the last inequality write the ratio of the three binomial factors as $\prod_{i=0}^{t-1}(1-i/k)^2/\prod_{i=0}^{2t-1}(1+i/k)$ after removing $\binom{2t}{t}$. Its logarithm is $-O(t^2/k)$ for $t/k\le1/4$. The density loss has log size $o(n/\log n)$. The general inequalities $U(A)\le1+(1+2\log |A|)Q_n$ and $Q_n\le P_n$ transfer the lower estimate to the graph. First send $n\to\infty$, then $\eta,\delta\downarrow0$. In the consecutive construction $wH_0/n\to H/2$; in the interlaced construction $wH_0/n\to H$. [Walk and energy comparison](which-uniform-multiplicative-walk-recovers-the-sharp-product-count.md#correlations-of-a-single-vector)

Every nonzero endpoint product has log absolute norm at most $2nH+O_\beta(\log n)$. The ideal divisor bound and the polynomial count of generators of one ideal in the word box give the upper coefficient $2H\log2$. The same norm estimate, with an additional constant, holds for a nonzero difference of two products. Therefore the entire product table transfers if $2H<\log2$. Equality of two ratios of endpoints is equality of two products. Directions having no edge in the induced graph can be discarded since they decrease $|D|\rho_D^2$; on the remaining directions the graph optimization transfers as well. [Divisor bound and reduction](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#upper-estimate-and-exact-transfer)

The first conclusion applies, for example, to the two verified reciprocal degree-18 units with respectively two and three expanding embeddings and fourteen and twelve neutral embeddings. Their ordinary support entropy equals $H$ by the expanding-attractor volume test. The conclusion controls the $n/\log n$ scale at each fixed source, including neutral places. A uniform lower coefficient over slow marks in prime fields would require a further argument as the source varies. [Degree-18 sources and entropy test](ordinary-binary-products-from-divisibility-in-consecutive-blocks.md)

## One set of exchange directions attains the bound

In the native field the lower estimate can be witnessed using just one exchange size among the prime generators. For an integer $s>0$ let $D_s$ consist of all ratios of two products of $s$ distinct generators with disjoint index sets. The full $t$-layer has $v_s=\binom ts\binom{k-t}s$ neighbors at distance $s$ from each vertex and $|D_s|=\binom ks\binom{k-s}s$. Let $F$ now denote the family of index sets whose products survived multiplication by the chosen scalar, and let $\alpha=|F|/\binom kt$. We know $\log(1/\alpha)=o(t)$ for each fixed choice of margins.

Take $h=\lfloor t/2\rfloor$. Choose a uniform core of $t-h$ indices and then two independent uniform $t$-sets containing it. The probability both sets belong to $F$ is at least $\alpha^2$, by squaring the conditional probability and averaging over the core. Given their distance $s$, the resulting pair is uniformly distributed over ordered pairs at distance $s$. The variable $h-s$ counts the intersection of two random $h$-sets in the remaining $k-t+h$ sites. For $`a=\lceil\sqrt\delta\,t\rceil`$ the union bound gives
```math
   \Pr(h-s\ge a)\le \binom ha\left(\frac h{k-t+h}\right)^a
         \le \left(\frac{eh^2}{a(k-t+h)}\right)^a .
```
For every fixed sufficiently small $\delta>0$ this is exponentially small in $t$. Hence for some $h-a<s\le h$ the probability both sets belong to $F$, conditional on distance $s$, is at least $\alpha^2/2$. Each of the resulting ordered pairs gives an edge on the ordinary endpoints after multiplication by $g$. Testing the uniform vector on those surviving vertices gives
```math
 |D_s|\rho_{D_s}^2\ge \frac{\alpha^2 v_s^2}{4|D_s|}
     \ge \frac{\alpha^2}{4}\binom ts^2\exp(-O(t^2/k)).
```
Indeed the ratio of the other binomial factors is at least $((k-t-s+1)/k)^{2s}$. Sending $n\to\infty$ then $\delta\downarrow0$ gives $s/t\to1/2$ in these successive limits and recovers the same lower coefficient. This specifies the witness as one family of equal-size exchanges, using only the selected primes. At a reducing prime one may retain precisely the directions of this family occurring as ratios of two surviving endpoints. This increases the displayed Rayleigh lower bound because it preserves its numerator and decreases the number of directions. These active ratios and their edges transfer by the pair-product comparison.

## Certifying the stronger hypothesis by a finite cover

Let $T$ be the inverse of multiplication by $\gamma=\beta^2$ on the expanding coordinates, viewed in real coordinates, and let $e$ be the image of one. Suppose a compact box $K_0$ of positive volume satisfies
```math
 K_0\subseteq \bigcup_{\varepsilon\in\{-1,1\}^m}
       \left(\sum_{i=0}^{m-1}\varepsilon_iT^i e+T^m K_0\right)
```
for one fixed width $m$. Iteration puts the box in the full signed-digit attractor, since $T$ is contracting. The full attractor is bounded, and the decomposition at any width $w$ covers it by at most $|A_w(\gamma)|$ translates of its image under $T^w$. Indeed reversing the prefixes, multiplying by a power of $\gamma$, and changing signed to binary digits preserve the number of distinct endpoints. Volume comparison gives $|A_w(\gamma)|\ge|\det T|^{-w}$. For a degree-preserving power, $|\det T|=e^{-2H}$; the ordinary archimedean box bound in the full field gives the reverse inequality on exponential rates.

For the first degree-18 example the expanding space is a complex plane. Its inverse-square coordinate is $z\approx0.46971191+0.68716958i$. The square $[-5/4,5/4]^2$ satisfies the covering inclusion with $m=14$. The certificate isolates $z$ by an exact polynomial root count in a rational rectangle, proves irreducibility of the squared polynomial, and bounds rounding in all $2^{14}$ signed sums. On each of 251 vertical segments it checks interval coverage with coordinate tolerance $0.058$ for rounded centers. Interpolation between segments and coefficient errors give coordinate tolerance below $0.064$. Multiplying this by $\sqrt 2$ gives less than $(5/4)|z|^{14}$, the inradius of the rotated square. Consequently the ordinary unshifted product count and exchange graph both attain the exact coefficient $2H\log 2$ in this example, including at its sufficiently large degree-one reducing primes. [Exact planar covering certificate](verify_planar_squared_binary_cover.py)

The second degree-18 example has one real expanding place and one nonreal expanding pair. A depth-15 cover of $[-2,2]^3$ verifies the same squared-power hypothesis in these three real coordinates. This gives the exact unshifted coefficient in both signatures. [Three-dimensional proof and certificate](a-certified-three-dimensional-box-for-the-squared-degree-eighteen-source.md)

## Two disjoint sets of digit positions

The powered hypothesis has a general form that allows the field degree to drop. Fix a period $q$ and two disjoint sets $`I,J\subseteq\{0,\ldots,q-1\}`$. Write $C_w(I)$ for the values of binary words on positions $qj+i$ with $0\le j<w$ and $i\in I$. Suppose both $C_w(I)$ and $C_w(J)$ have exponential rate $qH$ per period. Submultiplicativity in $w$ gives at least $e^{qwH}$ distinct values in each at every width. Choose the two independent long blocks uniformly on these sets and add the ordinary consecutive reserve above them. Each block lies in an archimedean box of product of radii $O_\beta(e^{qwH}(1+qw)^u)$, so its Parseval bound on every sieve quotient in the proof holds with $wH_0=qwH$. Conditioning on either block and the reserve gives the atom estimate. All other steps carry over, and the ordinary unshifted coefficient is exactly $2H\log 2$.

In particular, put $s=[\mathbb Q(\beta):\mathbb Q(\beta^q)]$. If $q\ge2s$ and $h(\beta^q)=qH/s$, use the two groups of $s$ consecutive residues starting at zero and at $s$. The powers $1,\ldots,\beta^{s-1}$ are linearly independent over $\mathbb Q(\beta^q)$. The number of distinct endpoints per group is therefore $|A_w(\beta^q)|^s$, as required. Each conjugate of $\beta^q$ comes from $s$ conjugates of $\beta$, so $qH/s$ is precisely the log Mahler measure of the powered source.
