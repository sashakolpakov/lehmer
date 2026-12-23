# How few powers can reach a positive fraction of the distinct sums?

There is a finite cyclic test involving **two representations of the same sum**. It has no bound on doubling and no rate of decay to prove. At a fixed algebraic unit there is an exact limiting transition in the allowed fraction of sites. The proof uses a count coordinate, so it works also when there are no conjugates on the unit circle.

## The test in prime cycles

For an $n$-bit prime $p$ and $`x\in\mathbb F_p^\times`$ put

~~~math
       A=\sum_{j=0}^{n-1}\{0,x^j\},\qquad c=\sum_{j=0}^{n-1}x^j,\qquad
       D(u)=\left\{\sum_{j\in I}x^j:I\subseteq\{0,\ldots,n-1\},
                                         \ |I|\le un\right\}.
~~~

For $`0<u<1/2`$ let

~~~math
       W_n(u)=\frac{1}{\#\{n\text{-bit primes}\}}\sum_{p}
         \max_{\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2}
                    \frac{|D(u)\cap(c-D(u))|}{|A|}.                  \tag{1}
~~~

The sum is over the $n$-bit primes. Use zero for an empty maximum. A reading in the intersection has a representation with at most $un$ ones and another with at least $(1-u)n$ ones, by complementing the second subset. Each reading counts once.

**Theorem.** The following are equivalent.

* There exists $\epsilon>0$ such that $`|A|\ge e^{\epsilon n}`$ for every sufficiently large $n$, every $n$-bit prime and every $x$ of order at least $n$.
* For **one** $u\in(0,1/2)$ we have $`\liminf_{n\to\infty} W_n(u)=0`$.

Under the first condition the average is exponentially small for all sufficiently small $u$. If the first condition fails, for **every** fixed $u\in(0,1/2)$ there is $`c_u>0`$ such that at every sufficiently large width, at least a fraction $`c_u`$ of the primes admit a multiplier in (1) with intersection fraction at least $`c_u`$.

The same equivalence holds with the numerator replaced by $`|D(u)|`$ alone. One can also restrict to a **single prescribed cardinality**. Replace the numerator by the number of readings with exactly $\lfloor un\rfloor$ ones. In the failure case one multiplier at each of the indicated primes works simultaneously for **all** integer cardinalities between $un$ and $(1-u)n$, with a common positive fraction. The attainable sets for different cardinalities may differ.

The simple direction follows from $`|D(u)|\le\exp(n h(u))`$ where $h(t)=-t\ln t-(1-t)\ln(1-t)$ is binary entropy. Choose $`h(u)<\epsilon`$. The converse will use actual fractions of the distinct sums. Equality of exponential rates alone would leave open a fraction tending to zero.

## The count coordinate

Let $\theta$ be a nontorsion algebraic unit with $H=\ln M(\theta)\le1/400$, $L=\mathbb Z[\theta]$, minimal polynomial $P$, and $b\ge0$ conjugates on the unit circle. Use the [endpoint and neutral coordinates](a-volume-limit-for-binary-sums-with-neutral-conjugates.md#the-counting-theorem). In real embedding space multiplication by $\theta$ has blocks $T,R,S^{-1}$, with $T,S$ contracting and $R$ orthogonal. Let $`E_-,E_+`$ be the contracting and reversed expanding binary attractors. Write $`B_n,B_{n,k}`$ for the distinct length-$`n`$ binary readings at $\theta$ and those using exactly $k$ ones. Put

~~~math
          U_n z=(z_-,z_0/n,S^{n-1}z_+),\qquad
          v_n=e^{(n-1)H}n^b/\mathop{\mathrm{covol}}(L).
~~~

For a word $a$ of length $n$ write $`z(a)=\sum_{i<n} a_i\theta^i`$ and $`k(a)=\sum_{i<n}a_i`$, starting at zero. Define a body $C\subseteq\mathbb R^b\times[0,1]$ by the following condition on $(w,t)$. For every $\delta>0$ require

~~~math
 \limsup_{n\to\infty}\left|
   \bigcup_{\substack{\|z(a)_0/n-w\|<\delta\\ |k(a)/n-t|<\delta}}
                      (z(a)_-+T^n E_-)\right|>0 .                    \tag{2}
~~~

Here and below bars on bodies denote Lebesgue volume, and a point in dimension zero has volume one. Let $K$ be the projection of $C$ on the first $b$ coordinates, $`C_t=\{w:(w,t)\in C\}`$ and

~~~math
               \eta=\min\{t:C_t\ne\varnothing\},\qquad
                     K(u)=\bigcup_{t\le u} C_t .
~~~

The body $C$ is compact and convex with interior. It is invariant under $(w,t)\mapsto(Rw,t)$ and under $(w,t)\mapsto(-w,1-t)$. In particular the projection on the last coordinate is $[\eta,1-\eta]$, and $(0,t)$ is interior for $`\eta<t<1-\eta`$. Indeed averaging the rotations of either extreme point gives zero in the first coordinates since $R$ has no fixed vector there. The center $(0,1/2)$ is interior by symmetry. Also $K$ is the ordinary visible body, by compactness of the omitted count coordinate. If a point is outside the projection, a finite cover of its count interval by neighborhoods with vanishing volume in (2) excludes ordinary visibility.

## The limiting fractions

With the quantities $D(u),c$ now formed at $\theta$, we have for $`\eta<u<1/2`$

~~~math
 \boxed{\begin{aligned}
    \frac{|D(u)|}{|B_n|}&\longrightarrow \frac{|K(u)|}{|K|},
    \\ \frac{|D(u)\cap(c-D(u))|}{|B_n|}
                 &\longrightarrow \frac{|K(u)\cap(-K(u))|}{|K|}>0 .
 \end{aligned}}                                                       \tag{3}
~~~

For $`0<u<\eta`$ both limits are zero. For any sequence of integers $k/n\to t\in(\eta,1-\eta)$,

~~~math
      \boxed{\displaystyle
       \frac{|B_{n,k}|}{|B_n|}\longrightarrow
                 \frac{|C_t|}{|P(1)|\,|K|}>0.}                       \tag{4}
~~~

For $k/n\to t$ outside $[\eta,1-\eta]$ the limit is zero. No assertion at the two endpoints is needed. On any closed subinterval of $(\eta,1-\eta)$ the fraction is bounded below uniformly for large $n$, by (4) and subsequence compactness. In dimension zero the limits in (3) are both one above the threshold. In that case the minimum and maximum normalized cardinalities for a uniformly chosen distinct sum converge in probability to $\eta$ and $1-\eta$.

### Why the enlarged body has the needed properties

Apply the [return tiling lemma](return-tilings-for-the-neutral-displacement.md#the-return-tiling-lemma) with neutral rotation $R\oplus 1$ and neutral digits $(a\mathbf1,a-1/2)$, meaning the image of the digit on the neutral planes followed by its centered count. This translates the last coordinate in (2) by $-1/2$. The contracting digits are unchanged. The [concatenation argument (5)–(6)](a-volume-limit-for-binary-sums-with-neutral-conjugates.md#reaching-a-displacement-at-ordinary-lengths) therefore gives convexity, rotation invariance and the same conclusion about reaching every target from almost every contracting endpoint. The proof there only uses orthogonality, bounded digits and the tiling lemma. Complementing the bits gives the other symmetry since $`\sum_{j<n}R^j\mathbf1`$ is bounded. Closedness follows from (2).

To check interior and the exact filling step, the uncentered pairs live in the full lattice

~~~math
        \Gamma=\{(z,k)\in L\times\mathbb Z:z-k\in(\theta-1)L\}.
~~~

It is invariant in both directions under $(\theta,1)$, acting by multiplication on the first factor and identity on the second. Centering the count gives the affine translate $\Gamma-(0,n/2)$. The [exact central box (6)](../2026-12-20/a-larger-determinant-range-for-triangular-rounding.md#the-exact-central-box) gives the required binary filling for every compatible count near $n/2$ and neutral reading near zero, at two fixed interior endpoints. Indeed the centered binary midpoint at the endpoints tends to the two half-sums, and its original neutral coordinates are bounded before scaling. This supplies the open return sets at the endpoints. The scaled cells of $\Gamma$ shrink by multiplying a fixed bounded cell by $(\theta^{\lfloor n/2\rfloor},1)$ before scaling the new coordinate by $1/n$ and the old ones by $`U_n`$. Thus a fixed open box has positive limiting occupied volume. The exceptional-set upper bound below, applied to pairs with these cells, puts this volume inside the product with $C$. This gives interior.

### Passing from pairs to distinct readings

We detail the passage since one reading may have many counts. The ordinary count is

~~~math
                        |B_n|\sim v_n |E_-|\,|K|\,|E_+|
~~~

by the [volume theorem](a-volume-limit-for-binary-sums-with-neutral-conjugates.md#the-counting-theorem) or [hyperbolic full density](../2026-12-20/thickness-and-full-density-for-hyperbolic-units.md#statements). For (3) use shrinking cells of $`U_n L`$. For (4) use cells of the single coset $k+(\theta-1)L$ scaled by $`U_n`$, of volume $`|P(1)|/v_n`$, since $L/(\theta-1)L=\mathbb Z/(P(1))$. In either case one may use a fixed bounded fundamental cell multiplied by $`\theta^{J_n}`$ before scaling, with $`J_n,n-J_n\to\infty`$.

For any fixed $\epsilon>0$, the scaled cells of centers admitting **any** representation with $`(z_0/n,k(a)/n)`$ at distance at least $\epsilon$ from $C$ have total volume $o(1)$. Use the [upper count and enlargement bound (7)](a-volume-limit-for-binary-sums-with-neutral-conjugates.md#the-upper-count-and-the-exceptional-endpoints) with $`J_n=\lfloor(1-\delta/2)n\rfloor`$. Truncating such a word to $\lfloor(1-\delta)n\rfloor$ keeps its enlarged average at distance at least $\epsilon/2$ for small fixed $\delta$. The union of its possible prefix cylinders has vanishing contracting volume by a finite subcover of the compact set of excluded averages in (2). Enlargement by the bounded cell tails costs a fixed factor by (7). All other coordinates stay bounded. This argument bounds the union regardless of how many representations occur at one center, and applies also with the scaled cells of $\Gamma$ used above. Cell counts are independent of the choice of $`J_n`$. This proves the upper bounds by compactness. In the intersection in (3) the second average has neutral component $`-z_0/n+O_\theta(1/n)`$ by complementation.

For the reverse use [the joining argument (8)–(9)](a-volume-limit-for-binary-sums-with-neutral-conjugates.md#the-lower-count-by-joining-two-prescribed-ends) with the enlarged neutral target. On any compact subset of the interior of $C$ the centered targets lie in a fixed contraction by $1-\delta$ of the centered body. For all endpoint pairs outside a set of arbitrarily small volume this argument fills every compatible count with target in the compact subset at the cell center. More explicitly, a finite net of the enlarged targets gives low words of lengths $j=(1-\delta)n+O(\delta n/8)$ with remainder in the low return set and with enlarged displacement error arbitrarily small compared with $\delta n$. The high words have bounded length $h$ and leave a remainder in the high return set. At $`J_n=\lfloor(1-\delta/2)n\rfloor`$ both endpoint errors of the scaled cell tend to zero after undoing the respective prefix maps. Subtracting the two chosen words and dividing the first coordinate by $\theta^j$ leaves the required pair in $\Gamma$ for length $n-j-h$ before centering. The centered count error behaves additively since the three lengths sum to $n$. The central box fills the remainder. The exceptional set of endpoints is common to the targets by the finite net.

For (4) exhaust the interior of the slice at $t$ by compact sets. For (3) each interior point of $K(u)$ admits a lift in the interior of $C$ at a count fraction strictly below $u$. Indeed project the interior of the truncated convex body, or interpolate an interior point with a point on the prolongation of the projected segment. By compact exhaustion and a finite cover there is uniform slack on each compact subset. Round the target count to the nearest integer in the class prescribed by $z$ modulo $(\theta-1)L$, changing it by at most $`|P(1)|`$. For the intersection apply the same argument at the same center to a second lift with count fraction strictly above $1-u$, using the symmetry of $C$. Both counts are obtained. Convex bodies with interior have null boundary, and $(0,u)$ is interior to $C$ for the indicated $u$. This proves (3) and (4).

## Bounds for the transition

With $h^{-1}$ taken on $[0,1/2]$ we have

~~~math
       \boxed{\displaystyle
           h^{-1}(H)\le\eta\le\frac{H}{\ln(49/48)} .}         \tag{5}
~~~

The lower bound follows by counting the cylinders in (2). Each has volume $`e^{-nH}|E_-|`$ and there are at most $e^{n h(u)}$ words with at most $un$ ones for $`u<1/2`$. Conversely if along lengths tending to infinity a positive volume of contracting points admits prefixes with at most $un$ ones, compactness in (2) gives $\eta\le u$. In particular it suffices to find a subset of the contracting attractor of positive volume admitting infinite expansions of that density along a common subsequence.

Let $m$ be a power of two, $`e_m=[\mathbb Q(\theta):\mathbb Q(\theta^m)]`$, $`H_m=\ln M(\theta^m)=mH/e_m`$. In one squaring the degree stays fixed or halves, so $`H_{2m}/H_m`$ is one or two. The sequence is unbounded since $`e_m`$ is bounded by the degree. Take the last dyadic $m$ with $`H_m\le H_0=\ln(49/48)`$. Then $`H_m>H_0/2`$.

The contracting attractor of $\theta^m$ has interior by the [determinant bound (2)](../2026-12-20/a-larger-determinant-range-for-triangular-rounding.md). Indeed the absolute contracting determinant is $`e^{-H_m}\ge48/49`$, and the orbit of the vector of ones spans the contracting space by Vandermonde. Pass from signs to digits by an affine change. Each contracting embedding of the smaller field extends to exactly $`e_m`$ contracting embeddings of the larger one. Using the positions $`0,\ldots,e_m-1`$ modulo $m$ gives an invertible real linear image of $`e_m`$ copies of the smaller contracting space. Over each group of extensions the matrix has columns consisting of powers $`0,\ldots,e_m-1`$ of the distinct images of $\theta$, hence is Vandermonde. The matrices respect complex conjugation.

Consequently the attractor using just these positions has positive volume. At length $Nm$, complementing all its allowed bits reflects this attractor about its center and exchanges prefix weights $k$ and $`Ne_m-k`$. Thus a set of at least half its volume has some allowed expansion with prefix weight at most $`Ne_m/2`$. This proves $`\eta\le e_m/(2m)=H/(2H_m)`$ and gives (5).

### One contracting coordinate and bounded contracting dimension

For a Salem number put $r=e^{-H}$ and $q=\lfloor-\ln(1-r)/H\rfloor$. Then

~~~math
       \eta\le 1/q,\qquad
                    \eta\sim H/\ln(1/H)\quad\text{as }H\to0.          \tag{6}
~~~

Indeed use at most one bit per block of $q$ sites in the single contracting coordinate. The digit set is $0,r^{q-1},\ldots,r,1$. Its attractor for contraction $r^q$ is the interval $[0,1/(1-r^q)]$. The gaps between positive digits are at most $1-r\le r^q$, and the first gap $r^{q-1}\le r^q/(1-r^q)$ by the same inequality. Hence the copies of the interval cover it. This gives the upper bound, and $h^{-1}(H)\sim H/\ln(1/H)$ gives the asymptotic. As throughout, this is conditional on having such a sequence of units.

For any fixed number $s$ of contracting embeddings, counting both members of a pair, the order of magnitude is the same, with constants depending only on $s$. To see this apply the [sparse layer construction](../2026-12-19/a-sparse-binary-layer-from-the-expanding-conjugates.md#the-finite-construction) to the expanding list of $\theta^{-1}$. We explain two details that matter for this use.

* In the notation of that construction the [covering of a cube](../2026-12-19/a-sparse-binary-layer-from-the-expanding-conjugates.md#covering-by-the-binary-choices) gives **interior** for the infinite block attractor. Iterate the inclusion using the contracting matrix $A^B$ and let the remainder tend to zero. Undoing the fixed invertible linear change and summing the baseline translations gives an affine image of the cube in the attractor. Use the windows before the final reversal there, so the powers are the contracting powers of $\theta$.
* Coincidences after taking the stride $t$ can be allowed. In the notation there write $A=T^t$ and maximize the absolute basis determinant over the larger list $A^m T^a\mathbf1$ for $`0\le m<sM`$, $`0\le a<t`$, where $M$ is the orbit length parameter of that proof. This contains the first $s$ consecutive powers and has full rank. Each list at fixed $a$ obeys the same recurrence with the $s$ roots of $A$ counted with multiplicities. Its first $sM$ vectors have coordinate norm at most one in the maximizing basis, so both bounds (6) there follow unchanged, applying the forward and backward recurrences separately at each $a$ and the small-step bound to $A$ itself. In the window construction use sites $`a_i+t(m_i+j)`$ at each chosen basis column. Windows with distinct $`a_i`$ are already disjoint. For equal residues disjointness follows as there from $`\|A^j-I\|\le1/(4s)`$ for $0\le j\le2w$. Every displacement of a mark by $j$ steps therefore uses $A^j$ on that column, giving the same cube covering. The phase choice in (4) there only needs simultaneous approximation once distinctness is dropped.

In particular if $`h_0`$ is the largest negative log modulus in the contracting list, the block length is $`\gg_s \ln(1/h_0)/h_0`$ with $s$ marks, and $`H/s\le h_0\le H`$. This proves $`\eta\ll_s H/\ln(1/H)`$ for sufficiently small $H$ at fixed $s$.

## Proof of the prime test

If uniform growth fails, [the fixed-unit criterion](counting-zeros-of-a-polynomial-of-two-row-ratios.md#a-zero-count-with-an-integer-limit) gives nontorsion algebraic units with arbitrarily small positive $H$. Fix $u$ and choose one such unit with $H\le1/400$ and $`H/H_0<u`$. Then $`\eta<u`$ by (5). Both limits in (3) are strictly positive, and (4) gives a uniform positive lower bound for $u\le k/n\le1-u$. In fact the bound holds on a slightly larger closed interval, allowing the rounding of $un$.

At every sufficiently large $n$ the [dyadic prime estimate](../2026-12-21/recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) supplies a positive fraction of $n$-bit primes at which $\theta$ reduces to an $x$ in the order range of (1). Every nonzero difference of two binary readings of length $n$ has absolute norm at most $`n^{\deg\theta}e^{nH}<p`$ eventually. Hence reduction preserves the entire partition into equal readings, including the set of attainable counts for each reading. The fixed positive lower bounds transfer to these primes, proving all the assertions.

The missing estimate is therefore entirely about finite sets. It would suffice to show that for **one fixed positive fraction of the sites**, the average in (1) becomes arbitrarily small along a subsequence of widths. Neither (5) nor (6) proves that vanishing.

## The Abel average and a converse from successive moments

One can remove the choice of a test fraction from the generating function. For each reading $a\in A$ put

~~~math
   m(a)=\min\{|I|:\sum_{j\in I}x^j=a\},\qquad
        \ell(a)=\frac{\max(m(a),m(c-a))}{n}.
~~~

Here $`I\subseteq\{0,\ldots,n-1\}`$. Thus $\ell(a)\le u$ describes the intersection in (1). For every nonnegative integer $k$ set

~~~math
 \begin{aligned}
    T_{n,k}&=\mathop{\mathrm{Avg}}_{p}\max_x
                \frac1{|A|}\sum_{a\in A}(1+\ell(a))^{-k},
    \\ M_k&=\limsup_{r\uparrow1}(1-r)\sum_{n\ge2}r^{n-2}T_{n,k},
            \qquad \mathcal F(z)=\sum_{k\ge0} M_k z^k .
 \end{aligned}
~~~

Use the same inputs as in (1) and value $2^{-k}$ if a prime has no eligible multiplier. The finite coefficients $`T_{n,k}`$ are rational. We use an upper Abel limit so that no convergence assumption about the maximizing inputs is needed.

Extend $`W_n`$ by the same counting rule to $0\le u\le1$, setting $`W_n(1)=1`$. Put

~~~math
  W(u)=\limsup_{r\uparrow1}(1-r)\sum_{n\ge2}r^{n-2}W_n(u),
                   \qquad \gamma=\inf\{u:W(u)>0\}.
~~~

Then the radius of convergence satisfies

~~~math
  \boxed{\displaystyle
     \frac{M_k}{M_{k+1}}\ \downarrow
        \ \mathop{\mathrm{rad}}(\mathcal F)=1+\gamma,\qquad
     \gamma>0\ \Longleftrightarrow
                \ \text{uniform exponential growth}.}                 \tag{7}
~~~

Here the downward arrow allows equality. In particular uniform exponential growth is equivalent to local holomorphic continuation of $\mathcal F$ through the **single point** $z=1$.

For the proof, the moment sequence for each multiplier is log convex by Cauchy–Schwarz. Taking a maximum preserves its middle-term inequality, and so does taking any positive average by another application of Cauchy–Schwarz. Passing to upper limits preserves it as well. Thus $`M_k/M_{k+1}`$ is nonincreasing. All the $`M_k`$ lie between $2^{-k}$ and one. For any $u$,

~~~math
        (1+u)^{-k}W(u)\le M_k\le W(u)+(1+u)^{-k}.
~~~

Indeed each inequality holds before maximizing, and the lower bound may use a multiplier maximizing the intersection fraction. Taking $k$-th roots, using $u$ above and below the threshold and the trivial endpoint bounds, gives $`M_k^{1/k}\to(1+\gamma)^{-1}`$. The successive ratios therefore have the stated limit by telescoping and averaging their logarithms. The prime test gives $W(u)=0$ for every sufficiently small $u$ in the exponential case and $W(u)>0$ for every $u>0$ in the failure case. This proves (7).

If the radius is one, local continuation through one would give a convergent Taylor series there in some disk of positive radius. Its $j$-th coefficient would be $`\sum_{k\ge j}\binom{k}{j}M_k`$ by monotone convergence from the left. At a small positive increment $t$, summing these nonnegative terms in the other order would give $`\sum_k M_k(1+t)^k<\infty`$, a contradiction. The converse is immediate for radius above one.

For a quantitative comparison let $`H_*`$ be the infimum of log Mahler measures of nontorsion algebraic units. The [ordinary lower bound at every prime (1)](../2026-12-19/the-full-small-measure-constant-for-binary-sums-at-every-prime.md) and the word count give

~~~math
        h^{-1}\big(\min\{H_*,10^{-14}/144\}\big)\le\gamma .
~~~

If $`H_*<1/400`$, then $`\gamma\le H_*/\ln(49/48)`$ by (5) and the positive prime proportions for every $u>\eta$ below $1/2$. None of these arguments rules out successive ratios decreasing all the way to one.
