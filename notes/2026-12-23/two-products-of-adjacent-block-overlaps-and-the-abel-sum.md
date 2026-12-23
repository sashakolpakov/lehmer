# Two products of adjacent block overlaps and the Abel sum

## A fixed percentage that would suffice

At length $n$ use primes of $n^3$ bits and multipliers of order at least $n^3$. Minimize the number of ordinary binary sums on the first $n$ powers starting at one. Let $r(n)$ be the minimum log count divided by $n$. At any minimizing pair write

~~~math
 A_v=\sum_{l=0}^{v-1}\{0,x^l\},\qquad
 S_v=\ln|A_v|,\qquad S=S_n,\qquad s=r(n).
~~~

For two adjacent blocks of lengths $a,b$ use the nonzero overlap

~~~math
       D(a,b)=\big(x^{-a}(A_a-A_a)\cap(A_b-A_b)\big)\setminus\{0\}.
~~~

It consists of the nonzero differences at the common boundary that a change on either side can produce. For any integer $h\mid n$ put $M=n/h$. Form **two product sets** inside the multiplicative group of the same prime field,

~~~math
 \begin{aligned}
     U&=\prod_{t=1}^M D(n,n+th),
     \\ V&=\prod_{t=1}^M D(n+h,n+(t-1)h).
 \end{aligned}                                                       \tag{1}
~~~

The total length in each pair agrees. To pass from $U$ to $V$ move the dividing point $h$ places to the right. At $t=1$ the lengths swap, and at every later step the split becomes more balanced. Each product allows independent choices and counts distinct results. Put $D=D(n,n)$.

Take $N=2^i$, $`s_i=r(N)`$, and fix a sufficiently small absolute $\beta>0$. Let $`L_i`$ be the least power of two at least $`s_i^{-\beta}`$, capped at $N$. Use

~~~math
       h=N/L_i,\qquad n=N+jh,\qquad 0\le j\lt L_i .
~~~

Use a fresh minimizing pair at each $n$. Below, $`s_i`$ sufficiently small and $i$ sufficiently large ensure that every set in (1) is nonempty.

**Sufficient inequality.** Uniform exponential growth follows if, for some fixed

~~~math
                \lambda>1-\frac{1}{2\ln2}=0.27865\ldots,
~~~

at all sufficiently large stages with $`s_i`$ sufficiently small one can select winners satisfying

~~~math
                \boxed{|V|\ \ge\ |U|\,|D|^\lambda .}                 \tag{2}
~~~

For instance $\lambda=0.28$ would suffice. This is a comparison between two products of equal numbers of factors. It is enough to prove (2) in a weighted average specified below. We do **not** establish (2).

## Recovering the log drop with coefficient one

For a real $y$ use $`y_+=\max(y,0)`$. Use the quantities at each left endpoint to form

~~~math
 W_i=\sum_{j=0}^{L_i-1}\frac{(\ln|D|+\ln|U|-\ln|V|)_+}{(M+1)S},
 \qquad
 T_i=\sum_{j=0}^{L_i-1}\frac{\ln|D|}{(M+1)S}.
~~~

There is a $\gamma>0$ such that for all sufficiently large $I$ with $`s_I`$ sufficiently small, uniformly over the choices,

~~~math
 \boxed{\begin{aligned}
   \sum_{i\ge I}\big|W_i-\ln(s_i/s_{i+1})\big|&\ll s_I^\gamma,
   \\ \sum_{i=I}^{J}T_i&\le 2\ln2\,\ln(s_I/s_{J+1})+O(1)
                       \qquad(J\ge I).
 \end{aligned}}                                                       \tag{3}
~~~

Thus under failure, the total of the $`W_i`$ diverges and its lower limiting ratio to the total of the $`T_i`$ is at least $1/(2\ln2)$ whenever the latter total diverges. A bounded total of $`T_i`$ under failure would also contradict (2). In fact the condition $`\sum_{i=I}^J W_i\le(1-\lambda)\sum_{i=I}^J T_i+O(1)`$ along an unbounded sequence of $J$ suffices, for $`1-1/(2\ln2)<\lambda<1`$. We may always decrease $\lambda$ into this range.

For the Abel sum, uniformly on $`|z|<1`$,

~~~math
     \sum_{i\ge I}W_i z^{i-I}
         =(1-z)\sum_{i\ge I} z^{i-I}\ln(s_I/s_{i+1})+O(s_I^\gamma).
                                                                         \tag{4}
~~~

The difference extends continuously to the closed disk by absolute convergence of its coefficients. In particular the [Tauberian converse and constant term](the-constant-term-in-the-abel-sum-of-ordinary-losses.md#one-window-and-the-individual-rates) apply to these product counts. The first line of (3) is the input to that converse.

## Growth of each factor under addition

Fix one winner. Write $\Delta=s-r(2n)$ and $`Z=2S-S_{2n}`$. Use the [winning algebraic reading and rank bound](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial) with degree $d$ and log measure $H$. For some absolute $\rho>0$ we have, on the algebraic side and after reduction,

~~~math
    d\ll s^\rho Z,\qquad 0\lt Z\le2n\Delta,\qquad
             \ln|k A_n|\le S+C s^\rho Z\ln(2k) \quad(k\ge1).           \tag{5}
~~~

These are the [bounds (4) on ordinary overlaps](products-in-the-overlap-of-two-binary-blocks.md#applying-the-estimate-to-a-large-fiber). Equality tests for binary readings and their signed differences through $4n$ agree before and after reduction. Indeed the absolute norm of a nonzero difference with coefficients bounded by four is at most $`(16n)^d e^{4nH}<p`$ for large $n$, using $d\le n$ and $H\le s$. Equalities of products and the bin counts below will be used only after the additional norm check in the next section.

For every $n\le v\le2n$ one also has

~~~math
           \ln|k A_v|-S_v\ll s^\rho Z\ln(2k).                          \tag{6}
~~~

Here is a useful covering argument. Whenever $B=A+C$ in an abelian group, choose a maximal family of disjoint translates $A+c$ for $c\in C$. They number at most $`|B|/|A|`$. Every remaining translate meets one of them. Hence $B+lA$ is covered by the corresponding translates of $(l+2)A-A$. For $`A=A_n`$ each of these sets has size $`|(l+3)A_n|`$ by central symmetry. Apply this first with $`A=A_n`$ and then with $`A=x^{v-n}A_n`$. The set $`A_v`$ is a sum with either block as one summand, and $`k A_v\subseteq k A_n+k x^{v-n}A_n`$ by splitting the positions. Starting from $`A_v`$ add the two enlarged blocks successively. Formula (5) bounds the log increase each time, proving (6) in both groups.

For $n\le a,b\le 2n$ put

~~~math
                Z(a,b)=S_a+S_b-S_{a+b}.
~~~

Then for every integer $k\ge1$, with $`D^0(a,b)=D(a,b)\cup\{0\}`$,

~~~math
    Z(a,b)\le\ln |D^0(a,b)|\le\ln|kD^0(a,b)|
                        \le Z(a,b)+O(s^\rho Z\ln(2k)).                \tag{7}
~~~

A largest fiber of $(u,v)\mapsto u+x^a v$ on $`A_a\times A_b`$ gives the first bound by subtracting a fixed second coordinate. For the last, choose a representative $(u,v)$ of each output. The pair $(u+x^a z,v-z)$ determines the output and then $z\in kD^0(a,b)$. The two coordinates lie in translates of $`(2k+1)A_a`$ and $`(2k+1)A_b`$, respectively. Apply (6). Each $D^0(a,b)$ contains $D^0(n,n)$ since its negative and nonnegative lists of positions only grow. Thus $Z>0$ ensures nonemptiness after deleting zero and changes the log size by at most $\ln 2$.

## Multiplication and the cancellation of the interior terms

For either product in (1),

~~~math
       \ln\left|\prod_{t=1}^M D(a_t,b_t)\right|
            =\sum_{t=1}^M Z(a_t,b_t)
                  +O\big(M(s^\rho Z+\sqrt n)\ln(2M)\big).             \tag{8}
~~~

For clarity we give the details reducing this to the [product proof for equal lengths](products-in-the-overlap-of-two-binary-blocks.md#applying-the-estimate-to-a-large-fiber). Before reduction, every element has conjugate absolute values at most $2n$. At embeddings with $`|\alpha|\le1`$ use the nonnegative positions and at those with $`|\alpha|>1`$ the strictly negative positions. These representations agree by the norm test through $4n$ and the unit property. The log norm of a nonzero difference of products is at most $`d(\ln2+M\ln(2n))<\ln p`$ since $M\le n$. Thus no additional products coalesce on reduction.

In each largest fiber used in (7), the set of second coordinates has difference set of size at most its own size times $\exp(O(s^\rho Z))$. Apply the [distance estimate (3)](products-in-the-overlap-of-two-binary-blocks.md#a-distance-estimate-for-a-difference) at the archimedean embeddings and all prime ideals of norm at most $\sqrt d$. There are $O(d)$ coordinates. As in the equal-length proof, one can select nonzero differences with common bins at a log cost $O(s^\rho Z)$ from $Z(a,b)$. Indeed the bin entropy is $O(s^\rho Z)$ by (5), and no particular difference has probability more than the reciprocal fiber size. If the zero bin has maximal mass, $Z(a,b)\ll s^\rho Z$ and a singleton nonzero choice suffices.

Within one product fiber of the selected sets, the valuations at the small primes are fixed individually. The total number of larger prime ideal factors with multiplicity is $O(M(d+\sqrt n))$ by the norm bound $(2n)^{dM}$ and division by $\ln d/2$ for $d\ge2$. Assign each to one of $M$ factors. Once the principal ideals are specified, the ratios of the possible generators to one fixed generator are units of absolute value at most two at all embeddings by the bin constraint. The packing bound $5^d$ from the same proof applies to each. This gives the lower bound in (8). The upper bound follows from (7).

Put $`b_t=n+th`$. The total lengths in the two products agree term by term, giving the exact identity

~~~math
 \begin{aligned}
    Z+\sum_{t=1}^M\big(Z(n,b_t)-Z(n+h,b_{t-1})\big)
      &=Z+M(S-S_{n+h})+S_{2n}-S
      \\ &=(M+1)S-M S_{n+h}.
 \end{aligned}                                                       \tag{9}
~~~

Thus the summand of $`W_i`$ differs from

~~~math
              \left(1-\frac{S_{n+h}}{(1+h/n)S}\right)_+
~~~

by $O((s^\rho Z+\sqrt n)\ln(2M)/S)$. This is the critical use of disjoint adjacent blocks. The bound on the absolute norms of their common differences is polynomial in $n$ at **every** embedding.

## Summing the errors

Use the [left endpoint estimate (3)](sparse-intersections-that-recover-the-drop-in-the-minimum.md#summation-on-the-left-endpoints). The same proof there works directly with $`S_{n+h}`$ in place of $`\ln|A_n+x^h A_n|`$. Indeed $`S_{n+h}`$ is between the minimum at $n+h$ and this latter log count, precisely the two comparisons used there. Thus the displayed positive parts recover $`\ln(s_i/s_{i+1})`$ after summation with total absolute error $`O(s_I^\beta)`$.

Here and below take $\beta$ small enough for that proof and smaller than $\rho/4$. We have $`s_i/2\le s\le2s_i`$ and $`s_i\gg i^{-3}`$ by [transfer to units and the degree bound](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units). The contribution from $\sqrt n$ is summable from $I$ with an exponentially decreasing tail by these estimates. For the other error in (8), summing over the $`L_i`$ endpoints costs at most

~~~math
          C s_i^{\rho-2\beta}
           \sup_{N\le n\le2N}\frac{r(n)-r(2n)}{r(n)} .
~~~

The [concave majorant estimates (7)–(8)](summing-the-loss-on-shortening-a-minimizing-word.md#a-concave-upper-bound-for-the-minimum) bound the sum from $I$ by $`O(s_I^\gamma)`$ for some $\gamma>0$, decreasing the exponent there if needed. This proves the first line of (3).

For the second, (5) and (7) give $`\ln|D|\le(1+O(s^\rho))2n\Delta`$. The error sums as just shown. Write $g$ for the nonincreasing majorant of $r$ in the same estimates, and $`B_i=\ln(g(N)/g(2N))`$. Those estimates also let us replace $\Delta/s$ in an upper bound by

~~~math
     \ln\frac{r(n)}{r(2n)}\le\ln\frac{g(n)}{g(2n)}+
                      \ln\frac{g(2n)}{r(2n)}
~~~

with the last term summable over the stages after averaging over endpoints. Now $1/(M+1)=h/(n+h)\le\ln((n+h)/n)$. On the interval from $n$ to $n+h$ the error between the value of $\ln(g(t)/g(2t))$ at the left endpoint and any other value is at most the sum of the variations of $\ln g$ on that interval and its double. Summing errors with these weights costs at most $`(B_i+B_{i+1})/L_i`$ per stage. This too sums by the cited estimates and $`s_i\le 2s_{i+1}`$. Hence

~~~math
 \begin{aligned}
    \sum_{i=I}^J T_i
       &\le 2\int_{2^I}^{2^{J+1}} \ln\frac{g(t)}{g(2t)}\,\frac{dt}{t}+O(1)
       \\ &\le 2\ln2\,\ln\frac{g(2^I)}{g(2^{J+2})}+O(1).
 \end{aligned}
~~~

The last inequality follows by cancellation after doubling the integration variable. Since $`g(2^i)\asymp s_i`$ and successive rates differ by at most a factor of two, this proves (3).

Finally (2) implies $`W_i\le(1-\lambda)T_i`$ for $`\lambda<1`$. Under failure of uniform exponential growth, $`s_i`$ decreases to zero by [the unit criterion](doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum). Equations (3) would give $`\ln(s_I/s_{J+1})\le(1-\lambda)2\ln2\,\ln(s_I/s_{J+1})+O(1)`$, a contradiction. This argument needs a strict improvement over the displayed percentage. It does not rule out rates tending to zero arbitrarily slowly without such an improvement.

## Moving the initial boundary

Here is a two-sided restriction under failure, with a different choice of lengths. Fix a dyadic rational $`0<\theta\le1`$. Now take $`L_i`$ the least power of two at least $`\sqrt{\ln(1/s_i)}`$, keeping $N,h,n,M$ as before. In (1) use $`b_t=\theta n+th`$ for $0\le t\le M$, thus

~~~math
      U_\theta=\prod_{t=1}^M D(n,b_t),\qquad
      V_\theta=\prod_{t=1}^M D(n+h,b_{t-1}).
~~~

All lengths are integers eventually since $h$ is divisible by the fixed denominator. Write

~~~math
  G_\theta(I,J)=
       \sum_{i=I}^J\sum_{j=0}^{L_i-1}
         \frac{\ln(|V_\theta|/|U_\theta|)}{(M+1)S},
      \qquad R=\ln(s_I/s_{J+1}).
~~~

If uniform growth fails, then for every sufficiently late fixed $I$, as $J\to\infty$,

~~~math
  \boxed{\displaystyle
    \theta-1-\theta\ln\theta-o(1)
       \ \le\ \frac{G_\theta(I,J)}R
       \ \le\ (1+\theta)\ln(1+\theta)-\theta+o(1).}                     \tag{10}
~~~

In particular, for **any** fixed $\epsilon>0$, choose $\theta$ with $`(1+\theta)\ln(1+\theta)-\theta<\epsilon`$. It suffices for uniform growth to show that on this mesh one can choose winners with

~~~math
               |V_\theta|\ge |U_\theta|\cdot |D(n,n)|^\epsilon       \tag{11}
~~~

at every sufficiently late endpoint with sufficiently small rate. In (11) the reference overlap still has two full blocks. For small $\theta$ many cuts move away from the middle. Thus the smaller exponent comes with a change in the direction of some of the moves.

### Errors on the slower mesh

Work under failure so $`s_i\to0`$ and $R\to\infty$. Write $\ell=\ln(1/s)$. For $\theta n\le v\le n$ the bound (6) holds with $s^\rho Z$ replaced by $`O_\theta(Z/\ell)`$. To see this use the [prefix estimates (3)–(4)](prefix-rank-at-an-ordinary-minimum.md) in the algebraic reading. Here are the details for the full range of the excess $X$ at $n$. Its fitted gcd $G$ has degree $o(n)$ and shift excess $O(X)$ at $n$. Thus $`S_v\le v\ln M(G)+O(X)`$ by the recurrence volume bound. The fitted gcd at $v$ is divisible by $G$ by nesting, and $`S_v/v\le s/\theta`$, so the native excess at $v$ is $O(X)=O(Z)$ and its codimension is $`O_\theta(Z/\ell)`$ by the two-block estimate. Apply the [alphabet estimate (2)](one-volume-formula-for-all-images-of-an-ordinary-binary-word.md#a-single-projected-cube). Consequently (7)–(8) hold with the same replacement. To see nonemptiness even at the shortest lengths, two words in the first $\lfloor\theta n\rfloor$ places coincide since $S\ll ns$ with $s\to0$. Split their signed difference after its first nonzero digit and move that split to the common boundary. The first part gives a nonzero difference. Both sides fit.

Put $`E=(S-M(S_{n+h}-S))/((M+1)S)`$. From the telescoping identity with the new $`b_t`$ we obtain

~~~math
       \frac{\ln(|V_\theta|/|U_\theta|)}{(M+1)S}
          =\frac{Z(n,\theta n)}{(M+1)S}-E+
            O_\theta\!\left(\frac{(Z/\ell+\sqrt n)\ln(2M)}{S}\right).
                                                                        \tag{12}
~~~

In sums over these stages and endpoints the total absolute error is $o(R)$. Indeed $`L_i\ln(2L_i)/\ln(1/s_i)\to0`$ and $`Z/S\ll B_i+B_{i+1}+P_i`$ with $`B_i,P_i`$ as in the [majorant estimates](summing-the-loss-on-shortening-a-minimizing-word.md#a-concave-upper-bound-for-the-minimum), enlarging $`P_i`$ by $`P_{i+1}`$ if necessary. The $`B_i`$ sum to $R+O(1)$, and the $`P_i`$ have finite sum even with any fixed power of $`L_i`$ as a weight. For the term with $\sqrt n$ use the same polynomial bound on $`1/s_i`$ as before.

On this mesh $\sum E=R+o(R)$, summing over the same endpoints. In detail, let $`z_j=\ln(g(N+(j-1)h)/g(N+jh))`$. We have $E\le\ln(r(n)/r(n+h))$ by minimality at $n+h$. The [supporting line (1)](a-supporting-line-at-every-ordinary-minimum.md#one-slope-for-all-lengths-and-alphabets) gives $`E\ge-O(P_i)`$ since its slope is at most $s+O(s^\delta\Delta)$. For $j\ge1$ the same line at $n-h,n+h$ gives $`E\ge(1-2/L_i)z_j-O(P_i)`$ by cancellation of its slope. Choose the exponent in $`P_i`$ small enough throughout. Summing, the omitted $`z_{L_i}`$ is $`O(B_{i+1}/L_i)`$ as in the [left endpoint argument](sparse-intersections-that-recover-the-drop-in-the-minimum.md#summation-on-the-left-endpoints). Thus the discrepancy is $o(R)$ since $`L_i\to\infty`$.

### The two integral bounds

Write $F(v)=vr(v)$. For any fixed dyadic $c$ in $(0,2]$,

~~~math
       \sum_{i,j}\frac{\ln(r(n)/r(cn))}{M+1}=(\ln c)R+o(R).          \tag{13}
~~~

Indeed pass to $g$ as above, with finitely many additional neighboring bands depending only on $c$. Replacing $1/(M+1)$ by $\ln(1+h/n)$ costs at most a constant times the sum of these neighboring variations divided by $`L_i`$, which is $o(R)$. The integral comparison from (3) applies with $c$ in place of two, bounding absolute errors by the same variations. Its two boundary integrals give $`(\ln c)R+O_c(1)`$ since $\ln g$ varies by $`O_c(1)`$ over a fixed ratio of lengths. This also proves the formula for $`c<1`$ by reversing the boundary integrals.

The supporting line based at $n$ evaluated at $n+h$ bounds its slope from below by $`(S_{n+h}-S)/h`$ up to $O(Ms^\delta\Delta)$. Use this lower bound on the left of $n$, at $\theta n$. Since $`S_{(1+\theta)n}\ge F((1+\theta)n)`$, it gives

~~~math
       \frac{Z(n,\theta n)}{(M+1)S}
         \le (1-\theta) E+
           \frac{1+\theta}{M+1}\ln\frac{r(n)}{r((1+\theta)n)}
                  +O(P_i).
~~~

For the reverse bound use $`S_{\theta n}\ge F(\theta n)`$ and evaluate the supporting line to the right at $(1+\theta)n$, bounding its slope from above by $(S-F(n-h))/h$ with the same error. This gives

~~~math
       \frac{Z(n,\theta n)}{(M+1)S}
         \ge \theta\frac{M-1}{M+1}\ln\frac{r(n-h)}{r(n)}
              +\frac{\theta}{M+1}\ln\frac{r(\theta n)}{r(n)}-O(P_i).
~~~

Here we used $u-1\ge\ln u$ twice. The first log ratio, with multiplier $(M-1)/(M+1)$, sums to $R+o(R)$. Indeed for $j\ge1$ replace the ratios by those of $g$, losing only the last interval and $`O(B_i/L_i)`$ per stage in addition to the summable errors. At $j=0$, concavity of $G(t)=t g(t)$ gives $G(N)-G(N-h)\ge (h/N)(G(2N)-G(N))$, hence $`\ln(g(N-h)/g(N))\ll B_i/L_i`$. The error of replacing $r$ by $g$ there uses also $`P_{i-1}`$.

Combine the two bounds with (12)–(13) and $\sum E=R+o(R)$ to obtain (10). At $\theta=1$ the lower bound also gives $`\sum\ln|D(n,n)|/((M+1)S)\ge R-o(R)`$ by (7). This proves the sufficiency of (11). Neither (10) nor the positive average identity by itself forces the strict comparison (11).

## A version using only sparse binary blocks

Return to (1)–(4), with $\beta$ sufficiently small. One can make the following change **after** selecting the winner. Pick $I\subset[0,n)$ maximizing the number of binary sums among masks of size at most $C n s^{1/12}$, for a sufficiently large absolute $C$. For $n\le v\le2n$ form $`B_v`$ by keeping the positions

~~~math
                  I\ \cup\ (v-n+I)
~~~

among the first $v$. Each site in the union can be used just once. Replace $`A_a,A_b`$ in all the overlaps in (1)–(4) by $`B_a,B_b`$, including in $D$. Keep the normalization $S$ unchanged. Then (3)–(4) and the same sufficient percentage in (2) still hold. Thus a single list of $O(n s^{1/12})$ positions generates all the test sets. The minimizing problem itself still uses the full binary count.

In fact the [sparse binary theorem (1)](keeping-the-ordinary-count-on-a-sparse-binary-subset.md#no-increase-of-the-alphabet) gives $`S-\ln|B_n|\ll s^\delta Z`$ for some $\delta>0$. Decrease $\delta$ to at most $\rho$. For each $v$,

~~~math
               S_v-\ln|B_v|\ll s^\delta Z .                            \tag{14}
~~~

To prove it, start from $`B_v`$ and successively add $`A_n`$ and $`x^{v-n} A_n`$. The resulting set contains $`A_v`$. At either step the current set has the form $B+C'$ with $B$ the corresponding translate in positions of $`B_n`$. Indeed split its list of sites into those of $B$ and the remaining ones, keeping any previously added summands. Choose a maximal disjoint family of translates of $B$ by elements of $C'$. If $A'$ is the corresponding full block, adding $A'$ raises cardinality by a factor at most

~~~math
       \frac{|B+B-B+A'|}{|B|}\le\frac{|4A_n|}{|B_n|},
~~~

as in the proof of (6). This proves (14) by (5).

In (7) the sparse differences are contained in the full ones. A largest fiber on $`B_a\times B_b`$ has log size at least $Z(a,b)-O(s^\delta Z)$ by (14) and containment of its output in $`A_{a+b}`$. Every full overlap has log size at least $Z$ with zero included. By the upper bound in (7), $Z(a,b)\ge (1-O(s^\rho))Z$. Hence every sparse overlap still has a nonzero element. The same fiber argument and distance bound give (8) with $\delta$ in place of $\rho$, because the sparse difference set of that fiber is contained in the full overlap with zero included. All norm bounds are unchanged. Equations (9) and the error summation now give the assertion.

By the [weighted selection bound (8)](keeping-the-ordinary-count-on-a-sparse-binary-subset.md#a-weighted-choice-closer-to-the-square-root) the same argument works for **each fixed** $`0<\epsilon<1/2`$ with the smaller size limit

~~~math
                          |I|\le C_\epsilon n s^{1/2-\epsilon}.
~~~

Use the corresponding smaller error exponent in (14) and take $\beta$ sufficiently small depending on $\epsilon$. For example $\epsilon=1/100$ allows the 0.28 test to use a list of $O(n s^{0.49})$ sites. This refinement leaves the tested exponent unchanged.
