# How much endpoint entropy remains after counting sites in two periods?

Let $p$ be prime and $y\in\mathbb F_p^\times$. Write $S_j(y)$ for the ordinary binary subset sums of the first $j$ powers of $y$, starting at one. A fair word of length $n$ has endpoint $W$. Let $F$ record the counts of selected sites in each index class modulo $r$ and modulo $r+1$. Put $n=2r+s$ with $1\le s\le r$ and $w=s-1$. Assume $\operatorname{ord}_p(y)>r+1$. All logarithms are natural.

Two bounds describe what these histograms leave undetermined.

* On a density-one set of primes, with $n=\lfloor\log_2p\rfloor$ and $r/n$ in a fixed compact subinterval of $(1/3,1/2)$, there is a single collection of histogram values of probability at least $1-e^{-c n}$. On every histogram in that collection, at **every** multiplier of order greater than $p^{1/3}$, every particular endpoint has conditional probability at most $\exp[-c'n(\ln\ln n/\ln n)^3]$. The constants may depend on the subinterval.
* For a specified nontorsion algebraic unit $\alpha$ of degree $d$ reducing to $y$, put $H=\ln M(\alpha)>0$. If $H$ is sufficiently small and $w\ge1$ with $w^d e^{(w-1)H}<p$, then

$$
 wH(1-Ce^{-c/H})\ \le\ -\ln\mathbb E_F\sum_x\Pr(W=x\mid F)^2
 \ \le\ \mathcal H(W\mid F)\ \le\ wH+O(d\ln(2w)).
$$

Here $\mathcal H$ denotes Shannon entropy. All constants in this display are absolute. The same display holds natively at $\alpha$ without a norm test. Its lower bound only uses the short width $w$ at the prime. Under $H\to0$ and $d\ln(2w)=o(wH)$ these quantities are $(1+o(1))wH$, in every reciprocal signature and also for general units satisfying the hypotheses.

## Exact form of an endpoint with prescribed histograms

Set $P(T)=(T^r-1)(T^{r+1}-1)$ and $L(T)=P(T)/(T-1)$. Two words give the same lists of integer counts precisely when the difference of their polynomials is divisible by $L$ in $\mathbb Q[T]$. For fixed $F$ there is a unique common remainder $v_F(T)$ of degree less than $2r$. Every binary word $B(T)=\sum_{i<n} b_iT^i$ with these counts satisfies

$$
 B(T)=v_F(T)+b_{2r}L(T)
             +P(T)\sum_{j=0}^{w-1}b_{2r+1+j}T^j .
$$

Indeed the rightmost two terms cancel the highest $s$ coefficients of $B$ on subtraction. Every interior term of $P(T)T^j$ has degree at most $2r-1$ here. This proves the formula by polynomial division, and bounds every conditional endpoint support by $2|S_w(y)|$. For the specified unit, $|S_w(y)|\le|S_w(\alpha)|\le (8w)^d e^{wH}$: at each embedding the endpoints have modulus at most $w\max(1,|\sigma\alpha|)^{w-1}$, and unit boxes of side $1/3$ in real and complex components contain at most one order point by the nonzero integer norm of a difference.

## One collection of typical histograms for all multipliers

Use the four-site sets $j+\{0,r,r+1,2r+1\}$ for even $0\le j<w$. They are pairwise disjoint. On each set reveal the binary pattern, identifying the outside-pair and inside-pair patterns, and reveal all other bits. Write $G$ for this information. It determines $F$. On $k=\lceil w/2\rceil$ sets, the indices $a=j/2$ whose patterns still have two choices form an independent random subset $A\subset[0,k)$ of density $1/8$. Conditional on $G$, each of those choices is fair and independent. Its change in $W$ is the nonzero factor $P(y)$ times $y^{2a}$.

Let $D\subset[0,k)$ be a largest set of independent binary positions at $y^2$, with size $d_y$. Every translate of $D$ is still independent, as shifting multiplies every weight by the same nonzero scalar. Since $\sum_t|A\cap(t+D)|=|A|d_y$ and there are at most $2k-1$ relevant shifts, some intersection has size at least $|A|d_y/(2k-1)$. Conditional on all remaining choices, the distinct words on this intersection have distinct endpoints. Thus for the same $G$, simultaneously at every admissible $y$,

$$
 \max_x\Pr(W=x\mid G)\le 2^{-|A|d_y/(2k-1)} .
$$

The event $|A|<k/16$ has probability at most $e^{-k/64}$ by the binomial lower tail. By Markov's inequality, outside a set of histograms of probability at most $e^{-k/128}$ its conditional probability given $F$ is at most $e^{-k/128}$. The conditional maximum atom on all those histograms is at most $e^{-k/128}+2^{-d_y/32}$.

To pass to the original independent positions, let $R_n(y)$ be their maximum number. Split their indices into consecutive blocks of at most $2k$ sites and split each by parity. The largest part, after translation, gives independent positions at $y^2$ in $[0,k)$. Thus $d_y\ge R_n(y)/(2\lceil n/(2k)\rceil)$. The [density-one independent-position estimate](https://github.com/1337isnot1337/solved-conjectures/pull/1314) proves the first assertion. No union bound over multipliers is needed.

## A comparison in the original prime field for any two periods

More generally take distinct positive periods $a<b$ and let $F$ record both histograms. Assume $w=n-a-b\ge1$ and $(y^a-1)(y^b-1)\ne0$. Write $C_w(y)$ for the ordinary collision probability for a fair binary word of width $w$. With the absolute constant $\tau=1/2048$ there is a finite inequality

$$
 \mathbb E_F\sum_x\Pr(W=x\mid F)^2
 \ \le\ \frac1p\sum_{\xi\in\mathbb F_p}
       \prod_{j=0}^{w-1}\left(1-\tau\sin^2\frac{\pi\xi y^j}{p}\right)
 \ \le\ C_w(y)^{\,\tau/(2-\tau)} .
$$

For the original periods $r,r+1$ with $2r<n\le3r$, one may take $\tau=1/32$, giving exponent $1/63$. Here $w=n-2r-1$ as before. The middle expression is the collision probability of two biased binary words, with bias $q$ chosen so that $4q(1-q)=\tau$.

To prove the first inequality, put a vertex at each start $0\le j<w$. Join two starts when their four-site sets $j+\{0,a,b,a+b\}$ intersect. The degree is at most eight since a positive difference between starts has to be $a,b,a+b$, or $b-a$. In the original short window only difference one is possible, and the degree is at most two. Orient each graph edge independently and uniformly and keep the vertices with all incident edges directed into them. The kept four-site sets are disjoint.

For a fixed orientation, reveal all the digits except for the outside-pair versus inside-pair choice on each kept set, as in the preceding section. By convexity of the squared norm, the average collision conditioned on $F$ is at most the average collision after this reveal. At a kept start, a fair choice survives with probability $1/8$. Its characteristic function in squared modulus is $1-\sin^2(\theta_j/2)$ for $\theta_j=2\pi\xi y^j/p$, after cancelling the common nonzero scalar $(y^a-1)(y^b-1)$. Averaging over the reveal gives a factor $1-u_j$ with $u_j=\sin^2(\theta_j/2)/8$ at each kept vertex. All others contribute one.

The following elementary graph inequality allows us to use every start. Write $E_j$ for the indicator that vertex $j$ is kept and $h_j=2^{-\deg(j)}$. For any set $U$ of vertices put $Z_U=\mathbb E\prod_{j\in U}(1-u_jE_j)$. For pairwise nonadjacent vertices, the relevant edge orientations are disjoint, so their indicators are independent. Adjacent vertices cannot both be kept. Expanding the product thus gives, for each $i\in U$,

$$
 Z_U=Z_{U\setminus\{i\}}-h_i u_i\,Z_{U\setminus N[i]}
       \ \le\ (1-h_i u_i)\,Z_{U\setminus\{i\}},
$$

where $N[i]$ contains $i$ and its neighbors in the original graph. The inequality follows because deleting factors in $[0,1]$ increases their product. Iteration bounds the full product by $\prod_j(1-h_j u_j)$. Since every $h_j\ge2^{-8}$, character orthogonality proves the first inequality with the stated $\tau$. The argument also works on the additive character group of an algebraic order, using normalized Haar measure.

For the second inequality let $X$ be a uniformly random binary word of width $w$, and form $X'$ by independently resampling each bit with probability $\tau$. The middle expression is exactly $\Pr(W(X)=W(X'))$. The Boolean noise operator at correlation $1-\tau$ bounds the contribution of each endpoint class of mass $v$ by $v^{2/(2-\tau)}$. Summing over classes and applying Jensen with the class masses as weights gives at most $(\sum v^2)^{\tau/(2-\tau)}$. This uses the usual small-set expansion inequality for the Boolean cube. [O'Donnell, Analysis of Boolean Functions, Section 9.5](https://www.cs.cmu.edu/~odonnell/papers/Analysis-of-Boolean-Functions-by-Ryan-ODonnell.pdf)

## Exponential growth for most multipliers of each prescribed order

There is a complementary root count at every prime, valid even when the two lists of counts have already been specified. Assume $\gcd(a,b)=1$. For a realizable histogram $f$ let $N_f$ be its number of binary words, and let $C_{y,f}$ be the collision probability of the endpoint of a uniformly chosen word among those $N_f$ words. Then

$$
 \sum_{y\in\mathbb F_p^\times:\ (y^a-1)(y^b-1)\ne0}
       (C_{y,f}-1/N_f)\le w(1-1/N_f).
$$

Every distinct pair has a nonzero difference polynomial $D$ of degree at most $n-1$ and coefficients in $\{-1,0,1\}$. Its reduction modulo $p$ remains nonzero, including when $p=2$. Equal counts imply it is divisible over the integers by the monic least common multiple $L=(1-T^a)(1-T^b)/(1-T)$ up to sign. At the multipliers in the sum $L(y)\ne0$, so the difference has at most $w$ eligible roots by the degree of the quotient. Average over the two independent words. Identical pairs contribute exactly $1/N_f$ at each multiplier. In particular, for any $t>0$ at most $w e^t$ eligible multipliers have $C_{y,f}>1/N_f+e^{-t}$.

The conflict graph has an independent set of $k\ge w/9$ vertices by greedy deletion. With the reveal on this fixed set, $A\sim{\rm Bin}(k,1/8)$ switches are unresolved, giving $2^A$ words with those same counts. Hence outside histogram mass $e^{-k/64}$ we have $N_f\ge 2^{k/16}$. Set $\gamma=(\ln2)/144$. On every such histogram, all but at most $w e^{\gamma w}$ eligible multipliers satisfy $C_{y,f}\le2e^{-\gamma w}$ and give at least $e^{\gamma w}/2$ distinct ordinary endpoints.

At $n=\lfloor\log_2p\rfloor$, take $w$ to be a positive fraction of $n$. For each order $q>p^{1/3}$ dividing $p-1$, every multiplier of that order is eligible for large $p$. Of the $\varphi(q)$ multipliers of that order, the exceptional fraction on each such histogram is at most $w e^{\gamma w}/\varphi(q)\le p^{-1/3+1/144+o(1)}$. Here $q/\varphi(q)\le1+\log_2q$ follows by listing the distinct prime divisors in increasing order and bounding the $j$-th factor by $(j+1)/j$. The exceptional multipliers can depend on the histogram. Even a single persistently exceptional multiplier matters to the conjecture.

## One prescribed histogram with a Fibonacci number of words

There is an explicit histogram independent of both $p$ and $y$ that gives a larger exponent at most multipliers. Return to $a=r$, $b=r+1$, $w=n-2r-1$, and $1\le w\le r-1$. Take the histogram $f_*$ of the word with ones at $r,r+1,\ldots,r+w$ and zeros elsewhere. For $B_*(T)=\sum_{i=r}^{r+w}T^i$, the entire fiber is
\[
 B_*(T)+P(T)\sum_{j<w} c_jT^j,\qquad
 c_j\in\{0,1\},\qquad c_jc_{j+1}=0 .
\]
In the exact remainder formula $b_{2r}$ must be zero, since otherwise the coefficient at $r-1$ would be $-1$ and the short switches do not affect it. For the remaining choices the middle coefficients are $1-c_j-c_{j-1}$, with out-of-range $c$ equal to zero. The low and high coefficients are already binary. This proves the description in both directions. In particular $N_{f_*}=\mathrm{Fib}_{w+2}$ with $\mathrm{Fib}_1=\mathrm{Fib}_2=1$, by splitting according to the last bit. The corresponding endpoints form an affine copy of the ordinary subset sums on $w$ sites with no consecutive selected sites.

Take $n=\lfloor\log_2p\rfloor$ and $r=\lceil n/3\rceil$. Put $\varphi_*=(1+\sqrt5)/2$ and $\sigma=(\ln\varphi_*)/(3\ln2)$. At every sufficiently large prime and every exact order $q>p^{1/3}$ dividing $p-1$, all but a fraction at most
\[
 p^{-1/3+\sigma+o(1)}
\]
of the multipliers of that order distinguish $(1-o(1))\mathrm{Fib}_{w+2}=p^{\sigma+o(1)}$ distinct endpoints on this **one** histogram. Indeed put $N=N_{f_*}$. Except for at most $nwN$ eligible multipliers, the root-count inequality gives $C_{y,f_*}\le(1+1/n)/N$. Cauchy–Schwarz gives at least $N/(1+1/n)$ endpoints. The bound on the fraction follows since $\sigma<1/3$. This leaves the exceptional multipliers untreated.

There is also an anti-concentration bound on this very same histogram at **every** eligible multiplier. Let $K_w(y)$ be the collision probability of a uniformly chosen length-$w$ binary string with no neighboring ones, evaluated at $y$. This is exactly $C_{y,f_*}$. For $w\ge3$,
\[
 K_w(y)\ \le\
 \frac1p\sum_{\xi}\prod_{j=0}^{w-3}\left(1-\tfrac1{160}\sin^2\frac{\pi\xi y^j}{p}\right)
 \ \le\ C_{w-2}(y)^{1/319}.
\]
To prove this, put candidate centers at sites $1,\ldots,w-2$ of the constrained string. Declare centers at distance at most three in conflict, so the graph has degree at most six. Use the random edge orientations above to choose centers. Reveal the bits outside their three-site intervals. Distinct chosen intervals have at least one revealed bit between them. Conditional on the revealed bits the uniform allowed fillings of the intervals are independent. In each interval there are at most five fillings, and $000$ and $010$ are always allowed. Reveal the filling except for this pair of choices. With conditional probability at least $2/5$ a fair choice remains, with change $y^j$ at center $j$. For any fixed orientation and exterior, convexity and Fourier inversion give a product with factors bounded above by $1-(2/5)\sin^2(\pi\xi y^j/p)$ over the chosen centers. The sink inequality gives $\tau=(2/5)2^{-6}=1/160$. Multiplication by $y$ shifts the list of centers to start at zero. Boolean small-set expansion gives the second inequality.

In particular, for $r=\lceil n/3\rceil$, the prescribed histogram gives at least $\exp[c n(\ln\ln n/\ln n)^3]$ endpoints at **every** multiplier of order greater than $p^{1/3}$ on the density-one set. Indeed split independent positions at width $n$ into consecutive blocks of at most $w-2$ sites. One contains a constant fraction of the independent positions. After translating, its fair choices bound $C_{w-2}(y)$ by $2^{-cR_n(y)}$, including after conditioning on the other bits. This conclusion retains the same histogram at the exceptions to the preceding near-injectivity estimate.

The torus argument in the next section also applies to the biased-word product at $1/160$. At any native unit with $H$ sufficiently small, even if it has no positive real embedding, this gives $-\ln K_w(\alpha)\ge(w-2)H(1-Ce^{-c/H})$. It transfers to a reducing prime under the signed equality test at width $w-2$. This is a collision bound for the uniform measure on one explicitly prescribed histogram.

At a fixed real Salem number $1<\beta<\varphi_*$ the same histogram has native log support $w\ln\beta+O_\beta(\ln(2w))$. For the lower bound the admissible normalized expansions form an interval: the maps $x\mapsto x/\beta$ and $x\mapsto1/\beta+x/\beta^2$ cover $[0,\beta/(\beta^2-1)]$ because $\beta\le\varphi_*$. The width-$w$ prefixes cover that interval with tails of diameter at most $\beta^{-w}$ times its diameter. Thus at least $\beta^w$ distinct prefixes are needed. The ordinary conjugate-box bound gives the upper estimate. The affine scalar $P(\beta)$ is nonzero. The conclusion also holds at every reducing prime where $P(y)\ne0$ and the width-$w$ norm test holds. This identifies how the leading exponent on that particular histogram can depend on the source. [Spacing between selected sites](how-much-ordinary-subset-growth-survives-a-minimum-space-between-ones.md)

## The small-measure estimate for arbitrary coprime periods

Let $\alpha$ be as above, with $0<H\le\ln2$. At a reducing prime satisfying $w^d e^{(w-1)H}<p$, all signed binary equalities at width $w$ agree with the native ones by the absolute norm bound. The biased-word probability in the preceding comparison therefore agrees with the native probability even if longer words acquire additional collisions at the prime.

On the additive character group of $\mathbb Z[\alpha]$, write $\chi(\alpha^j)=e^{i\theta_j}$. The product with factors $1-\tau\sin^2(\theta_j/2)$ is at most $\exp[-(\tau/2)\sum_{j<w}(1-\cos\theta_j)]$. Let $Z_w(t)$ be the Haar integral of the latter exponential at parameter $t$ in place of $\tau/2$. Its logarithm is superadditive in $w$, since each factor has nonnegative absolutely summable Fourier coefficients. Multiplying the two block expansions, their two constant terms contribute $Z_w(t)Z_k(t)$ to the integral at width $w+k$, and every other contribution is nonnegative. The shifted block has the same Haar integral since $\alpha$ is a unit. Hence $w^{-1}\ln Z_w(t)$ is at most its limiting value $\Psi_\alpha(t)$ at every positive width. Equation (6) of the [degree-uniform estimate for the torus integral](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#a-relative-error-bound-independent-of-the-degree) gives

$$
 \Psi_\alpha(t)\le-H+C H e^{-(2\ln2)t/H}.
$$

Taking $t=\tau/2$ proves the lower collision-entropy bound in the introduction. The same result applies to arbitrary periods $a<b$ above. For any $z>0$, outside histogram mass $e^{-z}$ the conditional collision entropy is at least $wH(1-Ce^{-c/H})-z$, where $c=\tau\ln2$ works. Jensen gives the lower bound for conditional Shannon entropy.

When $\gcd(a,b)=1$, there is also a matching upper bound for all $n>a+b$. Given fixed histograms and a reference word, each word difference $D(T)$ is a multiple of $L=(1-T^a)(1-T^b)/(1-T)$. The quotient has degree at most $w$, and its coefficients have absolute values at most $2(w+1)^2$ by expanding $(1-T)D/[(1-T^a)(1-T^b)]$ through degree $w$. Evaluating the quotients at $\alpha$ and counting in the embedding box as before gives, for every histogram,

$$
 \ln|\operatorname{supp}(W\mid F)|\le wH+O(d\ln(2w+2)).
$$

This also holds at each reduction of $\alpha$, since evaluation at the prime factors through the order. If full-width signed equalities transfer too, the unconditional collision is bounded above by $Z_n(1/2)$ by the same Fourier estimate. The native ordinary support bounds the unconditional entropy above. Subtraction gives

$$
 I(W;F)=(a+b)H+O\big(d\ln(2n)+nH e^{-c/H}\big).
$$

Thus the main term depends on how many original sites the two periods cover in total. The collision comparison is a statement for every prime, while identification of the exponent with $H$ uses the specified algebraic source. The uniform positive exponential rate for the original endpoint count remains open.

Exact enumeration checked the finite-field noise comparison in 1,744 prime, multiplier, width and period combinations, including 218 with noncoprime periods. The per-histogram polynomial root count was checked in 68,397 histogram and prime combinations. All 15 tested prescribed Fibonacci fibers at widths through 18 agreed exactly with the description, and all 1,480 constrained-word noise comparisons passed at widths 3 through 12 and odd primes through 31. The graph product bound was checked by enumerating all orientations on all 1,099 labeled simple graphs with one through five vertices, at rational vertex weights.
