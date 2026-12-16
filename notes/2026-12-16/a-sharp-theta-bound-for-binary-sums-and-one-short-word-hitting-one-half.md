# A sharp theta bound for binary sums and one short word hitting one half

Let $g_1,\ldots,g_m$ belong to any abelian group, and let $Y$ be the number of different sums with binary digits. For every $y$ in the subgroup they generate let
~~~math
 V(y)=\min_{\sum_i v_i g_i=y}\ \sum_{i=1}^m(2v_i-1)^2,\qquad v_i\in\mathbb Z .
~~~
The first possible cost is $m$, attained exactly on the binary sumset. Put
~~~math
 D(s)=\sum_{v\in\mathbb Z} e^{-s((2v-1)^2-1)}
     =2\sum_{k\ge0}e^{-4s k(k+1)},\qquad s>0 .
~~~
Then the **minimum cost at each distinct endpoint** satisfies
~~~math
               \sum_y e^{-s(V(y)-m)}\ \le\ Y^{\log_2 D(s)} .             \tag{1}
~~~
Equality holds for free generators, in every dimension and at every $s$. The right side uses a single one-dimensional Jacobi theta function. For any $E\ge1$, (1) bounds the number of endpoints with $V(y)\le Em$ by $\exp(s(E-1)m)Y^{\log_2D(s)}$.

At the benchmark width this gives a direct implication for the ordinary binary powers. Let $\tau=1.1762808\ldots$ be the degree-ten benchmark measure, $n=\lceil\log_2 p\rceil$, $W$ the least even integer at least $(\ln p)/\ln\tau$, and $S_n(x)$ the binary subset sums of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$. On a density-one set of primes, **simultaneously for every multiplier**,
~~~math
 \exists\,v\in\mathbb Z^W:\quad
     \sum_{i=0}^{W-1}v_i x^i=1/2,\quad \sum_{i=0}^{W-1}(2v_i-1)^2\le14W
       \quad\Longrightarrow\quad |S_n(x)|>p^{1/26}.                   \tag{2}
~~~
The exception count is $O(X^{1-\epsilon})$ per dyad $(X,2X]$ for an absolute $\epsilon>0$. The same prime set can handle every prescribed nonintegral fraction of height at most $p^{1/1000}$ simultaneously, with the fraction chosen after the multiplier. The benchmark first-drop criterion uses this particular cost budget for the target $1/2$. [Modular first-index criterion](the-first-fourier-index-of-a-target-theta-series-at-the-benchmark-width.md)

## Random integer intervals and binary faces

For coordinate $i$ independently take a nonnegative integer $R_i$ with $\Pr(R_i\ge k)=e^{-4s k(k+1)}$ for $k\ge0$, and use the box of integer intervals $[-R_i,1+R_i]$. Each fixed $v_i$ belongs to its interval with probability $e^{-s((2v_i-1)^2-1)}$. For each reachable $y$ choose one minimizing word. Its probability of lying in the box gives the corresponding summand on the left of (1). The sum is at most the expected number of outputs from the box by linearity and monotone convergence.

For fixed radii, translate the coordinate intervals to $[0,K_i]$ with $K_i=1+2R_i$. Translation preserves the output count. Let $B\subseteq\{0,1\}^m$ consist of the lexicographically least representatives of binary outputs, so $|B|=Y$. Choose the least representative of each output of the larger box as well. For any such representative $u$, consider the binary face where coordinate $i$ is fixed at zero if $u_i=0$, fixed at one if $u_i=K_i$, and free otherwise. That entire face belongs to $B$. Indeed for each vertex $v$ of the face, $u-v$ lies in the box $\prod_i[0,K_i-1]$. Replacing $v$ by any smaller binary representative of its value would yield a smaller representative of $u$ still inside the larger box.

A face $F$ can arise in this way for at most $\prod_{i\ {\rm free\ in}\ F}(K_i-1)$ words. Taking expectations and using $\mathbb E(K_i-1)=D(s)-2$ bounds the left of (1) by the sum of $(D(s)-2)^{\dim F}$ over all binary faces contained in $B$, including its individual vertices. For any real $D\ge2$ this face sum is at most $|B|^c$ with $c=\log_2D$. Split the set into its two slices. If their sizes are $a\ge b$, the faces free in the split coordinate have their other coordinates in the intersection. Induction bounds the face sum by $a^c+(D-1)b^c\le(a+b)^c$. For $b>0$, divide by $b^c$ and use that $(u+1)^c-u^c$ increases for $u\ge1$ and equals $D-1$ at one. This gives (1). For a free basis each endpoint has exactly one representative and the left side factors as $D(s)^m$. [Fixed-box comparison](../../research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md#counting-the-larger-words)

## One nonintegral target on density-one primes

Here are more general parameters for (2). Write $Q=\ln p$ and fix $j\in\mathbb N$, $\lambda>0$, $E\ge1$, $\delta>0$, $\sigma\ge0$ and $s>0$. Suppose that
~~~math
 \delta<1/2,\qquad
       2\sigma+s(E-1)\lambda+j\delta\log_2D(s)<1 .                     \tag{3}
~~~
For every $w\le\min(jn,\lambda Q)$, a target $a/b\bmod p$ in lowest terms with $b\ge2$ and $\max(|a|,b)\le p^\sigma$ that occurs at cost at most $Ew$ forces $|S_n(x)|>p^\delta$. For $\sigma=0$ allow any fixed finite set of nonintegral rational targets instead. The statement holds outside $O(X^{1-\epsilon})$ primes in each sufficiently large dyad, where $\epsilon>0$ depends on the strict margins in (3). All these widths, multipliers and targets work on the same set.

Work on $X=2^{n-1}<p\le2X$ and set $U=(2X)^\delta$. First mark every nonzero $x$ with $|S_n(x)|\le U$ by a monic irreducible unit polynomial $P$ vanishing at $x$. A catalogue of $O(n^2 U)$ such polynomials suffices for the entire dyad. For completeness, sample independent pairs of fair binary words of width $\lceil\log_2 U\rceil+2$. At a qualifying $x$ the pair collides with probability at least $1/U$ by Cauchy–Schwarz. The identical pairs have probability at most $1/(4U)$. Sampling $\lceil10nU\rceil$ pairs and taking a union bound over the fewer than $4X^2$ possible marks shows that some sample hits every qualifying mark with a nonzero signed difference. Remove initial powers of the variable and factor each such difference. It is monic up to sign with constant coefficient $\pm1$, so a factor of the required kind marks each nonzero $x$. Each factor has degree at most $n$ and log measure at most $(\ln n)/2$ by Jensen and Parseval. [Binary pair catalogue and norm counts](ordinary-binary-growth-from-one-nonintegral-rational-digit-sum.md#a-small-catalogue-without-a-specified-collision-width)

For a root $\alpha$ of $P$ let $Y_n=|S_n(\alpha)|$ over its number field. If $Y_n\ge\lceil2U\rceil$, choose that many distinct native endpoints. At a qualifying mark at least $U$ pairs merge, since a fiber of size $k$ contains at least $k-1$ pairs. Each nonzero integral norm of an endpoint difference contributes $O(\ln(2n))$ dyadic primes, by the bound $d\ln n+n\ln M(P)$ on its logarithm for $d=\deg P$. Hence this polynomial costs $O(U\ln(2n))$ primes, or $X^{2\delta+o(1)}$ over the catalogue.

The remaining sources have $Y_n\le2U+1$. There are only $X^{o(1)}$ distinct polynomials of this kind in the catalogue. Indeed the native bound $\ln Y_n/n\ge(1-M(P)^{-2})/2$ gives $M(P)<3$ for large $n$, since $\delta<1/2$. The bounded-measure polynomial count through degree $n$ is $\exp(O(n/\ln(2n)))$. [Native binary bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Bounded-measure catalogue](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

At such a source split the $w$ sites into at most $j$ consecutive binary blocks to get $|S_w(\alpha)|\le Y_n^j$. By (1) the number of distinct native values of integer words of cost at most $Ew$ is at most
~~~math
       \exp(s(E-1)w)\,(2U+1)^{j\log_2D(s)} .
~~~
Choose one integral word polynomial $F$ for each value. If the target occurs at a mark, $p$ divides $N(bF(\alpha)-a)$. This norm is nonzero because $F(\alpha)$ is integral and $a/b$ is not an integer. Its log magnitude is at most $d\ln(|a|+b\|F\|_1)+(w-1)\ln M(P)$, with $\|F\|_1\le w(1+\sqrt E)/2$. Consequently each norm costs $O(n+\ln(2n))$ dyadic primes even for the growing heights. There are $O(n)$ widths and $O(X^{2\sigma})$ target fractions, or a fixed number for $\sigma=0$. Summing over sources proves the bound by (3). For $x=0$ the modular value comes from just the first digit, of magnitude $O(\sqrt{En}+1)$. Since (3) gives $\sigma<1/2$, congruence to $a/b$ would force equality as rationals for large $p$, which excludes this remaining case.

For (2) take $s=1/512$, $E=14$, $j=5$, $\delta=1/26$, $\sigma=1/1000$ and $\lambda= (13/3)/\ln2$. This width bound holds for all sufficiently large $p$ since $\tau^{13}>8$. Poisson summation at the half-integer shift gives $D(s)\le e^s\sqrt{\pi/(4s)}$ because the dual sum is an alternating theta series bounded by one. In particular $D(1/512)<2^{13/3}$. Then the left side of (3) is at most $1/500+169/(1536\ln2)+5/6<1$. [Jacobi inversion at the half-integer shift](https://dlmf.nist.gov/20.7.E31)

## A short ordinary collision raises the one-target exponent

On a density-one set of primes, consider any sequence of nonzero multipliers having a collision between two distinct binary words in $k=o(n/\ln n)$ consecutive positions. A half hit of cost at most $14W$ at the benchmark width then gives the sharper estimate
~~~math
 \liminf\frac{\ln|S_n(x)|}{\ln p}
    \ \ge\ \frac{A_3(\ln\tau)}{\ln2}\ >\ 0.2342,\qquad
 A_3(h)=\frac13\ln
       \frac{\sum_{j\in\mathbb Z}\exp(-j^2/3)}
            {\sum_{j\in\mathbb Z}\exp(-j^2e^{6h}/3)} .                 \tag{5}
~~~
The exponent $\ln\tau/\ln2$ at the benchmark is about $0.23423$. The density-one set in (5) is independent of the rate at which $k\ln n/n$ tends to zero.

Translate the collision to the first $k$ positions, strip its initial monomial and normalize its sign. Take a monic irreducible factor $P$ marking $x$ and write $d=\deg P<k$, $H=\ln M(P)$. If $F$ is the integral half-word, $2F(\alpha)-1$ at a root of $P$ is nonzero and its norm is divisible by $p$. Thus
~~~math
 \ln p\le d\ln(1+2\|F\|_1)+(W-1)H .
~~~
The cost bound gives $\|F\|_1=O(W)$. It follows that $H\ge\ln\tau-o(1)$, excluding torsion. In particular the conclusion still holds if the half-word instead has coefficient one-norm bounded by any fixed power of $n$.

To transfer the collision probability, include all factors of all signed words of width at most $\lceil n/\ln(2n)\rceil$ in the dyad. Their total number is $\exp(O(n/\ln(2n)))$. For each such $P$, two independent fair native binary words that differ at its root have nonzero difference norm with log magnitude at most $d\ln n+nH=O(n\ln n)$. Therefore the sum over dyadic primes of the maximum extra collision probability at a residue root of that particular $P$ is $O(\ln(2n))$. Indeed the maximum is at most the probability that the pair produces an extra coincidence at some residue root, and any such prime divides the same difference norm. At the remaining primes after $X^{1/2+o(1)}$ exclusions, every marked collision probability is consequently at most its native value plus $X^{-1/2}$, simultaneously over the list.

For every nontorsion unit the native collision probability at width $n$ is at most $\exp(-nA_3(H))$ by the finite reflected Gaussian bound. The function $A_3$ is increasing and continuous. Cauchy–Schwarz now gives (5), since $A_3(\ln\tau)/\ln2<1/2$. For the numerical bound, theta inversion gives $A_3(h)=h+(\ln\vartheta(3\pi^2)-\ln\vartheta(3\pi^2e^{-6h}))/3$, where $\vartheta(u)=\sum_{k\in\mathbb Z}e^{-uk^2}$. Use $3\pi^2\tau^{-6}>11$ and $\ln\vartheta(11)\le2e^{-11}/(1-e^{-33})$. [Native collision inequality](../../research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#finding-one-label-before-preserving-every-endpoint)

There is an **every-prime** version of the same estimate when the short colliding words differ at at most $353$ sites. Their signed difference has coefficient two-norm at most $\sqrt{353}$. Hence the marked factor above has $H\le b_0=(\ln353)/2$ by Jensen and Parseval. We already have $H\ge\ln\tau-o(1)$ at every half hit. Put $Q=\ln p$ and choose
~~~math
           l=\min\left(n,\left\lfloor\frac{Q-d\ln n-1}{H}\right\rfloor\right).
~~~
Every pair of width-$l$ binary words has the same equality status at $x$ as at $\alpha$. Indeed a nonzero native difference has log absolute norm at most $d\ln n+(l-1)H<Q$. Thus $\ln |S_n(x)|$ is at least the native log count at $l$. Uniformly along the indicated inputs, $l/Q=\min(1/\ln2,1/H)+o(1)$. If $H\le\ln2$, the $A_3$ bound at width $l$ proves (5). For $\ln2<H\le b_0$ use the native largest-atom exponent $I(H)=\ln2-h_2((1-\sqrt{1-e^{-2H}})/2)$, where $h_2(u)=-u\ln u-(1-u)\ln(1-u)$. Concavity and $I(0)=0$ give $I(H)/H\ge I(b_0)/b_0$. At $b_0$ the argument of $h_2$ is at most $1/1410$, using $\sqrt{1-v}\ge1-v$ in the rationalized expression. Thus $I(b_0)\ge\ln2-(1+\ln1410)/1410$, and $I(b_0)/b_0>0.23430>\ln\tau/\ln2$. The native bound at $l$ gives (5) on this interval as well. This proof uses neither a restriction on the order nor an exceptional set of primes. [Native largest-atom estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## The cost when the binary growth rate tends to zero

For each fixed positive integer $j$, there is a single density-one set of primes with the following property. Take any sequence of nonzero multipliers and widths $1\le w\le jn$, write $Y=|S_n(x)|$, and let $E=V(1/2)/w$ at width $w$. If $\gamma=(\ln Y)/(\ln p)\to0$, then
~~~math
                       \liminf \gamma\ln E\ \ge\ \frac{2\ln2}{j}.        \tag{4}
~~~
This gives a lower bound on the actual least cost of a half hit as a function of the observed binary count. It also applies when the order is unknown.

To make the prime set uniform, use dyadic upper bounds $U,B$ for $Y,E$, with $Y\le U<2Y$ and $E\le B<2E$. It suffices to use $U\le2(2X)^{1/3}$. The binary support has at least $n+1$ values, since adding each nonzero generator strictly increases any proper subset of the prime cycle until saturation. Taking $(p+1)/2$ at the first site gives $E\le p^2+1$. There are polynomially many choices of $w,U,B$ in $n$. In each box use $s=\ln(2U)/(nB)$ and the same catalogue estimates. The primes lost through mergers cost $X^{2/3+o(1)}$ altogether. For the remaining sources form
~~~math
                L=sBw+j\ln(2U+1)\log_2 D(s).
~~~
Discard the primes realizing a half hit in any box with $L\le\ln X-A n/\ln(2n)$, for a sufficiently large absolute $A$ (or depending on $j$). Indeed there are at most $e^L$ native values per source and $\exp(O(n/\ln(2n)))$ sources. Even for $B\le 2(p^2+1)$ the log norm bound costs only polynomially many primes per value. The removed primes cost $O(X\exp(-n/\ln(2n)))$ after the choice of $A$.

On the remaining primes $L\ge(1-o(1))\ln p$. Along a subsequence with bounded $\gamma\ln E$, we have $\ln B=O(n/\ln Y)=o(n)$ and $sBw\le j\ln(2U)=o(n)$. The Jacobi bound gives $\ln D(s)\le\tfrac12(\ln B+\ln(n/\ln(2U)))+O(1)$. Since $\ln Y\ln(n/\ln Y)=o(n)$ when $\gamma\to0$, the second term contributes $o(n)$ to $L$. Replacing $\ln(2U+1)$ by $\ln Y+O(1)$ costs only $o(n)$ as well. This gives (4) on each such subsequence, which proves the liminf assertion.

## An all-prime bound on every subset of a signed period

Take $x$ of order $r$, and write $t=r$ for odd $r$ and $t=r/2$ for even $r$. At the benchmark width above assume
~~~math
                     t\le W,\qquad \varphi(r)\ge W/2.
~~~
At every sufficiently large prime, for **each** selection $I$ of the first $t$ powers, even a selection made after seeing the multiplier, there are at least $\exp(|I|/32)$ distinct sums of subsets of $I$.

Indeed the signed-period covering theorem at width $t$ gives every residue a word of cost at most $(8e/\pi)t\,p^{2/\varphi(r)}\le14t$. Write $Y_t$ for its binary support size. The endpoint count from (1) now gives
~~~math
      \frac{\ln Y_t}{t}
        \ge \frac{Q/t-13/512}{\log_2D(1/512)}
        \ge \frac{\ln\tau-o(1)-13/512}{13/3}>\frac1{32}.
~~~
Here $Q/t\ge Q/W$ and $Q/W\to\ln\tau$. [All-target signed-period bound](covering-every-residue-by-short-words-on-a-signed-period-of-powers.md)

Finally choose uniformly among the lexicographically least binary representatives for the $Y_t$ full-period endpoints. On any coordinate subset, each restricted word must be the least representative of its sum on that subset, by replacement in the larger word. All cyclic shifts of $I$ have the same support cardinality $Y_I$. Multiplication by $x$ scales all sums, and changing the sign of individual generators at the wrap translates the binary sumset. Each site appears $|I|$ times in the $t$ cyclic shifts, counted with multiplicity. The entropy chain rule, with conditioning reducing entropy, gives $|I|\ln Y_t\le t\ln Y_I$ by adding the marginal entropies of these shifts. This proves the assertion, with the empty mask immediate.

There is also an all-prime consequence outside the signed-period range. Among multipliers with $\varphi(r)\ge W/2$, all but $\exp(O(n/\ln n))$ at each sufficiently large prime satisfy $|S_n(x)|>p^{1/26}$. For a mark without a nontorsion unit polynomial of degree below $W/2$ and measure below $\tau$, the stable-prefix covering argument gives cost at most $14W$ for every target. Apply the endpoint count in (1) directly in the prime field, using $Y_W\le |S_n(x)|^5$ and the strict margin already verified for (2). The number of marked multipliers follows by counting the bounded-measure polynomials and their roots. [Stable-prefix proof for every integral coset](the-first-fourier-index-of-a-target-theta-series-at-the-benchmark-width.md#the-first-fourier-index-at-an-individual-multiplier)

The single-target bound (2) and the all-prime signed-period theorem leave open whether the benchmark cost bound holds at all eligible higher orders. The uniform positive exponent for unrestricted high-order multipliers remains open.
