# How many bits can be prescribed after observing the sum?

Let $p$ be a prime of bit length at least $n$, and let $x$ have order at least $n$ in $`\mathbb F_p^\times`$. Write $`v_i=x^i`$, starting at $i=0$. Let $`S_w`$ be the log number of distinct binary sums on the first $w$ sites, and put $`s=S_n/n`$. Use nats and assume $`s<1/4`$.

Here is an additional finite calculation at this same pair. Put $m=\lfloor n/4\rfloor$. Retain each of the first $m$ sites independently with probability $2s$. Let $\rho$ be the probability that **two independent fair words on this one mask** have the same sum, averaged over the mask. Equivalently,

~~~math
 \rho=\frac1p\sum_{u\bmod p}\prod_{i\lt m}
              \left(1-s+s\cos(2\pi u v_i/p)\right).
~~~

Use the parameters

~~~math
 \varepsilon=s+\frac{S_m+\ln\rho}{ms},
 \qquad L=\ln(1/\varepsilon).
~~~

The ratio defining the second term is nonnegative since each mask has at most $`e^{S_m}`$ possible readings. Take $\varepsilon$ sufficiently small. In particular $s$ is small and $L\le T=\ln(1/s)$.

## The finite conclusions

Let $D$ be any prescribed set of $k\ge1$ sites in $[n/4,3n/4)$, and take independent fair bits $`B_i`$ on $[0,n)$. Write $`X_i=2B_i-1`$, $`Y=\sum_i B_i v_i`$ and

~~~math
           f(e)=2^k\Pr(X_D=e\mid Y),\qquad e\in\{-1,1\}^D .
~~~

For absolute constants $`c,c_1,C>0`$, if $k\le c L/s$, then

~~~math
 \boxed{\begin{aligned}
   \mathbb E\,2^{-k}\sum_e(f(e)-1)^2&\le C k s\varepsilon,
   \\ \Pr\left(\min_e f(e)\lt e^{-C(1+k/L)}\right)&\le e^{-c_1 L/s},
   \\ \Pr\left(\max_e f(e)>e^{C(1+k/L)}\right)&\le e^{-c_1 k/L}.
 \end{aligned}}                                                     \tag{1}
~~~

In particular, at $k=\lfloor c L/s\rfloor$ every pattern occurs, and all the conditional probabilities are $2^{-k}\exp(o(k))$ simultaneously with probability tending to one. This conclusion does not require a condition on the least measure through degree $n$.

There is also a stronger estimate for the smaller sets tested **after** deleting many sites. Under the hypotheses and with the $W$ of the [prescribed deletion theorem](prescribed-deletions-and-uniform-patterns-near-the-minimum.md#what-one-learns-after-erasing-specified-positions), its estimates (1) and (2) both hold with

~~~math
                         |F|\le cL/s                                 \tag{2}
~~~

in place of the restriction $`|F|\le c/s`$. The shift radius called $L$ in that theorem is independent of our $L=\ln(1/\varepsilon)$. Under those same hypotheses the first line of (1) here improves to $C k W$. In the deletion tests $F$ is the set deleted in advance, and $k$ now refers to the separately chosen sites of the test.

We show below that $\varepsilon\to0$ whenever $s\to0$ and $`s/h_n\to1`$, where $`h_n`$ is the least positive log measure of an algebraic unit of degree at most $n$. In particular the factor $L$ diverges on a set of dyadic indices of density one for the original minima under failure of uniform exponential growth.

## Testing a bit at density comparable with the rate

Let $`J_i(q)`$ be the expected mutual information about a fair bit at site $i$ in its sum with fair bits on a known random mask of density $q$ on the other sites. For all middle sites,

~~~math
       J_i(q)\le 2s\varepsilon/q\qquad(4s\le q\le1).                \tag{3}
~~~

Indeed let $`F_m(t)`$ be the expected conditional entropy of the reading on a known mask of density $t$ in length $m$. Then $`F_m(1)\le S_m`$ and $`F_m(2s)\ge-\ln\rho`$ by entropy versus collision and Jensen. As in the [masked derivative argument](the-multiplicities-on-an-entire-box-of-middle-powers.md#the-entropy-estimate-for-one-direction), the derivative is the sum of single-bit informations at the $m$ offsets. It is nonincreasing by addition of independent noise. Each offset can be placed at $i$, giving $`mJ_i(q)\le F_m'(q)\le(S_m+\ln\rho)/(q-2s)`$.

## A bound on high degrees

Let $M$ be a set of at most $2c L/s$ middle sites. Give these sites independent fair bits. Give the other sites independent fair bits on a random mask of density $t=1$ or $1/2$. Let $\mathcal Y$ be the mask and the observed sum. Use

~~~math
   m_A=\mathbb E\left(\prod_{i\in A}X_i\ \middle|\ \mathcal Y\right)
        \qquad(A\subseteq M),\qquad r=\lfloor1/(16s)\rfloor .
~~~

Then, with absolute constants,

~~~math
 \begin{aligned}
   \mathbb E m_A^2&\le(C j s\varepsilon)^j &&(1\le j=|A|\le r),
   \\ \sum_{\substack{A\subseteq M\\|A|>r}}\mathbb E m_A^2
                        &\le e^{-c_2 L/s}.
 \end{aligned} \tag{4}
~~~

For the first line thin $M\setminus A$ to density $t$ and reveal all its omitted bits. The observation is more informative and we may subtract those revealed summands. Color the sites outside $A$ independently, assigning probability $t/j$ to each of $j$ colors and omitting the site otherwise. The [product estimate for parities](deletions-and-disjoint-windows.md#the-parity-on-any-prescribed-sites) gives the upper bound $`(2e\max_{i\in A}J_i(t/j))^j`$. To recall the argument, add one target to each color reading and reveal the separate readings. For fixed colors the squared posterior predictions of the signs have product expectation equal to the product of their expectations by independence. Each expectation decreases as that color gains sites and is at most twice the information on that sign. The expectation of the product over the colors is bounded above by the product of the expectations by [separate averaging](deletions-and-disjoint-windows.md#a-shared-collection-of-disjoint-changes). The cost of requiring the other $j-1$ targets absent from a single color is at most $e$. Now use (3).

For $j>r$ choose just $r$ of the targets, and reveal all other target signs. Apply the same argument with $r$ colors on the complement of $A$. The revealed signs have product of modulus one and are independent of the residual experiment. Each color has probability $q=t/r\ge4s$. The price per color for excluding all the other $j-1$ targets is at most

~~~math
                  (1-q)^{1-j}\le e^{2j/r}.
~~~

This bounds the individual squared norm by $(C\varepsilon e^{2j/r})^r$. Even summing over $`2^{|M|}`$ choices costs at most

~~~math
          \exp\left((2+\ln 2)|M|+r(\ln C-L)\right)
                    \le e^{-c_2 L/s}
~~~

for an absolute $`c_2>0`$ when $c$ is sufficiently small and $L$ sufficiently large. This proves (4).

Take $M=D$ and $t=1$. The $`m_A`$ are the Walsh coefficients of $f$. Orthogonality and the binomial bound give the first line of (1), since $k s\varepsilon\le c L\varepsilon=o(1)$ and $`e^{-c_2L/s}\ll s^2\le k s\varepsilon`$. For the maximum, the triangle inequality gives

~~~math
 \|\max_e f(e)\|_2\le
 1+\sum_{j=1}^{\min(r,k)}(C k\sqrt{s\varepsilon/j})^j
                 +2^{k/2}e^{-c_2 L/(2s)}
      \le C'\exp(C' k^2s\varepsilon).
~~~

For the sum use $j!\le j^j$ and Cauchy–Schwarz with weights $2^{-j}$. Shrink $c$ to bound the final term. Since $k^2s\varepsilon\le c kL\varepsilon=o(k/L)$, Markov proves the last line of (1).

## Assigning groups of changes to disjoint sets

Use $r$ colors as before, this time uniformly coloring the sites outside $D$ with no omissions. Divide $D$ into $b$ groups $G$ of size at most $a=\lfloor L/100\rfloor$, with $b=\lceil k/a\rceil\le r/4$ by choice of $c$. Let $`\mu_l`$ be the probability law of the sum $`Y_l`$ on color $l$ given the coloring. For a group $G$ use

~~~math
 \mathcal B_G=\left\{\sum_{i\in G}z_i v_i:z_i\in\{-1,0,1\}\right\},
 \qquad U_{Gl}=\min_{u\in\mathcal B_G}\frac{\mu_l(Y_l+u)}{\mu_l(Y_l)} .
~~~

The minimum includes zero, so these variables lie in $[0,1]$. We have

~~~math
                 \mathbb E(1-U_{Gl})\le e^{-L/4}.                    \tag{5}
~~~

Indeed for one shift $u$ the mean of $`(1-\mu_l(Y_l+u)/\mu_l(Y_l))_+`$ given the coloring is the total variation distance from the translate. For a single target $i\in D$ this distance is at most the square root of twice the information on adding that bit, by Pinsker's inequality applied to the two possible laws and their mixture. Use (3) at $q=1/r$ and condition on the other $k-1$ sites of $D$ being absent from this color. Jensen gives an expected distance at most $C(\varepsilon e^{2k/r})^{1/2}$. The triangle inequality for each shift and the sum over at most $3^a$ shifts cost at most $a3^a$. Taking $c$ small proves (5).

For a fixed group the conditional mean of $`1-U_{Gl}`$ decreases under adding sites to color $l$. In fact it equals

~~~math
              1-\sum_y\min_{u\in\mathcal B_G}\mu_l(y+u)
~~~

and convolution with independent noise increases the sum of minima. For a fixed coloring the $`U_{Gl}`$ in that row are independent. Thus separate averaging and (5) bound the chance that any specified $h$ entries of the row are below $1/2$ by $(2e^{-L/4})^h$. Here one can use twice the conditional mean deficit as a decreasing upper bound for the conditional probability, clipped at one. A union bound over the rows and subsets of columns shows that except with probability

~~~math
           b\,2^r(2e^{-L/4})^{r/4}\le e^{-c_3 L/s},                 \tag{6}
~~~

each row has at most $r/4$ such entries.

Let $\mu$ be the law of $`Y_{\rm out}=\sum_{i\notin D} B_i v_i`$. For any fixed injection $\pi$ of the groups into the colors,

~~~math
 \min_{u\in\sum_G\mathcal B_G}\frac{\mu(Y_{\rm out}+u)}{\mu(Y_{\rm out})}
    \ \ge
       \ \mathbb E\left(\prod_G U_{G,\pi(G)}
                       \ \middle|\ Y_{\rm out},\text{ coloring}\right).
                                                                        \tag{7}
~~~

For each choice of shifts, expand the left numerator by convolution. Retain the decompositions obtained by shifting each assigned color by its group's shift from a positive-mass decomposition of $`Y_{\rm out}`$. This map of decompositions is injective and every product of probability ratios is at least the product on the right. The conditional expectation thus bounds all these ratios at once.

Average (7) over uniform injections. On the good event of (6), reveal the injection one group at a time. Even after previous assignments at least $r/2$ unused columns have entry at least $1/2$ in the current row. The conditional probability of receiving such a column is at least $1/2$, giving a product average at least $4^{-b}$. By conditional Markov applied to the bad event, with probability at least $`1-2e^{-c_3 L/s}`$ over $`Y_{\rm out}`$ and the coloring, the left side of (7) is at least $4^{-b}/2$.

For the actual pattern on $D$, the ratio of the least conditional pattern probability to the actual one is bounded below by this same minimum, since every required change lies in $`\sum_G\mathcal B_G`$. Given $Y$, the actual pattern has probability at least $2^{-k}/2$ with conditional chance at least $1/2$. Thus $`\min f<4^{-b}/4`$ has probability at most $`4e^{-c_3 L/s}`$. This proves the middle line of (1).

## Using the improved range for deletions

Here are the changes to the [proof with prescribed live sites](prescribed-deletions-and-uniform-patterns-near-the-minimum.md#parities-on-a-forced-set-of-live-sites). Use $`|M|\le2cL/s`$. The estimates there for a single Walsh coefficient through $`m_*=\lfloor s^{-7/8}\rfloor`$ in (6), including the $`36`$th moments below degree $20$, have no dependence on the size of $M$. The thinning step deals with every site of $M\setminus A$ alike. To sum the squared norms above degree $`m_*`$ use (4). As $`|M|s\varepsilon=o(1)`$, this gives

~~~math
      \sum_{|A|>m_*}\mathbb E m_A^2
          \le\sum_{m_*\lt j\le r}(C|M|s\varepsilon)^j+e^{-c_2L/s}
          \ll 2^{-m_*}.
~~~

In particular the first line of (1) improves to $O(k W)$ by summing the first bound in (6) of the cited proof through $`m_*`$. Indeed each level contributes at most $(C k W\ln(2j))^j$, the sum from $j=2$ is $O((k W T)^2)=o(k W)$, and $`2^{-m_*}=o(W)`$.

In [the lower tail (7)](prescribed-deletions-and-uniform-patterns-near-the-minimum.md#dividing-by-the-probability-of-the-revealed-pattern) the low degree norm is now $`O_j(L^{j/2}s^{j/6})`$ and the sum of squared norms in degrees $20$ through $`m_*`$ is at most

~~~math
              \sum_{j\ge20}(C |M| T W)^j\ll L^{20}s^{20/3}.
~~~

To keep the error $O(s^6)$ in that lower tail, use the $`48`$th moment in place of the $`36`$th for $`j<20`$. The same exponential moment in that proof gives every fixed moment and the even tuple count uses at most $24j$ distinct sites. Thus the low-degree contribution to the probability is $O(L^{24}s^8)$. Both errors are $O(s^6)$ since $L\le T$.

The sum over $B$ in [estimate (8)](prescribed-deletions-and-uniform-patterns-near-the-minimum.md#dividing-by-the-probability-of-the-revealed-pattern) for $`h_A`$ costs the same bounded factor since $`|M| T W\ll Ls^{1/3}=o(1)`$. Its high degree tail is at most the total tail just proved. This leaves both applications of (7) and (8) unchanged. In the pattern estimate $k\le T s^{-5/6}=o(1/s)$, so $F$ and the tested sites together fit in the enlarged $M$. This proves (2).

## When the gain tends to infinity

Assume $`s/h_n\to1`$ and $s\to0$. At the [weighted lift (1)](../2026-12-19/lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) with integer parameter $\lceil(\ln2)/s\rceil-1$, let $\alpha$ denote the unit and $s'$ its rate at $n$. Write $H=\ln M(\alpha)$ and use the pressure

~~~math
 \mathcal P_\alpha(z)=\lim_{w\to\infty}\frac1w\ln
    \int \exp\left(z\sum_{i\lt w}\Re \chi(\alpha^i)\right)d\chi
~~~

on Haar characters of $\mathbb Z[\alpha]$. We claim

~~~math
        \varepsilon\ll s+
                \frac{s-H+\mathcal P_\alpha(H)}s=o(1).               \tag{8}
~~~

Indeed $`h_n\le H\le s`$ by the lifted gcd, and $`s'-s\ll e^{-c_4 T/s}`$. In the [nearby width estimates (4)–(5)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime) at $\alpha$, the gcd has log measure $H$ since any extra nontorsion factor would force $`s'\ge2h_n`$. Thus $`S_m\le mH+O(n(s'-H))`$ by reduction.

On the unit, the averaged collision probability at mask density $2s$ is at most

~~~math
   \int\prod_{i\lt m}(1-H+H\Re\chi(\alpha^i))\,d\chi
                   \le \exp(m(\mathcal P_\alpha(H)-H)).
~~~

For the first bound apply Fourier inversion for the collision at density $2s$ and decrease $s$ to $H$. For the second use $1+y\le e^y$ and supermultiplicativity of the pressure integrals by nonnegative Fourier coefficients. By the lift, every modular fiber on each mask splits into at most $`\exp(O(m e^{-c_4 T/s}))`$ native fibers. Cauchy–Schwarz bounds the factor of increase in collision probability by this number. This gives (8), using the [uniform critical pressure theorem (1)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement).

For the original minimizing pairs at $n=2^j$ under failure of uniform growth, take instead any minimizing unit with the identical labeled partition at $n$ on the [regular indices](a-larger-range-for-the-box-of-middle-powers.md#summing-at-the-original-minima). Both $`S_m`$ and $\rho$ are then identical, so the same proof gives (8) with this unit and no splitting cost. With $`s=s_j`$ and $`\sigma_j`$ the native minimum, we have $`s-H\ll\sigma_j-\sigma_{j+1}`$. Outside an additional set of indices of finite reciprocal sum,

~~~math
                    0\le s-H\le s^{5/4}.                            \tag{9}
~~~

Indeed group the regular indices by $`b\le\ln(1/s)<b+1`$. The drops sum to at most $e^{-b}$, so there are $O(e^{b/4})$ exceptions in that group, even allowing all minimizing units. Each index there satisfies $j\gg b e^{b/3}$ by the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md#the-degree-and-discriminant). This proves the summability.

Consequently $L\to\infty$ uniformly over the minimizing pairs on these indices. The factor $L$ is at least a constant times

~~~math
               \ln\frac1{\max\{H,\mathcal P_\alpha(H)/H\}}
~~~

by (8)–(9). In particular, at any of these indices where a real conjugate carries all the expansion, the [quadratic critical pressure estimate (2)](the-critical-pressure-from-the-return-at-one-quarter-of-the-crossing.md#a-real-conjugate-carrying-all-the-expansion) gives $L\asymp T$. Then (1)–(2) allow an absolute constant times $T/s$ sites.

In general the pressure theorem used here gives no power rate for the error at $H$. Testing at mask density $q=s^{1-\delta}$ for fixed $`0<\delta<1`$ would permit only $O(1/q)$ separately colored targets. Even a prediction bound by a fixed positive power of $s$ would then pay for only $O(T/q)=o(1/s)$ sites in the high-degree sum by this argument. The gain in (1) comes from testing at a fixed multiple of $s$. A lower bound forcing a fixed positive probability of a missing pattern on this enlarged scale at minimizing pairs on a set of dyadic indices of positive upper density would prove uniform growth. We have no such bound.
